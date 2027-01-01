//! The shared-reference layout for short reads, and decoding it.
//!
//! Sequence is coded against a reference assembled from the reads, which the archive
//! stores in pieces: *frames* that stand between the blocks and that every later block
//! depends on. [`compress_shared`] writes the layout; `docs/design/shared-reference.md`
//! has the reasons for it.
//!
//! A frame extends the reference, rewrites it, or holds the bases of reads that are not
//! on it. The first two must be applied in order, after the last block that needs the
//! reference as it was. The third kind depends on nothing, and nor does most of the work
//! in the first two ([`Ahead`]). So decoding has three parts: names, quality, literal
//! bases and what frames add on the pool as they are read, up to the usual number of
//! blocks ahead (quality coded from the archive's quality table waits for the block's
//! sequence, which it needs); one thread that follows the reference and hands out the
//! sequence of each block, slice by slice, as soon as its reference is there; and
//! whichever of a block's streams is ready last puts them together.

use super::*;
use fqxv_shortref::{
    Added, Ahead, ChunkLiterals, Histogram, Literals, Matches, PAD, ReferenceDecoder, SLICE_SPOTS,
};
use rayon::prelude::*;
use std::collections::{BTreeMap, VecDeque};
use std::ops::Range;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Condvar, Mutex};

/// Sync marker of a reference frame.
pub(crate) const FRAME_MAGIC: [u8; 4] = *b"FQXR";
/// Frame overhead before the payload: marker, `[8]` payload length, `[4]` CRC-32C of
/// the payload, `[4]` length of the parity that follows the payload (see [`parity_of`]).
/// Decoding skips parity; only recovery uses it.
pub(crate) const FRAME_HEAD: usize = FRAME_MAGIC.len() + 8 + CRC_LEN + 4;
/// Payload bytes before the digest: kind, options, ordinal.
const PAYLOAD_HEAD: usize = 6;
/// Longest payload accepted. A chunk's literal bases take at most 2 GiB.
pub(crate) const MAX_FRAME_PAYLOAD: u64 = 1 << 33;
/// The frame needs no earlier one: it applies to an empty reference.
const OPTION_STANDALONE: u8 = 1;

/// Most literal bases that may wait for their blocks.
pub(crate) const MAX_LITERALS_WAITING_BASES: u64 = 1 << 33;
/// Most literal frames that may wait for their blocks. The writer has one at a time; the
/// rest is room for one that puts them further ahead.
pub(crate) const MAX_LITERALS_WAITING: usize = 16;
/// Most bases of a block coded against the reference.
pub(crate) const MAX_SHARED_BLOCK_BASES: u64 = 1 << 29;
/// Most reads of one, since reads may be empty.
pub(crate) const MAX_SHARED_BLOCK_READS: usize = 1 << 26;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FrameKind {
    /// Adds to the reference.
    Extend = 1,
    /// Replaces the reference.
    Rewrite = 2,
    /// The bases of a chunk's reads that are not on the reference.
    Literals = 3,
}

const TOO_MANY_FRAMES: Error = Error::Malformed("too many reference frames");

/// The digest of the reference's state after a frame: of the state before it, and of
/// everything in the frame. It names the whole chain of frames up to here.
fn chain(before: u64, head: &[u8], body: &[u8]) -> u64 {
    let mut h = Xxh3::new();
    h.update(&before.to_le_bytes());
    h.update(head);
    h.update(body);
    h.digest()
}

/// The frames so far, as the writer or the reader sees them.
#[derive(Debug, Default)]
pub(crate) struct Chain {
    /// Frames so far, which is the next one's ordinal.
    pub(crate) frames: u32,
    /// Digest of the reference's state.
    pub(crate) digest: u64,
    /// Literal frames not yet left behind, as ordinal and bases.
    literals: VecDeque<(u32, u64)>,
}

/// A frame taken apart.
pub(crate) struct Frame {
    pub(crate) kind: FrameKind,
    standalone: bool,
    pub(crate) ordinal: u32,
    /// The reference's state after it. Zero for literals.
    digest: u64,
    payload: Vec<u8>,
    body: usize,
}

impl Frame {
    /// Take apart a payload that has been opened.
    pub(crate) fn parse(payload: Vec<u8>) -> Result<Self> {
        let mut c = Cursor::new(&payload);
        let (kind, options, ordinal) = (c.u8()?, c.u8()?, c.u32()?);
        let kind = match kind {
            1 => FrameKind::Extend,
            2 => FrameKind::Rewrite,
            3 => FrameKind::Literals,
            method => {
                return Err(Error::UnsupportedMethod {
                    stream: "reference frame",
                    method,
                });
            }
        };
        if options & !OPTION_STANDALONE != 0 {
            return Err(Error::UnsupportedMethod {
                stream: "reference frame options",
                method: options,
            });
        }
        let digest = match kind {
            FrameKind::Literals => 0,
            _ => c.u64()?,
        };
        let body = c.pos();
        Ok(Frame {
            kind,
            standalone: options & OPTION_STANDALONE != 0,
            ordinal,
            digest,
            payload,
            body,
        })
    }

    pub(crate) fn body(&self) -> &[u8] {
        &self.payload[self.body..]
    }

    /// Check that it applies to the reference in state `before`, and return the state it
    /// leads to.
    fn follow(&self, before: u64) -> Result<u64> {
        let before = if self.standalone { 0 } else { before };
        if self.digest != chain(before, &self.payload[..PAYLOAD_HEAD], self.body()) {
            return Err(Error::Malformed(
                "reference frame does not follow from the ones before it",
            ));
        }
        Ok(self.digest)
    }

    /// How many bases a frame of literals holds.
    pub(crate) fn literal_bases(&self) -> Result<u64> {
        let limit = usize::try_from(MAX_LITERALS_WAITING_BASES).unwrap_or(usize::MAX);
        Ok(ChunkLiterals::count(self.body(), limit)? as u64)
    }
}

/// What a frame with a body of this length adds to an archive, its entry in the footer
/// included.
pub(crate) fn frame_size(body: usize) -> u64 {
    let len = (PAYLOAD_HEAD + 8 + body) as u64;
    (FOOTER_FRAME_BYTES + FRAME_HEAD) as u64 + len + parity_len(len)
}

/// Decrypt the payload of frame `ordinal`, if the archive is encrypted.
pub(crate) fn open_frame(
    payload: Vec<u8>,
    ordinal: u32,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Vec<u8>> {
    match cipher {
        Some(c) => Ok(c.open_shared_frame(ordinal, &payload)?),
        None => Ok(payload),
    }
}

impl Chain {
    /// Write a frame, and note it for the footer.
    pub(crate) fn write<W: Write>(
        &mut self,
        w: &mut W,
        kind: FrameKind,
        body: &[u8],
        cipher: Option<&fqxv_crypt::ArchiveCipher>,
        index: &mut FooterIndex,
        stats: &mut Stats,
    ) -> Result<()> {
        let mut head = vec![kind as u8, 0];
        head.extend_from_slice(&self.frames.to_le_bytes());
        if kind != FrameKind::Literals {
            self.digest = chain(self.digest, &head, body);
            head.extend_from_slice(&self.digest.to_le_bytes());
        }
        let sealed = cipher.map(|c| c.seal_shared_frame(self.frames, &[&head, body].concat()));
        let (head, body) = match &sealed {
            Some(s) => (&s[..], &[][..]),
            None => (&head[..], body),
        };
        self.frames = self.frames.checked_add(1).ok_or(TOO_MANY_FRAMES)?;
        let len = (head.len() + body.len()) as u64;
        if len > MAX_FRAME_PAYLOAD {
            return Err(Error::Malformed("reference frame too long"));
        }
        let (parity, crc) = parity_of(head, body);
        w.write_all(&FRAME_MAGIC)?;
        w.write_all(&len.to_le_bytes())?;
        w.write_all(&crc.to_le_bytes())?;
        w.write_all(&(parity.len() as u32).to_le_bytes())?;
        w.write_all(head)?;
        w.write_all(body)?;
        w.write_all(&parity)?;
        index.frames.get_or_insert_default().push(FrameLoc {
            offset: index.offset,
            len,
            crc,
            kind: kind as u8,
        });
        let written = FRAME_HEAD as u64 + len + parity.len() as u64;
        index.offset += written;
        stats.out_bytes += written;
        Ok(())
    }

    /// Check that a frame read back is the one that belongs here.
    fn admit(&mut self, payload: Vec<u8>) -> Result<Frame> {
        let frame = Frame::parse(payload)?;
        if frame.ordinal != self.frames {
            return Err(Error::Malformed("reference frame missing or out of order"));
        }
        if frame.kind == FrameKind::Literals {
            let bases = frame.literal_bases()?;
            let waiting: u64 = self.literals.iter().map(|l| l.1).sum();
            if self.literals.len() >= MAX_LITERALS_WAITING
                || waiting + bases > MAX_LITERALS_WAITING_BASES
            {
                return Err(Error::Malformed("too many literal bases without a block"));
            }
            self.literals.push_back((frame.ordinal, bases));
        } else {
            self.digest = frame.follow(self.digest)?;
        }
        self.frames = self.frames.checked_add(1).ok_or(TOO_MANY_FRAMES)?;
        Ok(frame)
    }

    /// Check that a block's sequence can be decoded where it stands, and let go of the
    /// literals before its own.
    fn admit_block(&mut self, refs: &BlockRefs) -> Result<()> {
        if refs.digest != self.digest {
            return Err(Error::Malformed(
                "block belongs to another state of the reference",
            ));
        }
        while self.literals.front().is_some_and(|l| l.0 < refs.literals) {
            self.literals.pop_front();
        }
        if self.literals.front().is_none_or(|l| l.0 != refs.literals) {
            return Err(Error::Malformed("block's literal bases are missing"));
        }
        Ok(())
    }
}

/// What a method 6 sequence stream says ahead of its slices.
///
/// ```text
/// [1] 6
/// [8] digest of the reference's state
/// [4] ordinal of the frame with its literal bases
/// [4] which of that frame's slices is the block's first
/// [2] slice count
/// per slice: [4] coded length  [4] bases
/// slices
/// ```
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct BlockRefs {
    pub(crate) digest: u64,
    pub(crate) literals: u32,
    pub(crate) first_slice: u32,
}

/// Where a coded slice is in the stream, and how many bases it holds.
type Slice = (Range<usize>, usize);

impl BlockRefs {
    /// Put a stream together from slices and the bases each decodes to.
    pub(crate) fn stream(&self, slices: &[Vec<u8>], bases: &[u64]) -> Result<Vec<u8>> {
        const LONG: Error = Error::Malformed("block too large for the shared reference");
        let total: usize = slices.iter().map(Vec::len).sum();
        let mut out = Vec::with_capacity(19 + 8 * slices.len() + total);
        out.push(SEQ_METHOD_SHARED);
        out.extend_from_slice(&self.digest.to_le_bytes());
        out.extend_from_slice(&self.literals.to_le_bytes());
        out.extend_from_slice(&self.first_slice.to_le_bytes());
        let n = u16::try_from(slices.len()).map_err(|_| LONG)?;
        out.extend_from_slice(&n.to_le_bytes());
        for (s, &b) in slices.iter().zip(bases) {
            for x in [s.len() as u64, b] {
                let x = u32::try_from(x).map_err(|_| LONG)?;
                out.extend_from_slice(&x.to_le_bytes());
            }
        }
        for s in slices {
            out.extend_from_slice(s);
        }
        Ok(out)
    }

    /// Read a stream back: where its slices are, each with its number of bases.
    pub(crate) fn parse(stream: &[u8]) -> Result<(Self, Vec<Slice>)> {
        let mut c = Cursor::new(stream);
        c.u8()?;
        let refs = BlockRefs {
            digest: c.u64()?,
            literals: c.u32()?,
            first_slice: c.u32()?,
        };
        let n = u16::from_le_bytes(c.take(2)?.try_into().unwrap());
        let sizes = (0..n)
            .map(|_| Ok((c.u32()? as usize, c.u32()? as usize)))
            .collect::<Result<Vec<_>>>()?;
        if sizes.iter().map(|s| s.1 as u64).sum::<u64>() > MAX_SHARED_BLOCK_BASES {
            return Err(Error::Malformed("block states too many bases"));
        }
        let slices = sizes
            .into_iter()
            .map(|(len, bases)| {
                let at = stream.len() - c.rest().len();
                c.take(len)?;
                Ok((at..at + len, bases))
            })
            .collect::<Result<_>>()?;
        if !c.rest().is_empty() {
            return Err(Error::Malformed("bytes after the slices of a block"));
        }
        Ok((refs, slices))
    }
}

/// What stands next in the block region.
enum Item {
    Block(Vec<u8>),
    Frame(Vec<u8>),
}

/// Read the next block or frame, or `None` at the terminator, under the rules of
/// [`read_block`]. With `skip`, a frame's payload is passed over and comes back empty.
fn read_item<R: Read>(r: &mut R, block: u64, frame: u32, skip: bool) -> Result<Option<Item>> {
    let mut magic = [0u8; 4];
    match r.read_exact(&mut magic) {
        Ok(()) => {}
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Err(Error::Truncated),
        Err(e) => return Err(e.into()),
    }
    match magic {
        BLOCK_MAGIC => return Ok(read_block_body(r, block)?.map(Item::Block)),
        FRAME_MAGIC => {}
        _ => {
            return Err(Error::Corrupt {
                what: format!("block {block} or reference frame {frame} (bad sync marker)"),
            });
        }
    }
    let mut head = [0u8; FRAME_HEAD - 4];
    r.read_exact(&mut head).map_err(|_| Error::Truncated)?;
    let mut c = Cursor::new(&head);
    let (len, crc, parity) = (c.u64()?, c.u32()?, u64::from(c.u32()?));
    if len > MAX_FRAME_PAYLOAD {
        return Err(Error::Malformed("reference frame too long"));
    }
    let mut payload = Vec::new();
    if !skip {
        // As in `read_block`, allocate only for bytes that are there.
        r.by_ref().take(len).read_to_end(&mut payload)?;
        if payload.len() as u64 != len {
            return Err(Error::Truncated);
        }
        if !crc_holds(crc32c(&payload), crc) {
            return Err(Error::Corrupt {
                what: format!("reference frame {frame}"),
            });
        }
    }
    let rest = parity + if skip { len } else { 0 };
    if io::copy(&mut r.by_ref().take(rest), &mut io::sink())? != rest {
        return Err(Error::Truncated);
    }
    Ok(Some(Item::Frame(payload)))
}

/// If a frame starts at the reader's position, its whole length on disk and that of its
/// payload. Leaves the reader somewhere within it.
pub(crate) fn peek_frame<R: Read>(r: &mut R) -> Option<(u64, u64)> {
    let mut head = [0u8; FRAME_HEAD];
    r.read_exact(&mut head).ok()?;
    let mut c = Cursor::new(head.strip_prefix(&FRAME_MAGIC)?);
    let (len, _, parity) = (c.u64().ok()?, c.u32().ok()?, u64::from(c.u32().ok()?));
    // `then`, not `then_some`: the sum overflows for a length the check refuses.
    (len <= MAX_FRAME_PAYLOAD).then(|| (FRAME_HEAD as u64 + len + parity, len))
}

/// The payload of a frame that the footer lists.
pub(crate) enum Listed {
    /// Nothing is wrong with the frame.
    Intact(Vec<u8>),
    /// Its head, its parity, or a part of the payload that has been rebuilt.
    Repaired(Vec<u8>),
}

/// Read a frame the footer lists, and repair it if it is damaged. The footer knows its
/// length and checksum, so its own head is not needed.
pub(crate) fn read_listed_frame<R: Read + Seek>(r: &mut R, f: &FrameLoc) -> Result<Listed> {
    if f.len > MAX_FRAME_PAYLOAD {
        return Err(Error::Malformed("reference frame too long"));
    }
    r.seek(SeekFrom::Start(f.offset))?;
    let mut head = [0u8; FRAME_HEAD];
    r.read_exact(&mut head)?;
    let mut payload = Vec::new();
    r.by_ref().take(f.len).read_to_end(&mut payload)?;
    if payload.len() as u64 != f.len {
        return Err(Error::Truncated);
    }
    let mut parity = Vec::new();
    r.by_ref()
        .take(parity_len(f.len))
        .read_to_end(&mut parity)?;
    let whole = crc_holds(crc32c(&payload), f.crc);
    let head_is = |parity: usize| {
        let len = f.len.to_le_bytes();
        let sizes = (f.crc.to_le_bytes(), (parity as u32).to_le_bytes());
        head == *[&FRAME_MAGIC[..], &len, &sizes.0, &sizes.1].concat()
    };
    // Archives from before there was parity say so in the head. Any other length is one
    // this build cannot check.
    if whole && (head_is(0) || head_is(parity.len()) && parity == parity_of(&payload, &[]).0) {
        return Ok(Listed::Intact(payload));
    }
    if whole || repair(&mut payload, &parity, f.crc) {
        return Ok(Listed::Repaired(payload));
    }
    Err(Error::Corrupt {
        what: "reference frame".to_string(),
    })
}

/// The damaged frames in the footer's list, and whether `--recover` can repair each.
pub(crate) fn failed_frames<R: Read + Seek>(r: &mut R, frames: &[FrameLoc]) -> Vec<(u64, bool)> {
    let state = |f| match read_listed_frame(r, f) {
        Ok(Listed::Intact(_)) => None,
        Ok(Listed::Repaired(_)) => Some(true),
        Err(_) => Some(false),
    };
    let states: Vec<_> = frames.iter().map(state).collect();
    let numbered = (0..).zip(states);
    numbered.filter_map(|(i, s)| Some((i, s?))).collect()
}

// --- decoding ---------------------------------------------------------------------

/// Read lengths, bases, and where the reads match the reference, if that was asked for.
pub(crate) type SequenceHalf = Result<(Vec<u32>, Vec<u8>, Matches)>;

/// A block being decoded a stream at a time.
struct Job<P, T> {
    payload: Vec<u8>,
    wait: Mutex<Waiting<P>>,
    done: SyncSender<Result<T>>,
}

struct Waiting<P> {
    prep: Option<P>,
    sequence: Option<SequenceHalf>,
    names: Option<Result<Vec<Vec<u8>>>>,
    quality: Option<Result<(Vec<u32>, Vec<u8>)>>,
}

/// What [`decode_shared`] is asked for.
struct Task<'a, F> {
    pool: &'a rayon::ThreadPool,
    sel: StreamSelection,
    /// Whether sequence is decoded: selected, or needed for the quality that is.
    sequence: bool,
    group: usize,
    table: Option<&'a QualityTable>,
    finish: F,
}

impl<F: Sync> Task<'_, F> {
    /// Hand in one stream of a block. The last to arrive completes it.
    fn hand_in<P, T>(&self, job: &Job<P, T>, stream: impl FnOnce(&mut Waiting<P>))
    where
        F: Fn(P, BlockParts) -> Result<T>,
    {
        let (prep, sequence, names, quality) = {
            let mut w = job.wait.lock().expect("no panic while held");
            stream(&mut w);
            if w.sequence.is_none() || w.names.is_none() || w.quality.is_none() {
                return;
            }
            let streams = (w.sequence.take(), w.names.take(), w.quality.take());
            let (Some(prep), (Some(s), Some(n), Some(q))) = (w.prep.take(), streams) else {
                return;
            };
            (prep, s, n, q)
        };
        let out = sequence.and_then(|(lens, mut seq, matches)| {
            let (names, mut quality) = (names?, quality?);
            let view = BlockView::parse(&job.payload)?;
            if self.sel.quality && is_static(view.qual) {
                quality.1 = decode_beside(view.qual, self.table, &lens, &mut seq, &matches)?;
            } else if self.sel.quality && fqxv_fqzcomp::lens_elsewhere(view.qual) {
                quality = decode_block_quality(view.qual, &[], Some(&lens))?;
            }
            let parts = view.finish(self.sel, self.sequence, names, (lens, seq), quality)?;
            (self.finish)(prep, parts)
        });
        // The receiver is gone if decoding has already failed.
        let _ = job.done.send(out);
    }

    fn names(&self, payload: &[u8]) -> Result<Vec<Vec<u8>>> {
        let view = BlockView::parse(payload)?;
        match self.sel.names {
            true => Ok(fqxv_tokenizer::decode(view.names)?),
            false => Ok(Vec::new()),
        }
    }

    fn quality(&self, payload: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
        let view = BlockView::parse(payload)?;
        match self.sel.quality {
            // Decoded when the sequence is there.
            true if is_static(view.qual) || fqxv_fqzcomp::lens_elsewhere(view.qual) => {
                Ok((Vec::new(), Vec::new()))
            }
            true if fqxv_fqzcomp::needs_sequence(view.qual) => Err(Error::Malformed(
                "quality in a shared-reference archive depends on sequence",
            )),
            true => Ok(decode_block_quality(view.qual, &[], None)?),
            false => Ok((Vec::new(), Vec::new())),
        }
    }

    /// Apply the reference frames in order, and decode the sequence of every block with
    /// the reference it needs. Returns the error of a frame if no block has shown it.
    fn follow<P, T>(&self, steps: &Receiver<Step<P, T>>, limit: usize) -> Result<()>
    where
        P: Send,
        T: Send,
        F: Fn(P, BlockParts) -> Result<T> + Sync,
    {
        // Completing a block is for this scope, not the ones that hold the reference: it
        // may decode the quality, and the reference need not wait for that.
        self.pool
            .in_place_scope(|completing| self.follow_in(completing, steps, limit))
    }

    fn follow_in<'s, P, T>(
        &'s self,
        completing: &rayon::Scope<'s>,
        steps: &Receiver<Step<P, T>>,
        limit: usize,
    ) -> Result<()>
    where
        P: Send + 's,
        T: Send + 's,
        F: Fn(P, BlockParts) -> Result<T> + Sync,
    {
        let mut state = State::new(limit);
        let mut failure = None;
        let mut shelf = Shelf::default();
        let mut next = steps.recv().ok();
        while let Some(step) = next.take() {
            if let Step::Frame(f, ahead) = step {
                // If decoding ahead failed, applying the frame says how.
                let ahead = ahead.and_then(|a| a.recv().ok());
                let (ahead, _share) = ahead.unzip();
                if let Err(e) = self.pool.install(|| state.apply(&f, ahead)) {
                    failure.get_or_insert(e);
                }
                next = steps.recv().ok();
                continue;
            }
            // Slices up to the next change of the reference. The scope ends when all of
            // them are done, and then it may change. Each is a task that waits for no
            // other: a thread that waits takes up other work, and could be back only
            // after decoding the quality of a whole block.
            let state = &state;
            let mut step = Some(step);
            self.pool.in_place_scope(|scope| {
                while let Some(s) = step.take() {
                    let (job, ordinal) = match s {
                        Step::Frame(..) => {
                            next = Some(s);
                            return;
                        }
                        Step::Literals(ordinal, bases) => {
                            shelf.0.insert(ordinal, Literal::Coming(bases));
                            step = steps.recv().ok();
                            continue;
                        }
                        Step::Block(job, ordinal) => (job, ordinal),
                    };
                    // Even if the block is lost, to let go of the ones before.
                    let literals = shelf.get(ordinal);
                    let ready = match &state.coverage {
                        Some(hist) => literals.map(|l| (hist, l)),
                        None => Err(failure
                            .take()
                            .unwrap_or(Error::Malformed("an earlier reference frame was damaged"))),
                    };
                    match ready {
                        Ok((hist, literals)) => {
                            let slices = BlockView::parse(&job.payload)
                                .and_then(|v| Slices::parse(v.seq, v.n_reads, self.group))
                                .map(Arc::new);
                            let hand_in = move |job: Arc<Job<P, T>>, parts| {
                                completing.spawn(move |_| {
                                    let seq = joined(parts);
                                    self.hand_in(&job, |w| w.sequence = Some(seq));
                                });
                            };
                            let slices = match slices {
                                Ok(s) => s,
                                Err(e) => {
                                    self.hand_in(&job, |w| w.sequence = Some(Err(e)));
                                    step = steps.recv().ok();
                                    continue;
                                }
                            };
                            let n = slices.list.len();
                            let parts = Arc::new(Parts::new(n));
                            if n == 0 {
                                hand_in(Arc::clone(&job), Vec::new());
                            }
                            for i in 0..n {
                                let (job, parts) = (Arc::clone(&job), Arc::clone(&parts));
                                let literals = Arc::clone(&literals);
                                let slices = Arc::clone(&slices);
                                scope.spawn(move |_| {
                                    let rf = (state.reference.reference(), hist);
                                    let part = BlockView::parse(&job.payload).and_then(|v| {
                                        let matched = self.sel.quality && is_matched(v.qual);
                                        slices.decode(v.seq, i, rf, &literals.0, matched)
                                    });
                                    drop(literals);
                                    if let Some(parts) = parts.put(i, part) {
                                        hand_in(job, parts);
                                    }
                                });
                            }
                        }
                        Err(e) => self.hand_in(&job, |w| w.sequence = Some(Err(e))),
                    }
                    step = steps.recv().ok();
                }
            });
        }
        failure.map_or(Ok(()), Err)
    }
}

/// What the thread that follows the reference is told, in file order.
enum Step<P, T> {
    /// An extend or rewrite frame, and where what is decoded of it ahead of time will
    /// arrive.
    Frame(Arc<Frame>, Option<Receiver<(Ahead, Share)>>),
    /// Literal frame `ordinal` is being decoded.
    Literals(u32, Receiver<Result<Held>>),
    /// Decode the block's sequence, with the literals of this frame.
    Block(Arc<Job<P, T>>, u32),
}

pub(crate) struct State {
    reference: ReferenceDecoder,
    /// Coverage of the reference by the chunk that extended it last. `None` before the
    /// first one, after a rewrite, and once a frame was damaged.
    coverage: Option<Histogram>,
    limit: usize,
}

impl State {
    fn new(limit: usize) -> Self {
        State {
            reference: ReferenceDecoder::new(limit),
            coverage: None,
            limit,
        }
    }

    fn apply(&mut self, f: &Frame, ahead: Option<Ahead>) -> Result<()> {
        self.coverage = None;
        if f.standalone {
            self.reference = ReferenceDecoder::new(self.limit);
        }
        match f.kind {
            FrameKind::Extend => self.coverage = Some(self.reference.extend_with(f.body(), ahead)?),
            FrameKind::Rewrite => self.reference.rewrite_with(f.body(), ahead)?,
            FrameKind::Literals => {}
        }
        Ok(())
    }
}

/// Most frames decoded ahead of the reference at once, and most bases in them unless
/// there is only one. A frame's parts each need a model and a byte a base while they are
/// decoded, and a quarter of a byte a base from then on.
const MAX_FRAMES_AHEAD: usize = 8;
const MAX_BASES_AHEAD: u64 = 1 << 29;

/// Decides which frames to decode ahead of the reference.
struct Scout {
    /// Length the reference will have, if every frame so far can be applied.
    len: u64,
    limit: u64,
    /// Frames and bases ahead now.
    out: Arc<Mutex<(usize, u64)>>,
}

/// A frame's place among those decoded ahead, given back when dropped.
struct Share(Arc<Mutex<(usize, u64)>>, u64);

impl Drop for Share {
    fn drop(&mut self) {
        if let Ok(mut out) = self.0.lock() {
            out.0 -= 1;
            out.1 -= self.1;
        }
    }
}

impl Scout {
    fn new(limit: usize) -> Self {
        Scout {
            len: 2 * PAD as u64,
            limit: limit as u64,
            out: Arc::default(),
        }
    }

    /// Take note of the next frame. `None` if it has to wait for its turn: it would not
    /// be accepted then, or too much is ahead already.
    fn admit(&mut self, f: &Frame) -> Option<Share> {
        let rewrite = f.kind == FrameKind::Rewrite;
        let Added { bases, ahead } = Ahead::size(f.body(), rewrite).ok()?;
        let before = if rewrite || f.standalone {
            2 * PAD as u64
        } else {
            self.len
        };
        self.len = before.saturating_add(bases);
        if self.len > self.limit || ahead > bases {
            return None;
        }
        let mut out = self.out.lock().ok()?;
        if out.0 >= MAX_FRAMES_AHEAD || (out.0 > 0 && out.1 + ahead > MAX_BASES_AHEAD) {
            return None;
        }
        out.0 += 1;
        out.1 += ahead;
        Some(Share(Arc::clone(&self.out), ahead))
    }
}

/// The reference as far as it has been followed by a reader that goes one frame at a
/// time and may have to do without some of them.
pub(crate) struct Follower {
    state: State,
    /// Digest of the state, or `None` after a frame that failed halfway.
    digest: Option<u64>,
}

impl Follower {
    /// Start from no reference, and build one of at most `limit` bases.
    pub(crate) fn new(limit: Option<u64>) -> Self {
        Follower {
            state: State::new(reference_limit(limit)),
            digest: Some(0),
        }
    }

    /// Apply an extend or rewrite frame. One that does not belong here is refused and
    /// changes nothing.
    pub(crate) fn apply(&mut self, frame: &Frame) -> Result<()> {
        let before = match self.digest {
            Some(d) => d,
            None if frame.standalone => 0,
            None => return Err(Error::Malformed("an earlier reference frame was damaged")),
        };
        let after = frame.follow(before)?;
        self.digest = None;
        self.state.apply(frame, None)?;
        self.digest = Some(after);
        Ok(())
    }

    /// The reference and its coverage, if it is in the state that a block needs.
    pub(crate) fn at(&self, digest: u64) -> Option<(&fqxv_shortref::Reference, &Histogram)> {
        let coverage = self.state.coverage.as_ref()?;
        (self.digest == Some(digest)).then(|| (self.state.reference.reference(), coverage))
    }
}

/// [`DecodeOptions::max_reference`] as a count.
fn reference_limit(max: Option<u64>) -> usize {
    usize::try_from(max.unwrap_or(u64::MAX)).unwrap_or(usize::MAX)
}

/// Literal frames by ordinal.
#[derive(Default)]
struct Shelf(BTreeMap<u32, Literal>);

enum Literal {
    Coming(Receiver<Result<Held>>),
    Here(Arc<Held>),
    Failed,
}

/// Decoded literal bases, and the room they take up.
struct Held(ChunkLiterals, #[allow(dead_code)] Room);

/// Limits the literal bases decoded and not yet used. The reader stops at a frame that
/// does not fit until the blocks before it have been decoded.
#[derive(Default)]
struct Budget {
    used: Mutex<u64>,
    freed: Condvar,
}

/// A share of a [`Budget`], given back when dropped.
struct Room(Arc<Budget>, u64);

impl Budget {
    /// Wait for room for `bases`. [`Chain::admit`] has made sure that the frames whose
    /// blocks are still to be read leave enough.
    fn take(self: &Arc<Self>, bases: u64) -> Room {
        let mut used = self.used.lock().expect("no panic while held");
        while *used + bases > MAX_LITERALS_WAITING_BASES {
            used = self.freed.wait(used).expect("no panic while held");
        }
        *used += bases;
        Room(Arc::clone(self), bases)
    }
}

impl Drop for Room {
    fn drop(&mut self) {
        if let Ok(mut used) = self.0.used.lock() {
            *used -= self.1;
        }
        self.0.freed.notify_all();
    }
}

impl Shelf {
    /// Wait for frame `ordinal`, dropping those before it. Its error goes to the first
    /// block that asks.
    fn get(&mut self, ordinal: u32) -> Result<Arc<Held>> {
        const FAILED: Error = Error::Malformed("the block's literal bases are damaged");
        self.0 = self.0.split_off(&ordinal);
        let l = self.0.get_mut(&ordinal).ok_or(FAILED)?;
        if let Literal::Coming(rx) = l {
            let got = rx.recv().unwrap_or(Err(FAILED));
            *l = Literal::Failed;
            *l = Literal::Here(Arc::new(got?));
        }
        match l {
            Literal::Here(l) => Ok(Arc::clone(l)),
            _ => Err(FAILED),
        }
    }
}

/// Decode a block whose reference and literals are at hand, and check it.
pub(crate) fn decode_block_against(
    view: &BlockView<'_>,
    (reference, coverage): (&fqxv_shortref::Reference, &Histogram),
    literals: &ChunkLiterals,
    group: usize,
    table: Option<&QualityTable>,
) -> Result<BlockParts> {
    let from_table = is_static(view.qual);
    // Decoded once the sequence is there, which has the lengths.
    let after = from_table || fqxv_fqzcomp::lens_elsewhere(view.qual);
    let (seq, (names, qual)) = rayon::join(
        || {
            let rf = (reference, coverage);
            let matched = is_matched(view.qual);
            decode_slices(view.seq, view.n_reads, rf, literals, group, matched)
        },
        || {
            rayon::join(
                || fqxv_tokenizer::decode(view.names),
                || match after {
                    true => Ok((Vec::new(), Vec::new())),
                    false => decode_block_quality(view.qual, &[], None),
                },
            )
        },
    );
    let ((lens, mut seq, matches), mut qual) = (seq?, qual?);
    if from_table {
        qual.1 = decode_beside(view.qual, table, &lens, &mut seq, &matches)?;
    } else if after {
        qual = decode_block_quality(view.qual, &[], Some(&lens))?;
    }
    view.finish(StreamSelection::ALL, true, names?, (lens, seq), qual)
}

/// Read lengths and bases of a slice, and where its reads match the reference.
type Part = (Vec<u32>, Vec<u8>, Matches);

/// The slices of a block, checked against its reads. Read once, and shared by the tasks
/// that decode them.
struct Slices {
    refs: BlockRefs,
    list: Vec<Slice>,
    spots: usize,
    group: usize,
}

impl Slices {
    fn parse(seq: &[u8], n_reads: usize, group: usize) -> Result<Self> {
        let (refs, list) = BlockRefs::parse(seq)?;
        if n_reads > MAX_SHARED_BLOCK_READS {
            return Err(Error::Malformed("block states too many reads"));
        }
        let spots = n_reads / group;
        if !n_reads.is_multiple_of(group) || list.len() != spots.div_ceil(SLICE_SPOTS) {
            return Err(Error::Malformed("block's slices do not match its reads"));
        }
        Ok(Slices {
            refs,
            list,
            spots,
            group,
        })
    }

    /// Decode slice `i` of the stream `seq` that this was read from.
    fn decode(
        &self,
        seq: &[u8],
        i: usize,
        (reference, coverage): (&fqxv_shortref::Reference, &Histogram),
        literals: &ChunkLiterals,
        matched: bool,
    ) -> Result<Part> {
        let (at, bases) = self.list[i].clone();
        let src = &seq[at];
        let own: Literals<'_> = literals.slice(self.refs.first_slice as usize + i)?;
        let n = SLICE_SPOTS.min(self.spots - i * SLICE_SPOTS);
        let part = fqxv_shortref::decode_slice_matched(
            reference, coverage, own, src, self.group, n, bases, matched,
        )?;
        if part.1.len() != bases {
            return Err(Error::Malformed("slice holds fewer bases than stated"));
        }
        Ok(part)
    }
}

/// The slices of a block, as they come in.
struct Parts(Mutex<(usize, Vec<Option<Result<Part>>>)>);

impl Parts {
    fn new(n: usize) -> Self {
        Parts(Mutex::new((n, (0..n).map(|_| None).collect())))
    }

    /// Put slice `i` in its place. The last one gets all of them back.
    fn put(&self, i: usize, part: Result<Part>) -> Option<Vec<Result<Part>>> {
        let mut own = self.0.lock().expect("no panic while held");
        own.1[i] = Some(part);
        own.0 -= 1;
        (own.0 == 0).then(|| std::mem::take(&mut own.1).into_iter().flatten().collect())
    }
}

/// The sequence of a block from its slices, or the first error among them.
fn joined(parts: Vec<Result<Part>>) -> SequenceHalf {
    let parts = parts.into_iter().collect::<Result<Vec<_>>>()?;
    let mut lens = Vec::with_capacity(parts.iter().map(|p| p.0.len()).sum());
    let mut seq = Vec::with_capacity(parts.iter().map(|p| p.1.len()).sum());
    let mut matches = Matches::default();
    for (l, s, m) in parts {
        lens.extend(l);
        seq.extend(s);
        matches.append(&m);
    }
    Ok((lens, seq, matches))
}

/// Decode a block's sequence against the reference, and note where they match if
/// `matched`.
pub(crate) fn decode_slices(
    seq: &[u8],
    n_reads: usize,
    rf: (&fqxv_shortref::Reference, &Histogram),
    literals: &ChunkLiterals,
    group: usize,
    matched: bool,
) -> SequenceHalf {
    let slices = Slices::parse(seq, n_reads, group)?;
    let parts = (0..slices.list.len())
        .into_par_iter()
        .map(|i| slices.decode(seq, i, rf, literals, matched))
        .collect();
    joined(parts)
}

/// [`decode_ordered`] for the shared-reference layout. `r` is just past the header, and
/// `cipher` opens an encrypted archive. `table` is the archive's quality table, if it
/// has one.
///
/// `prep(index, reads)` runs on the calling thread in block order, `finish` on the pool
/// with the decoded block, and `sink` on the calling thread, in order. At most `cap`
/// blocks are in flight, and the literal bases and names and quality of all of them are
/// decoded without waiting for the reference.
#[allow(clippy::too_many_arguments)]
pub(crate) fn decode_shared<R, P, T, Pr, F, S>(
    r: &mut R,
    pool: &rayon::ThreadPool,
    header: &Header,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
    table: Option<&QualityTable>,
    opts: &DecodeOptions,
    sel: StreamSelection,
    mut prep: Pr,
    finish: F,
    sink: S,
) -> Result<()>
where
    R: Read,
    P: Send,
    T: Send,
    Pr: FnMut(u64, u64) -> Result<P>,
    F: Fn(P, BlockParts) -> Result<T> + Sync,
    S: FnMut(T) -> Result<()>,
{
    let limit = reference_limit(opts.max_reference);
    let cap = pool.current_num_threads().max(1);
    // Quality coded from the table needs the sequence it stands beside, and so does
    // quality that stores no read lengths.
    let beside = table.is_some() || header.required_features & crate::feature::CODED_LENS != 0;
    let sequence = sel.sequence || sel.quality && beside;
    let task = &Task {
        pool,
        sel,
        sequence,
        table,
        group: usize::from(header.group_size.max(1)),
        finish,
    };
    // Without the sequence there is no reference to follow, and no thread.
    let skip = !sequence;
    std::thread::scope(|threads| {
        let (steps, received) = sync_channel(cap + MAX_LITERALS_WAITING);
        let follower = (!skip).then(|| threads.spawn(move || task.follow(&received, limit)));
        let stopped = |_| Error::Malformed("reference worker terminated");
        let mut chain = Chain::default();
        let mut blocks = 0u64;
        let budget = Arc::new(Budget::default());
        let mut scout = Scout::new(limit);
        let done = in_order(
            pool,
            || cap,
            |scope| loop {
                let payload = match read_item(r, blocks, chain.frames, skip)? {
                    None => return Ok(None),
                    Some(Item::Frame(_)) if skip => {
                        chain.frames = chain.frames.saturating_add(1);
                        continue;
                    }
                    Some(Item::Frame(payload)) => {
                        let frame = chain.admit(open_frame(payload, chain.frames, cipher)?)?;
                        let step = if frame.kind == FrameKind::Literals {
                            let (tx, rx) = sync_channel(1);
                            let ordinal = frame.ordinal;
                            let bases = chain.literals.back().map_or(0, |l| l.1);
                            let room = budget.take(bases);
                            scope.spawn(move |_| {
                                let bases = ChunkLiterals::decode(frame.body(), bases as usize);
                                let _ = tx.send(bases.map(|b| Held(b, room)).map_err(Error::from));
                            });
                            Step::Literals(ordinal, rx)
                        } else {
                            let frame = Arc::new(frame);
                            let ahead = scout.admit(&frame).map(|share| {
                                let (tx, rx) = sync_channel(1);
                                let frame = Arc::clone(&frame);
                                scope.spawn(move |_| {
                                    let rewrite = frame.kind == FrameKind::Rewrite;
                                    if let Ok(a) = Ahead::decode(frame.body(), rewrite) {
                                        let _ = tx.send((a, share));
                                    }
                                });
                                rx
                            });
                            Step::Frame(frame, ahead)
                        };
                        steps.send(step).map_err(stopped)?;
                        continue;
                    }
                    // Opened here because the lines below need what is inside.
                    Some(Item::Block(payload)) => match cipher {
                        Some(c) => c.open_block(blocks, &payload)?,
                        None => payload,
                    },
                };
                let view = BlockView::parse(&payload)?;
                let refs = match view.seq.first() {
                    Some(&SEQ_METHOD_SHARED) if !skip => Some(BlockRefs::parse(view.seq)?.0),
                    _ => None,
                };
                if let Some(refs) = &refs {
                    chain.admit_block(refs)?;
                }
                let prep = prep(blocks, view.n_reads as u64)?;
                blocks += 1;
                let (done, result) = sync_channel(1);
                let job = Arc::new(Job {
                    payload,
                    wait: Mutex::new(Waiting {
                        prep: Some(prep),
                        sequence: skip.then(|| Ok(Default::default())),
                        names: None,
                        quality: None,
                    }),
                    done,
                });
                if let Some(refs) = refs {
                    let step = Step::Block(Arc::clone(&job), refs.literals);
                    steps.send(step).map_err(stopped)?;
                } else if !skip {
                    let job = Arc::clone(&job);
                    scope.spawn(move |_| {
                        let seq = BlockView::parse(&job.payload)
                            .and_then(|v| decode_sequence_stream(v.seq, None))
                            .map(|(lens, seq)| {
                                let none = Matches::none(lens.len());
                                (lens, seq, none)
                            });
                        task.hand_in(&job, |w| w.sequence = Some(seq));
                    });
                }
                // Two tasks, not a join in one: a worker waiting for the other half would
                // take up a later block, and finish this one after it.
                let too = Arc::clone(&job);
                scope.spawn(move |_| {
                    let quality = task.quality(&too.payload);
                    task.hand_in(&too, |w| w.quality = Some(quality));
                });
                scope.spawn(move |_| {
                    let names = task.names(&job.payload);
                    task.hand_in(&job, |w| w.names = Some(names));
                });
                return Ok(Some(result));
            },
            sink,
        );
        drop(steps);
        let followed = follower.map_or(Ok(()), |f| {
            f.join()
                .unwrap_or(Err(Error::Malformed("reference worker terminated")))
        });
        done.and(followed)
    })
}
