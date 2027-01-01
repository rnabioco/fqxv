//! Recovering what can be recovered from a damaged shared-reference archive.
//!
//! A block needs the reference in the state its writer had, so losing an extend or
//! rewrite frame loses every later block that is coded against the reference, up to a
//! standalone frame. Losing a frame of literals loses the blocks of its chunk. Parity
//! rebuilds a frame with one short run of damage. A block coded without the reference
//! needs nothing but itself.

use super::*;
use fqxv_shortref::ChunkLiterals;
use rayon::prelude::*;
use std::collections::VecDeque;
use std::sync::Arc;
use tracing::{debug, warn};

/// A frame of literals that blocks still to come may ask for.
struct Shelved {
    ordinal: u32,
    bases: u64,
    /// Decoded when the first block asks.
    frame: Option<Frame>,
    decoded: Option<Arc<ChunkLiterals>>,
}

/// A block that has all it needs.
struct Pending {
    index: u64,
    reads: u64,
    payload: Vec<u8>,
    /// The state of the reference it is coded against, and its literals.
    against: Option<(u64, Arc<ChunkLiterals>)>,
}

/// Decodes the frames and blocks that are left, in file order.
struct Salvage<'a, W: Write> {
    w: BufWriter<W>,
    pool: &'a rayon::ThreadPool,
    group: usize,
    /// The quality table, for blocks whose quality is coded from it.
    table: Option<&'a QualityTable>,
    follower: Follower,
    shelf: VecDeque<Shelved>,
    /// Blocks to decode together, all in the reference's present state.
    pending: Vec<Pending>,
    rec: Recovery,
}

impl<W: Write> Salvage<'_, W> {
    /// Take in a frame. Only a limit on memory is an error: a frame that cannot be used
    /// shows in the blocks that needed it.
    fn frame(&mut self, frame: Frame) -> Result<()> {
        let ordinal = frame.ordinal;
        if frame.kind == FrameKind::Literals {
            let bases = match frame.literal_bases() {
                Ok(n) => n,
                Err(e) => {
                    warn!(frame = ordinal, error = %e, "skipping reference frame");
                    return Ok(());
                }
            };
            // A reader need not hold more than this. The oldest has the least chance of
            // still being needed.
            while self.shelf.len() >= MAX_LITERALS_WAITING
                || self.shelf.iter().map(|s| s.bases).sum::<u64>() + bases
                    > MAX_LITERALS_WAITING_BASES
            {
                self.shelf.pop_front();
            }
            self.shelf.push_back(Shelved {
                ordinal,
                bases,
                frame: Some(frame),
                decoded: None,
            });
            return Ok(());
        }
        self.flush()?;
        let (pool, follower) = (self.pool, &mut self.follower);
        match pool.install(|| follower.apply(&frame)) {
            Err(e @ Error::Shortref(fqxv_shortref::Error::ReferenceLimit { .. })) => Err(e),
            Err(e) => {
                warn!(frame = ordinal, error = %e, "skipping reference frame");
                Ok(())
            }
            Ok(()) => Ok(()),
        }
    }

    fn literals(&mut self, ordinal: u32) -> Result<Arc<ChunkLiterals>> {
        const LOST: Error = Error::Malformed("the block's literal bases are damaged");
        while self.shelf.front().is_some_and(|s| s.ordinal < ordinal) {
            self.shelf.pop_front();
        }
        let s = self.shelf.iter_mut().find(|s| s.ordinal == ordinal);
        let s = s.ok_or(LOST)?;
        if let Some(f) = s.frame.take() {
            let pool = self.pool;
            let bases = pool.install(|| ChunkLiterals::decode(f.body(), s.bases as usize))?;
            s.decoded = Some(Arc::new(bases));
        }
        s.decoded.clone().ok_or(LOST)
    }

    /// Take in a block. `reads` is how many it has, if the footer says.
    fn block(&mut self, index: u64, reads: Option<u32>, payload: Result<Vec<u8>>) -> Result<()> {
        let mut reads = u64::from(reads.unwrap_or(0));
        let ready = payload.and_then(|payload| {
            let view = BlockView::parse(&payload)?;
            reads = reads.max(view.n_reads as u64);
            let against = if view.seq.first() == Some(&SEQ_METHOD_SHARED) {
                let refs = BlockRefs::parse(view.seq)?.0;
                if self.follower.at(refs.digest).is_none() {
                    return Err(Error::Malformed(
                        "a reference frame that the block needs is damaged",
                    ));
                }
                Some((refs.digest, self.literals(refs.literals)?))
            } else {
                None
            };
            Ok(Pending {
                index,
                reads,
                payload,
                against,
            })
        });
        match ready {
            Ok(p) => self.pending.push(p),
            Err(e) => self.lose(index, reads, &e),
        }
        if self.pending.len() >= self.pool.current_num_threads().max(1) {
            self.flush()?;
        }
        Ok(())
    }

    fn lose(&mut self, block: u64, reads: u64, e: &Error) {
        warn!(block, reads_lost = reads, error = %e, "skipping block");
        self.rec.blocks_skipped += 1;
        self.rec.reads_lost += reads;
    }

    /// Decode and write the blocks waiting. Must happen before the reference changes.
    fn flush(&mut self) -> Result<()> {
        let pending = std::mem::take(&mut self.pending);
        let (follower, group, table) = (&self.follower, self.group, self.table);
        let decode = |p: &Pending| {
            let parts = match &p.against {
                Some((digest, literals)) => {
                    let reference = follower.at(*digest).ok_or(Error::Malformed(
                        "a reference frame that the block needs is damaged",
                    ))?;
                    let view = BlockView::parse(&p.payload)?;
                    decode_block_against(&view, reference, literals, group, table)?
                }
                None => decode_block_parts(&p.payload, Shared::new(None, table))?,
            };
            fastq_of(parts, Vec::new())
        };
        let decoded: Vec<_> = self
            .pool
            .install(|| pending.par_iter().map(decode).collect());
        for (p, out) in pending.iter().zip(decoded) {
            match out {
                Ok((reads, fastq)) => {
                    self.w.write_all(&fastq)?;
                    self.rec.stats.reads += reads;
                    self.rec.stats.blocks += 1;
                    self.rec.stats.out_bytes += fastq.len() as u64;
                    self.rec.blocks_recovered += 1;
                }
                Err(e) => self.lose(p.index, p.reads, &e),
            }
        }
        Ok(())
    }
}

/// [`decompress_recover`] for this layout. With `footer`, every frame and block is found
/// where it is listed. Without it, they are found by their markers.
#[allow(clippy::too_many_arguments)]
pub(crate) fn recover_shared<R: Read + Seek, W: Write>(
    r: &mut BufReader<R>,
    pool: &rayon::ThreadPool,
    header: &Header,
    footer: Option<&Footer>,
    writer: W,
    opts: &DecodeOptions,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
    table: Option<&QualityTable>,
) -> Result<Recovery> {
    let mut s = Salvage {
        w: BufWriter::new(writer),
        pool,
        group: usize::from(header.group_size.max(1)),
        table,
        follower: Follower::new(opts.max_reference),
        shelf: VecDeque::new(),
        pending: Vec::new(),
        rec: Recovery::default(),
    };
    match footer {
        Some(footer) => by_footer(&mut s, r, footer, cipher)?,
        None => by_markers(&mut s, r, header.frames_end(), cipher)?,
    }
    s.flush()?;
    s.w.flush()?;
    Ok(s.rec)
}

fn by_footer<R: Read + Seek, W: Write>(
    s: &mut Salvage<'_, W>,
    r: &mut BufReader<R>,
    footer: &Footer,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<()> {
    let frames = footer.frames.as_deref().unwrap_or(&[]);
    let mut frames = (0u32..).zip(frames).peekable();
    for (i, &(at, reads)) in (0u64..).zip(&footer.groups) {
        while let Some((n, f)) = frames.next_if(|(_, f)| f.offset < at) {
            let read = read_listed_frame(r, f).and_then(|read| {
                let (payload, repaired) = match read {
                    Listed::Intact(p) => (p, false),
                    Listed::Repaired(p) => (p, true),
                };
                let frame = Frame::parse(open_frame(payload, n, cipher)?)?;
                if frame.ordinal != n {
                    return Err(Error::Malformed("reference frame out of order"));
                }
                Ok((frame, repaired))
            });
            match read {
                Ok((frame, repaired)) => {
                    s.rec.frames_repaired += u64::from(repaired);
                    s.frame(frame)?;
                }
                Err(e) => {
                    warn!(frame = n, error = %e, "reference frame lost");
                    s.rec.frames_lost += 1;
                }
            }
        }
        let payload = read_listed_block(r, footer, i as usize).and_then(|p| match cipher {
            Some(c) => Ok(c.open_block(i, &p)?),
            None => Ok(p),
        });
        s.block(i, Some(reads), payload)?;
    }
    Ok(())
}

fn by_markers<R: Read + Seek, W: Write>(
    s: &mut Salvage<'_, W>,
    r: &mut BufReader<R>,
    start: u64,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<()> {
    let end = r.seek(SeekFrom::End(0))?;
    let mut scan = Scan {
        r,
        end,
        pos: start,
        window: Vec::new(),
        window_at: start,
        room: SearchRoom::new(end.saturating_sub(start)),
    };
    // Frames found, and how many there must have been.
    let (mut found, mut expected) = (0u64, 0u64);
    // Blocks and frames are each numbered from 0. Without a cipher only `next` is used, to
    // count the blocks.
    let len = end.saturating_sub(start);
    let (mut blocks, mut frames) = (Ordinals::new(start, len), Ordinals::new(start, len));
    while let Some(piece) = scan.next()? {
        // The scan is now past the piece, and past its head.
        let end = scan.pos;
        match piece {
            Piece::Block(payload) => {
                let (payload, index) = match cipher {
                    None => {
                        blocks.next += 1;
                        (payload, blocks.next - 1)
                    }
                    Some(c) => {
                        let open = |n| c.open_block(n, &payload).ok();
                        let len = payload.len() as u64;
                        let Some((plain, index, passed)) = blocks.open(end - len, len, open) else {
                            debug!("block does not open");
                            continue;
                        };
                        if passed > 0 {
                            warn!(block = index, missing = passed, "blocks before are lost");
                            s.rec.blocks_skipped += passed;
                        }
                        (plain, index)
                    }
                };
                let refs = BlockView::parse(&payload)
                    .ok()
                    .filter(|v| v.seq.first() == Some(&SEQ_METHOD_SHARED))
                    .and_then(|v| BlockRefs::parse(v.seq).ok());
                if let Some((refs, _)) = refs {
                    expected = expected.max(u64::from(refs.literals) + 1);
                }
                s.block(index, None, Ok(payload))?;
            }
            Piece::Frame(payload, repaired) => {
                let frame = match cipher {
                    None => Frame::parse(payload),
                    Some(c) => {
                        let open = |n| {
                            let n = u32::try_from(n).ok()?;
                            c.open_shared_frame(n, &payload).ok()
                        };
                        let len = payload.len() as u64;
                        let Some((plain, n, _)) = frames.open(end - len, len, open) else {
                            debug!("reference frame does not open");
                            continue;
                        };
                        Frame::parse(plain).and_then(|f| {
                            if u64::from(f.ordinal) != n {
                                return Err(Error::Malformed("reference frame out of order"));
                            }
                            Ok(f)
                        })
                    }
                };
                match frame {
                    Ok(frame) => {
                        found += 1;
                        expected = expected.max(u64::from(frame.ordinal) + 1);
                        s.rec.frames_repaired += u64::from(repaired);
                        s.frame(frame)?;
                    }
                    Err(e) => warn!(error = %e, "skipping reference frame"),
                }
            }
        }
    }
    // Nothing opened at all: the wrong key, and nothing has been written.
    let unopened = blocks.unopened + frames.unopened;
    if cipher.is_some() && blocks.next + frames.next == 0 && unopened > 0 {
        return Err(fqxv_crypt::Error::Open.into());
    }
    s.rec.blocks_skipped += blocks.unopened;
    s.rec.frames_lost = expected.saturating_sub(found);
    Ok(())
}

/// Finds blocks and frames by their markers.
struct Scan<'a, R> {
    r: &'a mut BufReader<R>,
    end: u64,
    /// Where to look next.
    pos: u64,
    /// Part of the file, and where it starts.
    window: Vec<u8>,
    window_at: u64,
    /// Shared by the pieces that turn out not to be whole.
    room: SearchRoom,
}

enum Piece {
    Block(Vec<u8>),
    /// A frame's payload, and whether it had to be repaired.
    Frame(Vec<u8>, bool),
}

impl<R: Read + Seek> Scan<'_, R> {
    const WINDOW: u64 = 1 << 20;

    /// Move to the next marker, if there is one.
    fn find(&mut self) -> Result<bool> {
        let is_marker = |m: &[u8]| m == BLOCK_MAGIC || m == FRAME_MAGIC;
        loop {
            let from = (self.pos - self.window_at) as usize;
            let rest = self.window.get(from..).unwrap_or(&[]);
            if let Some(i) = rest.windows(4).position(is_marker) {
                self.pos += i as u64;
                return Ok(true);
            }
            // A marker may straddle the end.
            let searched = self.window_at + (self.window.len() as u64).saturating_sub(3);
            self.pos = self.pos.max(searched);
            if self.pos + 4 > self.end {
                return Ok(false);
            }
            self.window_at = self.pos;
            self.window = self.read(self.pos, Self::WINDOW.min(self.end - self.pos))?;
            if self.window.len() < 4 {
                return Ok(false);
            }
        }
    }

    /// At most `len` bytes from `at`.
    fn read(&mut self, at: u64, len: u64) -> Result<Vec<u8>> {
        self.r.seek(SeekFrom::Start(at))?;
        let mut out = Vec::new();
        self.r.by_ref().take(len).read_to_end(&mut out)?;
        Ok(out)
    }

    /// The next piece that is whole or can be made so.
    fn next(&mut self) -> Result<Option<Piece>> {
        while self.find()? {
            if let Some((piece, len)) = self.piece()? {
                self.pos += len;
                return Ok(Some(piece));
            }
            self.pos += 1;
        }
        Ok(None)
    }

    /// The piece at the marker, and its length on disk.
    fn piece(&mut self) -> Result<Option<(Piece, u64)>> {
        let head = self.read(self.pos, FRAME_HEAD as u64)?;
        let is_frame = head.starts_with(&FRAME_MAGIC);
        let (head_len, max) = match is_frame {
            true => (FRAME_HEAD as u64, MAX_FRAME_PAYLOAD),
            false => (FRAME_HEAD_LEN as u64, MAX_BLOCK_PAYLOAD),
        };
        let mut c = Cursor::new(&head);
        let (Ok(_), Ok(len), Ok(crc)) = (c.u32(), c.u64(), c.u32()) else {
            return Ok(None);
        };
        // The terminator has no length.
        if len == 0 || len > max || self.pos + head_len + len > self.end {
            return Ok(None);
        }
        let body = self.pos + head_len;
        let mut payload = self.read(body, len)?;
        let whole = crc_holds(crc32c(&payload), crc);
        if !is_frame && whole {
            return Ok(Some((Piece::Block(payload), head_len + len)));
        }
        if !is_frame {
            self.room.spend(len)?;
            return Ok(None);
        }
        if whole {
            return Ok(Some((Piece::Frame(payload, false), head_len + len)));
        }
        let parity = self.read(body + len, parity_len(len))?;
        let whole = payload.len() as u64 == len && repair(&mut payload, &parity, crc);
        if !whole {
            self.room.spend(len)?;
            return Ok(None);
        }
        Ok(Some((Piece::Frame(payload, true), head_len + len)))
    }
}
