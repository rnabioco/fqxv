//! Public decompression entry points and content-stats folding.

use super::*;
use tracing::{debug, info, instrument, trace, warn};

/// Options for a decode entry point: worker threads and, for an encrypted
/// archive, the passphrase.
///
/// Every decode entry point that used to take a bare `threads: usize` now takes
/// `impl Into<DecodeOptions>` instead, so an existing call site passing a `usize`
/// keeps compiling unchanged via the blanket [`From<usize>`] below; a caller that
/// needs to decode an encrypted archive constructs this directly.
#[derive(Debug, Clone, Default)]
pub struct DecodeOptions {
    /// Worker threads (0 = all available cores); clamped to available cores.
    pub threads: usize,
    /// Passphrase for an encrypted archive ([`crate::feature::ENCRYPTED`]).
    /// Ignored (no error) against a plain archive. Against an encrypted one,
    /// `None` surfaces [`Error::PasswordRequired`] before any block is read.
    pub password: Option<Vec<u8>>,
    /// Emit the reads of a grouped archive ([`crate::feature::GROUPED`]) in the
    /// order they are stored instead of their original one. Output then starts with
    /// the first block and nothing is spooled. Every other layout ignores this.
    pub stored_order: bool,
    /// Where a grouped archive's reads wait while their original order is restored.
    pub spool: SpoolOptions,
    /// Longest reference to build for an archive that needs one
    /// ([`crate::feature::SHARED_REFERENCE`]), in bases. A quarter of a byte each, and
    /// twice that at times. An archive that needs more is refused before the memory is
    /// taken, naming the length it needs. `None` is the format's limit, 2^32.
    pub max_reference: Option<u64>,
    /// Memory, in bytes, that blocks of long reads may take together: fewer are decoded
    /// at once if they would need more, but always one. `None` allows three quarters of
    /// what the machine and its control groups leave the process, read once at the
    /// start (Linux only; no limit elsewhere). Blocks of an
    /// encrypted archive are not limited.
    ///
    /// Of the budget, half may go to copies of the quality model, and no more
    /// than 16 GiB if none is given here. That part holds for encrypted archives too.
    pub memory: Option<u64>,
}

impl DecodeOptions {
    /// The [`Budget`] for decoding the streams `sel`. Only quality needs a large model.
    pub(crate) fn budget(&self, sel: StreamSelection) -> Budget {
        if sel.quality {
            Budget::new(self.memory)
        } else {
            Budget::UNLIMITED
        }
    }
}

impl From<usize> for DecodeOptions {
    fn from(threads: usize) -> Self {
        DecodeOptions {
            threads,
            ..DecodeOptions::default()
        }
    }
}

/// Build the archive's [`fqxv_crypt::ArchiveCipher`] from `opts.password` and the
/// header's recorded [`EncryptionHeader`] — `None` for a plain archive,
/// [`Error::PasswordRequired`] for an encrypted one with no password supplied. The only
/// way a reader should make one: how blocks are sealed depends on the layout.
pub(crate) fn cipher_for_header(
    header: &Header,
    opts: &DecodeOptions,
) -> Result<Option<fqxv_crypt::ArchiveCipher>> {
    match &header.encryption {
        Some(enc) => match &opts.password {
            Some(pw) => {
                let cipher = open_encryption(pw, enc)?;
                Ok(Some(match header.is_grouped() {
                    true => cipher.for_grouped_archive(),
                    false => cipher,
                }))
            }
            None => Err(Error::PasswordRequired),
        },
        None => Ok(None),
    }
}

/// What stands between the header and the blocks of an archive that is made of blocks,
/// and the key to it.
pub(crate) struct Opened {
    pub(crate) cipher: Option<fqxv_crypt::ArchiveCipher>,
    pub(crate) table: Option<QualityTable>,
    reference: Option<fqxv_lroverlap::Reference>,
    /// The original order of the reads, if they are stored in another.
    pub(crate) order: Option<ReadOrder>,
}

impl Opened {
    /// Read up to the first block. `r` is just past the header.
    pub(crate) fn read<R: Read>(
        r: &mut R,
        header: &Header,
        opts: &DecodeOptions,
        sel: StreamSelection,
    ) -> Result<Self> {
        let cipher = cipher_for_header(header, opts)?;
        let table = read_quality_table(r, header, cipher.as_ref())?;
        // Only sequence, and quality coded beside it, needs the whole-file reference.
        let reference =
            if header.flags & FLAG_GLOBAL_REFERENCE != 0 && !(sel.sequence || sel.quality) {
                skip_framed(r)?;
                None
            } else {
                read_reference_frame(r, header.flags, cipher.as_ref())?
            };
        let order = read_order_frame(r, header, cipher.as_ref())?;
        Ok(Opened {
            cipher,
            table,
            reference,
            order,
        })
    }

    pub(crate) fn shared(&self) -> Shared<'_> {
        Shared::new(self.reference.as_ref(), self.table.as_ref())
    }

    /// Decode the streams `sel` of every block. `finish` turns a block into its number of
    /// reads and a result on the pool; `sink` takes the results in order, on this thread.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn decode<R: Read, T: Send>(
        &self,
        r: &mut Counted<R>,
        pool: &rayon::ThreadPool,
        header: &Header,
        opts: &DecodeOptions,
        sel: StreamSelection,
        finish: impl Fn(BlockParts) -> Result<(u64, T)> + Sync,
        mut sink: impl FnMut(T) -> Result<()>,
    ) -> Result<Stats> {
        let mut stats = Stats::default();
        let mut per_block = Vec::new();
        let sink = |(reads, block): (u64, T)| {
            if let Some(o) = &self.order {
                o.check_block(stats.blocks, reads)?;
            }
            sink(block)?;
            trace!(reads, "block decoded");
            stats.reads += reads;
            stats.blocks += 1;
            per_block.push(reads);
            Ok(())
        };
        let cipher = self.cipher.as_ref();
        if header.is_shared() {
            let table = self.table.as_ref();
            let prep = |_, _| Ok(());
            let finish = |(), parts| finish(parts);
            decode_shared(
                r, pool, header, cipher, table, opts, sel, prep, finish, sink,
            )?;
        } else {
            let decode = |(i, raw): (u64, Vec<u8>)| {
                let buf = open_block_payload(&raw, cipher.map(|c| (c, i)))?;
                finish(decode_block_parts_select(&buf, self.shared(), sel)?)
            };
            decode_ordered(
                r,
                pool,
                opts.budget(sel),
                |i, raw| Ok((i, raw)),
                decode,
                sink,
            )?;
        }
        if let Some(o) = &self.order {
            o.check_complete(stats.blocks)?;
        }
        check_end(r, cipher, &per_block)?;
        Ok(stats)
    }
}

/// [`decode_grouped`], writing the reads to `writer` as FASTQ.
fn write_grouped<R: Read, W: Write>(
    r: &mut Counted<R>,
    pool: &rayon::ThreadPool,
    order: &ReadOrder,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
    opts: &DecodeOptions,
    writer: W,
) -> Result<Stats> {
    let mut w = BufWriter::new(writer);
    let mut out_bytes = 0;
    let all = StreamSelection::ALL;
    let stats = decode_grouped(r, pool, order, cipher, all, opts, |name, seq, qual| {
        out_bytes += write_fastq(&mut w, name, seq, qual)?;
        Ok(())
    })?;
    w.flush()?;
    Ok(Stats { out_bytes, ..stats })
}

/// Decode every block of a grouped archive under `sel`, then hand the reads to `emit`
/// in their original order as `(name, sequence, quality)`. `r` is just past the
/// read-order frame. Nothing is emitted until every block has been decoded and
/// checked. Returns the read and block counts.
pub(crate) fn decode_grouped<R: Read>(
    r: &mut Counted<R>,
    pool: &rayon::ThreadPool,
    order: &ReadOrder,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
    sel: StreamSelection,
    opts: &DecodeOptions,
    emit: impl FnMut(&[u8], &[u8], &[u8]) -> Result<()>,
) -> Result<Stats> {
    let mut stats = Stats::default();
    let mut restorer = Restorer::new(&opts.spool, cipher.is_some());
    let mut per_block = Vec::new();
    decode_ordered(
        r,
        pool,
        // The decoded reads wait in memory up to here.
        opts.budget(sel).less(opts.spool.memory as u64),
        |i, raw| Ok((i, raw)),
        |(i, raw)| {
            let buf = open_block_payload(&raw, cipher.map(|c| (c, i)))?;
            frame_records(
                decode_block_parts_select(&buf, Shared::default(), sel)?,
                sel,
            )
        },
        |(reads, framed)| {
            order.check_block(stats.blocks, reads)?;
            restorer.push(&framed)?;
            per_block.push(reads);
            stats.reads += reads;
            stats.blocks += 1;
            Ok(())
        },
    )?;
    order.check_complete(stats.blocks)?;
    check_end(r, cipher, &per_block)?;
    restorer.finish(order, emit)?;
    Ok(stats)
}

/// Write one record as FASTQ text, returning its size.
pub(crate) fn write_fastq<W: Write>(
    w: &mut W,
    name: &[u8],
    seq: &[u8],
    qual: &[u8],
) -> Result<u64> {
    w.write_all(b"@")?;
    w.write_all(name)?;
    w.write_all(b"\n")?;
    w.write_all(seq)?;
    w.write_all(b"\n+\n")?;
    w.write_all(qual)?;
    w.write_all(b"\n")?;
    Ok((name.len() + seq.len() + qual.len() + RECORD_FRAMING) as u64)
}

/// Decompress a `.fqxv` stream into interleaved FASTQ on `writer`.
///
/// Reads come out in their original order. For a grouped archive that means holding
/// all of them until the last block is decoded: in memory up to
/// [`SpoolOptions::memory`], then in a temporary file ([`DecodeOptions::spool`]).
/// [`DecodeOptions::stored_order`] streams such an archive instead.
///
/// For grouped archives this yields interleaved output — exactly what aligners
/// that accept interleaved paired reads want (`fqxv decompress x.fqxv | bwa mem -p`).
#[instrument(skip_all, fields(threads = tracing::field::Empty))]
pub fn decompress<R: Read, W: Write>(
    reader: R,
    writer: W,
    opts: impl Into<DecodeOptions>,
) -> Result<Stats> {
    let opts = opts.into();
    tracing::Span::current().record("threads", opts.threads);
    decompress_blocks(reader, writer, opts, None)
}

/// Takes a decoded block's FASTQ text on the worker that decoded it.
type BlockFold<'a> = &'a (dyn Fn(&[u8]) + Sync);

/// [`decompress`], which can hand each block's text to `fold` instead of writing it,
/// for a result that does not depend on the order of the blocks. Archives whose text
/// is not produced a block at a time still go to `writer`.
fn decompress_blocks<R: Read, W: Write>(
    reader: R,
    writer: W,
    opts: DecodeOptions,
    fold: Option<BlockFold<'_>>,
) -> Result<Stats> {
    let pool = build_pool_within(opts.threads, opts.memory)?;
    let batch = pool.current_num_threads().max(1);
    let mut r = Counted::new(BufReader::new(reader));
    let header = read_header(&mut r)?;
    // Whole-file globally-clustered reorder (both keep-order modes) uses a
    // distinct layout — two stream partitions and, with keep-order, a global
    // permutation — not the per-block loop below. Encryption is not supported on
    // this layout (rejected at compress time), so no cipher is needed here.
    if header.flags & FLAG_GLOBAL_REORDER != 0 {
        return decode_reordered_fastq(r, &mut [writer], &pool, &header);
    }
    let all = StreamSelection::ALL;
    let opened = Opened::read(&mut r, &header, &opts, all)?;

    debug!(
        threads = pool.current_num_threads(),
        batch,
        backend = ?fqxv_rans::Backend::detect(),
        "decompress pool ready"
    );
    if let Some(order) = opened.order.as_ref().filter(|_| !opts.stored_order) {
        let cipher = opened.cipher.as_ref();
        return write_grouped(&mut r, &pool, order, cipher, &opts, writer);
    }
    let mut w = BufWriter::new(writer);
    let used = UsedText::default();
    // With `fold`, on the worker: fold the block's text and leave nothing to write. The
    // emptied buffer still goes on to the sink, which hands it back for a later block.
    let finish = |parts| {
        let (reads, mut fastq) = fastq_of(parts, used.take())?;
        if let Some(fold) = fold {
            fold(&fastq);
            fastq.clear();
        }
        Ok((reads, fastq))
    };
    let mut out_bytes = 0;
    let stats = opened.decode(&mut r, &pool, &header, &opts, all, finish, |fastq| {
        w.write_all(&fastq)?;
        out_bytes += fastq.len() as u64;
        used.give(fastq);
        Ok(())
    })?;
    w.flush()?;
    Ok(Stats { out_bytes, ..stats })
}

/// Byte counts in four interleaved tables, so that runs of one byte do not wait on
/// each other's increments.
#[derive(Clone)]
struct ByteCounts([[u64; 256]; 4]);

impl Default for ByteCounts {
    fn default() -> Self {
        ByteCounts([[0; 256]; 4])
    }
}

impl ByteCounts {
    fn add(&mut self, bytes: &[u8]) {
        let (fours, rest) = bytes.as_chunks::<4>();
        for four in fours {
            for (table, &b) in self.0.iter_mut().zip(four) {
                table[usize::from(b)] += 1;
            }
        }
        for &b in rest {
            self.0[0][usize::from(b)] += 1;
        }
    }

    fn merge(&mut self, other: &Self) {
        for (mine, theirs) in self.0.iter_mut().zip(&other.0) {
            for (m, t) in mine.iter_mut().zip(theirs) {
                *m += t;
            }
        }
    }

    fn get(&self, byte: u8) -> u64 {
        self.0.iter().map(|table| table[usize::from(byte)]).sum()
    }
}

/// What [`ContentStats`] is made from. Tallies of parts of an archive add up in any
/// order.
#[derive(Default)]
struct Tally {
    reads: u64,
    bases: u64,
    min_len: Option<u32>,
    max_len: u32,
    seq: ByteCounts,
    qual: ByteCounts,
}

impl Tally {
    fn merge(&mut self, other: &Self) {
        self.reads += other.reads;
        self.bases += other.bases;
        self.min_len = self.min_len.into_iter().chain(other.min_len).min();
        self.max_len = self.max_len.max(other.max_len);
        self.seq.merge(&other.seq);
        self.qual.merge(&other.qual);
    }

    fn finish(&self) -> ContentStats {
        let mut stats = ContentStats {
            reads: self.reads,
            bases: self.bases,
            min_len: self.min_len.unwrap_or(0),
            max_len: self.max_len,
            a: self.seq.get(b'A'),
            c: self.seq.get(b'C'),
            g: self.seq.get(b'G'),
            t: self.seq.get(b'T'),
            n: self.seq.get(b'N'),
            ..ContentStats::default()
        };
        stats.other = self.bases - stats.a - stats.c - stats.g - stats.t - stats.n;
        for byte in 0..=u8::MAX {
            let count = self.qual.get(byte);
            let phred = usize::from(byte.saturating_sub(33)).min(QUAL_MAX - 1);
            stats.qual_sum += phred as u64 * count;
            stats.qual_hist[phred] += count;
        }
        stats
    }
}

/// A [`Write`] sink that tallies an interleaved-FASTQ stream. Fed by [`content_stats`]
/// with the decompressor's output, it reads the four-line records incrementally —
/// buffering only a line that a write cuts — so a multi-GB archive is summarized
/// without ever holding the decoded FASTQ in memory. Record lines cycle name →
/// sequence → `+` → quality; only sequence and quality are counted.
#[derive(Default)]
struct StatsSink {
    tally: Tally,
    /// Bytes of a cut line seen so far (newline excluded).
    line: Vec<u8>,
    /// Which line of the current record we are on: 0 name, 1 seq, 2 `+`, 3 qual.
    line_no: u8,
}

impl StatsSink {
    /// Tally one complete line (a trailing `\r` stripped) at the current record
    /// position, then advance to the next record line.
    fn commit_line(&mut self, line: &[u8]) {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let tally = &mut self.tally;
        match self.line_no {
            1 => {
                let len = line.len() as u32;
                tally.min_len = Some(tally.min_len.map_or(len, |m| m.min(len)));
                tally.max_len = tally.max_len.max(len);
                tally.reads += 1;
                tally.bases += line.len() as u64;
                tally.seq.add(line);
            }
            3 => tally.qual.add(line),
            _ => {} // name / `+` line: ignored
        }
        self.line_no = (self.line_no + 1) % 4;
    }
}

impl Write for StatsSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        // Text arrives in arbitrary-sized chunks; only a line cut by one is copied.
        let mut start = 0;
        for nl in memchr::memchr_iter(b'\n', buf) {
            let rest = &buf[start..nl];
            if self.line.is_empty() {
                self.commit_line(rest);
            } else {
                let mut line = std::mem::take(&mut self.line);
                line.extend_from_slice(rest);
                self.commit_line(&line);
                line.clear();
                self.line = line;
            }
            start = nl + 1;
        }
        self.line.extend_from_slice(&buf[start..]);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Compute [`ContentStats`] for an archive by decoding it in full.
///
/// This drives the ordinary [`decompress`] path, so it handles every layout (plain,
/// per-block and whole-file reorder, grouped) with no codec-specific logic and is
/// consistent with what `decompress` would emit. Blocks are tallied on the threads
/// that decode them, except in the whole-file reorder layout. Cost is O(archive) — a
/// real decode — unlike [`inspect`], which is O(row groups). `opts` matches
/// [`decompress`] (a passphrase is needed for an encrypted archive).
pub fn content_stats<R: Read>(reader: R, opts: impl Into<DecodeOptions>) -> Result<ContentStats> {
    let mut sink = StatsSink::default();
    let blocks = std::sync::Mutex::new(Tally::default());
    let fold = |text: &[u8]| {
        let mut part = StatsSink::default();
        // A block's text is whole records; writing to a tally cannot fail.
        let _ = part.write_all(text);
        blocks
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .merge(&part.tally);
    };
    // None of the statistics depend on the order of the reads.
    let opts = DecodeOptions {
        stored_order: true,
        ..opts.into()
    };
    decompress_blocks(reader, &mut sink, opts, Some(&fold))?;
    let mut tally = blocks
        .into_inner()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    tally.merge(&sink.tally);
    Ok(tally.finish())
}

/// Decompress a grouped archive, splitting reads back into `G` writers by their
/// per-spot member. `writers.len()` must equal the archive's group size.
#[instrument(skip_all, fields(threads = tracing::field::Empty, outputs = writers.len()))]
pub fn decompress_split<R: Read, W: Write>(
    reader: R,
    writers: &mut [W],
    opts: impl Into<DecodeOptions>,
) -> Result<Stats> {
    let opts = opts.into();
    tracing::Span::current().record("threads", opts.threads);
    let pool = build_pool_within(opts.threads, opts.memory)?;
    let batch = pool.current_num_threads().max(1);
    let mut r = Counted::new(BufReader::new(reader));
    let header = read_header(&mut r)?;
    let g = header.group_size as usize;
    if writers.len() != g {
        return Err(Error::Malformed(
            "output count does not match archive group size",
        ));
    }
    if header.flags & FLAG_REORDERED != 0 {
        // Grouped global-reorder archives are always `keep_order`, so the
        // permutation restores the original spot interleaving and we can
        // de-interleave into the G writers. Single-end clustered-output archives
        // (no preserved order) cannot be split. Encryption is not supported on
        // this layout (rejected at compress time).
        let global = header.flags & FLAG_GLOBAL_REORDER != 0;
        let keep_order = header.flags & FLAG_KEEP_ORDER != 0;
        if global && keep_order {
            return decode_reordered_fastq(r, writers, &pool, &header);
        }
        return Err(Error::Malformed(
            "reordered archive without preserved order: use decompress, not split",
        ));
    }

    let all = StreamSelection::ALL;
    let mut opened = Opened::read(&mut r, &header, &opts, all)?;
    // A grouped archive is single-end (`read_header`), so there is nothing to split.
    if let Some(order) = opened.order.take().filter(|_| !opts.stored_order) {
        let cipher = opened.cipher.as_ref();
        return write_grouped(&mut r, &pool, &order, cipher, &opts, &mut writers[0]);
    }
    debug!(
        threads = pool.current_num_threads(),
        batch,
        group_size = g,
        backend = ?fqxv_rans::Backend::detect(),
        "decompress-split pool ready"
    );
    let used = UsedText::default();
    let mut out_bytes = 0;
    let finish = |parts| split_fastq_of(parts, g, || used.take());
    let stats = opened.decode(&mut r, &pool, &header, &opts, all, finish, |parts| {
        for (w, part) in writers.iter_mut().zip(parts) {
            w.write_all(&part)?;
            out_bytes += part.len() as u64;
            used.give(part);
        }
        Ok(())
    })?;
    for w in writers.iter_mut() {
        w.flush()?;
    }
    Ok(Stats { out_bytes, ..stats })
}

/// Outcome of a best-effort [`decompress_recover`] run.
#[derive(Debug, Default, Clone)]
pub struct Recovery {
    /// Reads and bytes actually recovered (in the intact blocks).
    pub stats: Stats,
    /// Blocks decoded successfully.
    pub blocks_recovered: u64,
    /// Blocks skipped because their CRC failed or they would not decode. Without a footer,
    /// an encrypted archive also counts those missing between blocks that opened.
    pub blocks_skipped: u64,
    /// Reads lost to the skipped blocks (from the footer's per-group counts). Not all
    /// that is lost if [`Recovery::footer_lost`].
    pub reads_lost: u64,
    /// The archive's footer is missing, as it is when the end was cut off, or damaged.
    /// Blocks were found by scanning, so how many are missing is not known.
    pub footer_lost: bool,
    /// The recovered reads are not in their original order: the archive groups
    /// overlapping reads, and its read-order frame or its footer was damaged.
    pub order_lost: bool,
    /// Frames of a shared reference ([`crate::feature::SHARED_REFERENCE`]) that were
    /// damaged and could be repaired. Nothing is lost by these.
    pub frames_repaired: u64,
    /// Frames of a shared reference that were lost. The blocks that needed them are
    /// among those skipped.
    pub frames_lost: u64,
}

/// Decompress as much of a corrupted archive as possible, skipping bad blocks.
///
/// Blocks are independent, and the footer's row-group index gives each block's
/// absolute offset, so a corrupt block can be skipped by seeking straight to the
/// next one — one bad byte costs a single row group, not the whole archive. Each
/// skipped block is logged (with its lost read count) and reported in
/// [`Recovery`]. Output is interleaved FASTQ (as [`decompress`]).
///
/// A damaged header is read from its second copy near the end of the archive. Archives
/// written before 0.14 have none.
///
/// If the footer itself is unreadable — the common truncated-tail case, which also
/// loses the trailing blocks — recovery falls back to **scanning for the
/// per-block `BLOCK_MAGIC` sync marker**: it needs no index and resynchronizes past
/// a corrupt length prefix or a bad block, so every intact block is still
/// recovered (loss counts aren't available without the footer, so `reads_lost` is
/// 0 in that mode and [`Recovery::footer_lost`] is set). In an encrypted archive a
/// block found this way is opened by trying the positions it can have had; if nothing
/// opens at all, as with a wrong passphrase, that is an error. Only the plain layout is
/// recoverable; the globally-clustered reorder layout is all-or-nothing (its streams are mutually dependent) and
/// returns an error directing the caller to plain [`decompress`].
///
/// Sequence in a shared-reference archive needs the reference frames before it. A frame
/// with one short run of damage is rebuilt from its parity
/// ([`Recovery::frames_repaired`]). Losing one ([`Recovery::frames_lost`]) costs every
/// block that needed it. Without a footer, `reads_lost` then counts the reads of the
/// blocks that are themselves intact.
///
/// The surviving reads of a grouped archive are put back in their original order, as
/// [`decompress`] does, unless what that needs is itself damaged
/// ([`Recovery::order_lost`]).
pub fn decompress_recover<R: Read + Seek, W: Write>(
    reader: R,
    writer: W,
    opts: impl Into<DecodeOptions>,
) -> Result<Recovery> {
    let opts = opts.into();
    let pool = build_pool_within(opts.threads, opts.memory)?;
    let mut r = BufReader::new(reader);
    let (header, from_copy) = read_header_or_copy(&mut r)?;
    if from_copy {
        warn!("the header is damaged; using the copy near the end of the archive");
    }
    if header.flags & FLAG_GLOBAL_REORDER != 0 {
        return Err(Error::Malformed(
            "recover supports only the plain layout; reordered archives decode all-or-nothing",
        ));
    }
    let cipher = cipher_for_header(&header, &opts)?;
    let footer = read_footer(&mut r, &header);
    // The footer's tag is under its CRC, so an intact footer that does not authenticate
    // means the wrong passphrase (or tampering), not damage. Without this, every block
    // would be reported as corrupt and an empty file written.
    if let (Some(c), Ok(f)) = (&cipher, &footer) {
        verify_footer_tag(c, f)?;
    }
    r.seek(SeekFrom::Start(header.header_len))?;
    // Without either copy of the quality table, the blocks coded from it will not
    // decode and are skipped like any other bad block; the rest are still recovered.
    let qtable = read_quality_table(&mut r, &header, cipher.as_ref()).unwrap_or_else(|e| {
        warn!(error = %e, "quality table is damaged; blocks coded from it are lost");
        None
    });
    r.seek(SeekFrom::Start(header.frames_end()))?;
    // Likewise the whole-file long-read reference. Blocks are found by their offsets or
    // markers, so where a damaged frame ends does not matter.
    let reference =
        read_reference_frame(&mut r, header.flags, cipher.as_ref()).unwrap_or_else(|e| {
            warn!(error = %e, "long-read reference is damaged; blocks coded against it are lost");
            None
        });
    let shared = Shared::new(reference.as_ref(), qtable.as_ref());
    let order = read_order_frame(&mut r, &header, cipher.as_ref()).unwrap_or_else(|e| {
        warn!(error = %e, "read order is damaged; recovering reads in stored order");
        None
    });
    // Prefer the footer's row-group index — it carries per-group read counts, so
    // losses can be tallied exactly. If the footer is unreadable (the common
    // truncated-tail case, which also loses the trailing blocks), fall back to
    // scanning for block sync markers: that needs no index and resynchronizes past
    // a corrupt length prefix or a bad block.
    //
    let restore = order.as_ref().filter(|_| !opts.stored_order);
    if header.is_shared() {
        let (footer, cipher) = (footer.as_ref().ok(), cipher.as_ref());
        let table = qtable.as_ref();
        let mut rec = recover_shared(&mut r, &pool, &header, footer, writer, &opts, cipher, table)?;
        rec.footer_lost = footer.is_none();
        info!(
            recovered = rec.blocks_recovered,
            skipped = rec.blocks_skipped,
            reads_lost = rec.reads_lost,
            frames_repaired = rec.frames_repaired,
            frames_lost = rec.frames_lost,
            "recovery complete"
        );
        return Ok(rec);
    }
    let mut rec = match footer {
        Ok(footer)
            if footer.groups.len() == restore.map_or(footer.groups.len(), ReadOrder::blocks) =>
        {
            let mut rec = match restore {
                Some(o) => {
                    let cipher = cipher.as_ref();
                    recover_grouped(&mut r, &pool, &footer, writer, o, &opts.spool, cipher)?
                }
                None => {
                    recover_via_footer(&mut r, &pool, &footer, writer, shared, cipher.as_ref())?
                }
            };
            rec.order_lost = header.is_grouped() && restore.is_none();
            rec
        }
        Ok(_) => return Err(Error::Malformed("footer disagrees with the read order")),
        Err(footer_err) => {
            debug!(error = %footer_err, "footer unreadable; scanning for block markers");
            let (start, cipher) = (header.frames_end(), cipher.as_ref());
            let mut rec = recover_via_scan(&mut r, &pool, writer, shared, start, cipher)?;
            // The scan cannot tell which block a frame was, so it cannot place reads.
            rec.order_lost = header.is_grouped();
            rec.footer_lost = true;
            rec
        }
    };
    if opts.stored_order {
        rec.order_lost = false;
    }
    info!(
        recovered = rec.blocks_recovered,
        skipped = rec.blocks_skipped,
        reads_lost = rec.reads_lost,
        "recovery complete"
    );
    Ok(rec)
}

/// The payload of row group `i`, still sealed in an encrypted archive. It must end where
/// the next one starts: if blocks could overlap, a file of block heads would have most of
/// itself read again for each.
pub(crate) fn read_listed_block<R: Read + Seek>(
    r: &mut R,
    footer: &Footer,
    i: usize,
) -> Result<Vec<u8>> {
    let (start, end) = footer.block_bounds(i);
    r.seek(SeekFrom::Start(start))?;
    read_block(&mut r.by_ref().take(end - start), i as u64)?.ok_or(Error::Malformed(
        "row-group offset points at the terminator",
    ))
}

/// What a search for markers may still spend on checksums that do not hold, in bytes.
/// In a damaged archive those are of the damaged pieces, which together are no longer than
/// the file. A file made of markers that each claim the rest of it would cost its length
/// squared.
pub(crate) struct SearchRoom(u64);

impl SearchRoom {
    /// For a search through `len` bytes. The factor leaves room for damaged lengths.
    pub(crate) fn new(len: u64) -> Self {
        SearchRoom(len.saturating_mul(16))
    }

    /// Count a marker whose `len` bytes were read in vain.
    pub(crate) fn spend(&mut self, len: u64) -> Result<()> {
        self.0 = self.0.checked_sub(len).ok_or(Error::Malformed(
            "too many false block markers to search for blocks",
        ))?;
        Ok(())
    }
}

/// The most ordinals past the expected one that a piece found by its marker is tried at.
/// Each failure authenticates the whole piece.
pub(crate) const MAX_ORDINAL_SEARCH: u64 = 1024;

/// The ordinals of an encrypted archive's blocks, or of its reference frames, found
/// without the footer. A piece is sealed under its ordinal, which gives its nonce and
/// associated data, so no other one opens it. They are searched for forwards only, so
/// none is taken twice.
pub(crate) struct Ordinals {
    /// The lowest ordinal the next piece can have. 0 if nothing has opened.
    pub(crate) next: u64,
    /// Pieces that did not open since the last one that did.
    pub(crate) unopened: u64,
    /// Where the last piece that opened ends.
    end: u64,
    /// What may still be spent on ordinals other than the expected one.
    room: SearchRoom,
}

impl Ordinals {
    /// For a search through the `len` bytes of a file from `start`.
    pub(crate) fn new(start: u64, len: u64) -> Self {
        Ordinals {
            next: 0,
            unopened: 0,
            end: start,
            room: SearchRoom::new(len),
        }
    }

    /// Open a piece of `len` bytes at `at` with `attempt`, which is given an ordinal.
    /// Returns what it made, the ordinal, and how many ordinals were passed over to reach
    /// it.
    pub(crate) fn open<T>(
        &mut self,
        at: u64,
        len: u64,
        mut attempt: impl FnMut(u64) -> Option<T>,
    ) -> Option<(T, u64, u64)> {
        // Lost pieces take up room, so the more of it lies between the last piece that
        // opened and this one, the further this one is searched. One that opens nowhere
        // thereby leaves enough to search for those after it.
        let between = at.saturating_sub(self.end) / len.max(1);
        let reach = between
            .saturating_mul(4)
            .saturating_add(16)
            .min(MAX_ORDINAL_SEARCH);
        for passed in 0..=reach {
            // The expected one comes to once through the file, so it is free.
            if passed > 0 && self.room.spend(len).is_err() {
                break;
            }
            let ordinal = self.next + passed;
            if let Some(opened) = attempt(ordinal) {
                self.next = ordinal + 1;
                self.unopened = 0;
                self.end = at + len;
                return Some((opened, ordinal, passed));
            }
        }
        self.unopened += 1;
        None
    }
}

/// [`recover_via_footer`] for a grouped archive: the surviving blocks' reads, in
/// original order.
fn recover_grouped<R: Read + Seek, W: Write>(
    r: &mut BufReader<R>,
    pool: &rayon::ThreadPool,
    footer: &Footer,
    writer: W,
    order: &ReadOrder,
    spool: &SpoolOptions,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Recovery> {
    let mut rec = Recovery::default();
    let mut restorer = Restorer::new(spool, cipher.is_some());
    for (i, &(off, read_count)) in footer.groups.iter().enumerate() {
        let payload = read_listed_block(r, footer, i);
        let i = i as u64;
        let outcome = payload.and_then(|payload| {
            let payload = open_block_payload(&payload, cipher.map(|c| (c, i)))?;
            let framed = pool.install(|| {
                let parts = decode_block_parts(&payload, Shared::default())?;
                frame_records(parts, StreamSelection::ALL)
            })?;
            order.check_block(i, framed.0)?;
            Ok(framed)
        });
        match outcome {
            Ok((reads, framed)) => {
                restorer.push(&framed)?;
                rec.stats.reads += reads;
                rec.stats.blocks += 1;
                rec.blocks_recovered += 1;
            }
            Err(e) => {
                warn!(block = i, off, reads_lost = read_count, error = %e, "skipping corrupt block");
                restorer.skip();
                rec.blocks_skipped += 1;
                rec.reads_lost += u64::from(read_count);
            }
        }
    }
    let mut w = BufWriter::new(writer);
    restorer.finish(order, |name, seq, qual| {
        rec.stats.out_bytes += write_fastq(&mut w, name, seq, qual)?;
        Ok(())
    })?;
    w.flush()?;
    Ok(rec)
}

/// Footer-driven recovery: seek to each row group's block via the index and skip
/// any that won't decode. Per-group read counts make loss accounting exact.
fn recover_via_footer<R: Read + Seek, W: Write>(
    r: &mut BufReader<R>,
    pool: &rayon::ThreadPool,
    footer: &Footer,
    writer: W,
    shared: Shared<'_>,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Recovery> {
    let mut rec = Recovery::default();
    let mut w = BufWriter::new(writer);
    for (i, &(off, read_count)) in footer.groups.iter().enumerate() {
        // read_block checks the marker, bounds the length, and verifies the CRC;
        // any failure — bad marker/CRC, truncation, a decrypt failure, or a
        // decode error — drops just this group.
        let outcome = read_listed_block(r, footer, i).and_then(|payload| {
            let buf = open_block_payload(&payload, cipher.map(|c| (c, i as u64)))?;
            pool.install(|| decode_block(&buf, shared))
        });
        match outcome {
            Ok((reads, fastq)) => {
                w.write_all(&fastq)?;
                rec.stats.reads += reads;
                rec.stats.blocks += 1;
                rec.stats.out_bytes += fastq.len() as u64;
                rec.blocks_recovered += 1;
            }
            Err(e) => {
                warn!(block = i, off, reads_lost = read_count, error = %e, "skipping corrupt block");
                rec.blocks_skipped += 1;
                rec.reads_lost += read_count as u64;
            }
        }
    }
    w.flush()?;
    Ok(rec)
}

/// Footer-independent recovery: scan the block region for `BLOCK_MAGIC` and decode
/// every frame that validates, resynchronizing past corruption or a lost index — so
/// a truncated tail (which takes the footer with it) or a corrupt length prefix no
/// longer strands the blocks after it.
///
/// Reads the block region (header..EOF) into memory to scan it; recovery is an
/// exceptional break-glass operation, so the transient copy is worth the
/// simplicity. Without the footer there are no per-group read counts, so
/// `reads_lost` stays 0 — the recovered counts are still reported, and
/// `blocks_skipped` counts frames whose CRC passed but which would not decode. With
/// `cipher`, it also counts the blocks that are known to be missing from the ordinals of
/// those that opened.
fn recover_via_scan<R: Read + Seek, W: Write>(
    r: &mut BufReader<R>,
    pool: &rayon::ThreadPool,
    writer: W,
    shared: Shared<'_>,
    blocks_start: u64,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Recovery> {
    // Past the archive's own header, not the ext-empty constant, and past the
    // quality table's frames: a header that carries an extension region is longer,
    // and starting the scan short of the block region would put stray bytes in
    // front of the first frame, a table's among them.
    r.seek(SeekFrom::Start(blocks_start))?;
    let mut region = Vec::new();
    r.read_to_end(&mut region)?;

    let mut room = SearchRoom::new(region.len() as u64);
    let mut rec = Recovery::default();
    let mut w = BufWriter::new(writer);
    let mut pos = 0usize;
    let mut idx = 0u64;
    let mut ordinals = Ordinals::new(0, region.len() as u64);
    let mut missing = 0u64;
    while pos < region.len() {
        let Some(rel) = find_block_marker(&region[pos..]) else {
            break;
        };
        let m = pos + rel;
        match read_frame_at(&region, m, &mut room)? {
            Some((len, payload)) => {
                pos = m + FRAME_HEAD_LEN + len; // past this frame (validated to fit)
                let at = (pos - len) as u64;
                let payload = match cipher {
                    None => {
                        idx += 1;
                        Cow::Borrowed(payload)
                    }
                    Some(c) => {
                        let open = |n| c.open_block(n, payload).ok();
                        let Some((plain, ordinal, passed)) = ordinals.open(at, len as u64, open)
                        else {
                            debug!(off = m, "scan: block does not open");
                            continue;
                        };
                        if passed > 0 {
                            warn!(
                                block = ordinal,
                                missing = passed,
                                "scan: blocks before are lost"
                            );
                        }
                        missing += passed;
                        idx = ordinal + 1;
                        Cow::Owned(plain)
                    }
                };
                match pool.install(|| decode_block(&payload, shared)) {
                    Ok((reads, fastq)) => {
                        w.write_all(&fastq)?;
                        rec.stats.reads += reads;
                        rec.stats.blocks += 1;
                        rec.stats.out_bytes += fastq.len() as u64;
                        rec.blocks_recovered += 1;
                    }
                    Err(e) => {
                        warn!(block = idx - 1, off = m, error = %e, "scan: frame CRC ok but won't decode");
                        rec.blocks_skipped += 1;
                    }
                }
            }
            // Terminator, bad length, short frame, or a false-positive marker:
            // resync one byte on and keep scanning.
            None => pos = m + 1,
        }
    }
    // Every block is sealed, so one that is there and does not open was tried with the
    // wrong key. Nothing has been written.
    if cipher.is_some() && ordinals.next == 0 && ordinals.unopened > 0 {
        return Err(fqxv_crypt::Error::Open.into());
    }
    rec.blocks_skipped += missing + ordinals.unopened;
    w.flush()?;
    Ok(rec)
}

/// First `BLOCK_MAGIC` occurrence in `buf`, if any.
fn find_block_marker(buf: &[u8]) -> Option<usize> {
    buf.windows(BLOCK_MAGIC.len())
        .position(|w| w == BLOCK_MAGIC)
}

/// If a valid data-block frame starts at `region[m]`, return its payload length
/// and the CRC-verified payload slice. `None` for the terminator (`len == 0`), a
/// bad/oversized length, a frame that runs past the buffer, or a CRC mismatch —
/// i.e. a false-positive marker or a corrupt frame. An error if checksums that do not
/// hold have used up `room`.
fn read_frame_at<'a>(
    region: &'a [u8],
    m: usize,
    room: &mut SearchRoom,
) -> Result<Option<(usize, &'a [u8])>> {
    let head = region.get(m..m + FRAME_HEAD_LEN).and_then(parse_frame_head);
    let Some((len, expected)) = head.filter(|h| (1..=MAX_BLOCK_PAYLOAD).contains(&h.0)) else {
        return Ok(None);
    };
    let body = m + FRAME_HEAD_LEN;
    let Some(payload) = region.get(body..body + len as usize) else {
        return Ok(None);
    };
    if !crc_holds(crc32c(payload), expected) {
        room.spend(len)?;
        return Ok(None);
    }
    Ok(Some((len as usize, payload)))
}

#[cfg(test)]
mod stats_tests {
    use super::*;

    #[test]
    fn a_tally_does_not_depend_on_how_the_text_is_cut() {
        let text = b"@a\nACGTNacgt.R\n+\n!\"#IJK~~~!!\r\n@b\n\n+\n\n@c\nGGGGG\r\n+\nFFFFF\n";
        let tally = |chunk: usize| {
            let mut sink = StatsSink::default();
            for part in text.chunks(chunk) {
                sink.write_all(part).unwrap();
            }
            sink.tally.finish()
        };
        let whole = tally(text.len());
        assert_eq!((whole.reads, whole.bases), (3, 16));
        assert_eq!((whole.min_len, whole.max_len), (0, 11));
        assert_eq!(
            (whole.a, whole.c, whole.g, whole.t, whole.n, whole.other),
            (1, 1, 6, 1, 1, 6)
        );
        assert_eq!(whole.qual_hist[0], 3);
        assert_eq!(whole.qual_hist[93], 3);
        assert_eq!(whole.qual_sum, 1 + 2 + 40 + 41 + 42 + 3 * 93 + 5 * 37);
        for chunk in 1..text.len() {
            assert_eq!(tally(chunk), whole, "chunks of {chunk}");
        }
    }
}
