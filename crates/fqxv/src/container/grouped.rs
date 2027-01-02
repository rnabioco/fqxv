//! The grouped long-read layout: overlapping reads share a block, wherever they
//! were in the file.
//!
//! A block can only save what its own reads have in common, and at ordinary coverage
//! consecutive long reads have almost nothing in common. This layout chooses the
//! reads of each block by overlap ([`Sketch`]) and otherwise writes the plain layout.
//! Within a block reads keep their file order, so one block number per read, in the
//! read-order frame ahead of the first block, is enough to restore the original
//! order: read `i` is the next unread one of block `order[i]`.
//!
//! Both sides need the whole file before they can finish, which is what [`Spool`] is
//! for. Neither holds more than the blocks being coded in memory besides that.

use super::*;
use std::sync::atomic::{AtomicU64, Ordering};
use tracing::{debug, info, warn};

// --- read order -------------------------------------------------------------------

/// Which block each read is in.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ReadOrder {
    block: Vec<u16>,
    /// Reads per block.
    counts: Vec<u32>,
}

/// Most reads the frame may declare per byte it occupies. Blocks are about equally
/// full, so a read costs a good fraction of a bit; a writer that would exceed this
/// does not group, and a reader can bound its allocations by the frame's size.
const MAX_READS_PER_ORDER_BYTE: usize = 512;

impl ReadOrder {
    /// `blocks` lists the reads of each block; together they are `0..n`.
    fn new(blocks: &[Vec<u32>], n: usize) -> Self {
        let mut block = vec![0u16; n];
        for (b, reads) in blocks.iter().enumerate() {
            for &r in reads {
                block[r as usize] = b as u16;
            }
        }
        ReadOrder {
            block,
            counts: blocks.iter().map(|b| b.len() as u32).collect(),
        }
    }

    pub(crate) fn reads(&self) -> usize {
        self.block.len()
    }

    pub(crate) fn blocks(&self) -> usize {
        self.counts.len()
    }

    fn digest(&self) -> u64 {
        let mut h = Xxh3::new();
        for b in &self.block {
            h.update(&b.to_le_bytes());
        }
        h.digest()
    }

    /// `[4 blocks][8 reads][8 xxh3-64][4 len][low bytes, rANS][high bytes, rANS]`,
    /// the high bytes only above 256 blocks. `None` if it breaks
    /// [`MAX_READS_PER_ORDER_BYTE`].
    fn encode(&self) -> Result<Option<Vec<u8>>> {
        let plane = |shift: u32| -> Result<Vec<u8>> {
            let bytes: Vec<u8> = self.block.iter().map(|&b| (b >> shift) as u8).collect();
            Ok(fqxv_rans::encode(&bytes, fqxv_rans::Order::Zero)?)
        };
        let low = plane(0)?;
        let mut out = Vec::new();
        out.extend_from_slice(&(self.blocks() as u32).to_le_bytes());
        out.extend_from_slice(&(self.reads() as u64).to_le_bytes());
        out.extend_from_slice(&self.digest().to_le_bytes());
        out.extend_from_slice(&(low.len() as u32).to_le_bytes());
        out.extend_from_slice(&low);
        if self.blocks() > 256 {
            out.extend_from_slice(&plane(8)?);
        }
        Ok((self.reads() <= out.len() * MAX_READS_PER_ORDER_BYTE).then_some(out))
    }

    pub(crate) fn decode(buf: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(buf);
        let n_blocks = c.u32()? as usize;
        let n = usize::try_from(c.u64()?).unwrap_or(usize::MAX);
        let digest = c.u64()?;
        if !(2..=1 << 16).contains(&n_blocks)
            || n < n_blocks
            || n > buf.len().saturating_mul(MAX_READS_PER_ORDER_BYTE)
        {
            return Err(Error::Malformed("read order: counts out of range"));
        }
        let plane = |src: &[u8]| -> Result<Vec<u8>> {
            let bytes = fqxv_rans::decode_bounded(src, n)?;
            if bytes.len() != n {
                return Err(Error::Malformed("read order: wrong number of reads"));
            }
            Ok(bytes)
        };
        let mut block: Vec<u16> = plane(c.slice_u32()?)?.into_iter().map(u16::from).collect();
        if n_blocks > 256 {
            for (b, high) in block.iter_mut().zip(plane(c.rest())?) {
                *b |= u16::from(high) << 8;
            }
        } else if !c.rest().is_empty() {
            return Err(Error::Malformed("read order: trailing bytes"));
        }
        let mut counts = vec![0u32; n_blocks];
        for &b in &block {
            *counts
                .get_mut(usize::from(b))
                .ok_or(Error::Malformed("read order: block out of range"))? += 1;
        }
        let order = ReadOrder { block, counts };
        if order.counts.contains(&0) {
            return Err(Error::Malformed("read order: empty block"));
        }
        if order.digest() != digest {
            return Err(Error::Corrupt {
                what: "read order digest".to_string(),
            });
        }
        Ok(order)
    }

    /// Check a decoded block's read count against the order frame.
    pub(crate) fn check_block(&self, block: u64, reads: u64) -> Result<()> {
        let expected = usize::try_from(block).ok().and_then(|b| self.counts.get(b));
        if expected.map(|&c| u64::from(c)) != Some(reads) {
            return Err(Error::Malformed(
                "block read count disagrees with the read order",
            ));
        }
        Ok(())
    }

    /// Check that `blocks` blocks were all there are.
    pub(crate) fn check_complete(&self, blocks: u64) -> Result<()> {
        if blocks != self.blocks() as u64 {
            return Err(Error::Truncated);
        }
        Ok(())
    }

    /// The original index of every read, block by block.
    pub(crate) fn positions(&self) -> Vec<Vec<u64>> {
        let mut at: Vec<Vec<u64>> = self
            .counts
            .iter()
            .map(|&c| Vec::with_capacity(c as usize))
            .collect();
        for (i, &b) in self.block.iter().enumerate() {
            at[usize::from(b)].push(i as u64);
        }
        at
    }
}

/// Read the read-order frame if the archive has one. `r` is just past the header.
/// `cipher` is `Some` for an encrypted archive, whose frame is sealed.
pub(crate) fn read_order_frame<R: Read>(
    r: &mut R,
    header: &Header,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Option<ReadOrder>> {
    if !header.is_grouped() {
        return Ok(None);
    }
    let bytes = read_framed(r, "read order")?;
    let bytes = match cipher {
        Some(c) => c.open_order_frame(&bytes)?,
        None => bytes,
    };
    Ok(Some(ReadOrder::decode(&bytes)?))
}

/// Decode the read-order frame of a grouped archive, fetched by
/// [`Index::read_order_range`]: the row group each read is in, in original order.
/// Read `i` is the next unread one of its group.
pub fn decode_read_order(coded: &[u8]) -> Result<Vec<u32>> {
    let order = ReadOrder::decode(coded)?;
    Ok(order.block.iter().map(|&b| u32::from(b)).collect())
}

// --- restoring the order ----------------------------------------------------------

/// Decoded blocks waiting to be merged back into the original read order.
pub(crate) struct Restorer {
    spool: SpoolWriter,
    /// Where each block starts, `None` for one that could not be decoded.
    start: Vec<Option<u64>>,
}

/// Record framing within the spool: three `u32` lengths, then the fields.
const RECORD_HEAD: usize = 12;

/// Frame a decoded block's records for [`Restorer::push`]. Deselected fields are
/// empty.
pub(crate) fn frame_records(parts: BlockParts, sel: StreamSelection) -> Result<(u64, Vec<u8>)> {
    let (n, names, lens, seq, qual) = parts;
    let mut out = Vec::with_capacity(seq.len() + qual.len() + n * (RECORD_HEAD + 32));
    for (i, read) in read_slices(n, &lens, &seq, &qual, sel).enumerate() {
        let (s, q) = read?;
        let name = names.get(i).map_or(&[][..], Vec::as_slice);
        for f in [name, s, q] {
            out.extend_from_slice(&(f.len() as u32).to_le_bytes());
        }
        for f in [name, s, q] {
            out.extend_from_slice(f);
        }
    }
    Ok((n as u64, out))
}

impl Restorer {
    /// `sealed` encrypts the reads if they have to wait in a file, which is right for
    /// those of an encrypted archive.
    pub(crate) fn new(opts: &SpoolOptions, sealed: bool) -> Self {
        Restorer {
            spool: if sealed {
                SpoolWriter::sealed(opts)
            } else {
                SpoolWriter::new(opts)
            },
            start: Vec::new(),
        }
    }

    /// Add the next block, as framed by [`frame_records`].
    pub(crate) fn push(&mut self, framed: &[u8]) -> Result<()> {
        self.start.push(Some(self.spool.len()));
        self.spool.write_all(framed)?;
        Ok(())
    }

    /// Record that the next block is lost; its reads are left out.
    pub(crate) fn skip(&mut self) {
        self.start.push(None);
    }

    /// Hand every read to `emit` as `(name, sequence, quality)`, in original order.
    pub(crate) fn finish(
        self,
        order: &ReadOrder,
        mut emit: impl FnMut(&[u8], &[u8], &[u8]) -> Result<()>,
    ) -> Result<()> {
        let end = self.spool.len();
        let spool = self.spool.finish()?;
        // One read-ahead buffer per block, 256 MiB between them.
        let chunk = ((256 << 20) / self.start.len().max(1)).clamp(64 << 10, 4 << 20);
        let mut blocks: Vec<Option<SpoolReader>> = self
            .start
            .iter()
            .enumerate()
            .map(|(b, &start)| {
                let next = self.start[b + 1..].iter().flatten().next();
                start.map(|at| SpoolReader {
                    at,
                    end: next.copied().unwrap_or(end),
                    buf: Vec::new(),
                    used: 0,
                    chunk,
                })
            })
            .collect();
        for &b in &order.block {
            let r = blocks
                .get_mut(usize::from(b))
                .ok_or(Error::Malformed("read order names a missing block"))?;
            let Some(r) = r else { continue };
            let head = r.take(&spool, RECORD_HEAD)?;
            let len = |i: usize| u32::from_le_bytes(head[i..i + 4].try_into().unwrap()) as usize;
            let (n, s, q) = (len(0), len(4), len(8));
            let body = r.take(&spool, n + s + q)?;
            emit(&body[..n], &body[n..n + s], &body[n + s..])?;
        }
        Ok(())
    }
}

/// Buffered sequential reads of one block's part of the spool.
struct SpoolReader {
    at: u64,
    end: u64,
    buf: Vec<u8>,
    used: usize,
    chunk: usize,
}

impl SpoolReader {
    fn take(&mut self, spool: &Spool, n: usize) -> Result<&[u8]> {
        if self.buf.len() - self.used < n {
            self.buf.drain(..self.used);
            self.used = 0;
            let missing = n - self.buf.len();
            let left = usize::try_from(self.end - self.at).unwrap_or(usize::MAX);
            if missing > left {
                return Err(Error::Malformed("read order names more reads than decoded"));
            }
            let get = missing.max(self.chunk).min(left);
            spool.read_into(self.at, get, &mut self.buf)?;
            self.at += get as u64;
        }
        self.used += n;
        Ok(&self.buf[self.used - n..self.used])
    }
}

// --- compressing ------------------------------------------------------------------

/// What the whole-file reference of an ungrouped archive is taken to need per base of the
/// input, when deciding whether it can be coded beside the grouped one: a copy of the
/// bases and an index of them.
const REFERENCE_BYTES_PER_BASE: u64 = 8;

/// The largest quality model, in bytes, with which the two archives of PacBio reads are
/// still coded at once: that of about 16 distinct quality values. Binned qualities are
/// far below it, and the full range several times above.
const LARGE_QUALITY_MODEL: u64 = 64 << 20;

/// Input text above which the ungrouped archive is written without trying a
/// whole-file reference, which would need several times this much memory.
const SHARED_REFERENCE_MAX_TEXT: u64 = 8 << 30;

/// FASTQ text parsed and sketched at a time.
const INGEST_BATCH: usize = 64 << 20;

/// Where one read's record starts in the spooled text, and its name and sequence
/// lengths.
#[derive(Clone, Copy)]
struct RecordAt {
    off: u64,
    name: u32,
    seq: u32,
}

impl RecordAt {
    /// `@name\nseq\n+\nqual\n`
    fn text_len(self) -> usize {
        self.name as usize + 2 * self.seq as usize + RECORD_FRAMING
    }
}

/// Bytes of adjacent records that [`SpooledInput::block`] reads at once, and a record more.
const BLOCK_READ: usize = 4 << 20;

/// The whole input, as FASTQ text with bare `+` lines.
pub(crate) struct SpooledInput {
    text: Spool,
    text_len: u64,
    records: Vec<RecordAt>,
}

impl SpooledInput {
    fn read<R: Read>(
        reader: R,
        opts: &SpoolOptions,
        sealed: bool,
        pool: &rayon::ThreadPool,
    ) -> Result<(Self, Sketch)> {
        let mut r = BufReader::with_capacity(1 << 20, reader);
        let (mut def, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
        let mut text = if sealed {
            SpoolWriter::sealed(opts)
        } else {
            SpoolWriter::new(opts)
        };
        let mut records: Vec<RecordAt> = Vec::new();
        let mut sketch = Sketch::new();
        let mut batch: Vec<u8> = Vec::new();
        loop {
            batch.clear();
            let first = records.len();
            while batch.len() < INGEST_BATCH
                && read_raw_record(&mut r, &mut def, &mut seq, &mut qual)
                    .map_err(|e| e.at_read(0, records.len() as u64 + 1))?
            {
                records.push(RecordAt {
                    off: text.len() + batch.len() as u64,
                    name: def.len() as u32,
                    seq: seq.len() as u32,
                });
                write_record(&mut batch, &def, &seq, &qual);
            }
            if batch.is_empty() {
                break;
            }
            let seqs: Vec<&[u8]> = records[first..]
                .iter()
                .map(|rec| {
                    let at = (rec.off - text.len()) as usize + rec.name as usize + 2;
                    &batch[at..at + rec.seq as usize]
                })
                .collect();
            pool.install(|| sketch.extend(&seqs));
            text.write_all(&batch)?;
        }
        let input = SpooledInput {
            text_len: text.len(),
            text: text.finish()?,
            records,
        };
        Ok((input, sketch))
    }

    /// The names of the first `n` reads.
    fn first_names(&self, n: usize) -> Result<Vec<Vec<u8>>> {
        let name = |rec: &RecordAt| {
            let mut text = Vec::new();
            self.text
                .read_into(rec.off, rec.name as usize + 1, &mut text)?;
            text.remove(0);
            Ok(text)
        };
        self.records.iter().take(n).map(name).collect()
    }

    /// Whether the ungrouped archive is coded from the spool, block by block, rather
    /// than from the whole text read back into memory. Nanopore reads get no whole-file
    /// reference, so nothing needs all of it at once. A sealed spool is read back all
    /// the same: opening it block by block made compression some 6% slower.
    fn codes_from_spool(&self, platform: Platform) -> bool {
        platform == Platform::Nanopore && !matches!(self.text, Spool::Sealed { .. })
    }

    /// The lengths of reads `gs..ge`.
    pub(super) fn seq_lens(&self, gs: usize, ge: usize) -> impl Iterator<Item = u32> + '_ {
        self.records[gs..ge].iter().map(|r| r.seq)
    }

    pub(super) fn block(&self, reads: &[u32]) -> Result<RawBlock> {
        let mut b = RawBlock::default();
        let mut text = Vec::new();
        let mut rest = reads;
        while let Some(&first) = rest.first() {
            // Records that lie end to end are read together: from a sealed spool, each
            // read of its own would open a whole chunk again.
            let mut len = self.records[first as usize].text_len();
            let mut n = 1;
            while len < BLOCK_READ && rest.get(n) == Some(&(first + n as u32)) {
                len += self.records[first as usize + n].text_len();
                n += 1;
            }
            text.clear();
            self.text
                .read_into(self.records[first as usize].off, len, &mut text)?;
            let mut at = 0;
            for &r in &rest[..n] {
                let rec = self.records[r as usize];
                let text = &text[at..at + rec.text_len()];
                let seq = rec.name as usize + 2;
                let qual = seq + rec.seq as usize + 3;
                b.push_raw(
                    &text[1..seq - 1],
                    &text[seq..seq + rec.seq as usize],
                    &text[qual..qual + rec.seq as usize],
                );
                at += rec.text_len();
            }
            rest = &rest[n..];
        }
        Ok(b)
    }
}

/// Compress single-end long reads into whichever is smaller: the grouped layout, or
/// exactly what [`Params::group_reads`] off would have written.
///
/// The second is a real archive too, written until it is complete or has outgrown the
/// first, so the choice is measured, but for one shortcut: it is also given up when its
/// sequence alone is so large that the other streams cannot make up for it
/// ([`ungrouped_seq_limit`]). Above [`SHARED_REFERENCE_MAX_TEXT`] it is the plain layout
/// without a whole-file reference, and that shortcut is not taken.
///
/// The two are coded at the same time when the pool has more than one thread and both
/// fit in [`Params::memory`], unless they are PacBio reads with a large quality model
/// ([`memory_shares`]), and one after the other otherwise. The
/// choice between them is the same either way: what the second has to stay within is
/// only known once the first is written, so it is checked then, and sooner only to stop
/// early.
///
/// Under [`Params::encrypt`] both are encrypted, each with a salt, and so a key, of its
/// own: two archives under one key would use every nonce twice. The input is encrypted
/// too if it has to wait in a file.
pub(crate) fn compress_grouped<R: Read, W: Write>(
    reader: R,
    mut writer: W,
    params: Params,
    platform: Platform,
) -> Result<Stats> {
    let mut params = Params {
        reorder: false,
        group_reads: false,
        platform: Some(platform),
        ..params
    };
    let pool = build_pool_within(params.threads, params.memory)?;
    let (input, sketch) =
        SpooledInput::read(reader, &params.spool, params.encrypt.is_some(), &pool)?;
    let lens: Vec<u32> = input.records.iter().map(|r| r.seq).collect();
    let mut budget = resolve_block_seq_bytes(&params, platform);
    let overlaps = pool.install(|| sketch.into_overlaps(&lens, budget as u64));
    let grouped = |budget: usize| {
        let overlaps = overlaps.as_ref()?;
        pool.install(|| overlaps.blocks(&lens, budget as u64))
    };
    let mut blocks = grouped(budget);
    // Reads that overlap say whether the k-mer graph coder can do without the others.
    // If it can, the blocks may be as large as it takes them.
    if graph_wanted(platform, &params) && !params.sequence_graph_alone {
        let sample = match &blocks {
            Some(blocks) => input.block(&blocks[0])?,
            None => {
                let ranges = block_ranges_from_lens(lens.iter().copied(), usize::MAX, budget, 1);
                let (start, end) = ranges.first().copied().unwrap_or((0, 0));
                input.block(&(start as u32..end as u32).collect::<Vec<_>>())?
            }
        };
        let (lens, seq) = (&sample.lens, &sample.seq);
        params.sequence_graph_alone =
            pool.install(|| graph_alone(lens, seq, GRAPH_ALONE_SAMPLE, &params, platform))?;
    }
    if graph_wanted(platform, &params) && params.sequence_graph_alone {
        info!("coding the sequence with the k-mer graph coder alone");
        // A file that fits one block gets one.
        let total: u64 = lens.iter().map(|&l| u64::from(l)).sum();
        params.block_seq_bytes = match total <= GRAPH_BLOCK_MOST_SEQ_BYTES as u64 {
            true => GRAPH_BLOCK_MOST_SEQ_BYTES,
            false => GRAPH_BLOCK_SEQ_BYTES,
        };
        budget = resolve_block_seq_bytes(&params, platform);
        blocks = grouped(budget);
    }
    drop(overlaps);
    let order = match &blocks {
        Some(blocks) if blocks.len() <= 1 << 16 => ReadOrder::new(blocks, lens.len()).encode()?,
        _ => None,
    };
    let (Some(blocks), Some(order)) = (blocks, order) else {
        return compress_ungrouped(input, &lens, budget, writer, params, platform, &pool, None)?
            .ok_or(Error::Malformed("no archive written"));
    };

    // Both archives take what the first reads of the input settle.
    let names = input.first_names(NAMES_SAMPLE)?;
    params.settle_units_of(&names.iter().map(Vec::as_slice).collect::<Vec<_>>())?;
    drop(names);
    params.settle_lens_of(&lens[..lens.len().min(NAMES_SAMPLE)], &[], 1);
    let largest = blocks.iter().map(Vec::len).max().unwrap_or(0);
    let block_reads = params.block_reads;
    let first = input.block(&blocks[0])?;
    let shares = memory_shares(&input, &first, blocks.len(), &params, platform, &pool);
    let mut grouped = SpoolWriter::new(&params.spool);
    // Both unknown until the grouped archive is written.
    let size_limit = AtomicU64::new(u64::MAX);
    let seq_limit = SeqLimit::unknown();
    let mut capped = Capped {
        inner: SpoolWriter::new(&params.spool),
        limit: &size_limit,
        outgrown: false,
    };
    let bound = |grouped_len: u64, seq_bytes: u64| {
        size_limit.store(grouped_len, Ordering::SeqCst);
        seq_limit.set(ungrouped_seq_limit(grouped_len, seq_bytes, order.len()));
    };
    let (stats, plain) = if let Some((grouped_memory, ungrouped_memory)) = shares {
        debug!("coding the grouped and ungrouped archives at the same time");
        let theirs = Params {
            memory: Some(ungrouped_memory),
            ..params.clone()
        };
        let ours = Params {
            memory: Some(grouped_memory),
            ..params
        };
        let spooled =
            input.text_len <= SHARED_REFERENCE_MAX_TEXT && input.codes_from_spool(platform);
        let text = if !spooled && input.text_len <= SHARED_REFERENCE_MAX_TEXT {
            Some(input.text.bytes()?)
        } else {
            None
        };
        std::thread::scope(|scope| {
            let other = scope.spawn(|| match text.as_deref() {
                Some(text) => {
                    compress_buffered_on(&pool, text, &mut capped, theirs, 1, Some(&seq_limit))
                }
                None if spooled => {
                    plain_from_spool(&input, &lens, budget, &mut capped, theirs, platform, &pool)
                }
                None => ungrouped_from_spool(
                    &input,
                    &lens,
                    budget,
                    &mut capped,
                    theirs,
                    platform,
                    &pool,
                ),
            });
            let written = write_grouped(
                &mut grouped,
                &input,
                &blocks,
                first,
                Some(&order),
                &ours,
                platform,
                &pool,
            );
            match &written {
                Ok((_, seq_bytes)) => bound(grouped.len(), *seq_bytes),
                // Nothing to compare with: stop the other as soon as it can.
                Err(_) => bound(0, 0),
            }
            let plain = other
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            Ok::<_, Error>((written?.0, plain))
        })?
    } else {
        let (stats, seq_bytes) = write_grouped(
            &mut grouped,
            &input,
            &blocks,
            first,
            Some(&order),
            &params,
            platform,
            &pool,
        )?;
        drop(blocks);
        bound(grouped.len(), seq_bytes);
        let plain = compress_ungrouped(
            input,
            &lens,
            budget,
            &mut capped,
            params,
            platform,
            &pool,
            Some(&seq_limit),
        );
        (stats, plain)
    };
    // Given up for either limit, or a complete archive.
    let ungrouped = match plain {
        _ if capped.too_large() || seq_limit.exceeded() => None,
        plain => plain?,
    };
    info!(
        grouped = grouped.len(),
        ungrouped = ungrouped.as_ref().map(|_| capped.inner.len()),
        "comparing grouped and ungrouped archives"
    );
    let Some(stats) = ungrouped else {
        if largest > block_reads {
            warn!(
                "grouping overlapping reads made the archive smaller, with up to {largest} reads \
                 per block; --block-reads {block_reads} is not used for it (--fast-level 9 does not \
                 group reads)"
            );
        }
        grouped.finish()?.copy_to(&mut writer)?;
        writer.flush()?;
        return Ok(stats);
    };
    capped.inner.finish()?.copy_to(&mut writer)?;
    writer.flush()?;
    Ok(stats)
}

/// The sequence bytes at which an ungrouped archive is given up for a grouped one of
/// `grouped` bytes, `seq` of them sequence and `order` the read order.
///
/// The grouped archive also pays for the order. For the rest, names and qualities,
/// grouping changes little: the names cost more grouped, and the qualities are the same
/// ones in other blocks. A thousandth of it is allowed for what they may save ungrouped.
fn ungrouped_seq_limit(grouped: u64, seq: u64, order: usize) -> u64 {
    seq + order as u64 + grouped.saturating_sub(seq) / 1000
}

/// How much memory to give each of the two archives of [`compress_grouped`] to code them
/// at the same time, `(grouped, ungrouped)`, or `None` to code one after the other.
///
/// The estimate is of each at its widest, a block a thread: an archive that would have to
/// code fewer blocks at once is not worth slowing down further by a second one beside it.
/// The ungrouped one also takes the input text, if that has to be read from a file, and
/// the whole-file reference of the layouts that build one.
fn memory_shares(
    input: &SpooledInput,
    first: &RawBlock,
    blocks: usize,
    params: &Params,
    platform: Platform,
    pool: &rayon::ThreadPool,
) -> Option<(u64, u64)> {
    let threads = pool.current_num_threads();
    if threads < 2 {
        return None;
    }
    let cost = BlockCost::to_encode(first, params, platform)?;
    // Coding the qualities of PacBio reads with many distinct values is bound by memory
    // bandwidth: two archives at once then take longer than one after the other, and
    // half as much memory again (#304).
    if platform == Platform::PacBio && cost.model() > LARGE_QUALITY_MODEL {
        return None;
    }
    let room = Budget::new(params.memory).copy_room();
    let grouped = cost.total(blocks.min(threads), threads, room);
    let mut ungrouped = grouped;
    if input.text_len <= SHARED_REFERENCE_MAX_TEXT {
        if !matches!(input.text, Spool::Memory(_)) && !input.codes_from_spool(platform) {
            ungrouped = ungrouped.saturating_add(input.text_len);
        }
        if platform != Platform::Nanopore {
            let bases: u64 = input.records.iter().map(|r| u64::from(r.seq)).sum();
            ungrouped = ungrouped.saturating_add(REFERENCE_BYTES_PER_BASE.saturating_mul(bases));
        }
    }
    let shares = Budget::new(params.memory).share(grouped, ungrouped);
    if shares.is_none() {
        debug!(
            grouped,
            ungrouped, "not enough memory to code both archives at once"
        );
    }
    shares
}

/// Fails once more than `limit` bytes are written. The limit may be lowered meanwhile.
struct Capped<'a> {
    inner: SpoolWriter,
    limit: &'a AtomicU64,
    outgrown: bool,
}

impl Capped<'_> {
    /// Whether more than the limit was written, or would have been.
    fn too_large(&self) -> bool {
        self.outgrown || self.inner.len() > self.limit.load(Ordering::SeqCst)
    }
}

impl Write for Capped<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.inner.len() + buf.len() as u64 > self.limit.load(Ordering::SeqCst) {
            self.outgrown = true;
            return Err(io::Error::other("larger than the grouped archive"));
        }
        self.inner.write(buf)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[allow(clippy::too_many_arguments)]
fn compress_ungrouped<W: Write>(
    input: SpooledInput,
    lens: &[u32],
    budget: usize,
    writer: W,
    params: Params,
    platform: Platform,
    pool: &rayon::ThreadPool,
    seq_limit: Option<&SeqLimit>,
) -> Result<Option<Stats>> {
    if input.text_len <= SHARED_REFERENCE_MAX_TEXT {
        if input.codes_from_spool(platform) {
            return plain_from_spool(&input, lens, budget, writer, params, platform, pool);
        }
        drop(input.records);
        let text = input.text.into_memory()?;
        return compress_buffered_on(pool, &text, writer, params, 1, seq_limit);
    }
    ungrouped_from_spool(&input, lens, budget, writer, params, platform, pool)
}

/// What [`compress_buffered_on`] writes for Nanopore reads, which get no whole-file
/// reference, without reading the spooled input back into memory first.
fn plain_from_spool<W: Write>(
    input: &SpooledInput,
    lens: &[u32],
    budget: usize,
    writer: W,
    mut params: Params,
    platform: Platform,
    pool: &rayon::ThreadPool,
) -> Result<Option<Stats>> {
    params.reorder = false;
    let ranges = block_ranges_from_lens(lens.iter().copied(), params.block_reads.max(1), budget, 1);
    write_plain_layout(
        writer,
        &BlockSource::Spooled(input),
        &ranges,
        &params,
        1,
        platform,
        pool,
        PlainStreams::Sequence(&[], Contenders::ALL),
    )
    .map(Some)
}

/// The ungrouped archive of an input too large to read back into memory: the plain layout
/// without a whole-file reference.
fn ungrouped_from_spool<W: Write>(
    input: &SpooledInput,
    lens: &[u32],
    budget: usize,
    writer: W,
    params: Params,
    platform: Platform,
    pool: &rayon::ThreadPool,
) -> Result<Option<Stats>> {
    let blocks: Vec<Vec<u32>> =
        block_ranges_from_lens(lens.iter().copied(), params.block_reads.max(1), budget, 1)
            .into_iter()
            .map(|(s, e)| (s as u32..e as u32).collect())
            .collect();
    let first = input.block(blocks.first().map_or(&[][..], Vec::as_slice))?;
    let (stats, _) = write_grouped(writer, input, &blocks, first, None, &params, platform, pool)?;
    Ok(Some(stats))
}

/// Write the plain layout with the given reads in each block, behind the read-order
/// frame when there is one. Also returns how many of the bytes are sequence.
#[allow(clippy::too_many_arguments)]
fn write_grouped<W: Write>(
    writer: W,
    input: &SpooledInput,
    blocks: &[Vec<u32>],
    // The reads of `blocks[0]`.
    first: RawBlock,
    order: Option<&[u8]>,
    params: &Params,
    platform: Platform,
    pool: &rayon::ThreadPool,
) -> Result<(Stats, u64)> {
    let ctxmix = blocks
        .iter()
        .any(|reads| takes_ctxmix(reads.iter().map(|&i| input.records[i as usize].seq)));
    let params = &Params {
        sequence_graph: params.sequence_graph && ctxmix,
        ..params.clone()
    };
    let seal = seal_for(params)?.map(|(cipher, header)| match order {
        Some(_) => (cipher.for_grouped_archive(), header),
        None => (cipher, header),
    });
    let mut features = quality_feature(ctxmix);
    if order.is_some() {
        features |= crate::feature::GROUPED;
    }
    let seal = seal.as_ref();
    let mut ar = Archive::new(writer, params, 1, platform, features, seal, None)?;
    if let Some(order) = order {
        ar.index.order = Some(match seal {
            Some((cipher, _)) => ar.frame(&cipher.seal_order_frame(order))?,
            None => ar.frame(order)?,
        });
    }

    // The first block decides which of the expensive codecs are worth trying on the rest.
    let threads = pool.current_num_threads().max(1);
    let cost = BlockCost::to_encode(&first, params, platform);
    let at_once = Budget::new(params.memory).blocks(cost, threads, threads);
    let (seq, contenders) =
        pool.install(|| encode_sequence_stream_probe(&first.lens, &first.seq, params, platform))?;
    let quality = QualityPlan::adaptive(ctxmix);
    // Its names and qualities are coded alongside the other blocks.
    let mut first = Some((first, seq));
    let mut todo = blocks.iter();
    map_ordered(
        pool,
        || at_once,
        || Ok(todo.next().map(|reads| (reads, first.take()))),
        |(reads, probed)| {
            let (blk, payload) = match probed {
                Some((blk, seq)) => {
                    let payload = compress_block_with_seq(&blk, params, platform, &seq, quality)?;
                    (blk, payload)
                }
                None => {
                    let blk = input.block(reads)?;
                    let payload = compress_block(&blk, params, platform, contenders, quality)?;
                    (blk, payload)
                }
            };
            Ok((blk.n_reads(), payload))
        },
        |(n_reads, payload)| ar.block(n_reads, payload),
    )?;
    let seq_bytes = ar.index.streams.iter().map(|s| u64::from(s[1].len)).sum();
    Ok((ar.finish()?, seq_bytes))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn order(blocks: usize, reads: usize) -> ReadOrder {
        let mut lists = vec![Vec::new(); blocks];
        for r in 0..reads {
            let b = if r < blocks { r } else { r * 7919 % blocks };
            lists[b].push(r as u32);
        }
        ReadOrder::new(&lists, reads)
    }

    #[test]
    fn read_order_roundtrips_on_both_sides_of_a_byte() {
        for blocks in [2, 5, 256, 257, 700] {
            let o = order(blocks, 5_000);
            let coded = o.encode().unwrap().unwrap();
            assert_eq!(ReadOrder::decode(&coded).unwrap(), o);
            for (b, reads) in o.positions().iter().enumerate() {
                assert_eq!(reads.len(), o.counts[b] as usize);
                assert!(reads.iter().all(|&r| usize::from(o.block[r as usize]) == b));
            }
        }
    }

    #[test]
    fn the_ungrouped_attempt_gets_the_order_and_a_thousandth_of_the_rest() {
        assert_eq!(ungrouped_seq_limit(1_000_000, 200_000, 50), 200_850);
        assert_eq!(ungrouped_seq_limit(10, 10, 0), 10);
    }

    #[test]
    fn damaged_read_orders_are_refused() {
        let o = order(5, 3_000);
        let coded = o.encode().unwrap().unwrap();
        for at in 0..coded.len() {
            let mut bad = coded.clone();
            bad[at] ^= 0x41;
            // An entropy coder may ignore a bit; it must not change the result.
            assert!(
                ReadOrder::decode(&bad).map_or(true, |d| d == o),
                "byte {at}"
            );
            assert!(ReadOrder::decode(&coded[..at]).is_err(), "cut at {at}");
        }
        let mut bomb = coded;
        bomb[4..12].copy_from_slice(&(1u64 << 40).to_le_bytes());
        assert!(ReadOrder::decode(&bomb).is_err());
    }
}
