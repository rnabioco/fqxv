//! Writing the shared-reference layout for short reads (see [`shared_read`]).
//!
//! [`shared_read`]: super::shared_read

use super::*;
use fqxv_shortref::{Encoder, PendingChunk, Reads, SLICE_SPOTS};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, Mutex, OnceLock};
use tracing::info;

/// Most bases a chunk takes, whatever its number of spots.
pub(super) const MAX_CHUNK_BASES: u64 = 1 << 33;
/// Most bases of one chunk stored as literals. The blocks past it are coded without the
/// reference. Two chunks' worth is what a reader agrees to hold.
const MAX_CHUNK_LITERALS: u64 = MAX_LITERALS_WAITING_BASES / 2;
/// A block that takes more than this many bits per ten bases against the reference is
/// tried without it too. The context model needs about 19 for a large genome.
const TRY_ALONE_ABOVE: u64 = 17;

/// Settings of the shared-reference layout for short reads
/// ([`crate::feature::SHARED_REFERENCE`]). They decide the bytes written; a reader needs
/// none of them.
#[derive(Debug, Clone)]
pub struct SharedReference {
    /// Spots in the first chunk, which starts the reference. The whole chunk is held in
    /// memory. A small one gives a fragmented reference.
    pub first_chunk_spots: usize,
    /// Spots in every later chunk.
    pub chunk_spots: usize,
    /// Rewrite the reference, merging its pieces, after this many spots, in increasing
    /// order.
    pub rewrite_after: Vec<u64>,
    /// Build the reference from this many spots before coding any, if the input holds
    /// more than one chunk. Reads then never meet a reference that is only begun, and
    /// it is stored once, merged. The spots are held in memory, bases at two bits each
    /// and the rest compressed, or qualities packed if spots are to be sorted. 0 codes
    /// each chunk as it comes.
    pub build_first_spots: u64,
    /// Bytes those spots may take. At this size the reference is taken as it is, and
    /// coding starts.
    pub build_first_memory: usize,
    /// Longest the reference may grow, in bases. A reader needs up to half a byte of
    /// memory for each.
    pub max_reference: usize,
    /// Use one k-mer in `1 << sample_bits` to place and assemble reads. `None` decides
    /// by read length.
    pub sample_bits: Option<u32>,
    /// Blocks for a file to have, as long as each holds [`Self::split_bases`]. A block's
    /// qualities decode on one thread, so a file of two blocks keeps only two busy. Each
    /// block more costs up to a tenth of a percent.
    ///
    /// If spots are sorted, the first chunk is cut into this many, or keeps the input's
    /// blocks if those are more. 1 always keeps them. Otherwise, a block is closed when it
    /// holds this fraction of the bases before it, so that blocks grow with the file.
    /// That is for [`Params::block_seq_bytes`] at 0; any other value is followed as it is.
    pub min_blocks: usize,
    /// Fewest bases in a block, on average, that [`Self::min_blocks`] leads to.
    pub split_bases: u64,
}

impl Default for SharedReference {
    fn default() -> Self {
        let p = fqxv_shortref::Params::default();
        SharedReference {
            first_chunk_spots: fqxv_shortref::FIRST_CHUNK_SPOTS,
            chunk_spots: fqxv_shortref::CHUNK_SPOTS,
            build_first_spots: p.rewrite_after.last().copied().unwrap_or(0),
            build_first_memory: 16 << 30,
            rewrite_after: p.rewrite_after,
            max_reference: p.max_reference,
            sample_bits: None,
            min_blocks: 6,
            split_bases: 1 << 26,
        }
    }
}

impl SharedReference {
    /// The codec's settings for reads of this mean length.
    pub(super) fn codec(&self, mean_len: u64) -> fqxv_shortref::Params {
        let bits = self.sample_bits.unwrap_or(sample_bits_for(mean_len));
        fqxv_shortref::Params {
            index_sample_bits: bits,
            assembly_sample_bits: bits,
            max_reference: self.max_reference,
            rewrite_after: self.rewrite_after.clone(),
            ..fqxv_shortref::Params::default()
        }
    }
}

/// The k-mer sampling rate for reads of this mean length, as its log2. Most reads of 36
/// bases have no k-mer at all at 1 in 16. `docs/design/shared-reference.md` has the
/// measurements.
fn sample_bits_for(mean_len: u64) -> u32 {
    if mean_len < 100 { 2 } else { 4 }
}

/// Whether `params` asks for the shared reference and nothing it cannot be combined
/// with. That includes an order that need not be kept ([`Params::reorder`]), unless the
/// quick way of clustering is asked for.
pub(crate) fn shared_wanted(params: &Params, group: usize) -> bool {
    params.shared_reference.is_some()
        && (!params.reorder || params.rescue)
        && group <= fqxv_shortref::MAX_GROUP
}

/// Whether to take the clustered layout, or at least try it.
pub(crate) fn clusters(params: &Params, group: usize) -> bool {
    params.reorder && !shared_wanted(params, group)
}

/// Reads shorter than this on average, as from small RNAs, hold few 24-mers or none, by
/// which reads find their place. Clustering does better on them.
const SHORTEST_TO_PLACE: u64 = 32;

/// A block with its names and quality coded.
#[derive(Default)]
pub(super) struct Part {
    digests: StreamDigests,
    names: Vec<u8>,
    pub(super) qual: EitherQuality,
    lens: Vec<u32>,
    /// Packed, because blocks wait here for the encoder, a long time if the reference is
    /// built first. Shared with the block's trial, while one runs.
    seq: Arc<PackedBases>,
    /// Expected sequencing errors of each read.
    errors: Vec<u32>,
    /// The sequence coded without the reference, where that is done already.
    coded: Option<Vec<u8>>,
    /// Where a trial running in the background will leave it.
    trial: Option<Trial>,
    /// Whether the trial was given up.
    over: bool,
}

/// What [`Part::code`] does with a block's sequence.
#[derive(Clone, Copy)]
pub(super) enum Sequence<'a> {
    /// Code it without the reference.
    Alone,
    /// Keep it, packed, for the encoder.
    Hold,
    /// The same, and code it without the reference in the background.
    Try(&'a Trials),
    /// Nothing, because it is coded elsewhere.
    Skip,
}

/// A block's sequence being coded in the background.
struct Trial {
    /// Set by whoever codes it: the background, or [`Part::finish_trial`].
    taken: Arc<AtomicBool>,
    /// Bytes past which it is given up. Lowered once it is known what the block has to
    /// be compared with.
    limit: Arc<AtomicUsize>,
    /// `None` if it was given up.
    result: Mutex<Receiver<Result<Option<Vec<u8>>>>>,
}

/// A block's sequence without the reference.
enum Alone {
    Untried,
    Coded(Vec<u8>),
    /// It takes more bytes than this, and how many has not mattered.
    Over(u64),
}

impl Alone {
    fn new(coded: Option<Vec<u8>>, limit: usize) -> Self {
        match coded {
            // A longer one may not even be the shortest, since coding the block in
            // another way was given up.
            Some(c) if c.len() <= limit => Alone::Coded(c),
            _ => Alone::Over(limit as u64),
        }
    }

    /// Its size, or one it exceeds.
    fn size(&self) -> u64 {
        match self {
            Alone::Untried => 0,
            Alone::Coded(c) => c.len() as u64,
            Alone::Over(n) => *n,
        }
    }

    fn stream(&self) -> Option<&[u8]> {
        match self {
            Alone::Coded(c) => Some(c),
            _ => None,
        }
    }
}

impl Part {
    /// A block of which only the read lengths are known.
    pub(super) fn of_lens(lens: Vec<u32>) -> Self {
        Part {
            lens,
            ..Part::default()
        }
    }

    pub(super) fn code(
        b: RawBlock,
        params: &Params,
        platform: Platform,
        sequence: Sequence<'_>,
        quality: &EitherWay<'_>,
    ) -> Result<Self> {
        // First, because it takes about as long as the qualities do.
        let begun = match sequence {
            Sequence::Try(trials) => {
                let seq = Arc::new(PackedBases::of(&b.seq));
                let trial = trials.start(b.lens.clone(), Arc::clone(&seq));
                Some((seq, trial))
            }
            _ => None,
        };
        let headers = b.header_refs();
        // In turn, not joined: a worker waiting in a join takes up other work, a
        // whole block or a step of the encoder's, and buries this one beneath it.
        // Blocks are coded side by side as it is.
        let names = params.code_names(&headers);
        // From the table, by sequence too. A reader of quality then needs the reference,
        // but quality is most of the archive.
        let qual = code_either(&b, quality, params.quality_binning, || {
            fqxv_fqzcomp::encode(&b.lens, &b.qual, params.quality_binning)
        });
        let mut rest = &b.qual[..];
        let errors = b.lens.iter().map(|&l| {
            let (q, r) = rest.split_at(l as usize);
            rest = r;
            fqxv_shortref::expected_errors(q)
        });
        let errors = match sequence {
            Sequence::Skip => Vec::new(),
            _ => errors.collect(),
        };
        let digests = content_digests(&b, params);
        let mut part = Part {
            digests,
            names: names?,
            qual: qual?,
            lens: b.lens,
            seq: Arc::new(PackedBases::Raw(Vec::new())),
            errors,
            coded: None,
            trial: None,
            over: false,
        };
        match sequence {
            Sequence::Alone => part.coded = Some(alone(&part.lens, &b.seq, params, platform)?),
            Sequence::Hold => part.seq = Arc::new(PackedBases::new(b.seq)),
            Sequence::Try(_) | Sequence::Skip => {}
        }
        if let Some((seq, trial)) = begun {
            part.seq = seq;
            part.trial = Some(trial);
        }
        Ok(part)
    }

    /// What the encoder needs.
    fn piece(&self) -> Piece<'_> {
        Piece {
            lens: &self.lens,
            errors: &self.errors,
            seq: &self.seq,
        }
    }

    /// Drop what only the encoder needs.
    pub(super) fn forget_reads(&mut self) {
        self.seq = Arc::new(PackedBases::Raw(Vec::new()));
        self.errors = Vec::new();
    }

    /// About how many bytes the block takes. The same block gives the same number
    /// anywhere.
    fn size(&self) -> usize {
        let numbers = self.lens.len() + self.errors.len();
        self.names.len() + self.qual.coded.len() + self.seq.size() + numbers * size_of::<u32>()
    }

    /// Whether the block is within the limits of the shared codec.
    fn may_share(&self) -> bool {
        let bases: u64 = self.lens.iter().map(|&l| u64::from(l)).sum();
        bases <= MAX_SHARED_BLOCK_BASES && self.lens.len() <= MAX_SHARED_BLOCK_READS
    }

    /// Have the trial given up when it is past `limit` bytes.
    fn limit_trial(&self, limit: usize) {
        if let Some(t) = &self.trial {
            t.limit.store(limit, Ordering::Relaxed);
        }
    }

    /// Wait for the trial, if it is under way. If it is not, or its result was lost,
    /// which takes a panic, the sequence is coded when it is wanted.
    fn finish_trial(&mut self) -> Result<()> {
        let done = self.trial.take().and_then(|t| {
            if !t.taken.swap(true, Ordering::Relaxed) {
                return None;
            }
            t.result.into_inner().ok()?.recv().ok()
        });
        if let Some(coded) = done {
            self.coded = coded?;
            self.over = self.coded.is_none();
        }
        Ok(())
    }
}

/// Codes blocks without the reference beside the pool.
pub(super) struct Trials {
    pool: rayon::ThreadPool,
    params: Arc<Params>,
    platform: Platform,
    /// Trials that have not ended.
    open: Arc<AtomicUsize>,
}

impl Trials {
    /// With a quarter of `threads`, or `None` if that is not one.
    fn new(threads: usize, params: &Params, platform: Platform) -> Result<Option<Self>> {
        let n = (threads / 4).min(MAX_TRIALS);
        if n == 0 {
            return Ok(None);
        }
        Ok(Some(Trials {
            pool: build_pool(n)?,
            params: Arc::new(params.clone()),
            platform,
            open: Arc::default(),
        }))
    }

    /// Threads at work.
    fn busy(&self) -> usize {
        let open = self.open.load(Ordering::Relaxed);
        open.min(self.pool.current_num_threads())
    }

    /// Start coding a block.
    fn start(&self, lens: Vec<u32>, seq: Arc<PackedBases>) -> Trial {
        let (tx, rx) = sync_channel(1);
        let (params, platform) = (Arc::clone(&self.params), self.platform);
        let taken = Arc::new(AtomicBool::new(false));
        let limit = Arc::new(AtomicUsize::new(usize::MAX));
        let trial = Trial {
            taken: Arc::clone(&taken),
            limit: Arc::clone(&limit),
            result: Mutex::new(rx),
        };
        let open = Arc::clone(&self.open);
        open.fetch_add(1, Ordering::Relaxed);
        self.pool.spawn(move || {
            if !taken.swap(true, Ordering::Relaxed) {
                // Nothing waits for it if compression has stopped.
                let _ = tx.send(alone_within(
                    &lens,
                    &seq.to_vec(),
                    &params,
                    platform,
                    &limit,
                ));
            }
            open.fetch_sub(1, Ordering::Relaxed);
        });
        trial
    }
}

/// Which blocks make up a chunk.
struct ChunkSize {
    spots: usize,
    bases: u64,
    /// Spots a chunk is to hold.
    target: usize,
}

impl ChunkSize {
    /// Count in the next block. Returns whether it completes the chunk.
    fn add(&mut self, spots: usize, bases: u64) -> bool {
        self.spots += spots;
        self.bases += bases;
        // Stop while another block of the usual size still fits.
        self.spots >= self.target || self.bases + MAX_SHARED_BLOCK_BASES > MAX_CHUNK_BASES
    }
}

/// Most trials run at once. Each has a model of its own, hundreds of megabytes, and
/// more of them do not get through the blocks any sooner.
const MAX_TRIALS: usize = 4;

/// Code a block's sequence without the reference.
pub(super) fn alone(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
) -> Result<Vec<u8>> {
    encode_sequence_stream(lens, seq, params, platform, Contenders::ALL)
}

/// [`alone`], or `None` if that takes more than `limit` bytes, which another thread may
/// lower meanwhile.
fn alone_within(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
    limit: &AtomicUsize,
) -> Result<Option<Vec<u8>>> {
    if is_long_read(lens) {
        return alone(lens, seq, params, platform).map(Some);
    }
    Ok(OrderK::encode_until(lens, seq, params, limit)?.stream)
}

/// Compress short reads against a reference built from them, if that makes the archive
/// smaller, and as the plain layout otherwise. `next` is as for [`drive`].
///
/// One thread cuts the input into blocks, one keeps the pool coding names and quality
/// and gathers blocks into chunks, and the calling thread codes the sequence of one
/// chunk after another.
/// Which layout is smaller is decided on the first chunk, before anything is written.
pub(crate) fn compress_shared<W, F>(
    writer: W,
    mut params: Params,
    group_size: u8,
    platform: Platform,
    mut next: F,
) -> Result<Stats>
where
    W: Write,
    F: FnMut() -> Result<Option<TextBlock>> + Send,
{
    let first = next()?;
    if let Some(b) = &first {
        // On the names a parsed block would give, without waiting for all of it.
        params.settle_names(|| b.head(NAMES_SAMPLE))?;
    }
    let long = first.as_ref().is_none_or(TextBlock::is_long);
    let mean = first.as_ref().map_or(0, TextBlock::mean_len);
    let mut first = Some(first);
    let mut next = move || first.take().map_or_else(&mut next, Ok);
    let settings = match &params.shared_reference {
        Some(s) if !long => s.clone(),
        _ => {
            params.reorder = false;
            return drive(writer, params, group_size, platform, next);
        }
    };
    if params.reorder {
        let group = usize::from(group_size.max(1));
        if params.encrypt.is_some() {
            return Err(Error::Malformed(NO_ENCRYPTED_REORDER));
        }
        if group == 1 && mean < SHORTEST_TO_PLACE {
            let mut all = RawBlock::default();
            while let Some(b) = next()? {
                all.append(b.parse());
            }
            return encode_reordered(all, writer, params, group_size);
        }
        if drops_order(&params) {
            return compress_unordered(writer, params, &settings, group_size, platform, next);
        }
        // What is left is to keep the order, which allowing any does not rule out.
        params.reorder = false;
    }

    let pool = &build_pool(params.threads)?;
    let params = &params;
    let group = usize::from(group_size.max(1));
    // Set once the plain layout is chosen, to have the sequence coded with the rest. That
    // only saves time: a block is the same bytes whichever thread codes its sequence.
    let plain = &AtomicBool::new(false);
    // The quality table, or that there is none. Set when the first chunk is complete.
    let table = &OnceLock::<Option<QualityTable>>::new();
    // The first chunk is coded both ways. The way without the reference needs nothing
    // from the rest, so it starts as soon as a block is parsed, a few at a time and
    // beside the pool, which takes fewer blocks meanwhile. With too few threads to spare
    // any, it waits for the chunk.
    let trials = Trials::new(pool.current_num_threads(), params, platform)?;
    let stopped = || Error::Malformed("compression stopped");
    std::thread::scope(|threads| {
        let (raw_tx, raw_rx) = sync_channel::<TextBlock>(2);
        let (chunk_tx, chunk_rx) = sync_channel::<Vec<Part>>(1);
        let reader = threads.spawn(move || -> Result<()> {
            while let Some(b) = next()? {
                if raw_tx.send(b).is_err() {
                    break;
                }
            }
            Ok(())
        });
        let empty = |target| ChunkSize {
            spots: 0,
            bases: 0,
            target,
        };
        let mut filling = empty(settings.first_chunk_spots);
        let later = settings.chunk_spots;
        let coder = threads.spawn(move || -> Result<()> {
            let mut chunk = Vec::new();
            let mut first_chunk = true;
            // As `filling`, but of blocks on their way in, to know those that are tried.
            let mut coming = trials.is_some().then(|| empty(filling.target));
            let mut first = raw_rx.recv().ok().map(TextBlock::parse);
            let fitted = match &first {
                Some(b) if static_wanted(params, group) => {
                    pool.install(|| fit_block(b, group, params.quality_binning))?
                }
                _ => None,
            };
            let mut gate = TableGate::new(fitted.as_ref(), params.encrypt.is_some());
            let decide = |gate: &mut TableGate, chunk: &mut [Part]| {
                let kept = gate.close();
                chunk.iter_mut().for_each(|p| gate.settle(&mut p.qual));
                let _ = table.set(fitted.clone().filter(|_| kept));
            };
            map_ordered_beside(
                pool,
                || pool.current_num_threads() - trials.as_ref().map_or(0, Trials::busy),
                || {
                    let parsed = first.take().map(Cut::Parsed);
                    let next = parsed.or_else(|| raw_rx.recv().ok().map(Cut::Text));
                    Ok(next.map(|b| {
                        let tried = coming.is_some();
                        let (reads, bases) = b.size();
                        coming = coming.take().and_then(|mut c| {
                            let full = c.add(reads / group, bases as u64);
                            (!full).then_some(c)
                        });
                        (b, tried)
                    }))
                },
                |(b, tried)| {
                    // Not once it is known that the archive has no table.
                    let from = fitted
                        .as_ref()
                        .filter(|_| !matches!(table.get(), Some(None)));
                    let sequence = match (plain.load(Ordering::Relaxed), &trials) {
                        (true, _) => Sequence::Alone,
                        (false, Some(trials)) if tried => Sequence::Try(trials),
                        (false, _) => Sequence::Hold,
                    };
                    let quality = EitherWay {
                        table: from,
                        group,
                        at_once: false,
                    };
                    Part::code(b.parse(), params, platform, sequence, &quality)
                },
                |mut part| {
                    gate.pass(&mut part.qual);
                    let bases = part.lens.iter().map(|&l| u64::from(l)).sum();
                    let full = filling.add(part.lens.len() / group, bases);
                    chunk.push(part);
                    if full {
                        filling = empty(later);
                        let mut full = std::mem::take(&mut chunk);
                        if first_chunk {
                            decide(&mut gate, &mut full);
                        }
                        first_chunk = false;
                        chunk_tx.send(full).map_err(|_| stopped())?;
                    }
                    Ok(())
                },
            )?;
            if !chunk.is_empty() {
                if first_chunk {
                    decide(&mut gate, &mut chunk);
                }
                chunk_tx.send(chunk).map_err(|_| stopped())?;
            }
            Ok(())
        });
        let written = write_chunks(
            writer, &settings, params, group_size, platform, pool, plain, table, chunk_rx,
        );
        let coded = coder.join().unwrap_or_else(|_| Err(stopped()));
        let read = reader.join().unwrap_or_else(|_| Err(stopped()));
        // The cause comes before what it led to.
        read?;
        let w = written?;
        coded?;
        log_quality_coders();
        w.finish()
    })
}

/// An archive being written.
pub(super) struct Archive<W: Write> {
    out: CrcWriter<BufWriter<W>>,
    index: FooterIndex,
    stats: Stats,
    chain: Chain,
    metadata: Option<MetadataSource>,
    /// Seals every frame and block, if the archive is to be encrypted.
    cipher: Option<fqxv_crypt::ArchiveCipher>,
}

impl<W: Write> Archive<W> {
    /// Write the header, and the quality table if there is one. `shared` has the feature
    /// bits of the shared reference, unless this is the plain layout.
    pub(super) fn new(
        writer: W,
        params: &Params,
        group_size: u8,
        platform: Platform,
        shared: Option<u64>,
        table: Option<QualityTable>,
    ) -> Result<Self> {
        let mut out = CrcWriter::new(BufWriter::new(writer));
        let (cipher, encryption) = match &params.encrypt {
            Some(e) => {
                let (cipher, header) = setup_encryption(&e.passphrase, e.kdf)?;
                (Some(cipher), Some(header))
            }
            None => (None, None),
        };
        let table = match &cipher {
            Some(c) => table.map(|t| t.sealed(c)),
            None => table,
        };
        let header = if let Some(mut required_features) = shared {
            required_features |= params.names_feature();
            let mut ext = params.descriptive_ext(group_size);
            if let Some(e) = &encryption {
                required_features |= crate::feature::ENCRYPTED;
                ext.extend_from_slice(&encode_encryption_ext(e));
            }
            if let Some(t) = &table {
                required_features |= crate::feature::STATIC_QUALITY;
                ext.extend_from_slice(&encode_quality_table_ext(t));
            }
            let prefix = HeaderPrefix {
                seq_order: params.seq_order,
                binning: binning_tag(params.quality_binning),
                flags: FLAG_PLUS_NORMALIZED,
                group_size,
                platform,
                required_features,
            };
            write_header_prefix(&mut out, &prefix, &ext)?
        } else {
            // Quality mode 7 is for long reads.
            write_header(
                &mut out,
                params,
                group_size,
                platform,
                encryption.as_ref(),
                false,
                table.as_ref(),
            )?
        };
        let mut index = FooterIndex::new_at(header);
        if let Some(t) = &table {
            t.write_frames(&mut out)?;
            index.quality_table = Some(t.loc(header));
            index.offset += t.frames_len() as u64;
        }
        Ok(Archive {
            out,
            stats: Stats {
                group_size,
                out_bytes: index.offset,
                ..Stats::default()
            },
            index,
            chain: Chain::default(),
            metadata: params.metadata.clone(),
            cipher,
        })
    }

    pub(super) fn frame(&mut self, kind: FrameKind, body: &[u8]) -> Result<()> {
        let (out, index, stats) = (&mut self.out, &mut self.index, &mut self.stats);
        self.chain
            .write(out, kind, body, self.cipher.as_ref(), index, stats)
    }

    fn block(&mut self, part: &Part, seq: &[u8]) -> Result<()> {
        let n = part.lens.len();
        let payload = join_block_payload(&part.digests, n, &part.names, seq, &part.qual.coded)?;
        let (out, stats, index) = (&mut self.out, &mut self.stats, &mut self.index);
        write_block(out, n, payload, stats, index, self.cipher.as_ref())
    }

    /// Write the footer.
    pub(super) fn finish(mut self) -> Result<Stats> {
        let (index, reads) = (&self.index, self.stats.reads);
        let (metadata, cipher) = (self.metadata.as_ref(), self.cipher.as_ref());
        let footer = write_footer(&mut self.out, index, reads, metadata, cipher)?;
        self.out.flush()?;
        self.stats.out_bytes += footer;
        Ok(self.stats)
    }
}

/// Code the sequence of each chunk and write the archive up to its footer.
#[allow(clippy::too_many_arguments)]
fn write_chunks<W: Write>(
    writer: W,
    settings: &SharedReference,
    params: &Params,
    group_size: u8,
    platform: Platform,
    pool: &rayon::ThreadPool,
    plain: &AtomicBool,
    table: &OnceLock<Option<QualityTable>>,
    // Taken by value: dropped on the way out, which lets the other threads stop if
    // writing failed.
    chunks: Receiver<Vec<Part>>,
) -> Result<Archive<W>> {
    let alone = |lens: &[u32], seq: &[u8]| alone(lens, seq, params, platform);
    let Ok(mut parts) = chunks.recv() else {
        // Reading or coding failed, and its error is the one reported.
        return Err(Error::Malformed("compression stopped"));
    };
    let (reads, bases) = parts.iter().fold((0u64, 0u64), |(n, b), p| {
        (n + p.lens.len() as u64, b + p.seq.len() as u64)
    });
    let mut encoder = Encoder::new(settings.codec(bases / reads.max(1)))?;
    let group = usize::from(group_size.max(1));

    let pending = Pending::begin(pool, &mut encoder, parts.iter().map(Part::piece), group)?;
    // With more to come, this chunk will be coded again, if the reference pays.
    let mut next = match settings.build_first_spots {
        0 => None,
        _ => chunks.recv().ok(),
    };
    let within = |lens: &[u32], seq: &[u8], limit| {
        alone_within(lens, seq, params, platform, &AtomicUsize::new(limit))
    };
    let mut coded = pool.install(|| pending.finish(&mut parts, group, true, within))?;
    let (with, mut without) = coded.sizes();
    if with >= without && pool.install(|| coded.complete(&parts, alone))? {
        without = coded.sizes().1;
    }
    let shared = with < without;
    info!(with, without, shared, "tried a shared reference");
    let table = table.get().cloned().flatten();
    let bit = shared.then_some(crate::feature::SHARED_REFERENCE);
    let mut ar = Archive::new(writer, params, group_size, platform, bit, table)?;
    if !shared {
        plain.store(true, Ordering::Relaxed);
        drop(encoder);
        for (part, seq) in parts.iter().zip(&coded.alone) {
            ar.block(part, seq.stream().unwrap_or_default())?;
        }
        drop((parts, coded));
        while let Some(parts) = next.take().or_else(|| chunks.recv().ok()) {
            let seqs: Vec<Vec<u8>> = pool.install(|| {
                parts
                    .par_iter()
                    .map(|p| match &p.coded {
                        Some(seq) => Ok(seq.clone()),
                        None => alone(&p.lens, &p.seq.to_vec()),
                    })
                    .collect::<Result<_>>()
            })?;
            for (part, seq) in parts.iter().zip(&seqs) {
                ar.block(part, seq)?;
            }
        }
        return Ok(ar);
    }

    // Chunks to be coded once the reference is built.
    let mut held = VecDeque::new();
    if next.is_some() {
        drop(coded);
        let mut spots = 0;
        let mut size = 0;
        let mut hold = |chunk: Vec<Part>| {
            spots += chunk.iter().map(|p| p.lens.len() / group).sum::<usize>() as u64;
            size += chunk.iter().map(Part::size).sum::<usize>();
            held.push_back(chunk);
            spots < settings.build_first_spots && size < settings.build_first_memory
        };
        // The large first chunk was for the reference only. Smaller ones take less
        // memory, here and to decode.
        let mut small = Vec::new();
        for part in parts {
            small.push(part);
            let n: usize = small.iter().map(|p: &Part| p.lens.len() / group).sum();
            if n >= settings.chunk_spots {
                hold(std::mem::take(&mut small));
            }
        }
        if !small.is_empty() {
            hold(small);
        }
        while let Some(chunk) = next.take() {
            let (reads, errors) = gather(pool, chunk.iter().map(Part::piece), group)?;
            pool.install(|| encoder.learn(&reads, &errors))?;
            drop(reads);
            if hold(chunk) {
                next = chunks.recv().ok();
            }
        }
        pool.install(|| encoder.end_learning());
        let bases = encoder.reference().len();
        info!(spots, size, bases, "built the reference");
    } else {
        coded.write(&mut ar, &parts)?;
        drop((parts, coded));
    }
    // From here each chunk is finished and written while the next is encoded. The
    // encoder sees the chunks in order, on a thread of its own; this one writes, and
    // hands over with no queue, so at most one chunk is being finished.
    std::thread::scope(|threads| {
        let (tx, rx) = sync_channel::<Encoded>(0);
        let encoding = threads.spawn(move || -> Result<()> {
            while let Some(mut parts) = held.pop_front().or_else(|| chunks.recv().ok()) {
                // Only now that something follows is a better reference worth
                // anything.
                let rewrite = pool.install(|| encoder.rewrite())?;
                let pieces = parts.iter().map(Part::piece);
                let chunk = Pending::begin(pool, &mut encoder, pieces, group)?;
                for p in &mut parts {
                    p.forget_reads();
                }
                if tx.send((rewrite, chunk, parts)).is_err() {
                    break; // writing failed
                }
            }
            Ok(())
        });
        // `rx` moves in, and is gone if writing fails.
        let written = (|| -> Result<()> {
            for (rewrite, chunk, mut parts) in rx {
                if let Some(body) = rewrite {
                    ar.frame(FrameKind::Rewrite, &body)?;
                }
                let coded = pool.install(|| chunk.finish(&mut parts, group, false, within))?;
                coded.write(&mut ar, &parts)?;
            }
            Ok(())
        })();
        let encoded = encoding
            .join()
            .unwrap_or(Err(Error::Malformed("compression stopped")));
        written?;
        encoded
    })?;
    Ok(ar)
}

/// A chunk on its way from the encoding thread to the writing one, with the rewrite
/// frame that goes before it.
type Encoded = (Option<Vec<u8>>, Pending, Vec<Part>);

/// The coded sequence of a chunk.
pub(super) struct Chunk {
    extend: Vec<u8>,
    literals: Vec<u8>,
    /// Slices of each block, and the bases in each slice.
    slices: Vec<(Vec<Vec<u8>>, Vec<u64>)>,
    /// Each block coded without the reference, where that was tried.
    alone: Vec<Alone>,
    /// Whether the block is stored that way.
    omit: Vec<bool>,
}

/// A chunk the encoder is done with, not yet fully coded.
pub(super) struct Pending {
    pub(super) reads: Arc<Reads>,
    pub(super) coded: PendingChunk,
    /// Spots of each block.
    spots: Vec<usize>,
}

/// What the encoder needs of a block.
#[derive(Clone, Copy)]
pub(super) struct Piece<'a> {
    pub(super) lens: &'a [u32],
    /// Expected sequencing errors of each read. Empty if the encoder has learned from
    /// them already.
    pub(super) errors: &'a [u32],
    pub(super) seq: &'a PackedBases,
}

/// The reads of `pieces`, and the expected errors of each. Unpacked on `pool`, whose
/// threads also take the page faults, while this thread, from outside, does the waiting:
/// one of the pool's would take up a block's quality meanwhile.
pub(super) fn gather<'a>(
    pool: &rayon::ThreadPool,
    pieces: impl Iterator<Item = Piece<'a>> + Clone,
    group: usize,
) -> Result<(Reads, Vec<u32>)> {
    let mut seq = vec![0; pieces.clone().map(|p| p.seq.len()).sum()];
    let mut lens = Vec::with_capacity(pieces.clone().map(|p| p.lens.len()).sum());
    let mut errors = Vec::with_capacity(lens.capacity());
    let mut rest = &mut seq[..];
    pool.in_place_scope(|scope| {
        for p in pieces {
            let (own, after) = std::mem::take(&mut rest).split_at_mut(p.seq.len());
            rest = after;
            lens.extend_from_slice(p.lens);
            errors.extend_from_slice(p.errors);
            scope.spawn(move |_| p.seq.unpack(own));
        }
    });
    let reads = pool.install(|| Reads::new(seq, &lens, group))?;
    Ok((reads, errors))
}

impl Pending {
    /// Encode the reads of `pieces` on `pool`, from a thread outside.
    pub(super) fn begin<'a>(
        pool: &rayon::ThreadPool,
        encoder: &mut Encoder,
        pieces: impl Iterator<Item = Piece<'a>> + Clone,
        group: usize,
    ) -> Result<Self> {
        let spots = pieces.clone().map(|p| p.lens.len() / group).collect();
        Self::begin_as(pool, encoder, pieces, spots, group)
    }

    /// As [`Pending::begin`], for blocks of other sizes than the pieces: `spots` each.
    pub(super) fn begin_as<'a>(
        pool: &rayon::ThreadPool,
        encoder: &mut Encoder,
        pieces: impl Iterator<Item = Piece<'a>> + Clone,
        spots: Vec<usize>,
        group: usize,
    ) -> Result<Self> {
        let (reads, errors) = gather(pool, pieces, group)?;
        let coded = pool.install(|| encoder.begin_chunk(&reads, &errors, &spots))?;
        Ok(Pending {
            reads: Arc::new(reads),
            coded,
            spots,
        })
    }

    /// Code what is left. With `both`, code every block without the reference too, as far
    /// as it takes to see that the reference pays. `alone` does that, up to a number of
    /// bytes.
    pub(super) fn finish(
        self,
        parts: &mut [Part],
        group: usize,
        both: bool,
        alone: impl Fn(&[u32], &[u8], usize) -> Result<Option<Vec<u8>>> + Sync,
    ) -> Result<Chunk> {
        let Pending {
            reads,
            mut coded,
            spots,
        } = self;
        // Bytes each block takes against the reference, literals at two bits each.
        let taken = (0..parts.len()).map(|i| {
            let slices: usize = coded.slices(i).iter().map(|s| s.len() + 8).sum();
            slices as u64 + coded.literals(i) as u64 / 4
        });
        let taken: Vec<u64> = taken.collect();
        // Which blocks cannot be stored that way.
        let mut literals = 0u64;
        let barred: Vec<bool> = (0..parts.len())
            .map(|i| {
                let more = literals + coded.literals(i) as u64;
                let barred = !parts[i].may_share() || more > MAX_CHUNK_LITERALS;
                if !barred {
                    literals = more;
                }
                barred
            })
            .collect();
        // No block that is past its limit is stored without the reference. If all are,
        // they come to more than the chunk does with it, with room for what is not known
        // yet, and nothing depends on how much more.
        let bases_of = |p: &Part| p.lens.iter().map(|&l| u64::from(l)).sum::<u64>();
        let limits: Vec<usize> = if both && !barred.contains(&true) {
            let with = coded.size_hint() as u64;
            let bases = parts.iter().map(bases_of).sum::<u64>().max(1);
            let share =
                |p| u128::from(with + with / 8) * u128::from(bases_of(p)) / u128::from(bases);
            let limit = |(i, p)| share(p).max(u128::from(taken[i]));
            let limits = parts.iter().enumerate().map(limit);
            limits
                .map(|n| usize::try_from(n).unwrap_or(usize::MAX))
                .collect()
        } else {
            vec![usize::MAX; parts.len()]
        };
        for (p, &limit) in parts.iter().zip(&limits) {
            p.limit_trial(limit);
        }
        let mut starts = vec![0];
        for (i, n) in spots.iter().enumerate() {
            starts.push(starts[i] + n);
        }
        let (literals, order) = coded.detach();
        // The blocks without the reference, and which of them are stored that way.
        let try_alone = || -> Result<(Vec<Alone>, Vec<bool>)> {
            for p in parts.iter_mut() {
                p.finish_trial()?;
            }
            let tried = parts.par_iter_mut().enumerate().map(|(i, p)| {
                if both || barred[i] || taken[i] * 80 > bases_of(p) * TRY_ALONE_ABOVE {
                    if p.over || p.coded.is_some() {
                        return Ok(Alone::new(p.coded.take(), limits[i]));
                    }
                    let spots = starts[i]..starts[i + 1];
                    let seq = match &order {
                        Some(order) => reads.gather(&order[spots]).0,
                        None => reads.original(spots),
                    };
                    let coded = alone(&p.lens, &seq, limits[i])?;
                    return Ok(Alone::new(coded, limits[i]));
                }
                Ok(Alone::Untried)
            });
            let tried: Vec<Alone> = tried.collect::<Result<_>>()?;
            drop(reads);
            let omit = tried.iter().enumerate().map(|(i, a)| {
                a.stream()
                    .is_some_and(|a| barred[i] || (a.len() as u64) < taken[i])
            });
            let omit = omit.collect();
            Ok((tried, omit))
        };
        // The literals wait for that. What is added to the reference does not. If trials
        // are under way, it is coded beside them, and otherwise once the reads are gone,
        // as it needs memory of its own.
        let (coded, (alone, omit, literals)) = if both {
            let (coded, rest) = rayon::join(
                || coded.finish(),
                || {
                    let (alone, omit) = try_alone()?;
                    let literals = literals.encode(|i| omit[i])?;
                    Ok::<_, Error>((alone, omit, literals))
                },
            );
            (coded?, rest?)
        } else {
            let (alone, omit) = try_alone()?;
            let (coded, literals) = rayon::join(|| coded.finish(), || literals.encode(|i| omit[i]));
            (coded?, (alone, omit, literals?))
        };
        let slices = coded
            .blocks
            .into_iter()
            .zip(parts)
            .map(|(slices, p)| {
                let bases = p
                    .lens
                    .chunks(SLICE_SPOTS * group)
                    .map(|l| l.iter().map(|&l| u64::from(l)).sum())
                    .collect();
                (slices, bases)
            })
            .collect();
        Ok(Chunk {
            extend: coded.extend,
            literals,
            slices,
            alone,
            omit,
        })
    }
}

impl Chunk {
    /// Bytes of sequence in the archive so far with the reference and without it, or
    /// fewer than the latter, if every block was coded both ways.
    fn sizes(&self) -> (u64, u64) {
        (self.size(), self.alone.iter().map(Alone::size).sum())
    }

    /// Code the blocks that were given up after all. Returns whether there were any.
    fn complete(
        &mut self,
        parts: &[Part],
        alone: impl Fn(&[u32], &[u8]) -> Result<Vec<u8>> + Sync,
    ) -> Result<bool> {
        let over = |a: &Alone| matches!(a, Alone::Over(_));
        let any = self.alone.iter().any(over);
        let blocks = self.alone.par_iter_mut().zip(parts);
        blocks.filter(|(a, _)| over(a)).try_for_each(|(a, p)| {
            *a = Alone::Coded(alone(&p.lens, &p.seq.to_vec())?);
            Ok::<_, Error>(())
        })?;
        Ok(any)
    }

    /// Bytes of sequence in the archive if this is its first chunk.
    pub(super) fn size(&self) -> u64 {
        // The head of the frame list. Encryption adds 32 bytes to that, which do not
        // decide anything.
        const FRAME_LIST: u64 = 8;
        let alone = |i: usize| self.alone[i].stream().map_or(0, <[u8]>::len);
        let blocks: usize = (0..self.alone.len())
            .map(|i| match self.omit[i] {
                true => alone(i),
                false => 19 + self.slices[i].0.iter().map(|s| s.len() + 8).sum::<usize>(),
            })
            .sum();
        let frames = frame_size(self.extend.len()) + frame_size(self.literals.len());
        FRAME_LIST + frames + blocks as u64
    }

    pub(super) fn write<W: Write>(&self, ar: &mut Archive<W>, parts: &[Part]) -> Result<()> {
        ar.frame(FrameKind::Extend, &self.extend)?;
        let mut refs = BlockRefs {
            digest: ar.chain.digest,
            literals: ar.chain.frames,
            first_slice: 0,
        };
        ar.frame(FrameKind::Literals, &self.literals)?;
        for (i, part) in parts.iter().enumerate() {
            let (slices, bases) = &self.slices[i];
            match self.alone[i].stream() {
                Some(seq) if self.omit[i] => ar.block(part, seq)?,
                _ => ar.block(part, &refs.stream(slices, bases)?)?,
            }
            refs.first_slice += slices.len() as u32;
        }
        Ok(())
    }
}
