//! Public compression entry points and the block-driving machinery.

use super::*;
use rayon::prelude::*;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::SyncSender;
use std::sync::{Arc, OnceLock};
use tracing::{debug, info, instrument, warn};

/// Default reads per block. Larger blocks populate the sequence model's contexts
/// better (higher ratio) but reduce parallelism and raise memory.
pub(crate) const DEFAULT_BLOCK_READS: usize = 1 << 20;

/// Per-block raw-sequence byte budget for Nanopore blocks when
/// [`Params::block_seq_bytes`] is 0 (auto). Long-read files hold few enough reads
/// that the read-count budget never binds, so this byte budget alone sets the
/// block count — and with the short-read 256 MiB cap a typical ONT file collapses
/// into ~2 blocks, leaving block-level decode parallelism nothing to work with
/// (issue #273).
///
/// 64 MiB is the measured knee of the ratio-vs-parallelism curve on a 576 MB ONT
/// MinION file (DRR205413, 21 k × ~14 kb reads): 2 → 5 blocks for **+1.08%**
/// archive size, full decode 56.4 s → 17.6 s at 8 threads (3.2×) and seq-only
/// (`--fasta`) 4.6 s → 1.9 s — where 256 MiB was flat at every thread count.
/// Compress drops 65 s → 25 s too (block-parallel encode was equally starved).
/// The cost is almost entirely the sequence stream (the per-block overlap codec
/// sees less coverage; quality pays only ~+0.5%), and it is what halving again
/// doubles: 32 MiB measured +2.7% for 5.3× at 16 threads. Block count scales
/// with file size at a fixed budget, so larger files gain parallelism while the
/// per-block ratio cost stays put.
pub(crate) const LONGREAD_BLOCK_SEQ_BYTES: usize = 64 << 20;

/// Per-block raw-sequence byte budget for Nanopore blocks that the k-mer graph coder
/// codes alone ([`Params::sequence_graph_alone`]).
///
/// That coder gets better with every read of the same place of the genome, and codes
/// and decodes a block on as many threads as there are, so its blocks need not be small
/// for either. One block of DRR205413 (301 Mbase) takes 20.2 MB for the sequence, where
/// five of 64 MiB took 23.8 MB and two of 256 MiB 22.7 MB.
pub(crate) const GRAPH_BLOCK_SEQ_BYTES: usize = 1 << 30;

/// What a file may hold and still be one block of [`GRAPH_BLOCK_SEQ_BYTES`]'s kind: two
/// blocks of a small genome are each coded at half the depth, or the reads are grouped
/// and the archive is written twice to see whether that pays.
pub(crate) const GRAPH_BLOCK_MOST_SEQ_BYTES: usize = 3 << 29;

/// Bases of file-order reads that say whether the graph coder can do without the other
/// codecs, where the reads are not grouped: more than of reads that are known to
/// overlap, because the first reads of a file are spread over the genome.
const GRAPH_ALONE_STREAM_SAMPLE: usize = 64 << 20;

/// Qualities per parallel segment of a block larger than any other platform's
/// ([`quality_chunking_for`]).
const GRAPH_QUALITY_SEGMENT: usize = 24 << 20;

/// Resolve [`Params::block_seq_bytes`] against the resolved platform: 0 means
/// auto (the platform default — [`LONGREAD_BLOCK_SEQ_BYTES`] for Nanopore,
/// [`MAX_BLOCK_SEQ_BYTES`] otherwise); an explicit value is clamped to the hard
/// cap. Platform is a pure function of the input and the caller's `Params`, so
/// the budget — and with it the block boundaries — stays thread-count invariant.
pub(crate) fn resolve_block_seq_bytes(params: &Params, platform: Platform) -> usize {
    if params.sequence_graph && params.sequence_graph_alone && platform == Platform::Nanopore {
        return params
            .block_seq_bytes
            .clamp(GRAPH_BLOCK_SEQ_BYTES, GRAPH_BLOCK_MOST_SEQ_BYTES);
    }
    match params.block_seq_bytes {
        0 => match platform {
            Platform::Nanopore => LONGREAD_BLOCK_SEQ_BYTES,
            _ => MAX_BLOCK_SEQ_BYTES,
        },
        n => n.min(MAX_BLOCK_SEQ_BYTES),
    }
}

/// Default quality-stream segment count for long-read platforms when
/// [`Params::quality_chunks`] is 0 (auto): the measured knee of the
/// cost-vs-parallelism curve on both platforms (#277's sweep — ONT warm-clone
/// +0.36% of archive, HiFi +0.19%, for a projected ~4×/~3.7× full decode at 16
/// threads over the block-parallel baseline). Higher K buys little at 16
/// threads (the total-work bound dominates) while the cost keeps growing.
pub(crate) const LONGREAD_QUALITY_CHUNKS: usize = 8;

/// Resolve [`Params::quality_chunks`] against the resolved platform into the
/// quality coder's chunking request: `None` (serial) for short-read platforms
/// and wherever chunking is pinned off, or the platform's measured operating
/// point — warm-clone at [`LONGREAD_QUALITY_CHUNKS`] segments, with ONT's
/// fixed 8 MiB warmup (chunk cost nearly K-invariant) and HiFi's
/// total/K warmup (CCS quality drifts; a proportional warmup tracks it).
///
/// Like [`resolve_block_seq_bytes`], this is a pure function of the caller's
/// `Params` and the resolved platform — never of the thread count — so block
/// bytes stay thread-count invariant. `Platform::Unknown` stays serial: name
/// detection that cannot see a long-read platform (SRA-renamed input) keeps
/// the pre-chunking layout, exactly as it keeps the 256 MiB block budget.
pub(crate) fn resolve_quality_chunking(
    params: &Params,
    platform: Platform,
) -> Option<fqxv_fqzcomp::QualityChunking> {
    let segments = match params.quality_chunks {
        0 => match platform {
            Platform::Nanopore => LONGREAD_QUALITY_CHUNKS,
            Platform::PacBio if !params.quality_chunks_nanopore_only => LONGREAD_QUALITY_CHUNKS,
            _ => 1,
        },
        n => n,
    };
    if segments < 2 {
        return None;
    }
    let warmup = match platform {
        Platform::PacBio => fqxv_fqzcomp::ChunkWarmup::TotalOverSegments,
        _ => fqxv_fqzcomp::ChunkWarmup::Bases(8 << 20),
    };
    Some(fqxv_fqzcomp::QualityChunking {
        segments,
        warmup,
        variant: fqxv_fqzcomp::ChunkVariant::WarmClone,
    })
}

/// [`resolve_quality_chunking`] for a block of `quals` qualities: a block above
/// [`MAX_BLOCK_SEQ_BYTES`], which only [`Params::sequence_graph_alone`] makes, gets
/// more segments, so that its qualities decode on as many threads as smaller blocks'.
pub(crate) fn quality_chunking_for(
    params: &Params,
    platform: Platform,
    quals: usize,
) -> Option<fqxv_fqzcomp::QualityChunking> {
    let mut chunking = resolve_quality_chunking(params, platform)?;
    if quals > MAX_BLOCK_SEQ_BYTES {
        let segments = quals.div_ceil(GRAPH_QUALITY_SEGMENT) + 1;
        chunking.segments = chunking.segments.max(segments);
    }
    Some(chunking)
}

/// Compression parameters.
#[derive(Debug, Clone)]
pub struct Params {
    /// Sequence context-model order (higher = better ratio, more memory).
    pub seq_order: u8,
    /// Hashed high-order sequence tier order (`0` = disabled). Adds a third escape
    /// tier above `seq_order` that captures deeper context on repetitive data;
    /// gated to top effort levels for its memory cost. Non-reorder path only
    /// (reorder codes just the residual). Decode auto-detects it per block.
    pub seq_hash_order: u8,
    /// Hashed-tier table size in bits: `1 << seq_hash_bits` slots (~`16 << bits`
    /// bytes per active block). Ignored when `seq_hash_order` is 0.
    pub seq_hash_bits: u8,
    /// Reads per block. Blocks are the unit of parallelism and random access;
    /// larger blocks give the order-k sequence model more data to train on.
    pub block_reads: usize,
    /// Quality quantization (lossless by default).
    pub quality_binning: QualityBinning,
    /// Cluster reads (reverse-complement aware) and differentially code the
    /// sequence — captures cross-read duplicate redundancy. Works for grouped
    /// (paired / single-cell) input too; grouped reorder always preserves order.
    pub reorder: bool,
    /// In reorder mode, store a permutation so the original read order is
    /// restored (otherwise reads emerge in clustered order). Forced on for grouped
    /// input (`group_size > 1`), where the permutation reconstructs the spots.
    pub keep_order: bool,
    /// In reorder mode, adaptively use the assembly-aware sequence codecs: each
    /// clustered block is coded with the single-contig (v2), the block-local
    /// literal-rescue (v3, keeps every contig alive and re-attaches would-be
    /// literals via a k-mer-indexed assembly step), and — over a whole-file frozen
    /// global reference (v4, SPRING-style) — the smaller is kept. When the shared
    /// reference nets a whole-file win it is written once and the v4 blocks index
    /// it; otherwise the archive is exactly the v2/v3 layout, so the choice is
    /// never worse than the block-local codecs. Default `true`; set `false` for the
    /// faster v2-only path (which also skips the global assembly). Ignored when
    /// `reorder` is false. Decode dispatches the codec per block from a version
    /// byte, so blocks may mix versions.
    pub rescue: bool,
    /// With [`Params::reorder`], discard the original order and names, and
    /// number the reads instead — no permutation, no original names. **Reorder-lossy:
    /// neither can be recovered** (sequence/quality preserved exactly). Names that
    /// only count (e.g. SRA `@RUN.N N`) keep their form, from a stored template;
    /// any others, such as instrument names, become `1..n`. The reads of a spot
    /// stay together and in their order, and share its number. Order and names are
    /// kept after all with [`Params::keep_order`], and for spots of several reads that
    /// are clustered (more than four reads, or no [`Params::shared_reference`]) or
    /// for which the shared reference does not pay. Opt-in.
    pub regenerate_names: bool,
    /// What renumbered names start with, followed by `.` and the number: a sample or
    /// run identifier. It replaces whatever the names were, counting ones too. Without
    /// it, an SRA run accession that every name starts with is used. Only where names
    /// are regenerated. See [`valid_name_prefix`].
    pub name_prefix: Option<String>,
    /// Put overlapping long reads in the same block, wherever they are in the file,
    /// if that makes the archive smaller ([`crate::feature::GROUPED`]). The original
    /// read order is stored and restored. Honoured by [`compress_auto`] for
    /// single-end long reads and ignored for anything else. Takes over twice as long
    /// and reads the whole input before writing anything, holding it as
    /// [`Params::spool`] says.
    pub group_reads: bool,
    /// Where the input waits while its reads are grouped.
    pub spool: SpoolOptions,
    /// Worker threads (0 = all available cores); clamped to available cores.
    pub threads: usize,
    /// Sequencing platform to record. `None` (default) auto-detects it from the
    /// leading read names; `Some(_)` forces the recorded value.
    pub platform: Option<Platform>,
    /// Alignment band half-width for the multi-reference tiler (Nanopore and
    /// PacBio blocks only). Wider bands recover more of each
    /// read's drift against its neighbour at more alignment time. Ratio/speed only;
    /// the block self-describes, so decode is unaffected. Default 256 (the codec's
    /// own default); the CLI raises it at the top effort levels.
    pub tile_band: usize,
    /// Best-of-N reference fan-out for the multi-reference tiler (Nanopore and
    /// PacBio blocks only). At ONT coverage many earlier reads overlap a span with independent
    /// error patterns; trying `tile_max_refs` of them and keeping the cheapest edit
    /// script is the dominant ONT sequence-ratio lever. Ratio/speed only. Default 1
    /// (greedy single reference); the CLI raises it at the top effort levels and by
    /// default.
    pub tile_max_refs: usize,
    /// Offer Nanopore blocks the k-mer graph coder (`fqxv_seq::graphcm`), which codes
    /// their sequence a quarter to a third smaller than the tiler. It takes some 0.5 us a
    /// base, on one thread per block, to write and again to read. Releases up to 0.10
    /// cannot read an archive of long Nanopore reads written with it
    /// ([`crate::feature::SEQUENCE_GRAPH`]). Default `false`; [`Params::for_level`] sets
    /// it at level 9, and so does the CLI by default.
    pub sequence_graph: bool,
    /// Code long Nanopore reads with the k-mer graph coder alone, in lanes and in blocks
    /// of up to 1 GiB of sequence. The library sets this itself, where
    /// [`Params::sequence_graph`] is on, that coder is far ahead of the others on the
    /// first reads and lanes cost it little there; set by hand it skips that test.
    /// Without it the graph coder codes a block in one lane. Default `false`.
    #[doc(hidden)]
    pub sequence_graph_alone: bool,
    /// Per-block raw-sequence byte budget; 0 (the default) means auto.
    ///
    /// Blocks are cut at whichever comes first — `block_reads` reads or this many
    /// raw sequence bytes. Long-read files hold few enough reads that the byte
    /// budget alone sets the block count, and blocks are the unit of decode
    /// parallelism and random access, so this is the granularity lever for
    /// long-read archives (issue #273). Auto resolves per platform: Nanopore gets
    /// [`LONGREAD_BLOCK_SEQ_BYTES`], everything else the 256 MiB cap. An explicit
    /// value is clamped to that cap; the CLI keeps `--block-reads`'s historical
    /// read-count-only semantics by pinning this to the cap when that flag is
    /// given. Ignored by the reorder path, which sizes its own blocks.
    pub block_seq_bytes: usize,
    /// Quality-stream segment count for within-block parallel decode/encode;
    /// 0 (the default) means auto.
    ///
    /// Long-read quality is one adaptive coding pass — measured at 92–98% of
    /// single-thread decode — so on long-read platforms the auto default codes
    /// it **chunked** ([`LONGREAD_QUALITY_CHUNKS`] segments: a serial warmup
    /// plus K−1 chunks that encode and decode in parallel), for a measured
    /// ~0.2–0.4% of archive size. `1` pins the serial (smallest) layout — the
    /// CLI's `--fast-level 9` does this — and an explicit K ≥ 2 forces that segment
    /// count. Short-read platforms are
    /// always serial (their quality decodes block-parallel already); the coder
    /// also falls back to serial for blocks too small to be worth segmenting.
    pub quality_chunks: usize,
    /// With [`Params::quality_chunks`] at 0 (auto), segment only Nanopore quality and
    /// leave PacBio's serial. No effect with an explicit segment count.
    ///
    /// For a caller that wants the smaller PacBio archive at the cost of decoding its
    /// quality on one thread a block. The CLI does not set it.
    pub quality_chunks_nanopore_only: bool,
    /// Per-member slot labels recorded in the archive, one per interleaved member
    /// (`"R1"`, `"I1"`, `"2"`, …). Purely descriptive: nothing in decode depends on
    /// them, they exist so `decompress_split` can restore the *original* per-slot
    /// file names rather than renaming positionally. A run whose read slots are
    /// empty over part of the run yields files numbered by original slot with gaps
    /// (`_2` and `_4`, no `_1`/`_3`), and without these that identity is lost —
    /// positional naming turns `_2`/`_4` back into `_1`/`_2`.
    ///
    /// Empty (the default) writes no labels, which is exactly the 1.0 header. When
    /// non-empty the length must equal the group size, and the labels ride in a
    /// *non-critical* header extension record, so a reader that predates them skips
    /// it and decodes the archive normally.
    pub member_labels: Vec<String>,
    /// Encrypt the archive with a passphrase (ChaCha20-Poly1305, per-block AEAD via
    /// `fqxv_crypt`). `None` (the default) writes a plain archive. See
    /// `docs/design/encryption.md`. Not supported together with [`Params::reorder`]
    /// (`--order any`/`shuffle`) in this release — [`encode_reordered`]
    /// refuses that combination.
    pub encrypt: Option<EncryptSpec>,
    /// Code short-read sequence against a reference assembled from the reads, if that
    /// makes the archive smaller ([`crate::feature::SHARED_REFERENCE`]). Read order is
    /// kept, unless [`Params::reorder`] and [`Params::regenerate_names`] ask for the
    /// opposite: then spots are sorted by position, which stores their positions in far
    /// less ([`crate::feature::UNORDERED`]). With only [`Params::reorder`] this layout
    /// is taken in place of clustering, for reads of 32 bases or more. Ignored for long
    /// reads, for more than four reads per spot, and where [`Params::reorder`] comes
    /// without [`Params::rescue`]. The CLI sets it by default. Writing a human genome takes
    /// about 40 GB of memory, and reading it about 21 GB.
    pub shared_reference: Option<SharedReference>,
    /// Fit a table to the file's qualities and code from it every block whose quality
    /// stream comes out smaller that way ([`crate::feature::STATIC_QUALITY`]). It
    /// applies to short reads whose qualities take at most four values after binning,
    /// one or two to a spot; anything else is coded as before, and the archive is
    /// never larger than without this. The CLI sets it by default. Reading only the
    /// quality of such an archive decodes its sequence too, and the shared reference if
    /// it has one ([`Params::shared_reference`]). `docs/design/static-quality.md` has the
    /// design.
    pub static_quality: bool,
    /// Code read names in the tokenizer's compact form
    /// ([`crate::feature::COMPACT_NAMES`]) in every block that comes out smaller that
    /// way. Releases up to 0.8 cannot read such an archive, so `None`, the default,
    /// allows it only if it saves enough on the first names of the input. `Some` settles
    /// it: with `Some(false)`, names stay readable by every release, unless
    /// [`Params::name_units`] is `Some(true)`.
    pub compact_names: Option<bool>,
    /// Code the UUIDs and number lists in read names apart from the rest
    /// ([`crate::feature::NAME_UNITS`]) in every block that comes out smaller that way.
    /// Releases up to 0.9 cannot read such an archive, so `None`, the default, allows it
    /// only if it saves enough on the first names of the input, and not beside a
    /// [`Params::compact_names`] of `Some(false)`. `Some` settles it. Where it is allowed,
    /// so is the compact form.
    pub name_units: Option<bool>,
    /// Code variable read lengths ([`crate::feature::CODED_LENS`]): entropy-coded in
    /// the sequence stream, and left out of the quality stream where that is in the
    /// same order. `Some(n)` does, with a model for each of `n` reads of a spot, and
    /// `Some(0)` does not. `None` (the default) decides on the first reads of the
    /// input: only if it saves enough there. Releases before the feature cannot read
    /// an archive that has it.
    pub coded_lens: Option<u8>,
    /// Memory, in bytes, that blocks of long reads may take together: fewer are coded
    /// at once if they would need more, but always one. `None` allows three quarters of
    /// what the machine and its control groups leave the process, read once at the
    /// start (Linux only; no limit elsewhere). It does not change the archive.
    ///
    /// Of the budget, half may go to copies of the quality model, and no more
    /// than 16 GiB if none is given here.
    pub memory: Option<u64>,
    /// What to record about the origin of the input: names and checksums of the source
    /// files, and metadata of the user's own. Asked for when all of the input has been
    /// read. Stored compressed at the end of the archive, and encrypted with the rest;
    /// [`read_metadata`] gives it back. Readers that do not know of it decode the archive
    /// all the same. `None`, the default, stores nothing.
    pub metadata: Option<MetadataSource>,
}

/// [`Params::encrypt`]'s payload: the passphrase (raw bytes — the caller decides
/// the encoding; see `fqxv_crypt::Passphrase`) and the Argon2id cost parameters to
/// use. `kdf` is not currently exposed as a CLI flag (the CLI always passes
/// [`fqxv_crypt::KdfParams::DEFAULT`]), but the field exists so a library caller —
/// or a future flag — can tune it without a signature change; the chosen params
/// travel with the archive (the header's encryption extension), so decode never
/// needs to know them independently.
#[derive(Clone)]
pub struct EncryptSpec {
    /// The passphrase's raw bytes.
    pub passphrase: Vec<u8>,
    /// Argon2id memory/time/parallelism cost.
    pub kdf: fqxv_crypt::KdfParams,
}

impl std::fmt::Debug for EncryptSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EncryptSpec")
            .field("passphrase", &"<redacted>")
            .field("kdf", &self.kdf)
            .finish()
    }
}

impl Default for Params {
    fn default() -> Self {
        Params {
            seq_order: 11,
            seq_hash_order: 0,
            seq_hash_bits: 0,
            block_reads: DEFAULT_BLOCK_READS,
            quality_binning: QualityBinning::Lossless,
            reorder: false,
            keep_order: false,
            rescue: true,
            regenerate_names: false,
            name_prefix: None,
            group_reads: false,
            spool: SpoolOptions::default(),
            threads: 0,
            platform: None,
            tile_band: 256,
            tile_max_refs: 1,
            sequence_graph: false,
            sequence_graph_alone: false,
            block_seq_bytes: 0,
            quality_chunks: 0,
            quality_chunks_nanopore_only: false,
            member_labels: Vec::new(),
            encrypt: None,
            shared_reference: None,
            static_quality: false,
            compact_names: None,
            name_units: None,
            coded_lens: None,
            memory: None,
            metadata: None,
        }
    }
}

/// Names on which [`Params::settle_names`] tries the newer forms.
pub(crate) const NAMES_SAMPLE: usize = 1 << 16;
/// How many bytes of them are tried with UUIDs and lists apart. Names that have those can be
/// kilobytes long, and it shows in a few thousand of them.
const UNITS_SAMPLE_BYTES: usize = 4 << 20;
/// How many bytes each form has to save, half a bit a name for a full sample. It is not worth an
/// archive that earlier releases cannot read for less: names that are only counters save
/// a frequency table or two, whatever their number.
const NAMES_MIN_SAVING: usize = 1 << 12;
/// How many bytes coded read lengths have to save on the first reads, and how many
/// bases of those reads there may be for each byte saved: about 0.003 bits a base,
/// some 1% of a HiFi archive. Reads of ten kilobases save less than that, and are left
/// readable by earlier releases.
const LENS_MIN_SAVING: u64 = 1 << 12;
const LENS_BASES_PER_BYTE: u64 = 3 << 10;

impl Params {
    /// The parameters of an effort level, 1 to 9: what the CLI's `--fast-level` sets, with
    /// everything else at its default. A higher value acts as 9.
    ///
    /// - The sequence context order rises to 11 at level 5. Levels 8 and 9 add the hashed
    ///   high-order model, which takes about `16 << bits` bytes for each active block.
    /// - Larger blocks train the models on more reads, at the cost of parallelism and
    ///   memory.
    /// - The tiler, which only Nanopore reads use, tries more references for each read
    ///   from level 7 on (about -14% sequence for 1.5 times its time at 7, -19% at 8), and
    ///   level 9 widens its band too.
    /// - Level 9 also offers Nanopore reads the k-mer graph coder
    ///   ([`Params::sequence_graph`]): a quarter to 40% off their sequence, for three
    ///   times the time to decode.
    /// - Level 9 keeps long reads in the largest blocks with serial quality. That saves a
    ///   few hundredths of a percent on PacBio and a percent or two on Nanopore, but
    ///   decodes no faster on 32 threads than on 2 (#273, #278). The lower levels leave
    ///   both to the library, which cuts long reads for parallel decoding.
    pub fn for_level(level: u8) -> Params {
        let (seq_hash_order, seq_hash_bits) = if level >= 8 { (13, 25) } else { (0, 0) };
        let (tile_band, tile_max_refs) = match level {
            0..=6 => (256, 1),
            7 => (256, 2),
            8 => (256, 4),
            _ => (768, 4),
        };
        let (block_seq_bytes, quality_chunks) = if level >= 9 { (usize::MAX, 1) } else { (0, 0) };
        Params {
            seq_order: level.min(5) + 6,
            seq_hash_order,
            seq_hash_bits,
            block_reads: match level {
                0..=2 => 128 << 10,
                3..=4 => 256 << 10,
                5..=6 => 1 << 20,
                7..=8 => 2 << 20,
                _ => 4 << 20,
            },
            block_seq_bytes,
            quality_chunks,
            tile_band,
            tile_max_refs,
            sequence_graph: level >= 9,
            ..Params::default()
        }
    }

    /// Decide [`Params::compact_names`] and [`Params::name_units`] on the reads `first`
    /// returns, unless they are settled already. Has to happen before a name is coded or the
    /// header written.
    pub(crate) fn settle_names(&mut self, first: impl FnOnce() -> RawBlock) -> Result<()> {
        if self.names_settled() {
            return Ok(());
        }
        self.settle_names_of(&first())
    }

    pub(crate) fn names_settled(&mut self) -> bool {
        if self.name_units.is_none() && self.compact_names == Some(false) {
            self.name_units = Some(false);
        }
        if self.name_units == Some(true) {
            self.compact_names = Some(true);
        }
        self.compact_names.is_some() && self.name_units.is_some()
    }

    /// [`Params::settle_names`] on a block that is at hand.
    pub(crate) fn settle_names_of(&mut self, first: &RawBlock) -> Result<()> {
        if !self.names_settled() {
            let n = first.n_reads().min(NAMES_SAMPLE);
            let names: Vec<&[u8]> = (0..n).map(|i| first.header(i)).collect();
            self.settle_units_of(&names)?;
            // With them the archive needs a new reader as it is.
            if self.names_settled() {
                return Ok(());
            }
            let old = fqxv_tokenizer::encode(&names)?.len();
            let saving = old - fqxv_tokenizer::encode_compact(&names)?.len();
            let compact = saving >= NAMES_MIN_SAVING;
            debug!(old, saving, compact, "name coding settled");
            self.compact_names = Some(compact);
        }
        Ok(())
    }

    /// Decide only [`Params::name_units`], and [`Params::compact_names`] if that follows, on
    /// the first `names`.
    pub(crate) fn settle_units_of(&mut self, names: &[&[u8]]) -> Result<()> {
        if !self.names_settled() && self.name_units.is_none() {
            let mut left = UNITS_SAMPLE_BYTES;
            let few = names.iter().take(NAMES_SAMPLE).take_while(|name| {
                left = left.saturating_sub(name.len());
                left > 0
            });
            let few = few.count();
            let saving = fqxv_tokenizer::units_saving(&names[..few])?;
            let units = saving >= NAMES_MIN_SAVING;
            debug!(few, saving, units, "name units settled");
            self.name_units = Some(units);
        }
        Ok(())
    }

    /// Decide [`Params::coded_lens`], unless it is settled, on the reads `first`, which
    /// come in spots of `group`.
    pub(crate) fn settle_lens(&mut self, first: &RawBlock, group: usize) {
        let n = first.n_reads().min(NAMES_SAMPLE);
        let bases: usize = first.lens[..n].iter().map(|&l| l as usize).sum();
        self.settle_lens_of(&first.lens[..n], &first.qual[..bases], group);
    }

    /// [`Params::settle_lens`] on the lengths and qualities of the first reads, at most
    /// [`NAMES_SAMPLE`] of them. `quals` may be left empty for long reads.
    pub(crate) fn settle_lens_of(&mut self, lens: &[u32], quals: &[u8], group: usize) {
        if self.coded_lens.is_some() {
            return;
        }
        let members = group.clamp(1, usize::from(u8::MAX)) as u8;
        let bases: u64 = lens.iter().map(|&l| u64::from(l)).sum();
        let mean = bases / lens.len().max(1) as u64;
        let size = |form| {
            let mut out = Vec::new();
            fqxv_range::lens::write(&mut out, lens, form);
            out.len() as u64
        };
        let plain = size(LensForm::Plain);
        let coded = plain - size(LensForm::Coded { members });
        let long = super::reorder::is_long_read(lens);
        let placed = self.shared_reference.is_some() && !long && mean >= SHORTEST_TO_PLACE;
        let saving = if self.reorder && !placed {
            // The clustered layout: qualities in an order of their own.
            coded
        } else {
            // Quality from a table stores no lengths to begin with.
            let mut seen = [false; 256];
            for &q in quals {
                seen[usize::from(self.quality_binning.apply(q))] = true;
            }
            let table = static_wanted(self, group)
                && !long
                && !quals.is_empty()
                && seen.iter().filter(|&&s| s).count() <= 4;
            let quality = match table {
                true => 0,
                false => plain - size(LensForm::Elsewhere),
            };
            // A read placed on the shared reference has its length coded there.
            quality + if placed { 0 } else { coded }
        };
        let on = saving >= LENS_MIN_SAVING && saving.saturating_mul(LENS_BASES_PER_BYTE) >= bases;
        debug!(saving, bases, on, "read length coding settled");
        self.coded_lens = Some(if on { members } else { 0 });
    }

    /// The form of the lengths in a sequence stream.
    pub(crate) fn sequence_lens(&self) -> LensForm {
        match self.coded_lens {
            Some(members @ 1..) => LensForm::Coded { members },
            _ => LensForm::Plain,
        }
    }

    /// The bit of the forms that a stream's read lengths may take.
    pub(crate) fn lens_feature(&self) -> u64 {
        match self.coded_lens {
            Some(1..) => crate::feature::CODED_LENS,
            _ => 0,
        }
    }

    /// Code a block's names in the form that was settled on.
    pub(crate) fn code_names(&self, names: &[&[u8]]) -> fqxv_tokenizer::Result<Vec<u8>> {
        match (self.name_units, self.compact_names) {
            (Some(true), _) => fqxv_tokenizer::encode_units(names),
            (_, Some(true)) => fqxv_tokenizer::encode_compact(names),
            _ => fqxv_tokenizer::encode(names),
        }
    }

    /// The bits of the forms that a block's names may take.
    pub(crate) fn names_feature(&self) -> u64 {
        let bit = |form, bit| if form == Some(true) { bit } else { 0 };
        bit(self.compact_names, crate::feature::COMPACT_NAMES)
            | bit(self.name_units, crate::feature::NAME_UNITS)
    }
}

/// Summary of a compress/decompress run.
#[derive(Debug, Default, Clone, Copy)]
pub struct Stats {
    /// Number of reads processed.
    pub reads: u64,
    /// Number of blocks.
    pub blocks: u64,
    /// Bytes written to the output.
    pub out_bytes: u64,
    /// Interleaved members per spot recorded in the archive (1 = single-end,
    /// 2 = paired). Meaningful for compression; 0 from decompression.
    pub group_size: u8,
}

/// Compress single-end FASTQ from `reader` into a `.fqxv` stream.
///
/// Streams the input through the block pipeline rather than buffering it whole
/// (a single-member [`compress_multi`]): the reader parses blocks one at a time
/// and hands them to a pool of compressors, so peak memory is bounded by the
/// blocks in flight, not the file size (#112). Output is byte-identical
/// regardless of thread count.
#[instrument(skip_all, fields(seq_order = params.seq_order, block_reads = params.block_reads, reorder = params.reorder, threads = params.threads))]
pub fn compress<'a, R: Read + Send + 'a, W: Write>(
    reader: R,
    writer: W,
    params: Params,
) -> Result<Stats> {
    if clusters(&params, 1) {
        return compress_reordered_whole(reader, writer, params, 1);
    }
    compress_multi(
        vec![Box::new(reader) as Box<dyn Read + Send + 'a>],
        writer,
        params,
    )
}

/// Widest interleaving [`detect_group_size`] will infer from read names: 4, the
/// single-cell R1/R2/I1/I2 layout. Wider spots need an explicit group size.
pub(crate) const MAX_AUTO_GROUP: usize = 4;

/// How many leading records [`compress_auto`] reads to decide whether a single
/// stream is interleaved per-spot data. Four spots at the widest layout we infer
/// is plenty to be confident while staying cheap for the common single-end case.
pub(crate) const AUTODETECT_PEEK: usize = 4 * MAX_AUTO_GROUP;

/// Read from `r` into `buf` until it holds `need` complete FASTQ records or the
/// reader is exhausted; returns `true` at EOF. A record is four newline-terminated
/// lines, so this counts to `4 * need` line terminators — unambiguous, unlike the
/// `@`-heuristic boundary finders, which matters because the count routes paired
/// vs single-end detection.
fn read_leading_records<R: Read>(r: &mut R, buf: &mut Vec<u8>, need: usize) -> Result<bool> {
    const STEP: usize = 64 << 10;
    let (mut lines, mut scan) = (0usize, 0usize);
    loop {
        while lines < need * 4 {
            match memchr::memchr(b'\n', &buf[scan..]) {
                Some(k) => {
                    scan += k + 1;
                    lines += 1;
                }
                None => break,
            }
        }
        if lines >= need * 4 {
            return Ok(false);
        }
        let before = buf.len();
        buf.resize(before + STEP, 0);
        let mut got = 0;
        while got < STEP {
            match r.read(&mut buf[before + got..])? {
                0 => {
                    buf.truncate(before + got);
                    return Ok(true);
                }
                k => got += k,
            }
        }
    }
}

/// Split a `/1`..`/4` member suffix off a read name: the rest of the name, and the
/// suffix digit if there is one. The one place that says what a mate suffix is.
pub(crate) fn split_mate(name: &[u8]) -> (&[u8], Option<u8>) {
    match name {
        [base @ .., b'/', m @ b'1'..=b'4'] => (base, Some(*m)),
        _ => (name, None),
    }
}

/// Split a read name into the base that identifies its *spot* and an optional
/// member marker. Handles the two conventions that actually mark a member: a
/// `/1`..`/4` name suffix, and the Casava mate field at the head of the
/// description (`@id 1:N:0:…` / `@id 2:N:0:…`).
///
/// The `:` is what makes a leading description digit a Casava mate field rather
/// than a numeric spot name. SRA deflines are `@RUN.5 5 length=150`, where that
/// second `5` is the spot name repeated on *every* member of the spot — reading
/// it as a member number made both mates of an interleaved SRA dump look like
/// member 5, and since [`detect_group_size`] wants members to be *distinct*,
/// equal markers vetoed the spot outright and the pairing was missed.
pub(crate) fn mate_key(rec: &noodles_fastq::Record) -> (&[u8], Option<u8>) {
    let name: &[u8] = rec.name().as_ref();
    if let (base, Some(m)) = split_mate(name) {
        return (base, Some(m));
    }
    let desc: &[u8] = rec.description().as_ref();
    let marker = match desc {
        [m @ b'1'..=b'4', b':', ..] => Some(*m),
        _ => None,
    };
    (name, marker)
}

/// True when a run of same-base records can be one spot: either no member is
/// marked (a bare repeated name, as interleaved SRA dumps emit) or every member
/// is marked and no two markers agree.
fn members_distinct(spot: &[(&[u8], Option<u8>)]) -> bool {
    if spot.iter().all(|(_, m)| m.is_none()) {
        return true;
    }
    let mut seen = 0u16;
    for (_, m) in spot {
        let Some(m) = m else { return false };
        let bit = 1u16 << (m - b'0');
        if seen & bit != 0 {
            return false;
        }
        seen |= bit;
    }
    true
}

/// Infer the interleaving of a single stream from its leading records.
///
/// Records of one spot share a name — bare-repeated, or plus a distinct member
/// marker — so the peek is cut into maximal runs of consecutive same-base names,
/// each run being one spot, and the layout is the common run length (up to
/// [`MAX_AUTO_GROUP`]). Anything ambiguous falls back to 1 (single-end), which is
/// always safe to archive.
///
/// Only *complete* runs count. The peek's final run is still open unless the
/// whole stream fit inside the peek (`saw_stream_end`), and counting a truncated
/// run would infer a narrower layout than the file really has — a 3-member
/// layout peeked 16 records deep ends on a 1-record fragment, which would
/// otherwise disagree with the five complete runs before it and fall back to 1.
///
/// The previous rule only ever compared records pairwise, so a 4-member spot
/// sharing one name — 10x R1/R2/I1/I2 as `sracha`/`fasterq-dump` emit it —
/// satisfied it at every pair and was archived as *paired*. `--split` then wrote
/// two files that each interleaved two real slots, at two different read lengths,
/// with no warning: the same shape rnabioco/sracha-rs#84 reports.
pub(crate) fn detect_group_size(peeked: &[noodles_fastq::Record], saw_stream_end: bool) -> u8 {
    let keys: Vec<(&[u8], Option<u8>)> = peeked.iter().map(mate_key).collect();
    let mut runs: Vec<usize> = Vec::new();
    let mut start = 0usize;
    for i in 1..=keys.len() {
        if i < keys.len() && keys[i].0 == keys[start].0 {
            continue;
        }
        if i < keys.len() || saw_stream_end {
            if !members_distinct(&keys[start..i]) {
                return 1;
            }
            runs.push(i - start);
        }
        start = i;
    }
    let g = match runs.split_first() {
        Some((&first, rest)) if rest.iter().all(|&r| r == first) => first,
        _ => return 1,
    };
    if (2..=MAX_AUTO_GROUP).contains(&g) {
        g as u8
    } else {
        1
    }
}

/// Compress a single FASTQ stream, auto-detecting its per-spot interleaving from
/// the leading read names (see `detect_group_size`) — paired, or single-cell up to
/// four members (R1/R2/I1/I2). This is what the CLI uses for a lone input, so
/// `sracha get -Z … | fqxv compress -` archives a download with the right spot
/// grouping and no flag. Detection only promotes on unambiguous spot names;
/// otherwise it behaves exactly like [`compress`]. `reorder` mode honours the
/// detected grouping too: grouped input is globally clustered and a permutation
/// restores the interleaving (see `encode_reordered`).
#[instrument(skip_all, fields(seq_order = params.seq_order, block_reads = params.block_reads, reorder = params.reorder, threads = params.threads))]
pub fn compress_auto<'a, R: Read + Send + 'a, W: Write>(
    mut reader: R,
    writer: W,
    mut params: Params,
) -> Result<Stats> {
    // Read only enough to peek the leading records for layout detection. FASTQ is
    // strictly four lines per record, so `AUTODETECT_PEEK` records is exactly
    // `4 * AUTODETECT_PEEK` complete lines — no whole-file buffer just to decide.
    let mut prefix = Vec::new();
    let eof = read_leading_records(&mut reader, &mut prefix, AUTODETECT_PEEK)?;

    // Read by the parser that all reads go through, so that input which is not FASTQ is
    // reported in the same way from the first read on.
    let mut head = &prefix[..];
    let (mut def, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    let mut peeked: Vec<noodles_fastq::Record> = Vec::with_capacity(AUTODETECT_PEEK);
    while peeked.len() < AUTODETECT_PEEK {
        let read = read_raw_record(&mut head, &mut def, &mut seq, &mut qual);
        if !read.map_err(|e| e.at_read(0, peeked.len() as u64 + 1))? {
            break;
        }
        let at = memchr::memchr2(b' ', b'\t', &def).unwrap_or(def.len());
        let (name, rest) = def.split_at(at);
        let definition =
            noodles_fastq::record::Definition::new(name, rest.get(1..).unwrap_or_default());
        peeked.push(noodles_fastq::Record::new(
            definition,
            seq.clone(),
            qual.clone(),
        ));
    }
    // The peek's last record is genuinely the stream's last only if the reader
    // ran dry *and* the peek stopped short of its own cap — at the cap there may
    // be more records sitting in `prefix` beyond the ones we decoded.
    let g = detect_group_size(&peeked, eof && peeked.len() < AUTODETECT_PEEK);
    // Mean sequence length over the peeked records: long reads (nanopore/PacBio)
    // want the buffered shared-reference layout (issue #168), so they can't take
    // the streaming single-end shortcut below.
    let long_read = {
        let (sum, n) = peeked.iter().fold((0u64, 0u64), |(s, n), r| {
            (s + r.sequence().len() as u64, n + 1)
        });
        n > 0 && sum / n > REORDER_MAX_MEAN_LEN
    };
    info!(
        group_size = g,
        reorder = params.reorder,
        long_read,
        "detected layout"
    );

    if params.group_reads && long_read && g == 1 {
        let platform = resolve_platform_buf(params.platform, &prefix);
        return compress_grouped(prefix.as_slice().chain(reader), writer, params, platform);
    }

    // Single-end, non-reorder: stream the peeked prefix then the rest through the
    // drive path (#112) instead of buffering the whole input. The other layouts
    // need the whole input — reorder for its global clustering, interleaved for
    // spot regrouping, long-read for its whole-file shared reference (#168) — so
    // they complete the buffer.
    //
    // Explicit Nanopore is the exception among long reads: #211 disabled its
    // whole-file shared reference (the consensus is too noisy to pay off), so the
    // only reason to buffer is gone. Streaming produces a byte-identical archive —
    // `compress_multi` cuts blocks at the same `MAX_BLOCK_SEQ_BYTES` budget as the
    // buffered `block_ranges`, and with no shared reference each Nanopore block
    // codes with the same plain per-block codec either way — while holding one
    // block instead of the whole file (the ~25% peak-heap sink, #225). It must be
    // *explicit* Nanopore: the streaming path detects platform from read names,
    // which is `Unknown` for SRA-style names, so an auto-detected ONT set still
    // takes the buffered path that content-classifies it.
    //
    // An auto-detected ONT set streams too: the peek already holds the leading
    // records `resolve_platform_buf` consults (`PLATFORM_PEEK == AUTODETECT_PEEK`),
    // so classifying it here yields exactly the verdict the buffered path would
    // reach, and pinning that verdict as the explicit platform makes the streaming
    // path record and code it identically. Anything not classified Nanopore keeps
    // the buffered route.
    let stream_ok = auto_stream_ok(&prefix, long_read, &mut params);
    if g == 1 && !clusters(&params, 1) && stream_ok {
        return compress(prefix.as_slice().chain(reader), writer, params);
    }
    if g > 1 && !long_read && shared_wanted(&params, usize::from(g)) {
        params.platform = Some(resolve_platform_buf(params.platform, &prefix));
        let whole = Box::new(prefix.as_slice().chain(reader)) as Box<dyn Read + Send + '_>;
        return compress_streams(vec![whole], usize::from(g), writer, params);
    }
    if !eof {
        reader.read_to_end(&mut prefix)?;
    }
    if g > 1 {
        check_spot_coherence(&prefix, g as usize);
    }
    if clusters(&params, usize::from(g)) {
        let all = buffer_records(&prefix[..])?;
        drop(prefix); // the whole input: not needed once its records are buffered
        return encode_reordered(all, writer, params, g);
    }
    compress_buffered(&prefix, writer, params, g)
}

/// Decide whether a long-read single-end input may take the streaming path.
/// Explicit Nanopore always may. With no explicit platform, the peeked prefix is
/// classified exactly as the buffered path would (names, then read content); a
/// Nanopore verdict is pinned into `params.platform` so the streaming path does
/// not re-detect from names alone (SRA names -> `Unknown`). Any other verdict, or
/// an explicit non-Nanopore platform, requires buffering.
pub(crate) fn auto_stream_ok(prefix: &[u8], long_read: bool, params: &mut Params) -> bool {
    if !long_read {
        return true;
    }
    match params.platform {
        Some(p) => p == Platform::Nanopore,
        None => {
            if resolve_platform_buf(None, prefix) == Platform::Nanopore {
                params.platform = Some(Platform::Nanopore);
                true
            } else {
                false
            }
        }
    }
}

/// The base name shared by every member of one spot: the definition line up to
/// its first separator, minus a `/1`..`/4` member suffix. The raw-bytes analogue
/// of [`mate_key`]'s first element, for the paths that never build a `noodles`
/// record.
pub(crate) fn spot_base(def: &[u8]) -> &[u8] {
    let end = def
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(def.len());
    split_mate(&def[..end]).0
}

/// The part of a definition line that the mates of a spot share: everything up to
/// the first blank, without a `/1`..`/4` suffix. Public for the command line, which
/// compares the first reads of its input files.
#[doc(hidden)]
#[must_use]
pub fn spot_name(def: &[u8]) -> &[u8] {
    spot_base(def)
}

/// Whether `prefix` can start a read name: 1 to 128 printable ASCII characters, none
/// of them a blank, so that it stays one word of one line.
#[must_use]
pub fn valid_name_prefix(prefix: &str) -> bool {
    (1..=128).contains(&prefix.len()) && prefix.bytes().all(|b| b.is_ascii_graphic())
}

/// The SRA run accession a read name starts with (`SRR123.45 …`), if it does.
pub(crate) fn accession_of(header: &[u8]) -> Option<&[u8]> {
    let name = header.split(|&b| b == b' ' || b == b'\t').next()?;
    if !matches!(name.get(..3), Some(b"SRR" | b"ERR" | b"DRR")) {
        return None;
    }
    let dot = name.iter().position(|&b| b == b'.')?;
    let run = &name[3..dot];
    let numbered = name.get(dot + 1).is_some_and(u8::is_ascii_digit);
    (!run.is_empty() && run.iter().all(u8::is_ascii_digit) && numbered).then(|| &name[..dot])
}

/// Running tally of spots whose members disagree on their base name.
///
/// With `G > 1` the layout is purely positional — member `i` of every spot is
/// written to output `i` — so a stream that loses one member somewhere in the
/// middle shifts every later read into the wrong mate file. The read count stays
/// a clean multiple of `G`, so neither the spot-multiple check nor any CRC can
/// see it; only the names can. That is exactly what
/// `fasterq-dump --split-files` produces for a spot whose `READ_LEN` slot is 0 —
/// it writes no record at all for the empty slot (rnabioco/sracha-rs#76).
///
/// This warns rather than rejects: mates whose names genuinely disagree are
/// unusual but legal, and the archive is still byte-lossless either way. What is
/// wrong is only the spot grouping, which does not bite until `--split`.
#[derive(Default)]
pub(crate) struct SpotCoherence {
    spots: u64,
    bad: u64,
    first_bad: Option<u64>,
}

impl SpotCoherence {
    /// Record one spot, given its members' raw definition lines.
    pub(crate) fn observe<T: AsRef<[u8]>>(&mut self, defs: &[T]) {
        let base = spot_base(defs[0].as_ref());
        if defs[1..].iter().any(|d| spot_base(d.as_ref()) != base) {
            self.bad += 1;
            self.first_bad.get_or_insert(self.spots);
        }
        self.spots += 1;
    }

    /// Count in the spots of `part`, the first of which is spot `from` of the run.
    /// Parts may come in any order.
    pub(crate) fn add(&mut self, from: u64, part: &SpotCoherence) {
        self.spots += part.spots;
        self.bad += part.bad;
        let first = part.first_bad.map(|i| from + i);
        self.first_bad = match (self.first_bad, first) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        };
    }

    /// Emit one warning covering the whole run, if any spot disagreed.
    pub(crate) fn finish(&self, g: usize) {
        if let Some(first) = self.first_bad {
            warn!(
                group_size = g,
                spots = self.spots,
                mismatched_spots = self.bad,
                first_mismatched_spot = first,
                "members of a spot do not share a read name — the inputs look \
                 out of step, so reads may be assigned to the wrong mate on \
                 --split (a converter that drops zero-length reads instead of \
                 emitting them does this)"
            );
        }
    }
}

/// [`SpotCoherence`] over an in-memory interleaved stream, without a second full
/// parse: FASTQ is strictly four lines per record, so every fourth line is a
/// definition. Bails out silently the moment that assumption does not hold —
/// the real parser runs next and reports malformed input far better than a
/// heuristic scan could.
fn check_spot_coherence(buf: &[u8], g: usize) {
    let mut cohere = SpotCoherence::default();
    let mut defs: Vec<&[u8]> = Vec::with_capacity(g);
    let mut line_no = 0usize;
    let mut pos = 0usize;
    while pos < buf.len() {
        let end = memchr::memchr(b'\n', &buf[pos..]).map_or(buf.len(), |k| pos + k);
        if line_no.is_multiple_of(4) {
            let mut def = &buf[pos..end];
            if def.last() == Some(&b'\r') {
                def = &def[..def.len() - 1];
            }
            match def.split_first() {
                Some((b'@', rest)) => defs.push(rest),
                _ => return,
            }
            if defs.len() == g {
                cohere.observe(&defs);
                defs.clear();
            }
        }
        line_no += 1;
        pos = end + 1;
    }
    cohere.finish(g);
}

/// Compress a single FASTQ stream whose records are *already* interleaved per
/// spot (`m0₀, m1₀, …, m0₁, m1₁, …`) — e.g. the interleaved paired output of
/// `sracha get -Z`. Equivalent to [`compress_multi`] but from one reader, so a
/// download can be archived in one pass with nothing hitting disk.
///
/// `group_size` is the number of interleaved members per spot (2 = paired). The
/// stream's total record count must be a multiple of `group_size`; a trailing
/// partial spot is an error. Restore with [`decompress_split`], or stream
/// interleaved with [`decompress`].
#[instrument(skip_all, fields(seq_order = params.seq_order, block_reads = params.block_reads, group_size, threads = params.threads))]
pub fn compress_interleaved<R: Read + Send, W: Write>(
    mut reader: R,
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    let g = group_size.max(1);
    if g == 1 {
        return compress(reader, writer, params);
    }
    if shared_wanted(&params, usize::from(g)) {
        return compress_streams(vec![Box::new(reader)], usize::from(g), writer, params);
    }
    let mut buf = Vec::new();
    reader.read_to_end(&mut buf)?;
    check_spot_coherence(&buf, g as usize);
    if clusters(&params, usize::from(g)) {
        let all = buffer_records(&buf[..])?;
        drop(buf); // the whole input: not needed once its records are buffered
        return encode_reordered(all, writer, params, g);
    }
    compress_buffered(&buf, writer, params, g)
}

/// Confirm members 1..G are also spent once member 0 hits EOF. The interleaving
/// loops only ever touch a member after member 0, so a *short* member 0 ends the
/// archive early and drops the surplus reads from the longer files into a
/// well-formed, plausible-looking archive — the one unequal-count direction that
/// fails silently rather than loudly.
fn members_at_eof<R: BufRead>(fqs: &mut [R], reads: u64) -> Result<()> {
    let (mut def, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    for fq in fqs.iter_mut().skip(1) {
        if read_raw_record(fq, &mut def, &mut seq, &mut qual)? {
            return Err(Error::UnequalInputs { shortest: 0, reads });
        }
    }
    Ok(())
}

/// Compress `G >= 1` per-spot read files (paired mates, single-cell R1/R2/I1/I2,
/// …) into one `.fqxv` stream, interleaving them.
///
/// Readers are consumed in lockstep; unequal read counts are an error, whichever
/// member runs out first. Restore with [`decompress_split`], or stream
/// interleaved with [`decompress`].
#[instrument(skip_all, fields(seq_order = params.seq_order, block_reads = params.block_reads, inputs = readers.len(), threads = params.threads))]
pub fn compress_multi<'a, W: Write>(
    readers: Vec<Box<dyn Read + Send + 'a>>,
    writer: W,
    params: Params,
) -> Result<Stats> {
    let g = readers.len();
    if g == 0 {
        return Err(Error::Malformed("no input readers"));
    }
    if g > u8::MAX as usize {
        return Err(Error::Malformed("too many interleaved inputs"));
    }
    compress_streams(readers, g, writer, params)
}

/// Buffer in front of each input of [`compress_streams`], in bytes. Every refill is a
/// call through `dyn Read`, usually into a decompressor or a pipe.
const INPUT_BUFFER: usize = 1 << 20;

/// [`compress_multi`] for spots of `g` reads, either one from each reader or all from the
/// only one.
fn compress_streams<'a, W: Write>(
    readers: Vec<Box<dyn Read + Send + 'a>>,
    g: usize,
    writer: W,
    params: Params,
) -> Result<Stats> {
    let files = readers.len();
    let mut fqs: Vec<BufReader<Box<dyn Read + Send + 'a>>> = readers
        .into_iter()
        .map(|r| BufReader::with_capacity(INPUT_BUFFER, r))
        .collect();
    // Per-member scratch buffers, reused across records (raw definition line,
    // sequence, quality). `read_raw_record` keeps the header byte-exact.
    let mut defs: Vec<Vec<u8>> = vec![Vec::new(); g];
    let mut seqs: Vec<Vec<u8>> = vec![Vec::new(); g];
    let mut quals: Vec<Vec<u8>> = vec![Vec::new(); g];

    // Separate inputs can fall out of step too: a converter that drops a spot's
    // zero-length read from one file and a different spot's from another leaves
    // the counts equal but the spots misaligned (see `SpotCoherence`).
    let mut cohere = SpotCoherence::default();

    if clusters(&params, g) {
        // Buffer every spot in interleaved order (m0₀, m1₀, …), then globally
        // cluster; the stored permutation restores this spot order on decode, so
        // grouped reorder is order-preserving and de-interleaves cleanly.
        if g > 1 {
            // Members are independent files: parse each on its own thread, then interleave the
            // parsed records. Same `RawBlock`, same errors, so the archive is unchanged.
            let parts: Vec<Result<RawBlock>> = std::thread::scope(|sc| {
                let hs: Vec<_> = fqs
                    .iter_mut()
                    .enumerate()
                    .map(|(i, fq)| {
                        sc.spawn(move || -> Result<RawBlock> {
                            let mut blk = RawBlock::default();
                            let (mut d, mut s, mut q) = (Vec::new(), Vec::new(), Vec::new());
                            while read_raw_record(fq, &mut d, &mut s, &mut q)
                                .map_err(|e| e.at_read(i, blk.n_reads() as u64 + 1))?
                            {
                                blk.push_raw(&d, &s, &q);
                            }
                            Ok(blk)
                        })
                    })
                    .collect();
                hs.into_iter()
                    .map(|h| h.join().expect("reader thread panicked"))
                    .collect()
            });
            let parts: Vec<RawBlock> = parts.into_iter().collect::<Result<_>>()?;
            let n0 = parts[0].n_reads();
            if parts.iter().any(|p| p.n_reads() != n0) {
                let (shortest, reads) = parts
                    .iter()
                    .map(RawBlock::n_reads)
                    .enumerate()
                    .min_by_key(|&(_, n)| n)
                    .unwrap_or_default();
                return Err(Error::UnequalInputs {
                    shortest,
                    reads: reads as u64,
                });
            }
            let mut all = RawBlock::default();
            all.header_buf
                .reserve_exact(parts.iter().map(|p| p.header_buf.len()).sum());
            all.header_ends.reserve_exact(n0 * g);
            all.lens.reserve_exact(n0 * g);
            all.seq
                .reserve_exact(parts.iter().map(|p| p.seq.len()).sum());
            all.qual
                .reserve_exact(parts.iter().map(|p| p.qual.len()).sum());
            let mut so = vec![0usize; g];
            let mut hdrs: Vec<&[u8]> = Vec::with_capacity(g);
            for i in 0..n0 {
                hdrs.clear();
                for (j, p) in parts.iter().enumerate() {
                    let l = p.lens[i] as usize;
                    let h = p.header(i);
                    all.push_raw(h, &p.seq[so[j]..so[j] + l], &p.qual[so[j]..so[j] + l]);
                    so[j] += l;
                    hdrs.push(h);
                }
                cohere.observe(&hdrs);
            }
            drop(parts);
            cohere.finish(g);
            return encode_reordered(all, writer, params, g as u8);
        }
        let mut all = RawBlock::default();
        loop {
            for j in 0..g {
                let read = read_raw_record(
                    &mut fqs[j % files],
                    &mut defs[j],
                    &mut seqs[j],
                    &mut quals[j],
                );
                if !read.map_err(|e| e.at_read(j % files, all.n_reads() as u64 + 1))? {
                    if j == 0 {
                        members_at_eof(&mut fqs, all.n_reads() as u64)?;
                        cohere.finish(g);
                        return encode_reordered(all, writer, params, g as u8);
                    }
                    return Err(Error::PartialSpot(g));
                }
            }
            if g > 1 {
                cohere.observe(&defs);
            }
            for j in 0..g {
                all.push_raw(&defs[j], &seqs[j], &quals[j]);
            }
        }
    }

    // An empty buffer passes the cutter's large reads straight on.
    compress_cut(Cutter::new(fqs, g), g, writer, params)
}

/// The part of [`compress_streams`] that takes its input a block at a time.
fn compress_cut<R: Read + Send, W: Write>(
    mut input: Cutter<R>,
    g: usize,
    writer: W,
    mut params: Params,
) -> Result<Stats> {
    // Keep whole spots together: round the block target down to a multiple of g.
    let block_reads = (params.block_reads / g).max(1) * g;
    // Look at the first spot, so the platform can be detected before the header is
    // written. It stays in the first block.
    let (headers, lens) = input.first_spot()?;
    let refs: Vec<&[u8]> = headers.iter().map(Vec::as_slice).collect();
    let platform = params.platform.unwrap_or_else(|| detect_platform(&refs));
    // Platform-resolved byte budget: must match `compress_buffered_plain`'s so an
    // explicit-Nanopore stream cuts the same blocks as the buffered path (#211's
    // byte-identical claim). A byte cut still lands on a spot boundary.
    let mut seq_budget = resolve_block_seq_bytes(&params, platform);
    let shared = shared_wanted(&params, g);
    // The shared reference is for short reads. Long reads keep the layouts that need the
    // whole input, so take all of it here. Nanopore codes the same either way, and streams.
    let whole = shared && params.platform != Some(Platform::Nanopore) && is_long_read(&lens);
    let g = g as u8;
    if whole {
        let all = input.block(usize::MAX, usize::MAX)?;
        let all = all.map(TextBlock::parse).unwrap_or_default();
        let text = super::reorder::serialize_block(&all);
        drop(all);
        input.report();
        drop(input);
        return compress_buffered(&text, writer, params, g);
    }
    // An explicit block size is followed, and an archive that drops the order has its own
    // way of cutting blocks.
    let growing = params
        .shared_reference
        .as_ref()
        .filter(|_| shared && params.block_seq_bytes == 0 && !drops_order(&params))
        .filter(|_| !is_long_read(&lens))
        .map(|s| (s.split_bases, s.min_blocks.max(1) as u64));
    // Nanopore reads the k-mer graph coder may have: the first block says whether it can
    // do without the other codecs, and if so that block and the others grow to what it
    // takes them at.
    let mut first = None;
    if !shared && graph_wanted(platform, &params) && !params.sequence_graph_alone {
        first = input.block(block_reads, seq_budget)?.map(TextBlock::parse);
    }
    if let Some(block) = &mut first {
        let pool = build_pool_within(params.threads, params.memory)?;
        let sample = seq_budget.min(GRAPH_ALONE_STREAM_SAMPLE);
        if pool.install(|| graph_alone(&block.lens, &block.seq, sample, &params, platform))? {
            info!("coding the sequence with the k-mer graph coder alone");
            params.sequence_graph_alone = true;
            seq_budget = resolve_block_seq_bytes(&params, platform);
            let reads = block_reads.saturating_sub(block.n_reads());
            let bases = seq_budget.saturating_sub(block.seq.len());
            if let Some(more) = input.block(reads, bases)? {
                block.append(more.parse());
            }
        }
    }
    let mut before = 0u64;
    let mut next = || {
        let budget = growing.map_or(seq_budget, |(least, blocks)| {
            let grown = least.max(before / blocks);
            usize::try_from(grown).map_or(seq_budget, |b| b.clamp(1, seq_budget))
        });
        let block = input.block(block_reads, budget)?;
        before += block.as_ref().map_or(0, TextBlock::bases);
        Ok(block)
    };
    let stats = if shared {
        compress_shared(writer, params, g, platform, next)?
    } else {
        drive(writer, params, g, platform, || match first.take() {
            Some(block) => Ok(Some(Cut::Parsed(block))),
            None => Ok(next()?.map(Cut::Text)),
        })?
    };
    input.report();
    Ok(stats)
}

/// Mean sequence length over the first few FASTQ records of a buffer, for routing
/// the long-read shared-reference path without a full parse. Mirrors
/// [`mean_read_len`](super::reorder::mean_read_len) over a small sample; returns 0
/// for empty or unparseable input (so it is never treated as long-read).
fn sample_mean_read_len(buf: &[u8]) -> u64 {
    const SAMPLE: u64 = 256;
    let mut fq = noodles_fastq::io::Reader::new(buf);
    let mut rec = noodles_fastq::Record::default();
    let (mut sum, mut n) = (0u64, 0u64);
    while n < SAMPLE {
        match fq.read_record(&mut rec) {
            Ok(0) | Err(_) => break,
            Ok(_) => {
                sum += rec.sequence().len() as u64;
                n += 1;
            }
        }
    }
    sum.checked_div(n).unwrap_or(0)
}

/// Compress an in-memory FASTQ buffer. Long-read, non-reorder input is routed to
/// the shared whole-file reference layout ([`compress_longread_shared_ref`], issue
/// #168); everything else uses the plain per-block layout
/// ([`compress_buffered_plain`]).
pub(crate) fn compress_buffered<W: Write>(
    buf: &[u8],
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    let pool = build_pool_within(params.threads, params.memory)?;
    compress_buffered_on(&pool, buf, writer, params, group_size, None)?
        .ok_or(Error::Malformed("no archive written"))
}

/// The most bytes the sequence of an archive may take before the archive is given up.
///
/// The bound may be set while the archive is being written, by whoever is writing the
/// one it is compared with. Every total that is checked against it is kept, so the
/// outcome ([`SeqLimit::exceeded`]) is the same whenever the bound arrives: an early
/// bound only saves work.
#[derive(Debug)]
pub(crate) struct SeqLimit {
    /// `u64::MAX` until it is known.
    bound: AtomicU64,
    /// The largest total checked so far.
    largest: AtomicU64,
}

impl SeqLimit {
    pub(crate) fn new(bound: u64) -> Self {
        SeqLimit {
            bound: AtomicU64::new(bound),
            largest: AtomicU64::new(0),
        }
    }

    /// A limit whose bound [`SeqLimit::set`] gives later.
    pub(crate) fn unknown() -> Self {
        SeqLimit::new(u64::MAX)
    }

    pub(crate) fn set(&self, bound: u64) {
        self.bound.store(bound, Ordering::SeqCst);
    }

    /// Whether the archive may still be finished with `total` bytes of sequence.
    fn admits(&self, total: u64) -> bool {
        self.largest.fetch_max(total, Ordering::SeqCst);
        total <= self.bound.load(Ordering::SeqCst)
    }

    /// Whether any total checked is above the bound.
    pub(crate) fn exceeded(&self) -> bool {
        self.largest.load(Ordering::SeqCst) > self.bound.load(Ordering::SeqCst)
    }
}

/// [`compress_buffered`], or `None` as soon as the sequence is known to take more than
/// `seq_limit` bytes, with nothing useful written. Only the shared-reference path looks
/// at the limit: it codes all sequence before it writes, so stopping there saves coding
/// the qualities.
#[cfg(test)]
pub(crate) fn compress_buffered_within<W: Write>(
    buf: &[u8],
    writer: W,
    params: Params,
    group_size: u8,
    seq_limit: Option<u64>,
) -> Result<Option<Stats>> {
    let pool = build_pool_within(params.threads, params.memory)?;
    let seq_limit = seq_limit.map(SeqLimit::new);
    compress_buffered_on(&pool, buf, writer, params, group_size, seq_limit.as_ref())
}

/// [`compress_buffered`] on a pool the caller built, which may be coding something else
/// at the same time. With a `seq_limit`, `None` if the sequence is found to be above it.
pub(crate) fn compress_buffered_on<W: Write>(
    pool: &rayon::ThreadPool,
    buf: &[u8],
    writer: W,
    mut params: Params,
    group_size: u8,
    seq_limit: Option<&SeqLimit>,
) -> Result<Option<Stats>> {
    // Neither layout below reorders reads.
    params.reorder = false;
    // Long reads carry cross-read redundancy the within-read model can't see; a
    // single whole-file consensus reference, coded against by every block, captures
    // it once instead of re-storing a reference per block. Short reads keep the
    // plain layout (the reference buys nothing and the streaming path is cheaper).
    if sample_mean_read_len(buf) > super::reorder::REORDER_MAX_MEAN_LEN {
        // The shared whole-file reference (#168) pays off on low-error long reads
        // (PacBio HiFi): a clean consensus is cheap to store once and cheap to code
        // against. On high-error Nanopore the consensus is noisy, so the reference
        // frame costs more than coding against it saves and the whole-file gate
        // ALWAYS rejects it (#184) — but only after building the whole-file reference
        // AND coding every block against it (`encode_against`), a second full
        // long-read assembly per block that profiling put at ~45% of ONT compress
        // CPU, all thrown away. Skip the shared path on Nanopore and go straight to
        // the plain layout it would fall back to regardless: **byte-identical**
        // output at ~2.3x the speed (measured 7:20 -> 3:11 on a 600 MB E. coli ONT
        // file). Mirrors the #206 LZMA platform gate. (Peak RSS is ~neutral: the
        // plain fallback fans more blocks out concurrently, which offsets the freed
        // second assembly; candidate sequentialization reins the per-block peak in.)
        if resolve_platform_buf(params.platform, buf) != Platform::Nanopore {
            return compress_longread_shared_ref(pool, buf, writer, params, group_size, seq_limit);
        }
    }
    compress_plain_on(pool, buf, writer, params, group_size).map(Some)
}

/// Plain per-block layout: parse the buffer in parallel into blocks, then compress
/// the blocks (in parallel) and write them in order. `group_size` is the
/// interleaving already determined by the caller. This is the layout for short
/// reads and the fallback when the long-read shared reference does not pay off.
#[cfg(test)]
pub(crate) fn compress_buffered_plain<W: Write>(
    buf: &[u8],
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    let pool = build_pool_within(params.threads, params.memory)?;
    compress_plain_on(&pool, buf, writer, params, group_size)
}

fn compress_plain_on<W: Write>(
    pool: &rayon::ThreadPool,
    buf: &[u8],
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    let g = group_size.max(1) as usize;
    // Keep whole spots together: round the block target down to a multiple of g.
    let block_reads = (params.block_reads.max(1) / g).max(1) * g;
    debug!(
        threads = pool.current_num_threads(),
        block_reads,
        group_size,
        backend = ?fqxv_rans::Backend::detect(),
        "compress pool ready"
    );
    let (chunks, gstart, _n) = parse_chunks(buf, g, pool)?;
    let platform = resolve_platform_buf(params.platform, buf);
    // Byte-budgeted row-group ranges (min of block_reads and a raw-sequence byte
    // cap, on whole-spot boundaries) — a pure function of the read lengths and the
    // resolved platform, so determinism holds regardless of thread count.
    let ranges = block_ranges(
        &chunks,
        block_reads,
        resolve_block_seq_bytes(&params, platform),
        g,
    );
    let source = BlockSource::Parsed {
        buf,
        chunks: &chunks,
        gstart: &gstart,
    };
    write_plain_layout(
        writer,
        &source,
        &ranges,
        &params,
        group_size,
        platform,
        pool,
        PlainStreams::Sequence(&[], Contenders::ALL),
    )
}

/// The per-block streams a caller of [`write_plain_layout`] already coded while
/// deciding between layouts, so the writer does not code them again.
#[derive(Clone, Copy)]
pub(crate) enum PlainStreams<'a> {
    /// The sequence streams of the leading blocks: all of them, just the ones a probe
    /// coded, or none. The writer codes names and quality for those, and all three
    /// streams for the rest.
    Sequence(&'a [Vec<u8>], Contenders),
    /// Every block's names and sequence streams; the writer codes only quality.
    NamesSequence(&'a [(Vec<u8>, Vec<u8>)]),
}

/// Write the plain per-block layout: header, blocks in order, footer.
///
/// `streams` says which per-block streams the caller has already coded.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_plain_layout<W: Write>(
    writer: W,
    source: &BlockSource<'_>,
    ranges: &[(usize, usize)],
    params: &Params,
    group_size: u8,
    platform: Platform,
    pool: &rayon::ThreadPool,
    streams: PlainStreams<'_>,
) -> Result<Stats> {
    let seal = seal_for(params)?;
    let cipher = seal.as_ref().map(|s| &s.0);
    let mut params = params.clone();
    if let Some(&(gs, ge)) = ranges.first() {
        // Whole spots, as everywhere.
        let head = ge.min(gs + NAMES_SAMPLE.next_multiple_of(usize::from(group_size.max(1))));
        if !params.names_settled() {
            params.settle_names_of(&source.build(gs, head)?)?;
        }
        if params.coded_lens.is_none() {
            params.settle_lens(&source.build(gs, head)?, usize::from(group_size.max(1)));
        }
    }
    let ctxmix = source.any_takes_ctxmix(ranges);
    // Every long block takes that mode, and only those are offered the graph coder.
    params.sequence_graph &= ctxmix;
    let params = &params;
    // The quality table, fitted to an even sample of the whole input, and the first
    // block's quality coded from it: only if that block pays for the table.
    let g = usize::from(group_size.max(1));
    let statics = match ranges.first() {
        Some(&(gs, ge)) if static_wanted(params, g) => pool.install(|| {
            let n_reads = ranges.last().map_or(0, |r| r.1);
            let first = source.build(gs, ge)?;
            // The table never codes a block of long reads, so it could not be kept. A
            // sample of them would take as much memory as many blocks.
            if is_long_read(&first.lens) {
                return Ok(None);
            }
            // A sample with more than four quality values gives no table. The first
            // block may still have four, as a streamed input's would.
            let table = match fit_buffered(source, n_reads, g, params.quality_binning)? {
                Some(table) => Some(table),
                None => fit_block(&first, g, params.quality_binning)?,
            };
            let table = table.map(|t| match cipher {
                Some(c) => t.sealed(c),
                None => t,
            });
            adopt_table(table, &first, g, params.quality_binning, || match streams {
                PlainStreams::Sequence([], _) => fqz_quality(&first, params, platform, ctxmix),
                PlainStreams::Sequence(..) => {
                    fqz_quality_with_seq(&first, params, platform, ctxmix)
                }
                PlainStreams::NamesSequence(_) => {
                    fqz_quality_with_names_seq(&first, params, ctxmix)
                }
            })
        })?,
        _ => None,
    };
    let table = statics.as_ref().and_then(|s| s.table.as_ref());
    let (features, seal) = (quality_feature(ctxmix), seal.as_ref());
    let mut ar = Archive::new(writer, params, group_size, platform, features, seal, table)?;
    // Materialize and compress blocks one batch at a time so at most `batch`
    // `RawBlock`s (and their compressed payloads) are ever resident — building
    // every block up front would hold a second full copy of the input alongside
    // `buf`. Each block is a pure function of its global index range, so lazy
    // per-batch building is byte-identical to building them all at once.
    let num_blocks = ranges.len();
    let batch = blocks_at_once(source, ranges, params, platform, pool, ctxmix)?;
    for batch_start in (0..num_blocks).step_by(batch) {
        let batch_end = (batch_start + batch).min(num_blocks);
        let coded: Vec<(usize, Result<Vec<u8>>)> = pool.install(|| {
            (batch_start..batch_end)
                .into_par_iter()
                .map(|bi| {
                    let (gs, ge) = ranges[bi];
                    let blk = match source.build(gs, ge) {
                        Ok(blk) => blk,
                        Err(e) => return (0, Err(e)),
                    };
                    let quality = QualityPlan {
                        table: table.map(|t| (t, g)),
                        precoded: statics.as_ref().filter(|_| bi == 0).map(|s| &s.coded[..]),
                        ctxmix,
                    };
                    let payload = match streams {
                        PlainStreams::Sequence(seqs, contenders) => match seqs.get(bi) {
                            Some(seq) => {
                                compress_block_with_seq(&blk, params, platform, seq, quality)
                            }
                            None => compress_block(&blk, params, platform, contenders, quality),
                        },
                        PlainStreams::NamesSequence(ns) => compress_block_with_names_seq(
                            &blk, params, &ns[bi].0, &ns[bi].1, quality,
                        ),
                    };
                    (blk.n_reads(), payload)
                })
                .collect()
        });
        for (n_reads, payload) in coded {
            ar.block(n_reads, payload?)?;
        }
    }
    log_quality_coders();
    ar.finish()
}

/// How many of the blocks `ranges` to code at once: one a thread, or as many as fit in
/// memory if they hold long reads. The first stands for all; only the last is smaller.
fn blocks_at_once(
    source: &BlockSource<'_>,
    ranges: &[(usize, usize)],
    params: &Params,
    platform: Platform,
    pool: &rayon::ThreadPool,
    long: bool,
) -> Result<usize> {
    let threads = pool.current_num_threads().max(1);
    let cost = match ranges.first() {
        Some(&(gs, ge)) if long => BlockCost::to_encode(&source.build(gs, ge)?, params, platform),
        _ => None,
    };
    Ok(Budget::new(params.memory).blocks(cost, threads, threads))
}

/// Whole-file never-worse gate for the long-read shared reference.
///
/// Adopt the reference layout only when the frame plus the reference-coded
/// sequence beats **the plain layout it would otherwise fall back to** —
/// `plain_total` being the sum, per block, of the smaller of the overlap codec and
/// order-k.
///
/// The distinction is the whole point (issue #184). Gating against the order-k
/// total alone is a weaker bar than the fallback actually achieves, so a reference
/// that loses to the per-block overlap codec still clears it. That shipped as a
/// real ONT regression: the frame cost 4.37 MB to save 1.58 MB, inflating the
/// archive by ~2.8 MB while comfortably beating order-k. Ties do not adopt — an
/// equal-size archive plus a reference frame is pure overhead.
///
/// Pulled out as a named function because the arithmetic is what regressed and the
/// end-to-end behaviour cannot be pinned by a small fixture: whether the frame pays
/// for itself depends on how well the whole-file assembly collapses, which only
/// diverges from the per-block assemblies at real coverage and read counts. It is
/// the shared-reference wording of the general [`adopt_over`] rule (#203).
pub(crate) fn adopt_shared_reference(
    ref_frame: usize,
    shared_total: usize,
    plain_total: usize,
) -> bool {
    adopt_over(shared_total, ref_frame, plain_total)
}

/// How many times the *predicted* whole-file saving must exceed the reference
/// frame before the block-0 probe is trusted to stand in for the exact gate.
///
/// The probe extrapolates one block's margin to the whole file, so this is the
/// headroom for blocks that are less favourable than the first. On `ecoli_hifi`
/// the predicted saving is ~5.1x the frame, so the shortcut fires with room to
/// spare; on `ecoli_ont` block 0's plain candidate is *smaller* than its shared
/// one, so the margin is negative and the exact gate runs.
const SHORTCUT_FRAME_MARGIN: u128 = 3;

/// Whether the block-0 probe justifies skipping the plain candidate for the
/// remaining blocks.
///
/// Coding both layouts makes the whole-file gate exact, but it costs a second
/// long-read assembly per block — roughly a 2x compress-time penalty. On input
/// where the reference wins overwhelmingly (HiFi: 0.067 vs 0.102 b/base, a ~30x
/// margin over order-k) that second assembly is pure waste: the plain candidate
/// never had a chance and is coded only to be dropped.
///
/// So extrapolate block 0's per-base margin over the whole file and require the
/// predicted saving to clear the frame by [`SHORTCUT_FRAME_MARGIN`]:
///
/// ```text
/// (plain_0 - shared_0) * total_bases  >  MARGIN * ref_frame * bases_0
/// ```
///
/// Both sides are exact integer arithmetic in `u128`, so the decision is a pure
/// function of the input and stays thread-count invariant. A negative margin
/// (the plain candidate already wins on block 0) never shortcuts.
///
/// This trades the *exact* never-worse guarantee for a predicted one, and only
/// in the regime where the two layouts are nowhere near each other. The downside
/// is bounded: each block's shared candidate is still `min(reference-coded,
/// order-k)`, so a mispredicted shortcut can never push a block below the
/// context model — it can only forgo a per-block overlap win that the probe said
/// was far out of reach.
pub(crate) fn shortcut_to_shared_layout(
    shared_0: usize,
    plain_0: usize,
    bases_0: u64,
    total_bases: u64,
    ref_frame: usize,
) -> bool {
    let margin = 2 * SHORTCUT_FRAME_MARGIN;
    saving_covers_frame(shared_0, plain_0, bases_0, total_bases, ref_frame, margin)
}

/// Whether block 0's saving of `shared_0` over `other_0`, spread over the whole file, is
/// more than `half_margins` / 2 times the reference frame. No saving never is.
fn saving_covers_frame(
    shared_0: usize,
    other_0: usize,
    bases_0: u64,
    total_bases: u64,
    ref_frame: usize,
    half_margins: u128,
) -> bool {
    let saving = other_0.saturating_sub(shared_0);
    if bases_0 == 0 || saving == 0 {
        return false;
    }
    2 * saving as u128 * u128::from(total_bases)
        > half_margins * ref_frame as u128 * u128::from(bases_0)
}

/// Whether the shared reference beats the match model on block 0 by so much that the
/// rest of the file goes to it without coding the overlap codec or the tiler even once.
///
/// The match model must be hopeless next to the reference (see [`Contenders::after`]),
/// and the saving predicted for the file at least 1.5 times the frame. That is half of
/// [`SHORTCUT_FRAME_MARGIN`], because the match model comes much closer than the overlap
/// codec that margin was set for: on `ecoli_hifi` the saving is 2.1 times the frame.
///
/// This assumes that where the match model is that far behind, so are the two codecs
/// that were not measured. They were on `ecoli_hifi`: both do best at depth, where the
/// reference does better still, because each block stores its own copy of what the
/// reference holds once.
pub(crate) fn reference_wins_outright(
    against_0: usize,
    matched_0: usize,
    bases_0: u64,
    total_bases: u64,
    ref_frame: usize,
) -> bool {
    hopeless(matched_0, against_0)
        && saving_covers_frame(against_0, matched_0, bases_0, total_bases, ref_frame, 3)
}

/// Run `code` on every range, `group` of them at a time, and return the results in order.
fn code_blocks<T: Send>(
    pool: &rayon::ThreadPool,
    group: usize,
    ranges: &[(usize, usize)],
    code: impl Fn((usize, usize)) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    let mut out = Vec::with_capacity(ranges.len());
    for ranges in ranges.chunks(group) {
        out.extend(pool.install(|| {
            ranges
                .par_iter()
                .map(|&r| code(r))
                .collect::<Result<Vec<_>>>()
        })?);
    }
    Ok(out)
}

/// Long-read plain layout with a **shared whole-file reference** (issue #168).
///
/// A per-block overlap codec re-assembles and re-stores the same consensus
/// reference in every block; at high coverage a file split into several 256 MiB
/// blocks stores ~one copy of the genome per block. This path assembles the
/// consensus **once** over the whole file, stores it in a single reference frame
/// between the header and the first block, and codes every block's reads against
/// that frozen frame ([`SEQ_METHOD_OVERLAP_REF`]). Placement is per-read against an
/// immutable frame, so a read codes identically regardless of which block holds it
/// — blocks stay 256 MiB, parallel, and independently decodable.
///
/// Two passes over the buffered input:
/// 1. build the reference and code each block's sequence **both ways** — against
///    the shared reference and with the plain per-block codec
///    ([`encode_sequence_stream_shared`]) — holding the small streams. Block 0 comes
///    first and may cut this short: if the reference beats the match model by far, the
///    file goes to it at once ([`reference_wins_outright`]), and a codec that is far
///    behind there is not coded again ([`Contenders::after`]). If the reference is one
///    of those, the reads do not collapse onto a consensus: write the plain layout;
/// 2. whole-file never-worse gate — adopt the reference layout only when
///    `reference frame + Σ shared sequence` beats `Σ plain sequence`, the layout it
///    would otherwise use; else write the plain layout, reusing the pass-1 plain
///    streams rather than re-coding them.
///
/// Coding both ways is what makes the gate exact (issue #184); the loser's streams
/// are dropped, and neither branch codes the sequence twice.
///
/// On the reference layout, pass 2 codes each block's names and quality and reuses
/// the pass-1 sequence, writing blocks in order with bounded memory.
///
/// Returns `None` instead of starting pass 2 when the sequence, with the frame, takes
/// more than `seq_limit` bytes.
fn compress_longread_shared_ref<W: Write>(
    pool: &rayon::ThreadPool,
    buf: &[u8],
    writer: W,
    params: Params,
    group_size: u8,
    seq_limit: Option<&SeqLimit>,
) -> Result<Option<Stats>> {
    let g = group_size.max(1) as usize;
    let block_reads = (params.block_reads.max(1) / g).max(1) * g;
    let (chunks, gstart, _n) = parse_chunks(buf, g, pool)?;
    let platform = resolve_platform_buf(params.platform, buf);
    // Auto keeps the full 256 MiB here (this path never runs for Nanopore), but an
    // explicit `block_seq_bytes` is honored: the shared reference is stored once
    // regardless of the cut, so granularity stays a per-block-stream decision.
    let ranges = block_ranges(
        &chunks,
        block_reads,
        resolve_block_seq_bytes(&params, platform),
        g,
    );
    // The sequence is coded before the layout is written, so this is settled first.
    let mut params = params;
    params.settle_lens(
        &build_block(
            buf,
            &chunks,
            &gstart,
            0,
            _n.min(NAMES_SAMPLE.next_multiple_of(g)),
        ),
        g,
    );
    let num_blocks = ranges.len();

    let source = BlockSource::Parsed {
        buf,
        chunks: &chunks,
        gstart: &gstart,
    };
    let write_plain = |writer: W, seqs: &[Vec<u8>], contenders: Contenders| {
        write_plain_layout(
            writer,
            &source,
            &ranges,
            &params,
            group_size,
            platform,
            pool,
            PlainStreams::Sequence(seqs, contenders),
        )
        .map(Some)
    };
    let outgrown = |frame: usize, seqs: &[Vec<u8>]| {
        let total = frame + seqs.iter().map(Vec::len).sum::<usize>();
        let outgrown = seq_limit.is_some_and(|limit| !limit.admits(total as u64));
        if outgrown {
            info!(sequence = total, "sequence outgrew the limit; stopping");
        }
        outgrown
    };

    // Gather the whole file's read lengths and bases (sequence only — the reference
    // needs no quality) in read order, from the parsed record offsets into `buf`.
    let total_bases: usize = chunks
        .iter()
        .flat_map(|c| c.recs.iter())
        .map(|r| r.seq_len as usize)
        .sum();
    let mut all_lens: Vec<u32> = Vec::new();
    let mut all_seq: Vec<u8> = Vec::with_capacity(total_bases);
    for chunk in &chunks {
        for rec in &chunk.recs {
            all_lens.push(rec.seq_len);
            all_seq.extend_from_slice(&buf[rec.seq_off..rec.seq_off + rec.seq_len as usize]);
        }
    }

    // Assemble the shared reference once over every read — a whole-file index, so
    // it takes the whole-file seeding scheme, matching what `encode_against` uses
    // to place reads on it.
    let opts = fqxv_lroverlap::EncodeOpts {
        sketch: sketch_for(platform, SeedContext::WholeFile),
        ..fqxv_lroverlap::EncodeOpts::default()
    };
    let reference = pool.install(|| fqxv_lroverlap::build_reference(&all_lens, &all_seq, &opts))?;
    // Free the whole-file sequence buffer before the block passes allocate.
    drop(all_seq);
    drop(all_lens);
    let ctxmix = source.any_takes_ctxmix(&ranges);
    let batch = blocks_at_once(&source, &ranges, &params, platform, pool, ctxmix)?;
    // The passes below leave the order to the pool unless memory is short.
    let group = if batch < pool.current_num_threads() {
        batch
    } else {
        num_blocks.max(1)
    };

    // No usable reference (no shared locus, e.g. amplicon-free or tiny input): the
    // shared layout can only add overhead, so use the plain per-block layout.
    if reference.is_empty() {
        debug!("shared reference assembled no contigs; using plain layout");
        return write_plain(writer, &[], Contenders::ALL);
    }
    let ref_frame = reference.encode()?;

    // Pass 1, probe: code the FIRST block both ways — against the shared reference
    // and with the plain per-block codec. Block 0 is a pure function of the input,
    // so the decisions taken from it are thread-count invariant.
    let blk0 = build_block(buf, &chunks, &gstart, ranges[0].0, ranges[0].1);
    let bases_0: u64 = blk0.lens.iter().map(|&l| u64::from(l)).sum();
    let (lens_0, seq_0) = (&blk0.lens, &blk0.seq);
    let probe =
        pool.install(|| SharedProbe::encode(lens_0, seq_0, platform, &reference, &params))?;
    let outright = num_blocks > 1
        && probe.matched.as_ref().is_some_and(|m| {
            reference_wins_outright(
                probe.against.len(),
                m.len(),
                bases_0,
                total_bases as u64,
                ref_frame.len(),
            )
        });
    let (shared_0, plain_0, contenders) = if outright {
        let shared_0 = pool.install(|| probe.into_shared(lens_0, seq_0, &params))?;
        (shared_0, None, Contenders::ALL)
    } else {
        let all = Contenders::ALL;
        let (shared_0, plain_0, left) =
            pool.install(|| probe.into_both(lens_0, seq_0, &params, platform, all))?;
        (shared_0, Some(plain_0), left)
    };
    drop(blk0);

    let build = |(gs, ge): (usize, usize)| build_block(buf, &chunks, &gstart, gs, ge);
    let rest = &ranges[1..];

    let shared_seq: Vec<Vec<u8>> = match plain_0 {
        Some(plain_0) if !contenders.reference => {
            info!(
                shared_0 = shared_0.len(),
                plain_0 = plain_0.len(),
                "consensus codecs lose the block-0 probe by a wide margin; using plain layout"
            );
            let mut plain_seq = vec![plain_0];
            if seq_limit.is_some() {
                // All the sequence first, to stop before the qualities if it is too much.
                plain_seq.extend(code_blocks(pool, group, rest, |r| {
                    let b = build(r);
                    encode_sequence_stream(&b.lens, &b.seq, &params, platform, contenders)
                })?);
                if outgrown(0, &plain_seq) {
                    return Ok(None);
                }
            }
            return write_plain(writer, &plain_seq, contenders);
        }
        // Exact whole-file never-worse gate (issue #184): the reference frame plus
        // the reference-coded sequence must beat **the plain layout it would
        // otherwise use** — which floors each block at the smallest of its candidates,
        // not at order-k. Gating on order-k alone is a weaker bar than
        // the fallback actually achieves, so a reference that loses to the
        // per-block overlap codec still cleared it: on ONT the frame cost 4.37 MB
        // to save 1.58 MB and was adopted anyway, inflating the archive by ~2.8 MB.
        // Both layouts are coded here, with the codecs block 0 left in contention; the
        // loser's streams are simply dropped.
        Some(plain_0)
            if num_blocks == 1
                || !shortcut_to_shared_layout(
                    shared_0.len(),
                    plain_0.len(),
                    bases_0,
                    total_bases as u64,
                    ref_frame.len(),
                ) =>
        {
            let coded = code_blocks(pool, group, rest, |r| {
                let b = build(r);
                let (shared, plain, _) = encode_sequence_stream_shared(
                    &b.lens, &b.seq, &params, platform, &reference, contenders,
                )?;
                Ok((shared, plain))
            })?;
            let (mut shared_seq, mut plain_seq) = (vec![shared_0], vec![plain_0]);
            for (shared, plain) in coded {
                shared_seq.push(shared);
                plain_seq.push(plain);
            }
            let shared_total = shared_seq.iter().map(Vec::len).sum();
            let plain_total = plain_seq.iter().map(Vec::len).sum();
            if !adopt_shared_reference(ref_frame.len(), shared_total, plain_total) {
                info!(
                    ref_frame = ref_frame.len(),
                    shared_total,
                    plain_total,
                    "shared reference does not pay off; using plain layout"
                );
                if outgrown(0, &plain_seq) {
                    return Ok(None);
                }
                // Reuse the pass-1 plain streams, so the expensive per-block codecs do
                // not run again.
                return write_plain(writer, &plain_seq, contenders);
            }
            shared_seq
        }
        // The reference wins the probe by a wide enough margin to skip the plain
        // candidates for the remaining blocks: they cost long-read assemblies of their
        // own per block and would only be discarded. See [`reference_wins_outright`]
        // and [`shortcut_to_shared_layout`].
        plain_0 => {
            info!(
                shared_0 = shared_0.len(),
                plain_0 = plain_0.map(|p| p.len()),
                ref_frame = ref_frame.len(),
                "reference wins the block-0 probe by a wide margin; skipping the plain candidate"
            );
            let mut shared_seq = vec![shared_0];
            shared_seq.extend(code_blocks(pool, group, rest, |r| {
                let b = build(r);
                encode_sequence_stream_shared_only(&b.lens, &b.seq, &params, platform, &reference)
            })?);
            shared_seq
        }
    };
    if outgrown(ref_frame.len(), &shared_seq) {
        return Ok(None);
    }
    info!(
        contigs = reference.len(),
        ref_bases = reference.total_bases(),
        ref_frame = ref_frame.len(),
        "shared reference adopted"
    );

    // Pass 2: write header, the reference frame, then blocks (names + quality coded
    // here, reusing the pass-1 sequence) in order.
    let seal = seal_for(&params)?;
    let features = crate::feature::GLOBAL_REFERENCE | quality_feature(ctxmix);
    let seal = seal.as_ref();
    let mut ar = Archive::new(writer, &params, group_size, platform, features, seal, None)?;
    // The reference carries real assembled sequence, so it is sealed whenever the
    // archive is encrypted — the outer [4 len][4 crc] framing covers ciphertext
    // exactly as it covers plaintext, unchanged either way.
    ar.frame(&match seal {
        Some((cipher, _)) => cipher.seal_reference_frame(&ref_frame),
        None => ref_frame,
    })?;
    for batch_start in (0..num_blocks).step_by(batch) {
        let batch_end = (batch_start + batch).min(num_blocks);
        let coded: Vec<(usize, Result<Vec<u8>>)> = pool.install(|| {
            (batch_start..batch_end)
                .into_par_iter()
                .map(|bi| {
                    let (gs, ge) = ranges[bi];
                    let blk = build_block(buf, &chunks, &gstart, gs, ge);
                    let seq = &shared_seq[bi];
                    let quality = QualityPlan::adaptive(ctxmix);
                    let payload = compress_block_with_seq(&blk, &params, platform, seq, quality);
                    (blk.n_reads(), payload)
                })
                .collect()
        });
        for (n_reads, payload) in coded {
            ar.block(n_reads, payload?)?;
        }
    }
    ar.finish().map(Some)
}

/// A block's index, its reads, and its coded payload.
type Finished = (usize, RawBlock, Result<Vec<u8>>);

/// Where a finished block goes. Dropped without [`Report::send`], which only a
/// panic in one of the block's tasks can cause, it says so, so that the writer
/// does not wait for a block that will never come.
struct Report {
    idx: usize,
    done: Option<SyncSender<Finished>>,
}

impl Report {
    fn new(idx: usize, done: SyncSender<Finished>) -> Self {
        Report {
            idx,
            done: Some(done),
        }
    }

    fn send(mut self, block: RawBlock, payload: Result<Vec<u8>>) {
        if let Some(done) = self.done.take() {
            // The writer has gone if the send fails.
            let _ = done.send((self.idx, block, payload));
        }
    }
}

impl Drop for Report {
    fn drop(&mut self) {
        if let Some(done) = self.done.take() {
            let failed = Err(Error::Malformed("block worker terminated"));
            let _ = done.send((self.idx, RawBlock::default(), failed));
        }
    }
}

/// A block being coded by three tasks. Each holds it through an [`Arc`], and the
/// last to let go assembles the payload.
struct BlockJob {
    block: RawBlock,
    names: OnceLock<fqxv_tokenizer::Result<Vec<u8>>>,
    seq: OnceLock<Result<Vec<u8>>>,
    qual: OnceLock<Result<Vec<u8>>>,
    report: Report,
}

impl BlockJob {
    /// Code `block` on `tasks`, and report the payload [`compress_block`] would
    /// build with [`Contenders::ALL`].
    fn spawn<'s>(
        tasks: &rayon::Scope<'s>,
        block: RawBlock,
        report: Report,
        params: &'s Params,
        platform: Platform,
        quality: QualityPlan<'s>,
    ) {
        let job = Arc::new(BlockJob {
            block,
            names: OnceLock::new(),
            seq: OnceLock::new(),
            qual: OnceLock::new(),
            report,
        });
        let seq_job = Arc::clone(&job);
        tasks.spawn(move |_| {
            let b = &seq_job.block;
            let coded = encode_sequence_stream(&b.lens, &b.seq, params, platform, Contenders::ALL);
            let _ = seq_job.seq.set(coded);
            BlockJob::finish(seq_job, params);
        });
        let qual_job = Arc::clone(&job);
        tasks.spawn(move |_| {
            let b = &qual_job.block;
            let coded = quality.code(b, params.quality_binning, || {
                fqz_quality(b, params, platform, quality.ctxmix)
            });
            let _ = qual_job.qual.set(coded);
            BlockJob::finish(qual_job, params);
        });
        tasks.spawn(move |_| {
            let coded = params.code_names(&job.block.header_refs());
            let _ = job.names.set(coded);
            BlockJob::finish(job, params);
        });
    }

    fn finish(job: Arc<Self>, params: &Params) {
        let Some(job) = Arc::into_inner(job) else {
            return; // another task of this block is still running
        };
        let (Some(names), Some(seq), Some(qual)) = (
            job.names.into_inner(),
            job.seq.into_inner(),
            job.qual.into_inner(),
        ) else {
            return; // a task panicked, and dropping the report says so
        };
        let payload = (|| assemble_block_payload(&job.block, &names?, &seq?, &qual?, params))();
        job.report.send(job.block, payload);
    }
}

/// Shared block driver: `next` cuts one block from the input and returns `None` at
/// its end. Blocks are compressed in parallel, written in order.
///
/// Cutting (the `next` calls, single-threaded because the FASTQ stream is
/// sequential) runs on a dedicated thread and stays a batch ahead via a bounded
/// channel, so it overlaps the parallel compression of the previous batch
/// instead of alternating with it — the parse phase was otherwise a serial
/// stretch that left cores idle and capped utilization.
pub(crate) fn drive<W, F, B>(
    writer: W,
    mut params: Params,
    group_size: u8,
    platform: Platform,
    mut next: F,
) -> Result<Stats>
where
    W: Write,
    F: FnMut() -> Result<Option<B>> + Send,
    B: Into<Cut> + Send,
{
    let nworkers = resolve_threads(params.threads);
    debug!(
        threads = nworkers,
        backend = ?fqxv_rans::Backend::detect(),
        "compress pipeline ready"
    );
    let seal = seal_for(&params)?;
    let cipher = seal.as_ref().map(|s| &s.0);
    // The header says whether blocks hold quality mode 7, and it goes out before
    // they are read. The first block decides: if its reads are short, long reads
    // that turn up later are coded in the older modes.
    let mut first = next()?.map(|b| b.into().parse());
    // So does the names' form.
    if let Some(b) = &first {
        params.settle_names_of(b)?;
        params.settle_lens(b, usize::from(group_size.max(1)));
    }
    let ctxmix = first
        .as_ref()
        .is_some_and(|b| takes_ctxmix(b.lens.iter().copied()));
    // The header says whether blocks may be in the graph coder too.
    params.sequence_graph &= ctxmix;
    // A quality table has to be in the archive before the first block too. With
    // `static_quality` it is fitted to that block below, while the reader goes on
    // parsing, and kept only if the block's own saving pays for it.
    let g = usize::from(group_size.max(1));
    // Whether the archive gets the table, and the first block's quality stream,
    // once decided.
    let statics: std::sync::OnceLock<Option<FirstQuality>> = std::sync::OnceLock::new();

    // A true block-level pipeline, not a batch barrier. The reader parses blocks
    // one at a time (the FASTQ stream is sequential), a dispatcher hands each to
    // the pool as three tasks, one a stream, and this thread writes finished
    // blocks in index order. So the reader parses block N+k while the pool codes
    // N..N+k-1 and this thread emits everything before N.
    //
    // No task waits for another: whichever of a block's three finishes last
    // assembles it. Joining them instead lets the waiting worker take up a whole
    // other block and bury its own beneath it, so that early blocks finish late
    // and every block behind them stays in memory.
    //
    // Determinism is unaffected: blocks are coded independently and the writer
    // reorders by index, so the output is byte-identical however the tasks
    // interleave.
    let pool = build_pool_within(params.threads, params.memory)?;
    // Blocks dispatched and not yet written: one a thread, and some to take up
    // the slack while the writer waits for a slow one. With the one queued and the
    // one being parsed, this is what bounds the blocks held in memory.
    // Long reads may get fewer, if memory is short. The first block stands for all:
    // it is full, or the only one.
    let in_flight = Budget::new(params.memory).blocks(
        first
            .as_ref()
            .and_then(|b| BlockCost::to_encode(b, &params, platform)),
        nworkers + nworkers / 4,
        nworkers,
    );
    let (work_tx, work_rx) = std::sync::mpsc::sync_channel::<(usize, B)>(1);

    // Set if the header cannot be written, so that the reader stops parsing.
    let stop = std::sync::atomic::AtomicBool::new(false);
    // Every place a thread can wait here, and what ends the wait. This thread
    // never waits to send on a full channel: it decides the table, writes, and
    // takes from `done`.
    //
    // - Reader, `work_tx.send`: waits for room, which the dispatcher makes. The
    //   dispatcher drops `work_rx` when it stops, and the header-error path
    //   drains it.
    // - Dispatcher, `permit_tx.send`: waits while `in_flight` blocks are out. This
    //   thread takes a permit back for each block it writes, and drops
    //   `permit_rx` after a write error.
    // - Dispatcher, `work_rx.recv`: ends when a block arrives or the reader, which
    //   has the only sender, is done: at the end of the input, on a parse error,
    //   when a send fails, or when it sees `stop`.
    // - Tasks, `done_tx.send`: never waits, `done` having room for every block in
    //   flight.
    // - This thread, `done_rx`: ends when the dispatcher and every block have
    //   gone. A block whose task panics still reports ([`Report`]).
    // - This thread, the drain of `work_rx` after a header error: ends when the
    //   reader goes, and the reader looks at `stop` before each block.
    let ar = std::thread::scope(|scope| -> Result<Archive<'_, W>> {
        // Reader: serial, streaming each block as it is cut, from the
        // second on. The first was read ahead of the header.
        let (more, stop_ref) = (first.is_some(), &stop);
        let reader = scope.spawn(move || -> Result<()> {
            let mut idx = 1usize;
            // An input with no first block has no second either.
            while more && !stop_ref.load(std::sync::atomic::Ordering::Relaxed) {
                let Some(b) = next()? else {
                    break;
                };
                if work_tx.send((idx, b)).is_err() {
                    break; // workers gone (downstream error)
                }
                idx += 1;
            }
            Ok(()) // dropping work_tx signals EOF to the workers
        });

        // The table decision and the header, on this thread, beside the parse.
        let header = (|| {
            let decided = match &first {
                Some(b) if static_wanted(&params, g) => pool.install(|| {
                    let started = std::time::Instant::now();
                    let table = fit_block(b, g, params.quality_binning)?;
                    let table = table.map(|t| match cipher {
                        Some(c) => t.sealed(c),
                        None => t,
                    });
                    debug!(
                        ms = started.elapsed().as_millis() as u64,
                        fitted = table.is_some(),
                        "quality table fitted to the first block"
                    );
                    adopt_table(table, b, g, params.quality_binning, || {
                        fqz_quality(b, &params, platform, ctxmix)
                    })
                })?,
                _ => None,
            };
            let table = statics
                .get_or_init(|| decided)
                .as_ref()
                .and_then(|s| s.table.as_ref());
            let (features, seal) = (quality_feature(ctxmix), seal.as_ref());
            Archive::new(writer, &params, group_size, platform, features, seal, table)
        })();
        let mut ar = match header {
            Ok(ar) => ar,
            Err(e) => {
                // Nothing will take the reader's blocks: stop it, and let a send that is
                // waiting for room return.
                stop.store(true, std::sync::atomic::Ordering::Relaxed);
                while work_rx.recv().is_ok() {}
                return match reader.join().expect("reader thread panicked") {
                    Err(parse) => Err(parse),
                    Ok(()) => Err(e),
                };
            }
        };

        let params_ref = &params;
        let decided = statics.get().and_then(Option::as_ref);
        let table = decided.and_then(|s| s.table.as_ref());
        let first_qual = decided.map(|s| &s.coded[..]);
        let first = first.take();

        let (permit_tx, permit_rx) = std::sync::mpsc::sync_channel::<()>(in_flight);
        let (done_tx, done_rx) = std::sync::mpsc::sync_channel::<Finished>(in_flight);
        let result: Result<()> = pool.in_place_scope(|tasks| {
            std::thread::scope(|inner| {
                // Dispatcher: the block read ahead of the header is block 0.
                inner.spawn(move || {
                    let head = first.map(|b| (0, Cut::Parsed(b)));
                    let rest = work_rx.into_iter().map(|(i, b)| (i, b.into()));
                    let mut blocks = head.into_iter().chain(rest);
                    // The permit comes first, so that this thread holds no block
                    // while it waits for one. The send fails if the writer has gone.
                    while permit_tx.send(()).is_ok() {
                        let Some((idx, blk)) = blocks.next() else {
                            break;
                        };
                        let quality = QualityPlan {
                            table: table.map(|t| (t, g)),
                            precoded: first_qual.filter(|_| idx == 0),
                            ctxmix,
                        };
                        let report = Report::new(idx, done_tx.clone());
                        tasks.spawn(move |tasks| {
                            BlockJob::spawn(
                                tasks,
                                blk.parse(),
                                report,
                                params_ref,
                                platform,
                                quality,
                            );
                        });
                    }
                });

                // Writer: reorder completed blocks by index and emit contiguously.
                // It owns both receivers, so that they are dropped before this
                // scope joins the dispatcher.
                let (finished, permits) = (done_rx, permit_rx);
                let mut pending: std::collections::HashMap<usize, (RawBlock, Result<Vec<u8>>)> =
                    std::collections::HashMap::new();
                let mut next = 0usize;
                for (idx, blk, payload) in &finished {
                    pending.insert(idx, (blk, payload));
                    while let Some((blk, payload)) = pending.remove(&next) {
                        ar.block(blk.n_reads(), payload?)?;
                        next += 1;
                        // Let the dispatcher send another block out.
                        let _ = permits.recv();
                    }
                }
                Ok(())
                // Returning drops `permits`, which stops the dispatcher, and with it
                // the receiver of the reader's blocks.
            })
        });
        // Reader errors (parse failures) take priority over a downstream error,
        // matching the buffered path, which sees the parse error first.
        match reader.join().expect("reader thread panicked") {
            Err(e) => Err(e),
            Ok(()) => result.map(|()| ar),
        }
    })?;

    log_quality_coders();
    ar.finish()
}
