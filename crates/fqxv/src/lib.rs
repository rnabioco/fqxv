//! `fqxv` — reference-free FASTQ archiver.
//!
//! Defines the block-based container format and composes the codec crates
//! ([`fqxv_tokenizer`] for names, [`fqxv_seq`] for sequences, [`fqxv_fqzcomp`]
//! for qualities) into a full compressor. Blocks are compressed and decompressed
//! in parallel with `rayon`; output is deterministic regardless of thread count.
//!
//! Losslessness: read name + description, sequence, and quality are preserved
//! exactly. The `+` separator line is normalized to a bare `+` (as SPRING and
//! fqz_comp do) — its optional repeated header is not retained.
//!
//! The binary in `fqxv-cli` is a thin CLI over [`compress`], [`decompress`],
//! and [`inspect`].

mod container;
mod crc;

pub use container::{
    BlockContents, Checksum, ContentStats, DecodeOptions, EncryptSpec, Estimate, EstimateSource,
    GroupLoc, Index, Info, MAX_SHARED_SPOT, Metadata, MetadataSource, Params, Platform, Projection,
    QUAL_MAX, QualityTable, Record, RecordReader, RecordRef, Recovery, SequenceReader,
    SharedReference, SourceFile, SpoolOptions, Stats, Stream, StreamSelection, SuffixParse,
    Verdict, VerifyCheck, VerifyReport, compress, compress_auto, compress_interleaved,
    compress_multi, content_stats, decode_block_contents, decode_block_contents_with_table,
    decode_names, decode_quality, decode_quality_with_lens, decode_quality_with_seq,
    decode_quality_with_table, decode_read_order, decode_sequence, decompress, decompress_fasta,
    decompress_records, decompress_records_par, decompress_records_par_select,
    decompress_records_select, decompress_recover, decompress_split, estimate, estimate_compressed,
    estimate_compressed_sampled, expected_reads, inspect, member_labels, peek, peek_recover,
    quality_needs_matches, quality_needs_sequence, quality_needs_table, read_metadata, spot_name,
    valid_name_prefix, verify, verify_quick, verify_report, verify_roundtrip,
};
pub use fqxv_crypt::KdfParams;
pub use fqxv_fqzcomp::QualityBinning;

use thiserror::Error;

/// The four-byte magic at the head of every `.fqxv` file.
pub const MAGIC: [u8; 4] = *b"FQXV";

/// The container format **major** version this build writes.
///
/// **The on-disk format is stable at 1.0.** An archive written by any format-1.x
/// release stays readable by later ones. A reader refuses an archive whose major
/// differs from its own (wire-incompatible) but tolerates a newer
/// [`FORMAT_MINOR`] within its major, since minor bumps only add things an older
/// reader can either skip or refuse deliberately.
///
/// This version is **independent of the crate version**: the crate is pre-1.0 and
/// its Rust API may still change, while the bytes on disk are covered by the
/// guarantee above. `fqxv --version` reports the former, `fqxv info` the latter.
///
/// A major bump is a last resort, not a planned step. The additive mechanisms —
/// 52 free [`feature`] bits, a 64 KiB extension region with 126 free non-critical
/// and 126 free critical tags, and 248 unused sequence method-byte values — are
/// meant to carry foreseeable evolution without one. Should a format 2 ever
/// happen, readers will keep a format-1 read path rather than orphan existing
/// archives. See `docs/design/container.md` for the full evolution policy: which
/// mechanism a given change belongs in, and the rule that any change to the block
/// payload's stream layout or the footer's shape must set a [`feature`] bit so an
/// older reader refuses at the header instead of mis-reading the body.
///
/// (The "v2/v3/v4" you see elsewhere are the per-block *sequence codec* versions,
/// independent of this container version.)
///
/// The v1 container:
/// - appends a footer index (`[u32 n_row_groups]`, per-group
///   `[u64 offset][u32 read_count]` followed by a `[u64 offset][u32 len][u32
///   crc32c]` triple for each of the three streams (names, sequence, quality),
///   `[u64 total_reads]`, `[u32 whole_file_crc]`, `[u32 footer_crc]`) plus an EOF
///   trailer (`[u64 footer_offset]["FQXF"]`) after a zero-length terminator block,
///   so `inspect` and random access can seek straight to the row-group index — and
///   a remote client can project a single stream (e.g. read names, ~1% of the
///   archive) with one range request, verifying it against the per-stream CRC;
/// - carries a CRC-32C on every coded payload, so on-disk corruption is detected
///   and localized rather than silently decoded;
/// - prepends three xxh3-64 digests of each block's *decoded* content — one per
///   stream (names, sequence, post-binning quality) — to the block payload,
///   verified after decode, so a codec bug that turns CRC-valid bytes into
///   wrong-but-in-bounds output is caught at runtime and localized to the stream
///   that regressed, not just to the block;
/// - tags the `FLAG_GLOBAL_REFERENCE` frame with a leading method byte so the
///   shared reference can be coded by either the clean-room order-k model or an
///   xz pass (whichever is smaller), exploiting long-range repeat structure the
///   order-k model can't see;
/// - prefixes every block frame with a `BLOCK_MAGIC` sync marker so
///   [`decompress_recover`] can resynchronize to a block boundary by scanning —
///   recovering intact blocks even when the footer index is lost (a truncated
///   tail) or a block's length prefix is corrupt;
/// - tags each block's sequence stream with a leading method byte so the
///   codec is chosen per block: the order-k context model for short reads, the
///   cross-read overlap-assembly codec (`fqxv-lroverlap`) for long reads.
///
/// See `container/mod.rs` for the full layout.
pub const FORMAT_MAJOR: u8 = 1;

/// On-disk format minor version. A reader tolerates any minor within its
/// [`FORMAT_MAJOR`]; nothing in decode branches on it, so the value is purely
/// informational (surfaced by `inspect` and `verify`).
///
/// Bump it only when a reader can *act* on the difference — a new [`feature`] bit
/// it must refuse, or a new critical extension record. A purely skippable addition
/// (a non-critical extension tag an older reader ignores while decoding every byte
/// identically) does **not** need one: the extension region is self-describing, so
/// the bump would fire on every archive, including the ones carrying none of the
/// new field, while telling a reader nothing it can use.
pub const FORMAT_MINOR: u8 = 0;

/// Coarse capability bits an archive can require in its header `required_features`
/// word. A reader that sees a set bit outside [`KNOWN_FEATURES`] refuses the
/// archive with [`Error::UnsupportedFeature`] — a precise "upgrade fqxv" signal
/// rather than a mis-decode. Set a bit only for a capability a reader must have to
/// decode the archive *at all*, and that is knowable before the blocks are
/// written; per-block codec choices are gated by the sequence stream's method byte
/// instead ([`Error::UnsupportedMethod`]).
pub mod feature {
    /// The whole-file reorder layout carries a shared global reference frame
    /// (SPRING-style); a reader without that decode path cannot reconstruct the
    /// referenced sequence blocks.
    pub const GLOBAL_REFERENCE: u64 = 1 << 0;
    /// The archive's blocks (and, if present, the whole-file long-read
    /// reference frame) are ChaCha20-Poly1305-sealed; a passphrase-derived key
    /// is required to decode. The critical header extension tag `0x81`
    /// carries the KDF/nonce metadata a reader needs to derive that key. Gated
    /// as a feature bit (not merely a flag) because an old reader cannot
    /// decode even one byte of the block region without it — the textbook
    /// case this mechanism exists for. See `docs/design/encryption.md`.
    pub const ENCRYPTED: u64 = 1 << 1;
    /// Blocks hold overlapping reads instead of consecutive ones, and a read-order
    /// frame between the header and the first block records which block each read
    /// is in. A reader without this would emit the reads in the wrong order.
    pub const GROUPED: u64 = 1 << 2;
    /// Short-read sequence is coded against a reference assembled from the reads,
    /// which is stored in pieces between the blocks. A reader without this would not
    /// know those pieces, and could not rebuild the sequence. See
    /// `docs/design/shared-reference.md`.
    pub const SHARED_REFERENCE: u64 = 1 << 3;
    /// Some block's quality stream is in mode byte 7, the long-read context-mixing
    /// model. The stream says so itself; the bit is there so that releases without
    /// the mode refuse the archive at the header, asking for an upgrade. Those
    /// before 0.7 otherwise call such a stream malformed. Archives written before
    /// the bit existed lack it and decode the same.
    pub const QUALITY_CTXMIX: u64 = 1 << 4;
    /// Quality streams may be coded from a table fitted to the file, which is stored
    /// in two frames after the header. A reader without this would not expect those
    /// frames, and could not decode such a stream. See
    /// `docs/design/static-quality.md`.
    pub const STATIC_QUALITY: u64 = 1 << 5;
    /// Name streams may be in the tokenizer's compact form, with flowcell coordinates
    /// coded on the flowcell's grid and recurring strings stored once. The stream says so
    /// itself; the bit is there so that releases without it refuse the archive at the
    /// header, asking for an upgrade, instead of calling the stream malformed.
    pub const COMPACT_NAMES: u64 = 1 << 6;
    /// Together with [`SHARED_REFERENCE`]: the spots of each chunk are in order of
    /// position, and positions are coded as distances from one to the next. The original
    /// order is not stored, and the names are not the original ones. A reader without
    /// this could not decode the positions.
    pub const UNORDERED: u64 = 1 << 7;
    /// Name streams may have their UUIDs and number lists coded apart from the rest of the
    /// names, which themselves are in either of the older forms. The bit is there for the
    /// same reason as [`COMPACT_NAMES`].
    pub const NAME_UNITS: u64 = 1 << 8;
    /// Together with [`SHARED_REFERENCE`] and [`STATIC_QUALITY`]: quality streams may be
    /// coded beside where the reads match the reference, and the quality table is fitted
    /// for that. A reader without this would refuse such a stream as damaged; the bit has
    /// it ask for an upgrade.
    pub const QUALITY_MATCH: u64 = 1 << 9;
    /// Sequence streams may be in method byte 7, the k-mer graph coder for Nanopore
    /// reads. The stream says so itself; the bit is there so that releases without it
    /// refuse the archive at the header, not at the first such block.
    pub const SEQUENCE_GRAPH: u64 = 1 << 10;
    /// Together with [`SHARED_REFERENCE`]: the reads of a chunk may be coded in parts, of
    /// which only the insert is placed on the reference. What follows it, such as an
    /// adapter, is coded by a template stored with the chunk, and mates are coded beside
    /// each other where they overlap. A reader without this would refuse such a chunk as
    /// damaged; the bit has it ask for an upgrade.
    pub const READ_TAILS: u64 = 1 << 11;
    /// Variable read lengths may be entropy-coded in sequence methods 0, 5 and 7, and
    /// left out of quality streams, which then take them from the block's sequence
    /// (in the globally reordered layout they are coded there too). A reader without
    /// this would take either form for reads of one length.
    pub const CODED_LENS: u64 = 1 << 12;
}

/// The union of every [`feature`] bit this build understands. A `required_features`
/// word with any bit outside this mask is rejected by
/// `read_header`.
pub const KNOWN_FEATURES: u64 = feature::GLOBAL_REFERENCE
    | feature::ENCRYPTED
    | feature::GROUPED
    | feature::SHARED_REFERENCE
    | feature::QUALITY_CTXMIX
    | feature::STATIC_QUALITY
    | feature::COMPACT_NAMES
    | feature::UNORDERED
    | feature::NAME_UNITS
    | feature::QUALITY_MATCH
    | feature::SEQUENCE_GRAPH
    | feature::READ_TAILS
    | feature::CODED_LENS;

/// Errors returned by the archiver.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// I/O failure.
    #[error(transparent)]
    Io(#[from] std::io::Error),
    /// The file was not a recognizable `.fqxv` container.
    #[error("not an fqxv container (bad magic)")]
    BadMagic,
    /// The container format major version differs from this build's
    /// [`FORMAT_MAJOR`] — the archive is wire-incompatible and cannot be read.
    #[error(
        "unsupported fqxv format version {major}.{minor} (this build reads {}.x)",
        FORMAT_MAJOR
    )]
    UnsupportedVersion {
        /// On-disk major version (differs from [`FORMAT_MAJOR`]).
        major: u8,
        /// On-disk minor version (informational).
        minor: u8,
    },
    /// The archive's header requires one or more capabilities ([`feature`]) this
    /// build doesn't have. The payload is the set of unknown required bits.
    #[error("fqxv archive requires unsupported features (bits {0:#x}); upgrade fqxv")]
    UnsupportedFeature(u64),
    /// The header carried a critical extension record with a tag this build
    /// doesn't recognize (see the header extension region). The payload is the tag.
    #[error("fqxv archive has an unsupported critical header extension (tag {0:#x}); upgrade fqxv")]
    UnsupportedExtension(u8),
    /// The header set one or more layout flag bits outside this build's known set.
    /// Every flag changes how the archive is read, so an unknown one is refused
    /// rather than ignored. The payload is the set of unknown bits.
    #[error("fqxv archive uses unsupported header flags (bits {0:#x}); upgrade fqxv")]
    UnsupportedFlags(u8),
    /// A stream was tagged with a codec method byte this build can't decode (e.g.
    /// a sequence codec added in a newer minor). Localized to the stream and method.
    #[error("unsupported fqxv {stream} codec method {method}; upgrade fqxv")]
    UnsupportedMethod {
        /// Which stream carried the unknown method byte (e.g. `"sequence"`).
        stream: &'static str,
        /// The unrecognized method byte.
        method: u8,
    },
    /// The stream ended in the middle of a block.
    #[error("truncated fqxv stream")]
    Truncated,
    /// A CRC-32C check failed: the data was corrupted on disk or in transit.
    /// `what` names the region (e.g. `"block 12"`, `"footer"`).
    #[error("corrupted fqxv data: {what} (crc mismatch)")]
    Corrupt {
        /// Human-readable name of the region whose checksum failed.
        what: String,
    },
    /// A block referenced a codec parameter this build doesn't support.
    #[error("malformed fqxv data: {0}")]
    Malformed(&'static str),
    /// A FASTQ record's sequence and quality lines differ in length. Valid FASTQ
    /// requires them equal; caught per-record at parse time so a compensating
    /// pair of mismatches (one read long on sequence, another long on quality)
    /// can't net out at the block level and silently misalign the quality stream.
    #[error("invalid FASTQ: sequence length {seq} but quality length {qual} (must be equal)")]
    RecordLengthMismatch {
        /// The record's sequence-line length.
        seq: usize,
        /// The record's quality-line length.
        qual: usize,
    },
    /// A FASTQ record is not laid out as one. The payload says what is wrong.
    #[error("invalid FASTQ: {0}")]
    InvalidFastq(&'static str),
    /// An [`Error::InvalidFastq`] or [`Error::RecordLengthMismatch`] together with the
    /// place where it was found.
    #[error("read {read}: {error}")]
    Input {
        /// Which of the inputs, from 0.
        input: usize,
        /// Which read of that input, from 1.
        read: u64,
        /// What is wrong with it.
        error: Box<Error>,
    },
    /// The inputs of a grouped archive do not have the same number of reads.
    #[error(
        "inputs have different numbers of reads: input {} ends after {reads}, before another",
        shortest + 1
    )]
    UnequalInputs {
        /// Which of the inputs ended first, from 0.
        shortest: usize,
        /// How many reads it has.
        reads: u64,
    },
    /// A single input with several reads per spot ends within a spot.
    #[error("the number of reads is not a multiple of {0}, the reads per spot")]
    PartialSpot(usize),
    /// Read-name codec failure.
    #[error(transparent)]
    Tokenizer(#[from] fqxv_tokenizer::Error),
    /// Sequence codec failure.
    #[error(transparent)]
    Seq(#[from] fqxv_seq::Error),
    /// Quality codec failure.
    #[error(transparent)]
    Fqzcomp(#[from] fqxv_fqzcomp::Error),
    /// Read-reordering codec failure.
    #[error(transparent)]
    Reorder(#[from] fqxv_reorder::Error),
    /// Long-read overlap sequence codec failure.
    #[error(transparent)]
    Lroverlap(#[from] fqxv_lroverlap::Error),
    /// Short-read shared-reference codec failure, including a reference longer than
    /// [`DecodeOptions::max_reference`].
    #[error(transparent)]
    Shortref(#[from] fqxv_shortref::Error),
    /// Static-table quality codec failure.
    #[error(transparent)]
    Qtable(#[from] fqxv_qtable::Error),
    /// rANS coder failure (permutation stream).
    #[error(transparent)]
    Rans(#[from] fqxv_rans::Error),
    /// Key derivation or AEAD seal/open failure (wrong passphrase, or the
    /// archive was corrupted or tampered with after it was sealed).
    #[error(transparent)]
    Crypt(#[from] fqxv_crypt::Error),
    /// The archive requires a passphrase ([`feature::ENCRYPTED`]) but none
    /// was supplied to decode it.
    #[error("archive is encrypted; a passphrase is required")]
    PasswordRequired,
    /// The header's encryption extension (tag `0x81`) carries a
    /// `crypt_version` this build doesn't implement. Distinct from
    /// [`Error::UnsupportedExtension`]: the tag itself is recognized, only
    /// the scheme version inside it is not.
    #[error("fqxv archive uses an unsupported encryption scheme version {0}; upgrade fqxv")]
    UnsupportedEncryptionVersion(u8),
    /// The footer index (random-access column projection) does not support
    /// encrypted archives: whole-block encryption means a single stream
    /// can't be decrypted without its whole block. Decode the whole archive
    /// instead.
    #[error(
        "column-projection random access is not supported on encrypted archives; decode the whole archive instead"
    )]
    EncryptedArchiveNotSupported,
}

impl Error {
    /// Add the place of an error in a FASTQ record. Other errors stay as they are.
    pub(crate) fn at_read(self, input: usize, read: u64) -> Self {
        match self {
            Error::InvalidFastq(_) | Error::RecordLengthMismatch { .. } => Error::Input {
                input,
                read,
                error: Box::new(self),
            },
            other => other,
        }
    }
}

/// The result type for this crate.
pub type Result<T> = std::result::Result<T, Error>;
