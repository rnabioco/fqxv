//! The `.fqxv` container: a header followed by independent, parallel-codable
//! blocks.
//!
//! ```text
//! [4] magic "FQXV"
//! [1] format version major (LE) -- a reader refuses any archive whose major
//!     differs from its own FORMAT_MAJOR; the archive is wire-incompatible.
//! [1] format version minor (LE) -- backward-compatible additions; a reader
//!     tolerates any minor within its major (informational).
//! [8] required_features (LE u64) -- coarse capability bits (fqxv::feature). A set
//!     bit outside the reader's KNOWN_FEATURES is refused (UnsupportedFeature)
//!     rather than mis-decoded. Per-block codec choices are NOT gated here — they
//!     ride the sequence stream's method byte (UnsupportedMethod on decode).
//!     The exception is bit4 (QUALITY_CTXMIX): set iff a block's quality is in
//!     mode byte 7, because releases before 0.7 call an unknown quality mode
//!     malformed rather than new. Bit6 (COMPACT_NAMES) likewise covers names in
//!     the tokenizer's compact form, and bit8 (NAME_UNITS) names with their UUIDs and
//!     number lists coded apart. Bit5 (STATIC_QUALITY) is set iff the quality
//!     table frames below are there. Bit7 (UNORDERED) comes only with bit3: the spots
//!     of each chunk are sorted by position, and their names are not the original ones.
//!     Bit9 (QUALITY_MATCH) comes only with bits 3 and 5: the table is for quality streams
//!     that go by where the reads match the reference. Bit10 (SEQUENCE_GRAPH) covers
//!     sequence method byte 7. Bit11 (READ_TAILS) comes only with bit3: the reads of a
//!     chunk may be coded in parts, by templates stored with it.
//! [1] sequence context order (k)
//! [1] quality binning tag
//! [1] flags (bit0: '+' normalized; bit1: reordered; bit2: order preserved;
//!            bit3: global-cluster reorder; bit4: names regenerated;
//!            bit5: global reference frame present; bits6-7: free)
//! [1] group size G (reads interleaved per spot: 1 single-end, 2 paired,
//!                   3-4 single-cell R1/R2/I1[/I2], ...)
//! [1] platform tag (0 unknown, 1 Illumina, 2 Nanopore, 3 PacBio, 4 MGI/BGI).
//!     Its own byte: it previously shared flags bits5-7, where Illumina's code
//!     collided with the global-reference bit and made Illumina reorder archives
//!     undecodable.
//! [2] ext_len (LE u16) -- bytes of the extension region that follows.
//! [ext_len] extension records -- each [1 tag][2 len LE][len bytes]. Tag high bit
//!     marks a *critical* record: a reader that doesn't know a critical tag refuses
//!     the archive (UnsupportedExtension); an unknown non-critical tag is skipped.
//!     Usually empty. Tag 0x01 (non-critical) carries the per-member slot
//!     labels: [1 count][ [1 len][len bytes UTF-8] ]*count, count == G. They are
//!     descriptive only -- `decompress_split` uses them to restore the original
//!     per-slot file names instead of numbering positionally -- so a reader that
//!     predates the tag skips it and decodes identically. Covered by the header CRC.
//!     Tag 0x02 (non-critical, no payload) says that the archive has a source metadata
//!     section, described below.
//! [4] header_crc (LE) -- CRC-32C over every header byte above (prefix + extension
//!     region), verified on read so a flipped version/features/flags/binning-tag/
//!     group-size/platform byte is caught rather than silently changing decode.
//!     Present in both layouts. The block region (or the reference frame below, if
//!     present) begins right after this; seek/scan start offsets MUST use the
//!     archive's actual header length (prefix + ext_len + 4), never the ext-empty
//!     HEADER_LEN constant -- an archive carrying member labels has a longer
//!     header, and the minor version does not tell you which, so the extension
//!     region is parsed unconditionally.
//! quality table frames (either layout, present iff the STATIC_QUALITY feature bit
//!   is set, never together with grouping, the frame below or G > 2):
//!   two copies, back to back, of
//!   [4] "FQXT"  [4] CRC-32C of the table (LE)  [ ] table bytes (`fqxv_qtable::Table`),
//!       sealed if ENCRYPTED
//!       The header's critical extension record 0x82 gives the table's length and
//!       its xxh3-64, both of the bytes as stored: `[4] len (LE)  [8] digest (LE)`. A reader uses the first copy
//!       whose marker, CRC and digest hold. A quality stream coded from the table
//!       opens `[1] 0x40  [8] xxh3-64 of the table, never sealed (LE)
//!       [1] reads per spot` where any other
//!       opens with fqxv-fqzcomp's version byte, 2; it is decoded with the block's
//!       read lengths and bases. One that opens with 0x41 also needs to know where the
//!       reads match the shared reference. See `docs/design/static-quality.md`.
//! optional whole-file reference frame (plain layout only, present iff the flags
//!   bit5 FLAG_GLOBAL_REFERENCE and the GLOBAL_REFERENCE feature bit are set):
//!   [4] len (LE)  [4] CRC-32C  [len] reference bytes -- a single framed
//!       `fqxv_lroverlap::Reference` (consensus contigs, entropy-coded), assembled
//!       once over the whole file. Long-read sequence blocks then code against it
//!       (sequence method byte 2) instead of re-storing a reference per block, so
//!       the genome is stored once, not once per 256 MiB block. The footer's block
//!       offsets start past this frame. A reader without the GLOBAL_REFERENCE
//!       feature refuses the archive (upgrade signal); a block referencing a
//!       missing frame fails closed.
//! read-order frame (present iff the GROUPED feature bit is set, never together
//!   with the reference frame, reordering or G > 1):
//!   [4] len (LE)  [4] CRC-32C  [len] order bytes, sealed if ENCRYPTED:
//!     [4] n_blocks  [8] n_reads  [8] xxh3-64 of the block numbers (LE u16 each)
//!     [4] low_len  [low_len] low byte of each read's block number (rANS)
//!     [ ] high byte of the same (rANS), only when n_blocks > 256
//!       Read i of the original file is the next unread one of its block, because
//!       reads keep their file order within a block.
//! reference frames (between the blocks, present iff the SHARED_REFERENCE feature bit
//!   is set, never together with any other feature bit but ENCRYPTED, STATIC_QUALITY,
//!   QUALITY_MATCH, READ_TAILS, those of names and UNORDERED (which says the blocks do not have the spots in their original order),
//!   reordering or G > 4):
//!   [4] "FQXR"  [8] payload length (LE)  [4] CRC-32C of the payload (LE)
//!   [4] parity length (LE)  [ ] payload, sealed if ENCRYPTED  [ ] parity
//!     parity: empty, or 2 * ceil(payload length / 64) + 256 bytes that rebuild a
//!       damaged run of the payload as stored (see `parity.rs`); skipped otherwise
//!     payload: [1] kind (1 extend, 2 rewrite, 3 literals)
//!              [1] options (bit0: applies to an empty reference)
//!              [4] ordinal (LE), counting all frames from 0
//!              kinds 1 and 2: [8] state digest (LE): xxh3-64 of the digest before
//!                (0 at the start) and of this payload without the digest
//!              [ ] contents, for `fqxv_shortref`
//! repeated until the terminator:
//!   [4] BLOCK_MAGIC "FQXB" -- per-block sync marker; recovery scans for it to
//!       resynchronize to a block boundary when the footer is lost or a length
//!       prefix is corrupt (see `decompress_recover`)
//!   [8] block payload length (LE, nonzero)
//!   [4] CRC-32C of the payload (LE) -- verified before decode, so corruption is
//!       caught and localized to one block instead of decoded into garbage
//!   [ ] block payload
//! [4] BLOCK_MAGIC  [8] 0  (zero-length terminator frame: a streaming, non-seekable
//!         decoder stops here; seekable readers jump to the footer via the trailer)
//! header copy section, for recovery when the header is damaged; not needed to decode,
//!   and absent before 0.14. The bytes are described in `header_copy.rs`.
//! source metadata section (present iff the header has tag 0x02; not needed to decode):
//!   what the archive was made from and the user's JSON. The bytes are described in
//!   `metadata.rs`. In the reorder layout, which has no header copy, it follows the
//!   `output_digest` frame.
//! footer (row-group index — lets `inspect`/random access seek, not scan):
//!   [4] n_row_groups (LE)
//!   per row group: [8] byte_offset (LE, points at the group's frame marker)
//!                  [4] read_count  (LE)
//!                  per stream (names, sequence, quality, in that order):
//!                    [8] stream_offset (LE, absolute offset of the coded bytes)
//!                    [4] stream_len    (LE, coded length)
//!                    [4] stream_crc32c (LE, over exactly those coded bytes)
//!     The per-stream triple lets a remote client project one column — fetch just
//!     the names (~1% of the archive) or just the sequence — with a single range
//!     request and verify it against `stream_crc32c` (the block content digests
//!     cover the DECODED streams, so they can't check a projected fetch of coded
//!     bytes in isolation).
//!   only with the STATIC_QUALITY feature bit:
//!     [4] magic "FQXQ"  [8] offset  [4] len  [4] CRC-32C of the first copy's
//!         table bytes; the second copy's start `len + 8` bytes further on
//!   only with the GROUPED feature bit:
//!     [4] magic "FQXO"  [8] offset  [4] len  [4] CRC-32C of the order bytes
//!   only with the SHARED_REFERENCE feature bit:
//!     [4] magic "FQXS"  [4] frame count (LE)
//!     per reference frame: [8] offset of its marker  [8] payload length
//!                          [4] CRC-32C  [1] kind
//!   [8] total_reads (LE)
//!   [4] whole_file_crc (LE)  -- CRC-32C of the archive from byte 0 through the
//!       total_reads field; a one-pass end-to-end integrity check (`verify`)
//!   [4] footer_crc (LE)      -- CRC-32C of the footer body above, checked before
//!       any offset in the index is trusted
//! trailer (fixed, at EOF):
//!   [8] footer_offset (LE)   -- seek straight to the footer
//!   [4] magic "FQXF"
//! block payload:
//!   [8] names_digest (LE) -- xxh3-64 of this block's DECODED names
//!   [8] seq_digest   (LE) -- xxh3-64 of this block's DECODED sequence
//!   [8] qual_digest  (LE) -- xxh3-64 of this block's DECODED post-binning quality
//!       One digest per stream, each verified after decode so a codec bug that
//!       decodes CRC-valid bytes into wrong-but-in-bounds output is caught at
//!       runtime AND localized to the offending stream. Distinct from the frame
//!       CRC, which only covers stored bytes. Each folds in n_reads + the stream's
//!       per-read lengths so no byte can slide across a read or stream boundary.
//!       Sit inside the payload, so the frame CRC covers them too.
//!   [4] n_reads (LE)
//!   [4] names_len (LE)  [ ] names   (fqxv-tokenizer)
//!   [4] seq_len   (LE)  [ ] seq     (fqxv-seq)
//!   [4] qual_len  (LE)  [ ] qual    (fqxv-fqzcomp, or fqxv-qtable from the
//!                                    archive's quality table)
//!
//! Read reordering (`--order any` / `--order shuffle` on the CLI) uses a
//! distinct whole-file, globally-clustered layout (flag bit3),
//! SPRING-style: all reads are clustered in one pass, then the clustered sequence
//! and the names/quality are each coded in independent moderate blocks that fan
//! out across cores. Clustering is global, so block size is free to be moderate
//! for parallelism without hurting ratio. Both reorder modes share this one
//! path — with order preserved (flag bit2, `--order any`) names/quality are coded
//! in ORIGINAL order and a permutation restores it; with order discarded
//! (`--order shuffle`) they are coded in CLUSTERED order and no permutation is
//! written. Grouped (paired / single-cell, `G > 1`)
//! input reorders too: the reads are clustered ignoring mate structure, but the
//! permutation reconstructs the original spot interleaving, so `keep_order` is
//! forced on and the archive de-interleaves cleanly on `decompress_split`.
//! Layout after the header (and the quality table frames, if any):
//! `[8] n  [ ] flip  [ ] perm  [ ] template  [ ] reference?  [4] n_blocks
//!  [seq block]*n  [ [names][qual] ]*n  [ ] output_digest`
//! (each `[ ]` is a `[u32 len][u32 crc32c][bytes]` frame, CRC-verified on decode;
//! the `reference` frame is present iff flags bit5 FLAG_GLOBAL_REFERENCE is set —
//! it is the shared frozen reference the v4 sequence blocks position against;
//! `perm` is empty without keep-order, `template` is empty unless regenerating
//! names). The trailing `output_digest` frame holds an xxh3-64 over the reads in
//! output order (the reorder analog of the per-block content digest), verified
//! after decode so a codec bug that reconstructs wrong reads is caught.
//! This layout is self-describing and carries no footer/terminator — decode
//! dispatches on flag bit3 before ever reading a block, so the block-region
//! terminator and footer index above apply only to the plain layout.
//! ```
//!
//! When `G > 1`, reads are interleaved per spot (`m0₀, m1₀, …, m0₁, m1₁, …`).
//! Blocks always hold whole spots and start on member 0, so a block splits back
//! into the `G` files by local read index mod `G`. Interleaving lets the name
//! tokenizer collapse the near-identical mate names and keeps reads from one
//! spot adjacent for the sequence model. [`decompress`] streams interleaved
//! FASTQ (pipe to an aligner); [`decompress_split`] restores the `G` files.
//!
//! Member identity is positional on the wire (`local_index % G`), so the archive
//! also records each member's original slot label when it is known -- a run whose
//! read slots are empty over part of the run yields files numbered by original
//! slot with gaps (`_2` and `_4`, no `_1`/`_3`), and positional naming alone would
//! silently renumber them on the way back out.

pub(crate) use crate::crc::{CrcWriter, Hasher, crc_holds, crc32c, crc32c_combine};
pub(crate) use crate::{Error, FORMAT_MAJOR, FORMAT_MINOR, KNOWN_FEATURES, MAGIC, Result};
pub(crate) use fqxv_fqzcomp::{LensForm, QualityBinning};
pub(crate) use std::borrow::Cow;
pub(crate) use std::fs::File;
pub(crate) use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
pub(crate) use xxhash_rust::xxh3::Xxh3;

mod archive;
mod block;
mod cluster;
mod compress;
mod decompress;
mod depth;
mod end;
mod estimate;
mod format;
mod grouped;
mod header_copy;
mod input;
mod inspect;
mod memory;
mod metadata;
mod packed_bases;
mod packed_quality;
mod parity;
mod parse;
mod preset;
mod project;
mod random_access;
mod records;
mod records_par;
mod reorder;
mod select;
mod shared_access;
mod shared_ahead;
mod shared_match;
mod shared_read;
mod shared_recover;
mod shared_unordered;
mod shared_write;
mod spool;
mod static_quality;
mod stream_select;
mod verify;

// Internal flat namespace: every submodule item is `pub(crate)`, re-globbed here
// so each submodule's `use super::*` sees the whole set.
pub(crate) use archive::*;
pub(crate) use block::*;
pub(crate) use cluster::*;
pub(crate) use compress::*;
pub(crate) use end::*;
pub(crate) use format::*;
pub(crate) use grouped::*;
pub(crate) use header_copy::*;
pub(crate) use input::*;
pub(crate) use inspect::*;
pub(crate) use memory::*;
pub(crate) use metadata::{EXT_TAG_METADATA, metadata_section, read_metadata_body};
pub(crate) use packed_bases::*;
pub(crate) use packed_quality::*;
pub(crate) use parity::*;
pub(crate) use parse::*;
pub(crate) use records::RECORD_FRAMING;
pub(crate) use reorder::*;
pub(crate) use select::*;
use shared_ahead::*;
use shared_match::*;
pub(crate) use shared_read::*;
pub(crate) use shared_recover::*;
pub(crate) use shared_unordered::*;
pub(crate) use shared_write::*;
pub(crate) use spool::*;
pub(crate) use static_quality::*;
pub(crate) use stream_select::*;
// `decompress` and `verify` expose only their public surface (below) to the rest
// of the crate; their internals stay module-private, so no `*` glob here.

// Public surface, re-exported unchanged from `lib.rs` at the crate root. These
// explicit `pub use`s elevate the names above the `pub(crate)` globs above so the
// external API is preserved.
pub use compress::{
    EncryptSpec, Params, Stats, compress, compress_auto, compress_interleaved, compress_multi,
};
pub use decompress::{
    DecodeOptions, Recovery, content_stats, decompress, decompress_recover, decompress_split,
};
// Crate-internal only: builds an `ArchiveCipher` from a header + `DecodeOptions`,
// shared by every decode entry point that reads blocks directly (not through
// `decompress` itself).
pub use compress::{spot_name, valid_name_prefix};
#[cfg(test)]
pub(crate) use decompress::MAX_ORDINAL_SEARCH;
pub(crate) use decompress::{
    Opened, Ordinals, SearchRoom, cipher_for_header, decode_grouped, read_listed_block,
};
pub use estimate::{Estimate, estimate};
pub use grouped::decode_read_order;
pub use inspect::{ContentStats, Info, Platform, QUAL_MAX, inspect, peek, peek_recover};
pub use metadata::{Checksum, Metadata, MetadataSource, SourceFile, read_metadata};
pub use preset::{MAX_SHARED_SPOT, member_labels};
pub use project::{EstimateSource, Projection, estimate_compressed, estimate_compressed_sampled};
pub use random_access::{
    BlockContents, GroupLoc, Index, Stream, SuffixParse, decode_block_contents,
    decode_block_contents_with_table, decode_names, decode_quality, decode_quality_with_lens,
    decode_quality_with_seq, decode_quality_with_table, decode_sequence, quality_needs_matches,
    quality_needs_sequence, quality_needs_table,
};
pub use records::{Record, RecordReader, decompress_records};
pub use records_par::{RecordRef, decompress_records_par, decompress_records_par_select};
pub use shared_access::SequenceReader;
pub use shared_write::SharedReference;
pub use spool::SpoolOptions;
pub use static_quality::QualityTable;
pub use stream_select::{StreamSelection, decompress_fasta, decompress_records_select};
pub(crate) use verify::verify_footer_tag;
pub use verify::{
    Verdict, VerifyCheck, VerifyReport, expected_reads, verify, verify_quick, verify_report,
    verify_roundtrip,
};

#[cfg(test)]
mod lens_tests;
#[cfg(test)]
mod shared_damage_tests;
#[cfg(test)]
mod shared_match_tests;
#[cfg(test)]
mod shared_static_tests;
#[cfg(test)]
mod shared_tails_tests;
#[cfg(test)]
mod shared_tests;
#[cfg(test)]
mod shared_unordered_tests;
#[cfg(test)]
mod static_tests;
#[cfg(test)]
mod tests;
