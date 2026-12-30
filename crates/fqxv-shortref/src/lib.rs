//! Shared-reference coding of short-read sequence.
//!
//! Short reads at any useful coverage repeat each other, but a repeat may be
//! anywhere in the file. This crate assembles a reference from the reads, and codes
//! each read as a position on it plus its differences. Reads stay in file order, so no permutation is stored, and
//! slices of them code and decode in parallel once the reference is known.
//!
//! The pieces, bottom up:
//!
//! - [`PackedSeq`] and [`Reference`]: two bits a base, with padding at both ends.
//! - [`Index`]: positions of a fixed sample of the reference's 24-mers.
//! - [`map_reads`]: how best to describe each read, as an [`Alignment`].
//! - [`Histogram`]: coverage of the reference by one batch of reads.
//! - [`encode_slice`] and [`decode_slice`]: the spots themselves.
//! - [`Encoder`]: assembles the reference from the reads as they come, and codes both.
//! - [`ReferenceDecoder`] and [`ChunkLiterals`]: follow it.
//!
//! The design, and the measurements behind it, are in
//! `docs/design/shared-reference.md`. `fqxv` stores what this crate produces as the
//! `SHARED_REFERENCE` layout.
//!
//! Decoding uses no floating point, whose results could differ between platforms,
//! and treats its input as hostile: it returns an error rather than panicking, and
//! never allocates more than the caller's limits allow.
//!
//! ```
//! use fqxv_shortref::*;
//!
//! // A reference, here given rather than assembled.
//! let genome: Vec<u8> = (0..4000u32)
//!     .map(|i| b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 13) as usize & 3])
//!     .collect();
//! let rf = Reference::from_bases(&genome)?;
//! let index = Index::build(&rf, 2);
//!
//! // One pair of reads, the first with a mismatch and an N.
//! let mut seq = genome[500..600].to_vec();
//! seq[40] = b'N';
//! seq.extend_from_slice(&genome[700..800]);
//! let reads = Reads::new(seq.clone(), &[100, 100], 2)?;
//!
//! let alignments = map_reads(&rf, &index, &reads)?;
//! let hist = Histogram::of(&rf, &reads, &alignments);
//! let slice = encode_slice(&rf, &hist, &reads, &alignments, 0..1)?;
//! let mut literals = Vec::new();
//! literal_bases(&reads, &alignments, 0..1, &mut literals);
//!
//! let literals = PackedSeq::from_bases(&literals);
//! let own = Literals::new(&literals, 0..literals.len())?;
//! let (lens, out) = decode_slice(&rf, &hist, own, &slice, 2, 1, 1000)?;
//! assert_eq!((lens, out), (vec![100, 100], seq));
//! # Ok::<(), fqxv_shortref::Error>(())
//! ```

#![deny(clippy::float_arithmetic)]

use thiserror::Error;

mod align;
mod assemble;
mod bases;
mod copies;
mod decoder;
mod encoder;
mod external;
mod histogram;
mod index;
mod kmer;
mod map;
mod model;
mod packed;
mod patch;
mod quality;
mod reads;
mod reference;
mod slice;
#[cfg(test)]
mod testutil;

pub use align::{Alignment, MAX_PLACED, Placement};
pub use decoder::{Added, Ahead, ChunkLiterals, ReferenceDecoder};
pub use encoder::{
    CHUNK_SPOTS, ChunkBases, EncodedChunk, Encoder, FIRST_CHUNK_SPOTS, Params, PendingChunk,
};
#[doc(hidden)]
pub use external::external_digest;
pub use histogram::Histogram;
pub use index::Index;
#[doc(hidden)]
pub use kmer::sampled_kmers;
pub use map::map_reads;
pub use packed::PackedSeq;
pub use quality::{ERROR_UNIT, expected_errors};
pub use reads::Reads;
pub use reference::{MAX_REFERENCE, PAD, Reference};
pub use slice::{
    Literals, Matches, SLICE_SPOTS, decode_slice, decode_slice_matched, encode_slice, literal_bases,
};

/// Most reads in a spot.
pub const MAX_GROUP: usize = 4;

/// Errors returned by this crate.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// The compressed stream was malformed or truncated, or belongs to another
    /// reference.
    #[error("malformed shared-reference stream: {0}")]
    Malformed(&'static str),
    /// The caller's input is inconsistent.
    #[error("invalid input: {0}")]
    Input(&'static str),
    /// The reference would exceed [`MAX_REFERENCE`].
    #[error("reference longer than 2^32 bases")]
    ReferenceTooLong,
    /// Decoding needs a longer reference than the caller allows. It takes a quarter of
    /// a byte for each base, and up to twice that while it is rewritten.
    #[error("needs a reference of {needed} bases, over the limit of {limit}")]
    ReferenceLimit {
        /// Reference length the stream calls for.
        needed: u64,
        /// The caller's limit.
        limit: u64,
    },
}

/// Bounds-checked cursor that fails with this crate's [`Error`].
type ByteReader<'a> = fqxv_bytes::Reader<'a, Error>;

impl fqxv_bytes::ReaderError for Error {
    fn truncated() -> Self {
        Error::Malformed("truncated")
    }
    fn bad_varint() -> Self {
        Error::Malformed("varint too long")
    }
    fn oversized() -> Self {
        Error::Malformed("length too large to allocate")
    }
}

/// The result type for this crate.
pub type Result<T> = std::result::Result<T, Error>;
