//! Static-table coding of quality scores that take at most four values.
//!
//! The usual quality coder adapts as it goes, so it must code one symbol after
//! another. This one fits a small table to the file ([`Table::fit`]), stores it
//! once, and codes every quality from that fixed table ([`encode`], [`decode`]).
//! With nothing to update, sixteen reads are coded side by side: the stream is
//! laid out in sixteen lanes so that a vector implementation can code one
//! position of sixteen reads in a single step.
//!
//! [`encode`] and [`decode`] run the fastest coder the CPU has, chosen at run
//! time: AVX-512 (one vector per step), AVX2 (two eight-lane halves per step),
//! NEON on 64-bit ARM (four lanes to a vector), or plain scalar code, one lane at
//! a time. The scalar coder is the specification of the stream, and the only
//! coder on any other CPU; the vector coders
//! write and read the same bytes, for damaged streams too, and are tested
//! against it. The design, and the measurements behind it, are in
//! `docs/design/static-quality.md`. The `fqxv` container uses this crate where
//! `Params::static_quality` is set, as the command line does by default.
//!
//! The table fit, the scalar coder and every decoder use no floating point, so
//! that neither the table nor the coded bytes can differ between platforms. The
//! one exception is a division in the vector *encoders*, whose quotient is exact
//! whatever the CPU or rounding mode: done in doubles on x86, and in singles with
//! an integer correction on ARM (the proofs are on `div` in `avx2.rs`,
//! `avx512.rs` and `neon.rs`). Decoding treats its input as hostile: it
//! returns an error rather than panicking, and its memory is bounded by the
//! caller's read lengths (a stream longer than those lengths can use is refused
//! before anything is copied).
//!
//! ```
//! use fqxv_qtable::*;
//!
//! // Two pairs of reads, in file order: read 1, read 2, read 1, read 2.
//! let bases = b"ACGTACGTACGTACGTAC";
//! let quals = b"FFFF:FFFFFFF,FFF#F";
//! let lens = [5, 4, 5, 4];
//! let reads = Reads { quals, bases, lens: &lens, group: 2 };
//!
//! let table = Table::fit(&reads)?;
//! let coded = encode(&table, &reads)?;
//! let table = Table::from_bytes(&table.to_bytes())?;
//! assert_eq!(decode(&table, &coded, bases, &lens, 2)?, quals);
//! # Ok::<(), fqxv_qtable::Error>(())
//! ```

#![deny(clippy::float_arithmetic)]

use thiserror::Error;

#[cfg(target_arch = "x86_64")]
mod avx2;
#[cfg(target_arch = "x86_64")]
mod avx512;
mod coder;
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
mod lanes;
#[cfg(target_arch = "aarch64")]
mod neon;
mod table;

pub use coder::{
    Path, decode, decode_any, decode_classed, decode_with, encode, encode_any, encode_classed,
    encode_with,
};
pub use table::Table;

/// Read classes there can be (see [`Table::fit_classed`]).
pub const CLASSES: u8 = 6;
/// Spots coded side by side. Part of the stream format.
pub const LANES: usize = 16;
/// rANS state sets, each with its own word stream. Step `t` of a batch uses set `t % SETS`.
pub(crate) const SETS: usize = 2;
/// The role of a position that does not exist, or is not known yet.
pub(crate) const NONE: u8 = 4;
/// Levels of the multiscale order: positions 0, 16, 32, ...; then the other
/// multiples of 8; of 4; of 2; then the odd positions.
pub(crate) const LEVELS: [(usize, usize); 5] = [(0, 16), (8, 16), (4, 8), (2, 4), (1, 2)];
/// Probabilities are 14-bit.
pub(crate) const SCALE: u32 = 14;
pub(crate) const ONE: u32 = 1 << SCALE;

/// Rows in each of the six tables (see `coder::rows` for the index of each).
pub(crate) const SIZES: [usize; 6] = [6250, 7500, 16000, 27000, 2500, 6000];
/// First row of each table in the concatenated list.
pub(crate) const OFFSETS: [usize; 6] = [0, 6250, 13750, 29750, 56750, 59250];
/// Rows in a [`Table`].
pub const ROWS: usize = 65_250;

/// The format's sigmoid: P(yes), 14-bit, for a summed logit of `(index - 768) / 16`.
pub(crate) static SIG: [u16; 2048] = include!("sig_lut.rs");

/// Errors from fitting, encoding and decoding.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// The qualities take more than four values; this coder does not apply.
    #[error("qualities take more than four values")]
    TooManyValues,
    /// Reads per spot other than one or two.
    #[error("unsupported reads per spot: {0} (one or two are supported)")]
    UnsupportedGroup(usize),
    /// The read lengths do not describe the bases and qualities given.
    #[error("read lengths do not match the data: {0}")]
    Shape(&'static str),
    /// A quality to encode is not one of the table's values.
    #[error("quality value {0} is not in the table")]
    UnknownValue(u8),
    /// The coded stream or table is damaged.
    #[error("malformed static-table quality data: {0}")]
    Malformed(&'static str),
    /// A coder was asked for by name that this CPU cannot run.
    #[error("unsupported: {0}")]
    Unsupported(&'static str),
}

/// A specialized `Result` for this crate.
pub type Result<T> = std::result::Result<T, Error>;

/// The reads of one block, in file order. With `group == 2` the reads alternate
/// read 1, read 2, and each read 2 is coded with its read 1 as context.
#[derive(Debug, Clone, Copy)]
pub struct Reads<'a> {
    /// Quality bytes of every read, concatenated.
    pub quals: &'a [u8],
    /// Base bytes of every read, concatenated (`A`, `C`, `G`, `T`; anything else is "other").
    pub bases: &'a [u8],
    /// Length of each read.
    pub lens: &'a [u32],
    /// Reads per spot: 1 or 2.
    pub group: usize,
}

/// Check a block's shape; returns the start of every read (plus the total).
pub(crate) fn starts(
    lens: &[u32],
    group: usize,
    bases: usize,
    quals: Option<usize>,
) -> Result<Vec<usize>> {
    if group != 1 && group != 2 {
        return Err(Error::UnsupportedGroup(group));
    }
    if !lens.len().is_multiple_of(group) {
        return Err(Error::Shape(
            "read count is not a multiple of reads per spot",
        ));
    }
    let mut out = Vec::with_capacity(lens.len() + 1);
    let mut at = 0usize;
    for &l in lens {
        out.push(at);
        at = at
            .checked_add(l as usize)
            .ok_or(Error::Shape("total length overflows"))?;
    }
    out.push(at);
    if at != bases || quals.is_some_and(|q| q != at) {
        return Err(Error::Shape("lengths do not sum to the data given"));
    }
    Ok(out)
}
