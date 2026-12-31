//! Positional read-name tokenizer for FASTQ headers.
//!
//! Each name is split into maximal runs of digits / non-digits, and every token
//! is compared to the previous record's token at the same position:
//!
//! - identical bytes -> `MATCH` (constant instrument/run/lane/tile prefixes),
//! - numeric vs. a previous numeric -> `DELTA` (incrementing x/y coordinates),
//! - otherwise a literal string or number.
//!
//! Tokens are split into separate role streams (per-record token counts,
//! per-column ops, string lengths, string bytes, numeric literals, numeric
//! paddings, numeric deltas), each entropy-coded with [`fqxv_rans`] so every
//! stream models a clean distribution. The ops and numeric deltas are coded
//! **one rANS stream per token column**: the op and delta at a given column are
//! near-constant across records (column 3 is always DELTA, the x-coordinate
//! delta is always small), so each column collapses to almost nothing — far
//! better than one mixed stream, where the entropy coder can't see the
//! record-periodic structure. Every stream is compressed at both rANS orders
//! and the smaller kept (the order is self-describing in the stream header, so
//! the decoder needs no side channel). Round-trips are byte-exact.
//!
//! [`encode_compact`] goes further where it pays: flowcell coordinates are coded as
//! steps on the flowcell's grid of wells, and strings that recur are stored once.
//! [`encode_units`] also takes UUIDs and lists of numbers out of the names, which is most
//! of what Nanopore names consist of.
//!
//! ```
//! use fqxv_tokenizer::{encode, decode};
//! let names: Vec<&[u8]> = vec![
//!     b"INST:1:FC:1:1101:1000:2000",
//!     b"INST:1:FC:1:1101:1005:2050",
//! ];
//! let enc = encode(&names).unwrap();
//! let out = decode(&enc).unwrap();
//! assert_eq!(out, names);
//! ```

// Floating point could differ between platforms, and decoding must not.
#![deny(clippy::float_arithmetic)]

mod coords;
mod units;

use std::collections::HashMap;

use coords::{Column, Y_OFFSET};
use fqxv_bytes::{ReaderError, unzigzag, write_varint, zigzag};
use fqxv_rans::Order;
use thiserror::Error;
use units::Units;

/// Errors returned by the tokenizer codec.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// The compressed stream was malformed or truncated.
    #[error("malformed name stream: {0}")]
    Malformed(&'static str),
    /// Underlying rANS coder failure.
    #[error(transparent)]
    Rans(#[from] fqxv_rans::Error),
}

/// The result type for this crate.
pub type Result<T> = std::result::Result<T, Error>;

const FORMAT_VERSION: u8 = 1;
/// The stream of [`encode_compact`]: `[2][flags]`, `[column of x]` if [`WITH_COORDS`],
/// then as version 1, and the parts that the flags name, in the order they are listed.
const COMPACT_VERSION: u8 = 2;
/// The string literals are the distinct strings, and which of them each `STR` op takes
/// follows, in the form of one column's delta planes.
const WITH_LIST: u8 = 1;
/// The columns of `x` and `y` have no delta planes, and the pair follows (see [`coords`]).
const WITH_COORDS: u8 = 2;
/// The stream of [`encode_units`], whose layout is in [`units`]: names of version 1 or 2, and
/// what was taken out of them.
const UNITS_VERSION: u8 = 3;
/// Most distinct strings a [`WITH_LIST`] stream has.
const MAX_LIST: usize = 1 << 16;
// Op codes. Ops are bucketed per token column, and a per-record token count
// delimits records, so no in-band end-of-record marker is needed.
const MATCH: u8 = 0;
const STR: u8 = 1;
const NUM: u8 = 2;
const DELTA: u8 = 3;
// Numeric runs longer than this don't fit i64; encode them as string literals.
const MAX_NUM_DIGITS: usize = 18;
// Ops and deltas are coded per token column (position within the name) up to
// this cap, so each column (tile / x / y …) is modeled on its own distribution.
const MAX_COL: usize = 63;

// Cap on any single rANS sub-stream's decoded length, as a multiple of the whole
// compressed names stream (with a floor for tiny inputs). Names decode one block
// at a time, and no individual stream legitimately expands past this — the large
// expansion in repetitive data comes from token reconstruction (MATCH/DELTA
// replays), not from one stream. On the untrusted direct-decode path this stops
// a corrupt output-length header from allocating gigabytes; see
// [`fqxv_rans::decode_bounded`].
const MAX_STREAM_EXPANSION: usize = 1 << 16;
const MIN_STREAM_BOUND: usize = 1 << 20;
// Cap on the text of all decoded names together. A listed string or a MATCH costs nothing
// to repeat, so the per-stream cap leaves the product of a long string and many records
// open. Names have `MIN_TEXT_BOUND`, or what one stream may hold if that is more, and
// `TEXT_PER_NAME` for each: names of over 1 KiB on average, in more than 1 GiB of them.
const MIN_TEXT_BOUND: usize = 1 << 30;
const TEXT_PER_NAME: usize = 1 << 10;

/// One token of a name being encoded. `bytes` borrows a slice of the input name, so
/// millions of names cost no per-token allocation.
struct Tok<'a> {
    is_num: bool,
    bytes: &'a [u8],
    value: i64,
}

/// One token of a decoded name: where it ends in the name (it starts where the one
/// before it ends), and its value if it is numeric.
#[derive(Clone, Copy)]
struct DecTok {
    end: usize,
    num: Option<i64>,
}

/// The name being rebuilt and its tokens. Decoding keeps two, this record's and the
/// last one's, and swaps them, so an unchanged token is a copy between two buffers
/// that are already allocated.
#[derive(Default)]
struct DecName {
    bytes: Vec<u8>,
    toks: Vec<DecTok>,
}

impl DecName {
    fn clear(&mut self) {
        self.bytes.clear();
        self.toks.clear();
    }

    /// Close the token whose bytes were just appended.
    fn end_token(&mut self, num: Option<i64>) {
        let end = self.bytes.len();
        self.toks.push(DecTok { end, num });
    }

    /// Token `i` and its bytes.
    fn token(&self, i: usize) -> Option<(DecTok, &[u8])> {
        let t = *self.toks.get(i)?;
        let start = if i == 0 { 0 } else { self.toks[i - 1].end };
        Some((t, &self.bytes[start..t.end]))
    }

    /// Append a numeric token, zero-padded to its original width.
    fn push_num(&mut self, value: i64, width: usize) {
        let mut buf = [0u8; 20]; // the digits of `i64::MIN`, and its sign
        let mut at = buf.len();
        let mut rest = value.unsigned_abs();
        loop {
            at -= 1;
            buf[at] = b'0' + (rest % 10) as u8;
            rest /= 10;
            if rest == 0 {
                break;
            }
        }
        // Only a damaged stream has a negative value.
        if value < 0 {
            at -= 1;
            buf[at] = b'-';
        }
        let digits = &buf[at..];
        let pad = width.saturating_sub(digits.len());
        self.bytes.resize(self.bytes.len() + pad, b'0');
        self.bytes.extend_from_slice(digits);
        self.end_token(Some(value));
    }
}

/// Compress `stream` at both rANS orders and return the smaller encoding. The
/// order is recorded in the rANS stream header, so [`fqxv_rans::decode`]
/// recovers it without any side channel — picking the best order per stream is
/// therefore free on the decode side.
fn encode_best(stream: &[u8]) -> Result<Vec<u8>> {
    let o0 = fqxv_rans::encode(stream, Order::Zero)?;
    let o1 = fqxv_rans::encode(stream, Order::One)?;
    Ok(if o1.len() < o0.len() { o1 } else { o0 })
}

/// Append a flat stream as `[varint comp_len, comp_bytes]`, best order.
fn push_stream(out: &mut Vec<u8>, stream: &[u8]) -> Result<()> {
    let c = encode_best(stream)?;
    write_varint(out, c.len() as u64);
    out.extend_from_slice(&c);
    Ok(())
}

/// Read one flat `[varint comp_len, comp_bytes]` stream and rANS-decode it,
/// rejecting a decoded length above `max_out` before it is allocated.
fn read_stream(r: &mut Cursor<'_>, max_out: usize) -> Result<Vec<u8>> {
    let len = r.varint()? as usize;
    Ok(fqxv_rans::decode_bounded(r.take(len)?, max_out)?)
}

/// One column's numeric deltas as fixed-width little-endian byte planes:
/// `[varint width]` then one best-order stream per byte plane. Splitting a value's low/high bytes into separate streams lets
/// each plane model its own distribution — the high planes of x/y coordinate
/// deltas are near-zero and compress away, which coding the packed varints in
/// one model cannot reach. `width == 0` marks an empty column.
fn delta_planes<T: Copy + Into<u64>>(col: &[T]) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    let Some(maxv) = col.iter().map(|&v| v.into()).max() else {
        write_varint(&mut out, 0);
        return Ok(out);
    };
    let width = (64 - maxv.leading_zeros()).div_ceil(8).max(1) as usize;
    write_varint(&mut out, width as u64);
    for plane in 0..width {
        let byte = |&v: &T| (v.into() >> (8 * plane)) as u8;
        let s: Vec<u8> = col.iter().map(byte).collect();
        push_stream(&mut out, &s)?;
    }
    Ok(out)
}

/// Inverse of [`delta_planes`], for every column in turn. `n_delta[col]` (derived from
/// the op stream: one delta per `DELTA` op in that column) gives each column's value
/// count, so no per-column length is stored; it also bounds the per-column allocation.
fn read_delta_planes(r: &mut Cursor<'_>, n_delta: &[usize]) -> Result<Vec<Vec<u64>>> {
    let cols = n_delta.iter().take(MAX_COL + 1);
    cols.map(|&n| read_planes(r, n)).collect()
}

/// A number that [`read_planes`] puts together from its bytes.
trait Plane: Copy + Default {
    const WIDTH: usize = size_of::<Self>();
    fn put(&mut self, byte: u8, plane: usize);
}

impl Plane for u32 {
    fn put(&mut self, byte: u8, plane: usize) {
        *self |= u32::from(byte) << (8 * plane);
    }
}

impl Plane for u64 {
    fn put(&mut self, byte: u8, plane: usize) {
        *self |= u64::from(byte) << (8 * plane);
    }
}

/// One column of [`delta_planes`], of `n` values, or none if the stream says it is empty.
fn read_planes<T: Plane>(r: &mut Cursor<'_>, n: usize) -> Result<Vec<T>> {
    let width = r.varint()? as usize;
    if width == 0 {
        return Ok(Vec::new());
    }
    if width > T::WIDTH {
        return Err(Error::Malformed("delta plane too wide"));
    }
    // `n` derives from the untrusted `n_records` header, so reserve fallibly:
    // a corrupt count must error, not abort on a huge infallible allocation.
    let mut vals: Vec<T> = Vec::new();
    vals.try_reserve_exact(n)
        .map_err(|_| Error::Malformed("delta plane too large to allocate"))?;
    vals.resize(n, T::default());
    for plane in 0..width {
        let len = r.varint()? as usize;
        // Each plane must decode to exactly `n` bytes, so bound the decode by
        // `n` up front — a corrupt length header can't over-allocate.
        let bytes = fqxv_rans::decode_bounded(r.take(len)?, n)?;
        if bytes.len() != n {
            return Err(Error::Malformed("delta plane length mismatch"));
        }
        for (v, &b) in vals.iter_mut().zip(bytes.iter()) {
            v.put(b, plane);
        }
    }
    Ok(vals)
}

/// RLE-encode the op columns into (per-column run counts, run symbols, run
/// lengths), each its own best-order stream. Op columns are near-periodic —
/// paired mates share x/y coordinates, so a coordinate column alternates
/// MATCH/DELTA — so a handful of run symbols and small run lengths carry the
/// whole thing, an order of magnitude below coding the raw ops.
fn push_op_rle(out: &mut Vec<u8>, cols: &[Vec<u8>]) -> Result<()> {
    let mut counts = Vec::new();
    let mut syms = Vec::new();
    let mut lens = Vec::new();
    for col in cols {
        let mut runs = 0u64;
        let mut i = 0;
        while i < col.len() {
            let s = col[i];
            let mut run = 1u64;
            while i + (run as usize) < col.len() && col[i + run as usize] == s {
                run += 1;
            }
            syms.push(s);
            write_varint(&mut lens, run);
            runs += 1;
            i += run as usize;
        }
        write_varint(&mut counts, runs);
    }
    push_stream(out, &counts)?;
    push_stream(out, &syms)?;
    push_stream(out, &lens)?;
    Ok(())
}

/// Inverse of [`push_op_rle`]. `n_records` bounds each column's length (a column
/// holds at most one op per record), guarding a corrupt run length from
/// allocating unboundedly. The last column also takes the ops of every token past it,
/// so it is bounded by `n_tokens`, the number of tokens in all.
fn read_op_rle(
    r: &mut Cursor<'_>,
    n_records: usize,
    n_tokens: usize,
    max_out: usize,
) -> Result<Vec<Vec<u8>>> {
    let counts = read_stream(r, max_out)?;
    let syms = read_stream(r, max_out)?;
    let lens = read_stream(r, max_out)?;
    let mut c_counts = Cursor::new(&counts);
    let mut c_lens = Cursor::new(&lens);
    let mut sym_pos = 0usize;
    let mut cols = Vec::with_capacity(MAX_COL + 1);
    // Aggregate op bytes across every column. The per-column `n_records` guard
    // below bounds each of the 65 columns alone, but 65 columns can still reach
    // `65 * n_records` — and `n_records` itself can be as large as `max_out` — so
    // the columns together (and the delta planes they later size) could allocate
    // ~65x past the per-stream cap every other stream obeys (#142). The op
    // content is one logical stream; hold its total to `max_out` too.
    let mut total_ops = 0usize;
    for c in 0..=MAX_COL {
        let max_len = if c == MAX_COL { n_tokens } else { n_records };
        let n_runs = c_counts.varint()?;
        let mut col = Vec::new();
        for _ in 0..n_runs {
            let s = *syms
                .get(sym_pos)
                .ok_or(Error::Malformed("op sym underrun"))?;
            sym_pos += 1;
            let run = c_lens.varint()? as usize;
            // `max_len` is bounded by the token stream (see `decode`), so this
            // is a tight cap on the column length. `checked_add` also stops a
            // near-`usize::MAX` run from overflowing the sum past the check.
            if col
                .len()
                .checked_add(run)
                .is_none_or(|total| total > max_len)
            {
                return Err(Error::Malformed("op run too long"));
            }
            total_ops = total_ops
                .checked_add(run)
                .filter(|&t| t <= max_out)
                .ok_or(Error::Malformed("op columns exceed the stream bound"))?;
            // Grow fallibly so even a within-bound run can't abort on OOM.
            col.try_reserve(run)
                .map_err(|_| Error::Malformed("op run too large to allocate"))?;
            col.resize(col.len() + run, s);
        }
        cols.push(col);
    }
    Ok(cols)
}

/// Number of decimal digits in a non-negative numeric token's canonical form,
/// used to derive a token's width from its value (only genuine leading-zero
/// padding then needs to be stored).
fn natural_digits(value: i64) -> usize {
    // Arithmetic digit count avoids a per-token `String` allocation in the
    // hot encode/decode paths. Tokens are parsed from digit runs, so `value`
    // is non-negative; `ilog10` is undefined at 0, hence the special case.
    if value <= 0 {
        1
    } else {
        value.ilog10() as usize + 1
    }
}

/// One column of a regenerable read-name template.
#[derive(Debug, Clone, PartialEq, Eq)]
enum TemplateColumn {
    /// Constant bytes (separators, prefixes, and constant numeric fields).
    Const(Vec<u8>),
    /// A per-read counter: the value at position `j` is `start + j`, rendered in
    /// decimal and left-zero-padded to `pad` (0 = the natural, unpadded width).
    Counter { start: i64, pad: usize },
}

/// A read-name template that regenerates each name purely from its position — a
/// name is the concatenation of its columns with counters evaluated at the
/// position. It is detected (see [`detect_template`]) only when every name shares
/// one digit/non-digit structure and each numeric column is either constant or a
/// `start + row_index` counter, i.e. the names carry nothing but read order (as
/// with SRA `@RUN.N N …` headers). Regenerating them makes the names stream
/// essentially free — at the cost of renumbering reads, so it is reorder-lossy
/// and must be opt-in.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameTemplate {
    columns: Vec<TemplateColumn>,
}

/// Upper bound on template columns (bounds header size; names with more
/// digit/non-digit runs are treated as not regenerable).
const MAX_TEMPLATE_COLS: usize = 64;

/// Upper bound on a counter column's zero-pad width. A real read-name numeric
/// field is a handful of digits; this cap (comfortably above any genuine value)
/// stops a corrupt template from driving an unbounded fill in [`NameTemplate::regenerate`].
const MAX_COUNTER_PAD: usize = 1024;

impl NameTemplate {
    /// A synthetic renumbering template: the name at output position `j` is the
    /// bare decimal counter `j + 1`. Used by the reorder-lossy renumber path when
    /// [`detect_template`] finds no regenerable structure in the original names, so
    /// the name stream AND the order permutation are both dropped (SPRING-style
    /// renumbering) rather than stored losslessly. The reads themselves (sequence
    /// and quality) are preserved exactly; only the original names are discarded.
    #[must_use]
    pub fn renumber() -> Self {
        NameTemplate {
            columns: vec![TemplateColumn::Counter { start: 1, pad: 0 }],
        }
    }

    /// [`renumber`](Self::renumber) with `prefix` and a `.` before the counter.
    #[must_use]
    pub fn renumber_after(prefix: &[u8]) -> Self {
        let mut template = Self::renumber();
        let constant = [prefix, b"."].concat();
        template.columns.insert(0, TemplateColumn::Const(constant));
        template
    }

    /// Regenerate the name at position `index` (counters evaluated at `index`).
    #[must_use]
    pub fn regenerate(&self, index: usize) -> Vec<u8> {
        let mut out = Vec::new();
        for col in &self.columns {
            match col {
                TemplateColumn::Const(b) => out.extend_from_slice(b),
                TemplateColumn::Counter { start, pad } => {
                    let s = (start + index as i64).to_string();
                    if s.len() < *pad {
                        out.extend(std::iter::repeat_n(b'0', pad - s.len()));
                    }
                    out.extend_from_slice(s.as_bytes());
                }
            }
        }
        out
    }

    /// Serialize the template for storage in a container header.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        write_varint(&mut out, self.columns.len() as u64);
        for col in &self.columns {
            match col {
                TemplateColumn::Const(b) => {
                    out.push(0);
                    write_varint(&mut out, b.len() as u64);
                    out.extend_from_slice(b);
                }
                TemplateColumn::Counter { start, pad } => {
                    out.push(1);
                    write_varint(&mut out, zigzag(*start));
                    write_varint(&mut out, *pad as u64);
                }
            }
        }
        out
    }

    /// Deserialize a template written by [`NameTemplate::to_bytes`].
    pub fn from_bytes(src: &[u8]) -> Result<Self> {
        let mut r = Cursor::new(src);
        let ncol = r.varint()? as usize;
        if ncol > MAX_TEMPLATE_COLS {
            return Err(Error::Malformed("name template too large"));
        }
        let mut columns = Vec::with_capacity(ncol);
        for _ in 0..ncol {
            match r.u8()? {
                0 => {
                    let len = r.varint()? as usize;
                    columns.push(TemplateColumn::Const(r.take(len)?.to_vec()));
                }
                1 => {
                    let start = unzigzag(r.varint()?);
                    let pad = r.varint()? as usize;
                    if pad > MAX_COUNTER_PAD {
                        return Err(Error::Malformed("name-template counter pad too large"));
                    }
                    columns.push(TemplateColumn::Counter { start, pad });
                }
                _ => return Err(Error::Malformed("bad name-template column tag")),
            }
        }
        Ok(NameTemplate { columns })
    }
}

/// Detect a regenerable counter template over `names` (given in ORIGINAL order),
/// or `None` if the names carry more than their position. Every name must share
/// the same digit/non-digit column structure; each column must be either
/// identical across all names, or a numeric `first + row_index` counter (natural
/// or fixed-zero-padded width). This is the common SRA case (`@RUN.N N length=L`)
/// where the number is just the read index; other schemes (Illumina tile/x/y)
/// return `None`.
#[must_use]
pub fn detect_template(names: &[&[u8]]) -> Option<NameTemplate> {
    let first = tokenize(names.first()?);
    let ncol = first.len();
    if ncol == 0 || ncol > MAX_TEMPLATE_COLS {
        return None;
    }
    struct Col {
        first_bytes: Vec<u8>,
        first_val: i64,
        is_num: bool,
        const_ok: bool,
        nat_ok: bool,   // natural-width counter still possible
        fixed_ok: bool, // fixed-width (leading-zero) counter still possible
        width: usize,
    }
    let mut cols: Vec<Col> = first
        .iter()
        .map(|t| Col {
            first_bytes: t.bytes.to_vec(),
            first_val: t.value,
            is_num: t.is_num,
            const_ok: true,
            nat_ok: t.is_num,
            fixed_ok: t.is_num,
            width: t.bytes.len(),
        })
        .collect();

    for (row, name) in names.iter().enumerate() {
        let toks = tokenize(name);
        if toks.len() != ncol {
            return None;
        }
        for (c, t) in cols.iter_mut().zip(&toks) {
            if t.is_num != c.is_num {
                return None; // structure must be stable across all names
            }
            if c.const_ok && t.bytes != c.first_bytes.as_slice() {
                c.const_ok = false;
            }
            if c.is_num && (c.nat_ok || c.fixed_ok) {
                if c.first_val.checked_add(row as i64) != Some(t.value) {
                    if !c.const_ok {
                        return None;
                    }
                    c.nat_ok = false;
                    c.fixed_ok = false;
                    continue;
                }
                let s = t.value.to_string();
                if t.bytes != s.as_bytes() {
                    c.nat_ok = false;
                }
                if t.bytes.len() != c.width || s.len() > c.width {
                    c.fixed_ok = false;
                } else if c.fixed_ok {
                    let mut b = vec![b'0'; c.width - s.len()];
                    b.extend_from_slice(s.as_bytes());
                    if t.bytes != b.as_slice() {
                        c.fixed_ok = false;
                    }
                }
            }
            // It carries more than position. Most names show that within a few reads.
            if !(c.const_ok || c.nat_ok || c.fixed_ok) {
                return None;
            }
        }
    }

    let mut columns = Vec::with_capacity(ncol);
    for c in cols {
        if c.const_ok {
            columns.push(TemplateColumn::Const(c.first_bytes));
        } else if c.nat_ok {
            columns.push(TemplateColumn::Counter {
                start: c.first_val,
                pad: 0,
            });
        } else if c.fixed_ok {
            columns.push(TemplateColumn::Counter {
                start: c.first_val,
                pad: c.width,
            });
        } else {
            return None; // this column carries more than position
        }
    }
    Some(NameTemplate { columns })
}

/// Encode a list of read names.
///
/// Tokens are split into separate role streams — per-column ops, string lengths,
/// string bytes, numeric literals, leading-zero paddings, and per-column numeric
/// deltas — each entropy coded on its own so rANS models a clean distribution
/// per stream (in particular the incrementing x/y-coordinate deltas compress far
/// better apart from string bytes, and per column rather than mixed together).
///
/// Every release can decode the result. [`encode_compact`] makes a smaller one.
pub fn encode(names: &[&[u8]]) -> Result<Vec<u8>> {
    encode_names(names, false)
}

/// Like [`encode`], but never larger, and smaller for names with flowcell coordinates or
/// with strings that recur, such as sample indexes. Coordinates are coded as steps on
/// the flowcell's grid, and a string that recurs is stored once.
///
/// Where neither helps the result is that of [`encode`]. Otherwise [`is_compact`] is
/// true of it, and releases up to 0.8 cannot decode it.
pub fn encode_compact(names: &[&[u8]]) -> Result<Vec<u8>> {
    encode_names(names, true)
}

/// Like [`encode_compact`], but never larger, and smaller for names with UUIDs or long
/// lists of numbers in them, such as those of Nanopore reads. Each is coded as a whole,
/// and what follows it lines up from name to name.
///
/// Where that does not help the result is that of [`encode_compact`]. Otherwise
/// [`has_units`] is true of it, and releases up to 0.9 cannot decode it.
pub fn encode_units(names: &[&[u8]]) -> Result<Vec<u8>> {
    let (compact, units) = rayon::join(|| encode_compact(names), || units_stream(names, true));
    let compact = compact?;
    Ok(shorter_units(names, units?, compact.len())?.unwrap_or(compact))
}

/// How many bytes [`encode_units`] saves on `names` over [`encode_compact`]. Works on this
/// thread only, and takes little time if they have no UUIDs or lists.
pub fn units_saving(names: &[&[u8]]) -> Result<usize> {
    let Some(units) = units_stream(names, true)? else {
        return Ok(0);
    };
    let compact = encode_compact(names)?.len();
    let units = shorter_units(names, Some(units), compact)?;
    Ok(units.map_or(0, |u| compact - u.len()))
}

/// The stream of names without their UUIDs and, `with_lists`, their lists, and whether they
/// had lists. `None` if there is nothing to take out of them.
fn units_stream(names: &[&[u8]], with_lists: bool) -> Result<Option<(Vec<u8>, bool)>> {
    let Some(units) = Units::take(names, with_lists) else {
        return Ok(None);
    };
    let mut out = vec![UNITS_VERSION];
    if units.write(&encode_compact(&units.names())?, &mut out)? {
        return Ok(Some((out, units.has_lists())));
    }
    if units.has_lists() {
        return units_stream(names, false);
    }
    Ok(None)
}

/// The stream `units` of `names`, or the one that leaves lists in the names, if either is
/// shorter than `limit`.
fn shorter_units(
    names: &[&[u8]],
    mut units: Option<(Vec<u8>, bool)>,
    limit: usize,
) -> Result<Option<Vec<u8>>> {
    if units
        .as_ref()
        .is_some_and(|(s, lists)| *lists && s.len() >= limit)
    {
        units = units_stream(names, false)?;
    }
    Ok(units.map(|(s, _)| s).filter(|s| s.len() < limit))
}

/// Whether a stream is one that only [`encode_units`] makes.
#[must_use]
pub fn has_units(stream: &[u8]) -> bool {
    stream.first() == Some(&UNITS_VERSION)
}

/// Whether a stream is one that only [`encode_compact`] makes.
#[must_use]
pub fn is_compact(stream: &[u8]) -> bool {
    stream.first() == Some(&COMPACT_VERSION)
}

/// The string literals of a block, as the streams that go where version 1 has them, and
/// for [`WITH_LIST`] the choice of each `STR` op.
struct Strings {
    flat: Vec<u8>,
    choices: Vec<u8>,
}

impl Strings {
    fn flat<'a>(strs: impl IntoIterator<Item = &'a [u8]>) -> Result<Vec<u8>> {
        let (mut lens, mut data) = (Vec::new(), Vec::new());
        for s in strs {
            write_varint(&mut lens, s.len() as u64);
            data.extend_from_slice(s);
        }
        let mut out = Vec::new();
        push_stream(&mut out, &lens)?;
        push_stream(&mut out, &data)?;
        Ok(out)
    }

    /// Every string in full.
    fn plain(strs: &[&[u8]]) -> Result<Self> {
        Ok(Strings {
            flat: Self::flat(strs.iter().copied())?,
            choices: Vec::new(),
        })
    }

    /// The distinct strings, in order of appearance. `None` if there are too many.
    fn listed(strs: &[&[u8]]) -> Result<Option<Self>> {
        let mut seen: HashMap<&[u8], u64> = HashMap::new();
        let mut list = Vec::new();
        let mut choices = Vec::with_capacity(strs.len());
        for &s in strs {
            let id = *seen.entry(s).or_insert_with(|| {
                list.push(s);
                list.len() as u64 - 1
            });
            if list.len() > MAX_LIST {
                return Ok(None);
            }
            choices.push(id);
        }
        Ok(Some(Strings {
            flat: Self::flat(list)?,
            choices: delta_planes(&choices)?,
        }))
    }

    fn len(&self) -> usize {
        self.flat.len() + self.choices.len()
    }
}

/// The best pair of columns to code as coordinates, as the column of `x` and the coded
/// pair, if that is smaller than their delta planes in `planes`.
fn fit_coords(
    names: &[&[u8]],
    op_cols: &[Vec<u8>],
    delta_vals: &[Vec<u64>],
    planes: &[Vec<u8>],
) -> Result<Option<(usize, Vec<u8>)>> {
    // A column that every name has, as a number. Its ops then line up with the names.
    let numeric = |c: usize| {
        let ops = &op_cols[c];
        ops.len() == names.len()
            && ops.first() == Some(&NUM)
            && ops[1..].iter().all(|&o| o == MATCH || o == DELTA)
    };
    let first = names.first().map_or(Vec::new(), |n| tokenize(n));
    let column = |c: usize| {
        let mut value = first[c].value;
        let values = delta_vals[c].iter().map(|&d| {
            value += unzigzag(d);
            value
        });
        values.collect::<Vec<i64>>()
    };
    // The costliest column goes in the pair, with the one after it or the one before,
    // which may never change: a number with nothing to go with it gains as well.
    let Some(top) = (0..MAX_COL)
        .filter(|&c| !delta_vals[c].is_empty() && numeric(c))
        .max_by_key(|&c| planes[c].len())
    else {
        return Ok(None);
    };
    let mut best: Option<(usize, Vec<u8>, usize)> = None;
    for cx in [Some(top), top.checked_sub(Y_OFFSET)].into_iter().flatten() {
        let cy = cx + Y_OFFSET;
        if cy >= MAX_COL || !numeric(cx) || !numeric(cy) {
            continue;
        }
        let x = Column {
            values: column(cx),
            new_row: new_rows(&op_cols[cx], &op_cols[cy]),
        };
        let y = Column {
            values: column(cy),
            new_row: Vec::new(),
        };
        let Some(pair) = coords::encode_pair(&x, &y)? else {
            continue;
        };
        // What such a stream has besides: flags, the column, and two empty planes.
        const EXTRA: usize = 4;
        let old = planes[cx].len() + planes[cy].len();
        let saving = old.saturating_sub(pair.len() + EXTRA);
        if saving > best.as_ref().map_or(0, |b| b.2) {
            best = Some((cx, pair, saving));
        }
    }
    Ok(best.map(|(cx, pair, _)| (cx, pair)))
}

/// For each `DELTA` in `x`, whether the same record has one in `y`.
fn new_rows(x: &[u8], y: &[u8]) -> Vec<bool> {
    let changed = x.iter().zip(y).filter(|&(&x, _)| x == DELTA);
    changed.map(|(_, &y)| y == DELTA).collect()
}

fn encode_names(names: &[&[u8]], compact: bool) -> Result<Vec<u8>> {
    let mut counts: Vec<u8> = Vec::new();
    let mut op_cols: Vec<Vec<u8>> = vec![Vec::new(); MAX_COL + 1];
    let mut strs: Vec<&[u8]> = Vec::new();
    let mut num_vals: Vec<u8> = Vec::new();
    // Leading-zero padding per numeric token: width minus the token's natural
    // digit count. Almost always 0 (names rarely zero-pad), so this stream is
    // near-degenerate — far cheaper than storing the full width.
    let mut pads: Vec<u8> = Vec::new();
    // Zigzag numeric deltas per column, coded later as byte planes.
    let mut delta_vals: Vec<Vec<u64>> = vec![Vec::new(); MAX_COL + 1];
    let mut prev: Vec<Tok> = Vec::new();
    let mut toks: Vec<Tok> = Vec::with_capacity(64);

    for name in names {
        tokenize_into(name, &mut toks);
        for (i, t) in toks.iter().enumerate() {
            // Ops go in a per-column bucket: the op at a given column is almost
            // always the same across records (col 3 is always DELTA, …), so each
            // column collapses to near-nothing once coded on its own.
            let col = i.min(MAX_COL);
            let p = prev.get(i);
            if p.is_some_and(|p| p.bytes == t.bytes) {
                op_cols[col].push(MATCH);
            } else if t.is_num {
                let pad = t.bytes.len() - natural_digits(t.value);
                if let Some(p) = p.filter(|p| p.is_num) {
                    op_cols[col].push(DELTA);
                    delta_vals[col].push(zigzag(t.value - p.value));
                } else {
                    op_cols[col].push(NUM);
                    write_varint(&mut num_vals, t.value as u64);
                }
                pads.push(pad as u8);
            } else {
                op_cols[col].push(STR);
                strs.push(t.bytes);
            }
        }
        write_varint(&mut counts, toks.len() as u64);
        std::mem::swap(&mut prev, &mut toks);
    }

    let mut planes = Vec::with_capacity(delta_vals.len());
    for col in &delta_vals {
        planes.push(delta_planes(col)?);
    }
    let mut strings = Strings::plain(&strs)?;
    let mut pair = None;
    let mut flags = 0;
    if compact {
        // The flags cost a byte, which each part is charged here.
        let listed = Strings::listed(&strs)?;
        if let Some(listed) = listed.filter(|l| l.len() + 1 < strings.len()) {
            strings = listed;
            flags |= WITH_LIST;
        }
        pair = fit_coords(names, &op_cols, &delta_vals, &planes)?;
    }

    let mut out = Vec::new();
    if let Some((cx, _)) = &pair {
        flags |= WITH_COORDS;
        for c in [*cx, *cx + Y_OFFSET] {
            planes[c] = delta_planes::<u64>(&[])?;
        }
    }
    if flags == 0 {
        out.push(FORMAT_VERSION);
    } else {
        out.extend_from_slice(&[COMPACT_VERSION, flags]);
        out.extend(pair.iter().map(|(cx, _)| *cx as u8));
    }
    write_varint(&mut out, names.len() as u64);
    // Flat streams first; order must match `decode`.
    push_stream(&mut out, &counts)?;
    out.extend_from_slice(&strings.flat);
    push_stream(&mut out, &num_vals)?;
    push_stream(&mut out, &pads)?;
    // Ops are RLE'd (near-periodic runs); deltas keep their raw per-column
    // coding (they carry the genuine coordinate entropy, not runs).
    push_op_rle(&mut out, &op_cols)?;
    for p in &planes {
        out.extend_from_slice(p);
    }
    out.extend_from_slice(&strings.choices);
    if let Some((_, pair)) = &pair {
        out.extend_from_slice(pair);
    }
    Ok(out)
}

/// Where a string of `len` bytes from `start` ends.
fn end_of_string(start: usize, len: u64) -> Result<usize> {
    let end = usize::try_from(len).ok().and_then(|l| start.checked_add(l));
    end.ok_or(Error::Malformed("string data underrun"))
}

/// The strings of a [`WITH_LIST`] stream, in the order the `STR` ops take them.
struct StringChoices {
    /// Where in the string data each listed string is.
    list: Vec<std::ops::Range<usize>>,
    choices: std::vec::IntoIter<u64>,
}

impl StringChoices {
    fn new(lens: &[u8], choices: Vec<u64>) -> Result<Self> {
        let mut lens = Cursor::new(lens);
        let mut list = Vec::new();
        let mut at = 0;
        while !lens.rest().is_empty() {
            if list.len() == MAX_LIST {
                return Err(Error::Malformed("too many listed strings"));
            }
            let end = end_of_string(at, lens.varint()?)?;
            list.push(at..end);
            at = end;
        }
        Ok(StringChoices {
            list,
            choices: choices.into_iter(),
        })
    }

    fn next(&mut self) -> Result<std::ops::Range<usize>> {
        let choice = self.choices.next();
        choice
            .and_then(|c| self.list.get(usize::try_from(c).ok()?).cloned())
            .ok_or(Error::Malformed("unknown listed string"))
    }
}

/// Decode a stream produced by [`encode`], [`encode_compact`] or [`encode_units`], returning
/// the read names.
pub fn decode(src: &[u8]) -> Result<Vec<Vec<u8>>> {
    match src.split_first() {
        Some((&UNITS_VERSION, rest)) => units::decode(rest, decode_names),
        _ => decode_names(src),
    }
}

/// How many names a stream produced by [`encode`], [`encode_compact`] or [`encode_units`]
/// holds, without decoding them.
///
/// The stream's own count is checked against its token counts, of which there is one a
/// name, as [`decode`] does.
pub fn count(src: &[u8]) -> Result<usize> {
    let src = match src.split_first() {
        Some((&UNITS_VERSION, rest)) => units::inner_stream(&mut Cursor::new(rest))?.1,
        _ => src,
    };
    Ok(read_head(&mut Cursor::new(src), src.len())?.n_records)
}

/// What a stream of version 1 or 2 starts with.
struct Head {
    flags: u8,
    /// The column of `x`, if two columns are coded as coordinates.
    cx: Option<usize>,
    n_records: usize,
    /// Most bytes any one stream may decode to.
    max_out: usize,
    /// A token count for each record, as varints.
    counts: Vec<u8>,
}

/// Read the [`Head`] of a stream of `len` bytes.
fn read_head(r: &mut Cursor<'_>, len: usize) -> Result<Head> {
    let flags = match r.u8()? {
        FORMAT_VERSION => 0,
        COMPACT_VERSION => r.u8()?,
        _ => return Err(Error::Malformed("unsupported version")),
    };
    if flags & !(WITH_LIST | WITH_COORDS) != 0 {
        return Err(Error::Malformed("unknown name stream flags"));
    }
    let cx = match flags & WITH_COORDS {
        0 => None,
        _ => Some(usize::from(r.u8()?)),
    };
    if cx.is_some_and(|c| c + Y_OFFSET >= MAX_COL) {
        return Err(Error::Malformed("bad coordinate column"));
    }
    let n_records = r.varint()? as usize;

    // Per-stream decode cap for the untrusted direct-decode path (see
    // [`MAX_STREAM_EXPANSION`]). Well above any legitimate single stream, but
    // finite, so a corrupt length header cannot allocate gigabytes.
    let max_out = len
        .saturating_mul(MAX_STREAM_EXPANSION)
        .max(MIN_STREAM_BOUND);

    let counts = read_stream(r, max_out)?;
    // `counts` holds exactly one token-count varint per record (>= 1 byte each),
    // so a valid `n_records` can never exceed `counts.len()`. Enforcing that here
    // turns the `col.len() + run > n_records` check in `read_op_rle` and the
    // delta-plane sizing into tight bounds: without it a corrupt `n_records` lets
    // a crafted run drive a multi-gigabyte zero-fill that still fits in memory
    // (so `try_reserve` never trips) and stalls decode for minutes.
    if n_records > counts.len() {
        return Err(Error::Malformed("record count exceeds token stream"));
    }
    Ok(Head {
        flags,
        cx,
        n_records,
        max_out,
        counts,
    })
}

/// Decode a stream of version 1 or 2.
fn decode_names(src: &[u8]) -> Result<Vec<Vec<u8>>> {
    decode_names_within(src, MIN_TEXT_BOUND)
}

/// [`decode_names`], with `min_text` for [`MIN_TEXT_BOUND`].
fn decode_names_within(src: &[u8], min_text: usize) -> Result<Vec<Vec<u8>>> {
    let mut r = Cursor::new(src);
    let Head {
        flags,
        cx,
        n_records,
        max_out,
        counts,
    } = read_head(&mut r, src.len())?;
    let str_lens = read_stream(&mut r, max_out)?;
    let str_data = read_stream(&mut r, max_out)?;
    let num_vals = read_stream(&mut r, max_out)?;
    let pads = read_stream(&mut r, max_out)?;
    let mut n_tokens = 0usize;
    let mut each = Cursor::new(&counts);
    for _ in 0..n_records {
        n_tokens = n_tokens.saturating_add(each.varint()? as usize);
    }
    let op_data = read_op_rle(&mut r, n_records, n_tokens, max_out)?;
    // Each column holds one delta per DELTA op in it; that count sizes the byte
    // planes, so it need not be stored.
    let mut n_delta: Vec<usize> = op_data
        .iter()
        .map(|col| col.iter().filter(|&&o| o == DELTA).count())
        .collect();
    let mut n_y = 0;
    if let Some(cx) = cx {
        n_y = std::mem::take(&mut n_delta[cx + Y_OFFSET]);
        n_delta[cx] = 0;
    }
    let delta_vals = read_delta_planes(&mut r, &n_delta)?;
    let mut choices = if flags & WITH_LIST != 0 {
        let n = op_data.iter().flatten().filter(|&&o| o == STR).count();
        let chosen = read_delta_planes(&mut r, &[n])?.swap_remove(0);
        Some(StringChoices::new(&str_lens, chosen)?)
    } else {
        None
    };
    let mut pair = [(usize::MAX, Vec::new()), (usize::MAX, Vec::new())];
    if let Some(cx) = cx {
        let cy = cx + Y_OFFSET;
        if op_data[cx].len() != n_records || op_data[cy].len() != n_records {
            return Err(Error::Malformed("coordinate column with gaps"));
        }
        let new_row = new_rows(&op_data[cx], &op_data[cy]);
        let (x, y) = coords::decode_pair(&mut r, &new_row, n_y)?;
        pair = [(cx, x), (cy, y)];
    }

    let mut op_cursors: Vec<Cursor> = op_data.iter().map(|v| Cursor::new(v)).collect();
    let mut delta_pos = vec![0usize; MAX_COL + 1];
    let mut c_counts = Cursor::new(&counts);
    let mut c_str_lens = Cursor::new(&str_lens);
    let mut c_num = Cursor::new(&num_vals);
    let (mut str_pos, mut pad_pos) = (0usize, 0usize);
    let next_pad = |pad_pos: &mut usize| -> Result<usize> {
        let p = *pads.get(*pad_pos).ok_or(Error::Malformed("pad underrun"))?;
        *pad_pos += 1;
        Ok(p as usize)
    };

    let mut names = Vec::with_capacity(n_records.min(1 << 20));
    let mut prev = DecName::default();
    let mut cur = DecName::default();
    let mut text_left = n_records
        .saturating_mul(TEXT_PER_NAME)
        .saturating_add(min_text.max(max_out));

    for _ in 0..n_records {
        let n_toks = c_counts.varint()? as usize;
        cur.clear();
        for i in 0..n_toks {
            let col = i.min(MAX_COL);
            let op = op_cursors[col].u8()?;
            match op {
                MATCH => {
                    let (t, bytes) = prev
                        .token(i)
                        .ok_or(Error::Malformed("MATCH without prior token"))?;
                    cur.bytes.extend_from_slice(bytes);
                    cur.end_token(t.num);
                }
                STR => {
                    let range = match &mut choices {
                        Some(c) => c.next()?,
                        None => {
                            let start = str_pos;
                            str_pos = end_of_string(start, c_str_lens.varint()?)?;
                            start..str_pos
                        }
                    };
                    let bytes = str_data
                        .get(range)
                        .ok_or(Error::Malformed("string data underrun"))?;
                    cur.bytes.extend_from_slice(bytes);
                    cur.end_token(None);
                }
                NUM => {
                    let value = c_num.varint()? as i64;
                    let width = natural_digits(value) + next_pad(&mut pad_pos)?;
                    cur.push_num(value, width);
                }
                DELTA if col == pair[0].0 || col == pair[1].0 => {
                    let values = &pair[usize::from(col != pair[0].0)].1;
                    let value = *values
                        .get(delta_pos[col])
                        .ok_or(Error::Malformed("coordinate underrun"))?;
                    delta_pos[col] += 1;
                    let width = natural_digits(value) + next_pad(&mut pad_pos)?;
                    cur.push_num(value, width);
                }
                DELTA => {
                    let z = *delta_vals[col]
                        .get(delta_pos[col])
                        .ok_or(Error::Malformed("delta underrun"))?;
                    delta_pos[col] += 1;
                    let d = unzigzag(z);
                    let p = prev
                        .toks
                        .get(i)
                        .and_then(|t| t.num)
                        .ok_or(Error::Malformed("DELTA without numeric prior"))?;
                    let value = p
                        .checked_add(d)
                        .ok_or(Error::Malformed("DELTA out of range"))?;
                    let width = natural_digits(value) + next_pad(&mut pad_pos)?;
                    cur.push_num(value, width);
                }
                _ => return Err(Error::Malformed("unknown op")),
            }
            if cur.bytes.len() > text_left {
                return Err(Error::Malformed("names longer than their stream can hold"));
            }
        }
        text_left -= cur.bytes.len();
        names.push(cur.bytes.clone());
        std::mem::swap(&mut prev, &mut cur);
    }
    Ok(names)
}

/// Split a name into maximal digit / non-digit runs. Tokens borrow slices of
/// `name`, so the common encode path allocates nothing per token.
fn tokenize(name: &[u8]) -> Vec<Tok<'_>> {
    let mut toks = Vec::with_capacity(32);
    tokenize_into(name, &mut toks);
    toks
}

fn tokenize_into<'a>(name: &'a [u8], toks: &mut Vec<Tok<'a>>) {
    toks.clear();
    let mut i = 0;
    while i < name.len() {
        let is_digit = name[i].is_ascii_digit();
        let start = i;
        while i < name.len() && name[i].is_ascii_digit() == is_digit {
            i += 1;
        }
        let bytes = &name[start..i];
        // Only treat as numeric (for delta) if it fits i64.
        let is_num = is_digit && bytes.len() <= MAX_NUM_DIGITS;
        let value = if is_num {
            std::str::from_utf8(bytes)
                .ok()
                .and_then(|s| s.parse::<i64>().ok())
                .unwrap_or(0)
        } else {
            0
        };
        toks.push(Tok {
            is_num,
            bytes,
            value,
        });
    }
}

/// Shared byte cursor specialized to this crate's [`Error`].
type Cursor<'a> = fqxv_bytes::Reader<'a, Error>;

impl ReaderError for Error {
    fn truncated() -> Self {
        Error::Malformed("truncated")
    }
    fn bad_varint() -> Self {
        Error::Malformed("varint too long")
    }
    fn oversized() -> Self {
        Error::Malformed("length count too large to allocate")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn roundtrip(names: &[&[u8]]) {
        let enc = encode(names).expect("encode");
        let out = decode(&enc).expect("decode");
        let expect: Vec<Vec<u8>> = names.iter().map(|n| n.to_vec()).collect();
        assert_eq!(out, expect, "name round-trip mismatch");
    }

    #[test]
    fn roundtrip_empty() {
        roundtrip(&[]);
    }

    /// A corrupt stream must not be able to drive decode into a huge zero-fill.
    ///
    /// Hand-build a well-formed stream whose op-RLE claims a ~1 GiB run while the
    /// header inflates `n_records` so the `col.len() + run > n_records` check
    /// would pass. The record-count bound in `decode` must reject it up front
    /// rather than `resize`-ing gigabytes (which fits in memory, so `try_reserve`
    /// would not catch it).
    #[test]
    fn corrupt_run_length_cannot_drive_huge_allocation() {
        let mut out = Vec::new();
        out.push(FORMAT_VERSION);
        write_varint(&mut out, u64::MAX / 2); // inflated n_records

        // Flat streams the decoder reads before the op RLE. `counts` is short —
        // that is what now bounds `n_records`; the rest are empty.
        let mut counts = Vec::new();
        write_varint(&mut counts, 1); // record 0 has one token
        push_stream(&mut out, &counts).unwrap();
        push_stream(&mut out, &[]).unwrap(); // str_lens
        push_stream(&mut out, &[]).unwrap(); // str_data
        push_stream(&mut out, &[]).unwrap(); // num_vals
        push_stream(&mut out, &[]).unwrap(); // pads

        // Op RLE: column 0 has one run of ~1 GiB; the other columns are empty.
        let mut op_counts = Vec::new();
        for c in 0..=MAX_COL {
            write_varint(&mut op_counts, u64::from(c == 0));
        }
        let syms = vec![MATCH];
        let mut op_lens = Vec::new();
        write_varint(&mut op_lens, 1 << 30);
        push_stream(&mut out, &op_counts).unwrap();
        push_stream(&mut out, &syms).unwrap();
        push_stream(&mut out, &op_lens).unwrap();

        // Must fail at the record-count bound, before the op RLE resizes: any
        // other `Malformed` means decode walked into the huge run first.
        let err = decode(&out).expect_err("inflated n_records must be rejected");
        assert!(
            matches!(err, Error::Malformed("record count exceeds token stream")),
            "expected the record-count guard to fire, got {err:?}"
        );
    }

    /// A detected template must regenerate the names in ORIGINAL order exactly.
    fn assert_template_regenerates(names: &[&[u8]]) -> NameTemplate {
        let t = detect_template(names).expect("expected a regenerable template");
        // Round-trips through serialization.
        let t2 = NameTemplate::from_bytes(&t.to_bytes()).expect("template deser");
        assert_eq!(t, t2, "template serialization round-trip");
        for (i, name) in names.iter().enumerate() {
            assert_eq!(t.regenerate(i), *name, "regenerate[{i}] mismatch");
        }
        t
    }

    #[test]
    fn detect_sra_counter_names() {
        // The common SRA pattern: prefix + counter, repeated, + constant suffix.
        let names: Vec<Vec<u8>> = (1..=2000)
            .map(|i| format!("@DRR174812.{i} {i} length=150").into_bytes())
            .collect();
        let refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
        let t = assert_template_regenerates(&refs);
        // Renumbering (regenerate at a different position) stays well-formed.
        assert_eq!(t.regenerate(0), b"@DRR174812.1 1 length=150");
        assert!(t.to_bytes().len() < 64, "template must be tiny");
    }

    #[test]
    fn renumber_template_is_a_bare_counter() {
        // The synthetic renumber template: position j -> "j+1", and it survives a
        // storage round-trip (it is written to / read from the container header).
        let t = NameTemplate::renumber();
        assert_eq!(t.regenerate(0), b"1");
        assert_eq!(t.regenerate(41), b"42");
        let rt = NameTemplate::from_bytes(&t.to_bytes()).unwrap();
        assert_eq!(rt, t);
        assert!(t.to_bytes().len() < 16, "renumber template must be tiny");
    }

    #[test]
    fn detect_zero_padded_counter() {
        let names: Vec<Vec<u8>> = (0..1500)
            .map(|i| format!("read{:06}", i).into_bytes())
            .collect();
        let refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
        assert_template_regenerates(&refs);
    }

    #[test]
    fn reject_illumina_tile_coordinates() {
        // x/y coordinates are not a per-read counter — not regenerable.
        let names: &[&[u8]] = &[
            b"INST:1:FC:1:1101:1000:2000",
            b"INST:1:FC:1:1101:1005:2050",
            b"INST:1:FC:1:1101:1010:2100",
        ];
        assert!(detect_template(names).is_none());
    }

    #[test]
    fn reject_non_counter_number() {
        // A number that isn't first+index (jumps) is not regenerable.
        let names: &[&[u8]] = &[b"r.1", b"r.2", b"r.9"];
        assert!(detect_template(names).is_none());
    }

    #[test]
    fn roundtrip_illumina_incrementing() {
        roundtrip(&[
            b"INST:1:FC:1:1101:1000:2000",
            b"INST:1:FC:1:1101:1005:2050",
            b"INST:1:FC:1:1101:1010:2100",
        ]);
    }

    #[test]
    fn roundtrip_leading_zeros_and_punct() {
        roundtrip(&[
            b"SRR453566.1 HWI-ST167:4:1101:0042:1986 length=101",
            b"SRR453566.2 HWI-ST167:4:1101:0043:1990 length=101",
        ]);
    }

    #[test]
    fn roundtrip_leading_zero_widths() {
        // Zero-padded numerics of differing widths must survive exactly, since
        // width is derived from value + stored padding.
        roundtrip(&[
            b"X:007:0000:5",
            b"X:008:0001:5",
            b"X:009:0002:5",
            b"X:010:1000:5",
        ]);
    }

    #[test]
    fn roundtrip_varying_structure() {
        roundtrip(&[b"a", b"bb99", b"", b"12", b"x1y2z3"]);
    }

    #[test]
    fn incrementing_names_compress_well() {
        // Enough names that the per-stream rANS table overhead amortizes.
        let names: Vec<Vec<u8>> = (0..20000)
            .map(|i| format!("INST:1:FC:1:1101:{}:{}", 1000 + i, 2000 + i * 2).into_bytes())
            .collect();
        let refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
        let enc = encode(&refs).expect("encode");
        let raw: usize = names.iter().map(|n| n.len() + 1).sum();
        assert!(
            enc.len() < raw / 10,
            "expected >10x on incrementing names, got {raw} -> {}",
            enc.len()
        );
        assert_eq!(decode(&enc).unwrap(), names);
    }

    proptest::proptest! {
        #[test]
        fn roundtrip_arbitrary(
            names in proptest::collection::vec(
                proptest::collection::vec(
                    proptest::sample::select(b"AB:._-0129 ".to_vec()), 0..40),
                0..60)
        ) {
            let refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
            let enc = encode(&refs).expect("encode");
            let out = decode(&enc).expect("decode");
            proptest::prop_assert_eq!(out, names);
        }
    }

    /// Apply byte substitutions, an optional 0xFF window (to drive a length/count
    /// field high), and an optional truncation to `data`.
    fn corrupt(
        mut data: Vec<u8>,
        subs: &[(usize, u8)],
        wipe: Option<(usize, usize)>,
        trunc: Option<usize>,
    ) -> Vec<u8> {
        for &(pos, val) in subs {
            if !data.is_empty() {
                let i = pos % data.len();
                data[i] = val;
            }
        }
        if let (Some((pos, w)), false) = (wipe, data.is_empty()) {
            let i = pos % data.len();
            for b in data.iter_mut().skip(i).take(w) {
                *b = 0xFF;
            }
        }
        if let Some(t) = trunc
            && !data.is_empty()
        {
            data.truncate(t % data.len());
        }
        data
    }

    proptest::proptest! {
        /// Encode valid names, corrupt the stream, then decode: a mutated name
        /// stream must never panic or abort — only return Ok/Err.
        #[test]
        fn decode_survives_mutation(
            names in proptest::collection::vec(
                proptest::collection::vec(proptest::sample::select(b"AB:._-0129 ".to_vec()), 0..40),
                0..60),
            subs in proptest::collection::vec((proptest::num::usize::ANY, proptest::num::u8::ANY), 0..12),
            wipe in proptest::option::of((proptest::num::usize::ANY, 1usize..9)),
            trunc in proptest::option::of(proptest::num::usize::ANY),
        ) {
            let refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
            let enc = encode(&refs).expect("encode");
            let _ = decode(&corrupt(enc, &subs, wipe, trunc));
        }
    }

    // --- hardening: corrupt-input allocation guards ---

    /// A stream of version 1 whose names have one token each, all in column 0: `ops` and
    /// the streams those take from.
    fn one_column(ops: &[u8], strings: &[u8], nums: &[u64], deltas: &[u64]) -> Vec<u8> {
        let varints = |values: &[u64]| {
            let mut out = Vec::new();
            for &v in values {
                write_varint(&mut out, v);
            }
            out
        };
        let mut out = vec![FORMAT_VERSION];
        write_varint(&mut out, ops.len() as u64);
        let str_lens = match strings {
            [] => Vec::new(),
            s => varints(&[s.len() as u64]),
        };
        let mut runs = vec![0; MAX_COL + 1];
        runs[0] = ops.len() as u64;
        let pads = vec![0; nums.len() + deltas.len()];
        for s in [
            &vec![1; ops.len()],
            &str_lens,
            &strings.to_vec(),
            &varints(nums),
            &pads,
            &varints(&runs),
            &ops.to_vec(),
            &vec![1; ops.len()],
        ] {
            push_stream(&mut out, s).unwrap();
        }
        let width = if deltas.is_empty() { 0 } else { 8 };
        write_varint(&mut out, width as u64);
        for byte in 0..width {
            let plane: Vec<u8> = deltas.iter().map(|d| d.to_le_bytes()[byte]).collect();
            push_stream(&mut out, &plane).unwrap();
        }
        out.extend_from_slice(&[0; MAX_COL]); // no deltas in the other columns
        out
    }

    #[test]
    fn a_delta_that_overflows_is_refused() {
        let zigzag = |v: i64| ((v << 1) ^ (v >> 63)) as u64;
        let last = i64::MAX as u64;
        let ok = one_column(&[NUM, DELTA], b"", &[last - 1], &[zigzag(1)]);
        let max = i64::MAX.to_string().into_bytes();
        assert_eq!(decode(&ok).unwrap()[1], max);
        let bad = one_column(&[NUM, DELTA], b"", &[last], &[zigzag(1)]);
        assert!(matches!(
            decode(&bad),
            Err(Error::Malformed("DELTA out of range"))
        ));
    }

    #[test]
    fn a_long_name_repeated_many_times_is_refused() {
        let names = |n: usize| {
            let mut ops = vec![MATCH; n];
            ops[0] = STR;
            one_column(&ops, &vec![b'x'; 1_000_000], &[], &[])
        };
        assert_eq!(decode_names_within(&names(10), 0).unwrap().len(), 10);
        // 10 GB of names from a few kilobytes.
        let src = names(10_000);
        assert!(src.len() < 8000, "{}", src.len());
        assert!(matches!(
            decode_names_within(&src, 0),
            Err(Error::Malformed("names longer than their stream can hold"))
        ));
    }

    #[test]
    fn from_bytes_rejects_huge_counter_pad() {
        // A template counter with an absurd zero-pad width would drive an
        // unbounded fill in `regenerate`; deserialization must reject it.
        let t = NameTemplate {
            columns: vec![TemplateColumn::Counter {
                start: 1,
                pad: 1 << 40,
            }],
        };
        assert!(NameTemplate::from_bytes(&t.to_bytes()).is_err());
    }

    #[test]
    fn read_op_rle_rejects_huge_run_without_aborting() {
        // One run of an enormous length in column 0. With an equally corrupt
        // `n_records` the length guard passes, so the fallible reserve is what
        // must reject it — pre-hardening this was an infallible resize that
        // aborted the process.
        let mut counts = Vec::new();
        write_varint(&mut counts, 1); // column 0: one run
        for _ in 0..MAX_COL {
            write_varint(&mut counts, 0); // columns 1..=MAX_COL: no runs
        }
        let mut lens = Vec::new();
        write_varint(&mut lens, 1u64 << 63); // run length past isize::MAX
        let mut data = Vec::new();
        push_stream(&mut data, &counts).unwrap();
        push_stream(&mut data, &[0u8]).unwrap(); // syms: one op byte
        push_stream(&mut data, &lens).unwrap();
        let mut r = Cursor::new(&data);
        let err = read_op_rle(&mut r, usize::MAX, usize::MAX, usize::MAX).unwrap_err();
        assert!(matches!(err, Error::Malformed(_)), "got {err:?}");
    }

    #[test]
    fn take_rejects_overflowing_length_without_panicking() {
        // A stream whose length varint overflows `pos + n` must error, not panic
        // (debug) or wrap (release). Found by the cargo-fuzz `tokenizer` target.
        let src = [
            0x01, 0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x37,
        ];
        assert!(decode(&src).is_err());
    }

    #[test]
    fn read_delta_planes_rejects_huge_count_without_aborting() {
        // A per-column value count taken from the untrusted `n_records` must size
        // its plane buffer fallibly rather than aborting.
        let mut data = Vec::new();
        write_varint(&mut data, 1); // width = 1 (non-zero)
        let mut r = Cursor::new(&data);
        let n_delta = [1usize << 61]; // (1<<61)*8 bytes overflows isize
        let err = read_delta_planes(&mut r, &n_delta).unwrap_err();
        assert!(matches!(err, Error::Malformed(_)), "got {err:?}");
    }

    #[test]
    fn read_op_rle_caps_aggregate_across_columns() {
        // #142 F3: each column is bounded by `n_records`, but the 65 columns
        // TOGETHER were not — 65 * n_records could allocate ~65x past the
        // per-stream cap (and then size the delta planes). Two columns, each a
        // single run of exactly `n_records` (so the per-column guard passes),
        // must trip the aggregate `max_out` cap on the second.
        let max_out = 100usize;
        let mut counts = Vec::new();
        write_varint(&mut counts, 1); // column 0: one run
        write_varint(&mut counts, 1); // column 1: one run
        for _ in 2..=MAX_COL {
            write_varint(&mut counts, 0); // remaining columns: empty
        }
        let mut lens = Vec::new();
        write_varint(&mut lens, max_out as u64); // col 0: fills to the cap
        write_varint(&mut lens, max_out as u64); // col 1: pushes the total past it
        let mut data = Vec::new();
        push_stream(&mut data, &counts).unwrap();
        push_stream(&mut data, &[0u8, 0u8]).unwrap(); // syms: two ops
        push_stream(&mut data, &lens).unwrap();
        let mut r = Cursor::new(&data);
        // n_records == max_out, so neither run trips the per-column guard; only
        // the aggregate cap can reject this.
        let err = read_op_rle(&mut r, max_out, max_out, max_out).unwrap_err();
        assert!(
            matches!(err, Error::Malformed("op columns exceed the stream bound")),
            "expected the aggregate cap, got {err:?}"
        );
    }

    proptest::proptest! {
        /// Arbitrary bytes fed straight to `decode` must never panic or abort —
        /// only return Ok/Err. Unlike `decode_survives_mutation` (which perturbs
        /// VALID encodings), this feeds pure garbage, which reaches header/length
        /// paths a mutation of a valid stream rarely does. Guards htscodecs-style
        /// crashes on adversarial name streams.
        #[test]
        fn decode_never_aborts_on_garbage(bytes in proptest::collection::vec(0u8..=255, 0..256)) {
            let _ = decode(&bytes);
        }
    }

    /// Names containing bytes >= 0x80 must round-trip byte-exactly. Guards
    /// htscodecs #105, a signed-char crash on the input `[0x80, 0x0a]`: the
    /// existing arbitrary-name generators only sample bytes < 0x80, so the
    /// high-bit path is otherwise untested.
    #[test]
    fn roundtrip_high_bit_name_bytes() {
        roundtrip(&[
            &[0x80u8, 0x0a],                   // the htscodecs #105 crasher
            &[0xffu8],                         // all bits set
            b"read\x80\xa5\xffname",           // high-bit bytes among ASCII
            &[0x00u8, 0x80, 0x7f, 0xff, 0x0a], // mix of low, boundary, and high
            b"plain",                          // an ordinary name alongside them
        ]);
    }

    /// Every token past the last column shares it, so it holds several ops per name.
    /// Decoding used to refuse that, which lost the names of a block whose names average
    /// more than 64 tokens.
    #[test]
    fn names_of_many_tokens_round_trip() {
        for tokens in [62, 63, 64, 65, 66, 200] {
            let names: Vec<_> = (0..50)
                .map(|i| {
                    let token = |t: usize| match t % 2 {
                        0 => ["a", "bc"][(i + t) % 3 / 2].to_string(),
                        _ => (i * t % 13).to_string(),
                    };
                    (0..tokens).map(token).collect::<String>().into_bytes()
                })
                .collect();
            let refs: Vec<_> = names.iter().map(Vec::as_slice).collect();
            roundtrip(&refs);
            compact_sizes(&names);
        }
    }

    /// Token-count boundary at `MAX_COL`. Guards the htscodecs 1.5.2 overflow when
    /// writing the token past the column cap. A name of single-character
    /// alternating letter/digit runs tokenizes to one column per character (each
    /// character flips digit/non-digit, so no runs merge), letting us hit exactly
    /// `MAX_COL`, `MAX_COL + 1`, and one past. Encode must not panic/overflow at
    /// the boundary, and each name must recover byte-exactly.
    #[test]
    fn roundtrip_at_max_col_boundary() {
        // `n` alternating single-char tokens: "a1a1a1…".
        let name_of = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|i| if i % 2 == 0 { b'a' } else { b'1' })
                .collect()
        };
        // Sanity: the construction really yields `n` tokens (columns).
        assert_eq!(tokenize(&name_of(MAX_COL)).len(), MAX_COL);
        assert_eq!(tokenize(&name_of(MAX_COL + 1)).len(), MAX_COL + 1);

        for &n in &[MAX_COL - 1, MAX_COL, MAX_COL + 1] {
            let name = name_of(n);
            roundtrip(&[name.as_slice()]);
        }
    }

    /// Names of reads from a flowcell whose wells are `pitch` tenths apart, in rows.
    /// `noise` maps a value to one that need not lie on the grid.
    fn flowcell(
        n: usize,
        pitch: i64,
        mates: usize,
        noise: impl Fn(usize, i64) -> i64,
    ) -> Vec<Vec<u8>> {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut below = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 20) % n
        };
        let (mut x, mut y) = (0i64, 0i64);
        let mut names = Vec::new();
        for i in 0..n {
            x += 1 + (below(20) * below(3) / 2) as i64;
            if x > 3000 {
                (x, y) = (below(9) as i64, y + 1);
            }
            let at = |v: i64, k: usize| noise(k, 1000 + (v * pitch + 5) / 10);
            let index = if below(40) == 0 {
                "ACGTACTT"
            } else {
                "ACGTACGT"
            };
            for m in 1..=mates {
                let (x, y) = (at(x, 2 * i), at(y, 2 * i + 1));
                names.push(format!("A7:46:HV3:2:1101:{x}:{y} {m}:N:0:{index}").into_bytes());
            }
        }
        names
    }

    fn refs(names: &[Vec<u8>]) -> Vec<&[u8]> {
        names.iter().map(Vec::as_slice).collect()
    }

    /// Round-trip through the compact form, which must not be larger than the other.
    /// Returns both sizes.
    fn compact_sizes(names: &[Vec<u8>]) -> (usize, usize) {
        let old = encode(&refs(names)).unwrap();
        let new = encode_compact(&refs(names)).unwrap();
        assert!(!is_compact(&old));
        assert!(new.len() <= old.len(), "{} > {}", new.len(), old.len());
        assert_eq!(is_compact(&new), new != old);
        assert_eq!(decode(&new).unwrap(), names);
        (old.len(), new.len())
    }

    #[test]
    fn coordinates_on_a_grid_take_fewer_bytes() {
        for mates in [1, 2] {
            let names = flowcell(40_000, 90, mates, |_, v| v);
            let (old, new) = compact_sizes(&names);
            assert!(new * 20 < old * 17, "{old} -> {new}");
            // The grid's steps vary by one once rounded, which it takes care of too.
            let rounded = compact_sizes(&flowcell(40_000, 94, mates, |_, v| v)).1;
            assert!(rounded * 20 < new * 21, "{new} -> {rounded}");
        }
    }

    #[test]
    fn coordinates_off_the_grid_round_trip() {
        // A few strays, some far outside; all of them; and past what is coded as a pair.
        let grid = flowcell(5_000, 90, 1, |i, v| if i % 97 == 0 { v + 3 } else { v });
        assert!(is_compact(&encode_compact(&refs(&grid)).unwrap()));
        compact_sizes(&grid);
        compact_sizes(&flowcell(
            5_000,
            90,
            1,
            |i, v| if i == 77 { 3_999_999 } else { v },
        ));
        compact_sizes(&flowcell(5_000, 90, 1, |i, v| v + (i * i % 11) as i64));
        for far in [1 << 40, (1 << 40) + 1000, 999_999_999_999_999_999] {
            compact_sizes(&flowcell(
                5_000,
                90,
                1,
                |i, v| if i == 77 { far } else { v },
            ));
        }
        // Too many digits to be a number at all.
        let mut names = grid;
        names[9] = b"A7:46:HV3:2:1101:9999999999999999999999:1000 1:N:0:ACGTACGT".to_vec();
        compact_sizes(&names);
    }

    #[test]
    fn coordinates_in_any_order_round_trip() {
        let sorted = flowcell(20_000, 90, 1, |_, v| v);
        let shuffled: Vec<_> = (0..20_000)
            .map(|i| sorted[i * 7919 % 20_000].clone())
            .collect();
        let (old, new) = compact_sizes(&shuffled);
        assert!(new * 10 < old * 9, "{old} -> {new}");
        compact_sizes(&sorted.iter().rev().cloned().collect::<Vec<_>>());
    }

    #[test]
    fn zero_padded_coordinates_round_trip() {
        let pad = |i: usize| {
            let (x, y) = (i * 37 % 1000 * 9, i / 1000 * 16);
            // The same value at another width is a change of zero.
            let width = if i.is_multiple_of(101) { 7 } else { 5 };
            format!("FC:1:{x:0width$}:{y:05}#0").into_bytes()
        };
        let names: Vec<_> = (0..8_000).map(pad).collect();
        compact_sizes(&names);
        let same: Vec<_> = (0..600)
            .map(|i| format!("FC:1:{:0w$}:{:0w$}#0", 7, 8, w = 1 + i % 5).into_bytes())
            .collect();
        compact_sizes(&same);
    }

    #[test]
    fn a_number_alone_is_coded_as_a_pair_with_its_neighbour() {
        // As on BGI/MGI flowcells: a field of view that rarely changes, and a number that
        // runs on, before or after the mate.
        let mut at = 0;
        let mut names = Vec::new();
        for i in 0..20_000 {
            at += 1 + (i * i % 1009) * (i % 5);
            for mate in 1..=2 {
                names.push(format!("V35L3C001R{at:010}/{mate}").into_bytes());
            }
        }
        let (old, new) = compact_sizes(&names);
        assert!(new < old, "{old} -> {new}");
        let single: Vec<_> = names.into_iter().step_by(2).collect();
        let (old, new) = compact_sizes(&single);
        assert!(new < old, "{old} -> {new}");
    }

    #[test]
    fn blocks_with_other_names_in_them_round_trip() {
        let mut names = flowcell(3_000, 90, 1, |_, v| v);
        names[1500] = b"spliced in".to_vec();
        compact_sizes(&names);
        names.insert(0, Vec::new());
        compact_sizes(&names);
    }

    #[test]
    fn recurring_strings_are_stored_once() {
        let index = |i: usize| ["ACGTACGTAC", "GGTTCCAAGG", "TTTTACACAC"][i * i % 7 % 3];
        let names: Vec<_> = (0..4_000)
            .map(|i| format!("read:{}", index(i)).into_bytes())
            .collect();
        let (old, new) = compact_sizes(&names);
        assert!(new * 2 < old, "{old} -> {new}");
        // All of them distinct, and more than are listed.
        let names: Vec<_> = (0..MAX_LIST + 10)
            .map(|i| {
                let c = |s: usize| char::from(b'A' + (i >> s & 15) as u8);
                format!("{}{}{}{}{}", c(0), c(4), c(8), c(12), c(16)).into_bytes()
            })
            .collect();
        compact_sizes(&names);
    }

    #[test]
    fn a_tiny_stream_cannot_ask_for_many_coordinates() {
        // The ops of a million reads whose coordinates always change take a few bytes.
        let n = 1 << 20;
        let ops = |first: u8, rest: u8| {
            let mut col = vec![rest; n];
            col[0] = first;
            col
        };
        let mut out = vec![COMPACT_VERSION, WITH_COORDS, 0];
        write_varint(&mut out, n as u64);
        push_stream(&mut out, &vec![3u8; n]).unwrap();
        let mut colon = Vec::new();
        write_varint(&mut colon, 1);
        push_stream(&mut out, &colon).unwrap();
        push_stream(&mut out, b":").unwrap();
        push_stream(&mut out, &[1, 1]).unwrap(); // num_vals
        push_stream(&mut out, &vec![0u8; 2 * n]).unwrap(); // pads
        let mut cols = vec![Vec::new(); MAX_COL + 1];
        cols[0] = ops(NUM, DELTA);
        cols[1] = ops(STR, MATCH);
        cols[2] = ops(NUM, DELTA);
        push_op_rle(&mut out, &cols).unwrap();
        out.extend(std::iter::repeat_n(0, MAX_COL + 1)); // no planes
        // Two offset maps, one value each, and empty streams.
        out.extend_from_slice(&[0, 1, 1, 1, 0, 0, 1, 1, 1, 0]);
        let err = decode(&out).expect_err("must be refused");
        assert!(
            matches!(
                err,
                Error::Malformed("more coordinates than the stream can hold")
            ),
            "{err:?}"
        );
    }

    #[test]
    fn unknown_flags_and_columns_are_refused() {
        let enc = encode_compact(&refs(&flowcell(9_000, 90, 1, |_, v| v))).unwrap();
        assert_eq!(enc[..2], [COMPACT_VERSION, WITH_LIST | WITH_COORDS]);
        for (at, bad) in [(0, 3), (0, 4), (1, 7), (2, MAX_COL as u8), (2, 255), (2, 0)] {
            let mut enc = enc.clone();
            enc[at] = bad;
            assert!(decode(&enc).is_err(), "byte {at} = {bad}");
        }
        for end in (0..enc.len()).step_by(13) {
            assert!(decode(&enc[..end]).is_err(), "cut to {end}");
        }
    }

    /// Names with a coordinate pair of any shape: sorted or not, on a grid or off it,
    /// padded, huge, and now and then not a number.
    fn arb_coordinates() -> impl proptest::strategy::Strategy<Value = Vec<Vec<u8>>> {
        use proptest::prelude::*;
        let value = prop_oneof![
            8 => (0u64..400).prop_map(|k| (1000 + k * 9 + k / 10).to_string()),
            2 => (0u64..30_000).prop_map(|v| v.to_string()),
            1 => (0u64..3000, 1usize..9).prop_map(|(v, w)| format!("{v:0w$}")),
            1 => any::<u64>().prop_map(|v| v.to_string()),
        ];
        let odd = proptest::sample::select(vec!["", "x", "1:2:3", "7:", ":::", "0:0:0:0:0"]);
        let name = prop_oneof![
            60 => (value.clone(), value, 0..3).prop_map(|(x, y, i)| format!("F:1:{x}:{y} {}", ["AC", "GT", "N"][i as usize])),
            1 => odd.prop_map(str::to_string),
        ];
        proptest::collection::vec((name, 1usize..3), 0..400).prop_map(|v| {
            let repeated = v
                .into_iter()
                .flat_map(|(n, k)| std::iter::repeat_n(n.into_bytes(), k));
            repeated.collect()
        })
    }

    proptest::proptest! {
        #[test]
        fn compact_roundtrip_arbitrary(
            names in proptest::collection::vec(
                proptest::collection::vec(
                    proptest::sample::select(b"AB:._-0129 ".to_vec()), 0..40),
                0..60)
        ) {
            compact_sizes(&names);
        }

        #[test]
        fn compact_roundtrip_coordinates(names in arb_coordinates()) {
            compact_sizes(&names);
        }

        #[test]
        fn compact_decode_survives_mutation(
            n in 200usize..1500,
            pitch in 10i64..200,
            subs in proptest::collection::vec((proptest::num::usize::ANY, proptest::num::u8::ANY), 0..6),
            wipe in proptest::option::of((proptest::num::usize::ANY, 1usize..9)),
            trunc in proptest::option::of(proptest::num::usize::ANY),
        ) {
            let enc = encode_compact(&refs(&flowcell(n, pitch, 1, |_, v| v))).unwrap();
            let _ = decode(&corrupt(enc, &subs, wipe, trunc));
        }

        #[test]
        fn compact_decode_never_aborts_on_garbage(
            flags in 0u8..4,
            bytes in proptest::collection::vec(0u8..=255, 0..256),
        ) {
            let _ = decode(&[&[COMPACT_VERSION, flags][..], &bytes].concat());
        }
    }
}
