//! Flowcell coordinates: two numeric columns of a name coded as one pair.
//!
//! On a patterned flowcell the wells sit on a grid, so a coordinate takes only a few
//! thousand of the values in its range, spaced by the grid's pitch once rounded (9
//! or 10 apart in `x` on a NovaSeq 6000). Coding the difference to the previous read
//! in those units, instead of in the units of the name, drops everything the grid
//! already determines. The grid is not assumed: each block stores the sorted list of
//! the values that occur ([`Map::List`]), and a value is coded as its position in the
//! list. Any value at all can be in it, so there is no escape for coordinates that lie
//! off the grid. On a flowcell without one the values are coded from their
//! minimum ([`Map::Offset`]).
//!
//! Reads come off such a flowcell row by row, `y` being the row and `x` increasing
//! along it. A new row therefore restarts `x` from the left edge, which is what the
//! [`Pred::Row`] predictor does; whether a row is new is known from the ops of the `y`
//! column. Files in another order use one of the other predictors. The encoder
//! picks by coding the head of the block with each.
//!
//! A residual goes through the 64-bit range coder of [`fqxv_range::wide`] as a
//! magnitude and a sign, with adaptive binary models chosen by the size of recent
//! residuals. Encoder and decoder work in integers only.

use fqxv_bytes::write_varint;
use fqxv_range::wide::{Decoder, Encoder};

use crate::{Cursor, Error, MAX_NUM_DIGITS, Result, push_stream, read_stream};

/// The `y` column's distance from the `x` column: a separator lies between them.
pub(crate) const Y_OFFSET: usize = 2;
/// Widest range of values in a column that gets a list of them.
const MAX_LIST_RANGE: u64 = 1 << 22;
/// Longest list of values.
const MAX_LIST_LEN: usize = 1 << 20;
/// Upper bound on a column's positions. Real coordinates have six digits.
const MAX_SPAN: u64 = 1 << 40;
/// A block's pair is coded here only if it takes a bit per this many values, at
/// least, which bounds the work a hostile stream can ask for. Coordinates take
/// several bits each.
const MAX_VALUES_PER_BYTE: usize = 64;
/// One past the largest value the tokenizer treats as a number.
const MAX_VALUE: i64 = 10i64.pow(MAX_NUM_DIGITS as u32);
/// Values of each column on which the encoder tries the predictors.
const TRIAL: usize = 1 << 14;

/// One coordinate column of a block: the values of its `DELTA` ops, in order.
#[derive(Debug, Default)]
pub(crate) struct Column {
    pub(crate) values: Vec<i64>,
    /// Whether the other column changed in the same record. Used only for `x`.
    pub(crate) new_row: Vec<bool>,
}

/// How values map to the positions that are coded.
#[derive(Debug)]
enum Map {
    /// Position = value - `min`; positions are below `span`.
    Offset { min: i64, span: u64 },
    /// Position = index in this ascending list.
    List(Vec<i64>),
}

impl Map {
    /// The map for `values`, and their positions. `None` if their range is too wide.
    fn fit(values: &[i64]) -> Option<(Map, Vec<i64>)> {
        let min = values.iter().copied().min().unwrap_or(0);
        let max = values.iter().copied().max().unwrap_or(0);
        let span = u64::try_from(max - min).ok()? + 1;
        if span > MAX_SPAN {
            return None;
        }
        if span <= MAX_LIST_RANGE {
            let mut rank = vec![0u32; span as usize];
            for &v in values {
                rank[(v - min) as usize] = 1;
            }
            let distinct: usize = rank.iter().map(|&r| r as usize).sum();
            // Nothing to gain from a list that leaves out few values.
            // A list of none would read as the other form.
            if distinct > 0 && distinct as u64 * 4 <= span && distinct <= MAX_LIST_LEN {
                let mut list = Vec::with_capacity(distinct);
                for (v, r) in (min..).zip(rank.iter_mut()) {
                    if *r != 0 {
                        *r = list.len() as u32;
                        list.push(v);
                    }
                }
                let pos = values.iter().map(|&v| i64::from(rank[(v - min) as usize]));
                let pos = pos.collect();
                return Some((Map::List(list), pos));
            }
        }
        let pos = values.iter().map(|&v| v - min).collect();
        Some((Map::Offset { min, span }, pos))
    }

    /// `[varint n]`, then for a list (`n > 0`) the first value and the steps between
    /// neighbours as varints, in one rANS stream; otherwise the minimum and the span.
    fn write(&self, out: &mut Vec<u8>) -> Result<()> {
        match self {
            Map::Offset { min, span } => {
                write_varint(out, 0);
                write_varint(out, *min as u64);
                write_varint(out, *span);
            }
            Map::List(list) => {
                write_varint(out, list.len() as u64);
                let mut steps = Vec::with_capacity(list.len() + 8);
                let mut prev = 0;
                for &v in list {
                    write_varint(&mut steps, (v - prev) as u64);
                    prev = v;
                }
                push_stream(out, &steps)?;
            }
        }
        Ok(())
    }

    fn read(r: &mut Cursor<'_>) -> Result<Map> {
        let bad = || Error::Malformed("bad coordinate map");
        // The bound of a value the tokenizer writes as a number.
        let in_range = |v: i64| (0..MAX_VALUE).contains(&v);
        let n = r.varint()?;
        if n == 0 {
            let min = i64::try_from(r.varint()?).map_err(|_| bad())?;
            let span = r.varint()?;
            if !(1..=MAX_SPAN).contains(&span) || !in_range(min) {
                return Err(bad());
            }
            if !in_range(min + (span - 1) as i64) {
                return Err(bad());
            }
            return Ok(Map::Offset { min, span });
        }
        if n > MAX_LIST_LEN as u64 {
            return Err(bad());
        }
        // No step takes more than nine bytes, the first being below 2^60.
        let steps = read_stream(r, n as usize * 9)?;
        if steps.len() < n as usize {
            return Err(bad());
        }
        let mut steps = Cursor::new(&steps);
        let mut list = Vec::with_capacity(n as usize);
        let mut v = 0i64;
        for _ in 0..n {
            v = i64::try_from(steps.varint()?)
                .ok()
                .and_then(|s| v.checked_add(s))
                .filter(|&v| in_range(v))
                .ok_or_else(bad)?;
            list.push(v);
        }
        Ok(Map::List(list))
    }

    /// The value at `pos`, or `None` if there is none.
    #[inline]
    fn value(&self, pos: i64) -> Option<i64> {
        match self {
            Map::Offset { min, span } => (0..*span as i64).contains(&pos).then(|| min + pos),
            Map::List(list) => list.get(usize::try_from(pos).ok()?).copied(),
        }
    }
}

/// What a position is predicted from. The discriminant is the byte stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Pred {
    /// The previous position, or 0 at the start of a row.
    Row = 0,
    /// The previous position.
    Prev = 1,
    /// A running average of the last few positions.
    Mean = 2,
    /// Nothing.
    Zero = 3,
}

impl Pred {
    const ALL: [Pred; 4] = [Pred::Row, Pred::Prev, Pred::Mean, Pred::Zero];

    fn from_byte(b: u8) -> Result<Pred> {
        let p = Pred::ALL.get(usize::from(b)).copied();
        p.ok_or(Error::Malformed("unknown coordinate predictor"))
    }
}

/// An adaptive binary model: the probability of a 1 in units of 2^-16, which learns
/// fast at first. It never reaches 0 or 65536: a step covers at most half the way.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Bit {
    p: u16,
    seen: u8,
}

impl Bit {
    pub(crate) const NEW: Bit = Bit {
        p: 1 << 15,
        seen: 0,
    };
    /// Slowest adaptation, as a shift, and the number of updates that lead to it.
    const LIMIT: u8 = 8;

    #[inline]
    fn update(&mut self, bit: bool) {
        // About 1 / (seen + 1.5), rounded to a power of two.
        let shift = (u32::from(self.seen) + 2).ilog2();
        if self.seen < u8::MAX - 1 {
            self.seen += 1;
        }
        let shift = shift.min(u32::from(Self::LIMIT));
        if bit {
            self.p += (u16::MAX - self.p) >> shift;
        } else {
            self.p -= self.p >> shift;
        }
    }
}

/// The coder, in either direction: `bit` and `raw` take the value to write and
/// return the value written, or ignore it and return the one read. The model is
/// thereby written once for both.
pub(crate) trait Coder {
    fn bit(&mut self, m: &mut Bit, bit: bool) -> bool;
    fn raw(&mut self, v: u64, bits: u32) -> u64;
}

impl Coder for Encoder {
    #[inline]
    fn bit(&mut self, m: &mut Bit, bit: bool) -> bool {
        Encoder::bit(self, u32::from(m.p), bit);
        m.update(bit);
        bit
    }
    #[inline]
    fn raw(&mut self, v: u64, bits: u32) -> u64 {
        Encoder::raw(self, v, bits);
        v
    }
}

impl Coder for Decoder<'_> {
    #[inline]
    fn bit(&mut self, m: &mut Bit, _: bool) -> bool {
        let bit = Decoder::bit(self, u32::from(m.p));
        m.update(bit);
        bit
    }
    #[inline]
    fn raw(&mut self, _: u64, bits: u32) -> u64 {
        Decoder::raw(self, bits)
    }
}

/// Magnitudes below this have a symbol each; above it, each octave has two.
const EXACT: u64 = 64;
const EXACT_BITS: u32 = EXACT.ilog2();
const SYMBOLS: usize = 256;
/// Highest bit a magnitude may have. Those of a valid stream are below [`MAX_SPAN`]; a
/// damaged one gets a value that cannot overflow, and fails in [`Map::value`].
const MAX_TOP: u32 = 41;
/// Contexts for a magnitude: 31 sizes of recent magnitudes, and the start of a row.
const CONTEXTS: usize = 32;
const ROW_START: usize = CONTEXTS - 1;

/// The adaptive state of one column.
struct Model {
    pred: Pred,
    prev: i64,
    /// Running average of the positions, times 16.
    mean: i64,
    /// Running average of the magnitudes, times 16.
    size: u64,
    /// The symbol's bits, from the top: a binary tree per context.
    tree: Vec<[Bit; SYMBOLS]>,
    /// The two bits after those the symbol gives, and the last one, which is constant
    /// where a row has only every other position.
    next: Vec<[Bit; 4]>,
    last: Vec<Bit>,
    sign: [Bit; CONTEXTS],
}

impl Model {
    fn new(pred: Pred) -> Self {
        Model {
            pred,
            prev: 0,
            mean: 0,
            size: 0,
            tree: vec![[Bit::NEW; SYMBOLS]; CONTEXTS],
            next: vec![[Bit::NEW; 4]; SYMBOLS],
            last: vec![Bit::NEW; SYMBOLS],
            sign: [Bit::NEW; CONTEXTS],
        }
    }

    /// Code one position. When decoding, `pos` is ignored, and the result may lie outside
    /// the map: the stream is not trusted.
    #[inline]
    fn code<C: Coder>(&mut self, c: &mut C, pos: i64, new_row: bool) -> i64 {
        let row_start = new_row && self.pred == Pred::Row;
        let from = match self.pred {
            Pred::Row if new_row => 0,
            Pred::Row | Pred::Prev => self.prev,
            Pred::Mean => (self.mean + 8) >> 4,
            Pred::Zero => 0,
        };
        let ctx = if row_start {
            ROW_START
        } else {
            half_octave(self.size).min(ROW_START - 1)
        };
        let residual = pos.wrapping_sub(from);
        let size = self.magnitude(c, residual.unsigned_abs(), ctx);
        let negative = size != 0 && c.bit(&mut self.sign[ctx], residual < 0);
        let step = if negative {
            -(size as i64)
        } else {
            size as i64
        };
        let pos = from.wrapping_add(step);
        if !row_start {
            self.size = self.size - (self.size >> 3) + (size << 1);
        }
        self.prev = pos;
        self.mean += (pos.wrapping_shl(4).wrapping_sub(self.mean)) >> 2;
        pos
    }

    /// Code a magnitude below 2^([`MAX_TOP`] + 1).
    #[inline]
    fn magnitude<C: Coder>(&mut self, c: &mut C, want: u64, ctx: usize) -> u64 {
        let symbol = if want < EXACT {
            want
        } else {
            let top = want.ilog2();
            EXACT + 2 * u64::from(top - EXACT_BITS) + ((want >> (top - 1)) & 1)
        };
        let tree = &mut self.tree[ctx];
        let mut node = 1usize;
        for i in (0..SYMBOLS.ilog2()).rev() {
            let bit = c.bit(&mut tree[node], (symbol >> i) & 1 != 0);
            node = node << 1 | usize::from(bit);
        }
        let symbol = node - SYMBOLS;
        let Some(rest) = (symbol as u64).checked_sub(EXACT) else {
            return symbol as u64;
        };
        // The symbol gave the top two bits, and `left` more follow: at least five.
        let mut left = (EXACT_BITS + (rest / 2) as u32).min(MAX_TOP) - 1;
        let mut v = 2 | (rest & 1);
        let next = &mut self.next[symbol];
        let mut node = 1usize;
        for _ in 0..2 {
            left -= 1;
            let bit = c.bit(&mut next[node], (want >> left) & 1 != 0);
            node = node << 1 | usize::from(bit);
            v = v << 1 | u64::from(bit);
        }
        left -= 1;
        v = v << left | c.raw((want >> 1) & ((1 << left) - 1), left);
        v << 1 | u64::from(c.bit(&mut self.last[symbol], want & 1 != 0))
    }
}

/// Which of the first [`ROW_START`] contexts a running average (times 16) is in: two
/// for each power of two.
#[inline]
fn half_octave(v: u64) -> usize {
    if v < 2 {
        return v as usize;
    }
    let top = v.ilog2();
    (2 * top as usize + ((v >> (top - 1)) & 1) as usize).min(ROW_START - 1)
}

/// The range-coded stream of a column whose positions are `pos`.
fn encode_column(pos: &[i64], new_row: &[bool], pred: Pred) -> Vec<u8> {
    let mut enc = Encoder::new();
    let mut model = Model::new(pred);
    for (i, &p) in pos.iter().enumerate() {
        model.code(&mut enc, p, new_row.get(i).copied().unwrap_or(false));
    }
    enc.finish()
}

/// Append one column: its map, predictor and stream. `false` if it cannot be coded.
fn push_column(out: &mut Vec<u8>, col: &Column) -> Result<bool> {
    let Some((map, pos)) = Map::fit(&col.values) else {
        return Ok(false);
    };
    map.write(out)?;
    let head = pos.len().min(TRIAL);
    let row_head = &col.new_row[..head.min(col.new_row.len())];
    let pred = Pred::ALL
        .into_iter()
        // Without rows, `Row` is `Prev`.
        .filter(|&p| p != Pred::Row || !col.new_row.is_empty())
        .min_by_key(|&p| encode_column(&pos[..head], row_head, p).len())
        .unwrap_or(Pred::Prev);
    out.push(pred as u8);
    let coded = encode_column(&pos, &col.new_row, pred);
    write_varint(out, coded.len() as u64);
    out.extend_from_slice(&coded);
    Ok(true)
}

/// Code a pair of columns, or `None` if they are better left to the byte planes
/// whatever those cost.
pub(crate) fn encode_pair(x: &Column, y: &Column) -> Result<Option<Vec<u8>>> {
    let mut out = Vec::new();
    if !push_column(&mut out, x)? || !push_column(&mut out, y)? {
        return Ok(None);
    }
    let values = x.values.len() + y.values.len();
    Ok((values <= out.len().saturating_mul(MAX_VALUES_PER_BYTE)).then_some(out))
}

/// Decode a column of `n` values.
fn read_column(r: &mut Cursor<'_>, n: usize, new_row: &[bool]) -> Result<Vec<i64>> {
    let map = Map::read(r)?;
    let pred = Pred::from_byte(r.u8()?)?;
    let len = r.varint()? as usize;
    let coded = r.take(len)?;
    let mut dec = Decoder::new(coded);
    let mut model = Model::new(pred);
    let mut values = Vec::new();
    values
        .try_reserve_exact(n)
        .map_err(|_| Error::Malformed("coordinates too large to allocate"))?;
    for i in 0..n {
        let pos = model.code(&mut dec, 0, new_row.get(i).copied().unwrap_or(false));
        // Checked at once, so that the model never works with a position past
        // `MAX_SPAN`, nor long with input that has run out.
        let value = map.value(pos).filter(|_| !dec.overrun());
        values.push(value.ok_or(Error::Malformed("coordinate out of range"))?);
    }
    if !dec.finished() {
        return Err(Error::Malformed("coordinate stream length mismatch"));
    }
    Ok(values)
}

/// Inverse of [`encode_pair`]. `new_row` has an entry for each value of `x`, and `n_y`
/// is the number of values of `y`.
pub(crate) fn decode_pair(
    r: &mut Cursor<'_>,
    new_row: &[bool],
    n_y: usize,
) -> Result<(Vec<i64>, Vec<i64>)> {
    let values = new_row.len().saturating_add(n_y);
    if values > r.rest().len().saturating_mul(MAX_VALUES_PER_BYTE) {
        return Err(Error::Malformed(
            "more coordinates than the stream can hold",
        ));
    }
    let x = read_column(r, new_row.len(), new_row)?;
    let y = read_column(r, n_y, &[])?;
    Ok((x, y))
}
