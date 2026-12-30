//! Adaptive models over the wide range coder.
//!
//! Every model has one `code` method that serves both directions: the encoder
//! passes the value to code and gets it back, the decoder passes anything and gets
//! the decoded value. Writing each stream's syntax once keeps the two in step.

use fqxv_range::wide::{Decoder, Encoder};

/// An encoder or a decoder.
pub(crate) trait Coder {
    /// Code a flag whose probability of being true is `p / 65536`.
    fn bit(&mut self, p: u32, bit: bool) -> bool;
    /// Code `known`, a `(cum, freq)` interval out of `2^bits`; the decoder finds it
    /// with `find` instead.
    fn interval(
        &mut self,
        known: (u32, u32),
        bits: u32,
        find: impl FnOnce(u32) -> (u32, u32),
    ) -> (u32, u32);
    /// Code the low `bits` bits of `v`, unmodelled.
    fn raw(&mut self, v: u64, bits: u32) -> u64;
    /// What the bits from here on are for. Only the meter cares.
    #[inline]
    fn field(&mut self, _field: usize) {}
    /// A read of `bases` was coded by `path`. Only the meter cares.
    #[inline]
    fn read_done(&mut self, _path: usize, _bases: usize, _split: bool, _mismatches: usize) {}
}

/// An encoder that can be finished.
pub(crate) trait Sink: Coder {
    fn finish(self) -> Vec<u8>;
}

impl Sink for Encoder {
    fn finish(self) -> Vec<u8> {
        Encoder::finish(self)
    }
}

/// An encoder that adds up what each field costs.
pub(crate) struct Meter {
    e: Encoder,
    field: usize,
    own: f64,
    t: crate::external::Tally,
}

#[allow(clippy::float_arithmetic)]
impl Meter {
    pub(crate) fn new() -> Self {
        Meter {
            e: Encoder::new(),
            field: 0,
            own: 0.0,
            t: Default::default(),
        }
    }
    #[inline]
    fn cost(&mut self, bits: f64) {
        self.t.field[self.field] += bits;
        self.own += bits;
    }
}

#[allow(clippy::float_arithmetic)]
impl Coder for Meter {
    fn bit(&mut self, p: u32, bit: bool) -> bool {
        let q = f64::from(if bit { p } else { 65536 - p }) / 65536.0;
        self.cost(-q.log2());
        Encoder::bit(&mut self.e, p, bit);
        bit
    }
    fn interval(
        &mut self,
        known: (u32, u32),
        bits: u32,
        _find: impl FnOnce(u32) -> (u32, u32),
    ) -> (u32, u32) {
        self.cost(f64::from(bits) - f64::from(known.1).log2());
        Encoder::interval(&mut self.e, known.0, known.1, bits);
        known
    }
    fn raw(&mut self, v: u64, bits: u32) -> u64 {
        self.cost(f64::from(bits));
        Encoder::raw(&mut self.e, v, bits);
        v
    }
    fn field(&mut self, field: usize) {
        self.field = field;
    }
    fn read_done(&mut self, path: usize, bases: usize, split: bool, mismatches: usize) {
        self.t.path_bits[path] += self.own;
        self.own = 0.0;
        self.t.path_reads[path] += 1;
        self.t.path_bases[path] += bases as u64;
        self.t.split_reads += u64::from(split);
        self.t.imperfect_reads += u64::from(mismatches > 0);
        self.t.mismatches += mismatches as u64;
    }
}

impl Sink for Meter {
    fn finish(self) -> Vec<u8> {
        crate::external::add_tally(&self.t);
        self.e.finish()
    }
}

impl Coder for Encoder {
    #[inline]
    fn bit(&mut self, p: u32, bit: bool) -> bool {
        Encoder::bit(self, p, bit);
        bit
    }
    #[inline]
    fn interval(
        &mut self,
        known: (u32, u32),
        bits: u32,
        _find: impl FnOnce(u32) -> (u32, u32),
    ) -> (u32, u32) {
        Encoder::interval(self, known.0, known.1, bits);
        known
    }
    #[inline]
    fn raw(&mut self, v: u64, bits: u32) -> u64 {
        Encoder::raw(self, v, bits);
        v
    }
}

impl Coder for Decoder<'_> {
    #[inline]
    fn bit(&mut self, p: u32, _bit: bool) -> bool {
        Decoder::bit(self, p)
    }
    #[inline]
    fn interval(
        &mut self,
        _known: (u32, u32),
        bits: u32,
        find: impl FnOnce(u32) -> (u32, u32),
    ) -> (u32, u32) {
        Decoder::interval(self, bits, find)
    }
    #[inline]
    fn raw(&mut self, _v: u64, bits: u32) -> u64 {
        Decoder::raw(self, bits)
    }
}

/// The adaptive probability of a flag, in units of 2^-16.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Flag(u16);

impl Flag {
    /// Even odds.
    pub(crate) const EVEN: Self = Flag(1 << 15);
    /// Keeps a certain flag from costing nothing, and a surprise affordable.
    const MIN: u16 = 24;

    /// A flag starting at probability `p / 65536`.
    pub(crate) const fn at(p: u16) -> Self {
        Flag(p)
    }

    #[inline]
    fn adapt(&mut self, bit: bool, rate: u32) {
        let p = if bit {
            self.0 + ((u16::MAX - self.0) >> rate)
        } else {
            self.0 - (self.0 >> rate)
        };
        self.0 = p.clamp(Self::MIN, u16::MAX - Self::MIN);
    }

    /// Code a flag, adapting quickly.
    #[inline]
    pub(crate) fn code<C: Coder>(&mut self, c: &mut C, bit: bool) -> bool {
        let bit = c.bit(u32::from(self.0), bit);
        self.adapt(bit, 5);
        bit
    }

    /// Code a flag, adapting slowly: for flags that are nearly always the same.
    #[inline]
    pub(crate) fn code_steady<C: Coder>(&mut self, c: &mut C, bit: bool) -> bool {
        let bit = c.bit(u32::from(self.0), bit);
        self.adapt(bit, 7);
        bit
    }
}

/// An adaptive distribution over `2^bits` symbols, as a tree of flags.
#[derive(Debug, Clone)]
pub(crate) struct Tree {
    bits: u32,
    nodes: Vec<Flag>,
}

impl Tree {
    pub(crate) fn new(bits: u32) -> Self {
        Tree {
            bits,
            nodes: vec![Flag::EVEN; 1 << bits],
        }
    }

    #[inline]
    pub(crate) fn code<C: Coder>(&mut self, c: &mut C, v: u32) -> u32 {
        let mut node = 1usize;
        for k in (0..self.bits).rev() {
            let bit = self.nodes[node].code(c, v >> k & 1 == 1);
            node = node * 2 + usize::from(bit);
        }
        node as u32 - (1 << self.bits)
    }
}

/// An adaptive distribution over integers: the bit length and the three bits after
/// the leading one are modelled, and the rest are not.
#[derive(Debug, Clone)]
pub(crate) struct Number {
    length: Tree,
    top: Vec<Flag>,
}

impl Number {
    pub(crate) fn new() -> Self {
        Number {
            length: Tree::new(6),
            top: vec![Flag::EVEN; 64 * 8],
        }
    }

    /// Code `v`, which must be below `u64::MAX`.
    #[inline]
    pub(crate) fn code<C: Coder>(&mut self, c: &mut C, v: u64) -> u64 {
        let x = v.wrapping_add(1);
        let l = self.length.code(c, 63 - x.leading_zeros().min(63));
        let mut r = 1u64;
        let top = l.min(3);
        for i in 0..top {
            let bit = self.top[l as usize * 8 + r as usize].code(c, x >> (l - 1 - i) & 1 == 1);
            r = r * 2 + u64::from(bit);
        }
        let rest = l - top;
        let low = c.raw(x & ((1 << rest) - 1), rest);
        (r << rest | low) - 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn numbers_and_trees_round_trip(
            v in proptest::collection::vec((0u64..u64::MAX, 0u32..64), 0..200)
        ) {
            let mut enc = Encoder::new();
            let (mut n, mut t) = (Number::new(), Tree::new(6));
            for &(x, s) in &v {
                n.code(&mut enc, x >> s);
                t.code(&mut enc, s);
            }
            let bytes = enc.finish();
            let mut dec = Decoder::new(&bytes);
            let (mut n, mut t) = (Number::new(), Tree::new(6));
            for &(x, s) in &v {
                prop_assert_eq!(n.code(&mut dec, 0), x >> s);
                prop_assert_eq!(t.code(&mut dec, 0), s);
            }
            prop_assert!(dec.finished());
        }
    }
}
