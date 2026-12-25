//! A 64-bit range coder with carry propagation.
//!
//! The 32-bit coder at the crate root renormalizes down to 16 bits of range, so
//! its intervals are limited to 16-bit totals and very skewed decisions lose
//! precision. This one keeps at least 32 bits of range at all times. It suits
//! streams dominated by near-certain binary flags, and it can code an interval
//! out of a total of up to 2^28 in one step.
//!
//! The two coders are not interchangeable: a stream written by one cannot be read
//! by the other.
//!
//! ```
//! use fqxv_range::wide::{Decoder, Encoder};
//! let mut enc = Encoder::new();
//! enc.bit(60_000, true);
//! enc.interval(100, 7, 28);
//! enc.raw(1234, 11);
//! let bytes = enc.finish();
//!
//! let mut dec = Decoder::new(&bytes);
//! assert!(dec.bit(60_000));
//! assert_eq!(dec.interval(28, |t| { assert!((100..107).contains(&t)); (100, 7) }), (100, 7));
//! assert_eq!(dec.raw(11), 1234);
//! assert!(dec.finished());
//! ```

/// Renormalize once the range falls below this, 32 bits at a time.
const LOW_RANGE: u64 = 1 << 32;
/// Binary probabilities are expressed in 16 bits.
const PROB_BITS: u32 = 16;
/// Widest total, in bits, for [`Encoder::interval`].
pub const MAX_INTERVAL_BITS: u32 = 28;
/// Most bits [`Encoder::raw`] codes in one step; longer values take several.
const RAW_STEP: u32 = 16;

/// Range encoder. Finish with [`Encoder::finish`].
#[derive(Debug)]
pub struct Encoder {
    low: u64,
    range: u64,
    out: Vec<u8>,
}

impl Default for Encoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Encoder {
    /// Create an empty encoder.
    #[must_use]
    pub fn new() -> Self {
        Encoder {
            low: 0,
            range: u64::MAX,
            out: Vec::new(),
        }
    }

    /// Advance `low`, propagating a carry into the bytes already written.
    #[inline]
    fn advance(&mut self, by: u64) {
        let (low, carry) = self.low.overflowing_add(by);
        self.low = low;
        if carry {
            // The interval never leaves [0, 1), so a carry always stops at a byte
            // that is not 0xFF.
            for b in self.out.iter_mut().rev() {
                *b = b.wrapping_add(1);
                if *b != 0 {
                    break;
                }
            }
        }
    }

    #[inline]
    fn renorm(&mut self) {
        while self.range < LOW_RANGE {
            self.out
                .extend_from_slice(&((self.low >> 32) as u32).to_be_bytes());
            self.low <<= 32;
            self.range <<= 32;
        }
    }

    /// Encode `bit`, where `p` is the probability of `true` in units of 2^-16.
    ///
    /// Requires `0 < p < 65536`.
    #[inline]
    pub fn bit(&mut self, p: u32, bit: bool) {
        debug_assert!(p > 0 && p < 1 << PROB_BITS);
        let split = (self.range >> PROB_BITS) * u64::from(p);
        if bit {
            self.range = split;
        } else {
            self.advance(split);
            self.range -= split;
        }
        self.renorm();
    }

    /// Encode the interval `[cum, cum + freq)` out of `2^bits`.
    ///
    /// Requires `freq > 0`, `cum + freq <= 2^bits` and `bits <=`
    /// [`MAX_INTERVAL_BITS`].
    #[inline]
    pub fn interval(&mut self, cum: u32, freq: u32, bits: u32) {
        debug_assert!(bits <= MAX_INTERVAL_BITS && freq > 0);
        debug_assert!(u64::from(cum) + u64::from(freq) <= 1 << bits);
        let unit = self.range >> bits;
        self.advance(unit * u64::from(cum));
        self.range = unit * u64::from(freq);
        self.renorm();
    }

    /// Encode the low `bits` bits of `v` (at most 64) without modelling them.
    #[inline]
    pub fn raw(&mut self, v: u64, mut bits: u32) {
        debug_assert!(bits <= 64);
        while bits > 0 {
            let n = bits.min(RAW_STEP);
            bits -= n;
            let part = (v >> bits) & ((1 << n) - 1);
            self.interval(part as u32, 1, n);
        }
    }

    /// Flush the coder and return the compressed bytes.
    #[must_use]
    pub fn finish(mut self) -> Vec<u8> {
        self.out.extend_from_slice(&self.low.to_be_bytes());
        self.out
    }
}

/// Range decoder, the inverse of [`Encoder`].
///
/// Reading past the end of the input yields zero bytes rather than failing, so
/// check [`overrun`](Decoder::overrun) while decoding an untrusted stream: a valid
/// stream is consumed exactly.
#[derive(Debug)]
pub struct Decoder<'a> {
    /// Offset of the coded value above the bottom of the current interval.
    code: u64,
    range: u64,
    buf: &'a [u8],
    pos: usize,
}

impl<'a> Decoder<'a> {
    /// Create a decoder over `buf`, the output of [`Encoder::finish`].
    #[must_use]
    pub fn new(buf: &'a [u8]) -> Self {
        let mut d = Decoder {
            code: 0,
            range: u64::MAX,
            buf,
            pos: 0,
        };
        d.code = (u64::from(d.next_word()) << 32) | u64::from(d.next_word());
        d
    }

    #[inline]
    fn next_word(&mut self) -> u32 {
        let start = self.pos;
        self.pos = self.pos.saturating_add(4);
        if let Some(w) = self.buf.get(start..self.pos) {
            return u32::from_be_bytes([w[0], w[1], w[2], w[3]]);
        }
        let byte = |i: usize| u32::from(self.buf.get(start + i).copied().unwrap_or(0));
        byte(0) << 24 | byte(1) << 16 | byte(2) << 8 | byte(3)
    }

    #[inline]
    fn renorm(&mut self) {
        while self.range < LOW_RANGE {
            self.code = (self.code << 32) | u64::from(self.next_word());
            self.range <<= 32;
        }
    }

    /// Decode one binary decision coded with probability `p`.
    #[inline]
    pub fn bit(&mut self, p: u32) -> bool {
        debug_assert!(p > 0 && p < 1 << PROB_BITS);
        let split = (self.range >> PROB_BITS) * u64::from(p);
        let bit = self.code < split;
        if bit {
            self.range = split;
        } else {
            self.code -= split;
            self.range -= split;
        }
        self.renorm();
        bit
    }

    /// Decode an interval out of `2^bits`. `find` maps a target to the
    /// `(cum, freq)` interval that holds it, which is then returned.
    ///
    /// `find` must return an interval with `cum <= target` and `freq > 0`; the
    /// target is always below `2^bits`, corrupt input included.
    #[inline]
    pub fn interval(&mut self, bits: u32, find: impl FnOnce(u32) -> (u32, u32)) -> (u32, u32) {
        let unit = self.range >> bits;
        let target = (self.code / unit).min((1 << bits) - 1) as u32;
        let (cum, freq) = find(target);
        debug_assert!(cum <= target && freq > 0);
        self.code = self.code.wrapping_sub(unit * u64::from(cum));
        self.range = unit * u64::from(freq);
        self.renorm();
        (cum, freq)
    }

    /// Decode `bits` unmodelled bits (at most 64).
    #[inline]
    pub fn raw(&mut self, mut bits: u32) -> u64 {
        debug_assert!(bits <= 64);
        let mut v = 0u64;
        while bits > 0 {
            let n = bits.min(RAW_STEP);
            bits -= n;
            let (part, _) = self.interval(n, |t| (t, 1));
            v = (v << n) | u64::from(part);
        }
        v
    }

    /// Whether more input has been requested than the buffer holds. Never true for
    /// a valid stream, at any point.
    #[inline]
    #[must_use]
    pub fn overrun(&self) -> bool {
        self.pos > self.buf.len()
    }

    /// Whether the whole buffer, and nothing more, has been consumed. Always true
    /// once every symbol of a valid stream has been decoded.
    #[must_use]
    pub fn finished(&self) -> bool {
        self.pos == self.buf.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    #[derive(Debug, Clone)]
    enum Op {
        Bit(u32, bool),
        Interval(u32, u32, u32),
        Raw(u64, u32),
    }

    fn op() -> impl Strategy<Value = Op> {
        prop_oneof![
            (1u32..65536, any::<bool>()).prop_map(|(p, b)| Op::Bit(p, b)),
            // The extremes are where precision and carries matter most.
            (prop_oneof![Just(1u32), Just(65535)], any::<bool>()).prop_map(|(p, b)| Op::Bit(p, b)),
            (1u32..=MAX_INTERVAL_BITS, any::<u32>(), any::<u32>()).prop_map(|(bits, a, b)| {
                let tot = 1u32 << bits;
                let cum = a % tot;
                Op::Interval(cum, 1 + b % (tot - cum), bits)
            }),
            (any::<u64>(), 0u32..=64)
                .prop_map(|(v, n)| { Op::Raw(if n == 64 { v } else { v & ((1 << n) - 1) }, n) }),
        ]
    }

    proptest! {
        #[test]
        fn round_trips(ops in proptest::collection::vec(op(), 0..400)) {
            let mut enc = Encoder::new();
            for o in &ops {
                match *o {
                    Op::Bit(p, b) => enc.bit(p, b),
                    Op::Interval(c, f, n) => enc.interval(c, f, n),
                    Op::Raw(v, n) => enc.raw(v, n),
                }
            }
            let bytes = enc.finish();
            let mut dec = Decoder::new(&bytes);
            for o in &ops {
                match *o {
                    Op::Bit(p, b) => prop_assert_eq!(dec.bit(p), b),
                    Op::Interval(c, f, n) => {
                        let mut target = 0;
                        dec.interval(n, |t| { target = t; (c, f) });
                        prop_assert!(target >= c && target - c < f);
                    }
                    Op::Raw(v, n) => prop_assert_eq!(dec.raw(n), v),
                }
                prop_assert!(!dec.overrun());
            }
            prop_assert!(dec.finished());
        }

        #[test]
        fn garbage_never_panics(src: Vec<u8>, ops in proptest::collection::vec(op(), 0..200)) {
            let mut dec = Decoder::new(&src);
            for o in &ops {
                match *o {
                    Op::Bit(p, _) => { dec.bit(p); }
                    Op::Interval(_, _, n) => { dec.interval(n, |t| (t, 1)); }
                    Op::Raw(_, n) => { dec.raw(n); }
                }
            }
        }
    }

    /// A long run of the likelier symbol followed by the unlikely one drives
    /// `low` to the top of the interval and makes the carry ripple.
    #[test]
    fn carries_ripple_through_written_bytes() {
        let mut enc = Encoder::new();
        for i in 0..5000 {
            enc.bit(1, i % 1000 == 999);
        }
        let bytes = enc.finish();
        let mut dec = Decoder::new(&bytes);
        for i in 0..5000 {
            assert_eq!(dec.bit(1), i % 1000 == 999);
        }
        assert!(dec.finished());
    }
}
