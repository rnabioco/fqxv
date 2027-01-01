//! Binary range coder and adaptive frequency models.
//!
//! This is the serial entropy backend for the fqzcomp quality model
//! ([`fqxv-fqzcomp`](https://docs.rs/fqxv-fqzcomp)). The range coder is the
//! classic Subbotin carryless design (public domain) used by the CRAM codecs;
//! [`SimpleModel`] is an adaptive frequency table over a small alphabet. A second,
//! 64-bit coder in [`wide`] serves streams of very skewed flags.
//!
//! ```
//! use fqxv_range::{Encoder, Decoder, SimpleModel};
//! let data = [3usize, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5];
//! let mut enc = Encoder::new();
//! let mut m = SimpleModel::<10>::new();
//! for &s in &data { m.encode(&mut enc, s); }
//! let bytes = enc.finish();
//!
//! let mut dec = Decoder::new(&bytes);
//! let mut m = SimpleModel::<10>::new();
//! let out: Vec<usize> = (0..data.len()).map(|_| m.decode(&mut dec)).collect();
//! assert_eq!(out, data);
//! ```

use thiserror::Error;

pub mod lens;
pub mod wide;

/// Errors returned by the range coder.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// The compressed stream was malformed or truncated.
    #[error("malformed range-coded stream: {0}")]
    Malformed(&'static str),
    /// A code path that is not yet implemented in this scaffold.
    #[error("not yet implemented: {0}")]
    NotImplemented(&'static str),
}

/// The result type for this crate.
pub type Result<T> = std::result::Result<T, Error>;

// Subbotin carryless range coder constants.
const TOP: u32 = 1 << 24;
const BOT: u32 = 1 << 16;

/// Hint the cache line holding `p` into L1. A no-op off x86-64.
///
/// Context-model coders spend much of their time waiting on near-random table
/// lookups whose address is known a few symbols early. Any address is
/// acceptable, in bounds or not: a prefetch never faults.
#[inline(always)]
pub fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: SSE is baseline on x86-64, and a prefetch never faults, whatever
    // the address.
    unsafe {
        use core::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
        _mm_prefetch::<_MM_HINT_T0>(p.cast::<i8>());
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

/// Range encoder. Feed cumulative-frequency intervals via [`Encoder::encode`],
/// then [`Encoder::finish`] to flush the tail.
#[derive(Debug)]
pub struct Encoder {
    low: u32,
    range: u32,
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
            range: u32::MAX,
            out: Vec::new(),
        }
    }

    /// Encode a symbol occupying `[cum, cum + freq)` out of `tot`.
    ///
    /// Requires `freq > 0`, `cum + freq <= tot`, and `tot < BOT` (2^16).
    #[inline]
    pub fn encode(&mut self, cum: u32, freq: u32, tot: u32) {
        self.range /= tot;
        self.low = self.low.wrapping_add(cum * self.range);
        self.range *= freq;
        self.renorm();
    }

    #[inline]
    fn renorm(&mut self) {
        while (self.low ^ self.low.wrapping_add(self.range)) < TOP
            || (self.range < BOT && {
                self.range = self.low.wrapping_neg() & (BOT - 1);
                true
            })
        {
            self.out.push((self.low >> 24) as u8);
            self.low <<= 8;
            self.range <<= 8;
        }
    }

    /// Bytes written so far. They are final, so [`Encoder::finish`] returns at least
    /// this many: a caller can give up on a stream that has outgrown a limit.
    #[inline]
    #[must_use]
    pub fn written(&self) -> usize {
        self.out.len()
    }

    /// Flush the coder and return the compressed bytes.
    #[must_use]
    pub fn finish(mut self) -> Vec<u8> {
        for _ in 0..4 {
            self.out.push((self.low >> 24) as u8);
            self.low <<= 8;
        }
        self.out
    }
}

/// Symbols a decoder may take between two looks at [`Decoder::overrun`]. Few enough that
/// what a stream claims past its end costs nothing, and enough that looking does not either.
pub const OVERRUN_CHECK: usize = 1 << 12;

/// Range decoder, the inverse of [`Encoder`]. Use [`Decoder::freq`] to find the
/// target within `tot`, look up the symbol, then [`Decoder::decode`] to consume
/// its interval.
///
/// Reading past the end of the input yields zero bytes rather than failing, and an
/// adaptive model soon learns to take thousands of symbols from each. A valid stream is
/// consumed exactly, so check [`overrun`](Decoder::overrun) every [`OVERRUN_CHECK`]
/// symbols of an untrusted one.
#[derive(Debug)]
pub struct Decoder<'a> {
    low: u32,
    range: u32,
    code: u32,
    buf: &'a [u8],
    pos: usize,
}

impl<'a> Decoder<'a> {
    /// Create a decoder over `buf` (the output of [`Encoder::finish`]).
    #[must_use]
    pub fn new(buf: &'a [u8]) -> Self {
        let mut d = Decoder {
            low: 0,
            range: u32::MAX,
            code: 0,
            buf,
            pos: 0,
        };
        for _ in 0..4 {
            let b = d.next_byte();
            d.code = (d.code << 8) | u32::from(b);
        }
        d
    }

    #[inline]
    fn next_byte(&mut self) -> u8 {
        let b = self.buf.get(self.pos).copied().unwrap_or(0);
        self.pos += 1;
        b
    }

    /// Whether more input has been requested than the buffer holds. Never true for a
    /// valid stream, at any point: the decoder takes a byte wherever the encoder wrote
    /// one, and the four that [`Encoder::finish`] adds ahead of that.
    #[inline]
    #[must_use]
    pub fn overrun(&self) -> bool {
        self.pos > self.buf.len()
    }

    /// Return the target frequency in `[0, tot)` for the next symbol. The caller
    /// maps it to a symbol interval `[cum, cum + freq)` and calls [`decode`].
    ///
    /// [`decode`]: Decoder::decode
    #[inline]
    pub fn freq(&mut self, tot: u32) -> u32 {
        self.range /= tot;
        self.code.wrapping_sub(self.low) / self.range
    }

    /// Scale the range by `tot` like [`freq`](Decoder::freq), but return
    /// `(unit, offset)` instead of dividing one by the other. The target is
    /// `offset / unit`, so for any `c <= tot`, `target >= c` is exactly
    /// `offset >= c * unit` (which cannot overflow: `tot * unit <= range`). A
    /// small alphabet finds its symbol from those comparisons without the second
    /// division. Follow with [`decode`](Decoder::decode).
    #[inline]
    pub fn scale(&mut self, tot: u32) -> (u32, u32) {
        self.range /= tot;
        (self.range, self.code.wrapping_sub(self.low))
    }

    /// Decode one binary decision coded as `[0, p)` for 1 and `[p, 2^shift)` for
    /// 0. Equivalent to [`freq`](Decoder::freq)`(1 << shift)` followed by
    /// [`decode`](Decoder::decode), without a division or a data-dependent branch.
    ///
    /// Requires `0 < p < 2^shift` and `shift <= 16`.
    #[inline]
    pub fn decode_bit(&mut self, p: u32, shift: u32) -> u32 {
        let (unit, offset) = (self.range >> shift, self.code.wrapping_sub(self.low));
        let split = p * unit;
        let bit = u32::from(offset < split);
        let mask = bit.wrapping_neg();
        self.low = self.low.wrapping_add(split & !mask);
        self.range = (split & mask) | ((((1 << shift) - p) * unit) & !mask);
        self.renorm();
        bit
    }

    /// Consume the interval `[cum, cum + freq)` identified from [`freq`].
    ///
    /// [`freq`]: Decoder::freq
    #[inline]
    pub fn decode(&mut self, cum: u32, freq: u32) {
        self.low = self.low.wrapping_add(cum * self.range);
        self.range *= freq;
        self.renorm();
    }

    #[inline]
    fn renorm(&mut self) {
        while (self.low ^ self.low.wrapping_add(self.range)) < TOP
            || (self.range < BOT && {
                self.range = self.low.wrapping_neg() & (BOT - 1);
                true
            })
        {
            let b = self.next_byte();
            self.code = (self.code << 8) | u32::from(b);
            self.low <<= 8;
            self.range <<= 8;
        }
    }
}

/// An adaptive order-0 frequency model over `N` symbols, driving the range
/// coder. Frequencies start uniform and grow toward observed symbols, with
/// periodic halving to bound the total and keep the model adaptive.
#[derive(Debug, Clone)]
pub struct SimpleModel<const N: usize> {
    freq: [u16; N],
    tot: u32,
}

impl<const N: usize> Default for SimpleModel<N> {
    fn default() -> Self {
        Self::new()
    }
}

impl<const N: usize> SimpleModel<N> {
    /// Total frequency cap; kept well below `BOT` so `range / tot` stays valid.
    const MAX_TOT: u32 = 1 << 13;
    /// Frequency increment applied to the observed symbol.
    const STEP: u16 = 16;

    /// Create a model with uniform frequencies over all `N` symbols.
    #[must_use]
    pub fn new() -> Self {
        SimpleModel {
            freq: [1; N],
            tot: N as u32,
        }
    }

    /// Create a model over only the first `active` symbols (`1..=N`); the rest
    /// carry zero frequency and are never coded. Use this when the true alphabet
    /// is smaller than the compile-time capacity `N`: the unused ("phantom")
    /// slots otherwise sit at frequency 1 forever, permanently taxing every coded
    /// symbol — on a skewed 4-symbol quality stream coded with `N = 94`, those 90
    /// phantoms cap the dominant symbol's probability and cost several percent.
    ///
    /// # Panics
    /// If `active` is 0 or greater than `N`.
    #[must_use]
    pub fn with_active(active: usize) -> Self {
        assert!(active >= 1 && active <= N, "active {active} out of 1..={N}");
        let mut freq = [0u16; N];
        for f in &mut freq[..active] {
            *f = 1;
        }
        SimpleModel {
            freq,
            tot: active as u32,
        }
    }

    /// Encode symbol `sym` (`0..N`) and adapt.
    pub fn encode(&mut self, enc: &mut Encoder, sym: usize) {
        let mut cum = 0u32;
        for f in &self.freq[..sym] {
            cum += u32::from(*f);
        }
        enc.encode(cum, u32::from(self.freq[sym]), self.tot);
        self.update(sym);
    }

    /// Encode symbol `sym` (`0..N`) **without adapting**: the frequencies are
    /// read but never updated, so the model state before and after the call is
    /// identical. This lets one trained snapshot code many independent streams
    /// (the chunked-decode diagnostics in `fqxv-fqzcomp` measure a shared
    /// frozen-snapshot variant with it). The symbol must have non-zero
    /// frequency — i.e. `sym < active` for a [`SimpleModel::with_active`]
    /// model, as [`SimpleModel::encode`] already requires.
    pub fn encode_frozen(&self, enc: &mut Encoder, sym: usize) {
        let mut cum = 0u32;
        for f in &self.freq[..sym] {
            cum += u32::from(*f);
        }
        enc.encode(cum, u32::from(self.freq[sym]), self.tot);
    }

    /// Decode and adapt, returning the symbol (`0..N`).
    pub fn decode(&mut self, dec: &mut Decoder<'_>) -> usize {
        let target = self.target(dec);
        let mut cum = 0u32;
        let mut sym = 0;
        while sym + 1 < N && cum + u32::from(self.freq[sym]) <= target {
            cum += u32::from(self.freq[sym]);
            sym += 1;
        }
        dec.decode(cum, u32::from(self.freq[sym]));
        self.update(sym);
        sym
    }

    /// The decoder's target, clamped into `[0, tot)`. Only a corrupt stream lands
    /// at or past `tot` (in the slack `range / tot` leaves). Unclamped it would
    /// select a phantom symbol of a [`with_active`](SimpleModel::with_active)
    /// model, whose empty interval zeroes the range and hangs the coder.
    #[inline]
    fn target(&self, dec: &mut Decoder<'_>) -> u32 {
        dec.freq(self.tot).min(self.tot - 1)
    }

    /// AVX2 twin of [`encode`](SimpleModel::encode): the same bytes and the same
    /// model state. Alphabets that are not a multiple of 16 run the scalar code.
    ///
    /// # Safety
    /// Outside a `#[target_feature(enable = "avx2")]` context the caller must
    /// have checked that the CPU supports AVX2.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[inline]
    pub fn encode_avx2(&mut self, enc: &mut Encoder, sym: usize) {
        if !Self::VECTORIZABLE {
            return self.encode(enc, sym);
        }
        let cum = self.cum_avx2(sym);
        enc.encode(cum, u32::from(self.freq[sym]), self.tot);
        self.update(sym);
    }

    /// AVX2 twin of [`decode`](SimpleModel::decode): the same symbol and the same
    /// coder and model state for any input, corrupt streams included. Alphabets
    /// that are not a multiple of 16 run the scalar code.
    ///
    /// # Safety
    /// Outside a `#[target_feature(enable = "avx2")]` context the caller must
    /// have checked that the CPU supports AVX2.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[inline]
    pub fn decode_avx2(&mut self, dec: &mut Decoder<'_>) -> usize {
        if !Self::VECTORIZABLE {
            return self.decode(dec);
        }
        let target = self.target(dec);
        let (sym, cum) = self.find_avx2(target);
        dec.decode(cum, u32::from(self.freq[sym]));
        self.update(sym);
        sym
    }

    /// Whether the AVX2 paths apply: whole 16-lane vectors, and cumulative
    /// frequencies that fit a signed 16-bit lane (`tot <= MAX_TOT`).
    #[cfg(target_arch = "x86_64")]
    const VECTORIZABLE: bool = N > 0 && N.is_multiple_of(16) && N <= Self::MAX_TOT as usize;

    /// `sum(freq[..sym])` as a masked sum over the whole table, so the cost does
    /// not depend on `sym` and there is no loop exit to mispredict.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[inline]
    fn cum_avx2(&self, sym: usize) -> u32 {
        use core::arch::x86_64::*;
        let below = _mm256_set1_epi16(sym as i16);
        let step = _mm256_set1_epi16(16);
        let ones = _mm256_set1_epi16(1);
        let mut idx = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        let mut acc = _mm256_setzero_si256();
        for chunk in self.freq.as_chunks::<16>().0 {
            // SAFETY: `chunk` is 16 `u16`s, exactly one unaligned 256-bit load.
            let f = unsafe { _mm256_loadu_si256(chunk.as_ptr().cast()) };
            let keep = _mm256_cmpgt_epi16(below, idx);
            // Frequencies stay below 2^15, so the signed widening is exact.
            let pairs = _mm256_madd_epi16(_mm256_and_si256(f, keep), ones);
            acc = _mm256_add_epi32(acc, pairs);
            idx = _mm256_add_epi16(idx, step);
        }
        let s = _mm_add_epi32(
            _mm256_castsi256_si128(acc),
            _mm256_extracti128_si256::<1>(acc),
        );
        let s = _mm_add_epi32(s, _mm_shuffle_epi32::<0b00_00_11_10>(s));
        let s = _mm_add_epi32(s, _mm_shuffle_epi32::<0b00_00_00_01>(s));
        _mm_cvtsi128_si32(s) as u32
    }

    /// The symbol whose interval holds `target`, and that interval's start, from
    /// a vector prefix sum over the frequency table. Requires `target < tot`.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[inline]
    fn find_avx2(&self, target: u32) -> (usize, u32) {
        use core::arch::x86_64::*;
        debug_assert!(target < self.tot && self.tot <= Self::MAX_TOT);
        let mut starts = [0u16; N];
        let want = _mm256_set1_epi16(target as i16);
        // Bytes 14..16 of a 128-bit lane, broadcast: that lane's last sum.
        let last = _mm_set1_epi16(0x0F0E);
        let mut base = _mm256_setzero_si256();
        let mut sym = 0usize;
        let chunks = self.freq.as_chunks::<16>().0;
        for (chunk, out) in chunks.iter().zip(starts.as_chunks_mut::<16>().0) {
            // SAFETY: `chunk` is 16 `u16`s, exactly one unaligned 256-bit load.
            let f = unsafe { _mm256_loadu_si256(chunk.as_ptr().cast()) };
            // Prefix sum within each 128-bit lane, then carry the low lane's
            // total into the high lane and the earlier chunks' total into both.
            let mut end = _mm256_add_epi16(f, _mm256_slli_si256::<2>(f));
            end = _mm256_add_epi16(end, _mm256_slli_si256::<4>(end));
            end = _mm256_add_epi16(end, _mm256_slli_si256::<8>(end));
            let carry = _mm_shuffle_epi8(_mm256_castsi256_si128(end), last);
            end = _mm256_add_epi16(
                end,
                _mm256_inserti128_si256::<1>(_mm256_setzero_si256(), carry),
            );
            end = _mm256_add_epi16(end, base);
            base =
                _mm256_broadcastw_epi16(_mm_shuffle_epi8(_mm256_extracti128_si256::<1>(end), last));
            // SAFETY: `out` is 16 `u16`s, exactly one unaligned 256-bit store.
            unsafe { _mm256_storeu_si256(out.as_mut_ptr().cast(), _mm256_sub_epi16(end, f)) };
            // Interval ends are non-decreasing, so the symbol index is the number
            // of ends at or below the target.
            let past = _mm256_movemask_epi8(_mm256_cmpgt_epi16(end, want)) as u32;
            sym += (past.count_zeros() / 2) as usize;
        }
        (sym, u32::from(starts[sym]))
    }

    #[inline]
    fn update(&mut self, sym: usize) {
        self.freq[sym] += Self::STEP;
        self.tot += u32::from(Self::STEP);
        if self.tot > Self::MAX_TOT {
            let mut t = 0u32;
            for f in &mut self.freq {
                *f = (*f + 1) >> 1; // halve, keep >= 1
                t += u32::from(*f);
            }
            self.tot = t;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn roundtrip<const N: usize>(data: &[usize]) {
        let mut enc = Encoder::new();
        let mut m = SimpleModel::<N>::new();
        for &s in data {
            assert!(s < N);
            m.encode(&mut enc, s);
        }
        let bytes = enc.finish();

        let mut dec = Decoder::new(&bytes);
        let mut m = SimpleModel::<N>::new();
        let out: Vec<usize> = (0..data.len()).map(|_| m.decode(&mut dec)).collect();
        assert_eq!(out, data, "range-coder round-trip mismatch");
        // Decoders refuse a stream that overruns, so a valid one must end exactly here.
        assert_eq!(dec.pos, bytes.len());
        assert!(!dec.overrun());

        let mut dec = Decoder::new(&bytes[..bytes.len() - 1]);
        let mut m = SimpleModel::<N>::new();
        for _ in data {
            m.decode(&mut dec);
        }
        assert!(dec.overrun());
    }

    /// What `overrun` is for: past the end, a model takes thousands of symbols a byte.
    #[test]
    fn a_stream_that_claims_too_much_overruns_soon() {
        for wire in [&[][..], &[0; 4], &[0xff; 4], &[0x5a; 40]] {
            let mut dec = Decoder::new(wire);
            let mut m = SimpleModel::<4>::new();
            let mut n = 0;
            while !dec.overrun() {
                m.decode(&mut dec);
                n += 1;
            }
            assert!(n <= 12_000 * (wire.len() + 1), "{n} symbols");
        }
    }

    #[test]
    fn roundtrip_empty() {
        roundtrip::<4>(&[]);
    }

    #[test]
    fn roundtrip_single() {
        roundtrip::<8>(&[5]);
    }

    #[test]
    fn roundtrip_binary_skewed() {
        // Mostly zeros: should compress and round-trip.
        let mut data = vec![0usize; 10_000];
        for i in (0..data.len()).step_by(97) {
            data[i] = 1;
        }
        roundtrip::<2>(&data);
    }

    #[test]
    fn encode_frozen_is_read_only_and_decodable() {
        // Train a model, then code the same stream twice through the frozen
        // path: byte-identical outputs prove the state never moves. A manual
        // frozen decode (same fixed frequencies) must invert the stream.
        let mut m = SimpleModel::<8>::new();
        {
            let mut enc = Encoder::new();
            for s in [0usize, 1, 0, 2, 0, 0, 3, 0, 1, 0, 0, 5] {
                m.encode(&mut enc, s); // training pass (adaptive)
            }
            let _ = enc.finish();
        }
        let data = [0usize, 3, 1, 0, 7, 2, 0, 0, 4, 1];
        let coded = |m: &SimpleModel<8>| {
            let mut enc = Encoder::new();
            for &s in &data {
                m.encode_frozen(&mut enc, s);
            }
            enc.finish()
        };
        let a = coded(&m);
        let b = coded(&m);
        assert_eq!(a, b, "a frozen pass must not change the model");

        let mut dec = Decoder::new(&a);
        let out: Vec<usize> = (0..data.len())
            .map(|_| {
                let target = dec.freq(m.tot);
                let (mut cum, mut sym) = (0u32, 0usize);
                while sym + 1 < 8 && cum + u32::from(m.freq[sym]) <= target {
                    cum += u32::from(m.freq[sym]);
                    sym += 1;
                }
                dec.decode(cum, u32::from(m.freq[sym]));
                sym
            })
            .collect();
        assert_eq!(out, data, "frozen round-trip mismatch");
    }

    /// A corrupt stream can yield a target at or past `tot` (the slack left by
    /// `range / tot`). With phantom symbols in the model that must still resolve
    /// to a live symbol: a zero-width interval would leave the coder with
    /// `range == 0` and spin its renormalization forever.
    #[test]
    fn hostile_target_never_picks_a_phantom_symbol() {
        let mut dec = Decoder::new(&[0xff; 64]);
        let mut m = SimpleModel::<64>::with_active(41);
        for _ in 0..1000 {
            assert!(m.decode(&mut dec) < 41);
        }
    }

    #[test]
    fn skewed_compresses() {
        let data = vec![0usize; 100_000];
        let mut enc = Encoder::new();
        let mut m = SimpleModel::<4>::new();
        for &s in &data {
            m.encode(&mut enc, s);
        }
        let bytes = enc.finish();
        // 100k near-deterministic symbols should be tiny.
        assert!(
            bytes.len() < 200,
            "expected strong compression, got {}",
            bytes.len()
        );
    }

    #[cfg(target_arch = "x86_64")]
    fn assert_same_state<const N: usize>(
        a: (&SimpleModel<N>, &Decoder<'_>),
        b: (&SimpleModel<N>, &Decoder<'_>),
    ) {
        assert_eq!((a.0.freq, a.0.tot), (b.0.freq, b.0.tot), "model state");
        let coder = |d: &Decoder<'_>| (d.low, d.range, d.code, d.pos);
        assert_eq!(coder(a.1), coder(b.1), "coder state");
    }

    /// Scalar and AVX2 must agree on the encoded bytes for `data`, and on every
    /// decoded symbol and all state for `wire`, whether or not it is a valid
    /// stream.
    #[cfg(target_arch = "x86_64")]
    fn check_avx2<const N: usize>(active: usize, data: &[usize], wire: &[u8]) {
        if !std::is_x86_feature_detected!("avx2") {
            eprintln!("skipping: no AVX2");
            return;
        }
        let (mut es, mut ev) = (Encoder::new(), Encoder::new());
        let mut ms = SimpleModel::<N>::with_active(active);
        let mut mv = ms.clone();
        for &s in data {
            ms.encode(&mut es, s % active);
            // SAFETY: AVX2 was detected above.
            unsafe { mv.encode_avx2(&mut ev, s % active) };
        }
        let bytes = es.finish();
        assert_eq!(bytes, ev.finish(), "N={N} active={active}: encoded bytes");

        for (src, n) in [(bytes.as_slice(), data.len()), (wire, 2000)] {
            let (mut ds, mut dv) = (Decoder::new(src), Decoder::new(src));
            let mut ms = SimpleModel::<N>::with_active(active);
            let mut mv = ms.clone();
            for _ in 0..n {
                let s = ms.decode(&mut ds);
                // SAFETY: AVX2 was detected above.
                let v = unsafe { mv.decode_avx2(&mut dv) };
                assert!(s < active);
                assert_eq!(s, v, "N={N} active={active}: decoded symbol");
                assert_same_state((&ms, &ds), (&mv, &dv));
            }
        }
    }

    /// Every target of evolving models, including the last one before `tot`.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn avx2_lookups_match_scalar_exhaustively() {
        fn check<const N: usize>(active: usize) {
            let mut m = SimpleModel::<N>::with_active(active);
            let mut x = 0x9E37_79B9u32;
            for _ in 0..1500 {
                x ^= x << 13;
                x ^= x >> 17;
                x ^= x << 5;
                m.update((x >> 8) as usize % if x & 7 < 5 { active.min(4) } else { active });
                let (mut sym, mut cum) = (0usize, 0u32);
                for target in 0..m.tot {
                    while cum + u32::from(m.freq[sym]) <= target {
                        cum += u32::from(m.freq[sym]);
                        sym += 1;
                    }
                    // SAFETY: the caller checked for AVX2.
                    assert_eq!(unsafe { m.find_avx2(target) }, (sym, cum));
                }
                for sym in 0..N {
                    let want: u32 = m.freq[..sym].iter().map(|&f| u32::from(f)).sum();
                    // SAFETY: the caller checked for AVX2.
                    assert_eq!(unsafe { m.cum_avx2(sym) }, want);
                }
            }
        }
        if !std::is_x86_feature_detected!("avx2") {
            eprintln!("skipping: no AVX2");
            return;
        }
        check::<16>(16);
        check::<16>(9);
        check::<32>(20);
        check::<64>(41);
        check::<64>(64);
    }

    proptest::proptest! {
        #[cfg(target_arch = "x86_64")]
        #[test]
        fn avx2_matches_scalar(
            data in proptest::collection::vec(0usize..256, 0..3000),
            wire in proptest::collection::vec(proptest::num::u8::ANY, 0..256),
            active in 1usize..=256,
        ) {
            check_avx2::<4>(active.min(4), &data, &wire);
            check_avx2::<16>((active - 1) % 16 + 1, &data, &wire);
            check_avx2::<32>((active - 1) % 32 + 1, &data, &wire);
            check_avx2::<64>((active - 1) % 64 + 1, &data, &wire);
            check_avx2::<94>((active - 1) % 94 + 1, &data, &wire);
            check_avx2::<256>(active, &data, &wire);
        }

        /// Saturated 0xff / 0x00 runs drive the target into the slack past `tot`,
        /// which uniform garbage rarely reaches.
        #[cfg(target_arch = "x86_64")]
        #[test]
        fn avx2_matches_scalar_on_saturated_streams(
            runs in proptest::collection::vec((proptest::bool::ANY, 1usize..32), 0..16),
            active in 1usize..=64,
        ) {
            let wire: Vec<u8> = runs
                .iter()
                .flat_map(|&(hi, n)| std::iter::repeat_n(if hi { 0xff } else { 0 }, n))
                .collect();
            check_avx2::<64>(active, &[], &wire);
        }

        /// Whatever is coded, the decoder takes exactly the bytes the encoder wrote.
        #[test]
        fn a_valid_stream_is_consumed_exactly(
            ops in proptest::collection::vec((1u32..=1 << 16, 0u32..1 << 16, 1u32..1 << 16), 0..2000),
        ) {
            // An interval out of `tot`, often a very likely one.
            let ops = ops.into_iter().map(|(tot, cum, freq)| {
                let cum = if freq % 2 == 0 { 0 } else { cum % tot };
                (cum, if cum == 0 { (tot - 1).max(1) } else { 1 + freq % (tot - cum) }, tot)
            });
            let ops: Vec<_> = ops.collect();
            let mut enc = Encoder::new();
            for &(cum, freq, tot) in &ops {
                enc.encode(cum, freq, tot);
            }
            let bytes = enc.finish();
            let mut dec = Decoder::new(&bytes);
            for &(cum, freq, tot) in &ops {
                let target = dec.freq(tot);
                proptest::prop_assert!(target >= cum && target - cum < freq);
                dec.decode(cum, freq);
                proptest::prop_assert!(!dec.overrun());
            }
            proptest::prop_assert_eq!(dec.pos, bytes.len());
        }

        /// `decode_bit` and `scale` are `freq` + `decode` without the divisions,
        /// for any bytes, valid stream or not.
        #[test]
        fn division_free_decodes_match_freq(
            wire in proptest::collection::vec(
                proptest::prop_oneof![proptest::num::u8::ANY, proptest::strategy::Just(0xff)],
                0..256,
            ),
            splits in proptest::collection::vec(1u32..4096, 1..1000),
        ) {
            let (mut a, mut b, mut c) =
                (Decoder::new(&wire), Decoder::new(&wire), Decoder::new(&wire));
            for p in splits {
                let one = a.freq(4096) < p;
                if one { a.decode(0, p) } else { a.decode(p, 4096 - p) }
                proptest::prop_assert_eq!(b.decode_bit(p, 12), u32::from(one));
                let (unit, offset) = c.scale(4096);
                proptest::prop_assert_eq!(offset < p * unit, one);
                if one { c.decode(0, p) } else { c.decode(p, 4096 - p) }
                for d in [&b, &c] {
                    proptest::prop_assert_eq!(
                        (a.low, a.range, a.code, a.pos),
                        (d.low, d.range, d.code, d.pos)
                    );
                }
            }
        }

        #[test]
        fn roundtrip_arbitrary(data in proptest::collection::vec(0usize..64, 0..5000)) {
            roundtrip::<64>(&data);
        }

        #[test]
        fn roundtrip_full_alphabet(data in proptest::collection::vec(0usize..256, 0..3000)) {
            roundtrip::<256>(&data);
        }

        /// Arbitrary bytes — never a valid encoding — must never panic or abort
        /// the decoder; a `Decoder` built over garbage and driven through a
        /// bounded number of `SimpleModel` decodes only ever yields (meaningless)
        /// in-range symbols. `next_byte` reads past the buffer as zeros, so there
        /// is no length header and no allocation to bound; the guard is that the
        /// coder never overruns, divides by zero, or indexes out of range.
        #[test]
        fn decode_never_aborts_on_garbage(bytes in proptest::collection::vec(0u8..=255, 0..256)) {
            let mut dec = Decoder::new(&bytes);
            let mut m = SimpleModel::<64>::new();
            for _ in 0..1000 {
                let sym = m.decode(&mut dec);
                proptest::prop_assert!(sym < 64);
            }
        }
    }
}
