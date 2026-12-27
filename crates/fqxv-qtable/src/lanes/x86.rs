//! The AVX2 half of the transposes in `lanes.rs`: what both x86 coders use.

use std::arch::x86_64::*;

use super::{Map, ToBases, ToRoles, ToValues};
use crate::LANES;

/// The vector form of a [`Map`].
pub(crate) trait VecMap: Map {
    /// Thirty-two bytes at once.
    ///
    /// # Safety
    /// AVX2 must be enabled where this is inlined.
    unsafe fn vec(&mut self, x: __m256i) -> __m256i;
}

/// A sixteen-entry table for `pshufb`, the same in both halves of the vector.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn table16(t: &[u8; 16]) -> __m256i {
    // SAFETY: AVX2 is the caller's contract; the reference is to 16 readable bytes.
    unsafe { _mm256_broadcastsi128_si256(_mm_loadu_si128(t.as_ptr().cast())) }
}

impl VecMap for ToRoles {
    #[inline(always)]
    unsafe fn vec(&mut self, x: __m256i) -> __m256i {
        // SAFETY: AVX2 is the caller's contract; the loads and the store are of this
        // struct's own arrays.
        unsafe {
            let nibble = _mm256_set1_epi8(0x0F);
            let low = _mm256_and_si256(x, nibble);
            let high = _mm256_and_si256(_mm256_srli_epi16::<4>(x), nibble);
            let mask = _mm256_and_si256(
                _mm256_shuffle_epi8(table16(&self.lo), low),
                _mm256_shuffle_epi8(table16(&self.hi), high),
            );
            let min = _mm256_min_epu8(_mm256_loadu_si256(self.min.as_ptr().cast()), mask);
            _mm256_storeu_si256(self.min.as_mut_ptr().cast(), min);
            _mm256_shuffle_epi8(table16(&self.role_of), mask)
        }
    }
}

impl VecMap for ToBases {
    #[inline(always)]
    unsafe fn vec(&mut self, x: __m256i) -> __m256i {
        // By low nibble: the capital with that nibble (none: 0xFF), and its code.
        const LETTER: [u8; 16] = [
            0xFF, b'A', 0xFF, b'C', b'T', 0xFF, 0xFF, b'G', 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
            0xFF, 0xFF,
        ];
        const CODE: [u8; 16] = [4, 0, 4, 1, 3, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4];
        // SAFETY: AVX2 is the caller's contract.
        unsafe {
            let low = _mm256_and_si256(x, _mm256_set1_epi8(0x0F));
            // Clearing bit 5 folds a lower-case letter onto its capital, and nothing
            // else onto a capital; with bit 5 clear a byte is never 0xFF.
            let upper = _mm256_and_si256(x, _mm256_set1_epi8(0xDFu8 as i8));
            let is_base = _mm256_cmpeq_epi8(upper, _mm256_shuffle_epi8(table16(&LETTER), low));
            _mm256_blendv_epi8(
                _mm256_set1_epi8(4),
                _mm256_shuffle_epi8(table16(&CODE), low),
                is_base,
            )
        }
    }
}

impl VecMap for ToValues {
    #[inline(always)]
    unsafe fn vec(&mut self, x: __m256i) -> __m256i {
        // SAFETY: AVX2 is the caller's contract; the load and the store are of this
        // struct's own array.
        unsafe {
            let max = _mm256_max_epu8(_mm256_loadu_si256(self.maxv.as_ptr().cast()), x);
            _mm256_storeu_si256(self.maxv.as_mut_ptr().cast(), max);
            _mm256_shuffle_epi8(table16(&self.vals), x)
        }
    }
}

/// Transpose eight 8-byte rows: `r[i]` holds row `i` in its low half; output
/// `j` holds column `2j` in its low half and column `2j + 1` in its high half.
///
/// # Safety
/// AVX2 (so that the SSE2 operations here get the encoding of their callers).
#[inline(always)]
unsafe fn t8(r: [__m128i; 8]) -> [__m128i; 4] {
    // SAFETY: AVX2 is the caller's contract; no memory is touched.
    unsafe {
        let (t0, t1, t2, t3) = (
            _mm_unpacklo_epi8(r[0], r[1]),
            _mm_unpacklo_epi8(r[2], r[3]),
            _mm_unpacklo_epi8(r[4], r[5]),
            _mm_unpacklo_epi8(r[6], r[7]),
        );
        let (u0, u1, u2, u3) = (
            _mm_unpacklo_epi16(t0, t1),
            _mm_unpackhi_epi16(t0, t1),
            _mm_unpacklo_epi16(t2, t3),
            _mm_unpackhi_epi16(t2, t3),
        );
        [
            _mm_unpacklo_epi32(u0, u2),
            _mm_unpackhi_epi32(u0, u2),
            _mm_unpacklo_epi32(u1, u3),
            _mm_unpackhi_epi32(u1, u3),
        ]
    }
}

/// Eight positions, from `p` on, of the reads at `s + off[l]`: mapped, and written
/// to `d` as eight rows of sixteen lanes.
///
/// # Safety
/// AVX2; eight bytes must be readable at `s + off[l] + p` for every lane, and
/// 128 writable at `d`.
#[inline(always)]
pub(super) unsafe fn in8<M: VecMap>(
    s: *const u8,
    off: &[usize; LANES],
    p: usize,
    d: *mut u8,
    map: &mut M,
) {
    // SAFETY: the caller's contract; the four stores are the 128 bytes at `d`.
    unsafe {
        let mut rows = [_mm_setzero_si128(); LANES];
        for l in 0..LANES {
            rows[l] = _mm_loadl_epi64(s.add(off[l] + p).cast());
        }
        let c0 = t8([
            rows[0], rows[1], rows[2], rows[3], rows[4], rows[5], rows[6], rows[7],
        ]);
        let c1 = t8([
            rows[8], rows[9], rows[10], rows[11], rows[12], rows[13], rows[14], rows[15],
        ]);
        for j in 0..4 {
            // Sixteen lanes of position p + 2j, then of the position after it.
            let even = _mm_unpacklo_epi64(c0[j], c1[j]);
            let odd = _mm_unpackhi_epi64(c0[j], c1[j]);
            let x = map.vec(_mm256_set_m128i(odd, even));
            _mm256_storeu_si256(d.add(2 * j * LANES).cast(), x);
        }
    }
}

/// The reverse of [`in8`]: eight rows of sixteen lanes at `s`, mapped, out to
/// positions `p` to `p + 7` of the reads at `d + off[l]`.
///
/// # Safety
/// AVX2; 128 bytes must be readable at `s`, and eight writable at `d + off[l] + p`
/// for every lane.
#[inline(always)]
pub(super) unsafe fn out8<M: VecMap>(
    s: *const u8,
    d: *mut u8,
    off: &[usize; LANES],
    p: usize,
    map: &mut M,
) {
    // SAFETY: the caller's contract; the four loads are the 128 bytes at `s`.
    unsafe {
        // Row i: the sixteen lanes of position p + i. `low` has lanes 0 to 7 in
        // each row's low half, `high` lanes 8 to 15.
        let mut low = [_mm_setzero_si128(); 8];
        let mut high = low;
        for i in 0..4 {
            let pair = map.vec(_mm256_loadu_si256(s.add(2 * i * LANES).cast()));
            low[2 * i] = _mm256_castsi256_si128(pair);
            low[2 * i + 1] = _mm256_extracti128_si256::<1>(pair);
            high[2 * i] = _mm_unpackhi_epi64(low[2 * i], low[2 * i]);
            high[2 * i + 1] = _mm_unpackhi_epi64(low[2 * i + 1], low[2 * i + 1]);
        }
        let (c0, c1) = (t8(low), t8(high));
        for j in 0..4 {
            _mm_storel_epi64(d.add(off[2 * j] + p).cast(), c0[j]);
            _mm_storel_epi64(
                d.add(off[2 * j + 1] + p).cast(),
                _mm_unpackhi_epi64(c0[j], c0[j]),
            );
            _mm_storel_epi64(d.add(off[8 + 2 * j] + p).cast(), c1[j]);
            _mm_storel_epi64(
                d.add(off[9 + 2 * j] + p).cast(),
                _mm_unpackhi_epi64(c1[j], c1[j]),
            );
        }
    }
}

/// [`VecMap::vec`] on arrays, for tests.
#[cfg(test)]
#[target_feature(enable = "avx2")]
pub(super) fn through<M: VecMap>(map: &mut M, x: &[u8; 32]) -> [u8; 32] {
    let mut out = [0; 32];
    // SAFETY: AVX2 is enabled here; both arrays are 32 bytes.
    unsafe {
        let y = map.vec(_mm256_loadu_si256(x.as_ptr().cast()));
        _mm256_storeu_si256(out.as_mut_ptr().cast(), y);
    }
    out
}
