//! The NEON half of the transposes in `lanes.rs`, and the table lookup of the
//! NEON coder.
//!
//! NEON is part of every aarch64 target this crate builds for (the standard
//! library needs it); see `neon.rs`.

use std::arch::aarch64::*;

use super::{Map, ToBases, ToRoles, ToValues, Wide};
use crate::{LANES, SIG};

/// The vector form of a [`Map`].
pub(crate) trait VecMap: Map {
    /// Thirty-two bytes at once.
    ///
    /// # Safety
    /// NEON must be enabled where this is inlined.
    unsafe fn vec(&mut self, x: [uint8x16_t; 2]) -> [uint8x16_t; 2];
}

/// A sixteen-byte array as a vector.
#[target_feature(enable = "neon")]
#[inline]
fn load(t: &[u8; 16]) -> uint8x16_t {
    // SAFETY: the reference is to 16 readable bytes.
    unsafe { vld1q_u8(t.as_ptr()) }
}

/// Fold each of `x` into the running bytewise minimum or maximum kept in `acc`.
#[target_feature(enable = "neon")]
#[inline]
fn fold(acc: &mut [u8; 32], x: &[uint8x16_t; 2], f: impl Fn(uint8x16_t, uint8x16_t) -> uint8x16_t) {
    for (a, &v) in acc.as_chunks_mut::<16>().0.iter_mut().zip(x) {
        let r = f(load(a), v);
        // SAFETY: the reference is to 16 writable bytes.
        unsafe { vst1q_u8(a.as_mut_ptr(), r) };
    }
}

impl VecMap for ToRoles {
    #[inline(always)]
    unsafe fn vec(&mut self, x: [uint8x16_t; 2]) -> [uint8x16_t; 2] {
        // SAFETY: NEON is the caller's contract.
        unsafe {
            let (lo, hi, role_of) = (load(&self.lo), load(&self.hi), load(&self.role_of));
            let mask = x.map(|x| {
                let low = vandq_u8(x, vdupq_n_u8(0x0F));
                vandq_u8(vqtbl1q_u8(lo, low), vqtbl1q_u8(hi, vshrq_n_u8::<4>(x)))
            });
            fold(&mut self.min, &mask, |a, b| vminq_u8(a, b));
            mask.map(|m| vqtbl1q_u8(role_of, m))
        }
    }
}

impl VecMap for ToBases {
    #[inline(always)]
    unsafe fn vec(&mut self, x: [uint8x16_t; 2]) -> [uint8x16_t; 2] {
        // SAFETY: NEON is the caller's contract.
        unsafe {
            // By low nibble: the capital with that nibble (none: 0xFF), and its code.
            const LETTER: [u8; 16] = [
                0xFF, b'A', 0xFF, b'C', b'T', 0xFF, 0xFF, b'G', 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF,
                0xFF, 0xFF,
            ];
            const CODE: [u8; 16] = [4, 0, 4, 1, 3, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4];
            let (letter, code) = (load(&LETTER), load(&CODE));
            x.map(|x| {
                let low = vandq_u8(x, vdupq_n_u8(0x0F));
                // Clearing bit 5 folds a lower-case letter onto its capital, and nothing
                // else onto a capital; with bit 5 clear a byte is never 0xFF.
                let upper = vandq_u8(x, vdupq_n_u8(0xDF));
                let is_base = vceqq_u8(upper, vqtbl1q_u8(letter, low));
                vbslq_u8(is_base, vqtbl1q_u8(code, low), vdupq_n_u8(4))
            })
        }
    }
}

impl VecMap for ToValues {
    #[inline(always)]
    unsafe fn vec(&mut self, x: [uint8x16_t; 2]) -> [uint8x16_t; 2] {
        // SAFETY: NEON is the caller's contract.
        unsafe {
            fold(&mut self.maxv, &x, |a, b| vmaxq_u8(a, b));
            let vals = load(&self.vals);
            x.map(|x| vqtbl1q_u8(vals, x))
        }
    }
}

/// Two 8x8 byte transposes side by side, one in each half of the vectors: byte
/// `j` of row `i` changes places with byte `i` of row `j`. Its own inverse.
#[target_feature(enable = "neon")]
#[inline]
fn t8(r: [uint8x16_t; 8]) -> [uint8x16_t; 8] {
    let mut a = r;
    for i in [0, 2, 4, 6] {
        let (x, y) = (r[i], r[i + 1]);
        (a[i], a[i + 1]) = (vtrn1q_u8(x, y), vtrn2q_u8(x, y));
    }
    let mut b = a;
    for i in [0, 1, 4, 5] {
        let (x, y) = (vreinterpretq_u16_u8(a[i]), vreinterpretq_u16_u8(a[i + 2]));
        b[i] = vreinterpretq_u8_u16(vtrn1q_u16(x, y));
        b[i + 2] = vreinterpretq_u8_u16(vtrn2q_u16(x, y));
    }
    let mut c = b;
    for i in 0..4 {
        let (x, y) = (vreinterpretq_u32_u8(b[i]), vreinterpretq_u32_u8(b[i + 4]));
        c[i] = vreinterpretq_u8_u32(vtrn1q_u32(x, y));
        c[i + 4] = vreinterpretq_u8_u32(vtrn2q_u32(x, y));
    }
    c
}

/// Eight positions, from `p` on, of the reads at `s + off[l]`: mapped, and written
/// to `d` as eight rows of sixteen lanes.
///
/// # Safety
/// Eight bytes must be readable at `s + off[l] + p` for every lane, and 128
/// writable at `d`.
#[target_feature(enable = "neon")]
#[inline]
pub(super) unsafe fn in8<M: VecMap>(
    s: *const u8,
    off: &[usize; LANES],
    p: usize,
    d: *mut u8,
    map: &mut M,
) {
    // SAFETY: the caller's contract; the eight stores are the 128 bytes at `d`.
    unsafe {
        // Lane l's positions in the low half of row l, lane l + 8's in the high half.
        let mut rows = [vdupq_n_u8(0); 8];
        for l in 0..8 {
            rows[l] = vcombine_u8(vld1_u8(s.add(off[l] + p)), vld1_u8(s.add(off[l + 8] + p)));
        }
        let rows = t8(rows);
        for i in [0, 2, 4, 6] {
            let x = map.vec([rows[i], rows[i + 1]]);
            vst1q_u8(d.add(i * LANES), x[0]);
            vst1q_u8(d.add((i + 1) * LANES), x[1]);
        }
    }
}

/// The reverse of [`in8`]: eight rows of sixteen lanes at `s`, mapped, out to
/// positions `p` to `p + 7` of the reads at `d + off[l]`.
///
/// # Safety
/// 128 bytes must be readable at `s`, and eight writable at `d + off[l] + p` for
/// every lane.
#[target_feature(enable = "neon")]
#[inline]
pub(super) unsafe fn out8<M: VecMap>(
    s: *const u8,
    d: *mut u8,
    off: &[usize; LANES],
    p: usize,
    map: &mut M,
) {
    // SAFETY: the caller's contract; the eight loads are the 128 bytes at `s`.
    unsafe {
        let mut rows = [vdupq_n_u8(0); 8];
        for i in [0, 2, 4, 6] {
            let x = [vld1q_u8(s.add(i * LANES)), vld1q_u8(s.add((i + 1) * LANES))];
            [rows[i], rows[i + 1]] = map.vec(x);
        }
        let rows = t8(rows);
        for l in 0..8 {
            vst1_u8(d.add(off[l] + p), vget_low_u8(rows[l]));
            vst1_u8(d.add(off[l + 8] + p), vget_high_u8(rows[l]));
        }
    }
}

/// Entries a sixteen-bit index can reach.
const REACH: usize = 1 << 16;

/// Sum each lane's six wide entries and look the first two fields up in the
/// sigmoid table: `pp[l]` gets P(top) in its low half and P(role 1) in its high
/// half, `s2[l]` the third field, which [`third`](super::third) looks up when a lane needs it.
///
/// Table `k`'s entry for lane `l` is at `base[k]` plus lane `l` of `g[k]`. No
/// table has more than fifteen index bits, so sixteen-bit lanes hold every digit,
/// and the part all lanes share goes in `base`. The lookups are checked: cutting
/// the table to what a sixteen-bit index can reach leaves one check for sixteen
/// lanes, and the mask on a field costs nothing where taking the field out of the
/// sum is a bit-field extract anyway.
#[target_feature(enable = "neon")]
#[inline]
pub(crate) fn lookup(
    wide: &Wide,
    base: &[usize; 6],
    g: &[[uint16x8_t; 2]; 6],
    pp: &mut [u32; LANES],
    s2: &mut [u16; LANES],
) {
    let from = |k: usize| -> &[u64; REACH] {
        match wide.0[base[k]..].first_chunk() {
            Some(t) => t,
            None => unreachable!("every base is REACH below the table's end"),
        }
    };
    let t = [from(0), from(1), from(2), from(3), from(4), from(5)];
    // Four indexes to a word, so that a load brings four of them.
    let mut gi = [[0u64; LANES / 4]; 6];
    for (w, g) in gi.iter_mut().zip(g) {
        // SAFETY: `w` is 32 writable bytes.
        unsafe {
            vst1q_u64(w.as_mut_ptr(), vreinterpretq_u64_u16(g[0]));
            vst1q_u64(w.as_mut_ptr().add(2), vreinterpretq_u64_u16(g[1]));
        }
    }
    let sig = |f: u64| u32::from(SIG[(f & 0x7FF) as usize]);
    for c in 0..LANES / 4 {
        let w: [u64; 6] = std::array::from_fn(|k| gi[k][c]);
        for j in 0..4 {
            let r = |k: usize| t[k][usize::from((w[k] >> (16 * j)) as u16)];
            let s = r(0) + r(1) + r(2) + r(3) + r(4) + r(5);
            pp[4 * c + j] = sig(s) | sig(s >> 16) << 16;
            s2[4 * c + j] = (s >> 32) as u16;
        }
    }
}

/// [`VecMap::vec`] on arrays, for tests.
#[cfg(test)]
#[target_feature(enable = "neon")]
pub(super) fn through<M: VecMap>(map: &mut M, x: &[u8; 32]) -> [u8; 32] {
    let mut y = [0; 32];
    // SAFETY: NEON is enabled here; `y` is 32 writable bytes.
    unsafe {
        let v = map.vec([
            load(x.first_chunk().unwrap()),
            load(x.last_chunk().unwrap()),
        ]);
        vst1q_u8(y.as_mut_ptr(), v[0]);
        vst1q_u8(y.as_mut_ptr().add(16), v[1]);
    }
    y
}
