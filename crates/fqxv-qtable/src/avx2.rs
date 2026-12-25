//! The AVX2 coder: every step runs on the two eight-lane halves in turn.
//!
//! Byte-identical to the scalar coder in `coder.rs`, which is the specification;
//! `lanes.rs` has what this shares with the AVX-512 coder. A round takes the low
//! half's stream words first and then the high half's, which is lane order; the
//! encoder, writing backwards, does the high half first. Where AVX-512 expands
//! and compresses under a mask, this permutes through a 256-entry table. Table
//! rows are read with plain scalar loads, as there.
//!
//! The helpers are `#[inline(always)]` functions without `#[target_feature]`
//! (the two cannot be combined), so they are `unsafe` and state "AVX2" as a
//! requirement: they must only be inlined into the `#[target_feature]`
//! functions of this file.

use std::arch::x86_64::*;

use crate::coder::{HEADER, head};
use crate::lanes::{
    Back, Batch, Block, Mate, PAD, Row, STREAM_PAD, Scratch, ToRoles, ToValues, WIDE_LEN, Wide,
    bases_in, finish, lookup, padded, roles_in, third, values_out, wide_base,
};
use crate::{Error, LANES, LEVELS, NONE, ONE, Reads, Result, SCALE, SETS, Table};

/// Lanes in a half.
const H: usize = LANES / 2;
/// The two halves of a sixteen-lane value.
type V2 = [__m256i; 2];

const M: i32 = ONE as i32;
const NONE_V: i32 = NONE as i32;
const SHIFT: i32 = SCALE as i32;

/// For each mask of lanes that take a word: which of the loaded words each lane gets.
static EXPAND: [[i32; H]; 256] = {
    let mut t = [[0; H]; 256];
    let mut m = 0;
    while m < 256 {
        let (mut l, mut k) = (0, 0);
        while l < H {
            t[m][l] = k;
            if (m >> l) & 1 == 1 {
                k += 1;
            }
            l += 1;
        }
        m += 1;
    }
    t
};

/// For each mask of lanes that give a word: the permutation that packs those
/// lanes, in order, into the top of the vector.
static PACK_HIGH: [[i32; H]; 256] = {
    let mut t = [[0; H]; 256];
    let mut m = 0;
    while m < 256 {
        let c = (m as u32).count_ones() as usize;
        let (mut l, mut j) = (0, 0);
        while l < H {
            if (m >> l) & 1 == 1 {
                t[m][H - c + j] = l as i32;
                j += 1;
            }
            l += 1;
        }
        m += 1;
    }
    t
};

/// Half `h` of the lanes' bytes at position `pos` of a transposed buffer, widened.
///
/// # Safety
/// AVX2, and `base` must be readable for 16 bytes from byte `pos * 16`.
#[inline(always)]
unsafe fn ld(base: *const u8, pos: usize, h: usize) -> __m256i {
    // SAFETY: the caller's contract; the load is 8 bytes inside those 16.
    unsafe { _mm256_cvtepu8_epi32(_mm_loadl_epi64(base.add(pos * LANES + h * H).cast())) }
}

/// Store half `h` of the lanes' low bytes at position `pos` of a transposed buffer.
///
/// # Safety
/// AVX2, and `base` must be writable for 16 bytes from byte `pos * 16`.
#[inline(always)]
unsafe fn st(base: *mut u8, pos: usize, h: usize, v: __m256i) {
    // SAFETY: the caller's contract; the store is 8 bytes inside those 16.
    unsafe {
        let low_bytes = _mm256_setr_epi8(
            0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 4, 8, 12, -1, -1, -1,
            -1, -1, -1, -1, -1, -1, -1, -1, -1,
        );
        let b = _mm256_shuffle_epi8(v, low_bytes);
        let eight = _mm_unpacklo_epi32(_mm256_castsi256_si128(b), _mm256_extracti128_si256::<1>(b));
        _mm_storel_epi64(base.add(pos * LANES + h * H).cast(), eight);
    }
}

/// Load both halves of a row.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn row(r: &[u32; LANES]) -> V2 {
    // SAFETY: the reference is to 64 readable bytes.
    unsafe {
        [
            _mm256_loadu_si256(r.as_ptr().cast()),
            _mm256_loadu_si256(r.as_ptr().add(H).cast()),
        ]
    }
}

/// Store both halves of a row.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn set_row(r: &mut [u32; LANES], v: &V2) {
    // SAFETY: the reference is to 64 writable bytes.
    unsafe {
        _mm256_storeu_si256(r.as_mut_ptr().cast(), v[0]);
        _mm256_storeu_si256(r.as_mut_ptr().add(H).cast(), v[1]);
    }
}

/// OR.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn or(a: __m256i, b: __m256i) -> __m256i {
    // SAFETY: AVX2 is the caller's contract.
    unsafe { _mm256_or_si256(a, b) }
}

/// Each lane shifted left by `N` bits.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn shl<const N: i32>(a: __m256i) -> __m256i {
    // SAFETY: AVX2 is the caller's contract.
    unsafe { _mm256_slli_epi32::<N>(a) }
}

/// Whether any lane of either half is set (lanes are all-ones or zero).
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn any(a: &V2) -> bool {
    // SAFETY: AVX2 is the caller's contract.
    unsafe { _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_or_si256(a[0], a[1]))) != 0 }
}

/// In each lane, minus how many of `ks` the count `c` exceeds.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn minus_count_above<const N: usize>(c: __m256i, ks: [i32; N]) -> __m256i {
    // SAFETY: AVX2 is the caller's contract; no memory is touched.
    unsafe {
        let mut s = _mm256_setzero_si256();
        for k in ks {
            s = _mm256_add_epi32(s, _mm256_cmpgt_epi32(c, _mm256_set1_epi32(k)));
        }
        s
    }
}

/// `coder::bucket` of each lane's count, shifted to its place in a wide index.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn bucket3(c: __m256i) -> __m256i {
    // SAFETY: AVX2 is the caller's contract.
    unsafe {
        let minus = minus_count_above(c, [0, 1, 2, 4, 8]);
        shl::<3>(_mm256_sub_epi32(_mm256_setzero_si256(), minus))
    }
}

/// `coder::mate_bucket` of each lane's count.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn mbucket(c: __m256i) -> __m256i {
    // SAFETY: AVX2 is the caller's contract.
    unsafe { _mm256_sub_epi32(_mm256_setzero_si256(), minus_count_above(c, [0, 3, 9])) }
}

/// Wide-table indexes: table `k` at level `lv`, plus the digits that are the
/// same in every lane (`low`), plus each lane's own.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn at(k: usize, lv: usize, low: i32, digits: __m256i) -> __m256i {
    // SAFETY: AVX2 is the caller's contract.
    unsafe { _mm256_add_epi32(_mm256_set1_epi32(wide_base(k, lv) + low), digits) }
}

/// The transposed buffers a context reads: this read's roles, read 1's roles
/// when this is read 2, and this read's base codes.
#[derive(Clone, Copy)]
struct Bufs {
    q: *const u8,
    mq: Option<*const u8>,
    tb: *const u8,
}

/// One level's view of [`Bufs`]: each pointer is to the lanes that position 0's
/// context reads, so that position `p`'s are `16 * p` bytes further on. Keeping
/// the six neighbours' addresses per level, rather than working them out at
/// every step, is worth a few percent.
#[derive(Clone, Copy)]
struct Level {
    lv: usize,
    /// This read's roles at `-s` and `+s`, `-3s` and `+3s`, `-5s` and `+5s`; at
    /// level 0, at -16, -32 and -48 (the right-hand three are not read there).
    l1: *const u8,
    r1: *const u8,
    l3: *const u8,
    r3: *const u8,
    l5: *const u8,
    r5: *const u8,
    /// Read 1's roles at the same position, when this is read 2.
    mq: Option<*const u8>,
    /// This read's base codes one position back; the position itself and the
    /// next one follow.
    before: *const u8,
}

impl Bufs {
    /// The view for level `lv`. Only forms addresses, with `wrapping_add`: at
    /// level 0 the right-hand ones can lie past a short buffer's end, and `idx6`
    /// never loads through them at that level.
    fn level(&self, lv: usize) -> Level {
        let q = |pos: usize| self.q.wrapping_add(pos * LANES);
        let s = if lv == 0 { 16 } else { LEVELS[lv].0 };
        let (l3, l5) = if lv == 0 {
            (2 * s, 3 * s)
        } else {
            (3 * s, 5 * s)
        };
        Level {
            lv,
            l1: q(PAD - s),
            r1: q(PAD + s),
            l3: q(PAD - l3),
            r3: q(PAD + 3 * s),
            l5: q(PAD - l5),
            r5: q(PAD + 5 * s),
            mq: self.mq.map(|m| m.wrapping_add(PAD * LANES)),
            before: self.tb.wrapping_add((PAD - 1) * LANES),
        }
    }
}
const _: () = assert!(PAD >= 48 && 5 * LEVELS[1].0 < PAD);

/// The six wide-table indexes for position `p` of the level `v` views, for
/// half `h` of the lanes: `coder::rows` with every digit in its own bit field
/// (see `lanes::widen`). `bv3` is each lane's count bucket, already shifted by
/// 3; `mbv` each lane's mate bucket.
///
/// # Safety
/// AVX2, and `v` must be the view of buffers that hold position `p` with
/// [`PAD`] positions before it and after it: the neighbours read are at most 48
/// back (level 0) and 5 * 8 ahead (level 1).
#[inline(always)]
unsafe fn idx6(v: &Level, p: usize, h: usize, bv3: __m256i, mbv: __m256i) -> [__m256i; 6] {
    // SAFETY: AVX2 is the caller's contract, and so is every position loaded:
    // each pointer of `v` is at most 48 positions before or 40 after position 0.
    unsafe {
        let lv = v.lv;
        // Left neighbour in bits 0-2, right neighbour in bits 3-5.
        let (lr1, lr3, lr5);
        if lv == 0 {
            let none = _mm256_set1_epi32(NONE_V << 3);
            lr1 = or(ld(v.l1, p, h), none);
            lr3 = or(ld(v.l3, p, h), none);
            lr5 = or(ld(v.l5, p, h), none);
        } else {
            lr1 = or(ld(v.l1, p, h), shl::<3>(ld(v.r1, p, h)));
            lr3 = or(ld(v.l3, p, h), shl::<3>(ld(v.r3, p, h)));
            lr5 = or(ld(v.l5, p, h), shl::<3>(ld(v.r5, p, h)));
        }
        let (mate, mqv) = match v.mq {
            Some(mq) => (1, ld(mq, p, h)),
            None => (0, _mm256_set1_epi32(NONE_V)),
        };
        // The base after in bits 0-2, the one before in 3-5, this one in 6-8.
        let tri = or(
            or(ld(v.before, p + 2, h), shl::<3>(ld(v.before, p, h))),
            shl::<6>(ld(v.before, p + 1, h)),
        );
        let cyc = (p / 4).min(63) as i32;
        [
            at(0, lv, mate, or(shl::<1>(lr1), shl::<7>(lr3))),
            at(
                1,
                lv,
                mate,
                or(or(shl::<1>(mqv), shl::<1>(bv3)), shl::<7>(lr1)),
            ),
            at(2, lv, mate + (cyc << 1), shl::<7>(lr1)),
            at(3, lv, 0, or(tri, shl::<9>(lr1))),
            at(4, lv, 0, or(or(mbv, shl::<2>(mqv)), shl::<5>(lr5))),
            at(5, lv, cyc / 8, or(bv3, shl::<6>(lr3))),
        ]
    }
}

/// One step's probabilities for eight lanes: P(top) in the low half of each
/// lane and P(role 1) in the high half; `s2` gets what [`third`] needs for
/// P(role 2). The table loads are scalar. (Inlined: here, unlike in the
/// AVX-512 coder, a call was the slower choice.)
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn probs(wide: &Wide, g: &[__m256i; 6], s2: &mut [u16; H]) -> __m256i {
    let mut gi = [[0u32; H]; 6];
    let mut pp = [0u32; H];
    // SAFETY: AVX2 is the caller's contract; each `gi[k]` and `pp` is 32 bytes.
    // Every index is masked below WIDE_LEN before `lookup` uses it. (The mask
    // changes no index that `idx6` built from valid digits; it is what makes the
    // unchecked loads safe whatever the buffers hold.)
    unsafe {
        let mask = _mm256_set1_epi32((WIDE_LEN - 1) as i32);
        for k in 0..6 {
            _mm256_storeu_si256(gi[k].as_mut_ptr().cast(), _mm256_and_si256(g[k], mask));
        }
        lookup(wide, &gi, &mut pp, s2);
        _mm256_loadu_si256(pp.as_ptr().cast())
    }
}

/// P(role 2) for both halves, from a step's third fields.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn third2(s2: &[u16; LANES]) -> V2 {
    // SAFETY: AVX2 is the caller's contract; the array is 64 bytes.
    unsafe { row(&third(s2)) }
}

/// The decoder's rANS states and word streams.
///
/// Invariant, set up by [`decode`] and kept by the check after every step:
/// `ptr[k] <= end[k]`, and [`STREAM_PAD`] bytes are readable from `end[k]`.
struct Dec {
    x: [V2; SETS],
    ptr: [*const u8; SETS],
    end: [*const u8; SETS],
}

impl Dec {
    /// Decode one decision in the `active` lanes of set `k`: `coder::take` for
    /// each of them, in lane order. Returns the lanes that said yes.
    ///
    /// # Safety
    /// AVX2, and 32 bytes must be readable at `self.ptr[k]`. Advances
    /// `self.ptr[k]` by at most 32.
    #[inline(always)]
    unsafe fn round(&mut self, k: usize, p: &V2, active: &V2) -> V2 {
        // SAFETY: AVX2 is the caller's contract. Each half loads 16 bytes at `ptr`
        // and advances it by at most 16, inside the 32 the caller promises. The
        // table index is a movemask of eight lanes: below 256.
        unsafe {
            let mut yes = [_mm256_setzero_si256(); 2];
            for h in 0..2 {
                let x = self.x[k][h];
                let slot = _mm256_and_si256(x, _mm256_set1_epi32(M - 1));
                let bit = _mm256_cmpgt_epi32(p[h], slot);
                let f = _mm256_blendv_epi8(_mm256_sub_epi32(_mm256_set1_epi32(M), p[h]), p[h], bit);
                let start = _mm256_andnot_si256(bit, p[h]);
                let nx = _mm256_sub_epi32(
                    _mm256_add_epi32(_mm256_mullo_epi32(f, _mm256_srli_epi32::<SHIFT>(x)), slot),
                    start,
                );
                let need = _mm256_and_si256(
                    _mm256_cmpeq_epi32(_mm256_srli_epi32::<16>(nx), _mm256_setzero_si256()),
                    active[h],
                );
                let m = _mm256_movemask_ps(_mm256_castsi256_ps(need)) as usize & 0xFF;
                // The stream's next words go, in order, to the lanes that need one.
                let w = _mm256_cvtepu16_epi32(_mm_loadu_si128(self.ptr[k].cast()));
                let idx = _mm256_loadu_si256(EXPAND[m].as_ptr().cast());
                let renormed = or(
                    _mm256_slli_epi32::<16>(nx),
                    _mm256_permutevar8x32_epi32(w, idx),
                );
                let nx = _mm256_blendv_epi8(nx, renormed, need);
                self.ptr[k] = self.ptr[k].add(2 * m.count_ones() as usize);
                self.x[k][h] = _mm256_blendv_epi8(x, nx, active[h]);
                yes[h] = _mm256_and_si256(bit, active[h]);
            }
            yes
        }
    }
}

/// One step for sixteen lanes: "top?" for the active lanes, then "role 1?" for
/// those that were not, then "role 2?" for the rest. Returns each lane's role,
/// or [`NONE`] for a lane without this position.
///
/// # Safety
/// AVX2, and 96 bytes must be readable at `d.ptr[k]`: [`Dec`]'s invariant gives that.
#[inline(always)]
unsafe fn dec_step(d: &mut Dec, k: usize, pr: &V2, active: &V2, s2: &[u16; LANES]) -> V2 {
    // SAFETY: AVX2 is the caller's contract; each of the three rounds loads at
    // most 32 bytes past `ptr` and advances it by at most 32, inside the 96 the
    // caller promises.
    unsafe {
        let mask = _mm256_set1_epi32(0xFFFF);
        let low = [_mm256_and_si256(pr[0], mask), _mm256_and_si256(pr[1], mask)];
        let top = d.round(k, &low, active);
        let rest = [
            _mm256_andnot_si256(top[0], active[0]),
            _mm256_andnot_si256(top[1], active[1]),
        ];
        let mut role = [_mm256_setzero_si256(); 2];
        if any(&rest) {
            let high = [
                _mm256_srli_epi32::<16>(pr[0]),
                _mm256_srli_epi32::<16>(pr[1]),
            ];
            let one = d.round(k, &high, &rest);
            let rest = [
                _mm256_andnot_si256(one[0], rest[0]),
                _mm256_andnot_si256(one[1], rest[1]),
            ];
            let mut two = [_mm256_setzero_si256(); 2];
            if any(&rest) {
                two = d.round(k, &third2(s2), &rest);
            }
            for h in 0..2 {
                role[h] = or(
                    or(
                        _mm256_and_si256(one[h], _mm256_set1_epi32(1)),
                        _mm256_and_si256(two[h], _mm256_set1_epi32(2)),
                    ),
                    _mm256_and_si256(_mm256_andnot_si256(two[h], rest[h]), _mm256_set1_epi32(3)),
                );
            }
        }
        let none = _mm256_set1_epi32(NONE_V);
        [
            _mm256_blendv_epi8(none, role[0], active[0]),
            _mm256_blendv_epi8(none, role[1], active[1]),
        ]
    }
}

/// Both halves of a batch's read lengths.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn lens2(lens: &[i32; LANES]) -> V2 {
    // SAFETY: the reference is to 64 readable bytes.
    unsafe {
        [
            _mm256_loadu_si256(lens.as_ptr().cast()),
            _mm256_loadu_si256(lens.as_ptr().add(H).cast()),
        ]
    }
}

/// The lanes of both halves that have position `p`.
///
/// # Safety
/// AVX2.
#[inline(always)]
unsafe fn has(lenv: &V2, p: usize) -> V2 {
    // SAFETY: AVX2 is the caller's contract.
    unsafe {
        let pv = _mm256_set1_epi32(p as i32);
        [
            _mm256_cmpgt_epi32(lenv[0], pv),
            _mm256_cmpgt_epi32(lenv[1], pv),
        ]
    }
}

/// One mate of a batch for [`dec_mate`]: transposed buffers of at least
/// `(maxlen + 2 * PAD) * 16` bytes.
struct DecPass<'a> {
    wide: &'a Wide,
    /// This read's roles: all [`NONE`] on entry, decoded on return.
    q: &'a mut [u8],
    /// Read 1's roles, when this is read 2.
    mq: Option<&'a [u8]>,
    tb: &'a [u8],
    lens: &'a [i32; LANES],
    maxlen: usize,
    /// Each lane's mate bucket.
    mbv: V2,
}

/// Decode one mate of a batch. Level 0 goes step by step, since each position's
/// context is the one before it; the other levels compute every probability of
/// the level first and then run the entropy decoder. Returns each lane's count
/// of non-top qualities.
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
fn dec_mate(
    c: &mut DecPass<'_>,
    d: &mut Dec,
    t: &mut usize,
    pa: &mut [Row],
    sa: &mut [[u16; LANES]],
) -> Result<V2> {
    let need = (c.maxlen + 2 * PAD) * LANES;
    assert!(c.q.len() >= need && c.tb.len() >= need && c.mq.is_none_or(|m| m.len() >= need));
    let qp = c.q.as_mut_ptr();
    let b = Bufs {
        q: qp,
        mq: c.mq.map(<[u8]>::as_ptr),
        tb: c.tb.as_ptr(),
    };
    // SAFETY: AVX2 is enabled here.
    let lenv = unsafe { lens2(c.lens) };
    let zero = _mm256_setzero_si256();
    let mut known = [zero; 2];
    let v0 = b.level(0);
    let mut p = 0;
    while p < c.maxlen {
        let k = *t % SETS;
        *t += 1;
        // SAFETY: p < maxlen, and the buffers hold PAD positions on each side of
        // 0..maxlen (asserted above), so every position idx6 loads and the ones `st`
        // stores exist. `Dec`'s invariant gives dec_step its 96 readable bytes.
        unsafe {
            let active = has(&lenv, p);
            let halves = sa[0].as_chunks_mut::<H>().0;
            let pr = [
                probs(
                    c.wide,
                    &idx6(&v0, p, 0, bucket3(known[0]), c.mbv[0]),
                    &mut halves[0],
                ),
                probs(
                    c.wide,
                    &idx6(&v0, p, 1, bucket3(known[1]), c.mbv[1]),
                    &mut halves[1],
                ),
            ];
            let role = dec_step(d, k, &pr, &active, &sa[0]);
            for h in 0..2 {
                st(qp, PAD + p, h, role[h]);
                // A lower role is a positive lane; the compare gives minus one for it.
                let lower = _mm256_and_si256(_mm256_cmpgt_epi32(role[h], zero), active[h]);
                known[h] = _mm256_sub_epi32(known[h], lower);
            }
        }
        if d.ptr[k] > d.end[k] {
            return Err(Error::Malformed("stream ends early"));
        }
        p += LEVELS[0].1;
    }
    for (lv, &(first, stride)) in LEVELS.iter().enumerate().skip(1) {
        let v = b.level(lv);
        // SAFETY: AVX2 is enabled here.
        let bv3 = unsafe { [bucket3(known[0]), bucket3(known[1])] };
        let (mut p, mut n) = (first, 0);
        while p < c.maxlen {
            // SAFETY: as in level 0.
            unsafe {
                let halves = sa[n].as_chunks_mut::<H>().0;
                let pr = [
                    probs(c.wide, &idx6(&v, p, 0, bv3[0], c.mbv[0]), &mut halves[0]),
                    probs(c.wide, &idx6(&v, p, 1, bv3[1], c.mbv[1]), &mut halves[1]),
                ];
                set_row(&mut pa[n].0, &pr);
            }
            n += 1;
            p += stride;
        }
        let (mut p, mut n, mut new) = (first, 0, [zero; 2]);
        while p < c.maxlen {
            let k = *t % SETS;
            *t += 1;
            // SAFETY: as in level 0.
            unsafe {
                let active = has(&lenv, p);
                let role = dec_step(d, k, &row(&pa[n].0), &active, &sa[n]);
                for h in 0..2 {
                    st(qp, PAD + p, h, role[h]);
                    let lower = _mm256_and_si256(_mm256_cmpgt_epi32(role[h], zero), active[h]);
                    new[h] = _mm256_sub_epi32(new[h], lower);
                }
            }
            if d.ptr[k] > d.end[k] {
                return Err(Error::Malformed("stream ends early"));
            }
            n += 1;
            p += stride;
        }
        known = [
            _mm256_add_epi32(known[0], new[0]),
            _mm256_add_epi32(known[1], new[1]),
        ];
    }
    Ok(known)
}

/// Decode one block: `coder::decode_scalar` with two eight-lane halves per step.
#[target_feature(enable = "avx2,popcnt")]
pub(crate) fn decode(table: &Table, src: &[u8], bases: &[u8], blk: &Block<'_>) -> Result<Vec<u8>> {
    let h = head(src)?;
    let total = blk.st[blk.lens.len()];
    if table.values().is_empty() && total > 0 {
        return Err(Error::Malformed(
            "decoded a role the table has no value for",
        ));
    }
    let stream = padded(src);
    // SAFETY: `head` checked HEADER <= at <= end <= src.len(), and `stream` is
    // src[HEADER..] followed by STREAM_PAD more bytes: the pointers are inside it.
    let at = |o: usize| unsafe { stream.as_ptr().add(o - HEADER) };
    // SAFETY: AVX2 is enabled here.
    let mut d = unsafe {
        Dec {
            x: [row(&h.x[0]), row(&h.x[1])],
            ptr: [at(h.at[0]), at(h.at[1])],
            end: [at(h.end[0]), at(h.end[1])],
        }
    };
    const { assert!(STREAM_PAD >= 96) };
    let mut sc = Scratch::new(blk.maxlen, blk.group, false);
    let mut out = vec![0u8; total];
    let mut to = ToValues::new(table.values());
    for bi in 0..blk.batches() {
        let bt = blk.batch(bi);
        let mut t = 0;
        let mut nt = [_mm256_setzero_si256(); 2];
        for mate in 0..blk.group {
            let m = Mate {
                off: &bt.off[mate],
                lens: &bt.lens[mate],
                span: bt.span,
            };
            bases_in(&mut sc.b[0], bases, &m);
            let [qa, qb] = &mut sc.q;
            let (q, mq) = if mate == 0 {
                (qa, None)
            } else {
                (qb, Some(qa.as_slice()))
            };
            q[PAD * LANES..(bt.span + 2 * PAD) * LANES].fill(NONE);
            let mut pass = DecPass {
                wide: table.wide(),
                q,
                mq,
                tb: &sc.b[0],
                lens: &bt.lens[mate],
                maxlen: bt.maxlen[mate],
                // SAFETY: AVX2 is enabled here.
                mbv: unsafe { [mbucket(nt[0]), mbucket(nt[1])] },
            };
            nt = dec_mate(&mut pass, &mut d, &mut t, &mut sc.pp, &mut sc.s2)?;
            values_out(pass.q, &mut out, &m, &mut to);
        }
    }
    if d.ptr != d.end {
        return Err(Error::Malformed("stream not used up"));
    }
    // As the scalar decoder: every state, of lanes that never moved too, ends
    // where the encoder began.
    let start = _mm256_set1_epi32(1 << 16);
    for half in d.x.iter().flatten() {
        if _mm256_movemask_epi8(_mm256_cmpeq_epi32(*half, start)) != -1 {
            return Err(Error::Malformed("states did not return to their start"));
        }
    }
    if total > 0 && !to.all_valued() {
        return Err(Error::Malformed(
            "decoded a role the table has no value for",
        ));
    }
    Ok(out)
}

/// `x / f` in every lane, exactly, for `f` at least 1 and below 2^14 and a
/// quotient below 2^31 (the conversion back is a signed one).
///
/// This is the one place the crate uses floating point (the intrinsics are not
/// arithmetic operators, so `clippy::float_arithmetic` does not see them; the
/// `allow` marks the spot). The result is exact, on any CPU and in any rounding
/// mode. `x` as an unsigned number is `(x ^ 2^31)` as a signed one plus 2^31,
/// and a double holds both and their sum exactly; `f` is exact too. Write
/// `x = q * f + r` with `0 <= r < f`. The true quotient `q + r / f` is at least
/// `q` and at most `q + 1 - 1/f`, more than 2^-14 short of `q + 1`. IEEE
/// division returns a double next to the true quotient; doubles below 2^32 are
/// at most 2^-21 apart and `q` and `q + 1` are doubles themselves, so the result
/// is in `[q, q + 1)`, and truncating it gives `q`. Decoding uses no floating
/// point at all.
///
/// # Safety
/// AVX2.
#[allow(clippy::float_arithmetic)]
#[inline(always)]
unsafe fn div(x: __m256i, f: __m256i) -> __m256i {
    // SAFETY: AVX2 is the caller's contract; no memory is touched.
    unsafe {
        let bias = _mm256_set1_pd(2_147_483_648.0);
        let xs = _mm256_xor_si256(x, _mm256_set1_epi32(i32::MIN));
        let xl = _mm256_add_pd(_mm256_cvtepi32_pd(_mm256_castsi256_si128(xs)), bias);
        let xh = _mm256_add_pd(_mm256_cvtepi32_pd(_mm256_extracti128_si256::<1>(xs)), bias);
        let fl = _mm256_cvtepi32_pd(_mm256_castsi256_si128(f));
        let fh = _mm256_cvtepi32_pd(_mm256_extracti128_si256::<1>(f));
        let ql = _mm256_cvttpd_epi32(_mm256_div_pd(xl, fl));
        let qh = _mm256_cvttpd_epi32(_mm256_div_pd(xh, fh));
        _mm256_set_m128i(qh, ql)
    }
}

/// The encoder's rANS states and where each stream's next word goes. It runs the
/// decoder's decisions in reverse and writes each stream backwards.
struct Enc {
    x: [V2; SETS],
    wp: [*mut u8; SETS],
}

impl Enc {
    /// Encode one decision (`bits`: the lanes that say yes) in the `active`
    /// lanes of set `k`: `coder::put` for each of them, in reverse lane order.
    ///
    /// # Safety
    /// AVX2, and 32 bytes must be writable below `self.wp[k]`. Moves
    /// `self.wp[k]` down by two bytes for each lane that renormalises. Every
    /// lane's `p` must be in `1..ONE`.
    #[inline(always)]
    unsafe fn round(&mut self, k: usize, p: &V2, bits: &V2, active: &V2) {
        // SAFETY: AVX2 is the caller's contract. Each half stores 16 bytes below
        // `wp` and moves it down by at most 16, inside the 32 the caller promises:
        // the words wanted are at the top of the store, and what is below them is
        // overwritten by the next store or left below the stream. The table index
        // is a movemask of eight lanes: below 256.
        unsafe {
            let sign = _mm256_set1_epi32(i32::MIN);
            for h in [1, 0] {
                let f =
                    _mm256_blendv_epi8(_mm256_sub_epi32(_mm256_set1_epi32(M), p[h]), p[h], bits[h]);
                let start = _mm256_andnot_si256(bits[h], p[h]);
                let x = self.x[k][h];
                // Unsigned x < f << 18, as a signed compare of both with the top bit flipped.
                let below = _mm256_cmpgt_epi32(
                    _mm256_xor_si256(_mm256_slli_epi32::<{ 32 - SHIFT }>(f), sign),
                    _mm256_xor_si256(x, sign),
                );
                let need = _mm256_andnot_si256(below, active[h]);
                let m = _mm256_movemask_ps(_mm256_castsi256_ps(need)) as usize & 0xFF;
                let packed = _mm256_permutevar8x32_epi32(
                    _mm256_and_si256(x, _mm256_set1_epi32(0xFFFF)),
                    _mm256_loadu_si256(PACK_HIGH[m].as_ptr().cast()),
                );
                let words = _mm256_permute4x64_epi64::<0x08>(_mm256_packus_epi32(packed, packed));
                _mm_storeu_si128(self.wp[k].sub(16).cast(), _mm256_castsi256_si128(words));
                self.wp[k] = self.wp[k].sub(2 * m.count_ones() as usize);
                let x = _mm256_blendv_epi8(x, _mm256_srli_epi32::<16>(x), need);
                // An active lane now has x < f << 18, so its quotient is below 2^18;
                // the other lanes divide zero.
                let q = div(_mm256_and_si256(x, active[h]), f);
                let r = _mm256_sub_epi32(x, _mm256_mullo_epi32(q, f));
                let nx =
                    _mm256_add_epi32(_mm256_add_epi32(_mm256_slli_epi32::<SHIFT>(q), r), start);
                self.x[k][h] = _mm256_blendv_epi8(x, nx, active[h]);
            }
        }
    }
}

/// One mate of a batch for [`enc_ctx`]: transposed buffers of at least
/// `(maxlen + 2 * PAD) * 16` bytes.
struct EncPass<'a> {
    wide: &'a Wide,
    q: &'a [u8],
    /// Read 1's roles, when this is read 2.
    mq: Option<&'a [u8]>,
    tb: &'a [u8],
    lens: &'a [i32; LANES],
    maxlen: usize,
    /// Each lane's mate bucket.
    mbv: V2,
}

/// A batch's steps in decode order: what [`enc_ctx`] leaves for [`enc_rounds`].
struct Steps<'a> {
    pp: &'a mut [Row],
    p2: &'a mut [Row],
    pos: &'a mut [u16],
    n: usize,
}

/// The encoder's context pass for one mate: every step's probabilities, in the
/// order the decoder will want them. Returns each lane's count of non-top qualities.
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
fn enc_ctx(c: &EncPass<'_>, out: &mut Steps<'_>) -> V2 {
    let need = (c.maxlen + 2 * PAD) * LANES;
    assert!(c.q.len() >= need && c.tb.len() >= need && c.mq.is_none_or(|m| m.len() >= need));
    let b = Bufs {
        q: c.q.as_ptr(),
        mq: c.mq.map(<[u8]>::as_ptr),
        tb: c.tb.as_ptr(),
    };
    // SAFETY: AVX2 is enabled here.
    let lenv = unsafe { lens2(c.lens) };
    let (zero, one) = (_mm256_setzero_si256(), _mm256_set1_epi32(1));
    let mut known = [zero; 2];
    for (lv, &(first, stride)) in LEVELS.iter().enumerate() {
        let v = b.level(lv);
        // SAFETY: AVX2 is enabled here.
        let mut bv3 = unsafe { [bucket3(known[0]), bucket3(known[1])] };
        let mut new = [zero; 2];
        let mut p = first;
        while p < c.maxlen {
            let mut s2 = [0u16; LANES];
            let n = out.n;
            // SAFETY: p < maxlen, and the buffers hold PAD positions on each side of
            // 0..maxlen (asserted above), so every position loaded exists.
            unsafe {
                let active = has(&lenv, p);
                let halves = s2.as_chunks_mut::<H>().0;
                let (mut pr, mut rest) = ([zero; 2], [zero; 2]);
                for h in 0..2 {
                    pr[h] = probs(c.wide, &idx6(&v, p, h, bv3[h], c.mbv[h]), &mut halves[h]);
                    let role = ld(b.q, PAD + p, h);
                    rest[h] = _mm256_and_si256(_mm256_cmpgt_epi32(role, one), active[h]);
                    let lower = _mm256_and_si256(_mm256_cmpgt_epi32(role, zero), active[h]);
                    new[h] = _mm256_sub_epi32(new[h], lower);
                    if lv == 0 {
                        bv3[h] = bucket3(new[h]);
                    }
                }
                set_row(&mut out.pp[n].0, &pr);
                if any(&rest) {
                    set_row(&mut out.p2[n].0, &third2(&s2));
                }
            }
            out.pos[n] = p as u16;
            out.n += 1;
            p += stride;
        }
        known = [
            _mm256_add_epi32(known[0], new[0]),
            _mm256_add_epi32(known[1], new[1]),
        ];
    }
    known
}

/// Code a batch's steps, last to first: within a step "role 2?", then "role
/// 1?", then "top?", the reverse of the decoder. Steps before `n0` are read 1's.
///
/// # Safety
/// `6 * bt.quals + 32` bytes must be writable below each `e.wp[k]`: a decision
/// writes at most one 16-bit word (and a store reaches 16 bytes below the last
/// word), and a quality is at most three decisions.
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
unsafe fn enc_rounds(e: &mut Enc, sc: &Scratch, bt: &Batch, n0: usize, n: usize) {
    // SAFETY: AVX2 is enabled here.
    let lenv = unsafe { [lens2(&bt.lens[0]), lens2(&bt.lens[1])] };
    let (zero, one, two) = (
        _mm256_setzero_si256(),
        _mm256_set1_epi32(1),
        _mm256_set1_epi32(2),
    );
    let low = _mm256_set1_epi32(0xFFFF);
    for t in (0..n).rev() {
        let k = t % SETS;
        let mate = usize::from(t >= n0);
        let p = usize::from(sc.pos[t]);
        let q = &sc.q[mate];
        assert!((PAD + p + 1) * LANES <= q.len());
        // SAFETY: position PAD + p is inside `q` (asserted above); rows are 64 bytes;
        // the rounds write at most one word per lane per decision, which the
        // caller's contract covers for the whole batch; probabilities come from the
        // sigmoid table, whose entries are in 1..ONE.
        unsafe {
            let role = [ld(q.as_ptr(), PAD + p, 0), ld(q.as_ptr(), PAD + p, 1)];
            let active = has(&lenv[mate], p);
            let pr = row(&sc.pp[t].0);
            let is = |v: __m256i| {
                [
                    _mm256_cmpeq_epi32(role[0], v),
                    _mm256_cmpeq_epi32(role[1], v),
                ]
            };
            let above = |v: __m256i| {
                [
                    _mm256_and_si256(_mm256_cmpgt_epi32(role[0], v), active[0]),
                    _mm256_and_si256(_mm256_cmpgt_epi32(role[1], v), active[1]),
                ]
            };
            let lower = above(zero);
            if any(&lower) {
                let rest = above(one);
                if any(&rest) {
                    e.round(k, &row(&sc.p2[t].0), &is(two), &rest);
                }
                let high = [
                    _mm256_srli_epi32::<16>(pr[0]),
                    _mm256_srli_epi32::<16>(pr[1]),
                ];
                e.round(k, &high, &is(one), &lower);
            }
            let top = [_mm256_and_si256(pr[0], low), _mm256_and_si256(pr[1], low)];
            e.round(k, &top, &is(zero), &active);
        }
    }
}

/// Encode one block: `coder::encode_scalar` with two eight-lane halves per step.
/// `None` if a quality is not one of the table's values (the scalar coder
/// reports which).
#[target_feature(enable = "avx2,popcnt")]
pub(crate) fn encode(table: &Table, reads: &Reads<'_>, blk: &Block<'_>) -> Result<Option<Vec<u8>>> {
    let mut sc = Scratch::new(blk.maxlen, blk.group, true);
    let mut to = ToRoles::new(table.values());
    let mut streams: [Back; SETS] =
        std::array::from_fn(|_| Back::new(reads.quals.len() / 16 + 4096));
    let mut e = Enc {
        x: [[_mm256_set1_epi32(1 << 16); 2]; SETS],
        wp: [std::ptr::null_mut(); SETS],
    };
    for bi in (0..blk.batches()).rev() {
        let bt = blk.batch(bi);
        for mate in 0..blk.group {
            let m = Mate {
                off: &bt.off[mate],
                lens: &bt.lens[mate],
                span: bt.span,
            };
            roles_in(&mut sc.q[mate], reads.quals, &m, &mut to);
            bases_in(&mut sc.b[mate], reads.bases, &m);
        }
        if !to.all_known() {
            return Ok(None);
        }
        let mut steps = Steps {
            pp: &mut sc.pp,
            p2: &mut sc.p2,
            pos: &mut sc.pos,
            n: 0,
        };
        let mut nt = [_mm256_setzero_si256(); 2];
        let mut n0 = 0;
        for mate in 0..blk.group {
            n0 = steps.n;
            let pass = EncPass {
                wide: table.wide(),
                q: &sc.q[mate],
                mq: (mate == 1).then(|| sc.q[0].as_slice()),
                tb: &sc.b[mate],
                lens: &bt.lens[mate],
                maxlen: bt.maxlen[mate],
                // SAFETY: AVX2 is enabled here.
                mbv: unsafe { [mbucket(nt[0]), mbucket(nt[1])] },
            };
            nt = enc_ctx(&pass, &mut steps);
        }
        let n = steps.n;
        if blk.group == 1 {
            n0 = n;
        }
        let room = 6 * bt.quals + 64;
        let top: [*mut u8; SETS] = std::array::from_fn(|k| streams[k].reserve(room));
        e.wp = top;
        // SAFETY: `reserve` made `room` bytes writable below each pointer, and no
        // method of `streams` is called until the rounds are done.
        unsafe { enc_rounds(&mut e, &sc, &bt, n0, n) };
        for k in 0..SETS {
            // SAFETY: the rounds only moved `wp[k]` down from `top[k]`, inside the
            // one buffer `reserve` returned a pointer into.
            let wrote = unsafe { top[k].offset_from(e.wp[k]) };
            streams[k].wrote(wrote as usize);
        }
    }
    let mut x = [[0u32; LANES]; SETS];
    for k in 0..SETS {
        // SAFETY: AVX2 is enabled here.
        unsafe { set_row(&mut x[k], &e.x[k]) };
    }
    finish(&x, &streams).map(Some)
}
