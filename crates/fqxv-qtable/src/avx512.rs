//! The AVX-512 coder: one vector holds a step's sixteen lanes.
//!
//! Byte-identical to the scalar coder in `coder.rs`, which is the specification;
//! `lanes.rs` has what this shares with the AVX2 coder. A lane mask is a `k`
//! register, the lanes that renormalise take their words with one expand (or
//! give them with one compress), and table rows are read with plain scalar
//! loads: gather instructions are slow on many of the CPUs this runs on.
//!
//! The helpers are `#[inline(always)]` functions without `#[target_feature]`
//! (the two cannot be combined), so they are `unsafe` and state "AVX-512" as a
//! requirement: they must only be inlined into the `#[target_feature]`
//! functions of this file. The context passes, the probability lookup and the
//! transposes are deliberately *not* inlined into their callers: one large
//! function ran the encoder at half the speed.

use std::arch::x86_64::*;

use crate::coder::{HEADER, head};
use crate::lanes::{
    Back, Batch, Block, Mate, PAD, Row, STREAM_PAD, Scratch, ToRoles, ToValues, WIDE_LEN, Wide,
    bases_in, finish, lookup, padded, roles_in, third, values_out, wide_base,
};
use crate::{Error, LANES, LEVELS, NONE, ONE, Reads, Result, SCALE, SETS, Table};

const M: i32 = ONE as i32;
const NONE_V: i32 = NONE as i32;

/// The sixteen lanes' bytes at position `pos` of a transposed buffer, widened.
///
/// # Safety
/// AVX-512F, and `base` must be readable for 16 bytes from byte `pos * 16`.
#[inline(always)]
unsafe fn ld(base: *const u8, pos: usize) -> __m512i {
    // SAFETY: the caller's contract.
    unsafe { _mm512_cvtepu8_epi32(_mm_loadu_si128(base.add(pos * LANES).cast())) }
}

/// Store sixteen lanes' low bytes at position `pos` of a transposed buffer.
///
/// # Safety
/// AVX-512F, and `base` must be writable for 16 bytes from byte `pos * 16`.
#[inline(always)]
unsafe fn st(base: *mut u8, pos: usize, v: __m512i) {
    // SAFETY: the caller's contract.
    unsafe { _mm_storeu_si128(base.add(pos * LANES).cast(), _mm512_cvtepi32_epi8(v)) }
}

/// Load a row.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn row(r: &[u32; LANES]) -> __m512i {
    // SAFETY: the reference is to 64 readable bytes.
    unsafe { _mm512_loadu_si512(r.as_ptr().cast()) }
}

/// Store a row.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn set_row(r: &mut [u32; LANES], v: __m512i) {
    // SAFETY: the reference is to 64 writable bytes.
    unsafe { _mm512_storeu_si512(r.as_mut_ptr().cast(), v) }
}

/// In each lane, how many of `ks` the count `c` exceeds.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn count_above(c: __m512i, ks: &[i32]) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract; no memory is touched.
    unsafe {
        let one = _mm512_set1_epi32(1);
        let mut s = _mm512_setzero_si512();
        for &k in ks {
            let above = _mm512_cmpgt_epi32_mask(c, _mm512_set1_epi32(k));
            s = _mm512_mask_add_epi32(s, above, s, one);
        }
        s
    }
}

/// `coder::bucket` of each lane's count, shifted to its place in a wide index.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn bucket3(c: __m512i) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract.
    unsafe { _mm512_slli_epi32::<3>(count_above(c, &[0, 1, 2, 4, 8])) }
}

/// `coder::mate_bucket` of each lane's count.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn mbucket(c: __m512i) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract.
    unsafe { count_above(c, &[0, 3, 9]) }
}

/// OR.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn or(a: __m512i, b: __m512i) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract.
    unsafe { _mm512_or_si512(a, b) }
}

/// Each lane shifted left by `N` bits.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn shl<const N: u32>(a: __m512i) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract.
    unsafe { _mm512_slli_epi32::<N>(a) }
}

/// Wide-table indexes: table `k` at level `lv`, plus the digits that are the
/// same in every lane (`low`), plus each lane's own; masked below [`WIDE_LEN`].
/// The mask changes no index built from valid digits; it is what makes
/// [`probs`]' unchecked loads safe whatever the buffers hold.
///
/// # Safety
/// AVX-512F.
#[inline(always)]
unsafe fn at(k: usize, lv: usize, low: i32, digits: __m512i) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract.
    unsafe {
        _mm512_and_si512(
            _mm512_set1_epi32((WIDE_LEN - 1) as i32),
            _mm512_add_epi32(_mm512_set1_epi32(wide_base(k, lv) + low), digits),
        )
    }
}

/// Six vectors of wide-table indexes, every one below [`WIDE_LEN`]: only
/// [`idx6`] makes one, from what [`at`] returns.
struct Idx([__m512i; 6]);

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

/// The six wide-table indexes for position `p` of the level `v` views, all
/// sixteen lanes: `coder::rows` with every digit in its own bit field (see
/// `lanes::widen`). `bv3` is each lane's count bucket, already shifted by 3;
/// `mbv` each lane's mate bucket.
///
/// # Safety
/// AVX-512F, and `v` must be the view of buffers that hold position `p` with
/// [`PAD`] positions before it and after it: the neighbours read are at most 48
/// back (level 0) and 5 * 8 ahead (level 1).
#[inline(always)]
unsafe fn idx6(v: &Level, p: usize, bv3: __m512i, mbv: __m512i) -> Idx {
    // SAFETY: AVX-512F is the caller's contract, and so is every position loaded:
    // each pointer of `v` is at most 48 positions before or 40 after position 0.
    unsafe {
        let lv = v.lv;
        // Left neighbour in bits 0-2, right neighbour in bits 3-5.
        let (lr1, lr3, lr5);
        if lv == 0 {
            let none = _mm512_set1_epi32(NONE_V << 3);
            lr1 = or(ld(v.l1, p), none);
            lr3 = or(ld(v.l3, p), none);
            lr5 = or(ld(v.l5, p), none);
        } else {
            lr1 = or(ld(v.l1, p), shl::<3>(ld(v.r1, p)));
            lr3 = or(ld(v.l3, p), shl::<3>(ld(v.r3, p)));
            lr5 = or(ld(v.l5, p), shl::<3>(ld(v.r5, p)));
        }
        let (mate, mqv) = match v.mq {
            Some(mq) => (1, ld(mq, p)),
            None => (0, _mm512_set1_epi32(NONE_V)),
        };
        // The base after in bits 0-2, the one before in 3-5, this one in 6-8.
        let tri = or(
            or(ld(v.before, p + 2), shl::<3>(ld(v.before, p))),
            shl::<6>(ld(v.before, p + 1)),
        );
        let cyc = (p / 4).min(63) as i32;
        Idx([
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
        ])
    }
}

/// One step's probabilities for sixteen lanes: P(top) in the low half of each
/// lane and P(role 1) in the high half; `s2` gets what [`third`] needs for
/// P(role 2). The table loads are scalar.
#[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt")]
#[inline(never)]
fn probs(wide: &Wide, g: &Idx, s2: &mut [u16; LANES]) -> __m512i {
    // SAFETY: a vector is sixteen 32-bit lanes of plain data, in memory in lane
    // order, and is at least as aligned as a `u32`: the six can be read in place.
    let gi: &[[u32; LANES]; 6] = unsafe { &*std::ptr::from_ref(&g.0).cast() };
    let mut pp = [0u32; LANES];
    // SAFETY: every index of an `Idx` is below WIDE_LEN.
    unsafe { lookup(wide, gi, &mut pp, s2) };
    // SAFETY: AVX-512F is enabled here.
    unsafe { row(&pp) }
}

/// The decoder's rANS states and word streams.
///
/// Invariant, set up by [`decode`] and kept by the check after every step:
/// `ptr[k] <= end[k]`, and [`STREAM_PAD`] bytes are readable from `end[k]`.
struct Dec {
    x: [__m512i; SETS],
    ptr: [*const u8; SETS],
    end: [*const u8; SETS],
}

impl Dec {
    /// Decode one decision in the `active` lanes of set `k`: `coder::take` for
    /// each of them, in lane order. Returns the lanes that said yes.
    ///
    /// # Safety
    /// AVX-512F, and 32 bytes must be readable at `self.ptr[k]`. Advances
    /// `self.ptr[k]` by at most 32.
    #[inline(always)]
    unsafe fn round(&mut self, k: usize, p: __m512i, active: __mmask16) -> __mmask16 {
        // SAFETY: AVX-512F and the 32-byte load are the caller's contract.
        unsafe {
            let x = self.x[k];
            let slot = _mm512_and_si512(x, _mm512_set1_epi32(M - 1));
            let yes = _mm512_cmpgt_epi32_mask(p, slot);
            let f = _mm512_mask_blend_epi32(yes, _mm512_sub_epi32(_mm512_set1_epi32(M), p), p);
            let start = _mm512_maskz_mov_epi32(!yes, p);
            let nx = _mm512_sub_epi32(
                _mm512_add_epi32(_mm512_mullo_epi32(f, _mm512_srli_epi32::<SCALE>(x)), slot),
                start,
            );
            let need = _mm512_cmpeq_epi32_mask(_mm512_srli_epi32::<16>(nx), _mm512_setzero_si512())
                & active;
            // The stream's next words go, in order, to the lanes that need one.
            let w = _mm512_cvtepu16_epi32(_mm256_loadu_si256(self.ptr[k].cast()));
            let nx = _mm512_mask_or_epi32(
                nx,
                need,
                _mm512_slli_epi32::<16>(nx),
                _mm512_maskz_expand_epi32(need, w),
            );
            self.ptr[k] = self.ptr[k].add(2 * need.count_ones() as usize);
            self.x[k] = _mm512_mask_mov_epi32(x, active, nx);
            yes & active
        }
    }
}

/// One step for sixteen lanes: "top?" for the active lanes, then "role 1?" for
/// those that were not, then "role 2?" for the rest. Returns each lane's role,
/// or [`NONE`] for a lane without this position.
///
/// # Safety
/// AVX-512F, and 96 bytes must be readable at `d.ptr[k]`: [`Dec`]'s invariant gives that.
#[inline(always)]
unsafe fn dec_step(
    d: &mut Dec,
    k: usize,
    pr: __m512i,
    active: __mmask16,
    s2: &[u16; LANES],
) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract; each of the three rounds loads
    // 32 bytes and advances by at most 32, inside the 96 the caller promises.
    unsafe {
        let top = d.round(k, _mm512_and_si512(pr, _mm512_set1_epi32(0xFFFF)), active);
        let rest = active & !top;
        let mut role = _mm512_setzero_si512();
        if rest != 0 {
            let one = d.round(k, _mm512_srli_epi32::<16>(pr), rest);
            let rest = rest & !one;
            let two = if rest != 0 {
                d.round(k, row(&third(s2)), rest)
            } else {
                0
            };
            role = _mm512_or_si512(
                _mm512_or_si512(
                    _mm512_maskz_set1_epi32(one, 1),
                    _mm512_maskz_set1_epi32(two, 2),
                ),
                _mm512_maskz_set1_epi32(rest & !two, 3),
            );
        }
        _mm512_mask_mov_epi32(_mm512_set1_epi32(NONE_V), active, role)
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
    mbv: __m512i,
}

/// Decode one mate of a batch. Level 0 goes step by step, since each position's
/// context is the one before it; the other levels compute every probability of
/// the level first and then run the entropy decoder. Returns each lane's count
/// of non-top qualities.
#[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt")]
#[inline(never)]
fn dec_mate(
    c: &mut DecPass<'_>,
    d: &mut Dec,
    t: &mut usize,
    pa: &mut [Row],
    sa: &mut [[u16; LANES]],
) -> Result<__m512i> {
    let need = (c.maxlen + 2 * PAD) * LANES;
    assert!(c.q.len() >= need && c.tb.len() >= need && c.mq.is_none_or(|m| m.len() >= need));
    let qp = c.q.as_mut_ptr();
    let b = Bufs {
        q: qp,
        mq: c.mq.map(<[u8]>::as_ptr),
        tb: c.tb.as_ptr(),
    };
    // SAFETY: `lens` is sixteen 32-bit values.
    let lenv = unsafe { _mm512_loadu_si512(c.lens.as_ptr().cast()) };
    let (zero, one) = (_mm512_setzero_si512(), _mm512_set1_epi32(1));
    let mut known = zero;
    let v0 = b.level(0);
    let mut p = 0;
    while p < c.maxlen {
        let k = *t % SETS;
        *t += 1;
        let active = _mm512_cmpgt_epi32_mask(lenv, _mm512_set1_epi32(p as i32));
        // SAFETY: p < maxlen, and the buffers hold PAD positions on each side of
        // 0..maxlen (asserted above), so every position idx6 loads and the one `st`
        // stores exist. `Dec`'s invariant gives dec_step its 96 readable bytes.
        let role = unsafe {
            let pr = probs(c.wide, &idx6(&v0, p, bucket3(known), c.mbv), &mut sa[0]);
            let role = dec_step(d, k, pr, active, &sa[0]);
            st(qp, PAD + p, role);
            role
        };
        if d.ptr[k] > d.end[k] {
            return Err(Error::Malformed("stream ends early"));
        }
        let lower = _mm512_cmpgt_epi32_mask(role, zero) & active;
        known = _mm512_mask_add_epi32(known, lower, known, one);
        p += LEVELS[0].1;
    }
    for (lv, &(first, stride)) in LEVELS.iter().enumerate().skip(1) {
        let v = b.level(lv);
        // SAFETY: AVX-512F is enabled here.
        let bv3 = unsafe { bucket3(known) };
        let (mut p, mut n) = (first, 0);
        while p < c.maxlen {
            // SAFETY: as in level 0.
            unsafe {
                let pr = probs(c.wide, &idx6(&v, p, bv3, c.mbv), &mut sa[n]);
                set_row(&mut pa[n].0, pr);
            }
            n += 1;
            p += stride;
        }
        let (mut p, mut n, mut new) = (first, 0, zero);
        while p < c.maxlen {
            let k = *t % SETS;
            *t += 1;
            let active = _mm512_cmpgt_epi32_mask(lenv, _mm512_set1_epi32(p as i32));
            // SAFETY: as in level 0.
            let role = unsafe {
                let role = dec_step(d, k, row(&pa[n].0), active, &sa[n]);
                st(qp, PAD + p, role);
                role
            };
            if d.ptr[k] > d.end[k] {
                return Err(Error::Malformed("stream ends early"));
            }
            let lower = _mm512_cmpgt_epi32_mask(role, zero) & active;
            new = _mm512_mask_add_epi32(new, lower, new, one);
            n += 1;
            p += stride;
        }
        known = _mm512_add_epi32(known, new);
    }
    Ok(known)
}

/// Decode one block: `coder::decode_scalar` with sixteen lanes per vector.
#[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt")]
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
    // SAFETY: AVX-512F is enabled here.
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
        let mut nt = _mm512_setzero_si512();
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
                // SAFETY: AVX-512F is enabled here.
                mbv: unsafe { mbucket(nt) },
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
    let start = _mm512_set1_epi32(1 << 16);
    for k in 0..SETS {
        if _mm512_cmpeq_epi32_mask(d.x[k], start) != 0xFFFF {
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

/// `x / f` in every lane, exactly, for `f` at least 1 and below 2^14.
///
/// This is the one place the crate uses floating point (the intrinsics are not
/// arithmetic operators, so `clippy::float_arithmetic` does not see them; the
/// `allow` marks the spot). The result is exact, on any CPU and in any rounding
/// mode. Both operands are integers below 2^32, which a double holds exactly.
/// Write `x = q * f + r` with `0 <= r < f`. The true quotient `q + r / f` is at
/// least `q` and at most `q + 1 - 1/f`, more than 2^-14 short of `q + 1`. IEEE
/// division returns a double next to the true quotient; doubles below 2^32 are
/// at most 2^-21 apart and `q` and `q + 1` are doubles themselves, so the result
/// is in `[q, q + 1)`, and truncating it gives `q`. Decoding uses no floating
/// point at all.
///
/// # Safety
/// AVX-512F.
#[allow(clippy::float_arithmetic)]
#[inline(always)]
unsafe fn div(x: __m512i, f: __m512i) -> __m512i {
    // SAFETY: AVX-512F is the caller's contract; no memory is touched.
    unsafe {
        let (xl, fl) = (_mm512_castsi512_si256(x), _mm512_castsi512_si256(f));
        let (xh, fh) = (
            _mm512_extracti64x4_epi64::<1>(x),
            _mm512_extracti64x4_epi64::<1>(f),
        );
        let lo = _mm512_cvttpd_epu32(_mm512_div_pd(
            _mm512_cvtepu32_pd(xl),
            _mm512_cvtepu32_pd(fl),
        ));
        let hi = _mm512_cvttpd_epu32(_mm512_div_pd(
            _mm512_cvtepu32_pd(xh),
            _mm512_cvtepu32_pd(fh),
        ));
        _mm512_inserti64x4::<1>(_mm512_castsi256_si512(lo), hi)
    }
}

/// The encoder's rANS states and where each stream's next word goes. It runs the
/// decoder's decisions in reverse and writes each stream backwards.
struct Enc {
    x: [__m512i; SETS],
    wp: [*mut u8; SETS],
}

impl Enc {
    /// Encode one decision (`bits`: the lanes that say yes) in the `active`
    /// lanes of set `k`: `coder::put` for each of them, in reverse lane order.
    ///
    /// # Safety
    /// AVX-512F, BW and VL, and 32 bytes must be writable below `self.wp[k]`.
    /// Moves `self.wp[k]` down by two bytes for each lane that renormalises.
    /// Every lane's `p` must be in `1..ONE`.
    #[inline(always)]
    unsafe fn round(&mut self, k: usize, p: __m512i, bits: __mmask16, active: __mmask16) {
        // SAFETY: the features and the writable bytes are the caller's contract;
        // the masked store writes exactly the 2 * c bytes below the old `wp`.
        unsafe {
            let f = _mm512_mask_blend_epi32(bits, _mm512_sub_epi32(_mm512_set1_epi32(M), p), p);
            let start = _mm512_maskz_mov_epi32(!bits, p);
            let x = self.x[k];
            let need = _mm512_cmpge_epu32_mask(x, _mm512_slli_epi32::<{ 32 - SCALE }>(f)) & active;
            let c = need.count_ones();
            let words = _mm512_cvtepi32_epi16(_mm512_maskz_compress_epi32(need, x));
            self.wp[k] = self.wp[k].sub(2 * c as usize);
            _mm256_mask_storeu_epi16(self.wp[k].cast(), ((1u32 << c) - 1) as __mmask16, words);
            let x = _mm512_mask_srli_epi32::<16>(x, need, x);
            let q = div(x, f);
            let r = _mm512_sub_epi32(x, _mm512_mullo_epi32(q, f));
            let nx = _mm512_add_epi32(_mm512_add_epi32(_mm512_slli_epi32::<SCALE>(q), r), start);
            self.x[k] = _mm512_mask_mov_epi32(x, active, nx);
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
    mbv: __m512i,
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
#[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt")]
#[inline(never)]
fn enc_ctx(c: &EncPass<'_>, out: &mut Steps<'_>) -> __m512i {
    let need = (c.maxlen + 2 * PAD) * LANES;
    assert!(c.q.len() >= need && c.tb.len() >= need && c.mq.is_none_or(|m| m.len() >= need));
    let b = Bufs {
        q: c.q.as_ptr(),
        mq: c.mq.map(<[u8]>::as_ptr),
        tb: c.tb.as_ptr(),
    };
    // SAFETY: `lens` is sixteen 32-bit values.
    let lenv = unsafe { _mm512_loadu_si512(c.lens.as_ptr().cast()) };
    let (zero, one) = (_mm512_setzero_si512(), _mm512_set1_epi32(1));
    let mut known = zero;
    for (lv, &(first, stride)) in LEVELS.iter().enumerate() {
        let v = b.level(lv);
        // SAFETY: AVX-512F is enabled here.
        let mut bv3 = unsafe { bucket3(known) };
        let mut new = zero;
        let mut p = first;
        while p < c.maxlen {
            let mut s2 = [0u16; LANES];
            let n = out.n;
            // SAFETY: p < maxlen, and the buffers hold PAD positions on each side of
            // 0..maxlen (asserted above), so every position loaded exists.
            let role = unsafe {
                let pr = probs(c.wide, &idx6(&v, p, bv3, c.mbv), &mut s2);
                set_row(&mut out.pp[n].0, pr);
                ld(b.q, PAD + p)
            };
            let active = _mm512_cmpgt_epi32_mask(lenv, _mm512_set1_epi32(p as i32));
            if _mm512_cmpgt_epi32_mask(role, one) & active != 0 {
                // SAFETY: AVX-512F is enabled here.
                unsafe { set_row(&mut out.p2[n].0, row(&third(&s2))) };
            }
            out.pos[n] = p as u16;
            out.n += 1;
            let lower = _mm512_cmpgt_epi32_mask(role, zero) & active;
            new = _mm512_mask_add_epi32(new, lower, new, one);
            if lv == 0 {
                // SAFETY: AVX-512F is enabled here.
                bv3 = unsafe { bucket3(new) };
            }
            p += stride;
        }
        known = _mm512_add_epi32(known, new);
    }
    known
}

/// Code a batch's steps, last to first: within a step "role 2?", then "role
/// 1?", then "top?", the reverse of the decoder. Steps before `n0` are read 1's.
///
/// # Safety
/// `6 * bt.quals + 32` bytes must be writable below each `e.wp[k]`: a decision
/// writes at most one 16-bit word, and a quality is at most three decisions.
#[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt")]
#[inline(never)]
unsafe fn enc_rounds(e: &mut Enc, sc: &Scratch, bt: &Batch, n0: usize, n: usize) {
    // SAFETY: each `lens` is sixteen 32-bit values.
    let lenv = unsafe {
        [
            _mm512_loadu_si512(bt.lens[0].as_ptr().cast()),
            _mm512_loadu_si512(bt.lens[1].as_ptr().cast()),
        ]
    };
    let (zero, one) = (_mm512_setzero_si512(), _mm512_set1_epi32(1));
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
            let role = ld(q.as_ptr(), PAD + p);
            let active = _mm512_cmpgt_epi32_mask(lenv[mate], _mm512_set1_epi32(p as i32));
            let pr = row(&sc.pp[t].0);
            let lower = _mm512_cmpgt_epi32_mask(role, zero) & active;
            if lower != 0 {
                let rest = _mm512_cmpgt_epi32_mask(role, one) & active;
                if rest != 0 {
                    let two = _mm512_cmpeq_epi32_mask(role, _mm512_set1_epi32(2));
                    e.round(k, row(&sc.p2[t].0), two, rest);
                }
                let is_one = _mm512_cmpeq_epi32_mask(role, one);
                e.round(k, _mm512_srli_epi32::<16>(pr), is_one, lower);
            }
            let top = _mm512_cmpeq_epi32_mask(role, zero);
            e.round(
                k,
                _mm512_and_si512(pr, _mm512_set1_epi32(0xFFFF)),
                top,
                active,
            );
        }
    }
}

/// Encode one block: `coder::encode_scalar` with sixteen lanes per vector.
/// `None` if a quality is not one of the table's values (the scalar coder
/// reports which).
#[target_feature(enable = "avx512f,avx512bw,avx512dq,avx512vl,avx2,popcnt")]
pub(crate) fn encode(table: &Table, reads: &Reads<'_>, blk: &Block<'_>) -> Result<Option<Vec<u8>>> {
    let mut sc = Scratch::new(blk.maxlen, blk.group, true);
    let mut to = ToRoles::new(table.values());
    let mut streams: [Back; SETS] =
        std::array::from_fn(|_| Back::new(reads.quals.len() / 16 + 4096));
    let mut e = Enc {
        x: [_mm512_set1_epi32(1 << 16); SETS],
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
        let mut nt = _mm512_setzero_si512();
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
                // SAFETY: AVX-512F is enabled here.
                mbv: unsafe { mbucket(nt) },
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
        // SAFETY: AVX-512F is enabled here.
        unsafe { set_row(&mut x[k], e.x[k]) };
    }
    finish(&x, &streams).map(Some)
}
