//! The NEON coder: every step runs on four vectors of four lanes.
//!
//! Byte-identical to the scalar coder in `coder.rs`, which is the specification;
//! `lanes.rs` has what this shares with the x86 coders. It differs from them in
//! two ways. Roles, base codes and buckets stay bytes for as long as they can, so
//! that one vector holds all sixteen lanes: the table indexes are put together
//! from bytes and are sixteen bits wide. And a round works out which lanes take a
//! word for all sixteen lanes at once, then hands words to the low eight lanes and
//! to the high eight, which is lane order; the encoder, writing backwards, does
//! the high eight first.
//!
//! NEON is part of every aarch64 target this crate builds for (the standard
//! library needs it), so the helpers' `#[target_feature]` changes no code; it is
//! what lets them call the intrinsics safely, and `unsafe` marks memory access
//! only. [`Path::available`](crate::Path::available) also asks for little-endian
//! memory, which the word loads and stores assume.

use std::arch::aarch64::*;

use crate::coder::{HEADER, head};
use crate::lanes::{
    Back, Batch, Block, Bufs, Level, Mate, PAD, Row, STREAM_PAD, Scratch, ToRoles, ToValues,
    WIDE_LEN, Wide, bases_in, finish, lookup, padded, roles_in, third, values_out, wide_base,
};
use crate::{Error, LANES, LEVELS, NONE, ONE, Reads, Result, SCALE, SETS, Table};

/// Lanes that take their words together.
const H: usize = LANES / 2;
/// Sixteen lanes of 32 bits.
type V4 = [uint32x4_t; 4];

const SHIFT: i32 = SCALE as i32;

/// For each mask of eight lanes that take a word: which bytes of the next eight
/// words each lane gets. A lane that takes none gets zero (0xFF is past the end).
static EXPAND: [[u8; 16]; 256] = {
    let mut t = [[0xFF; 16]; 256];
    let mut m = 0;
    while m < 256 {
        let (mut l, mut k) = (0, 0);
        while l < H {
            if (m >> l) & 1 == 1 {
                t[m][2 * l] = 2 * k;
                t[m][2 * l + 1] = 2 * k + 1;
                k += 1;
            }
            l += 1;
        }
        m += 1;
    }
    t
};

/// For each mask of eight lanes that give a word: the permutation that packs
/// those lanes' words, in order, into the top of the vector.
static PACK_HIGH: [[u8; 16]; 256] = {
    let mut t = [[0xFF; 16]; 256];
    let mut m = 0;
    while m < 256 {
        let mut j = H - (m as u32).count_ones() as usize;
        let mut l = 0;
        while l < H {
            if (m >> l) & 1 == 1 {
                t[m][2 * j] = 2 * l as u8;
                t[m][2 * j + 1] = 2 * l as u8 + 1;
                j += 1;
            }
            l += 1;
        }
        m += 1;
    }
    t
};

/// Stream bytes for each mask: two for each lane in it. (Counting the bits of a
/// general register means a trip through a vector one on most ARM CPUs.)
static BYTES: [u8; 256] = {
    let mut t = [0; 256];
    let mut m = 0;
    while m < 256 {
        t[m] = 2 * (m as u32).count_ones() as u8;
        m += 1;
    }
    t
};

/// `coder::bucket` of a count of 0 to 15, shifted to its place in a wide index.
static BUCKET3: [u8; 16] = [0, 8, 16, 24, 24, 32, 32, 32, 32, 40, 40, 40, 40, 40, 40, 40];
/// `coder::mate_bucket` of a count of 0 to 15.
static MATE_BUCKET: [u8; 16] = [0, 1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3];

/// The lanes' bytes at position `pos` of a transposed buffer.
///
/// # Safety
/// `base` must be readable for 16 bytes from byte `pos * 16`.
#[target_feature(enable = "neon")]
#[inline]
unsafe fn ld(base: *const u8, pos: usize) -> uint8x16_t {
    // SAFETY: the caller's contract.
    unsafe { vld1q_u8(base.add(pos * LANES)) }
}

/// A row of 32-bit lanes.
#[target_feature(enable = "neon")]
#[inline]
fn row(r: &[u32; LANES]) -> V4 {
    // SAFETY: the reference is to 64 readable bytes.
    unsafe {
        let p = r.as_ptr();
        [
            vld1q_u32(p),
            vld1q_u32(p.add(4)),
            vld1q_u32(p.add(8)),
            vld1q_u32(p.add(12)),
        ]
    }
}

/// Store a row of 32-bit lanes.
#[target_feature(enable = "neon")]
#[inline]
fn set_row(r: &mut [u32; LANES], v: &V4) {
    for (r, &v) in r.as_chunks_mut::<4>().0.iter_mut().zip(v) {
        // SAFETY: the reference is to 16 writable bytes.
        unsafe { vst1q_u32(r.as_mut_ptr(), v) };
    }
}

/// `f` of each four lanes of `a` and `b`.
#[target_feature(enable = "neon")]
#[inline]
fn zip(a: &V4, b: &V4, f: impl Fn(uint32x4_t, uint32x4_t) -> uint32x4_t) -> V4 {
    [f(a[0], b[0]), f(a[1], b[1]), f(a[2], b[2]), f(a[3], b[3])]
}

/// `a` where `b` is not set.
#[target_feature(enable = "neon")]
#[inline]
fn without(a: &V4, b: &V4) -> V4 {
    zip(a, b, |a, b| vbicq_u32(a, b))
}

/// Masks of 32-bit lanes (all ones or zero) as masks of bytes.
#[target_feature(enable = "neon")]
#[inline]
fn narrow(m: &V4) -> uint8x16_t {
    let half = |a, b| vuzp1q_u16(vreinterpretq_u16_u32(a), vreinterpretq_u16_u32(b));
    let (lo, hi) = (half(m[0], m[1]), half(m[2], m[3]));
    vuzp1q_u8(vreinterpretq_u8_u16(lo), vreinterpretq_u8_u16(hi))
}

/// The reverse of [`narrow`].
#[target_feature(enable = "neon")]
#[inline]
fn widen(m: uint8x16_t) -> V4 {
    let lo = vreinterpretq_u16_u8(vzip1q_u8(m, m));
    let hi = vreinterpretq_u16_u8(vzip2q_u8(m, m));
    [
        vreinterpretq_u32_u16(vzip1q_u16(lo, lo)),
        vreinterpretq_u32_u16(vzip2q_u16(lo, lo)),
        vreinterpretq_u32_u16(vzip1q_u16(hi, hi)),
        vreinterpretq_u32_u16(vzip2q_u16(hi, hi)),
    ]
}

/// Whether any lane of a byte mask is set.
#[target_feature(enable = "neon")]
#[inline]
fn any(m: uint8x16_t) -> bool {
    vmaxvq_u32(vreinterpretq_u32_u8(m)) != 0
}

/// A byte mask as bits: lanes 0 to 7, then lanes 8 to 15. Each is below 256.
#[target_feature(enable = "neon")]
#[inline]
fn bits(m: uint8x16_t) -> [usize; 2] {
    static BIT: [u8; 16] = [1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128];
    // SAFETY: the static is 16 bytes.
    let b = vandq_u8(m, unsafe { vld1q_u8(BIT.as_ptr()) });
    let b = vpaddq_u8(b, b);
    let b = vpaddq_u8(b, b);
    let b = vgetq_lane_u16::<0>(vreinterpretq_u16_u8(vpaddq_u8(b, b)));
    [usize::from(b & 0xFF), usize::from(b >> 8)]
}

/// Each lane's count of non-top qualities. A read is at most `MAX_LEN` long, so
/// a count fits a signed sixteen-bit lane.
#[derive(Clone, Copy)]
struct Counts([int16x8_t; 2]);

impl Counts {
    #[target_feature(enable = "neon")]
    #[inline]
    fn zero() -> Self {
        Self([vdupq_n_s16(0); 2])
    }

    /// One more in each lane of the byte mask `m`.
    #[target_feature(enable = "neon")]
    #[inline]
    fn add(&mut self, m: uint8x16_t) {
        let minus_one = vreinterpretq_s8_u8(m);
        self.0 = [
            vsubw_s8(self.0[0], vget_low_s8(minus_one)),
            vsubw_high_s8(self.0[1], minus_one),
        ];
    }

    /// `table` at each lane's count, or at 15 for any count above that.
    #[target_feature(enable = "neon")]
    #[inline]
    fn map(self, table: &'static [u8; 16]) -> uint8x16_t {
        let c = vqmovun_high_s16(vqmovun_s16(self.0[0]), self.0[1]);
        // SAFETY: the reference is to 16 readable bytes.
        let table = unsafe { vld1q_u8(table.as_ptr()) };
        vqtbl1q_u8(table, vminq_u8(c, vdupq_n_u8(15)))
    }
}

/// Each byte of `a`, shifted left by `N` bits, in sixteen.
#[target_feature(enable = "neon")]
#[inline]
fn shl<const N: i32>(a: uint8x16_t) -> [uint16x8_t; 2] {
    [vshll_n_u8::<N>(vget_low_u8(a)), vshll_high_n_u8::<N>(a)]
}

/// OR.
#[target_feature(enable = "neon")]
#[inline]
fn or(a: [uint16x8_t; 2], b: [uint16x8_t; 2]) -> [uint16x8_t; 2] {
    [vorrq_u16(a[0], b[0]), vorrq_u16(a[1], b[1])]
}

/// `a`, with each lane of the bytes `b` added.
#[target_feature(enable = "neon")]
#[inline]
fn plus(a: [uint16x8_t; 2], b: uint8x16_t) -> [uint16x8_t; 2] {
    [vaddw_u8(a[0], vget_low_u8(b)), vaddw_high_u8(a[1], b)]
}

/// Where a step's table entries are: see [`lookup`].
struct Idx {
    /// Per table: its first entry at this level, plus the digits that are the
    /// same in every lane.
    base: [usize; 6],
    /// Per table: each lane's own digits.
    g: [[uint16x8_t; 2]; 6],
}
// The largest digits all lanes share are seven bits (mate and cycle), and what a
// sixteen-bit lane adds stays inside the table: `lookup` finds room for every base.
const _: () = assert!(wide_base(5, LEVELS.len() - 1) as usize + 127 + (1 << 16) <= WIDE_LEN);

/// The wide-table indexes for position `p` of the level `v` views: `coder::rows`
/// with every digit in its own bit field (see `lanes::widen`). `bv3` is each
/// lane's count bucket, already shifted by 3; `mbv` each lane's mate bucket.
///
/// # Safety
/// `v` must be the view of buffers that hold position `p` with [`PAD`] positions
/// before it and after it: the neighbours read are at most 48 back (level 0) and
/// 5 * 8 ahead (level 1).
#[target_feature(enable = "neon")]
#[inline]
unsafe fn idx6(v: &Level, p: usize, bv3: uint8x16_t, mbv: uint8x16_t) -> Idx {
    let lv = v.lv;
    let none = vdupq_n_u8(NONE);
    let (after, at_after) = v.after(p);
    // SAFETY: the caller's contract is that every position loaded exists: each
    // pointer of `v` is at most 48 positions before or 40 after position 0.
    let (l1, l3, l5, r1, r3, r5, mate, mq, before, here, after) = unsafe {
        let (r1, r3, r5) = if lv == 0 {
            (none, none, none)
        } else {
            (ld(v.r1, p), ld(v.r3, p), ld(v.r5, p))
        };
        let (mate, mq) = match v.mq {
            Some(mq) => (1, ld(mq, p)),
            None => (0, none),
        };
        (
            ld(v.l1, p),
            ld(v.l3, p),
            ld(v.l5, p),
            r1,
            r3,
            r5,
            mate,
            mq,
            ld(v.before, p),
            ld(v.before, p + 1),
            ld(after, at_after),
        )
    };
    // Left neighbour in bits 0-2, right neighbour in bits 3-5.
    let lr1 = vsliq_n_u8::<3>(l1, r1);
    let lr3 = vsliq_n_u8::<3>(l3, r3);
    let lr5 = vsliq_n_u8::<3>(l5, r5);
    let lr1_7 = shl::<7>(lr1);
    // The base after in bits 0-2, the one before in 3-5, this one in 6-8, then the
    // two neighbours from bit 9: a low byte and a high byte, interleaved.
    let tri_lo = vsliq_n_u8::<6>(vsliq_n_u8::<3>(after, before), here);
    let tri_hi = vsliq_n_u8::<1>(vshrq_n_u8::<2>(here), lr1);
    let tri = [
        vreinterpretq_u16_u8(vzip1q_u8(tri_lo, tri_hi)),
        vreinterpretq_u16_u8(vzip2q_u8(tri_lo, tri_hi)),
    ];
    let cyc = (p / 4).min(63);
    let base = |k: usize, low: usize| wide_base(k, lv) as usize + low;
    Idx {
        base: [
            base(0, mate),
            base(1, mate),
            base(2, mate + (cyc << 1)),
            base(3, 0),
            base(4, 0),
            base(5, cyc / 8),
        ],
        g: [
            or(shl::<1>(lr1), shl::<7>(lr3)),
            or(shl::<1>(vorrq_u8(mq, bv3)), lr1_7),
            lr1_7,
            tri,
            plus(shl::<5>(lr5), vsliq_n_u8::<2>(mbv, mq)),
            plus(shl::<6>(lr3), bv3),
        ],
    }
}

/// One step's probabilities for sixteen lanes, as [`lookup`] leaves them.
///
/// # Safety
/// As [`idx6`].
#[target_feature(enable = "neon")]
#[inline]
unsafe fn probs(
    wide: &Wide,
    v: &Level,
    p: usize,
    (bv3, mbv): (uint8x16_t, uint8x16_t),
    pp: &mut Row,
    s2: &mut [u16; LANES],
) {
    // SAFETY: the caller's contract.
    let i = unsafe { idx6(v, p, bv3, mbv) };
    lookup(wide, &i.base, &i.g, &mut pp.0, s2);
}

/// P(top), or P(role 1), of each lane of a step's probabilities.
#[target_feature(enable = "neon")]
#[inline]
fn first(pr: &V4) -> V4 {
    pr.map(|v| vandq_u32(v, vdupq_n_u32(0xFFFF)))
}
#[target_feature(enable = "neon")]
#[inline]
fn second(pr: &V4) -> V4 {
    pr.map(|v| vshrq_n_u32::<16>(v))
}

/// The decoder's rANS states and word streams.
///
/// Invariant, set up by [`decode`] and kept by the check after every step:
/// `ptr[k] <= end[k]`, and [`STREAM_PAD`] bytes are readable from `end[k]`.
struct Dec {
    x: [V4; SETS],
    ptr: [*const u8; SETS],
    end: [*const u8; SETS],
}

impl Dec {
    /// Decode one decision in the `active` lanes of set `k`: `coder::take` for
    /// each of them, in lane order. Returns the lanes that said yes.
    ///
    /// # Safety
    /// 32 bytes must be readable at `self.ptr[k]`. Advances `self.ptr[k]` by at
    /// most 32.
    #[target_feature(enable = "neon")]
    #[inline]
    unsafe fn round(&mut self, k: usize, p: &V4, active: &V4) -> V4 {
        let (one, low) = (vdupq_n_u32(ONE), vdupq_n_u32(ONE - 1));
        let zero = vdupq_n_u32(0);
        let (mut nx, mut need, mut yes) = ([zero; 4], [zero; 4], [zero; 4]);
        for i in 0..4 {
            let x = self.x[k][i];
            let slot = vandq_u32(x, low);
            let bit = vcgtq_u32(p[i], slot);
            let f = vbslq_u32(bit, p[i], vsubq_u32(one, p[i]));
            let start = vbicq_u32(p[i], bit);
            nx[i] = vmlaq_u32(vsubq_u32(slot, start), f, vshrq_n_u32::<SHIFT>(x));
            need[i] = vandq_u32(vcgtq_u32(vdupq_n_u32(1 << 16), nx[i]), active[i]);
            yes[i] = vandq_u32(bit, active[i]);
        }
        let m = bits(narrow(&need));
        for h in 0..2 {
            // The stream's next words go, in order, to the lanes that need one.
            // SAFETY: each half loads 16 bytes at `ptr` and advances it by at most
            // 16, inside the 32 the caller promises. `m[h]` is below 256.
            let w = unsafe {
                let w = vld1q_u8(self.ptr[k]);
                self.ptr[k] = self.ptr[k].add(usize::from(BYTES[m[h]]));
                vreinterpretq_u16_u8(vqtbl1q_u8(w, vld1q_u8(EXPAND[m[h]].as_ptr())))
            };
            // A lane that needs no word has a zero in `w`.
            let up = |i: usize| vbslq_u32(need[i], vshlq_n_u32::<16>(nx[i]), nx[i]);
            let (a, b) = (up(2 * h), up(2 * h + 1));
            nx[2 * h] = vaddw_u16(a, vget_low_u16(w));
            nx[2 * h + 1] = vaddw_high_u16(b, w);
        }
        for i in 0..4 {
            self.x[k][i] = vbslq_u32(active[i], nx[i], self.x[k][i]);
        }
        yes
    }
}

/// One step for sixteen lanes: "top?" for the active lanes, then "role 1?" for
/// those that were not, then "role 2?" for the rest. Returns each lane's role,
/// or [`NONE`] for a lane without this position, and the lanes that were not top.
///
/// # Safety
/// 96 bytes must be readable at `d.ptr[k]`: [`Dec`]'s invariant gives that.
#[target_feature(enable = "neon")]
#[inline]
unsafe fn dec_step(
    d: &mut Dec,
    k: usize,
    pr: &V4,
    active: &V4,
    s2: &[u16; LANES],
) -> (uint8x16_t, uint8x16_t) {
    // SAFETY: each of the three rounds loads at most 32 bytes past `ptr` and
    // advances it by at most 32, inside the 96 the caller promises.
    unsafe {
        let mut role = vbicq_u8(vdupq_n_u8(NONE), narrow(active));
        let top = d.round(k, &first(pr), active);
        let rest = without(active, &top);
        let lower = narrow(&rest);
        // Each no is a step to the next role; a mask is minus one.
        if any(lower) {
            role = vsubq_u8(role, lower);
            let one = d.round(k, &second(pr), &rest);
            let rest = without(&rest, &one);
            let no = narrow(&rest);
            if any(no) {
                role = vsubq_u8(role, no);
                let two = d.round(k, &row(&third(s2)), &rest);
                role = vsubq_u8(role, narrow(&without(&rest, &two)));
            }
        }
        (role, lower)
    }
}

/// The lanes that have position `p`.
#[target_feature(enable = "neon")]
#[inline]
fn has(lenv: &V4, p: usize) -> V4 {
    lenv.map(|l| vcgtq_u32(l, vdupq_n_u32(p as u32)))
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
    /// Each lane's class, if the reads have one.
    class: Option<&'a [u8; LANES]>,
    lens: &'a [i32; LANES],
    maxlen: usize,
    /// Each lane's mate bucket.
    mbv: uint8x16_t,
}

/// Decode one mate of a batch. Level 0 goes step by step, since each position's
/// context is the one before it; the other levels compute every probability of
/// the level first and then run the entropy decoder. Returns each lane's count
/// of non-top qualities.
#[target_feature(enable = "neon")]
#[inline(never)]
fn dec_mate(
    c: &mut DecPass<'_>,
    d: &mut Dec,
    t: &mut usize,
    pa: &mut [Row],
    sa: &mut [[u16; LANES]],
) -> Result<Counts> {
    let need = (c.maxlen + 2 * PAD) * LANES;
    assert!(c.q.len() >= need && c.tb.len() >= need && c.mq.is_none_or(|m| m.len() >= need));
    let qp = c.q.as_mut_ptr();
    let b = Bufs {
        q: qp,
        mq: c.mq.map(<[u8]>::as_ptr),
        tb: c.tb.as_ptr(),
        class: c.class.map(|c| c.as_ptr()),
    };
    let lenv = row(&c.lens.map(|n| n as u32));
    let mut known = Counts::zero();
    for (lv, &(first, stride)) in LEVELS.iter().enumerate() {
        let v = b.level(lv);
        let bv3 = known.map(&BUCKET3);
        if lv > 0 {
            for (n, p) in (first..c.maxlen).step_by(stride).enumerate() {
                // SAFETY: p < maxlen, and the buffers hold PAD positions on each side
                // of 0..maxlen (asserted above), so every position idx6 loads exists.
                unsafe { probs(c.wide, &v, p, (bv3, c.mbv), &mut pa[n], &mut sa[n]) };
            }
        }
        for (n, p) in (first..c.maxlen).step_by(stride).enumerate() {
            let k = *t % SETS;
            *t += 1;
            if lv == 0 {
                let bv3 = known.map(&BUCKET3);
                // SAFETY: as above.
                unsafe { probs(c.wide, &v, p, (bv3, c.mbv), &mut pa[n], &mut sa[n]) };
            }
            // SAFETY: `Dec`'s invariant gives dec_step its 96 readable bytes; position
            // PAD + p is inside `q` (asserted above).
            unsafe {
                let (role, lower) = dec_step(d, k, &row(&pa[n].0), &has(&lenv, p), &sa[n]);
                vst1q_u8(qp.add((PAD + p) * LANES), role);
                known.add(lower);
            }
            if d.ptr[k] > d.end[k] {
                return Err(Error::Malformed("stream ends early"));
            }
        }
    }
    Ok(known)
}

/// Decode one block: `coder::decode_scalar` with four four-lane vectors per step.
#[target_feature(enable = "neon")]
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
    let mut d = Dec {
        x: [row(&h.x[0]), row(&h.x[1])],
        ptr: [at(h.at[0]), at(h.at[1])],
        end: [at(h.end[0]), at(h.end[1])],
    };
    const { assert!(STREAM_PAD >= 96) };
    let mut sc = Scratch::new(blk.maxlen, blk.group, false);
    let mut out = vec![0u8; total];
    let mut to = ToValues::new(table.values());
    for bi in 0..blk.batches() {
        let bt = blk.batch(bi);
        let mut t = 0;
        let mut nt = Counts::zero();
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
                class: bt.class.as_ref().map(|c| &c[mate]),
                lens: &bt.lens[mate],
                maxlen: bt.maxlen[mate],
                mbv: nt.map(&MATE_BUCKET),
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
    let start = vdupq_n_u32(1 << 16);
    for &x in d.x.iter().flatten() {
        if vminvq_u32(vceqq_u32(x, start)) == 0 {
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
/// quotient below 2^18.
///
/// This is the one place this coder uses floating point (the intrinsics are not
/// arithmetic operators, so `clippy::float_arithmetic` does not see them; the
/// `allow` marks the spot). The result is exact, on any CPU and in any rounding
/// mode. `f` is exact in single precision. Turning `x` into a single and dividing
/// each have a relative error of at most 2^-23, so what comes out is within
/// 2^-21 of the true quotient relatively, and, that being below 2^18, within 2^-3
/// absolutely. Truncated, it is the wanted `q`, or `q - 1`, or `q + 1`; the
/// remainder it leaves is then in `[0, f)`, `[f, 2f)` or `[-f, 0)`, and says
/// which. Decoding uses no floating point at all.
#[allow(clippy::float_arithmetic)]
#[target_feature(enable = "neon")]
#[inline]
fn div(x: uint32x4_t, f: uint32x4_t) -> uint32x4_t {
    let q = vcvtq_u32_f32(vdivq_f32(vcvtq_f32_u32(x), vcvtq_f32_u32(f)));
    let r = vreinterpretq_s32_u32(vmlsq_u32(x, q, f));
    // A mask is minus one: subtracting it adds one.
    let low = vcgeq_s32(r, vreinterpretq_s32_u32(f));
    let high = vcltzq_s32(r);
    vaddq_u32(vsubq_u32(q, low), high)
}

/// The encoder's rANS states and where each stream's next word goes. It runs the
/// decoder's decisions in reverse and writes each stream backwards.
struct Enc {
    x: [V4; SETS],
    wp: [*mut u8; SETS],
}

impl Enc {
    /// Encode one decision (`yes`: the lanes that say yes) in the `active` lanes
    /// of set `k`: `coder::put` for each of them, in reverse lane order.
    ///
    /// # Safety
    /// 32 bytes must be writable below `self.wp[k]`. Moves `self.wp[k]` down by
    /// two bytes for each lane that renormalises.
    #[target_feature(enable = "neon")]
    #[inline]
    unsafe fn round(&mut self, k: usize, p: &V4, yes: &V4, active: &V4) {
        let one = vdupq_n_u32(ONE);
        let x = self.x[k];
        let f = zip(p, yes, |p, yes| vbslq_u32(yes, p, vsubq_u32(one, p)));
        let full = zip(&x, &f, |x, f| {
            vcgeq_u32(x, vshlq_n_u32::<{ 32 - SHIFT }>(f))
        });
        let need = zip(&full, active, |a, b| vandq_u32(a, b));
        let m = bits(narrow(&need));
        for h in [1, 0] {
            let words = vuzp1q_u16(
                vreinterpretq_u16_u32(x[2 * h]),
                vreinterpretq_u16_u32(x[2 * h + 1]),
            );
            // SAFETY: each half stores 16 bytes below `wp` and moves it down by at
            // most 16, inside the 32 the caller promises: the words wanted are at the
            // top of the store, and what is below them is overwritten by the next
            // store or left below the stream. `m[h]` is below 256.
            unsafe {
                let packed = vqtbl1q_u8(
                    vreinterpretq_u8_u16(words),
                    vld1q_u8(PACK_HIGH[m[h]].as_ptr()),
                );
                vst1q_u8(self.wp[k].sub(16), packed);
                self.wp[k] = self.wp[k].sub(usize::from(BYTES[m[h]]));
            }
        }
        for i in 0..4 {
            let before = vbslq_u32(need[i], vshrq_n_u32::<16>(x[i]), x[i]);
            // An active lane now has x < f << 18, so its quotient is below 2^18; the
            // other lanes divide zero.
            let q = div(vandq_u32(before, active[i]), f[i]);
            // (q << 14) + (x - q * f) + start, with one multiplication.
            let start = vbicq_u32(p[i], yes[i]);
            let nx = vmlaq_u32(vaddq_u32(before, start), q, vsubq_u32(one, f[i]));
            self.x[k][i] = vbslq_u32(active[i], nx, before);
        }
    }
}

/// One mate of a batch for [`enc_ctx`]: transposed buffers of at least
/// `(maxlen + 2 * PAD) * 16` bytes.
struct EncPass<'a> {
    wide: &'a Wide,
    /// This read's roles; [`NONE`] wherever a lane has no position.
    q: &'a [u8],
    /// Read 1's roles, when this is read 2.
    mq: Option<&'a [u8]>,
    tb: &'a [u8],
    /// Each lane's class, if the reads have one.
    class: Option<&'a [u8; LANES]>,
    maxlen: usize,
    /// Each lane's mate bucket.
    mbv: uint8x16_t,
}

/// A batch's steps in decode order: what [`enc_ctx`] leaves for [`enc_rounds`].
struct Steps<'a> {
    pp: &'a mut [Row],
    p2: &'a mut [Row],
    pos: &'a mut [u16],
    n: usize,
}

/// The lanes whose role is above `v` and that have this position.
#[target_feature(enable = "neon")]
#[inline]
fn above(role: uint8x16_t, v: u8) -> uint8x16_t {
    let present = vcltq_u8(role, vdupq_n_u8(NONE));
    vandq_u8(vcgtq_u8(role, vdupq_n_u8(v)), present)
}

/// The encoder's context pass for one mate: every step's probabilities, in the
/// order the decoder will want them. Returns each lane's count of non-top qualities.
#[target_feature(enable = "neon")]
#[inline(never)]
fn enc_ctx(c: &EncPass<'_>, out: &mut Steps<'_>) -> Counts {
    let need = (c.maxlen + 2 * PAD) * LANES;
    assert!(c.q.len() >= need && c.tb.len() >= need && c.mq.is_none_or(|m| m.len() >= need));
    let b = Bufs {
        q: c.q.as_ptr(),
        mq: c.mq.map(<[u8]>::as_ptr),
        tb: c.tb.as_ptr(),
        class: c.class.map(|c| c.as_ptr()),
    };
    let mut known = Counts::zero();
    for (lv, &(first, stride)) in LEVELS.iter().enumerate() {
        let v = b.level(lv);
        let mut bv3 = known.map(&BUCKET3);
        for p in (first..c.maxlen).step_by(stride) {
            let mut s2 = [0u16; LANES];
            let n = out.n;
            if lv == 0 {
                bv3 = known.map(&BUCKET3);
            }
            // SAFETY: p < maxlen, and the buffers hold PAD positions on each side of
            // 0..maxlen (asserted above), so every position loaded exists.
            let role = unsafe {
                probs(c.wide, &v, p, (bv3, c.mbv), &mut out.pp[n], &mut s2);
                ld(b.q, PAD + p)
            };
            if any(above(role, 1)) {
                out.p2[n].0 = third(&s2);
            }
            known.add(above(role, 0));
            out.pos[n] = p as u16;
            out.n += 1;
        }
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
#[target_feature(enable = "neon")]
#[inline(never)]
unsafe fn enc_rounds(e: &mut Enc, sc: &Scratch, n0: usize, n: usize) {
    for t in (0..n).rev() {
        let k = t % SETS;
        let p = usize::from(sc.pos[t]);
        let q = &sc.q[usize::from(t >= n0)];
        assert!((PAD + p + 1) * LANES <= q.len());
        // SAFETY: position PAD + p is inside `q` (asserted above); the rounds write
        // at most one word per lane per decision, which the caller's contract covers
        // for the whole batch.
        unsafe {
            let role = ld(q.as_ptr(), PAD + p);
            let pr = row(&sc.pp[t].0);
            let is = |v: u8| widen(vceqq_u8(role, vdupq_n_u8(v)));
            let lower = above(role, 0);
            if any(lower) {
                let rest = above(role, 1);
                if any(rest) {
                    e.round(k, &row(&sc.p2[t].0), &is(2), &widen(rest));
                }
                e.round(k, &second(&pr), &is(1), &widen(lower));
            }
            let present = widen(vcltq_u8(role, vdupq_n_u8(NONE)));
            e.round(k, &first(&pr), &is(0), &present);
        }
    }
}

/// Encode one block: `coder::encode_scalar` with four four-lane vectors per step.
/// `None` if a quality is not one of the table's values (the scalar coder
/// reports which).
#[target_feature(enable = "neon")]
pub(crate) fn encode(table: &Table, reads: &Reads<'_>, blk: &Block<'_>) -> Result<Option<Vec<u8>>> {
    let mut sc = Scratch::new(blk.maxlen, blk.group, true);
    let mut to = ToRoles::new(table.values());
    let mut streams: [Back; SETS] =
        std::array::from_fn(|_| Back::new(reads.quals.len() / 16 + 4096));
    let mut e = Enc {
        x: [[vdupq_n_u32(1 << 16); 4]; SETS],
        wp: [std::ptr::null_mut(); SETS],
    };
    for bi in (0..blk.batches()).rev() {
        let bt: Batch = blk.batch(bi);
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
        let mut nt = Counts::zero();
        let mut n0 = 0;
        for mate in 0..blk.group {
            n0 = steps.n;
            let pass = EncPass {
                wide: table.wide(),
                q: &sc.q[mate],
                mq: (mate == 1).then(|| sc.q[0].as_slice()),
                tb: &sc.b[mate],
                class: bt.class.as_ref().map(|c| &c[mate]),
                maxlen: bt.maxlen[mate],
                mbv: nt.map(&MATE_BUCKET),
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
        unsafe { enc_rounds(&mut e, &sc, n0, n) };
        for k in 0..SETS {
            // SAFETY: the rounds only moved `wp[k]` down from `top[k]`, inside the
            // one buffer `reserve` returned a pointer into.
            let wrote = unsafe { top[k].offset_from(e.wp[k]) };
            streams[k].wrote(wrote as usize);
        }
    }
    let mut x = [[0u32; LANES]; SETS];
    for k in 0..SETS {
        set_row(&mut x[k], &e.x[k]);
    }
    finish(&x, &streams).map(Some)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coder::{bucket, mate_bucket};

    #[test]
    fn bucket_tables_are_the_buckets() {
        for c in 0..16 {
            assert_eq!(usize::from(BUCKET3[c]), bucket(c) << 3);
            assert_eq!(usize::from(MATE_BUCKET[c]), mate_bucket(c));
        }
    }

    /// Counts past what a byte holds, up to the longest read, still land in the
    /// last bucket.
    #[test]
    fn counts_saturate() {
        // SAFETY: NEON is part of every aarch64 target with a standard library.
        unsafe { counts_saturate_neon() }
    }

    #[target_feature(enable = "neon")]
    fn counts_saturate_neon() {
        let mut c = Counts::zero();
        // SAFETY: the array is 16 bytes.
        let odd = unsafe { vld1q_u8([[0u8, 0xFF]; 8].as_flattened().as_ptr()) };
        for n in 1..=crate::lanes::MAX_LEN {
            c.add(odd);
            let mut got = [0u8; 16];
            // SAFETY: the array is 16 bytes.
            unsafe { vst1q_u8(got.as_mut_ptr(), c.map(&BUCKET3)) };
            assert_eq!(
                got.map(usize::from),
                std::array::from_fn(|l| if l % 2 == 1 { bucket(n) << 3 } else { 0 })
            );
        }
    }

    /// The division at the edges of every quotient step, for every divisor.
    #[test]
    fn division_is_exact() {
        // SAFETY: NEON is part of every aarch64 target with a standard library.
        unsafe { division_is_exact_neon() }
    }

    #[target_feature(enable = "neon")]
    fn division_is_exact_neon() {
        for f in 1..ONE {
            let limit = (u64::from(f) << (32 - SCALE)) - 1;
            for i in 0..64u64 {
                // Quotients from the smallest to the largest the encoder can meet.
                let q = ((1 << (32 - SCALE)) - 1) * i / 63;
                let at = q * u64::from(f);
                let x = [
                    at.saturating_sub(1),
                    at,
                    at + u64::from(f) - 1,
                    limit - i.min(limit),
                ]
                .map(|x| x.min(limit) as u32);
                let mut got = [0u32; 4];
                // SAFETY: both arrays are 16 bytes.
                unsafe { vst1q_u32(got.as_mut_ptr(), div(vld1q_u32(x.as_ptr()), vdupq_n_u32(f))) };
                assert_eq!(got, x.map(|x| x / f), "{x:?} / {f}");
            }
        }
    }
}
