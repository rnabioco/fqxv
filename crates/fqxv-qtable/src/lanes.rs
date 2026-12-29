//! What the vector coders (AVX2, AVX-512 and NEON) share: the table laid out for
//! them, the transposed buffers they work in, and the encoder's stream buffers.
//! The parts of the transposes that need vector instructions are in `lanes/x86.rs`
//! and `lanes/neon.rs`.
//!
//! `coder.rs` is the specification. Everything here serves coders that must
//! write and read the very same bytes, and is tested against it.

use crate::coder::HEADER;
use crate::{Error, LANES, LEVELS, NONE, OFFSETS, Result, SETS, SIG};

#[cfg(target_arch = "aarch64")]
mod neon;
#[cfg(target_arch = "x86_64")]
mod x86;

#[cfg(target_arch = "aarch64")]
pub(crate) use neon::lookup;
#[cfg(target_arch = "aarch64")]
use neon::{VecMap, in8, out8};
#[cfg(target_arch = "x86_64")]
use x86::{VecMap, in8, out8};

/// Positions of fill on each side of a transposed read. Contexts reach 48
/// positions back (level 0) and 40 ahead (level 1).
pub(crate) const PAD: usize = 48;
/// The longest read the vector coders take. A block with a longer read is coded
/// by the scalar coder: the working buffers are sixteen times the longest read,
/// and a step's position is kept in sixteen bits.
pub(crate) const MAX_LEN: usize = 1 << 14;
/// Zero bytes kept after the word streams, so that a step can load its words
/// without checking each load: a step loads at most 96 bytes past where it starts.
pub(crate) const STREAM_PAD: usize = 128;

/// Index bits of each table in the wide layout, per level: every digit of the
/// row index gets a power-of-two field (three bits for a role, a base or a
/// bucket), so that a vector builds the index with shifts and ORs.
const BITS: [u32; 6] = [13, 13, 13, 15, 11, 12];
/// Entries of the wide layout: the next power of two above what the six tables
/// need, so that any index masked with `WIDE_LEN - 1` is inside it.
pub(crate) const WIDE_LEN: usize = 1 << 19;
/// First entry of each table in the wide layout.
const WIDE_OFF: [usize; 6] = {
    let mut off = [0; 6];
    let mut k = 1;
    while k < 6 {
        off[k] = off[k - 1] + (LEVELS.len() << BITS[k - 1]);
        k += 1;
    }
    off
};
const _: () = assert!(WIDE_OFF[5] + (LEVELS.len() << BITS[5]) <= WIDE_LEN);

/// First wide entry of table `k` at level `lv`.
pub(crate) const fn wide_base(k: usize, lv: usize) -> i32 {
    (WIDE_OFF[k] + (lv << BITS[k])) as i32
}

/// The table re-indexed for the vector coders. Entry `wide_base(k, lv) + x`
/// holds the row of table `k` whose digits are the bit fields of `x` (the
/// layouts are spelled out in [`widen`] and in the `idx6` of each coder), as
/// three 16-bit fields: each logit plus 128. Six entries then add up, field by
/// field, to the three indexes into the sigmoid table, with no carry between
/// fields. Entries whose digits name no row hold zero logits; no context
/// reaches them.
///
/// Invariant, which [`lookup`] relies on and only [`widen`] can establish: each
/// of an entry's three fields is at most 255 and its top sixteen bits are zero,
/// so six entries sum to fields of at most 1530, inside the 2048-entry sigmoid table.
#[derive(Clone)]
pub(crate) struct Wide(Box<[u64; WIDE_LEN]>);

/// Build the [`Wide`] form of a table's rows.
pub(crate) fn widen(rows: &[[i8; 3]]) -> Wide {
    let pack = |e: [i8; 3]| {
        // -128..=127 becomes 0..=255: the invariant of `Wide`.
        let f = |v: i8| u64::from((i16::from(v) + 128) as u8);
        f(e[0]) | f(e[1]) << 16 | f(e[2]) << 32
    };
    let mut t = vec![pack([0; 3]); WIDE_LEN];
    for k in 0..6 {
        for lv in 0..LEVELS.len() {
            for x in 0..1usize << BITS[k] {
                let d = |sh: u32| (x >> sh) & 7;
                let roles = |digits: &[usize]| digits.iter().all(|&r| r <= NONE as usize);
                // The row `coder::rows` computes from these digits, when they are all valid.
                let row = match k {
                    0 => {
                        let (mate, l1, r1, l3, r3) = (x & 1, d(1), d(4), d(7), d(10));
                        roles(&[l1, r1, l3, r3])
                            .then(|| ((((lv * 5 + l1) * 5 + r1) * 5 + l3) * 5 + r3) * 2 + mate)
                    }
                    1 => {
                        let (mate, mq, bk, l1, r1) = (x & 1, d(1), d(4), d(7), d(10));
                        (roles(&[l1, r1, mq]) && bk < 6)
                            .then(|| ((((lv * 5 + l1) * 5 + r1) * 6 + bk) * 5 + mq) * 2 + mate)
                    }
                    2 => {
                        let (mate, cyc, l1, r1) = (x & 1, (x >> 1) & 63, d(7), d(10));
                        roles(&[l1, r1]).then(|| (((lv * 64 + cyc) * 2 + mate) * 5 + l1) * 5 + r1)
                    }
                    3 => {
                        let (after, before, here, l1, r1) = (d(0), d(3), d(6), d(9), d(12));
                        (roles(&[l1, r1]) && after < 6 && before < 6 && here < 6).then(|| {
                            ((((lv * 6 + here) * 6 + before) * 6 + after) * 5 + l1) * 5 + r1
                        })
                    }
                    4 => {
                        let (mb, mq, l5, r5) = (x & 3, d(2), d(5), d(8));
                        roles(&[mq, l5, r5]).then(|| (((lv * 4 + mb) * 5 + mq) * 5 + l5) * 5 + r5)
                    }
                    _ => {
                        let (c8, bk, l3, r3) = (x & 7, d(3), d(6), d(9));
                        (roles(&[l3, r3]) && bk < 6)
                            .then(|| (((lv * 6 + bk) * 5 + l3) * 5 + r3) * 8 + c8)
                    }
                };
                if let Some(r) = row {
                    t[WIDE_OFF[k] + (lv << BITS[k]) + x] = pack(rows[OFFSETS[k] + r]);
                }
            }
        }
    }
    match t.into_boxed_slice().try_into() {
        Ok(wide) => Wide(wide),
        Err(_) => unreachable!("the vector was made with WIDE_LEN entries"),
    }
}

/// Sum each lane's six wide entries and look the first two fields up in the
/// sigmoid table: `pp[l]` gets P(top) in its low half and P(role 1) in its high
/// half, `s2[l]` the third field, which [`third`] looks up when a lane needs it.
///
/// # Safety
/// Every index in `gi` must be below [`WIDE_LEN`].
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(crate) unsafe fn lookup<const N: usize>(
    wide: &Wide,
    gi: &[[u32; N]; 6],
    pp: &mut [u32; N],
    s2: &mut [u16; N],
) {
    let table = wide.0.as_ptr();
    for l in 0..N {
        // SAFETY: the caller promises each index is below WIDE_LEN, the array's length.
        //
        // The reads are volatile so that they stay the plain loads they are written
        // as: a volatile read costs nothing here, and the compiler may not merge
        // several into a gather. Left alone, it turns this loop into gathers
        // wherever AVX-512 is enabled, which halved the AVX-512 coder's speed.
        let r = |k: usize| unsafe { table.add(gi[k][l] as usize).read_volatile() };
        let s = r(0) + r(1) + r(2) + r(3) + r(4) + r(5);
        // SAFETY: by `Wide`'s invariant each 16-bit field of the sum is at most
        // 6 * 255 = 1530, below the sigmoid table's 2048 entries. (Unchecked
        // because this loop is the coders' hot spot: a mask or a bounds check on
        // each of the two lookups cost several percent.)
        let sig = |i: u16| unsafe { u32::from(*SIG.get_unchecked(usize::from(i))) };
        debug_assert!(s >> 48 == 0 && [s, s >> 16, s >> 32].iter().all(|f| f & 0xFFFF <= 1530));
        pp[l] = sig(s as u16) | sig((s >> 16) as u16) << 16;
        s2[l] = (s >> 32) as u16;
    }
}

/// P(role 2) for each lane, from the third fields [`lookup`] kept.
#[inline(always)]
pub(crate) fn third<const N: usize>(s2: &[u16; N]) -> [u32; N] {
    std::array::from_fn(|l| u32::from(SIG[usize::from(s2[l] & 0x7FF)]))
}

/// Sixteen lanes of 32-bit values, one step's worth, aligned for a vector.
#[derive(Clone, Copy)]
#[repr(C, align(64))]
pub(crate) struct Row(pub(crate) [u32; LANES]);

/// A block as the vector coders walk it.
pub(crate) struct Block<'a> {
    /// Length of each read.
    pub(crate) lens: &'a [u32],
    /// Start of each read (plus the total), from `starts`.
    pub(crate) st: &'a [usize],
    /// Reads per spot.
    pub(crate) group: usize,
    /// Each read's class, if the table is for reads that have one.
    pub(crate) classes: Option<&'a [u8]>,
    /// The longest read: at most [`MAX_LEN`].
    pub(crate) maxlen: usize,
}

/// One batch of up to sixteen spots. Lanes past the last spot have length zero.
pub(crate) struct Batch {
    /// Each lane's read length, per mate.
    pub(crate) lens: [[i32; LANES]; 2],
    /// Where each lane's read starts in the block's bases and qualities, per mate.
    pub(crate) off: [[usize; LANES]; 2],
    /// Each lane's class, per mate, if the reads have one.
    pub(crate) class: Option<[[u8; LANES]; 2]>,
    /// The longest read of each mate.
    pub(crate) maxlen: [usize; 2],
    /// The longest read of either mate.
    pub(crate) span: usize,
    /// Qualities in the batch.
    pub(crate) quals: usize,
}

impl Block<'_> {
    /// Batches in the block.
    pub(crate) fn batches(&self) -> usize {
        (self.lens.len() / self.group).div_ceil(LANES)
    }

    /// Batch `bi`.
    pub(crate) fn batch(&self, bi: usize) -> Batch {
        let nsp = (self.lens.len() / self.group - bi * LANES).min(LANES);
        let mut b = Batch {
            lens: [[0; LANES]; 2],
            off: [[0; LANES]; 2],
            class: self.classes.map(|_| [[0; LANES]; 2]),
            maxlen: [0; 2],
            span: 0,
            quals: 0,
        };
        for mate in 0..self.group {
            for l in 0..nsp {
                let ri = (bi * LANES + l) * self.group + mate;
                let n = self.lens[ri] as usize;
                b.lens[mate][l] = n as i32;
                b.off[mate][l] = self.st[ri];
                if let (Some(to), Some(classes)) = (&mut b.class, self.classes) {
                    to[mate][l] = classes[ri];
                }
                b.maxlen[mate] = b.maxlen[mate].max(n);
                b.quals += n;
            }
        }
        b.span = b.maxlen[0].max(b.maxlen[1]);
        b
    }
}

/// Working memory of one call. A transposed buffer holds position `p` of lane
/// `l` at byte `(PAD + p) * 16 + l`, with [`PAD`] positions of fill before
/// position 0 and after the longest read, so that a context can load a
/// neighbour's sixteen lanes without asking whether it exists.
pub(crate) struct Scratch {
    /// Roles of read 1 and read 2; fill is [`NONE`].
    pub(crate) q: [Vec<u8>; 2],
    /// Base codes of read 1 and read 2; fill is 5, "no base". The decoder uses only the first.
    pub(crate) b: [Vec<u8>; 2],
    /// Each step's P(top) and P(role 1), packed as [`lookup`] leaves them.
    pub(crate) pp: Vec<Row>,
    /// Each step's P(role 2), where a lane needs it (encoder).
    pub(crate) p2: Vec<Row>,
    /// Each step's third fields (decoder).
    pub(crate) s2: Vec<[u16; LANES]>,
    /// Each step's position (encoder).
    pub(crate) pos: Vec<u16>,
}

impl Scratch {
    /// Buffers for reads of at most `maxlen`. The encoder keeps every step of a
    /// batch (one per position of each mate); the decoder one level's.
    pub(crate) fn new(maxlen: usize, group: usize, encoder: bool) -> Self {
        let n = (maxlen + 2 * PAD) * LANES;
        let steps = if encoder { group * maxlen } else { maxlen } + 1;
        let (mates, enc) = (usize::from(group == 2), usize::from(encoder));
        Self {
            q: [vec![NONE; n], vec![NONE; n * mates]],
            b: [vec![5; n], vec![5; n * mates * enc]],
            pp: vec![Row([0; LANES]); steps],
            p2: vec![Row([0; LANES]); steps * enc],
            s2: vec![[0; LANES]; steps * (1 - enc)],
            pos: vec![0; steps * enc],
        }
    }
}

/// The transposed buffers a context reads: this read's roles, read 1's roles
/// when this is read 2, and this read's base codes. `class` is the sixteen lanes'
/// classes, which take the place of the base after, if there are any.
#[derive(Clone, Copy)]
pub(crate) struct Bufs {
    pub(crate) q: *const u8,
    pub(crate) mq: Option<*const u8>,
    pub(crate) tb: *const u8,
    pub(crate) class: Option<*const u8>,
}

/// One level's view of [`Bufs`]: each pointer is to the lanes that position 0's
/// context reads, so that position `p`'s are `16 * p` bytes further on. Keeping
/// the six neighbours' addresses per level, rather than working them out at
/// every step, is worth a few percent.
#[derive(Clone, Copy)]
pub(crate) struct Level {
    pub(crate) lv: usize,
    /// This read's roles at `-s` and `+s`, `-3s` and `+3s`, `-5s` and `+5s`; at
    /// level 0, at -16, -32 and -48 (the right-hand three are not read there).
    pub(crate) l1: *const u8,
    pub(crate) r1: *const u8,
    pub(crate) l3: *const u8,
    pub(crate) r3: *const u8,
    pub(crate) l5: *const u8,
    pub(crate) r5: *const u8,
    /// Read 1's roles at the same position, when this is read 2.
    pub(crate) mq: Option<*const u8>,
    /// This read's base codes one position back; the position itself follows.
    pub(crate) before: *const u8,
    /// Its base codes one position on, or its class.
    after: *const u8,
    /// All ones if `after` moves with the position, and zero if it is a class.
    after_moves: usize,
}

impl Level {
    /// Where the last digit of the base table is for position `p`: the base after it, or
    /// the reads' class. As a pointer and a position to load from it.
    #[inline(always)]
    pub(crate) fn after(&self, p: usize) -> (*const u8, usize) {
        (self.after, p & self.after_moves)
    }
}

impl Bufs {
    /// The view for level `lv`. Only forms addresses, with `wrapping_add`: at
    /// level 0 the right-hand ones can lie past a short buffer's end, and `idx6`
    /// never loads through them at that level.
    pub(crate) fn level(&self, lv: usize) -> Level {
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
            after: self
                .class
                .unwrap_or(self.tb.wrapping_add((PAD + 1) * LANES)),
            after_moves: if self.class.is_some() { 0 } else { usize::MAX },
        }
    }
}
const _: () = assert!(PAD >= 48 && 5 * LEVELS[1].0 < PAD);

/// How a transpose turns bytes of the block into bytes of a buffer, or back.
pub(crate) trait Map {
    /// One byte. [`VecMap`] has the same mapping for thirty-two at once.
    fn byte(&mut self, b: u8) -> u8;
}

/// Quality bytes to roles. Remembers whether every quality was one of the table's values.
pub(crate) struct ToRoles {
    /// The role of each byte, or 0xFF.
    lut: [u8; 256],
    /// For each low nibble, and each high nibble: bit `r` is set if the value of
    /// role `r` has that nibble. The AND of a byte's two entries is then the one
    /// bit of the role whose value the byte is, or zero.
    lo: [u8; 16],
    hi: [u8; 16],
    /// The role of each one-bit mask.
    role_of: [u8; 16],
    known: bool,
    /// Bytewise minimum of every vector's masks: zero where a quality matched no value.
    min: [u8; 32],
}

impl ToRoles {
    pub(crate) fn new(values: &[u8]) -> Self {
        let (mut lut, mut lo, mut hi, mut role_of) = ([0xFF; 256], [0; 16], [0; 16], [0; 16]);
        for (role, &q) in values.iter().enumerate().take(4) {
            lut[usize::from(q)] = role as u8;
            lo[usize::from(q & 15)] |= 1 << role;
            hi[usize::from(q >> 4)] |= 1 << role;
            role_of[1 << role] = role as u8;
        }
        Self {
            lut,
            lo,
            hi,
            role_of,
            known: true,
            min: [0xFF; 32],
        }
    }

    /// Whether every quality mapped so far is one of the table's values.
    pub(crate) fn all_known(&self) -> bool {
        self.known && !self.min.contains(&0)
    }
}

impl Map for ToRoles {
    #[inline(always)]
    fn byte(&mut self, b: u8) -> u8 {
        let r = self.lut[usize::from(b)];
        self.known &= r != 0xFF;
        r & 3
    }
}

/// `coder::base_code` as a table.
static BASE: [u8; 256] = {
    let mut t = [4; 256];
    let mut i = 0;
    while i < 4 {
        t[b"ACGT"[i] as usize] = i as u8;
        t[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    t
};

/// Base bytes to the codes the contexts use: `A`, `C`, `G`, `T` in either case
/// are 0 to 3, anything else is 4.
pub(crate) struct ToBases;

impl Map for ToBases {
    #[inline(always)]
    fn byte(&mut self, b: u8) -> u8 {
        BASE[usize::from(b)]
    }
}

/// Roles back to quality bytes. Remembers the largest role it saw, so that a
/// stream that decodes to a role the table has no value for is refused.
pub(crate) struct ToValues {
    /// The value of each role; zero past the table's values.
    vals: [u8; 16],
    n: u8,
    max: u8,
    maxv: [u8; 32],
}

impl ToValues {
    pub(crate) fn new(values: &[u8]) -> Self {
        let mut vals = [0; 16];
        let n = values.len().min(4);
        vals[..n].copy_from_slice(&values[..n]);
        Self {
            vals,
            n: n as u8,
            max: 0,
            maxv: [0; 32],
        }
    }

    /// Whether every role mapped so far has a value. Meaningless before any role is mapped.
    pub(crate) fn all_valued(&self) -> bool {
        self.maxv.iter().fold(self.max, |m, &r| m.max(r)) < self.n
    }
}

impl Map for ToValues {
    #[inline(always)]
    fn byte(&mut self, r: u8) -> u8 {
        self.max = self.max.max(r);
        self.vals[usize::from(r & 15)]
    }
}

/// The positions a transpose does eight at a time, given the shortest lane's
/// length: each block's first position, and the number of positions covered.
/// The last block is moved back to end at the shortest lane's end, so it may
/// overlap the one before; a batch whose shortest lane is under eight (a
/// missing or empty lane, say) has no blocks and goes bytewise.
fn blocks(shortest: usize) -> (impl Iterator<Item = usize>, usize) {
    let n = if shortest >= 8 {
        shortest.div_ceil(8)
    } else {
        0
    };
    (
        (0..n).map(move |i| (i * 8).min(shortest - 8)),
        if n > 0 { shortest } else { 0 },
    )
}

/// Reads of the block (one per lane, `lens[l]` bytes at `src[off[l]..]`) into
/// the transposed buffer `dst`, through `map`. Positions a lane does not have,
/// up to `span + PAD`, get `fill`.
///
/// Positions every lane has go eight at a time through an 8x8 byte transpose
/// of each half of the lanes (see [`blocks`]); the rest one byte at a time.
///
/// # Safety
/// AVX2 or NEON, as the architecture has it.
#[inline(always)]
unsafe fn transpose_in<M: VecMap>(
    dst: &mut [u8],
    src: &[u8],
    off: &[usize; LANES],
    lens: &[i32; LANES],
    span: usize,
    fill: u8,
    map: &mut M,
) {
    dst[PAD * LANES..(span + 2 * PAD) * LANES].fill(fill);
    let mut shortest = usize::MAX;
    for l in 0..LANES {
        let n = lens[l] as usize;
        assert!(n <= span && off[l] <= src.len() && n <= src.len() - off[l]);
        shortest = shortest.min(n);
    }
    let (d, s) = (dst.as_mut_ptr(), src.as_ptr());
    let (starts, done) = blocks(shortest);
    for p in starts {
        // SAFETY: AVX2 or NEON is the caller's contract. p + 8 <= shortest <= lens[l] for
        // every lane, and each lane's off + len is inside `src` (asserted above), so
        // the 8-byte loads are of readable bytes. The stores are of positions PAD + p
        // to PAD + p + 7, all below PAD + shortest <= PAD + span: inside
        // the range of `dst` the fill above has just bounds-checked.
        unsafe { in8(s, off, p, d.add((PAD + p) * LANES), map) };
    }
    for l in 0..LANES {
        for p in done..lens[l] as usize {
            dst[(PAD + p) * LANES + l] = map.byte(src[off[l] + p]);
        }
    }
}

/// The reverse of [`transpose_in`]: lanes of the transposed buffer `q` out to
/// the reads of the block, through `map`.
///
/// # Safety
/// AVX2 or NEON, as the architecture has it.
#[inline(always)]
unsafe fn transpose_out<M: VecMap>(
    q: &[u8],
    dst: &mut [u8],
    off: &[usize; LANES],
    lens: &[i32; LANES],
    map: &mut M,
) {
    let (mut shortest, mut longest) = (usize::MAX, 0);
    for l in 0..LANES {
        let n = lens[l] as usize;
        assert!(off[l] <= dst.len() && n <= dst.len() - off[l]);
        (shortest, longest) = (shortest.min(n), longest.max(n));
    }
    assert!((PAD + longest) * LANES <= q.len());
    let (s, d) = (q.as_ptr(), dst.as_mut_ptr());
    let (starts, done) = blocks(shortest);
    for p in starts {
        // SAFETY: AVX2 or NEON is the caller's contract. The loads are of
        // positions PAD + p to PAD + p + 7, all below PAD + shortest <= PAD +
        // longest: inside `q` (asserted above). Each store is 8 bytes at p of a lane
        // whose length is at least shortest >= p + 8, and whose off + len is inside
        // `dst` (asserted above).
        unsafe { out8(s.add((PAD + p) * LANES), d, off, p, map) };
    }
    for l in 0..LANES {
        for p in done..lens[l] as usize {
            dst[off[l] + p] = map.byte(q[(PAD + p) * LANES + l]);
        }
    }
}

/// One mate of a batch, for the transposes below.
pub(crate) struct Mate<'a> {
    /// Where each lane's read starts.
    pub(crate) off: &'a [usize; LANES],
    /// Each lane's read length.
    pub(crate) lens: &'a [i32; LANES],
    /// The batch's longest read: the buffer is filled to `span + PAD`.
    pub(crate) span: usize,
}

/// Quality bytes of one mate into a transposed buffer of roles.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[inline(never)]
pub(crate) fn roles_in(dst: &mut [u8], quals: &[u8], m: &Mate<'_>, map: &mut ToRoles) {
    // SAFETY: AVX2 or NEON is enabled here.
    unsafe { transpose_in(dst, quals, m.off, m.lens, m.span, NONE, map) };
}

/// Base bytes of one mate into a transposed buffer of base codes.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[inline(never)]
pub(crate) fn bases_in(dst: &mut [u8], bases: &[u8], m: &Mate<'_>) {
    // SAFETY: AVX2 or NEON is enabled here.
    unsafe { transpose_in(dst, bases, m.off, m.lens, m.span, 5, &mut ToBases) };
}

/// A transposed buffer of roles out to the quality bytes of one mate.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
#[inline(never)]
pub(crate) fn values_out(q: &[u8], out: &mut [u8], m: &Mate<'_>, map: &mut ToValues) {
    // SAFETY: AVX2 or NEON is enabled here.
    unsafe { transpose_out(q, out, m.off, m.lens, map) };
}

/// One state set's word stream while encoding. rANS decodes in the reverse of
/// the order it encodes, so the stream is written from the end of a buffer
/// toward its start; the buffer grows at the front when a batch could outrun it.
pub(crate) struct Back {
    buf: Vec<u8>,
    /// The stream so far is `buf[at..]`.
    at: usize,
}

impl Back {
    pub(crate) fn new(capacity: usize) -> Self {
        Self {
            buf: vec![0; capacity],
            at: capacity,
        }
    }

    /// Make sure `room` bytes are writable below the start of the stream, and
    /// return a pointer to that start: bytes `ptr - room .. ptr` may be written
    /// until the next call of a method of `self`.
    pub(crate) fn reserve(&mut self, room: usize) -> *mut u8 {
        if self.at < room {
            let used = self.buf.len() - self.at;
            let capacity = (2 * self.buf.len()).max(used + room);
            let mut grown = vec![0; capacity];
            grown[capacity - used..].copy_from_slice(&self.buf[self.at..]);
            (self.buf, self.at) = (grown, capacity - used);
        }
        // SAFETY: `at` is at most the buffer's length.
        unsafe { self.buf.as_mut_ptr().add(self.at) }
    }

    /// Record that the `n` bytes below the start of the stream were written.
    pub(crate) fn wrote(&mut self, n: usize) {
        assert!(n <= self.at);
        self.at -= n;
    }

    /// The stream so far.
    pub(crate) fn bytes(&self) -> &[u8] {
        &self.buf[self.at..]
    }
}

/// The coded block: the states, each stream's length in words, the streams.
pub(crate) fn finish(x: &[[u32; LANES]; SETS], streams: &[Back; SETS]) -> Result<Vec<u8>> {
    let mut out =
        Vec::with_capacity(HEADER + streams.iter().map(|s| s.bytes().len()).sum::<usize>());
    for lane in x.iter().flatten() {
        out.extend_from_slice(&lane.to_le_bytes());
    }
    for s in streams {
        let words =
            u32::try_from(s.bytes().len() / 2).map_err(|_| Error::Shape("block too large"))?;
        out.extend_from_slice(&words.to_le_bytes());
    }
    for s in streams {
        out.extend_from_slice(s.bytes());
    }
    Ok(out)
}

/// The word streams of `src` (everything after the header) with [`STREAM_PAD`]
/// zero bytes after them. `src` must be at least [`HEADER`] long.
pub(crate) fn padded(src: &[u8]) -> Vec<u8> {
    let body = &src[HEADER..];
    let mut buf = Vec::with_capacity(body.len() + STREAM_PAD);
    buf.extend_from_slice(body);
    buf.resize(body.len() + STREAM_PAD, 0);
    buf
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coder::base_code;

    /// A map's vector form, or `None` on a CPU that cannot run it.
    fn through<M: VecMap>(map: &mut M, x: &[u8; 32]) -> Option<[u8; 32]> {
        #[cfg(target_arch = "x86_64")]
        // SAFETY: AVX2 was just detected.
        return std::is_x86_feature_detected!("avx2").then(|| unsafe { x86::through(map, x) });
        #[cfg(target_arch = "aarch64")]
        // SAFETY: NEON is part of every aarch64 target with a standard library.
        return Some(unsafe { neon::through(map, x) });
    }

    /// Every byte value, in every position of a vector.
    fn all_bytes() -> impl Iterator<Item = [u8; 32]> {
        (0..=255u8).map(|b| std::array::from_fn(|i| b.wrapping_add((i as u8).wrapping_mul(37))))
    }

    #[test]
    fn base_maps_are_base_code() {
        for b in 0..=255u8 {
            assert_eq!(usize::from(ToBases.byte(b)), base_code(b));
        }
        for x in all_bytes() {
            if let Some(y) = through(&mut ToBases, &x) {
                assert_eq!(y.map(usize::from), x.map(base_code));
            }
        }
    }

    #[test]
    fn role_and_value_maps_follow_the_table() {
        // Values sharing nibbles with each other, and the extremes.
        for values in [
            &b"F:,#"[..],
            &[0xFF, 0x7F, 0x0F, 0x00],
            &[0x21, 0x12, 0x11],
            b"I",
            &[],
        ] {
            let role = |b: u8| values.iter().position(|&v| v == b);
            for x in all_bytes() {
                let mut to = ToRoles::new(values);
                let bytewise = x.map(|b| to.byte(b));
                assert_eq!(to.all_known(), x.iter().all(|&b| role(b).is_some()));
                assert_eq!(bytewise, x.map(|b| role(b).unwrap_or(3) as u8 & 3));
                let mut to = ToRoles::new(values);
                if let Some(y) = through(&mut to, &x) {
                    assert_eq!(to.all_known(), x.iter().all(|&b| role(b).is_some()));
                    for (i, &b) in x.iter().enumerate() {
                        if let Some(r) = role(b) {
                            assert_eq!(usize::from(y[i]), r);
                        }
                    }
                }
            }
            for top in 0..4u8 {
                // Roles 0..=top, in every position.
                let x: [u8; 32] = std::array::from_fn(|i| (i as u8 * 3 + top) % (top + 1));
                let want = x.map(|r| values.get(usize::from(r)).copied().unwrap_or(0));
                let mut to = ToValues::new(values);
                assert_eq!(x.map(|r| to.byte(r)), want);
                assert_eq!(to.all_valued(), usize::from(top) < values.len());
                let mut to = ToValues::new(values);
                if let Some(y) = through(&mut to, &x) {
                    assert_eq!(y, want);
                    assert_eq!(to.all_valued(), usize::from(top) < values.len());
                }
            }
        }
    }

    #[test]
    fn blocks_cover_the_shortest_lane() {
        for shortest in 0..100 {
            let (starts, done) = blocks(shortest);
            let mut seen = vec![false; shortest];
            for p in starts {
                assert!(p + 8 <= shortest);
                seen[p..p + 8].fill(true);
            }
            assert_eq!(done, if shortest >= 8 { shortest } else { 0 });
            assert!(seen[..done].iter().all(|&s| s));
        }
    }

    /// The wide table holds every row where the vector coders' digits put it,
    /// and keeps the invariant `lookup` needs.
    #[test]
    fn wide_fields_are_bytes() {
        let rows: Vec<[i8; 3]> = (0..crate::ROWS)
            .map(|i| {
                [
                    (i * 7) as i8,
                    (i * 13 + 5) as i8,
                    [i8::MIN, 0, i8::MAX][i % 3],
                ]
            })
            .collect();
        let wide = widen(&rows);
        assert!(
            wide.0
                .iter()
                .all(|e| e >> 48 == 0 && (0..3).all(|f| (e >> (16 * f)) & 0xFFFF <= 255))
        );
    }
}
