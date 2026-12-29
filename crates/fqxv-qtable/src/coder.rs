//! The coder: contexts, the lane layout and the binary rANS.
//!
//! The scalar functions here are the specification of the stream. [`encode`]
//! and [`decode`] run the fastest coder the CPU has; the vector coders
//! (`avx2.rs`, `avx512.rs`, `neon.rs`) write and read the same bytes.

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
use crate::lanes::{Block, MAX_LEN};
use crate::{
    CLASSES, Error, LANES, LEVELS, NONE, OFFSETS, ONE, Reads, Result, SCALE, SETS, SIG, Table,
    starts,
};

/// Bucket of a read's count of non-top qualities known so far: 0, 1, 2, 3-4, 5-8, more.
pub(crate) fn bucket(c: usize) -> usize {
    usize::from(c > 0)
        + usize::from(c > 1)
        + usize::from(c > 2)
        + usize::from(c > 4)
        + usize::from(c > 8)
}
/// Bucket of the mate's count of non-top qualities: 0, 1-3, 4-9, more.
pub(crate) fn mate_bucket(c: usize) -> usize {
    usize::from(c > 0) + usize::from(c > 3) + usize::from(c > 9)
}
pub(crate) fn base_code(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// One read as the contexts see it.
pub(crate) struct Lane<'a> {
    /// Roles; [`NONE`] where not decoded yet. Contexts only read earlier levels.
    pub(crate) q: &'a [u8],
    /// Read 1's roles, when this is read 2.
    pub(crate) mate_q: Option<&'a [u8]>,
    pub(crate) bases: &'a [u8],
    /// Read 1's count of non-top qualities, bucketed; 0 for read 1.
    pub(crate) mate_bucket: usize,
    /// What stands in for the base after every position, if anything does.
    pub(crate) class: Option<u8>,
}

/// The six table rows for position `p` of level `lv`. `bk` is the read's own count bucket.
#[inline]
pub(crate) fn rows(lane: &Lane<'_>, lv: usize, p: usize, bk: usize) -> [usize; 6] {
    let at = |v: &[u8], i: isize| {
        if i < 0 || i as usize >= v.len() {
            NONE as usize
        } else {
            v[i as usize] as usize
        }
    };
    let (q, pi, n) = (lane.q, p as isize, NONE as usize);
    let (l1, r1, l3, r3, l5, r5) = if lv == 0 {
        (at(q, pi - 16), n, at(q, pi - 32), n, at(q, pi - 48), n)
    } else {
        let s = LEVELS[lv].0 as isize;
        (
            at(q, pi - s),
            at(q, pi + s),
            at(q, pi - 3 * s),
            at(q, pi + 3 * s),
            at(q, pi - 5 * s),
            at(q, pi + 5 * s),
        )
    };
    let mate = usize::from(lane.mate_q.is_some());
    let mq = lane.mate_q.map_or(n, |m| at(m, pi));
    let b = lane.bases;
    let here = base_code(b[p]);
    let before = if p > 0 { base_code(b[p - 1]) } else { 5 };
    let after = match lane.class {
        Some(class) => usize::from(class),
        None if p + 1 < b.len() => base_code(b[p + 1]),
        None => 5,
    };
    let cyc = (p / 4).min(63);
    [
        OFFSETS[0] + ((((lv * 5 + l1) * 5 + r1) * 5 + l3) * 5 + r3) * 2 + mate,
        OFFSETS[1] + ((((lv * 5 + l1) * 5 + r1) * 6 + bk) * 5 + mq) * 2 + mate,
        OFFSETS[2] + (((lv * 64 + cyc) * 2 + mate) * 5 + l1) * 5 + r1,
        OFFSETS[3] + ((((lv * 6 + here) * 6 + before) * 6 + after) * 5 + l1) * 5 + r1,
        OFFSETS[4] + (((lv * 4 + lane.mate_bucket) * 5 + mq) * 5 + l5) * 5 + r5,
        OFFSETS[5] + (((lv * 6 + bk) * 5 + l3) * 5 + r3) * 8 + cyc / 8,
    ]
}

/// P(yes), 14-bit, for the three decisions at a position: top? role 1? role 2?
#[inline]
fn probs(table: &Table, r: &[usize; 6]) -> [u16; 3] {
    let mut sum = [0i32; 3];
    for &row in r {
        let e = table.rows[row];
        for k in 0..3 {
            sum[k] += i32::from(e[k]);
        }
    }
    // Six bytes sum to -768..=762, inside the table (which clamps at +-32 itself).
    sum.map(|s| SIG[(s + 768) as usize])
}

/// What one step of a batch codes: for each lane that has the position, the
/// three probabilities and (when encoding) the role.
#[derive(Clone, Copy)]
struct Step {
    p: [[u16; 3]; LANES],
    /// The role, or [`NONE`] for a lane without this position.
    role: [u8; LANES],
}

/// Read index of lane `l`'s read `mate` in batch `bi`.
fn read_index(bi: usize, l: usize, mate: usize, group: usize) -> usize {
    (bi * LANES + l) * group + mate
}

/// Which implementation codes the stream. All of them write and read the same
/// bytes; this exists so that tests and benchmarks can run each one.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Path {
    /// One lane at a time: the specification, and the only path off x86-64
    /// and 64-bit ARM.
    Scalar,
    /// Two eight-lane halves per step.
    Avx2,
    /// One sixteen-lane vector per step (AVX-512 F, BW, DQ and VL).
    Avx512,
    /// Four four-lane vectors per step (64-bit ARM).
    Neon,
}

impl Path {
    /// Every path; those of one architecture slowest first.
    pub const ALL: [Self; 4] = [Self::Scalar, Self::Avx2, Self::Avx512, Self::Neon];

    /// Whether this CPU can run the path.
    #[must_use]
    pub fn available(self) -> bool {
        match self {
            Self::Scalar => true,
            #[cfg(target_arch = "x86_64")]
            Self::Avx2 => {
                std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
            }
            #[cfg(target_arch = "x86_64")]
            Self::Avx512 => {
                Self::Avx2.available()
                    && std::is_x86_feature_detected!("avx512f")
                    && std::is_x86_feature_detected!("avx512bw")
                    && std::is_x86_feature_detected!("avx512dq")
                    && std::is_x86_feature_detected!("avx512vl")
            }
            #[cfg(not(target_arch = "x86_64"))]
            Self::Avx2 | Self::Avx512 => false,
            // The coder takes a vector's byte order in memory for granted.
            #[cfg(target_arch = "aarch64")]
            Self::Neon => {
                cfg!(target_endian = "little") && std::arch::is_aarch64_feature_detected!("neon")
            }
            #[cfg(not(target_arch = "aarch64"))]
            Self::Neon => false,
        }
    }

    /// The fastest path this CPU can run: what [`encode`] and [`decode`] use.
    #[must_use]
    pub fn best() -> Self {
        if Self::Avx512.available() {
            Self::Avx512
        } else if Self::Avx2.available() {
            Self::Avx2
        } else if Self::Neon.available() {
            Self::Neon
        } else {
            Self::Scalar
        }
    }
}

/// The block for a vector coder, or `None` when the scalar coder has to take
/// it: a read longer than the vector coders' buffers allow, or no qualities at all.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
fn vector_block<'a>(
    lens: &'a [u32],
    st: &'a [usize],
    group: usize,
    classes: Option<&'a [u8]>,
) -> Option<Block<'a>> {
    let maxlen = lens.iter().copied().max().unwrap_or(0) as usize;
    // A block without qualities is not worth the vector coders' table.
    (maxlen > 0 && maxlen <= MAX_LEN).then_some(Block {
        lens,
        st,
        group,
        classes,
        maxlen,
    })
}

/// Encode one block. The table must hold every quality value in it.
///
/// Runs the fastest coder the CPU has (AVX-512, AVX2, NEON or scalar); the bytes are
/// the same whichever runs.
///
/// # Errors
/// If the lengths do not describe the data, or a quality is not in the table.
pub fn encode(table: &Table, reads: &Reads<'_>) -> Result<Vec<u8>> {
    encode_any(Path::best(), table, reads, None)
}

/// [`encode`] for reads that each have a class, which takes the place of the base after
/// every position (see [`Table::fit_classed`]).
///
/// # Errors
/// As [`encode`], and if `classes` is not one class for each read, each below
/// [`CLASSES`].
pub fn encode_classed(table: &Table, reads: &Reads<'_>, classes: &[u8]) -> Result<Vec<u8>> {
    encode_any(Path::best(), table, reads, Some(classes))
}

/// Check that there is one class for each read.
pub(crate) fn check_classes(classes: Option<&[u8]>, lens: &[u32]) -> Result<()> {
    match classes {
        Some(c) if c.len() != lens.len() || c.iter().any(|&c| c >= CLASSES) => {
            Err(Error::Shape("read classes do not match the reads"))
        }
        _ => Ok(()),
    }
}

/// [`encode`] on a chosen path.
///
/// # Errors
/// As [`encode`], and [`Error::Unsupported`] if the CPU cannot run `path`.
#[doc(hidden)]
pub fn encode_with(path: Path, table: &Table, reads: &Reads<'_>) -> Result<Vec<u8>> {
    encode_any(path, table, reads, None)
}

/// [`encode_with`] or, with `classes`, [`encode_classed`] on a chosen path.
///
/// # Errors
/// As those.
#[doc(hidden)]
pub fn encode_any(
    path: Path,
    table: &Table,
    reads: &Reads<'_>,
    classes: Option<&[u8]>,
) -> Result<Vec<u8>> {
    check_classes(classes, reads.lens)?;
    if !path.available() {
        return Err(Error::Unsupported("the CPU cannot run this path"));
    }
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if path != Path::Scalar {
        let st = starts(
            reads.lens,
            reads.group,
            reads.bases.len(),
            Some(reads.quals.len()),
        )?;
        if let Some(blk) = vector_block(reads.lens, &st, reads.group, classes) {
            let coded = match path {
                // SAFETY: `available` saw every feature the function is compiled for.
                #[cfg(target_arch = "x86_64")]
                Path::Avx512 => unsafe { crate::avx512::encode(table, reads, &blk) },
                // SAFETY: as above.
                #[cfg(target_arch = "x86_64")]
                Path::Avx2 => unsafe { crate::avx2::encode(table, reads, &blk) },
                // SAFETY: as above.
                #[cfg(target_arch = "aarch64")]
                Path::Neon => unsafe { crate::neon::encode(table, reads, &blk) },
                _ => unreachable!("not available on this architecture"),
            }?;
            // `None`: a quality the table does not hold. The scalar coder names it.
            if let Some(coded) = coded {
                return Ok(coded);
            }
        }
    }
    encode_scalar(table, reads, classes)
}

/// The scalar encoder: the specification of the stream.
fn encode_scalar(table: &Table, reads: &Reads<'_>, classes: Option<&[u8]>) -> Result<Vec<u8>> {
    let st = starts(
        reads.lens,
        reads.group,
        reads.bases.len(),
        Some(reads.quals.len()),
    )?;
    let roles: Vec<u8> = reads
        .quals
        .iter()
        .map(|&q| table.role(q))
        .collect::<Result<_>>()?;
    let (g, nspots) = (reads.group, reads.lens.len() / reads.group);
    let mut x = [[1u32 << 16; LANES]; SETS];
    let mut words: [Vec<u16>; SETS] = Default::default();
    let mut steps: Vec<Step> = Vec::new();
    // rANS decodes in the reverse of the order it encodes: batches last to first, and each
    // batch's steps last to first, with the round and lane order reversed inside a step.
    for bi in (0..nspots.div_ceil(LANES)).rev() {
        let nsp = (nspots - bi * LANES).min(LANES);
        steps.clear();
        let mut mate_nt = [0usize; LANES];
        for mate in 0..g {
            let lanes: Vec<Lane<'_>> = (0..nsp)
                .map(|l| {
                    let ri = read_index(bi, l, mate, g);
                    let r1 = read_index(bi, l, 0, g);
                    Lane {
                        q: &roles[st[ri]..st[ri + 1]],
                        mate_q: (mate == 1).then(|| &roles[st[r1]..st[r1 + 1]]),
                        bases: &reads.bases[st[ri]..st[ri + 1]],
                        mate_bucket: if mate == 1 {
                            mate_bucket(mate_nt[l])
                        } else {
                            0
                        },
                        class: classes.map(|c| c[ri]),
                    }
                })
                .collect();
            let maxlen = lanes.iter().map(|l| l.q.len()).max().unwrap_or(0);
            let mut known = [0usize; LANES];
            for (lv, &(first, stride)) in LEVELS.iter().enumerate() {
                let mut bk: [usize; LANES] = std::array::from_fn(|l| bucket(known[l]));
                let mut new_nt = [0usize; LANES];
                let mut p = first;
                while p < maxlen {
                    let mut step = Step {
                        p: [[0; 3]; LANES],
                        role: [NONE; LANES],
                    };
                    for (l, lane) in lanes.iter().enumerate() {
                        if p < lane.q.len() {
                            step.p[l] = probs(table, &rows(lane, lv, p, bk[l]));
                            step.role[l] = lane.q[p];
                            new_nt[l] += usize::from(lane.q[p] != 0);
                            if lv == 0 {
                                bk[l] = bucket(new_nt[l]);
                            }
                        }
                    }
                    steps.push(step);
                    p += stride;
                }
                for l in 0..LANES {
                    known[l] += new_nt[l];
                }
            }
            mate_nt = known;
        }
        for (t, step) in steps.iter().enumerate().rev() {
            let k = t % SETS;
            for round in (0..3usize).rev() {
                for l in (0..LANES).rev() {
                    let role = step.role[l];
                    if role != NONE && role as usize >= round {
                        put(
                            &mut x[k][l],
                            &mut words[k],
                            u32::from(step.p[l][round]),
                            role as usize == round,
                        );
                    }
                }
            }
        }
    }
    let mut out = Vec::with_capacity(HEADER + 2 * words.iter().map(Vec::len).sum::<usize>());
    for lane in x.iter().flatten() {
        out.extend_from_slice(&lane.to_le_bytes());
    }
    for w in &words {
        let n = u32::try_from(w.len()).map_err(|_| Error::Shape("block too large"))?;
        out.extend_from_slice(&n.to_le_bytes());
    }
    for w in &words {
        for v in w.iter().rev() {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    Ok(out)
}

/// Encode one binary decision into a lane's state.
#[inline]
fn put(x: &mut u32, words: &mut Vec<u16>, p: u32, yes: bool) {
    let (f, start) = if yes { (p, 0) } else { (ONE - p, p) };
    let mut v = *x;
    if v >= f << (32 - SCALE) {
        words.push(v as u16);
        v >>= 16;
    }
    *x = ((v / f) << SCALE) + (v % f) + start;
}

/// One state set's word stream, read with bounds checks.
struct Words<'a> {
    src: &'a [u8],
    at: usize,
    end: usize,
}

/// Decode one binary decision from a lane's state.
#[inline]
fn take(x: &mut u32, w: &mut Words<'_>, p: u32) -> Result<bool> {
    let slot = *x & (ONE - 1);
    let yes = slot < p;
    let (f, start) = if yes { (p, 0) } else { (ONE - p, p) };
    // f * (x >> 14) < 2^14 * 2^18, and slot >= start whenever start is not 0: no overflow.
    let mut v = f * (*x >> SCALE) + slot - start;
    if v < 1 << 16 {
        if w.at + 2 > w.end {
            return Err(Error::Malformed("stream ends early"));
        }
        v = v << 16 | u32::from(u16::from_le_bytes([w.src[w.at], w.src[w.at + 1]]));
        w.at += 2;
    }
    *x = v;
    Ok(yes)
}

/// Bytes before the word streams: the states, then each stream's length in words.
pub(crate) const HEADER: usize = SETS * (LANES * 4 + 4);

/// A coded block's header: the states, and where each set's word stream lies
/// in the block (`HEADER <= at[k] <= end[k] <= src.len()`).
pub(crate) struct Head {
    pub(crate) x: [[u32; LANES]; SETS],
    pub(crate) at: [usize; SETS],
    pub(crate) end: [usize; SETS],
}

/// Read and check a coded block's header: the streams must fill the block exactly.
pub(crate) fn head(src: &[u8]) -> Result<Head> {
    if src.len() < HEADER {
        return Err(Error::Malformed("stream shorter than its header"));
    }
    let u32at = |o: usize| u32::from_le_bytes([src[o], src[o + 1], src[o + 2], src[o + 3]]);
    let mut h = Head {
        x: [[0; LANES]; SETS],
        at: [0; SETS],
        end: [0; SETS],
    };
    let mut at = HEADER;
    for k in 0..SETS {
        for l in 0..LANES {
            h.x[k][l] = u32at((k * LANES + l) * 4);
        }
        let bytes = (u32at(SETS * LANES * 4 + 4 * k) as usize)
            .checked_mul(2)
            .ok_or(Error::Malformed("stream length"))?;
        let end = at
            .checked_add(bytes)
            .filter(|&e| e <= src.len())
            .ok_or(Error::Malformed("stream length"))?;
        (h.at[k], h.end[k]) = (at, end);
        at = end;
    }
    if at != src.len() {
        return Err(Error::Malformed("trailing bytes"));
    }
    Ok(h)
}

/// Decode one block's qualities. `bases`, `lens` and `group` are the block's
/// own, already decoded.
///
/// Runs the fastest coder the CPU has (AVX-512, AVX2, NEON or scalar); the result is
/// the same whichever runs, for damaged streams too.
///
/// # Errors
/// If the lengths do not describe `bases`, or the stream is damaged. Never panics.
pub fn decode(
    table: &Table,
    src: &[u8],
    bases: &[u8],
    lens: &[u32],
    group: usize,
) -> Result<Vec<u8>> {
    decode_any(Path::best(), table, src, bases, lens, group, None)
}

/// [`decode`] for what [`encode_classed`] wrote, given the same classes.
///
/// # Errors
/// As [`decode`], and if `classes` is not one class for each read. Never panics.
pub fn decode_classed(
    table: &Table,
    src: &[u8],
    bases: &[u8],
    lens: &[u32],
    group: usize,
    classes: &[u8],
) -> Result<Vec<u8>> {
    decode_any(Path::best(), table, src, bases, lens, group, Some(classes))
}

/// [`decode`] on a chosen path.
///
/// # Errors
/// As [`decode`], and [`Error::Unsupported`] if the CPU cannot run `path`.
#[doc(hidden)]
pub fn decode_with(
    path: Path,
    table: &Table,
    src: &[u8],
    bases: &[u8],
    lens: &[u32],
    group: usize,
) -> Result<Vec<u8>> {
    decode_any(path, table, src, bases, lens, group, None)
}

/// [`decode_with`] or, with `classes`, [`decode_classed`] on a chosen path.
///
/// # Errors
/// As those.
#[doc(hidden)]
pub fn decode_any(
    path: Path,
    table: &Table,
    src: &[u8],
    bases: &[u8],
    lens: &[u32],
    group: usize,
    classes: Option<&[u8]>,
) -> Result<Vec<u8>> {
    check_classes(classes, lens)?;
    if !path.available() {
        return Err(Error::Unsupported("the CPU cannot run this path"));
    }
    let st = starts(lens, group, bases.len(), None)?;
    // A quality is at most three decisions and a decision reads at most one word, so
    // a longer stream could never be used up. Refused here, before a vector decoder
    // copies it, so that memory follows the read lengths and not the stream's.
    if src.len().saturating_sub(HEADER) / 6 > st[lens.len()] {
        return Err(Error::Malformed("stream longer than its qualities can use"));
    }
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if path != Path::Scalar
        && let Some(blk) = vector_block(lens, &st, group, classes)
    {
        return match path {
            // SAFETY: `available` saw every feature the function is compiled for.
            #[cfg(target_arch = "x86_64")]
            Path::Avx512 => unsafe { crate::avx512::decode(table, src, bases, &blk) },
            // SAFETY: as above.
            #[cfg(target_arch = "x86_64")]
            Path::Avx2 => unsafe { crate::avx2::decode(table, src, bases, &blk) },
            // SAFETY: as above.
            #[cfg(target_arch = "aarch64")]
            Path::Neon => unsafe { crate::neon::decode(table, src, bases, &blk) },
            _ => unreachable!("not available on this architecture"),
        };
    }
    decode_scalar(table, src, bases, lens, group, &st, classes)
}

/// The scalar decoder: the specification of the stream.
fn decode_scalar(
    table: &Table,
    src: &[u8],
    bases: &[u8],
    lens: &[u32],
    group: usize,
    st: &[usize],
    classes: Option<&[u8]>,
) -> Result<Vec<u8>> {
    let Head { mut x, at, end } = head(src)?;
    let mut streams: Vec<Words<'_>> = (0..SETS)
        .map(|k| Words {
            src,
            at: at[k],
            end: end[k],
        })
        .collect();
    let nspots = lens.len() / group;
    let mut out = vec![0u8; st[lens.len()]];
    let mut mate_q: Vec<Vec<u8>> = Vec::new();
    for bi in 0..nspots.div_ceil(LANES) {
        let nsp = (nspots - bi * LANES).min(LANES);
        let mut t = 0usize;
        let mut mate_nt = [0usize; LANES];
        for mate in 0..group {
            let ri = |l: usize| read_index(bi, l, mate, group);
            let mut q: Vec<Vec<u8>> = (0..nsp).map(|l| vec![NONE; lens[ri(l)] as usize]).collect();
            let maxlen = q.iter().map(Vec::len).max().unwrap_or(0);
            let mut known = [0usize; LANES];
            for (lv, &(first, stride)) in LEVELS.iter().enumerate() {
                let mut bk: [usize; LANES] = std::array::from_fn(|l| bucket(known[l]));
                let mut new_nt = [0usize; LANES];
                let mut p = first;
                while p < maxlen {
                    let k = t % SETS;
                    t += 1;
                    // Every lane's probabilities come from earlier levels, so they are all
                    // known before any of this step's decisions is read.
                    let mut pr = [[0u16; 3]; LANES];
                    let mut role = [NONE; LANES];
                    for l in 0..nsp {
                        if p < q[l].len() {
                            let lane = Lane {
                                q: &q[l],
                                mate_q: (mate == 1).then(|| mate_q[l].as_slice()),
                                bases: &bases[st[ri(l)]..st[ri(l) + 1]],
                                mate_bucket: if mate == 1 {
                                    mate_bucket(mate_nt[l])
                                } else {
                                    0
                                },
                                class: classes.map(|c| c[ri(l)]),
                            };
                            pr[l] = probs(table, &rows(&lane, lv, p, bk[l]));
                            role[l] = 3; // has this position; the three rounds below lower it
                        }
                    }
                    // Round r asks the lanes still undecided "is it role r?", in lane order.
                    let mut undecided: [bool; LANES] = std::array::from_fn(|l| role[l] != NONE);
                    for round in 0..3usize {
                        for l in 0..nsp {
                            if undecided[l]
                                && take(&mut x[k][l], &mut streams[k], u32::from(pr[l][round]))?
                            {
                                role[l] = round as u8;
                                undecided[l] = false;
                            }
                        }
                    }
                    for l in 0..nsp {
                        if role[l] != NONE {
                            q[l][p] = role[l];
                            new_nt[l] += usize::from(role[l] != 0);
                            if lv == 0 {
                                bk[l] = bucket(new_nt[l]);
                            }
                        }
                    }
                    p += stride;
                }
                for l in 0..LANES {
                    known[l] += new_nt[l];
                }
            }
            for (l, lane) in q.iter().enumerate() {
                let o = st[ri(l)];
                for (dst, &r) in out[o..o + lane.len()].iter_mut().zip(lane) {
                    *dst = table.value(r)?;
                }
            }
            mate_nt = known;
            mate_q = q;
        }
    }
    if streams.iter().any(|w| w.at != w.end) {
        return Err(Error::Malformed("stream not used up"));
    }
    // Decoding undoes the encoder step for step, so it ends where the encoder began.
    if x.iter().flatten().any(|&state| state != 1 << 16) {
        return Err(Error::Malformed("states did not return to their start"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use std::sync::LazyLock;

    use proptest::prelude::*;

    use super::*;
    use crate::ROWS;

    /// The vector paths this CPU can run. On a CPU without AVX-512 (or without
    /// AVX2) the tests below pass without having run that path; set
    /// `FQXV_QTABLE_REQUIRE` (see `required_paths_are_available`) to make that a failure.
    fn vector_paths() -> Vec<Path> {
        [Path::Avx2, Path::Avx512, Path::Neon]
            .into_iter()
            .filter(|p| p.available())
            .collect()
    }

    fn xorshift(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }

    /// Rows with no structure at all.
    fn noise(seed: u64) -> Vec<[i8; 3]> {
        let mut s = seed | 1;
        (0..ROWS)
            .map(|_| {
                let v = xorshift(&mut s);
                [v as i8, (v >> 8) as i8, (v >> 16) as i8]
            })
            .collect()
    }

    const VALUES: &[u8; 4] = b"F:,#";
    static NOISE4: LazyLock<Table> =
        LazyLock::new(|| Table::from_parts(VALUES, noise(0x9E37_79B9_7F4A_7C15)).unwrap());
    /// The same rows with only two values: roles 2 and 3 decode to nothing.
    static NOISE2: LazyLock<Table> =
        LazyLock::new(|| Table::from_parts(&VALUES[..2], noise(0x9E37_79B9_7F4A_7C15)).unwrap());
    static OTHER4: LazyLock<Table> =
        LazyLock::new(|| Table::from_parts(VALUES, noise(0x0123_4567_89AB_CDEF)).unwrap());

    #[derive(Debug, Clone)]
    struct Blk {
        quals: Vec<u8>,
        bases: Vec<u8>,
        lens: Vec<u32>,
        group: usize,
        /// Four quality values, highest first; the qualities use some or all of them.
        values: Vec<u8>,
    }

    impl Blk {
        fn reads(&self) -> Reads<'_> {
            Reads {
                quals: &self.quals,
                bases: &self.bases,
                lens: &self.lens,
                group: self.group,
            }
        }
    }

    /// Blocks whose qualities come from `values` (four, highest first): one or
    /// two reads per spot, 0 to 44 spots (so up to three batches, the last
    /// usually partial), one to four of the values in use, and read lengths from
    /// a window that may start at zero, may be a single length, and reaches past
    /// the cycle cap. Bases are mostly `ACGTN` in both cases, with any byte mixed in.
    fn blocks_of(values: Vec<u8>) -> impl Strategy<Value = Blk> {
        (
            1..=2usize,
            0..44usize,
            1..=4usize,
            prop_oneof![Just(0usize), 0..40usize, 0..300usize],
            prop_oneof![Just(0usize), 1..12usize, 12..80usize],
        )
            .prop_flat_map(move |(group, spots, nvals, shortest, spread)| {
                let q = prop::sample::select(values[..nvals].to_vec());
                let base = prop_oneof![
                    8 => prop::sample::select(b"ACGTNacgtn".to_vec()),
                    1 => any::<u8>(),
                ];
                let read = (shortest..=shortest + spread).prop_flat_map(move |len| {
                    (
                        prop::collection::vec(q.clone(), len),
                        prop::collection::vec(base.clone(), len),
                    )
                });
                let values = values.clone();
                prop::collection::vec(read, spots * group).prop_map(move |reads| Blk {
                    quals: reads.iter().flat_map(|r| r.0.iter().copied()).collect(),
                    bases: reads.iter().flat_map(|r| r.1.iter().copied()).collect(),
                    lens: reads.iter().map(|r| r.0.len() as u32).collect(),
                    group,
                    values: values.clone(),
                })
            })
    }

    /// [`blocks_of`] any four distinct quality bytes.
    fn blocks() -> impl Strategy<Value = Blk> {
        prop::collection::btree_set(any::<u8>(), 4)
            .prop_flat_map(|v| blocks_of(v.into_iter().rev().collect()))
    }

    /// Reads with something to learn: quality falls along the read, some spots
    /// are worse throughout. `len` gives each read's length from its index.
    fn structured(spots: usize, group: usize, len: fn(usize) -> usize, values: &[u8]) -> Blk {
        let (mut quals, mut bases, mut lens) = (Vec::new(), Vec::new(), Vec::new());
        let mut s = 0x2545_F491_4F6C_DD1Du64;
        for spot in 0..spots {
            let bad = xorshift(&mut s).is_multiple_of(5);
            for mate in 0..group {
                let n = len(spot * group + mate);
                for p in 0..n {
                    let r = xorshift(&mut s) % 1000;
                    let fall = (p as u64 * 2).min(400) + if bad { 250 } else { 0 };
                    let role = if r < 20 + fall / 2 {
                        2
                    } else if r < 30 + fall {
                        1
                    } else if r == 999 {
                        3
                    } else {
                        0
                    };
                    quals.push(values[role.min(values.len() - 1)]);
                    bases.push(b"ACGTacgtN"[(xorshift(&mut s) % 9) as usize]);
                }
                lens.push(n as u32);
            }
        }
        Blk {
            quals,
            bases,
            lens,
            group,
            values: values.to_vec(),
        }
    }

    /// Classes for the reads of `b`, every one of them in use.
    fn classes_of(b: &Blk) -> Vec<u8> {
        (0..b.lens.len())
            .map(|i| (i * 5 / 3) as u8 % CLASSES)
            .collect()
    }

    /// Every vector path writes the scalar coder's bytes and decodes them to the input,
    /// with read classes and without.
    fn check(table: &Table, b: &Blk) -> std::result::Result<(), TestCaseError> {
        let reads = b.reads();
        let classes = classes_of(b);
        for c in [None, Some(&classes[..])] {
            let decode = |path, coded: &[u8]| {
                decode_any(path, table, coded, &b.bases, &b.lens, b.group, c).unwrap()
            };
            let coded = encode_any(Path::Scalar, table, &reads, c).unwrap();
            prop_assert_eq!(&decode(Path::Scalar, &coded), &b.quals);
            for path in vector_paths() {
                let fast = encode_any(path, table, &reads, c).unwrap();
                prop_assert_eq!(&fast, &coded, "{:?} encoder", path);
                prop_assert_eq!(&decode(path, &coded), &b.quals, "{:?} decoder", path);
            }
        }
        Ok(())
    }

    /// The vector decoders do what the scalar one does with any stream: the same
    /// bytes, or an error from both. With read classes and without.
    fn agree(table: &Table, src: &[u8], b: &Blk) -> std::result::Result<(), TestCaseError> {
        let classes = classes_of(b);
        for c in [None, Some(&classes[..])] {
            let decode = |path| decode_any(path, table, src, &b.bases, &b.lens, b.group, c).ok();
            let want = decode(Path::Scalar);
            for path in vector_paths() {
                prop_assert_eq!(&decode(path), &want, "{:?}", path);
            }
        }
        Ok(())
    }

    /// A well-formed block around the given states and word streams.
    fn assemble(states: &[u8], streams: [&[u8]; SETS]) -> Vec<u8> {
        let mut out = states[..SETS * LANES * 4].to_vec();
        for s in streams {
            out.extend_from_slice(&((s.len() / 2) as u32).to_le_bytes());
        }
        for s in streams {
            out.extend_from_slice(&s[..s.len() / 2 * 2]);
        }
        out
    }

    proptest! {
        /// Fitted tables (through their byte form), any four quality bytes.
        #[test]
        fn vector_paths_match_scalar_with_a_fitted_table(b in blocks()) {
            let table = Table::fit(&b.reads()).unwrap();
            let table = Table::from_bytes(&table.to_bytes()).unwrap();
            check(&table, &b)?;
        }

        /// Any rows at all.
        #[test]
        fn vector_paths_match_scalar_with_arbitrary_rows(b in blocks(), seed in any::<u64>()) {
            let table = Table::from_parts(&b.values, noise(seed)).unwrap();
            check(&table, &b)?;
        }

        /// Damaged input: bytes changed, the block cut short, words dropped from or
        /// added to a stream with its length kept right, streams of noise behind a
        /// well-formed header, plain noise, and a good stream read with the wrong
        /// table. Every path returns what the scalar decoder returns; none panics.
        #[test]
        fn damaged_streams_decode_alike_on_every_path(
            b in blocks_of(VALUES.to_vec()),
            flips in prop::collection::vec((any::<prop::sample::Index>(), 1..=255u8), 1..4),
            cut in any::<prop::sample::Index>(),
            (drop0, drop1) in (0..5usize, 0..5usize),
            junk in prop::collection::vec(any::<u8>(), 0..700),
        ) {
            let good = encode(&NOISE4, &b.reads()).unwrap();
            agree(&NOISE4, &good, &b)?;

            let mut flipped = good.clone();
            for (at, x) in &flips {
                flipped[at.index(good.len())] ^= *x;
            }
            agree(&NOISE4, &flipped, &b)?;
            agree(&NOISE4, &good[..cut.index(good.len() + 1)], &b)?;

            let h = head(&good).unwrap();
            let (s0, s1) = (&good[h.at[0]..h.end[0]], &good[h.at[1]..h.end[1]]);
            let shorter = [
                &s0[..s0.len().saturating_sub(2 * drop0)],
                &s1[..s1.len().saturating_sub(2 * drop1)],
            ];
            agree(&NOISE4, &assemble(&good, shorter), &b)?;
            let longer = [
                [s0, &junk[..junk.len().min(2 * drop0)]].concat(),
                [s1, &junk[..junk.len().min(2 * drop1)]].concat(),
            ];
            agree(&NOISE4, &assemble(&good, [&longer[0], &longer[1]]), &b)?;

            // Noise for the streams, behind the real states and behind noise states.
            let (j0, j1) = junk.split_at(junk.len() / 2);
            agree(&NOISE4, &assemble(&good, [j0, j1]), &b)?;
            if junk.len() >= 2 * SETS * LANES * 4 {
                let (states, rest) = junk.split_at(SETS * LANES * 4);
                let (j0, j1) = rest.split_at(rest.len() / 3);
                agree(&NOISE4, &assemble(states, [j0, j1]), &b)?;
            }
            agree(&NOISE4, &junk, &b)?;

            // The wrong table: other rows, and a table with values for two roles only.
            agree(&OTHER4, &good, &b)?;
            agree(&NOISE2, &good, &b)?;
        }
    }

    /// Reads whose class says how good they are, and nothing else does: a table that knows
    /// the classes learns it. Classes that are not one each, or not classes, are refused.
    #[test]
    fn classes_are_learned_and_checked() {
        let mut b = structured(3000, 2, |_| 100, VALUES);
        let mut s = 0x0BAD_CAFE_1234_5678u64;
        let classes: Vec<u8> = (0..b.lens.len()).map(|i| (i * 7 % 6) as u8).collect();
        for (i, q) in b.quals.iter_mut().enumerate() {
            let worse = u64::from(classes[i / 100]) * 8;
            *q = VALUES[usize::from(xorshift(&mut s) % 100 < 2 + worse)];
        }
        let reads = b.reads();
        let plain = encode(&Table::fit(&reads).unwrap(), &reads).unwrap();
        let table = Table::fit_classed(&reads, &classes).unwrap();
        let coded = encode_classed(&table, &reads, &classes).unwrap();
        assert!(coded.len() < plain.len(), "{} {}", coded.len(), plain.len());
        let decode = |c: &[u8]| decode_classed(&table, &coded, &b.bases, &b.lens, 2, c);
        assert_eq!(decode(&classes).unwrap(), b.quals);

        let mut wrong = classes.clone();
        wrong[17] = CLASSES;
        for bad in [&classes[1..], &wrong[..]] {
            assert!(matches!(decode(bad), Err(Error::Shape(_))));
            assert!(matches!(
                encode_classed(&table, &reads, bad),
                Err(Error::Shape(_))
            ));
            assert!(matches!(
                Table::fit_classed(&reads, bad),
                Err(Error::Shape(_))
            ));
        }
    }

    /// Batch boundaries and read shapes, at fixed sizes: no spots, one, a batch
    /// less one, exactly one, one more; reads all empty, of one length, shorter
    /// than a vector, with empty ones among them, ragged, and one far longer
    /// than the rest.
    #[test]
    fn batch_edges_match_scalar() {
        let shapes: [fn(usize) -> usize; 7] = [
            |_| 0,
            |_| 150,
            |_| 151,
            |i| 1 + i % 9,
            |i| if i.is_multiple_of(3) { 0 } else { 40 + i % 5 },
            |i| (i * 37) % 301,
            |i| if i == 5 { 700 } else { 100 },
        ];
        for group in [1, 2] {
            for spots in [0, 1, 2, 15, 16, 17, 31, 32, 33, 50] {
                for (i, &shape) in shapes.iter().enumerate() {
                    let b = structured(spots, group, shape, VALUES);
                    check(&NOISE4, &b)
                        .unwrap_or_else(|e| panic!("group {group}, {spots} spots, shape {i}: {e}"));
                }
            }
        }
    }

    /// A block the size of a real one's batch run, with fitted tables, and with
    /// one, two and three values in use.
    #[test]
    fn structured_reads_match_scalar_with_fitted_tables() {
        for group in [1, 2] {
            let b = structured(2000, group, |_| 150, VALUES);
            check(&Table::fit(&b.reads()).unwrap(), &b).unwrap();
        }
        for n in 1..4 {
            let b = structured(300, 2, |i| 140 + i % 20, &VALUES[..n]);
            check(&Table::fit(&b.reads()).unwrap(), &b).unwrap();
        }
    }

    /// Qualities with nothing to predict code to two bits each: several times
    /// the vector encoders' first guess at a stream's size, so its buffer grows.
    #[test]
    fn unpredictable_qualities_grow_the_stream_buffers() {
        let mut b = structured(700, 2, |_| 150, VALUES);
        let mut s = 0x1234_5678_9ABC_DEF1u64;
        for q in &mut b.quals {
            *q = VALUES[(xorshift(&mut s) >> 20) as usize % 4];
        }
        let flat = Table::from_parts(VALUES, vec![[0; 3]; ROWS]).unwrap();
        let coded = encode(&flat, &b.reads()).unwrap();
        assert!(coded.len() > b.quals.len() / 5, "{} bytes", coded.len());
        check(&flat, &b).unwrap();
    }

    /// The vector coders stop at reads of 16,384; a block with a longer one is
    /// the scalar coder's, on every path.
    #[test]
    fn long_reads_match_scalar() {
        const LONGEST: usize = 1 << 14;
        for group in [1, 2] {
            for long in [LONGEST - 1, LONGEST, LONGEST + 1] {
                let lens: fn(usize) -> usize = if long < LONGEST {
                    |i| if i == 3 { LONGEST - 1 } else { 50 }
                } else if long == LONGEST {
                    |i| if i == 3 { LONGEST } else { 50 }
                } else {
                    |i| if i == 3 { LONGEST + 1 } else { 50 }
                };
                let b = structured(20, group, lens, VALUES);
                assert!(b.lens.contains(&(long as u32)));
                check(&NOISE4, &b).unwrap();
            }
        }
    }

    /// A quality the table does not hold is the same error on every path: the
    /// first such value in file order, wherever in a batch it sits.
    #[test]
    fn unknown_quality_is_named_on_every_path() {
        let b = structured(40, 2, |_| 150, VALUES);
        let last = b.quals.len() - 1;
        let paths = Path::ALL.into_iter().filter(|p| p.available());
        for path in paths {
            for at in [0, 7, 148, 149, 150, 4801, last] {
                let mut bad = b.clone();
                bad.quals[at] = b'!';
                bad.quals[last] = b'%';
                let want = if at == last { b'%' } else { b'!' };
                match encode_with(path, &NOISE4, &bad.reads()) {
                    Err(Error::UnknownValue(v)) => assert_eq!(v, want, "{path:?} at {at}"),
                    other => panic!("{path:?} at {at}: {other:?}"),
                }
            }
        }
    }

    /// Every path checks all 32 final states against the encoder's start. A lane
    /// that a partial batch or an empty block never touches keeps its state, so
    /// any change to it must be refused; a change to a lane that codes qualities
    /// must come out as it does from the scalar decoder (an error, short of a
    /// collision with another valid stream).
    #[test]
    fn every_path_checks_every_final_state() {
        for (spots, group) in [(0, 1), (0, 2), (3, 1), (3, 2), (16, 2), (40, 2)] {
            let b = structured(spots, group, |i| 30 + i % 7, VALUES);
            let good = encode(&NOISE4, &b.reads()).unwrap();
            for state in 0..SETS * LANES {
                for bit in [0, 9, 16, 31] {
                    let mut bad = good.clone();
                    bad[state * 4 + bit / 8] ^= 1 << (bit % 8);
                    agree(&NOISE4, &bad, &b).unwrap();
                    if state % LANES >= spots {
                        for path in Path::ALL.into_iter().filter(|p| p.available()) {
                            let got = decode_with(path, &NOISE4, &bad, &b.bases, &b.lens, group);
                            assert!(
                                matches!(got, Err(Error::Malformed(_))),
                                "{path:?}, {spots} spots, state {state}, bit {bit}: {got:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// A stream with more words than its qualities could ever read is refused on
    /// every path, whatever its length fields say.
    #[test]
    fn a_stream_longer_than_its_qualities_is_refused() {
        for (spots, group) in [(0, 1), (1, 1), (17, 2)] {
            let b = structured(spots, group, |_| 5, VALUES);
            let total: usize = b.lens.iter().map(|&l| l as usize).sum();
            let good = encode(&NOISE4, &b.reads()).unwrap();
            // Grow set 1's stream to one word more than six bytes for each quality.
            let have = good.len() - HEADER;
            let words = (total * 6 - have) / 2 + 3;
            let mut bad = good.clone();
            bad.resize(good.len() + 2 * words, 0);
            let field = SETS * LANES * 4 + 4;
            let count = u32::from_le_bytes(bad[field..field + 4].try_into().unwrap());
            bad[field..field + 4].copy_from_slice(&(count + words as u32).to_le_bytes());
            for path in Path::ALL.into_iter().filter(|p| p.available()) {
                assert_eq!(
                    decode_with(path, &NOISE4, &good, &b.bases, &b.lens, group).unwrap(),
                    b.quals
                );
                let got = decode_with(path, &NOISE4, &bad, &b.bases, &b.lens, group);
                assert!(matches!(got, Err(Error::Malformed(_))), "{path:?}: {got:?}");
            }
        }
    }

    /// Asking for a path the CPU cannot run is an error, not a silent fallback.
    #[test]
    fn a_path_the_cpu_lacks_is_refused() {
        assert!(Path::Scalar.available() && Path::best().available());
        let b = structured(3, 2, |_| 20, VALUES);
        let coded = encode(&NOISE4, &b.reads()).unwrap();
        for path in Path::ALL {
            if !path.available() {
                assert!(matches!(
                    encode_with(path, &NOISE4, &b.reads()),
                    Err(Error::Unsupported(_))
                ));
                assert!(matches!(
                    decode_with(path, &NOISE4, &coded, &b.bases, &b.lens, 2),
                    Err(Error::Unsupported(_))
                ));
            }
        }
    }

    /// The tests above skip a path the CPU lacks. A run that is meant to cover a
    /// path names it in `FQXV_QTABLE_REQUIRE` (`avx2`, `avx512`, `neon`; several
    /// with commas between), and this test fails if the CPU cannot run it.
    #[test]
    fn required_paths_are_available() {
        let Ok(required) = std::env::var("FQXV_QTABLE_REQUIRE") else {
            return;
        };
        for name in required.split(',').filter(|n| !n.is_empty()) {
            let path = match name {
                "avx2" => Path::Avx2,
                "avx512" => Path::Avx512,
                "neon" => Path::Neon,
                other => panic!("FQXV_QTABLE_REQUIRE: unknown path {other:?}"),
            };
            assert!(path.available(), "this CPU cannot run the {name} path");
        }
    }

    /// The encoder's stream buffer keeps what was written when it grows.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[test]
    fn stream_buffer_grows_at_the_front() {
        let mut s = crate::lanes::Back::new(4);
        let mut want = std::collections::VecDeque::new();
        for round in 0..300usize {
            let n = round % 7;
            let top = s.reserve(n + 3);
            for i in 0..n {
                let byte = (round * 31 + i) as u8;
                // SAFETY: `reserve` made n + 3 bytes writable below `top`.
                unsafe { *top.sub(i + 1) = byte };
                want.push_front(byte);
            }
            s.wrote(n);
        }
        assert_eq!(s.bytes(), Vec::from(want));
    }
}
