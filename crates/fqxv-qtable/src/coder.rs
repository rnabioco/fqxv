//! The coder: contexts, the lane layout and the binary rANS.

use crate::{
    Error, LANES, LEVELS, NONE, OFFSETS, ONE, Reads, Result, SCALE, SETS, SIG, Table, starts,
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
fn base_code(b: u8) -> usize {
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
    let after = if p + 1 < b.len() {
        base_code(b[p + 1])
    } else {
        5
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

/// Encode one block. The table must hold every quality value in it.
///
/// # Errors
/// If the lengths do not describe the data, or a quality is not in the table.
pub fn encode(table: &Table, reads: &Reads<'_>) -> Result<Vec<u8>> {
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
    let mut out =
        Vec::with_capacity(SETS * (LANES * 4 + 4) + 2 * words.iter().map(Vec::len).sum::<usize>());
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

/// Decode one block's qualities. `bases`, `lens` and `group` are the block's
/// own, already decoded.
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
    let st = starts(lens, group, bases.len(), None)?;
    let header = SETS * (LANES * 4 + 4);
    if src.len() < header {
        return Err(Error::Malformed("stream shorter than its header"));
    }
    let u32at = |o: usize| u32::from_le_bytes([src[o], src[o + 1], src[o + 2], src[o + 3]]);
    let mut x = [[0u32; LANES]; SETS];
    let mut streams: Vec<Words<'_>> = Vec::with_capacity(SETS);
    let mut at = header;
    for k in 0..SETS {
        for l in 0..LANES {
            x[k][l] = u32at((k * LANES + l) * 4);
        }
        let bytes = (u32at(SETS * LANES * 4 + 4 * k) as usize)
            .checked_mul(2)
            .ok_or(Error::Malformed("stream length"))?;
        let end = at
            .checked_add(bytes)
            .filter(|&e| e <= src.len())
            .ok_or(Error::Malformed("stream length"))?;
        streams.push(Words { src, at, end });
        at = end;
    }
    if at != src.len() {
        return Err(Error::Malformed("trailing bytes"));
    }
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
