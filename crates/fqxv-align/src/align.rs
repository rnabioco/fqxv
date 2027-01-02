//! Banded global alignment of two short segments.
//!
//! The codec never aligns whole reads. Chained anchors are exact k-mer matches,
//! so the only stretches needing base-level alignment are the gaps *between*
//! consecutive anchors — typically tens of bases at `w = 10`. That keeps the
//! quadratic DP over a short segment and a narrow band, which is what makes
//! aligning 14 kb reads at 18% error affordable at all.
//!
//! Clean-room: a banded Needleman-Wunsch under unit edit costs (Levenshtein),
//! with traceback compacted into a run-length edit script.

use std::cell::Cell;

/// One step of an edit script transforming a reference segment into a query
/// segment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Op {
    /// `n` bases agree.
    Match(u32),
    /// Reference base replaced by this query base.
    Sub(u8),
    /// Query bases absent from the reference.
    Ins(Vec<u8>),
    /// `n` reference bases absent from the query.
    Del(u32),
}

/// Result of aligning a reference segment to a query segment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    /// The edit script: apply to the reference to obtain the query.
    pub ops: Vec<Op>,
    /// Edit distance (substitutions + inserted + deleted bases).
    pub dist: u32,
}

/// Upper bound on the number of DP cells a single [`align_banded`] call may
/// allocate. Each cell costs two bits of traceback, so this caps one call at
/// about 8 MB, independent of read length. It was set when a cell cost 5 bytes,
/// and stays because it decides the band of very long reads: another value would
/// change archives. The band is narrowed to honour it (see [`align_banded`]); narrowing only costs ratio,
/// never correctness. Reads short enough for the requested band to fit are
/// unaffected: at the default band this is every segment up to ~7.8 kb, and the
/// budget shrinks the band only on the ultra-long tail that would otherwise
/// blow up.
const MAX_DP_CELLS: usize = 32 << 20;

/// The widest band whose DP table fits [`MAX_DP_CELLS`] for a reference of
/// length `n`: the largest `b` with `(n + 1) * (2*b + 1) <= MAX_DP_CELLS`.
/// Returns at least 1 so a valid (if degenerate) band is always produced; the
/// caller checks the correctness floor separately.
fn max_band_for(n: usize) -> usize {
    let per_row = MAX_DP_CELLS / (n + 1); // widest stride (2*b + 1) that fits
    (per_row.saturating_sub(1) / 2).max(1)
}

/// Align `refr` to `query` under unit edit costs, restricted to a diagonal band
/// of half-width `band`.
///
/// Returns the script that rewrites `refr` into `query`. The band bounds the
/// work but also the answer: an indel larger than `band` cannot be represented,
/// so the alignment degrades to substitutions rather than finding the true gap.
/// Callers size `band` from the chain's observed diagonal drift.
///
/// A band is not merely an optimization here — an unbanded DP over two 14 kb
/// reads is 2×10^8 cells per pair, which at ~100 partners per read is not
/// affordable at any coverage.
#[must_use]
pub fn align_banded(refr: &[u8], query: &[u8], band: usize) -> Alignment {
    let (n, m) = (refr.len(), query.len());
    if n == 0 {
        return Alignment {
            ops: if m == 0 {
                Vec::new()
            } else {
                vec![Op::Ins(query.to_vec())]
            },
            dist: m as u32,
        };
    }
    if m == 0 {
        return Alignment {
            ops: vec![Op::Del(n as u32)],
            dist: n as u32,
        };
    }
    // The band must at least span the length difference, or no path reaches the
    // corner and the result is garbage rather than merely suboptimal.
    let need = n.abs_diff(m);
    let mut band = band.max(need) + 1;

    // MEMORY CEILING. The DP below is `(n + 1) * (2*band + 1)` cells, so its
    // memory and time grow with the read. Bound them to
    // [`MAX_DP_CELLS`] regardless of read length by *narrowing the band*. A
    // narrower band only ever costs ratio — any band `>= |n - m|` still reaches
    // the corner, so the alignment still round-trips exactly; it just degrades a
    // large indel it can no longer span into substitutions. Callers keep the
    // smaller of overlap-coded and order-k, so a ratio regression here can never
    // make a block worse than the within-read model.
    let max_band = max_band_for(n);
    if band > max_band {
        if need + 1 > max_band {
            // Even the correctness floor (`|n - m|`) exceeds the budget: the two
            // segments differ so much in length that no bounded band spans the
            // corner. That is a read hanging far off its reference, not a real
            // overlap. Emit a trivial rewrite — delete the reference, insert the
            // query — which round-trips exactly in O(m) memory. "Keep the
            // smaller" discards it against order-k, so ratio is unaffected.
            return Alignment {
                ops: vec![Op::Del(n as u32), Op::Ins(query.to_vec())],
                dist: (n + m) as u32,
            };
        }
        band = max_band;
    }

    let mut scratch = SCRATCH.take();
    let tb = fill(refr, query, band, &mut scratch);
    let (mut i, mut j) = (n, m);
    let mut dist = 0u32;
    // Built backwards, merging runs as it goes: matches and deletions by count,
    // insertions by bases. A substitution is its own op, because it carries a base
    // and runs of them are rare.
    let mut ops: Vec<Op> = Vec::new();
    while i > 0 && j > 0 {
        match tb.step(i, j) {
            Step::Diag => {
                i -= 1;
                j -= 1;
                if refr[i] == query[j] {
                    match ops.last_mut() {
                        Some(Op::Match(k)) => *k += 1,
                        _ => ops.push(Op::Match(1)),
                    }
                } else {
                    dist += 1;
                    ops.push(Op::Sub(query[j]));
                }
            }
            Step::Up => {
                i -= 1;
                dist += 1;
                push_del(&mut ops, 1);
            }
            Step::Left => {
                j -= 1;
                dist += 1;
                push_ins(&mut ops, query[j]);
            }
        }
    }
    scratch.bits = tb.bits;
    SCRATCH.set(scratch.bounded());
    // The first row and column: all insertions, or all deletions.
    dist += (i + j) as u32;
    if i > 0 {
        push_del(&mut ops, i as u32);
    }
    for &b in query[..j].iter().rev() {
        push_ins(&mut ops, b);
    }
    ops.reverse();
    for op in &mut ops {
        if let Op::Ins(bases) = op {
            bases.reverse();
        }
    }
    // A caller may keep one of these per read, so hand back what it needs and not
    // what the vector grew to.
    ops.shrink_to_fit();
    Alignment { ops, dist }
}

/// Append `op` to a script, joining it to the last op if both are matches, both
/// deletions or both insertions. A run of `Match(15)` costs far more to code than one
/// `Match(150)`, so scripts built from pieces are joined this way.
pub fn push_op(ops: &mut Vec<Op>, op: Op) {
    match (ops.last_mut(), op) {
        (Some(Op::Match(a)), Op::Match(b)) => *a += b,
        (Some(Op::Del(a)), Op::Del(b)) => *a += b,
        (Some(Op::Ins(a)), Op::Ins(b)) => a.extend(b),
        (_, op) => ops.push(op),
    }
}

/// Add `n` deleted bases to a script being built backwards.
fn push_del(ops: &mut Vec<Op>, n: u32) {
    match ops.last_mut() {
        Some(Op::Del(k)) => *k += n,
        _ => ops.push(Op::Del(n)),
    }
}

/// Add an inserted base to a script being built backwards. The bases of an insertion
/// are in reverse until the script is finished.
fn push_ins(ops: &mut Vec<Op>, b: u8) {
    match ops.last_mut() {
        Some(Op::Ins(bases)) => bases.push(b),
        _ => ops.push(Op::Ins(vec![b])),
    }
}

/// The DP's working memory, kept by each thread from one call to the next. Most calls
/// align a few bases, and allocating these for each one cost more than the DP.
#[derive(Default)]
struct Scratch {
    eqs: Vec<u64>,
    plus: Vec<u64>,
    minus: Vec<u64>,
    bits: Vec<[u64; 2]>,
}

/// The largest buffer, in bytes, that a thread keeps between calls. Keeping every size
/// would hold up to [`MAX_DP_CELLS`] of traceback per thread for as long as the thread
/// lives. It has to be above 128 KiB, the size from which musl maps and unmaps each
/// allocation: at 64 KiB, long-read compression on musl took twice as long.
const MAX_KEPT_BYTES: usize = 256 << 10;

impl Scratch {
    /// Itself, without the buffers that are too large to keep.
    fn bounded(mut self) -> Self {
        fn bound<T>(v: &mut Vec<T>) {
            if v.capacity() * size_of::<T>() > MAX_KEPT_BYTES {
                *v = Vec::new();
            }
        }
        bound(&mut self.eqs);
        bound(&mut self.plus);
        bound(&mut self.minus);
        bound(&mut self.bits);
        self
    }
}

thread_local! {
    static SCRATCH: Cell<Scratch> = Cell::default();
}

/// Make `v` hold `len` copies of `value`, reusing its memory if that is large enough.
fn refill<T: Clone>(v: &mut Vec<T>, len: usize, value: T) {
    v.clear();
    v.resize(len, value);
}

/// Which neighbour a DP cell's value came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Step {
    /// `(i-1, j-1)`: a match or a substitution.
    Diag,
    /// `(i-1, j)`: a deleted reference base.
    Up,
    /// `(i, j-1)`: an inserted query base.
    Left,
}

/// The traceback of a banded DP: two bits per cell.
struct Traceback {
    /// For each row from 1, `width` pairs of words. Bit `b` of pair `w` is the cell in
    /// column `64 * (first_word(i) + w) + b + 1`. The first word of a pair has the
    /// cells whose best predecessor is the diagonal one, the second those that cost
    /// one more than the cell above.
    bits: Vec<[u64; 2]>,
    width: usize,
    band: usize,
}

impl Traceback {
    /// The predecessor of cell `(i, j)`, both from 1 and inside the band. Ties go to
    /// the diagonal, then to the deletion, then to the insertion.
    #[inline]
    fn step(&self, i: usize, j: usize) -> Step {
        let col = j - 1;
        let word = (i - 1) * self.width + col / 64 - first_col(i, self.band) / 64;
        let [diag, up] = self.bits[word];
        let bit = 1u64 << (col % 64);
        if diag & bit != 0 {
            Step::Diag
        } else if up & bit != 0 {
            Step::Up
        } else {
            Step::Left
        }
    }
}

/// The lowest column of row `i`'s window, counting from 0 at the first query base.
#[inline]
fn first_col(i: usize, band: usize) -> usize {
    i.saturating_sub(band).max(1) - 1
}

/// Run the banded DP and return its traceback.
///
/// Clean-room from Myers, *A fast bit-vector algorithm for approximate string
/// matching based on dynamic programming* (J. ACM 1999), in the formulation of
/// Hyyrö, *A bit-vector algorithm for computing Levenshtein and Damerau edit
/// distances* (2003). Neighbouring cells differ by at most one, so a row is kept as
/// two bit vectors: where the value goes up by one from the column before, and where
/// it goes down. One row then costs a few word operations for 64 cells.
///
/// ## The band
///
/// Row `i` computes the columns within `band` of the diagonal, and a cell outside
/// must never be chosen. The two edges each have one such neighbour: the cell to the
/// left of the first column, and the cell above the last. Both sit next to the
/// diagonal neighbour, which is inside. Taking them to be one more than it makes the
/// step through them cost two more, where the diagonal costs at most one more, so
/// they lose exactly as an infinite cost would. Hence the forced bits below and above
/// the window.
///
/// The traceback takes the bit buffer of `scratch`; the caller puts it back.
fn fill(refr: &[u8], query: &[u8], band: usize, scratch: &mut Scratch) -> Traceback {
    let (n, m) = (refr.len(), query.len());
    let words = m.div_ceil(64);
    // The words a window of `2 * band + 1` columns can touch.
    let width = (2 * band + 1).div_ceil(64).saturating_add(1).min(words);

    // Per distinct query byte, the columns that hold it. Slot 0 stays empty, for
    // reference bytes the query does not have.
    let mut slot = [0u16; 256];
    let Scratch {
        eqs,
        plus,
        minus,
        bits,
    } = scratch;
    refill(eqs, words, 0);
    let mut bits = std::mem::take(bits);
    let mut slots = 0u16;
    for (j, &b) in query.iter().enumerate() {
        let s = &mut slot[b as usize];
        if *s == 0 {
            slots += 1;
            *s = slots;
            eqs.resize(eqs.len() + words, 0);
        }
        eqs[*s as usize * words + j / 64] |= 1 << (j % 64);
    }

    if bits.capacity() < n * width {
        // Fresh zeroed memory is cheaper than growing and then writing zeros.
        bits = vec![[0u64; 2]; n * width];
    } else {
        refill(&mut bits, n * width, [0u64; 2]);
    }
    // Row 0 is `0, 1, 2, ...`: up by one at every column.
    refill(plus, words, u64::MAX);
    refill(minus, words, 0);
    for (i, (&r, out)) in refr.iter().zip(bits.chunks_exact_mut(width)).enumerate() {
        let i = i + 1;
        let lo = first_col(i, band);
        let hi = (i + band).min(m) - 1;
        let (wlo, whi) = (lo / 64, hi / 64);
        let base = slot[r as usize] as usize * words;
        let eq_row = &eqs[base + wlo..=base + whi];
        let plus = &mut plus[wlo..=whi];
        let minus = &mut minus[wlo..=whi];
        // Columns of the first word that are below the window.
        let mut below = (1u64 << (lo % 64)) - 1;
        let mut carry = false;
        let (mut up_in, mut down_in) = (1u64, 0u64);
        for (((&eq, pv), mv), o) in eq_row.iter().zip(&mut *plus).zip(&mut *minus).zip(out) {
            let eq = eq & !below;
            let (sum, c1) = (eq & *pv).overflowing_add(*pv);
            let (sum, c2) = sum.overflowing_add(u64::from(carry));
            carry = c1 | c2;
            // Cells equal to their diagonal neighbour; the others are one more.
            let same = (sum ^ *pv) | eq | *mv;
            // Cells one more, and one less, than the cell above.
            let up = *mv | !(same | *pv) | below;
            let down = *pv & same & !below;
            *o = [eq | !same, up];
            let up_shift = up << 1 | up_in;
            let down_shift = down << 1 | down_in;
            up_in = up >> 63;
            down_in = down >> 63;
            *pv = down_shift | !(same | up_shift);
            *mv = up_shift & same;
            below = 0;
        }
        // Columns above the window, which the next row's reaches into.
        let above = (u64::MAX - 1) << (hi % 64);
        plus[whi - wlo] |= above;
        minus[whi - wlo] &= !above;
    }
    Traceback { bits, width, band }
}

/// Apply an edit script to a reference segment, producing the query segment.
///
/// The inverse of [`align_banded`], and the reason the codec can trust it: an
/// alignment is only usable if replaying it reconstructs the query exactly.
///
/// A script read from a damaged stream may match past the end of `refr`. Those bases are
/// left out, so the result is shorter than the script says; the caller must check its
/// length.
#[must_use]
pub fn apply(refr: &[u8], ops: &[Op]) -> Vec<u8> {
    let mut out = Vec::with_capacity(refr.len());
    let mut i = 0usize;
    for op in ops {
        match op {
            Op::Match(n) => {
                let n = *n as usize;
                let end = (i + n).min(refr.len());
                // A deletion or substitution may have passed the end already.
                out.extend_from_slice(&refr[i.min(end)..end]);
                i += n;
            }
            Op::Sub(b) => {
                out.push(*b);
                i += 1;
            }
            Op::Ins(bs) => out.extend_from_slice(bs),
            Op::Del(n) => i += *n as usize,
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    /// Cell value meaning "outside the band", never selected as a predecessor.
    const INF: u32 = u32::MAX / 4;

    /// The original row-major banded fill, the correctness oracle for the
    /// bit-parallel one. Writes a predecessor per cell (0 = diagonal, 1 = up, 2 =
    /// left) and returns the corner distance `dp[n][m]`.
    fn fill_rowmajor(
        refr: &[u8],
        query: &[u8],
        band: usize,
        stride: usize,
        from: &mut [u8],
    ) -> u32 {
        let (n, m) = (refr.len(), query.len());
        let lo_of = |i: usize| i.saturating_sub(band);
        let at = |i: usize, j: usize| -> Option<usize> {
            let lo = lo_of(i);
            let hi = (i + band).min(m);
            if j < lo || j > hi {
                return None;
            }
            Some(i * stride + (j - lo))
        };
        let mut prev = vec![INF; stride];
        let mut cur = vec![INF; stride];
        if let Some(k) = at(0, 0) {
            prev[k] = 0;
        }
        for j in 1..=m.min(band) {
            if let Some(k) = at(0, j) {
                prev[k] = j as u32;
                from[k] = 2;
            }
        }
        for i in 1..=n {
            let lo = lo_of(i);
            let hi = (i + band).min(m);
            let lo_p = lo_of(i - 1);
            let hi_p = (i - 1 + band).min(m);
            let base = i * stride;
            let rb = refr[i - 1];
            for j in lo..=hi {
                let off = j - lo;
                if j == 0 {
                    cur[off] = i as u32;
                    from[base + off] = 1;
                    continue;
                }
                let diag = if j > lo_p && j - 1 <= hi_p {
                    prev[j - 1 - lo_p]
                } else {
                    INF
                };
                let up = if j >= lo_p && j <= hi_p {
                    prev[j - lo_p]
                } else {
                    INF
                };
                let left = if j > lo { cur[off - 1] } else { INF };
                let cost = u32::from(rb != query[j - 1]);
                let diag = diag.saturating_add(cost);
                let up = up.saturating_add(1);
                let left = left.saturating_add(1);
                let (best, f) = if diag <= up && diag <= left {
                    (diag, 0u8)
                } else if up <= left {
                    (up, 1u8)
                } else {
                    (left, 2u8)
                };
                cur[off] = best;
                from[base + off] = f;
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        at(n, m).map_or(INF, |_| prev[m - lo_of(n)])
    }

    /// The `(band, stride, from-size)` the prep in [`align_banded`] derives for a
    /// pair whose lengths are small enough that the `MAX_DP_CELLS` ceiling never
    /// binds (true for every input in these proptests).
    fn prep(n: usize, m: usize, raw_band: usize) -> (usize, usize, usize) {
        let need = n.abs_diff(m);
        let band = raw_band.max(need) + 1;
        assert!(band <= max_band_for(n), "ceiling must not bind in tests");
        let stride = (2 * band + 1).min(m + 1);
        let size = (n + 1) * stride;
        (band, stride, size)
    }

    #[test]
    fn identical_segments_are_one_match_run() {
        let a = b"ACGTACGTACGT";
        let al = align_banded(a, a, 8);
        assert_eq!(al.ops, vec![Op::Match(12)]);
        assert_eq!(al.dist, 0);
    }

    #[test]
    fn a_substitution_costs_one() {
        let al = align_banded(b"ACGTACGT", b"ACGAACGT", 8);
        assert_eq!(al.dist, 1);
        assert_eq!(al.ops, vec![Op::Match(3), Op::Sub(b'A'), Op::Match(4)]);
    }

    #[test]
    fn an_insertion_is_recovered() {
        let al = align_banded(b"ACGTACGT", b"ACGTTTACGT", 8);
        assert_eq!(al.dist, 2);
        assert_eq!(apply(b"ACGTACGT", &al.ops), b"ACGTTTACGT");
    }

    #[test]
    fn a_deletion_is_recovered() {
        let al = align_banded(b"ACGTTTACGT", b"ACGTACGT", 8);
        assert_eq!(al.dist, 2);
        assert_eq!(apply(b"ACGTTTACGT", &al.ops), b"ACGTACGT");
    }

    #[test]
    fn empty_inputs() {
        assert_eq!(align_banded(b"", b"", 4).ops, vec![]);
        assert_eq!(
            align_banded(b"", b"ACGT", 4).ops,
            vec![Op::Ins(b"ACGT".to_vec())]
        );
        assert_eq!(align_banded(b"ACGT", b"", 4).ops, vec![Op::Del(4)]);
    }

    #[test]
    fn a_homopolymer_indel_is_one_del_op() {
        // ONT's signature error. It must compact into a single Del, not six —
        // the run length is what the entropy coder models cheaply.
        let al = align_banded(b"ACGAAAAAAGT", b"ACGGT", 8);
        assert_eq!(al.dist, 6);
        assert_eq!(apply(b"ACGAAAAAAGT", &al.ops), b"ACGGT");
        assert_eq!(
            al.ops.iter().filter(|o| matches!(o, Op::Del(_))).count(),
            1,
            "a homopolymer deletion must be ONE run-length op: {:?}",
            al.ops
        );
    }

    #[test]
    fn long_sequences_stay_within_band_memory() {
        // Storage is O(n * band), not O(n * m). At this size a full table would
        // be ~10^8 cells (~400 MB) per call; banded it is ~10^6. The consensus
        // aligns whole reads, so this is the real operating point, and the test
        // exists to keep the allocation honest as much as the answer.
        let mut a = Vec::new();
        let mut x: u32 = 5;
        for _ in 0..10_000 {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            a.push(b"ACGT"[(x >> 16) as usize % 4]);
        }
        // A copy with a handful of edits, well inside a narrow band.
        let mut b = a.clone();
        b[100] = b'A';
        b[5000] = b'C';
        b.remove(7000);
        let al = align_banded(&a, &b, 32);
        assert_eq!(apply(&a, &al.ops), b, "must still round-trip at length");
        assert!(al.dist <= 4, "a few edits, got {}", al.dist);
    }

    #[test]
    fn wide_band_on_a_long_read_stays_within_the_cell_budget() {
        // The OOM regression guard: a huge requested band on a long read must be
        // narrowed to honour MAX_DP_CELLS, not allocate O(n * band). The result
        // must still round-trip — narrowing costs ratio, never correctness.
        let mut a = Vec::new();
        let mut x: u32 = 9;
        for _ in 0..200_000 {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            a.push(b"ACGT"[(x >> 16) as usize % 4]);
        }
        let mut b = a.clone();
        b[1000] = b'A';
        b[150_000] = b'C';
        // A band of 4096 on a 200 kb read is ~1.6 G cells unbanded-capped; the
        // ceiling must pull it back to `max_band_for(n)`.
        let mb = max_band_for(a.len());
        assert!(mb < 4096, "budget must bind here: max_band={mb}");
        let al = align_banded(&a, &b, 4096);
        assert_eq!(apply(&a, &al.ops), b, "must round-trip at the capped band");
    }

    #[test]
    fn max_band_never_exceeds_the_cell_budget() {
        for &n in &[1usize, 1_000, 50_000, 286_296, 1_000_000] {
            let b = max_band_for(n);
            assert!(
                (n + 1) * (2 * b + 1) <= MAX_DP_CELLS,
                "n={n} band={b} exceeds budget"
            );
        }
    }

    #[test]
    fn degenerate_length_mismatch_falls_back_and_round_trips() {
        // When even the correctness floor |n-m| exceeds the budget (a long read
        // hanging off a short reference), the trivial delete-all/insert-all
        // rewrite must still reconstruct the query exactly.
        let refr = vec![b'A'; 8];
        let mut query = Vec::new();
        let mut x: u32 = 3;
        for _ in 0..40_000_000 {
            // long enough that need+1 > max_band_for(8)
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            query.push(b"ACGT"[(x >> 16) as usize % 4]);
        }
        // Guard: this really is the degenerate branch, not a normal band.
        assert!(query.len().abs_diff(refr.len()) + 1 > max_band_for(refr.len()));
        let al = align_banded(&refr, &query, 8);
        assert_eq!(apply(&refr, &al.ops), query, "fallback must round-trip");
    }

    #[test]
    fn a_match_past_the_end_of_the_reference_yields_only_what_is_there() {
        let del = |n| [Op::Del(n), Op::Match(2)];
        assert_eq!(apply(b"ACGT", &del(2)), b"GT");
        assert_eq!(apply(b"ACGT", &del(3)), b"T");
        assert_eq!(apply(b"ACGT", &del(4)), b"");
        assert_eq!(apply(b"ACGT", &del(5)), b"");
        assert_eq!(apply(b"", &[Op::Sub(b'C'), Op::Match(1)]), b"C");
    }

    #[test]
    fn a_thread_keeps_no_large_buffer() {
        let a = vec![b'A'; 100_000];
        let al = align_banded(&a, &a, 32);
        assert_eq!(al.ops, vec![Op::Match(100_000)]);
        let s = SCRATCH.take();
        assert!(s.bits.capacity() * 16 <= MAX_KEPT_BYTES);
        assert!(s.eqs.capacity() * 8 <= MAX_KEPT_BYTES);
        assert!(s.plus.capacity() * 8 <= MAX_KEPT_BYTES);
        assert!(s.minus.capacity() * 8 <= MAX_KEPT_BYTES);
    }

    #[test]
    fn band_is_widened_to_span_the_length_difference() {
        // A band narrower than |n-m| would leave the corner unreachable and the
        // result meaningless, so it is widened rather than trusted.
        let al = align_banded(b"ACGTACGTACGTACGT", b"ACGT", 1);
        assert_eq!(apply(b"ACGTACGTACGTACGT", &al.ops), b"ACGT");
    }

    proptest! {
        /// The bit-parallel fill gives every cell inside the band the predecessor the
        /// plain recurrence gives it, so the script is the same too. Lengths cross
        /// several words, and pairs are related as often as not, so that values
        /// go down as well as up along a row.
        #[test]
        fn fill_matches_the_plain_recurrence(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACGTN"[..]), 1..300),
            other in proptest::collection::vec(proptest::sample::select(&b"ACGTn"[..]), 1..300),
            edits in proptest::option::of(proptest::collection::vec((0usize..300, 0u8..3), 0..60)),
            raw_band in prop_oneof![0usize..20, 20usize..200],
        ) {
            let query = match edits {
                None => other,
                Some(edits) => {
                    let mut q = refr.clone();
                    for (at, kind) in edits {
                        let at = at % q.len();
                        match kind {
                            0 => q[at] = b'T',
                            1 => q.insert(at, b'A'),
                            _ if q.len() > 1 => { q.remove(at); }
                            _ => {}
                        }
                    }
                    q
                }
            };
            let (n, m) = (refr.len(), query.len());
            let (band, stride, size) = prep(n, m, raw_band);
            let mut from = vec![0u8; size];
            let dist = fill_rowmajor(&refr, &query, band, stride, &mut from);
            // A scratch that an earlier, unrelated pair has written to must not show.
            let mut scratch = Scratch::default();
            scratch.bits = fill(&query, &refr, band, &mut scratch).bits;
            let tb = fill(&refr, &query, band, &mut scratch);
            for i in 1..=n {
                let lo = i.saturating_sub(band);
                for j in lo.max(1)..=(i + band).min(m) {
                    let want = [Step::Diag, Step::Up, Step::Left][from[i * stride + j - lo] as usize];
                    prop_assert_eq!(tb.step(i, j), want, "cell ({}, {}) band {}", i, j, band);
                }
            }
            let al = align_banded(&refr, &query, raw_band);
            prop_assert_eq!(al.dist, dist);
            prop_assert_eq!(apply(&refr, &al.ops), query);
        }

        /// The property the codec depends on: replaying an alignment must
        /// reconstruct the query exactly. An alignment that does not round-trip
        /// is worse than useless — it silently corrupts the read.
        #[test]
        fn alignment_round_trips(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..80),
            query in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..80),
        ) {
            let al = align_banded(&refr, &query, 16);
            prop_assert_eq!(apply(&refr, &al.ops), query);
        }

        /// Deterministic: equal-cost paths must resolve the same way every time.
        #[test]
        fn deterministic(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..60),
            query in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..60),
        ) {
            prop_assert_eq!(align_banded(&refr, &query, 12), align_banded(&refr, &query, 12));
        }

        /// A wide band must find the true edit distance. Checked against a plain
        /// unbanded Levenshtein, so the DP is verified against a reference
        /// implementation rather than against itself.
        #[test]
        fn matches_unbanded_levenshtein(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACG"[..]), 0..40),
            query in proptest::collection::vec(proptest::sample::select(&b"ACG"[..]), 0..40),
        ) {
            let (n, m) = (refr.len(), query.len());
            let mut d = vec![vec![0u32; m + 1]; n + 1];
            for i in 0..=n { d[i][0] = i as u32; }
            for j in 0..=m { d[0][j] = j as u32; }
            for i in 1..=n {
                for j in 1..=m {
                    let c = u32::from(refr[i - 1] != query[j - 1]);
                    d[i][j] = (d[i - 1][j - 1] + c).min(d[i - 1][j] + 1).min(d[i][j - 1] + 1);
                }
            }
            let al = align_banded(&refr, &query, 64);
            prop_assert_eq!(al.dist, d[n][m]);
        }
    }
}
