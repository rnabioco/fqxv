//! Edit-distance Wavefront Alignment (WFA) with traceback.
//!
//! Clean-room from Marco-Sola et al., *Fast gap-affine pairwise alignment using
//! the wavefront algorithm* (Bioinformatics 2021) — the recurrences only, never
//! any existing WFA source. This is the simplest variant: **unit edit costs**
//! (Levenshtein — match 0, substitution / insertion / deletion 1 each), the same
//! cost model as [`crate::align_banded`], so the two are drop-in comparable.
//!
//! ## Why it exists
//!
//! [`crate::align_banded`] is a banded DP: its work is `O(n · band)` no matter
//! how similar the two segments are. WFA's work instead scales with the
//! alignment **score** `s` (the number of edits). On low-divergence data — a HiFi
//! read against its consensus at ~0.5% error, a 13 kb read needing only ~60–70
//! edits — that is a different complexity class, and it degrades gracefully
//! toward the DP as divergence rises rather than hitting a band cap.
//!
//! It began as a standalone prototype to measure that trade-off, and the docs
//! said so long after it stopped being true: `fqxv-lroverlap`'s consensus
//! builder votes reads onto the draft through [`wfa_align_opt`], and that runs
//! on the compress path (`build_reference` -> `consensus`). Treat it as live
//! code.
//!
//! It deliberately finds a different (equal-cost) path than the DP, so its
//! output is not byte-identical to [`crate::align_banded`] — only the distances
//! agree.
//!
//! ## The recurrence
//!
//! A single wavefront per score `s` stores, per diagonal `k = query_pos −
//! refr_pos`, the farthest-reaching offset `M[s][k] = query_pos` (equivalently
//! `refr_pos = offset − k`). Each score step is:
//!
//! - **EXTEND**: advance along every diagonal while `refr`/`query` bases match.
//! - **TARGET**: if diagonal `k = m − n` reached offset `m`, the corner `(n, m)`
//!   is found and `s` is the edit distance.
//! - **EXPAND** to `s+1`: per diagonal `k`, take the max reach over the three
//!   unit-cost predecessors — substitution `M[s][k] + 1`, insertion
//!   `M[s][k−1] + 1`, deletion `M[s][k+1]` — then EXTEND again.
//!
//! Every wavefront is retained so the edit script can be traced back from the
//! corner. That makes traceback storage **`O(s²)`** — fine at HiFi divergence,
//! but the reason a memory-safe production form (BiWFA, `O(s)` space) would be
//! needed for the high-error ONT regime. See the crate's WFA benchmark example.

use crate::align::{Alignment, Op};

/// Sentinel offset for a diagonal not (yet) reached at a given score.
const NEG: i32 = i32::MIN;

/// Which unit-cost predecessor produced a wavefront cell — recorded implicitly
/// (recomputed in traceback) rather than stored, and mapped back to an [`Op`].
#[derive(Clone, Copy)]
enum Kind {
    /// Same diagonal, offset `+1`: a mismatch consuming one base of each.
    Sub,
    /// From diagonal `k−1`, offset `+1`: a query base absent from the reference.
    Ins,
    /// From diagonal `k+1`, offset unchanged: a reference base absent from query.
    Del,
}

/// Every wavefront of a sweep, one after the other. The one for score `s` holds the
/// diagonals `-s..=s`, with a [`NEG`] cell at each end, so that the three predecessors of
/// any cell of the next one can be read without a bounds check.
struct Wavefronts(Vec<i32>);

impl Wavefronts {
    /// The wavefront for score `s`, diagonal `k` at index `k + s + 1`.
    fn get(&self, s: i32) -> &[i32] {
        let s = s as usize;
        // The ones before it hold 3, 5, 7, ... cells.
        &self.0[s * (s + 2)..(s + 1) * (s + 3)]
    }
}

/// Fold one predecessor candidate into `best`, keeping the largest offset. The
/// caller offers candidates substitution-first, then deletion, then insertion,
/// and this replaces only on a *strictly* greater offset, so equal-offset ties
/// resolve to that fixed priority — mirroring `align_banded`'s tie-break and
/// making the trace deterministic.
#[inline]
fn fold(best: &mut Option<(Kind, i32)>, kind: Kind, o: i32, k: i32, n: i32, m: i32) {
    // Validity: `query_pos = o` in `0..=m`, `refr_pos = o − k` in `0..=n`.
    if !(0..=m).contains(&o) {
        return;
    }
    let i = o - k;
    if !(0..=n).contains(&i) {
        return;
    }
    match best {
        Some((_, bo)) if *bo >= o => {}
        _ => *best = Some((kind, o)),
    }
}

/// The best predecessor of cell `(s, k)` given the previous wavefront `prev`
/// (score `s−1`): its edit [`Kind`] and the offset *before* this score's extend.
/// Returns `None` if the cell is unreachable. The forward sweep takes
/// the same offset, by [`expand`], and has no use for the kind.
fn expand_cell(prev: &[i32], s: i32, k: i32, n: i32, m: i32) -> Option<(Kind, i32)> {
    // `NEG` outside the diagonals `prev` has.
    let at = |k: i32| prev.get((k + s) as usize).copied().unwrap_or(NEG);
    let mut best: Option<(Kind, i32)> = None;
    let sub = at(k);
    if sub != NEG {
        fold(&mut best, Kind::Sub, sub + 1, k, n, m);
    }
    let del = at(k + 1);
    if del != NEG {
        fold(&mut best, Kind::Del, del, k, n, m);
    }
    let ins = at(k - 1);
    if ins != NEG {
        fold(&mut best, Kind::Ins, ins + 1, k, n, m);
    }
    best
}

/// The offsets of a wavefront before it is extended, for the diagonals from `klo`: the
/// same maximum over the valid predecessors as [`expand_cell`], without a branch.
/// `prev` starts at the cell for diagonal `klo - 1`.
fn expand(prev: &[i32], cur: &mut [i32], klo: i32, n: i32, m: i32) {
    for ((p, c), k) in prev.windows(3).zip(cur).zip(klo..) {
        // The offsets whose cell `(o - k, o)` lies within both sequences.
        let (lo, hi) = (k.max(0), m.min(n + k));
        let valid = |o: i32| if (o >= lo) & (o <= hi) { o } else { NEG };
        *c = valid(p[1].wrapping_add(1))
            .max(valid(p[2]))
            .max(valid(p[0].wrapping_add(1)));
    }
}

/// How many bases `a` and `b` have in common from the start.
#[inline]
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    let mut at = 0;
    while let (Some(x), Some(y)) = (a[at..].first_chunk::<8>(), b[at..].first_chunk::<8>()) {
        let diff = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if diff != 0 {
            return at + diff.trailing_zeros() as usize / 8;
        }
        at += 8;
    }
    at + a[at..]
        .iter()
        .zip(&b[at..])
        .take_while(|(x, y)| x == y)
        .count()
}

/// Forward sweep: build wavefronts until the corner is reached or `max_score` is
/// exceeded. Returns every wavefront (retained for traceback) and `Some(sf)` with
/// the final score if the corner was reached, else `None` (capped). Callers pass
/// `n, m > 0`.
fn forward(
    refr: &[u8],
    query: &[u8],
    max_score: i32,
    n: i32,
    m: i32,
    k_target: i32,
) -> (Wavefronts, Option<i32>) {
    let extend =
        |k: i32, o: i32| o + common_prefix(&refr[(o - k) as usize..], &query[o as usize..]) as i32;

    // Score 0: only diagonal 0, extending through the leading match run.
    let first = extend(0, 0);
    let mut all = Wavefronts(vec![NEG, first, NEG]);
    if k_target == 0 && first == m {
        return (all, Some(0));
    }

    let mut s = 0i32;
    loop {
        s += 1;
        if s > max_score {
            return (all, None);
        }
        let start = all.0.len();
        all.0.resize(start + 2 * s as usize + 3, NEG);
        let (prev, cur) = all.0.split_at_mut(start);
        let prev = &prev[start - (2 * s as usize + 1)..];
        let klo = (-s).max(-n);
        let khi = s.min(m);
        // Diagonal `k` is at `k + s` in `prev` and `k + s + 1` in `cur`. Its
        // neighbours at the ends of this one are past the ends of `prev`.
        let mut padded_lo = [NEG; 3];
        let mut padded_hi = [NEG; 3];
        let at = |k: i32| {
            usize::try_from(k + s)
                .ok()
                .and_then(|i| prev.get(i))
                .copied()
                .unwrap_or(NEG)
        };
        for (d, (lo, hi)) in (-1..=1).zip(padded_lo.iter_mut().zip(&mut padded_hi)) {
            *lo = at(klo + d);
            *hi = at(khi + d);
        }
        let cur = &mut cur[(klo + s + 1) as usize..=(khi + s + 1) as usize];
        let last = cur.len() - 1;
        expand(&padded_lo, &mut cur[..1], klo, n, m);
        if last > 1 {
            let from = (klo + s) as usize;
            expand(&prev[from..=from + last], &mut cur[1..last], klo + 1, n, m);
        }
        expand(&padded_hi, &mut cur[last..], khi, n, m);
        for (c, k) in cur.iter_mut().zip(klo..) {
            if *c != NEG {
                *c = extend(k, *c);
            }
        }
        if (klo..=khi).contains(&k_target) && cur[(k_target - klo) as usize] == m {
            return (all, Some(s));
        }
    }
}

/// Total wavefront cells retained by the forward sweep — the `O(s²)` traceback
/// footprint, in `i32` offsets (4 bytes each). A diagnostic for the memory
/// sweep in the WFA benchmark; the empty-segment fast paths store nothing.
#[must_use]
pub fn wfa_cells(refr: &[u8], query: &[u8], max_score: u32) -> usize {
    let (n_us, m_us) = (refr.len(), query.len());
    if n_us == 0 || m_us == 0 {
        return 0;
    }
    let max_score = i32::try_from(max_score).unwrap_or(i32::MAX);
    let (n, m) = (n_us as i32, m_us as i32);
    let (wavefronts, _) = forward(refr, query, max_score, n, m, m - n);
    // Not the two cells of padding each has.
    let mut cells = 0;
    let mut width = 1;
    let mut left = wavefronts.0.len();
    while left > 0 {
        left -= width + 2;
        cells += width;
        width += 2;
    }
    cells
}

/// Align `refr` to `query` under unit edit costs with the wavefront algorithm,
/// returning the edit script that rewrites `refr` into `query` (so
/// `apply(refr, ops) == query`).
///
/// `max_score` caps the edit distance explored, exactly as `align_banded`'s band
/// bounds its work: if the true distance would exceed it, this returns the same
/// trivial fallback `align_banded` uses when no bounded band can span the corner
/// — `vec![Op::Del(n), Op::Ins(query)]` — which round-trips in `O(m)` memory and
/// keeps a pathological pair from exploding the `O(s²)` wavefront storage.
///
/// The path found is optimal (WFA finds the true edit distance when uncapped) but
/// generally *different* from `align_banded`'s equal-cost path, so output is not
/// byte-identical to the DP.
#[must_use]
pub fn wfa_align(refr: &[u8], query: &[u8], max_score: u32) -> Alignment {
    wfa_align_opt(refr, query, max_score).unwrap_or_else(|| Alignment {
        // Capped: the same bounded, round-tripping rewrite the DP falls back to.
        ops: vec![Op::Del(refr.len() as u32), Op::Ins(query.to_vec())],
        dist: (refr.len() + query.len()) as u32,
    })
}

/// Like [`wfa_align`], but returns `None` when the optimal edit distance would
/// exceed `max_score`, so a caller can fall back to another aligner instead of
/// taking the bounded `[Del, Ins]` rewrite. The empty-segment and successful
/// cases always return `Some`. This is what a divergence-gated encoder uses: try
/// WFA on a read expected to be similar, and on the rare miss (the read was more
/// divergent than its band implied) drop to the banded DP for a real alignment.
#[must_use]
pub fn wfa_align_opt(refr: &[u8], query: &[u8], max_score: u32) -> Option<Alignment> {
    let (n_us, m_us) = (refr.len(), query.len());
    // Empty-segment fast paths, identical to `align_banded`.
    if n_us == 0 {
        return Some(Alignment {
            ops: if m_us == 0 {
                Vec::new()
            } else {
                vec![Op::Ins(query.to_vec())]
            },
            dist: m_us as u32,
        });
    }
    if m_us == 0 {
        return Some(Alignment {
            ops: vec![Op::Del(n_us as u32)],
            dist: n_us as u32,
        });
    }

    let (n, m) = (n_us as i32, m_us as i32);
    let k_target = m - n;
    let max_score = i32::try_from(max_score).unwrap_or(i32::MAX);

    let (wavefronts, sf) = forward(refr, query, max_score, n, m, k_target);
    let sf = sf?;

    // Traceback from the corner. At each score the cell is the edit that reached
    // it followed by an extend run; walking down to score 0 and reversing yields
    // the forward script. Emitting `Match(run)`, `Sub`, `Ins(one)`, `Del(1)` and
    // then run-length compacting reproduces `align_banded`'s output shape.
    let mut rev: Vec<Op> = Vec::new();
    let mut k = k_target;
    let mut s = sf;
    while s > 0 {
        let final_o = wavefronts.get(s)[(k + s + 1) as usize];
        let (kind, pre) =
            expand_cell(wavefronts.get(s - 1), s, k, n, m).expect("traced cell reachable");
        let matches = final_o - pre; // extend run AFTER this edit (forward-last)
        if matches > 0 {
            rev.push(Op::Match(matches as u32));
        }
        match kind {
            Kind::Sub => rev.push(Op::Sub(query[(pre - 1) as usize])),
            Kind::Ins => {
                rev.push(Op::Ins(vec![query[(pre - 1) as usize]]));
                k -= 1;
            }
            Kind::Del => {
                rev.push(Op::Del(1));
                k += 1;
            }
        }
        s -= 1;
    }
    // Score 0: the leading match run from (0, 0).
    let lead = wavefronts.get(0)[1];
    if lead > 0 {
        rev.push(Op::Match(lead as u32));
    }
    rev.reverse();

    // Compact runs exactly as `align_banded` does.
    let mut ops: Vec<Op> = Vec::with_capacity(rev.len());
    for op in rev {
        match (ops.last_mut(), op) {
            (Some(Op::Match(a)), Op::Match(b)) => *a += b,
            (Some(Op::Del(a)), Op::Del(b)) => *a += b,
            (Some(Op::Ins(a)), Op::Ins(b)) => a.extend(b),
            (_, op) => ops.push(op),
        }
    }
    ops.shrink_to_fit();
    Some(Alignment {
        ops,
        dist: sf as u32,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{align_banded, apply};
    use proptest::prelude::*;

    // A big cap: past any edit distance the small proptest inputs can reach, so
    // the wavefront is never spuriously capped when correctness is under test.
    const BIG: u32 = 1 << 20;

    #[test]
    fn identical_segments_are_one_match_run() {
        let a = b"ACGTACGTACGT";
        let al = wfa_align(a, a, BIG);
        assert_eq!(al.ops, vec![Op::Match(12)]);
        assert_eq!(al.dist, 0);
    }

    #[test]
    fn a_substitution_costs_one() {
        let al = wfa_align(b"ACGTACGT", b"ACGAACGT", BIG);
        assert_eq!(al.dist, 1);
        assert_eq!(apply(b"ACGTACGT", &al.ops), b"ACGAACGT");
    }

    #[test]
    fn an_insertion_is_recovered() {
        let al = wfa_align(b"ACGTACGT", b"ACGTTTACGT", BIG);
        assert_eq!(al.dist, 2);
        assert_eq!(apply(b"ACGTACGT", &al.ops), b"ACGTTTACGT");
    }

    #[test]
    fn a_deletion_is_recovered() {
        let al = wfa_align(b"ACGTTTACGT", b"ACGTACGT", BIG);
        assert_eq!(al.dist, 2);
        assert_eq!(apply(b"ACGTTTACGT", &al.ops), b"ACGTACGT");
    }

    #[test]
    fn empty_inputs() {
        assert_eq!(wfa_align(b"", b"", BIG).ops, vec![]);
        assert_eq!(
            wfa_align(b"", b"ACGT", BIG).ops,
            vec![Op::Ins(b"ACGT".to_vec())]
        );
        assert_eq!(wfa_align(b"ACGT", b"", BIG).ops, vec![Op::Del(4)]);
    }

    #[test]
    fn a_homopolymer_indel_compacts_to_one_del() {
        let refr = b"ACGAAAAAAGT";
        let al = wfa_align(refr, b"ACGGT", BIG);
        assert_eq!(al.dist, 6);
        assert_eq!(apply(refr, &al.ops), b"ACGGT");
        assert_eq!(
            al.ops.iter().filter(|o| matches!(o, Op::Del(_))).count(),
            1,
            "a homopolymer deletion must be ONE run-length op: {:?}",
            al.ops
        );
    }

    #[test]
    fn cap_returns_the_bounded_fallback() {
        // A maximally divergent pair (edit distance 40) with a tiny cap must fall
        // back to the delete-all/insert-all rewrite rather than explode — and the
        // fallback must still round-trip.
        let refr = vec![b'A'; 40];
        let query = vec![b'C'; 40];
        let al = wfa_align(&refr, &query, 5);
        assert_eq!(al.ops, vec![Op::Del(40), Op::Ins(query.clone())]);
        assert_eq!(al.dist, 80);
        assert_eq!(apply(&refr, &al.ops), query);
    }

    #[test]
    fn cells_grow_with_score_and_stay_bounded_by_the_cap() {
        // Identical sequences reach the corner at score 0 (one wavefront cell);
        // a divergent capped pair stores O(cap²) and no more.
        assert_eq!(wfa_cells(b"ACGTACGT", b"ACGTACGT", BIG), 1);
        let refr = vec![b'A'; 200];
        let query = vec![b'C'; 200];
        let cap = 8u32;
        let cells = wfa_cells(&refr, &query, cap);
        // Wavefronts 0..=cap+1 each length 2s+1: bounded, never O(n·m).
        let bound: usize = (0..=cap as usize + 1).map(|s| 2 * s + 1).sum();
        assert!(cells <= bound, "cells {cells} exceed cap bound {bound}");
    }

    proptest! {
        /// Every cell of every wavefront is the best predecessor by the plain
        /// definition, extended base by base. The traceback relies on it.
        #[test]
        fn the_sweep_matches_the_definition(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACG"[..]), 1..60),
            query in proptest::collection::vec(proptest::sample::select(&b"ACG"[..]), 1..60),
        ) {
            let (n, m) = (refr.len() as i32, query.len() as i32);
            let (all, end) = forward(&refr, &query, 200, n, m, m - n);
            for s in 1..=end.expect("within the cap") {
                let wf = all.get(s);
                prop_assert_eq!((wf[0], wf[wf.len() - 1]), (NEG, NEG));
                for k in -s..=s {
                    let want = expand_cell(all.get(s - 1), s, k, n, m).map_or(NEG, |(_, mut o)| {
                        while o < m && o - k < n && query[o as usize] == refr[(o - k) as usize] {
                            o += 1;
                        }
                        o
                    });
                    prop_assert_eq!(wf[(k + s + 1) as usize], want, "score {} diagonal {}", s, k);
                }
            }
        }

        /// Non-negotiable: replaying a WFA alignment must reconstruct the query.
        #[test]
        fn wfa_round_trips(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..80),
            query in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..80),
        ) {
            let al = wfa_align(&refr, &query, BIG);
            prop_assert_eq!(apply(&refr, &al.ops), query);
        }

        /// Optimality: uncapped WFA finds the true edit distance, which a wide
        /// exact band DP also finds — so their distances must agree.
        #[test]
        fn wfa_matches_wide_band_dp(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..80),
            query in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..80),
        ) {
            let w = wfa_align(&refr, &query, BIG);
            let d = align_banded(&refr, &query, 128);
            prop_assert_eq!(w.dist, d.dist);
        }

        /// Optimality against an independent brute-force Levenshtein reference,
        /// so WFA is verified against a third implementation, not just the DP.
        #[test]
        fn wfa_matches_brute_levenshtein(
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
            prop_assert_eq!(wfa_align(&refr, &query, BIG).dist, d[n][m]);
        }

        /// Deterministic: identical inputs yield an identical alignment.
        #[test]
        fn wfa_deterministic(
            refr in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..60),
            query in proptest::collection::vec(proptest::sample::select(&b"ACGT"[..]), 0..60),
        ) {
            prop_assert_eq!(wfa_align(&refr, &query, BIG), wfa_align(&refr, &query, BIG));
        }
    }
}
