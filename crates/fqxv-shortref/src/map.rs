//! Placing reads on the reference.
//!
//! Costs are in the design's units, roughly a bit each: 9 for a mismatch, 31 for a
//! free-standing position, 9 for one near its mate.

use fqxv_dna::code_strict;
use rayon::prelude::*;

use crate::align::{
    Alignment, MAX_PLACED, MAX_TEMPLATE, Placement, mates, predict, template_length,
};
use crate::assemble::complement_any;
use crate::index::Index;
use crate::kmer::{K, sampled_kmers};
use crate::packed::{WORD, revcomp_word};
use crate::reads::Reads;
use crate::reference::Reference;
use crate::{Error, MAX_GROUP, Result};

/// Cost of a mismatch.
pub(crate) const MISMATCH: u32 = 9;
/// Cost of a position given nothing to predict it from.
pub(crate) const FREE: u32 = 31;
/// Cost of a position given a mate nearby.
const NEAR: u32 = 9;
/// Above this cost a read is stored as a literal.
pub(crate) const LITERAL: u32 = 480;

/// K-mers looked up before deciding whether a spot needs the rest.
const QUICK_SEEDS: usize = 4;
/// Distinct diagonals collected for a read.
const MAX_DIAGONALS: usize = 48;
/// Diagonals whose mismatches are counted, most votes first.
const MAX_CANDIDATES: usize = 16;
/// Candidates of each mate considered when choosing the two together.
const MAX_JOINT: usize = 12;
/// Candidates considered for splitting a read.
const MAX_SPLIT: usize = 8;
/// Mismatches up to which a pair found by the quick lookup is accepted.
const QUICK_MISMATCHES: u32 = 4;
/// Mismatches up to which a proper pair needs no search beside the mate.
const PAIR_MISMATCHES: u32 = 3;
/// Mismatches up to which a placement is worth searching beside.
const ANCHOR_MISMATCHES: u32 = 5;
/// Mismatches above which splitting a read is tried.
const SPLIT_MISMATCHES: u32 = 3;
/// Extra cost of a split: where it is, and that there is one.
const SPLIT: u32 = 7;
/// Cost of a second placement within 64 bases of the first on the same strand.
const SPLIT_NEAR: u32 = 10;
/// A split must be cheaper than a single placement by more than this.
const SPLIT_MARGIN: u32 = 6;
/// K-mer length for the search beside a mate.
const RESCUE_K: usize = 12;
/// Reads the search beside a mate accepts.
const RESCUE_LENGTHS: std::ops::RangeInclusive<usize> = 32..=512;

#[derive(Debug, Clone, Copy)]
struct Candidate {
    at: Placement,
    votes: u16,
    mismatches: u32,
}

impl Candidate {
    /// Best first, with ties broken by position so the order is total.
    fn rank(&self) -> (u32, Placement) {
        (self.mismatches, self.at)
    }

    fn cost(&self) -> u32 {
        self.mismatches * MISMATCH
    }
}

/// A read packed on both strands, for counting mismatches a word at a time.
#[derive(Debug, Default)]
struct Packed {
    len: usize,
    /// Forward bases, then the reverse complement.
    bases: [Vec<u64>; 2],
    /// The low bit of each base's pair is set where the read has A/C/G/T. An N never
    /// counts as a mismatch, because it is coded separately.
    known: [Vec<u64>; 2],
}

impl Packed {
    fn set(&mut self, read: &[u8]) {
        self.len = read.len();
        let words = read.len().div_ceil(WORD);
        for v in self.bases.iter_mut().chain(&mut self.known) {
            v.clear();
            v.resize(words, 0);
        }
        let ([fwd, rev], [fwd_known, rev_known]) = (&mut self.bases, &mut self.known);
        for ((c, b), k) in read.chunks(WORD).zip(&mut *fwd).zip(&mut *fwd_known) {
            (*b, *k) = pack_word(c);
        }
        // The other strand, a word at a time from the end of the read.
        for (w, (b, k)) in rev.iter_mut().zip(rev_known).enumerate() {
            let end = read.len() - w * WORD;
            let n = end.min(WORD);
            *k = revcomp_word(!word_at(fwd_known, end - n), n);
            *b = revcomp_word(word_at(fwd, end - n), n) & (*k * 3);
        }
    }

    /// Mismatching bases of word `w`, one flag bit per base pair.
    #[inline]
    fn differ(&self, rf: &Reference, at: Placement, w: usize) -> u64 {
        let s = usize::from(at.rc);
        let x = rf.seq.word(at.pos as usize + w * WORD) ^ self.bases[s][w];
        (x | x >> 1) & self.known[s][w]
    }

    #[inline]
    fn mismatches(&self, rf: &Reference, at: Placement) -> u32 {
        (0..self.bases[0].len())
            .map(|w| self.differ(rf, at, w).count_ones())
            .sum()
    }
}

/// Up to 32 bases packed, with zeros for anything but A/C/G/T, and a word with the low
/// bit of each base's pair set where the read has A/C/G/T.
#[inline]
fn pack_word(s: &[u8]) -> (u64, u64) {
    let mut ascii = [0u8; WORD];
    ascii[..s.len()].copy_from_slice(s);
    let (mut code, mut known) = ([0u8; WORD], [0u8; WORD]);
    for i in 0..WORD {
        let b = ascii[i];
        let k =
            u8::from(b == b'A') | u8::from(b == b'C') | u8::from(b == b'G') | u8::from(b == b'T');
        known[i] = k;
        // Exact for the four bases.
        code[i] = (b >> 1 ^ b >> 2) & (k * 3);
    }
    (gather_pairs(&code), gather_pairs(&known))
}

/// The low two bits of each byte, side by side.
#[inline]
fn gather_pairs(v: &[u8; WORD]) -> u64 {
    let mut w = 0;
    for (i, c) in v.as_chunks::<8>().0.iter().enumerate() {
        let mut x = c.iter().rev().fold(0u64, |x, &b| x << 8 | u64::from(b));
        x = (x | x >> 6) & 0x000F_000F_000F_000F;
        x = (x | x >> 12) & 0x0000_00FF_0000_00FF;
        x = (x | x >> 24) & 0xFFFF;
        w |= x << (16 * i);
    }
    w
}

/// The 32 bases of `words` from base `i`, padded with zeros.
#[inline]
fn word_at(words: &[u64], i: usize) -> u64 {
    let (w, s) = (i / WORD, 2 * (i % WORD));
    let lo = words[w] >> s;
    if s == 0 {
        lo
    } else {
        lo | words.get(w + 1).map_or(0, |&hi| hi << (64 - s))
    }
}

/// Reusable buffers for mapping one spot at a time.
#[derive(Debug, Default)]
struct Mapper {
    packed: [Packed; MAX_GROUP],
    seeds: [Vec<(usize, u64, bool)>; MAX_GROUP],
    cands: [Vec<Candidate>; MAX_GROUP],
    /// Mismatches before each base, for one split candidate after another.
    before: Vec<i16>,
}

impl Mapper {
    /// Find and rank the diagonals read `j` shares k-mers with, using its first
    /// `limit` seeds.
    fn find(&mut self, rf: &Reference, ix: &Index, j: usize, limit: usize) {
        let (cands, read) = (&mut self.cands[j], &self.packed[j]);
        cands.clear();
        for &(i, h, rev) in self.seeds[j].iter().take(limit) {
            ix.lookup(h, |p, prev| {
                let rc = rev != prev;
                let before = if rc { read.len - K - i } else { i };
                let Some(pos) = p.checked_sub(before) else {
                    return;
                };
                let at = Placement {
                    pos: pos as u32,
                    rc,
                };
                if let Some(c) = cands.iter_mut().find(|c| c.at == at) {
                    c.votes += 1;
                } else if cands.len() < MAX_DIAGONALS && rf.holds(pos as i64, read.len) {
                    rf.seq.prefetch(pos);
                    cands.push(Candidate {
                        at,
                        votes: 1,
                        mismatches: 0,
                    });
                }
            });
        }
        if cands.len() > MAX_CANDIDATES {
            cands.sort_unstable_by_key(|c| (std::cmp::Reverse(c.votes), c.at));
            cands.truncate(MAX_CANDIDATES);
        }
        for c in cands.iter_mut() {
            c.mismatches = read.mismatches(rf, c.at);
        }
        cands.sort_unstable_by_key(Candidate::rank);
    }

    /// Whether the two mates have placements that face each other, each with at most
    /// `max` mismatches.
    fn paired(&self, (a, b): (usize, usize), max: u32) -> bool {
        let good = |j: usize| self.cands[j].iter().take_while(|c| c.mismatches <= max);
        good(a).any(|x| {
            good(b).any(|y| {
                template_length(x.at, self.packed[a].len, y.at, self.packed[b].len).is_some()
            })
        })
    }

    /// Best placement of `read` within one template of its mate at `mate`, found
    /// with short k-mers the index does not hold.
    fn beside(
        &mut self,
        rf: &Reference,
        mate: Placement,
        mate_len: usize,
        j: usize,
        read: &[u8],
    ) -> Option<Candidate> {
        const MASK: u32 = (1 << (2 * RESCUE_K)) - 1;
        const SLOTS: usize = 512;
        let len = read.len();
        if !RESCUE_LENGTHS.contains(&len) {
            return None;
        }
        let rc = !mate.rc;
        let (lo, hi) = if rc {
            (
                mate.pos as usize,
                mate.pos as usize + MAX_TEMPLATE as usize - 1,
            )
        } else {
            let e = mate.pos as usize + mate_len;
            (e.saturating_sub(MAX_TEMPLATE as usize - 1), e)
        };
        let hi = hi.min(rf.len());
        if hi < lo + len {
            return None;
        }
        // Every third k-mer of the read, on the strand facing the mate.
        let slot = |x: u32| (x.wrapping_mul(0x9E37_79B1) >> 23) as usize;
        // The k-mer, and in the low byte 1 + a third of its start, or 0 if none.
        let mut table = [0u32; SLOTS];
        let (mut x, mut run) = (0u32, 0usize);
        for i in 0..len {
            let b = if rc {
                complement_any(read[len - 1 - i])
            } else {
                read[i]
            };
            let c = code_strict(b);
            run = if c > 3 { 0 } else { run + 1 };
            x = (x << 2 | u32::from(c & 3)) & MASK;
            if run >= RESCUE_K && (i + 1 - RESCUE_K).is_multiple_of(3) {
                table[slot(x)] = x << 8 | ((i + 1 - RESCUE_K) / 3 + 1) as u32;
            }
        }
        let mut votes = [0u8; MAX_TEMPLATE as usize];
        let last = hi - lo - len;
        x = 0;
        for i in (0..hi - lo).step_by(WORD) {
            let mut w = rf.seq.word(lo + i);
            for i in i..(i + WORD).min(hi - lo) {
                x = (x << 2 | (w & 3) as u32) & MASK;
                w >>= 2;
                // Below 256 if the k-mers are the same, and 0 if the slot is empty.
                let t = table[slot(x)] ^ x << 8;
                if t.wrapping_sub(1) < 255 && i + 1 >= RESCUE_K {
                    let at = (i + 1 - RESCUE_K).checked_sub((t as usize - 1) * 3);
                    if let Some(d) = at.filter(|&d| d <= last) {
                        votes[d] = votes[d].saturating_add(1);
                    }
                }
            }
        }
        let mut best: Option<Candidate> = None;
        for _ in 0..3 {
            // The first of the most voted.
            let votes = &mut votes[..=last];
            let n = votes.iter().fold(0, |m, &n| m.max(n));
            if n < 2 {
                break;
            }
            let d = votes.iter().position(|&v| v == n)?;
            votes[d] = 0;
            let at = Placement {
                pos: (lo + d) as u32,
                rc,
            };
            let mismatches = self.packed[j].mismatches(rf, at);
            if best.is_none_or(|b| mismatches < b.mismatches) {
                best = Some(Candidate {
                    at,
                    votes: 1,
                    mismatches,
                });
            }
        }
        best
    }

    /// Best way to cover read `j` with two of its candidates.
    fn split(
        &mut self,
        rf: &Reference,
        j: usize,
        mate: Option<(Placement, usize)>,
    ) -> Option<Alignment> {
        let read = &self.packed[j];
        let (len, cands) = (read.len, &self.cands[j]);
        let k = cands.len().min(MAX_SPLIT);
        if k < 2 || len < 2 {
            return None;
        }
        self.before.clear();
        self.before.resize(k * (len + 1), 0);
        for (before, cand) in self.before.chunks_exact_mut(len + 1).zip(cands) {
            for w in 0..read.bases[0].len() {
                let mut d = read.differ(rf, cand.at, w);
                while d != 0 {
                    let i = w * WORD + d.trailing_zeros() as usize / 2;
                    let i = if cand.at.rc { len - 1 - i } else { i };
                    before[i + 1] = 1;
                    d &= d - 1;
                }
            }
            let mut n = 0;
            for b in before {
                n += *b;
                *b = n;
            }
        }
        let before = |c: usize| &self.before[c * (len + 1)..][..=len];
        let mut best: Option<Alignment> = None;
        let mut best_cost = u32::MAX;
        for m in 0..k {
            let main = cands[m].at;
            let near = mate.is_some_and(|(p, l)| template_length(p, l, main, len).is_some());
            for f in (0..k).filter(|&f| f != m) {
                let first = cands[f].at;
                let close = first.rc == main.rc && first.pos.abs_diff(main.pos) < 64;
                let places =
                    if near { NEAR } else { FREE } + if close { SPLIT_NEAR } else { FREE } + SPLIT;
                if places >= best_cost {
                    continue;
                }
                // The fewest mismatches of any split, then the first with as few.
                let (first_n, main_n) = (&before(f)[1..len], &before(m)[1..len]);
                let least = first_n
                    .iter()
                    .zip(main_n)
                    .fold(i16::MAX, |n, (a, b)| n.min(a - b));
                let n = (before(m)[len] + least) as u32;
                let cost = places + n * MISMATCH;
                if cost < best_cost {
                    let at = first_n
                        .iter()
                        .zip(main_n)
                        .position(|(a, b)| a - b == least)?
                        + 1;
                    best_cost = cost;
                    best = Some(Alignment::split(first, at, main, cost));
                }
            }
        }
        best
    }

    /// Map one spot.
    /// Reads whose bit is set in `tags` are not looked for, and are no one's mate.
    fn spot(
        &mut self,
        rf: &Reference,
        ix: &Index,
        reads: &[&[u8]],
        tags: u8,
        out: &mut [Alignment],
    ) {
        let is_tag = |j: usize| tags >> j & 1 != 0;
        let mut lens = [0; MAX_GROUP];
        for (j, r) in reads.iter().enumerate() {
            lens[j] = r.len();
            self.seeds[j].clear();
            self.cands[j].clear();
            if (K..=MAX_PLACED).contains(&r.len()) && !is_tag(j) {
                sampled_kmers(r, ix.sample_bits(), |i, h, rev| {
                    self.seeds[j].push((i, h, rev));
                });
                for s in self.seeds[j].iter().take(QUICK_SEEDS) {
                    ix.prefetch(s.1);
                }
                self.packed[j].set(r);
            }
        }
        let pair = mates(&lens[..reads.len()]).filter(|&(a, b)| !is_tag(a) && !is_tag(b));
        for j in 0..reads.len() {
            self.find(rf, ix, j, QUICK_SEEDS);
        }
        for j in 0..reads.len() {
            // A read that placed well alone, or as part of a pair, needs no more.
            let done = match pair.filter(|p| p.0 == j || p.1 == j) {
                Some(p) => self.paired(p, QUICK_MISMATCHES),
                None => self.cands[j]
                    .first()
                    .is_some_and(|c| c.mismatches <= QUICK_MISMATCHES),
            };
            if !done && self.seeds[j].len() > QUICK_SEEDS {
                self.find(rf, ix, j, usize::MAX);
            }
        }
        if let Some((a, b)) = pair.filter(|&p| !self.paired(p, PAIR_MISMATCHES)) {
            for (j, m) in [(a, b), (b, a)] {
                let mut anchors = [None; 2];
                for (slot, c) in anchors.iter_mut().zip(&self.cands[m]) {
                    *slot = (c.mismatches <= ANCHOR_MISMATCHES).then_some(c.at);
                }
                for anchor in anchors.into_iter().flatten() {
                    if let Some(c) = self.beside(rf, anchor, lens[m], j, reads[j])
                        && !self.cands[j].iter().any(|x| x.at == c.at)
                    {
                        self.cands[j].push(c);
                        self.cands[j].sort_unstable_by_key(Candidate::rank);
                    }
                }
            }
        }

        for (j, o) in out.iter_mut().enumerate() {
            *o = self.cands[j].first().map_or(Alignment::LITERAL, |c| {
                Alignment::whole(c.at, FREE + c.cost())
            });
        }
        if let Some((a, b)) = pair {
            // Choose the two placements together, so that a slightly worse one near
            // the mate beats a better one elsewhere.
            let mut best: Option<(u32, Candidate, Candidate, bool)> = None;
            for x in self.cands[a].iter().take(MAX_JOINT) {
                for y in self.cands[b].iter().take(MAX_JOINT) {
                    let near = template_length(x.at, lens[a], y.at, lens[b]).is_some();
                    let cost = x.cost() + y.cost() + FREE + if near { NEAR } else { FREE };
                    if best.is_none_or(|b| cost < b.0) {
                        best = Some((cost, *x, *y, near));
                    }
                }
            }
            if let Some((_, x, y, near)) = best {
                out[a] = Alignment::whole(x.at, FREE + x.cost());
                out[b] = Alignment::whole(y.at, if near { NEAR } else { FREE } + y.cost());
            }
        }
        for j in 0..reads.len() {
            let cost = u32::from(out[j].cost);
            if self.cands[j].len() < 2 || cost <= FREE + SPLIT_MISMATCHES * MISMATCH {
                continue;
            }
            let mate = pair
                .filter(|p| p.1 == j)
                .and_then(|(a, _)| Some((out[a].main()?, lens[a])));
            if let Some(s) = self.split(rf, j, mate)
                && u32::from(s.cost) + SPLIT_MARGIN < cost
            {
                out[j] = s;
            }
        }
        for a in out {
            if u32::from(a.cost) > LITERAL {
                *a = Alignment::LITERAL;
            }
        }
    }
}

/// How each read of a batch is best described against `rf`. `ix` must index `rf`.
///
/// # Errors
/// If the batch is too large for the memory available.
pub fn map_reads(rf: &Reference, ix: &Index, reads: &Reads) -> Result<Vec<Alignment>> {
    let mut out = Vec::new();
    out.try_reserve_exact(reads.len())
        .map_err(|_| Error::Input("too many reads in one batch"))?;
    out.resize(reads.len(), Alignment::LITERAL);
    // An empty reference, as the first chunk meets, holds nothing to look for.
    if rf.end() > crate::PAD {
        remap(rf, ix, reads, &mut out, |_, _| true);
    }
    Ok(out)
}

/// Place two reads of one short insert alike.
fn mirror(rf: &Reference, reads: &Reads, spot: usize, out: &mut [Alignment]) {
    if reads.tails.is_none() {
        return;
    }
    let g = reads.group();
    let mut lens = [0; MAX_GROUP];
    for (j, l) in lens[..g].iter_mut().enumerate() {
        *l = reads.whole(spot * g + j).len();
    }
    let Some((a, b)) = mates(&lens[..g]) else {
        return;
    };
    let Some(len) = reads.same_cut(spot * g + a, spot * g + b) else {
        return;
    };
    if out[a].placements() + out[b].placements() == 0 {
        return;
    }
    let (x, y) = (reads.read(spot * g + a), reads.read(spot * g + b));
    let mut expected = Vec::new();
    let mut misses = |at: Alignment, s: &[u8]| {
        expected.clear();
        for (from, to, p) in at.parts(len) {
            predict(rf, p, len, (from, to), &mut expected);
        }
        s.iter().zip(&expected).filter(|(a, b)| a != b && **a != b'N').count() as u32
    };
    // Of the ways to place both, the cheapest: each one's own, or both by either.
    let mut best: Option<(u32, Alignment, u32, u32)> = None;
    for (at, own) in [(out[a], true), (out[b], false)] {
        if at.placements() == 0 {
            continue;
        }
        let at = if own { at } else { at.mirrored(len) };
        let (m, n) = (misses(at, x), misses(at.mirrored(len), y));
        let places = if at.placements() == 2 { 2 * FREE + SPLIT } else { FREE };
        let cost = places + (m + n) * MISMATCH;
        if best.is_none_or(|b| cost < b.0) {
            best = Some((cost, at, m, n));
        }
    }
    let Some((cost, at, m, n)) = best else {
        return;
    };
    // A mate that is too poor for this is better off on its own.
    let now = u32::from(out[a].cost).min(2 * len as u32) + u32::from(out[b].cost).min(2 * len as u32);
    if cost > now + 2 * MISMATCH {
        return;
    }
    let first = if at.placements() == 2 { 2 * FREE + SPLIT } else { FREE };
    let set = |at: Alignment, cost: u32| match at.first() {
        Some((k, f)) => Alignment::split(f, k, at.main().unwrap_or_default(), cost),
        None => Alignment::whole(at.main().unwrap_or_default(), cost),
    };
    out[a] = set(at, first + m * MISMATCH);
    out[b] = set(at.mirrored(len), NEAR + n * MISMATCH);
}

/// Map again the spots for which `redo(spot, alignments)` holds.
pub(crate) fn remap(
    rf: &Reference,
    ix: &Index,
    reads: &Reads,
    alignments: &mut [Alignment],
    redo: impl Fn(usize, &[Alignment]) -> bool + Sync,
) {
    let g = reads.group();
    alignments
        .par_chunks_mut(g)
        .enumerate()
        .with_min_len(1024)
        .for_each_init(Mapper::default, |m, (i, out)| {
            if redo(i, out) {
                let mut spot = [&[][..]; MAX_GROUP];
                for (j, r) in spot[..g].iter_mut().enumerate() {
                    *r = reads.read(i * g + j);
                }
                m.spot(rf, ix, &spot[..g], reads.tags(), out);
                mirror(rf, reads, i, out);
            }
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::complement;
    use crate::reference::PAD;
    use crate::testutil::{mutate, random_bases};
    use fqxv_dna::revcomp;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn packs_both_strands(
            read in proptest::collection::vec(proptest::sample::select(&b"ACGTACGTN"[..]), 0..200),
        ) {
            let mut p = Packed::default();
            p.set(&random_bases(150, 1)); // leftovers of a read before
            p.set(&read);
            for (strand, s) in [read.clone(), revcomp(&read)].iter().enumerate() {
                let (mut bases, mut known) = (vec![0; s.len().div_ceil(WORD)], vec![0; s.len().div_ceil(WORD)]);
                for (i, &b) in s.iter().enumerate().filter(|(_, b)| **b != b'N') {
                    bases[i / WORD] |= u64::from(code_strict(b)) << (2 * (i % WORD));
                    known[i / WORD] |= 1 << (2 * (i % WORD));
                }
                prop_assert_eq!(&p.bases[strand], &bases);
                prop_assert_eq!(&p.known[strand], &known);
            }
        }
    }

    fn map(g: &[u8], reads: &[Vec<u8>], group: usize) -> Vec<Alignment> {
        let rf = Reference::from_bases(g).unwrap();
        let ix = Index::build(&rf, 2);
        let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
        map_reads(&rf, &ix, &Reads::new(reads.concat(), &lens, group).unwrap()).unwrap()
    }

    fn at(i: usize, rc: bool) -> Option<Placement> {
        Some(Placement {
            pos: (PAD + i) as u32,
            rc,
        })
    }

    #[test]
    fn places_pairs_on_both_strands() {
        let g = random_bases(100_000, 1);
        let mut reads = Vec::new();
        for i in 0..200 {
            let p = 400 * i;
            reads.push(mutate(&g[p..p + 150], 2, i as u64));
            reads.push(mutate(&revcomp(&g[p + 200..p + 350]), 2, i as u64 + 999));
        }
        let al = map(&g, &reads, 2);
        for i in 0..200 {
            assert_eq!(al[2 * i].main(), at(400 * i, false), "spot {i}");
            assert_eq!(al[2 * i + 1].main(), at(400 * i + 200, true), "spot {i}");
            assert_eq!(u32::from(al[2 * i + 1].cost), NEAR + 2 * MISMATCH);
        }
    }

    #[test]
    fn finds_a_poor_mate_beside_a_good_one() {
        let g = random_bases(50_000, 2);
        // A mismatch every 20 bases leaves no 24-mer intact.
        let mut poor = revcomp(&g[20_300..20_450]);
        for i in (10..150).step_by(20) {
            poor[i] = complement(poor[i]);
        }
        let al = map(&g, &[g[20_000..20_150].to_vec(), poor.clone()], 2);
        assert_eq!(al[1].main(), at(20_300, true));
        assert_eq!(map(&g, &[poor], 1)[0].main(), None);
    }

    #[test]
    fn splits_a_read_across_a_junction() {
        let g = random_bases(80_000, 3);
        let read = [&g[1000..1070], &g[60_000..60_080]].concat();
        let al = map(&g, &[read], 1)[0];
        let (b, first) = al.first().unwrap();
        assert_eq!(Some(first), at(1000, false));
        assert_eq!(al.main(), at(60_000 - 70, false));
        // The bases at the junction may match either side.
        assert!(b.abs_diff(70) < 6, "{b}");
    }

    #[test]
    fn unknown_short_and_long_reads_are_literals() {
        let g = random_bases(20_000, 4);
        let reads = [
            random_bases(150, 99),
            g[100..120].to_vec(),
            g[100..100 + MAX_PLACED + 1].to_vec(),
            Vec::new(),
        ];
        assert!(map(&g, &reads, 1).iter().all(|a| a.main().is_none()));
        assert!(map(&g, &reads, 4).iter().all(|a| a.main().is_none()));
        let longest = g[100..100 + MAX_PLACED].to_vec();
        assert_eq!(map(&g, &[longest], 1)[0].main(), at(100, false));
    }
}
