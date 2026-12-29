//! Assembling reads into contigs.
//!
//! Reads that share a sampled k-mer are compared, and good overlaps are joined
//! longest first, each read end taking one neighbour. That lays the reads out along
//! contigs, whose bases are then a majority vote. The contigs go through the same
//! steps again, a few times over.
//!
//! Everything is ordered by content and by read number, never by arrival, so the
//! result does not depend on thread count.

use std::sync::atomic::{AtomicU32, AtomicU64, Ordering::Relaxed};

use fqxv_dna::{NON_ACGT, SYM2BASE};
use rayon::prelude::*;

use crate::align::complement;
use crate::kmer::{K, sampled_kmers};

/// Shortest overlap accepted.
const MIN_OVERLAP: i64 = 32;
/// Attempts to place a read before it becomes a contig of its own.
const PLACE_ROUNDS: usize = 3;
/// Rounds of assembly, the first over reads and the rest over contigs.
const ROUNDS: usize = 5;
/// K-mer records sorted at once, which bounds memory.
const RECORDS_AT_ONCE: usize = 1 << 26;
/// Overlaps checked side by side before those left are taken up in turn. Fewer means
/// that more of them are found to be hopeless while that is still cheap.
const EDGES_AT_ONCE: usize = 1 << 17;
/// Sets of reads whose contigs are built by one task.
const SETS_AT_ONCE: usize = 256;
/// Offsets within a contig stay below this, so that sums of two fit an `i32`.
const MAX_OFFSET: i64 = 1 << 30;

/// The contig a read went to, and whether it is reversed there. `None` for a read
/// whose contig was not kept.
pub(crate) type Member = Option<(u32, bool)>;

/// [`Member`]s that threads can fill in side by side.
struct Members(Vec<AtomicU64>);

impl Members {
    const NONE: u64 = u64::MAX;

    fn new(n: usize) -> Self {
        Members(
            (0..n)
                .into_par_iter()
                .map(|_| AtomicU64::new(Self::NONE))
                .collect(),
        )
    }

    fn set(&self, x: u32, contig: u32, rc: bool) {
        let m = u64::from(contig) << 1 | u64::from(rc);
        self.0[x as usize].store(m, Relaxed);
    }

    fn finish(self) -> Vec<Member> {
        self.0
            .into_par_iter()
            .map(|m| match m.into_inner() {
                Self::NONE => None,
                m => Some(((m >> 1) as u32, m & 1 == 1)),
            })
            .collect()
    }
}

/// Contigs, and where each input sequence went.
pub(crate) struct Layout {
    pub(crate) contigs: Vec<Vec<u8>>,
    pub(crate) members: Vec<Member>,
}

/// A change of coordinates between two sequences: `x` becomes `at + x`, or `at - x`
/// if they are on opposite strands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Shift {
    rc: bool,
    at: i64,
}

impl Shift {
    const NONE: Self = Shift { rc: false, at: 0 };

    fn sign(self) -> i64 {
        if self.rc { -1 } else { 1 }
    }

    fn inverse(self) -> Self {
        Shift {
            rc: self.rc,
            at: -self.sign() * self.at,
        }
    }

    /// First `inner`, then `self`.
    fn after(self, inner: Self) -> Self {
        Shift {
            rc: self.rc != inner.rc,
            at: self.at + self.sign() * inner.at,
        }
    }

    /// Where a sequence of `len` bases lands: its first and last position, plus one.
    fn span(self, len: i64) -> (i64, i64) {
        if self.rc {
            (self.at - len + 1, self.at + 1)
        } else {
            (self.at, self.at + len)
        }
    }
}

/// An overlap between sequences `a` and `b`, with `b`'s coordinates in terms of
/// `a`'s. Packed so that sorting puts the best first: from the top, 31 bits of how
/// far the score is below the most possible, then `a`, `b`, strand and offset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Edge(u128);

impl Edge {
    const TOP: u32 = (1 << 31) - 1;

    fn new(score: i64, a: u32, b: u32, s: Shift) -> Self {
        let below = Self::TOP - score.clamp(0, i64::from(Self::TOP)) as u32;
        // Flipping the sign bit makes the offset sort as a signed number.
        let at = (s.at as i32 as u32) ^ (1 << 31);
        Edge(
            u128::from(below) << 97
                | u128::from(a) << 65
                | u128::from(b) << 33
                | u128::from(s.rc) << 32
                | u128::from(at),
        )
    }

    fn unpack(self) -> (u32, u32, Shift) {
        let s = Shift {
            rc: self.0 >> 32 & 1 == 1,
            at: i64::from((self.0 as u32 ^ (1 << 31)) as i32),
        };
        ((self.0 >> 65) as u32, (self.0 >> 33) as u32, s)
    }
}

/// One sampled k-mer of one sequence. Sorting groups equal k-mers, and orders each
/// group by how much sequence precedes the k-mer, so that neighbours in the order
/// tend to overlap well.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Record {
    /// Forty hash bits, then 24 bits falling as the sequence before the k-mer grows.
    key: u64,
    /// Sequence number, then the k-mer's start, then whether it is reversed.
    at: u64,
}

impl Record {
    fn new(h: u64, id: u64, len: usize, start: usize, rev: bool) -> Self {
        let before = if rev { len - K - start } else { start };
        Record {
            key: h >> 24 << 24 | (0xFF_FFFF - (before as u64).min(0xFF_FFFF)),
            at: id << 32 | (start as u64) << 1 | u64::from(rev),
        }
    }

    fn same_kmer(&self, o: &Self) -> bool {
        self.key >> 24 == o.key >> 24
    }

    /// The sequence, and its coordinates in terms of the canonical k-mer's.
    fn place(&self) -> (u32, Shift) {
        let start = ((self.at & 0xFFFF_FFFF) >> 1) as i64;
        let s = if self.at & 1 == 1 {
            Shift {
                rc: true,
                at: start + K as i64 - 1,
            }
        } else {
            Shift {
                rc: false,
                at: -start,
            }
        };
        ((self.at >> 32) as u32, s)
    }
}

/// The overlap of `a` and `b` implied by `s`, if it is long and clean enough.
fn overlap(a: &[u8], b: &[u8], s: Shift) -> Option<i64> {
    let (la, lb) = (a.len() as i64, b.len() as i64);
    let (from, to) = s.span(lb);
    let (from, to) = (from.max(0), to.min(la));
    let n = to - from;
    if n < MIN_OVERLAP || s.at.abs() >= MAX_OFFSET {
        return None;
    }
    let most = 2 + n / 32;
    let x = &a[from as usize..to as usize];
    let mut mismatches = 0;
    // Stop early on a chance k-mer match, but not so often as to slow the rest.
    if s.rc {
        let y = &b[(s.at + 1 - to) as usize..(s.at + 1 - from) as usize];
        for (x, y) in x.chunks(64).zip(y.rchunks(64)) {
            mismatches += i64::from(differ_rc(x, y));
            if mismatches > most {
                return None;
            }
        }
    } else {
        let y = &b[(from - s.at) as usize..(to - s.at) as usize];
        for (x, y) in x.chunks(64).zip(y.chunks(64)) {
            mismatches += i64::from(differ(x, y));
            if mismatches > most {
                return None;
            }
        }
    }
    Some(n - 8 * mismatches)
}

/// [`complement`], passing N through.
#[inline]
pub(crate) fn complement_any(b: u8) -> u8 {
    b ^ if b == b'N' { 0 } else { complement(b) ^ b }
}

/// How many bytes of `x` and `y`, of one length up to 64, differ. The full length is
/// an array and the count a byte, so that it compiles to a few vector instructions.
#[inline]
fn differ(x: &[u8], y: &[u8]) -> u8 {
    let count = |x: &[u8], y: &[u8]| x.iter().zip(y).fold(0, |n, (x, y)| n + u8::from(x != y));
    match (<&[u8; 64]>::try_from(x), <&[u8; 64]>::try_from(y)) {
        (Ok(x), Ok(y)) => count(x, y),
        _ => count(x, y),
    }
}

/// [`differ`], with `y` read backwards and complemented.
#[inline]
fn differ_rc(x: &[u8], y: &[u8]) -> u8 {
    let mut rc = [0u8; 64];
    let rc = &mut rc[..x.len()];
    if let (Ok(rc), Ok(y)) = (
        <&mut [u8; 64]>::try_from(&mut *rc),
        <&[u8; 64]>::try_from(y),
    ) {
        for i in 0..64 {
            rc[i] = complement_any(y[63 - i]);
        }
    } else {
        for (r, &b) in rc.iter_mut().zip(y.iter().rev()) {
            *r = complement_any(b);
        }
    }
    differ(x, rc)
}

/// Overlaps between sequences that share a sampled k-mer, best first.
fn overlaps(seqs: &[&[u8]], ids: &[u32], sample_bits: u32) -> Vec<Edge> {
    let get = |id: u32| seqs[ids[id as usize] as usize];
    let kmers: usize = ids
        .par_iter()
        .map(|&x| seqs[x as usize].len().saturating_sub(K - 1))
        .sum();
    // Sort the k-mers in passes by hash, each of a bounded size.
    let passes = ((kmers >> sample_bits).div_ceil(RECORDS_AT_ONCE)).max(1) as u64;
    let mut edges: Vec<Edge> = Vec::new();
    for pass in 0..passes {
        let mut records: Vec<Record> = ids
            .par_iter()
            .enumerate()
            .with_min_len(4096)
            .fold(Vec::new, |mut v, (id, &x)| {
                let s = seqs[x as usize];
                sampled_kmers(s, sample_bits, |i, h, rev| {
                    if ((h >> 32) * passes) >> 32 == pass {
                        v.push(Record::new(h, id as u64, s.len(), i, rev));
                    }
                });
                v
            })
            .flatten_iter()
            .collect();
        records.par_sort_unstable();
        // The sequences are read in random order: fetch each step of the way to one
        // some records early.
        let fetch = |i: usize| {
            let id = |i: usize| records.get(i).map(|r| r.place().0 as usize);
            if let Some(id) = id(i + 32) {
                fqxv_range::prefetch(&raw const ids[id]);
            }
            if let Some(id) = id(i + 20) {
                fqxv_range::prefetch(&raw const seqs[ids[id] as usize]);
            }
            if let Some(id) = id(i + 10) {
                let s = seqs[ids[id] as usize].as_ptr();
                for line in 0..3 {
                    fqxv_range::prefetch(s.wrapping_add(64 * line));
                }
            }
        };
        let mut found: Vec<Edge> = (1..records.len())
            .into_par_iter()
            .with_min_len(4096)
            .filter_map(|i| {
                fetch(i);
                let w = &records[i - 1..=i];
                let ((a, sa), (b, sb)) = (w[0].place(), w[1].place());
                if !w[0].same_kmer(&w[1]) || a == b {
                    return None;
                }
                let s = sa.inverse().after(sb);
                Some(Edge::new(overlap(get(a), get(b), s)?, a, b, s))
            })
            .collect();
        drop(records);
        found.par_sort_unstable();
        found.dedup();
        edges.reserve_exact(found.len());
        edges.append(&mut found);
    }
    if passes > 1 {
        edges.par_sort_unstable();
        edges.dedup();
    }
    edges
}

/// Sets of sequences laid out relative to each other: a union-find where each link
/// carries the change of coordinates.
struct Layouts {
    parent: Vec<u32>,
    /// Offset within the parent, and strand in the low bit.
    shift: Vec<i32>,
    size: Vec<u32>,
    path: Vec<u32>,
}

impl Layouts {
    fn new(n: usize) -> Self {
        Layouts {
            parent: (0..n as u32).collect(),
            shift: vec![0; n],
            size: vec![1; n],
            path: Vec::new(),
        }
    }

    fn link(&mut self, child: u32, parent: u32, s: Shift) {
        self.parent[child as usize] = parent;
        self.shift[child as usize] = (s.at as i32) << 1 | i32::from(s.rc);
    }

    fn shift_of(&self, x: u32) -> Shift {
        let s = self.shift[x as usize];
        Shift {
            rc: s & 1 == 1,
            at: i64::from(s >> 1),
        }
    }

    /// The set `x` is in, and `x`'s coordinates in terms of its root's.
    fn find(&mut self, x: u32) -> (u32, Shift) {
        let mut root = x;
        let mut path = std::mem::take(&mut self.path);
        while self.parent[root as usize] != root {
            path.push(root);
            root = self.parent[root as usize];
        }
        // Point everything on the way straight at the root.
        let mut s = Shift::NONE;
        for y in path.drain(..).rev() {
            s = s.after(self.shift_of(y));
            self.link(y, root, s);
        }
        self.path = path;
        (root, s)
    }

    /// [`find`](Self::find) without shortening the way for the next search.
    fn locate(&self, mut x: u32) -> (u32, Shift) {
        let mut s = Shift::NONE;
        while self.parent[x as usize] != x {
            s = self.shift_of(x).after(s);
            x = self.parent[x as usize];
        }
        (x, s)
    }

    /// Join the sets of `a` and `b` given the overlap `s` between them. False if
    /// they already are one set, or it would grow too long to index.
    fn join(&mut self, a: u32, b: u32, s: Shift) -> bool {
        let ((ra, sa), (rb, sb)) = (self.find(a), self.find(b));
        if ra == rb {
            return false;
        }
        let m = sa.after(s).after(sb.inverse());
        // Half of the usual limit, because the strand takes a bit.
        if m.at.abs() >= MAX_OFFSET / 2 {
            return false;
        }
        let (child, parent, m) = if self.size[ra as usize] >= self.size[rb as usize] {
            (rb, ra, m)
        } else {
            (ra, rb, m.inverse())
        };
        self.link(child, parent, m);
        self.size[parent as usize] += self.size[child as usize];
        true
    }
}

/// Which ends of two overlapping sequences the overlap uses up, as `[left, right]`
/// for each. A contained sequence uses both of its own and none of the other's.
fn ends_used(la: i64, lb: i64, s: Shift) -> ([bool; 2], [bool; 2]) {
    let (from, to) = s.span(lb);
    if from >= 0 && to <= la {
        ([false; 2], [true; 2])
    } else if from <= 0 && to >= la {
        ([true; 2], [false; 2])
    } else if from > 0 {
        ([false, true], [!s.rc, s.rc])
    } else {
        ([true, false], [s.rc, !s.rc])
    }
}

/// A sequence placed on a contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Placed {
    set: u32,
    start: i32,
    id: u32,
    rc: bool,
}

/// Lay out the sequences `ids`: every one, with sequences of a set together and in
/// order.
fn lay_out(seqs: &[&[u8]], ids: &[u32], sample_bits: u32) -> Vec<Placed> {
    let len = |id: u32| seqs[ids[id as usize] as usize].len() as i64;
    let edges = overlaps(seqs, ids, sample_bits);
    let mut sets = Layouts::new(ids.len());
    let mut used = vec![[false; 2]; ids.len()];
    let clash = |used: [bool; 2], want: [bool; 2]| (used[0] && want[0]) || (used[1] && want[1]);
    for edges in edges.chunks(EDGES_AT_ONCE) {
        // Most overlaps come too late: an end they need is taken, or their sequences are
        // in one set already. Neither is ever undone, so those can be dropped ahead of
        // their turn, by many threads. What is left goes strictly in order.
        let left: Vec<_> = edges
            .par_iter()
            .with_min_len(1024)
            .filter_map(|e| {
                let (a, b, s) = e.unpack();
                let (ea, eb) = ends_used(len(a), len(b), s);
                let late = clash(used[a as usize], ea)
                    || clash(used[b as usize], eb)
                    || sets.locate(a).0 == sets.locate(b).0;
                (!late).then_some((a, b, s, ea, eb))
            })
            .collect();
        for (a, b, s, ea, eb) in left {
            if clash(used[a as usize], ea) || clash(used[b as usize], eb) || !sets.join(a, b, s) {
                continue;
            }
            for (x, e) in [(a, ea), (b, eb)] {
                used[x as usize][0] |= e[0];
                used[x as usize][1] |= e[1];
            }
        }
    }
    drop((edges, used));
    let mut placed: Vec<Placed> = (0..ids.len() as u32)
        .into_par_iter()
        .with_min_len(4096)
        .map(|id| {
            let (set, s) = sets.locate(id);
            Placed {
                set,
                start: s.span(len(id)).0 as i32,
                id,
                rc: s.rc,
            }
        })
        .collect();
    drop(sets);
    placed.par_sort_unstable();
    placed
}

/// Votes for each base of a contig being built.
type Votes = Vec<[u16; 4]>;

/// The contigs of some sets.
#[derive(Default)]
struct Consensus {
    contigs: Vec<Vec<u8>>,
    /// Sequence, contig among these, and strand.
    members: Vec<(u32, u32, bool)>,
    /// Sequences that disagree with the rest where they were placed.
    rejected: Vec<u32>,
}

impl Consensus {
    /// End the contig `votes` describes. Ties go to the lower base.
    fn finish(&mut self, votes: &mut Votes) {
        if votes.is_empty() {
            return;
        }
        let base = |v: &[u16; 4]| {
            let best = (1..4).fold(0, |k, j| if v[j] > v[k] { j } else { k });
            SYM2BASE[best]
        };
        self.contigs.push(votes.iter().map(base).collect());
        votes.clear();
    }

    /// Vote on the bases of a set laid out in order, and add its contigs.
    fn add(&mut self, seqs: &[&[u8]], ids: &[u32], weights: &[u16], set: &[Placed]) {
        let out = self;
        let mut votes: Votes = Vec::new();
        let mut codes: Vec<u8> = Vec::new();
        let mut base = set[0].start;
        // The two-bit trick of `complement`, for A/C/G/T/N. Vectorizes, unlike a table.
        let code = |b: u8, flip: u8| {
            if b == b'N' {
                NON_ACGT
            } else {
                (b >> 1 ^ b >> 2) & 3 ^ flip
            }
        };
        for (i, p) in set.iter().enumerate() {
            if let Some(p) = set.get(i + 8) {
                fqxv_range::prefetch(&raw const seqs[ids[p.id as usize] as usize]);
            }
            if let Some(p) = set.get(i + 4) {
                let s = seqs[ids[p.id as usize] as usize].as_ptr();
                for line in 0..3 {
                    fqxv_range::prefetch(s.wrapping_add(64 * line));
                }
            }
            let x = ids[p.id as usize];
            let s = seqs[x as usize];
            codes.clear();
            if p.rc {
                codes.extend(s.iter().rev().map(|&b| code(b, 3)));
            } else {
                codes.extend(s.iter().map(|&b| code(b, 0)));
            }
            let mut at = (p.start - base) as usize;
            if at >= votes.len() {
                out.finish(&mut votes);
                base = p.start;
                at = 0;
            }
            let shared = (votes.len() - at).min(codes.len());
            let outvoted = votes[at..at + shared]
                .iter()
                .zip(&codes)
                .map(|(v, &c)| {
                    let most = v[0].max(v[1]).max(v[2].max(v[3]));
                    usize::from((c != NON_ACGT) & (v[usize::from(c & 3)] < most))
                })
                .sum::<usize>();
            if outvoted > 3 + shared / 24 {
                out.rejected.push(x);
                continue;
            }
            if at + codes.len() > votes.len() {
                votes.resize(at + codes.len(), [0; 4]);
            }
            let w = weights.get(x as usize).copied().unwrap_or(1);
            for (v, &c) in votes[at..].iter_mut().zip(&codes) {
                let v = &mut v[usize::from(c & 3)];
                *v = v.saturating_add(if c == NON_ACGT { 0 } else { w });
            }
            out.members.push((x, out.contigs.len() as u32, p.rc));
        }
        out.finish(&mut votes);
    }
}

/// One round: lay out, vote, and try again with the sequences set aside. `weights`
/// are votes per sequence, one each if absent.
fn round(seqs: &[&[u8]], weights: &[u16], sample_bits: u32) -> Layout {
    let mut contigs: Vec<Vec<u8>> = Vec::new();
    let members = Members::new(seqs.len());
    let mut ids: Vec<u32> = (0..seqs.len() as u32).collect();
    for _ in 0..PLACE_ROUNDS {
        if ids.is_empty() {
            break;
        }
        let placed = lay_out(seqs, &ids, sample_bits);
        let sets: Vec<&[Placed]> = placed.par_chunk_by(|a, b| a.set == b.set).collect();
        let mut built: Vec<Consensus> = sets
            .par_chunks(SETS_AT_ONCE)
            .map(|sets| {
                let mut out = Consensus::default();
                for set in sets {
                    out.add(seqs, &ids, weights, set);
                }
                out
            })
            .collect();
        drop(sets);
        // Contigs are numbered through, in the order of the sets.
        let mut firsts = Vec::with_capacity(built.len());
        let mut rejected = Vec::new();
        for c in &mut built {
            firsts.push(contigs.len() as u32);
            contigs.append(&mut c.contigs);
            rejected.append(&mut c.rejected);
        }
        built.into_par_iter().zip(firsts).for_each(|(c, first)| {
            for (x, k, rc) in c.members {
                members.set(x, first + k, rc);
            }
        });
        ids = rejected;
    }
    for x in ids {
        members.set(x, contigs.len() as u32, false);
        let s = seqs[x as usize];
        contigs.push(
            s.iter()
                .map(|&b| if b == b'N' { b'A' } else { b })
                .collect(),
        );
    }
    let members = members.finish();
    Layout { contigs, members }
}

/// Assemble `seqs`, which hold uppercase A/C/G/T/N. Every one ends up in a contig,
/// though a base of it may have been outvoted.
pub(crate) fn assemble(seqs: &[&[u8]], sample_bits: u32) -> Layout {
    join_contigs(round(seqs, &[], sample_bits), sample_bits)
}

/// [`assemble`] the sequences `seqs` and those in `more`, which end at `ends`. They are
/// dropped once they are not needed, before the memory for later rounds is.
pub(crate) fn assemble_owned(
    seqs: Vec<Vec<u8>>,
    more: Vec<u8>,
    ends: &[usize],
    sample_bits: u32,
) -> Layout {
    let first = {
        let mut all: Vec<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
        let mut from = 0;
        for &e in ends {
            all.push(&more[from..e]);
            from = e;
        }
        round(&all, &[], sample_bits)
    };
    drop((seqs, more));
    join_contigs(first, sample_bits)
}

/// The rounds of assembly after the first, over its contigs.
fn join_contigs(mut all: Layout, sample_bits: u32) -> Layout {
    for _ in 1..ROUNDS {
        let n = all.contigs.len();
        if n < 2 {
            break;
        }
        let weights: Vec<u16> = all
            .sizes()
            .into_par_iter()
            .map(|n| n.min(2000) as u16)
            .collect();
        let next = {
            let seqs: Vec<&[u8]> = all.contigs.iter().map(Vec::as_slice).collect();
            round(&seqs, &weights, sample_bits)
        };
        all.members.par_iter_mut().flatten().for_each(|m| {
            if let Some((c, rc)) = next.members[m.0 as usize] {
                *m = (c, m.1 != rc);
            }
        });
        all.contigs = next.contigs;
        // Stop when a round joins fewer than 3% of the contigs.
        if all.contigs.len() * 100 > n * 97 {
            break;
        }
    }
    all
}

impl Layout {
    /// Drop the contigs for which `keep(contig)` is false.
    pub(crate) fn retain(&mut self, keep: impl Fn(usize) -> bool) {
        let mut new_id = vec![None; self.contigs.len()];
        let mut kept = 0u32;
        for (i, id) in new_id.iter_mut().enumerate() {
            if keep(i) {
                *id = Some(kept);
                kept += 1;
            }
        }
        let mut i = 0;
        self.contigs.retain(|_| {
            i += 1;
            new_id[i - 1].is_some()
        });
        self.members.par_iter_mut().for_each(|m| {
            *m = m.and_then(|(c, rc)| Some((new_id[c as usize]?, rc)));
        });
    }

    /// How many input sequences each contig holds.
    pub(crate) fn sizes(&self) -> Vec<u32> {
        let n: Vec<AtomicU32> = self.contigs.iter().map(|_| AtomicU32::new(0)).collect();
        self.members.par_iter().flatten().for_each(|&(c, _)| {
            n[c as usize].fetch_add(1, Relaxed);
        });
        n.into_iter().map(AtomicU32::into_inner).collect()
    }
}

/// Order and orient contigs so that those linked by mate pairs lie side by side.
/// Each link is a pair of members facing each other across a gap.
pub(crate) fn scaffold(contigs: Vec<Vec<u8>>, links: &[(Member, Member)]) -> Vec<Vec<u8>> {
    const FREE: u32 = u32::MAX;
    /// The end of its contig a read points at: twice the contig, plus one for right.
    fn end((c, rc): (u32, bool)) -> u32 {
        2 * c + u32::from(!rc)
    }
    fn find(set: &mut [u32], mut x: u32) -> u32 {
        while set[x as usize] != x {
            set[x as usize] = set[set[x as usize] as usize];
            x = set[x as usize];
        }
        x
    }
    let mut pairs: Vec<(u32, u32)> = links
        .par_iter()
        .filter_map(|&(a, b)| {
            let (a, b) = (a?, b?);
            (a.0 != b.0).then(|| (end(a).min(end(b)), end(a).max(end(b))))
        })
        .collect();
    pairs.par_sort_unstable();
    let mut counted: Vec<(std::cmp::Reverse<usize>, (u32, u32))> = pairs
        .chunk_by(|a, b| a == b)
        .map(|c| (std::cmp::Reverse(c.len()), c[0]))
        .collect();
    drop(pairs);
    counted.par_sort_unstable();
    // Join contig ends, best supported first, without closing a circle.
    let mut next = vec![FREE; 2 * contigs.len()];
    let mut set: Vec<u32> = (0..contigs.len() as u32).collect();
    for (_, (x, y)) in counted {
        if next[x as usize] != FREE || next[y as usize] != FREE {
            continue;
        }
        let (a, b) = (find(&mut set, x / 2), find(&mut set, y / 2));
        if a != b {
            set[a as usize] = b;
            next[x as usize] = y;
            next[y as usize] = x;
        }
    }
    let mut contigs: Vec<Option<Vec<u8>>> = contigs.into_iter().map(Some).collect();
    let mut out: Vec<(Vec<u8>, bool)> = Vec::with_capacity(contigs.len());
    for c in 0..contigs.len() {
        // Start each chain from an end that nothing is joined to.
        let Some(free) = [2 * c, 2 * c + 1].into_iter().find(|&e| next[e] == FREE) else {
            continue;
        };
        let mut enter = free as u32;
        while let Some(s) = contigs[enter as usize / 2].take() {
            out.push((s, enter & 1 == 1));
            let leave = next[enter as usize ^ 1];
            if leave == FREE {
                break;
            }
            enter = leave;
        }
    }
    out.into_par_iter()
        .map(|(mut s, reversed)| {
            if reversed {
                s.reverse();
                for b in &mut s {
                    *b = complement(*b);
                }
            }
            s
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{Rng, mutate, random_bases};
    use fqxv_dna::revcomp;
    use proptest::prelude::*;

    fn shift() -> impl Strategy<Value = Shift> {
        (any::<bool>(), -1_000_000i64..1_000_000).prop_map(|(rc, at)| Shift { rc, at })
    }

    proptest! {
        #[test]
        fn differing_bytes_are_counted(
            // The full length has a path of its own.
            pair in prop_oneof![Just(64usize), 0..=64usize].prop_flat_map(|n| {
                let base = || proptest::sample::select(&b"ACGTN"[..]);
                let same_or_not = move |x| (Just(x), prop_oneof![Just(x), base()]);
                proptest::collection::vec(base().prop_flat_map(same_or_not), n)
            }),
        ) {
            let (x, y): (Vec<u8>, Vec<u8>) = pair.into_iter().unzip();
            let n = x.iter().zip(&y).filter(|(x, y)| x != y).count();
            prop_assert_eq!(usize::from(differ(&x, &y)), n);
            prop_assert_eq!(usize::from(differ_rc(&x, &fqxv_dna::revcomp(&y))), n);
        }

        #[test]
        fn shifts_form_a_group(a in shift(), b in shift(), x in -1000i64..1000) {
            let apply = |s: Shift, x: i64| s.at + s.sign() * x;
            prop_assert_eq!(apply(a.after(b), x), apply(a, apply(b, x)));
            prop_assert_eq!(a.after(a.inverse()), Shift::NONE);
        }

        #[test]
        fn edges_unpack_and_sort_best_first(a: u32, b: u32, s in shift(), n in 0i64..1 << 30, m in 0i64..1 << 30) {
            let e = Edge::new(n, a, b, s);
            prop_assert_eq!(e.unpack(), (a, b, s));
            prop_assert_eq!(n > m, e < Edge::new(m, 0, 0, Shift::NONE) && n != m);
        }
    }

    fn reads_of(g: &[u8], n: usize, len: usize, errors: usize) -> Vec<Vec<u8>> {
        let mut r = Rng(42);
        (0..n)
            .map(|_| {
                let p = r.below(g.len() - len + 1);
                let s = mutate(&g[p..p + len], r.below(errors + 1), r.next());
                if r.below(2) == 0 { s } else { revcomp(&s) }
            })
            .collect()
    }

    #[test]
    fn assembles_a_genome() {
        let g = random_bases(20_000, 9);
        let reads = reads_of(&g, 5000, 150, 2);
        let l = assemble(&reads.iter().map(Vec::as_slice).collect::<Vec<_>>(), 2);
        let longest = l.contigs.iter().max_by_key(|c| c.len()).unwrap();
        assert!(longest.len() > 19_000, "{}", longest.len());
        // The ends of the first contigs are thinly covered, and merging keeps some of
        // their errors for `patch` to find.
        let wrong = [g.clone(), revcomp(&g)]
            .iter()
            .flat_map(|g| {
                (0..=g.len() + 100 - longest.len()).map(|o| {
                    let g = &g[o.min(g.len())..];
                    longest.iter().zip(g).filter(|(a, b)| a != b).count()
                })
            })
            .min();
        assert!(wrong.unwrap() < 30, "{wrong:?}");
        assert_eq!(l.sizes().iter().sum::<u32>(), 5000);
    }

    #[test]
    fn does_not_depend_on_thread_count() {
        let g = random_bases(8_000, 10);
        let reads = reads_of(&g, 1500, 120, 4);
        let run = |threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
            pool.unwrap().install(|| {
                let seqs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
                let l = assemble(&seqs, 2);
                (l.contigs, l.members)
            })
        };
        let one = run(1);
        assert_eq!(one, run(3));
        assert_eq!(one, run(8));
    }

    #[test]
    fn unrelated_and_degenerate_sequences_survive() {
        let mut seqs = vec![
            random_bases(100, 1),
            vec![b'N'; 60],
            vec![],
            b"ACG".to_vec(),
        ];
        seqs.extend(std::iter::repeat_n(vec![b'A'; 100], 50));
        let l = assemble(&seqs.iter().map(Vec::as_slice).collect::<Vec<_>>(), 0);
        // An empty sequence has a contig only if it was set aside.
        for (i, m) in l.members.iter().enumerate() {
            assert!(m.is_some_and(|m| (m.0 as usize) < l.contigs.len()) || seqs[i].is_empty());
        }
        assert!(l.contigs.contains(&seqs[0]));
        assert!(assemble(&[], 0).contigs.is_empty());
    }

    #[test]
    fn scaffolds_by_links() {
        let c: Vec<Vec<u8>> = [&b"AAAC"[..], b"CCCA", b"GGGA", b"TTTG"]
            .map(<[u8]>::to_vec)
            .to_vec();
        // Contig 0 leads to contig 2 reversed. One stray link joins 0 and 3.
        let links = [
            (Some((0, false)), Some((2, false))),
            (Some((0, false)), Some((2, false))),
            (Some((0, false)), Some((3, true))),
            (None, Some((1, true))),
            (Some((1, true)), Some((1, false))),
        ];
        let out = scaffold(c, &links);
        assert_eq!(out, [&b"AAAC"[..], b"TCCC", b"CCCA", b"TTTG"]);
    }
}
