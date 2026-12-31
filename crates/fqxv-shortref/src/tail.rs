//! Research prototype: read-through tails.
//!
//! A read longer than its insert runs into the adapter, the index, the flowcell primer
//! and then dark cycles (called G). What follows the insert is the same for every such
//! read of one member, so it is coded against a template of that member learned from the
//! reads, and only the insert is placed on the reference. Nothing is dropped.
//!
//! The template is stored in the archive, so decoding depends on no list of adapters.
#![allow(clippy::print_stderr)]

use std::sync::Arc;

use fqxv_dna::code_strict;
use rayon::prelude::*;

use crate::align::{Alignment, complement, mates, predict};
use crate::reads::Reads;
use crate::reference::Reference;
use crate::{MAX_GROUP, MAX_PLACED};

/// A read without a tail.
pub(crate) const WHOLE: u16 = u16::MAX;
/// Longest template.
pub(crate) const MAX_TEMPLATE_LEN: usize = 255;
/// Spots looked at to learn the templates.
const SAMPLE: usize = 1 << 19;

/// The bases that follow the insert, for each member of a spot. Empty for none.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Templates {
    pub(crate) of: [Vec<u8>; MAX_GROUP],
    /// Bases set aside at the start of each member's reads.
    pub(crate) leads: [u8; MAX_GROUP],
    /// Whether a read is also coded beside its overlapping mate.
    pub(crate) overlap: bool,
}

/// Where the insert of each read ends.
#[derive(Debug, Clone)]
pub(crate) struct Tails {
    pub(crate) templates: Arc<Templates>,
    pub(crate) cuts: Vec<u16>,
}

/// Starts of 3' adapters, for libraries without mates to compare. From the vendors'
/// published sequences: Illumina TruSeq, Nextera, small RNA; Element AVITI; MGI.
const STARTS: [(&[u8], &[u8]); 5] = [
    (b"AGATCGGAAGAGCACA", b"AGATCGGAAGAGCGTC"),
    (b"CTGTCTCTTATACACA", b"CTGTCTCTTATACACA"),
    (b"TGGAATTCTCGGGTGC", b"GATCGTCGGACTGTAG"),
    (b"ATGTCGGAAGGTGTGC", b"ATGTCGGAAGGTGTCT"),
    (b"AAGTCGGAGGCCAAGC", b"AAGTCGGATCGTAGCC"),
];

/// What a tail is expected to go on with, given what it held so far.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct Walk {
    g: u8,
    missed: u8,
    pub(crate) dark: bool,
}

impl Walk {
    pub(crate) fn new() -> Self {
        Walk { missed: 255, ..Walk::default() }
    }

    #[inline]
    pub(crate) fn expect(&self, template: &[u8], k: usize) -> u8 {
        if self.dark {
            b'G'
        } else {
            template.get(k).copied().unwrap_or(b'G')
        }
    }

    /// Take in base `b` at `k`.
    #[inline]
    pub(crate) fn step(&mut self, template: &[u8], k: usize, b: u8) {
        let t = template.get(k).copied().unwrap_or(b'G');
        if b == b'G' {
            self.g = self.g.saturating_add(1);
            self.missed = if t == b'G' { self.missed.saturating_add(1) } else { 0 };
            // Four G where the template has at least one other base: the cycles are dark.
            self.dark |= self.g >= 4 && self.missed < 4;
        } else {
            *self = Walk::new();
        }
    }
}

/// Mismatches of a tail, up to `limit`.
fn tail_mismatches(template: &[u8], tail: &[u8], limit: usize) -> usize {
    let mut w = Walk::new();
    let mut n = 0;
    for (k, &b) in tail.iter().enumerate() {
        if b == b'N' {
            continue;
        }
        n += usize::from(b != w.expect(template, k));
        if n > limit {
            return n;
        }
        w.step(template, k, b);
    }
    n
}

/// Mismatches between `a` and the reverse complement of `b`, both of one length.
pub(crate) fn mirror_mismatches(a: &[u8], b: &[u8], limit: usize) -> usize {
    let mut n = 0;
    for (&x, &y) in a.iter().zip(b.iter().rev()) {
        n += usize::from(x != complement(y) && x != b'N' && y != b'N');
        if n > limit {
            break;
        }
    }
    n
}

#[inline]
fn codes(s: &[u8]) -> u32 {
    s.iter().fold(0, |x, &b| x << 2 | u32::from(code_strict(b) & 3))
}

#[inline]
fn differing(a: u32, b: u32) -> u32 {
    let x = a ^ b;
    ((x | x >> 1) & 0x5555_5555).count_ones()
}

/// The insert length two mates agree on by their bases alone, if it is shorter than both.
fn insert_by_mates(a: &[u8], b: &[u8]) -> Option<usize> {
    const SEED: usize = 16;
    if a.len() < 25 || b.len() < 25 {
        return None;
    }
    // The first bases of `a` are the reverse complement of the last of the insert in `b`.
    let want = codes(&a[..SEED].iter().rev().map(|&x| complement(x)).collect::<Vec<_>>());
    let mut have = 0u32;
    for (i, &x) in b.iter().enumerate() {
        have = have << 2 | u32::from(code_strict(x) & 3);
        let n = i + 1;
        if n >= 25 && n < a.len() && n < b.len() && differing(have, want) <= 1
            && mirror_mismatches(&a[..n], &b[..n], n / 10) <= n / 10
        {
            return Some(n);
        }
    }
    None
}

type Counts = Vec<[u32; 4]>;

fn vote(counts: &mut Counts, tail: &[u8]) {
    for (c, &b) in counts.iter_mut().zip(tail) {
        let b = code_strict(b);
        if b < 4 {
            c[usize::from(b)] += 1;
        }
    }
}

/// The consensus of the tails, if there are at least `least` and they start alike.
fn consensus(counts: &Counts, least: u32, off: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for (k, c) in counts.iter().enumerate() {
        let n: u32 = c.iter().sum();
        let top = (0..4).max_by_key(|&i| (c[i], 3 - i)).unwrap_or(0);
        if n < least.min(50) || (k == 0 && n < least) {
            break;
        }
        if (off..off + 12).contains(&k) && c[top] * 10 < n * 6 {
            return Vec::new();
        }
        out.push(b"ACGT"[top]);
    }
    if out.len() < off + 12 { Vec::new() } else { out }
}

/// Learn the templates from a sample of the reads.
pub(crate) fn learn(reads: &Reads) -> Option<Templates> {
    let g = reads.group();
    let step = (reads.spots() / SAMPLE).max(1);
    let sampled = reads.spots() / step;
    let lens: Vec<usize> = (0..g.min(reads.len())).map(|j| reads.whole(j).len()).collect();
    if sampled == 0 {
        return None;
    }
    let least = (sampled as u32 / 1000).max(200);
    let mut t = Templates::default();
    let new = || [vec![[0u32; 4]; MAX_TEMPLATE_LEN], vec![[0u32; 4]; MAX_TEMPLATE_LEN]];
    let add = |mut a: [Counts; 2], b: [Counts; 2]| {
        for (x, y) in a.iter_mut().flatten().zip(b.iter().flatten()) {
            for (x, y) in x.iter_mut().zip(y) {
                *x += y;
            }
        }
        a
    };
    if let Some((a, b)) = mates(&lens) {
        let counts = (0..sampled)
            .into_par_iter()
            .fold(new, |mut c, i| {
                let (x, y) = (reads.whole(i * step * g + a), reads.whole(i * step * g + b));
                if let Some(n) = insert_by_mates(x, y) {
                    vote(&mut c[0], &x[n..]);
                    vote(&mut c[1], &y[n..]);
                }
                c
            })
            .reduce(new, add);
        let off = [b, a].map(|j| usize::from(reads.leads[j]));
        t.of[a] = consensus(&counts[0], least, off[0]);
        t.of[b] = consensus(&counts[1], least, off[1]);
        t.leads = reads.leads;
        if !t.of[a].is_empty() && !t.of[b].is_empty() {
            // Again with all that the templates find, which includes the shortest inserts
            // and so the farthest bases.
            let counts = (0..sampled)
                .into_par_iter()
                .fold(
                    || (new(), Vec::new()),
                    |(mut c, mut at), i| {
                        let i = i * step * g;
                        let mut cuts = [WHOLE; MAX_GROUP];
                        find_in(reads, &t, i, &mut cuts[..g], &mut at);
                        for (c, j) in c.iter_mut().zip([a, b]) {
                            if cuts[j] != WHOLE {
                                vote(c, &reads.whole(i + j)[usize::from(cuts[j])..]);
                            }
                        }
                        (c, at)
                    },
                )
                .map(|c| c.0)
                .reduce(new, add);
            t.of[a] = consensus(&counts[0], least, off[0]);
            t.of[b] = consensus(&counts[1], least, off[1]);
        }
    } else {
        // The longest member, by the known starts.
        let j = (0..g).max_by_key(|&j| (lens[j], g - j))?;
        let hits: Vec<[Counts; 2]> = STARTS
            .iter()
            .map(|(s, _)| {
                (0..sampled)
                    .into_par_iter()
                    .fold(new, |mut c, i| {
                        let r = reads.whole(i * step * g + j);
                        if let Some(p) = r.windows(s.len()).position(|w| w == *s) {
                            vote(&mut c[0], &r[p..]);
                        }
                        c
                    })
                    .reduce(new, add)
            })
            .collect();
        let best = hits.iter().max_by_key(|c| c[0][0].iter().sum::<u32>())?;
        t.of[j] = consensus(&best[0], least, 0);
    }
    for (j, t) in t.of.iter().enumerate().filter(|t| !t.1.is_empty()) {
        eprintln!("TAIL member {j} template {}", String::from_utf8_lossy(t));
    }
    t.of.iter().any(|t| !t.is_empty()).then_some(t)
}

/// Offsets at which the start of the template may lie, by eight bases.
fn starts(read: &[u8], template: &[u8], out: &mut Vec<usize>) {
    const W: usize = 8;
    let want = codes(&template[..W]);
    let mut have = 0u32;
    for (i, &b) in read.iter().enumerate() {
        have = (have << 2 | u32::from(code_strict(b) & 3)) & 0xFFFF;
        if i + 1 >= W && differing(have, want) <= 2 {
            out.push(i + 1 - W);
        }
    }
}

/// Whether the tail stands on its own evidence.
fn alone(tail: &[u8], template: &[u8]) -> bool {
    let limit = tail.len() / 7;
    // The first twelve bases carry the evidence that it is an adapter at all.
    tail.len() >= 12
        && tail_mismatches(template, &tail[..12], 2) <= 2
        && tail_mismatches(template, tail, limit) <= limit
}

/// Where the inserts of all reads end.
pub(crate) fn find(reads: &Reads, t: &Templates) -> Vec<u16> {
    let g = reads.group();
    let mut cuts = vec![WHOLE; reads.len()];
    if t.of.iter().any(|t| !t.is_empty()) {
        cuts.par_chunks_mut(g)
            .enumerate()
            .with_min_len(4096)
            .for_each_init(Vec::new, |at, (i, cuts)| find_in(reads, t, i * g, cuts, at));
    }
    cuts
}

/// Where the inserts of the spot that starts with read `first` end.
fn find_in(reads: &Reads, t: &Templates, first: usize, cuts: &mut [u16], at: &mut Vec<usize>) {
    let g = reads.group();
    let spot = |j: usize| reads.whole(first + j);
    let ok = |j: usize| !t.of[j].is_empty() && spot(j).len() <= MAX_PLACED;
    let mut lens = [0; MAX_GROUP];
    for (j, l) in lens[..g].iter_mut().enumerate() {
        *l = spot(j).len();
    }
    let pair = mates(&lens[..g]);
    // What a mate starts with, the other goes on to after the insert. It may be anything.
    let off = |j: usize| match pair {
        Some((a, b)) if j == a => usize::from(t.leads[b]),
        Some((a, b)) if j == b => usize::from(t.leads[a]),
        _ => 0,
    };
    let past = |j: usize, n: usize| &spot(j)[(n + off(j)).min(lens[j])..];
    let template = |j: usize| &t.of[j][off(j)..];
    let search = |j: usize, at: &mut Vec<usize>| {
        let from = at.len();
        starts(spot(j), template(j), at);
        let mut k = from;
        for i in from..at.len() {
            if let Some(n) = at[i].checked_sub(off(j)) {
                at[k] = n;
                k += 1;
            }
        }
        at.truncate(k);
    };
    let pair = pair.filter(|&(a, b)| ok(a) && ok(b));
    if let Some((a, b)) = pair {
        let (x, y) = (spot(a), spot(b));
        let short = x.len().min(y.len());
        at.clear();
        search(a, at);
        search(b, at);
        at.extend(short.saturating_sub(12 + off(a).max(off(b)))..short);
        at.sort_unstable();
        at.dedup();
        let mut best: Option<(usize, usize)> = None;
        for &n in at.iter().filter(|&&n| n < short) {
            let tail = past(a, n).len() + past(b, n).len();
            let limit = if n >= 20 { tail / 4 } else { tail / 8 };
            let over = mirror_mismatches(&x[..n], &y[..n], n / 8);
            if over > n / 8 {
                continue;
            }
            let tails = tail_mismatches(template(a), past(a, n), limit)
                + tail_mismatches(template(b), past(b, n), limit);
            if tails <= limit && best.is_none_or(|b| over + tails < b.1) {
                best = Some((n, over + tails));
            }
        }
        if let Some((n, _)) = best {
            cuts[a] = n as u16;
            cuts[b] = n as u16;
            return;
        }
    }
    for j in (0..g).filter(|&j| ok(j)) {
        at.clear();
        search(j, at);
        if let Some(&n) = at.iter().find(|&&n| alone(past(j, n), template(j))) {
            cuts[j] = n as u16;
        }
    }
    // A mate too poor to show it still ends where the other does, if it at all agrees.
    if let Some((a, b)) = pair {
        for (a, b) in [(a, b), (b, a)] {
            let n = usize::from(cuts[a]);
            if cuts[a] != WHOLE && cuts[b] == WHOLE && n < lens[b] {
                let limit = past(b, n).len() * 2 / 5;
                if tail_mismatches(template(b), past(b, n), limit) <= limit {
                    cuts[b] = n as u16;
                }
            }
        }
    }
}

/// How often each base starts the reads of each member, by place.
const LEAD: usize = 32;

/// Leads that end in a base nearly all reads have, such as a sample's tag, or a UMI and
/// the spacer after it.
pub(crate) fn constant_leads(reads: &Reads) -> [u8; MAX_GROUP] {
    let g = reads.group();
    let step = (reads.spots() / SAMPLE).max(1);
    let mut out = [0; MAX_GROUP];
    for (j, out) in out[..g].iter_mut().enumerate() {
        let counts = (0..reads.spots() / step)
            .into_par_iter()
            .fold(|| vec![[0u32; 4]; LEAD], |mut c, i| {
                vote(&mut c, reads.raw(i * step * g + j));
                c
            })
            .reduce(|| vec![[0u32; 4]; LEAD], |mut a, b| {
                for (a, b) in a.iter_mut().flatten().zip(b.iter().flatten()) {
                    *a += b;
                }
                a
            });
        let fixed = |c: &[u32; 4]| {
            let n: u64 = c.iter().map(|&n| u64::from(n)).sum();
            n > 1000 && u64::from(c.iter().copied().max().unwrap_or(0)) * 100 >= n * 90
        };
        *out = counts.iter().rposition(fixed).map_or(0, |p| p as u8 + 1);
    }
    out
}

/// Add to `leads` what follows them and does not match where the reads are placed.
pub(crate) fn random_leads(rf: &Reference, reads: &Reads, al: &[Alignment], leads: &mut [u8; MAX_GROUP]) {
    let g = reads.group();
    for j in 0..g {
        // Mismatches at each place, then the reads counted.
        let mm = (0..reads.spots())
            .into_par_iter()
            .fold(|| (vec![0u32; LEAD + 1], Vec::new()), |(mut c, mut e), i| {
                let (s, a) = (reads.whole(i * g + j), al[i * g + j]);
                // One read alone is its own reference.
                if s.len() > 2 * LEAD && a.placements() == 1 && u32::from(a.cost) > 31 {
                    e.clear();
                    for (from, _, p) in a.parts(s.len()) {
                        predict(rf, p, s.len(), (from, 2 * LEAD), &mut e);
                    }
                    let late = s[LEAD..].iter().zip(&e[LEAD..]).filter(|(a, b)| a != b).count();
                    if late <= 2 {
                        c[LEAD] += 1;
                        for (c, (a, b)) in c.iter_mut().zip(s.iter().zip(&e[..LEAD])) {
                            *c += u32::from(a != b);
                        }
                    }
                }
                (c, e)
            })
            .map(|c| c.0)
            .reduce(|| vec![0u32; LEAD + 1], |mut a, b| {
                for (a, b) in a.iter_mut().zip(b) {
                    *a += b;
                }
                a
            });
        let n = mm[LEAD];
        // Against what the rest of these reads has: a random base differs three times in
        // four, less where the reference is made of the read itself.
        let base = mm[LEAD - 8..LEAD].iter().sum::<u32>() / 8;
        let odd = |&m: &u32| u64::from(m) * 100 > u64::from(n) * 25 && m > 4 * base;
        let add = mm[..LEAD].iter().take_while(|m| odd(m)).count();
        let rates: Vec<u32> = mm[..16].iter().map(|&m| (u64::from(m) * 1000 / u64::from(n.max(1))) as u32).collect();
        eprintln!("LEAD member {j} constant={} random={add} placed={n} mismatches_per_1000={rates:?}", leads[j]);
        if n > 10_000 {
            leads[j] += add as u8;
        }
    }
}

/// Diagnostics: how many reads run past their insert, and where the inserts end.
pub(crate) fn report(reads: &Reads, cuts: &[u16], took: std::time::Duration) {
    let mut by = [0u64; 32];
    let (mut n, mut bases, mut both) = (0u64, 0u64, 0u64);
    for (i, &c) in cuts.iter().enumerate().filter(|c| *c.1 != WHOLE) {
        n += 1;
        bases += (reads.whole(i).len() - usize::from(c)) as u64;
        by[(usize::from(c) / 8).min(31)] += 1;
        both += u64::from(i % 2 == 1 && cuts[i - 1] == c);
    }
    eprintln!("TAIL reads={} with_tail={n} tail_bases={bases} of={} pairs_same_cut={both} took={took:?} by_cut8={by:?}", cuts.len(), reads.bases());
}

/// Diagnostics: the cuts of the first batch, as little-endian `u16`.
pub(crate) fn dump(cuts: &[u16]) {
    static DONE: std::sync::Once = std::sync::Once::new();
    if let Some(path) = std::env::var_os("FQXV_TAIL_DUMP") {
        DONE.call_once(|| {
            let bytes: Vec<u8> = cuts.iter().flat_map(|c| c.to_le_bytes()).collect();
            if let Err(e) = std::fs::write(path, bytes) {
                eprintln!("TAIL dump: {e}");
            }
        });
    }
}

/// Diagnostics: inserts found in the bases against those the placement of whole mates
/// implies.
pub(crate) fn beside_placement(reads: &Reads, al: &[crate::align::Alignment]) {
    if reads.group() != 2 || reads.marks.is_empty() {
        return;
    }
    // Same, differ by up to 3, differ by more, only bases, only placement, neither.
    let mut k = [0u64; 6];
    for i in 0..reads.spots() {
        let (l, m) = (reads.whole(2 * i).len(), reads.whole(2 * i + 1).len());
        let t = al[2 * i].main().zip(al[2 * i + 1].main());
        let t = t.and_then(|(p, q)| crate::align::template_length(p, l, q, m));
        let t = t.map(|t| t as usize).filter(|&t| t < l.min(m));
        let c = Some(reads.marks[2 * i].min(reads.marks[2 * i + 1])).filter(|&c| c != WHOLE);
        let at = match (c.map(usize::from), t) {
            (Some(c), Some(t)) if c == t => 0,
            (Some(c), Some(t)) if c.abs_diff(t) <= 3 => 1,
            (Some(_), Some(_)) => 2,
            (Some(_), None) => 3,
            (None, Some(_)) => 4,
            (None, None) => 5,
        };
        k[at] += 1;
    }
    eprintln!("TAIL bases_vs_placement [same,within3,differ,only_bases,only_placement,neither]={k:?}");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::random_bases;
    use crate::{Encoder, Literals, Params, PackedSeq, decode_slice_matched, Histogram};
    use fqxv_dna::revcomp;

    const A: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACTTAGGCATCTCGTATGCCGTCTTCTGCTTG";
    const B: &[u8] = b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT";

    /// Pairs of every insert length, with errors, dark cycles and N in the tails.
    fn pairs(n: usize) -> (Vec<u8>, Vec<u32>) {
        let genome = random_bases(60_000, 5);
        let noise = random_bases(n * 8, 9);
        let mut seq = Vec::new();
        for i in 0..n {
            let len = (i * 37) % 260;
            let at = (i * 7919) % (genome.len() - 300);
            let insert = &genome[at..at + len];
            for (s, t) in [(insert.to_vec(), A), (revcomp(insert), B)] {
                let mut r = [&s[..], t].concat();
                r.resize(151.max(r.len()), b'G');
                r.truncate(151);
                let k = i * 8 % noise.len();
                if noise[k] == b'A' {
                    r[(i * 13) % 151] = b'N';
                }
                if noise[k + 1] == b'C' {
                    r[(i * 17) % 151] = noise[k + 2];
                    r[(i * 19) % 151] = noise[k + 3];
                }
                if noise[k + 4] == b'G' && noise[k + 5] == b'T' && len + 20 < 151 {
                    r[len + 20..].fill(b'G');
                }
                seq.extend(r);
            }
        }
        (seq, vec![151; n * 2])
    }

    /// Put random leads of five and seven bases before each read, and their reverse
    /// complements after each insert.
    fn with_leads(seq: &[u8]) -> Vec<u8> {
        let noise = random_bases(6000 * 12, 77);
        let mut out = Vec::new();
        for (i, r) in seq.chunks(151).enumerate() {
            let len = (i / 2 * 37) % 260;
            let own = &noise[i / 2 * 12..][..12];
            let (a, b) = own.split_at(5);
            let (own, other) = if i % 2 == 0 { (a, b) } else { (b, a) };
            let mut x = [own, &r[..len.min(151)], &revcomp(other)[..], &r[len.min(151)..]].concat();
            x.truncate(151);
            out.extend(x);
        }
        out
    }

    #[test]
    fn round_trips_with_and_without_overlap() {
        let (plain, lens) = pairs(6000);
        for (overlap, leads) in [(false, false), (true, false), (true, true)] {
            let seq = if leads { with_leads(&plain) } else { plain.clone() };
            let mut reads = Reads::new(seq.clone(), &lens, 2).unwrap();
            if leads {
                reads.leads = [5, 7, 0, 0];
            }
            let t = Templates { overlap, leads: reads.leads, ..learn(&reads).unwrap() };
            let (x, y) = if leads { (7, 5) } else { (0, 0) };
            assert!(t.of[0][x..].starts_with(&A[..60]) && t.of[1][y..].starts_with(&B[..55]));
            let cuts = find(&reads, &t);
            let right = (0..6000).filter(|i| {
                let len = (i * 37) % 260;
                cuts[2 * i] == if len < 151 - if leads { 7 } else { 0 } { len as u16 } else { WHOLE }
            });
            assert!(right.count() > 5700);
            reads.tails = Some(Tails { templates: Arc::new(t), cuts });
            let mut enc = Encoder::new(Params { note_matches: true, ..Params::default() }).unwrap();
            let mut c = enc.begin_chunk(&reads, &[], &[6000]).unwrap();
            let noted = c.matches().unwrap();
            let c = c.finish().unwrap();
            let mut dec = crate::ReferenceDecoder::new(1 << 30);
            let hist = dec.extend(&c.extend).unwrap();
            let lits = crate::ChunkLiterals::decode(&c.literals.encode(|_| false).unwrap(), 1 << 30).unwrap();
            let (l, s, m) = decode_slice_matched(dec.reference(), &hist, lits.slice(0).unwrap(), &c.blocks[0][0], 2, 6000, seq.len(), true).unwrap();
            assert!(l == lens && s == seq);
            assert_eq!(m, noted[0]);
        }
        let _ = (PackedSeq::default(), Histogram::of, Literals::new);
    }
}
