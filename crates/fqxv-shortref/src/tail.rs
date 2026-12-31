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

use crate::align::{complement, mates};
use crate::reads::Reads;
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
fn consensus(counts: &Counts, least: u32) -> Vec<u8> {
    let mut out = Vec::new();
    for (k, c) in counts.iter().enumerate() {
        let n: u32 = c.iter().sum();
        let top = (0..4).max_by_key(|&i| (c[i], 3 - i)).unwrap_or(0);
        if n < least.min(50) || (k == 0 && n < least) {
            break;
        }
        if k < 12 && c[top] * 10 < n * 6 {
            return Vec::new();
        }
        out.push(b"ACGT"[top]);
    }
    if out.len() < 12 { Vec::new() } else { out }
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
        t.of[a] = consensus(&counts[0], least);
        t.of[b] = consensus(&counts[1], least);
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
        t.of[j] = consensus(&best[0], least);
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
fn alone(read: &[u8], template: &[u8], n: usize) -> bool {
    let len = read.len() - n;
    len >= 12 && {
        let limit = len / 7;
        // The first twelve bases carry the evidence that it is an adapter at all.
        tail_mismatches(template, &read[n..n + 12], 2) <= 2
            && tail_mismatches(template, &read[n..], limit) <= limit
    }
}

/// Where the inserts of all reads end.
pub(crate) fn find(reads: &Reads, t: &Templates) -> Vec<u16> {
    let g = reads.group();
    let mut cuts = vec![WHOLE; reads.len()];
    cuts.par_chunks_mut(g).enumerate().with_min_len(4096).for_each_init(Vec::new, |at, (i, cuts)| {
        let spot = |j: usize| reads.whole(i * g + j);
        let ok = |j: usize| !t.of[j].is_empty() && spot(j).len() <= MAX_PLACED;
        let mut lens = [0; MAX_GROUP];
        for (j, l) in lens[..g].iter_mut().enumerate() {
            *l = spot(j).len();
        }
        let pair = mates(&lens[..g]).filter(|&(a, b)| ok(a) && ok(b));
        if let Some((a, b)) = pair {
            let (x, y, tx, ty) = (spot(a), spot(b), &t.of[a][..], &t.of[b][..]);
            let short = x.len().min(y.len());
            at.clear();
            starts(x, tx, at);
            starts(y, ty, at);
            at.extend(short.saturating_sub(12)..short);
            at.sort_unstable();
            at.dedup();
            let mut best: Option<(usize, usize)> = None;
            for &n in at.iter().filter(|&&n| n < short) {
                let tail = x.len() + y.len() - 2 * n;
                let limit = if n >= 20 { tail / 4 } else { tail / 8 };
                let over = mirror_mismatches(&x[..n], &y[..n], n / 8);
                if over > n / 8 {
                    continue;
                }
                let tails = tail_mismatches(tx, &x[n..], limit) + tail_mismatches(ty, &y[n..], limit);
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
            starts(spot(j), &t.of[j], at);
            if let Some(&n) = at.iter().find(|&&n| alone(spot(j), &t.of[j], n)) {
                cuts[j] = n as u16;
            }
        }
        // A mate too poor to show it still ends where the other does, if it at all agrees.
        if let Some((a, b)) = pair {
            for (a, b) in [(a, b), (b, a)] {
                let n = usize::from(cuts[a]);
                if cuts[a] != WHOLE && cuts[b] == WHOLE && n < lens[b] {
                    let limit = (lens[b] - n) * 2 / 5;
                    if tail_mismatches(&t.of[b], &spot(b)[n..], limit) <= limit {
                        cuts[b] = n as u16;
                    }
                }
            }
        }
    });
    cuts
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

    #[test]
    fn round_trips_with_and_without_overlap() {
        let (seq, lens) = pairs(6000);
        for overlap in [false, true] {
            let mut reads = Reads::new(seq.clone(), &lens, 2).unwrap();
            let t = Templates { overlap, ..learn(&reads).unwrap() };
            assert!(t.of[0].starts_with(&A[..60]) && t.of[1].starts_with(&B[..55]));
            let cuts = find(&reads, &t);
            let right = (0..6000).filter(|i| {
                let len = (i * 37) % 260;
                cuts[2 * i] == if len < 151 { len as u16 } else { WHOLE }
            });
            assert!(right.count() > 5900);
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
