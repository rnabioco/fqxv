//! Reads that run past their insert.
//!
//! A read longer than its insert runs into the adapter, the index, the flowcell primer
//! and then dark cycles, which are called G. What follows the insert is the same for all
//! such reads of a member, so it is coded against a template of that member, learned from
//! the reads, and only the insert is placed on the reference. Nothing is dropped.
//!
//! The templates are stored in the archive, so decoding depends on no list of adapters.

use std::sync::Arc;

use fqxv_dna::{SYM2BASE, code_strict};
use rayon::prelude::*;

use crate::align::{MAX_PLACED, complement};
use crate::model::Coder;
use crate::reads::Reads;
use crate::{Error, MAX_GROUP, Result};

/// Longest template. Its length is stored in a byte.
pub(crate) const MAX_TEMPLATE_LEN: usize = 255;
/// Most bases that can be set aside at the start of a read.
pub(crate) const MAX_HEAD: u64 = 64;
/// Spots looked at to learn the templates.
const SAMPLE: usize = 1 << 19;
/// Fewest reads with a tail to learn from, whatever the size of the sample.
const FEWEST: u32 = 200;
/// Fewest reads a base of a template is learned from.
const FEWEST_AT: u32 = 50;
/// Bases of a tail that show that it is one.
const EVIDENCE: usize = 12;
/// Shortest insert that is found by the mates alone.
const SHORTEST_OVERLAP: usize = 25;
/// Bases compared at every place of a read before more of the template is.
const SEED: usize = 8;

/// How adapters start, for libraries without mates to compare: what follows is learned
/// from the reads that have one. Typed from the vendors' documents. Where the adapters of
/// both reads start alike, only that part is here.
const STARTS: [&[u8]; 4] = [
    // Illumina TruSeq, Nextera and TruSeq Small RNA: Illumina Knowledge, article 1314.
    b"AGATCGGAAGAGC",
    b"CTGTCTCTTATACACA",
    b"TGGAATTCTCGGGTGC",
    // Element Biosciences: Library Sequences Technical Note, LT-00014 rev. C.
    b"ATGTCGGAAGGTGT",
];

/// What the reads of a batch are made of besides inserts.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Templates {
    /// The bases after the insert, for each member of a spot. Empty if its reads have no
    /// tails. If the mate has a head, this starts with a place for each of its bases.
    pub(crate) tails: [Vec<u8>; MAX_GROUP],
    /// Bases before the insert, such as a tag. [`learn`] finds none yet.
    pub(crate) heads: [u8; MAX_GROUP],
}

impl Templates {
    /// Code them. The decoder passes any, and gets those that were coded.
    pub(crate) fn code<C: Coder>(&self, c: &mut C) -> Result<Self> {
        let mut out = Templates::default();
        for j in 0..MAX_GROUP {
            let own = &self.tails[j];
            debug_assert!(own.len() <= MAX_TEMPLATE_LEN);
            let head = c.raw(u64::from(self.heads[j]), 8);
            if head > MAX_HEAD {
                return Err(Error::Malformed("too many bases set aside"));
            }
            out.heads[j] = head as u8;
            for i in 0..c.raw(own.len() as u64, 8) as usize {
                let b = own.get(i).map_or(0, |&b| code_strict(b) & 3);
                out.tails[j].push(SYM2BASE[c.raw(u64::from(b), 2) as usize & 3]);
            }
        }
        Ok(out)
    }
}

/// Where the inserts of a batch end.
#[derive(Debug, Clone)]
pub(crate) struct Tails {
    pub(crate) templates: Arc<Templates>,
    /// For each read, the length of its insert, or [`Tails::NONE`] if it has no tail.
    pub(crate) cuts: Vec<u16>,
}

impl Tails {
    pub(crate) const NONE: u16 = u16::MAX;
}

/// Follows a tail along its template, and says what to expect next: G once the cycles
/// have gone dark, and past the end of the template.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Walk {
    /// G read in a row.
    run: u8,
    /// Bases of the template, among the last of that run, that were G too.
    alike: u8,
    pub(crate) dark: bool,
}

impl Walk {
    pub(crate) fn new() -> Self {
        Walk {
            run: 0,
            alike: u8::MAX,
            dark: false,
        }
    }

    fn at(template: &[u8], k: usize) -> u8 {
        template.get(k).copied().unwrap_or(b'G')
    }

    #[inline]
    pub(crate) fn expect(&self, template: &[u8], k: usize) -> u8 {
        if self.dark {
            b'G'
        } else {
            Self::at(template, k)
        }
    }

    /// Take in `b`, the base at `k`.
    #[inline]
    pub(crate) fn step(&mut self, template: &[u8], k: usize, b: u8) {
        if b != b'G' {
            *self = Walk::new();
            return;
        }
        self.run = self.run.saturating_add(1);
        self.alike = match Self::at(template, k) {
            b'G' => self.alike.saturating_add(1),
            _ => 0,
        };
        // Four G, of which the template has another base for at least one.
        self.dark |= self.run >= 4 && self.alike < 4;
    }
}

/// Mismatches of a tail with its template. Stops counting past `limit`.
fn tail_mismatches(template: &[u8], tail: &[u8], limit: usize) -> usize {
    let mut w = Walk::new();
    let mut n = 0;
    for (k, &b) in tail.iter().enumerate() {
        if b == b'N' {
            continue;
        }
        n += usize::from(b != w.expect(template, k));
        if n > limit {
            break;
        }
        w.step(template, k, b);
    }
    n
}

/// Mismatches between `a` and the reverse complement of `b`, which are of one length.
/// Stops counting past `limit`.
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

/// Up to 16 bases at two bits each. N counts as T.
#[inline]
fn pack(s: impl Iterator<Item = u8>) -> u32 {
    s.fold(0, |x, b| x << 2 | u32::from(code_strict(b) & 3))
}

/// How many of the packed bases differ.
#[inline]
fn differing(a: u32, b: u32) -> u32 {
    let x = a ^ b;
    ((x | x >> 1) & 0x5555_5555).count_ones()
}

/// The length of the insert that both mates run past, by their bases alone.
fn insert_by_mates(a: &[u8], b: &[u8]) -> Option<usize> {
    const SEED: usize = 16;
    let short = a.len().min(b.len());
    if short <= SHORTEST_OVERLAP {
        return None;
    }
    // The first bases of `a` are the last of the insert in `b`, reverse complemented.
    let want = pack(a[..SEED].iter().rev().map(|&x| complement(x)));
    let mut have = 0u32;
    (1..short).find(|&n| {
        have = have << 2 | u32::from(code_strict(b[n - 1]) & 3);
        n >= SHORTEST_OVERLAP
            && differing(have, want) <= 1
            && mirror_mismatches(&a[..n], &b[..n], n / 10) <= n / 10
    })
}

/// How often each base is at each place after the insert.
struct Counts(Vec<[u32; 4]>);

impl Counts {
    fn new() -> Self {
        Counts(vec![[0; 4]; MAX_TEMPLATE_LEN])
    }

    fn vote(&mut self, tail: &[u8]) {
        for (c, &b) in self.0.iter_mut().zip(tail) {
            if let Some(n) = c.get_mut(usize::from(code_strict(b))) {
                *n += 1;
            }
        }
    }

    fn add(mut self, other: Counts) -> Self {
        for (a, b) in self
            .0
            .iter_mut()
            .flatten()
            .zip(other.0.into_iter().flatten())
        {
            *a += b;
        }
        self
    }

    /// Reads that have a tail.
    fn reads(&self) -> u32 {
        self.0[0].iter().sum()
    }

    /// The most common bases, if at least `least` reads have a tail and all start alike
    /// after the first `skip` bases.
    fn consensus(&self, least: u32, skip: usize) -> Vec<u8> {
        if self.reads() < least {
            return Vec::new();
        }
        let mut out = Vec::new();
        for (k, c) in self.0.iter().enumerate() {
            let n: u32 = c.iter().sum();
            if n < FEWEST_AT {
                break;
            }
            let top = (0..4).max_by_key(|&i| (c[i], 3 - i)).unwrap_or(0);
            let shows = (skip..skip + EVIDENCE).contains(&k);
            if shows && u64::from(c[top]) * 10 < u64::from(n) * 6 {
                return Vec::new();
            }
            out.push(SYM2BASE[top]);
        }
        if out.len() < skip + EVIDENCE {
            out.clear();
        }
        out
    }
}

/// Count tails over `spots` spots. `count` adds those of one of them.
fn count(spots: usize, count: impl Fn(&mut [Counts; 2], usize) + Sync) -> [Counts; 2] {
    let new = || [Counts::new(), Counts::new()];
    (0..spots)
        .into_par_iter()
        .with_min_len(1024)
        .fold(new, |mut c, i| {
            count(&mut c, i);
            c
        })
        .reduce(new, |[a, b], [x, y]| [a.add(x), b.add(y)])
}

/// Learn the templates from a sample of the reads. `None` if hardly any has a tail.
///
/// Where a spot has mates, those with a short insert are each other's reverse complement
/// up to its end, and no adapter has to be known.
pub(crate) fn learn(reads: &Reads) -> Option<Templates> {
    let g = reads.group();
    let step = (reads.spots() / SAMPLE).max(1);
    let sampled = reads.spots() / step;
    if sampled == 0 {
        return None;
    }
    let least = (sampled as u32 / 1000).max(FEWEST);
    let mut t = Templates {
        heads: reads.heads,
        ..Templates::default()
    };
    let Some((a, b)) = reads.pair(0) else {
        // The longest member, by what adapters are known to start with.
        let j = (0..g).max_by_key(|&j| (reads.whole(j).len(), g - j))?;
        let hits = STARTS.iter().map(|start| {
            let [hits, _] = count(sampled, |[c, _], i| {
                let r = reads.whole(i * step * g + j);
                if let Some(p) = r.windows(start.len()).position(|w| w == *start) {
                    c.vote(&r[p..]);
                }
            });
            hits
        });
        let best = hits.max_by_key(Counts::reads)?;
        t.tails[j] = best.consensus(least, 0);
        return (!t.tails[j].is_empty()).then_some(t);
    };
    // The tail of one mate starts with what the other has before the insert.
    let skip = [b, a].map(|j| usize::from(reads.heads[j]));
    let found = count(sampled, |c, i| {
        let (x, y) = (reads.whole(i * step * g + a), reads.whole(i * step * g + b));
        if let Some(n) = insert_by_mates(x, y) {
            c[0].vote(&x[n..]);
            c[1].vote(&y[n..]);
        }
    });
    t.tails[a] = found[0].consensus(least, skip[0]);
    t.tails[b] = found[1].consensus(least, skip[1]);
    if t.tails[a].is_empty() || t.tails[b].is_empty() {
        return None;
    }
    // Again with all that these find, which includes the shortest inserts and so the
    // farthest bases.
    let found = count(sampled, |c, i| {
        let first = i * step * g;
        let mut cuts = [Tails::NONE; MAX_GROUP];
        find_in(reads, &t, first, &mut cuts[..g], &mut Vec::new());
        for (c, j) in c.iter_mut().zip([a, b]) {
            if cuts[j] != Tails::NONE {
                c.vote(&reads.whole(first + j)[usize::from(cuts[j])..]);
            }
        }
    });
    t.tails[a] = found[0].consensus(least, skip[0]);
    t.tails[b] = found[1].consensus(least, skip[1]);
    (!t.tails[a].is_empty() && !t.tails[b].is_empty()).then_some(t)
}

/// Where the inserts of all reads end.
pub(crate) fn find(reads: &Reads, t: &Templates) -> Vec<u16> {
    let g = reads.group();
    let mut cuts = vec![Tails::NONE; reads.len()];
    cuts.par_chunks_mut(g)
        .enumerate()
        .with_min_len(4096)
        .for_each_init(Vec::new, |at, (i, cuts)| {
            find_in(reads, t, i * g, cuts, at);
        });
    cuts
}

/// Places where the insert of `read` may end, if `template` follows it after `skip` bases.
fn candidates(read: &[u8], template: &[u8], skip: usize, out: &mut Vec<usize>) {
    const MASK: u32 = (1 << (2 * SEED)) - 1;
    let want = pack(template[..SEED].iter().copied());
    let mut have = 0u32;
    for (i, &b) in read.iter().enumerate() {
        have = (have << 2 | u32::from(code_strict(b) & 3)) & MASK;
        if differing(have, want) <= 2
            && let Some(n) = (i + 1).checked_sub(SEED + skip)
        {
            out.push(n);
        }
    }
}

/// Whether `tail` is one by its own evidence.
fn stands_alone(tail: &[u8], template: &[u8]) -> bool {
    let limit = tail.len() / 7;
    // The first bases show that it is an adapter at all.
    tail.len() >= EVIDENCE
        && tail_mismatches(template, &tail[..EVIDENCE], 2) <= 2
        && tail_mismatches(template, tail, limit) <= limit
}

/// Where the inserts of the spot that starts with read `first` end. `at` is scratch.
fn find_in(reads: &Reads, t: &Templates, first: usize, cuts: &mut [u16], at: &mut Vec<usize>) {
    let spot = |j: usize| reads.whole(first + j);
    let usable = |j: usize| !t.tails[j].is_empty() && spot(j).len() <= MAX_PLACED;
    let pair = reads.pair(first / cuts.len());
    // What a mate starts with may be anything, and so may the start of this one's tail.
    let skip = |j: usize| match pair {
        Some((a, b)) if j == a => usize::from(t.heads[b]),
        Some((a, b)) if j == b => usize::from(t.heads[a]),
        _ => 0,
    };
    let template = |j: usize| &t.tails[j][skip(j)..];
    let past = |j: usize, n: usize| spot(j).get(n + skip(j)..).unwrap_or_default();
    let mates = pair.filter(|&(a, b)| usable(a) && usable(b));
    if let Some((a, b)) = mates {
        let (x, y) = (spot(a), spot(b));
        let short = x.len().min(y.len());
        at.clear();
        for j in [a, b] {
            candidates(spot(j), template(j), skip(j), at);
        }
        // A tail too short to look for.
        at.extend(short.saturating_sub(EVIDENCE + skip(a).max(skip(b)))..short);
        at.sort_unstable();
        at.dedup();
        let mut best: Option<(usize, usize)> = None;
        for &n in at.iter().filter(|&&n| n < short) {
            let over = mirror_mismatches(&x[..n], &y[..n], n / 8);
            if over > n / 8 {
                continue;
            }
            let tail = past(a, n).len() + past(b, n).len();
            // Where the mates agree on an insert that is known to be one.
            let limit = if n >= 20 { tail / 4 } else { tail / 8 };
            let tails = tail_mismatches(template(a), past(a, n), limit)
                + tail_mismatches(template(b), past(b, n), limit);
            if tails <= limit && best.is_none_or(|b| over + tails < b.1) {
                best = Some((n, over + tails));
            }
        }
        if let Some((n, _)) = best {
            (cuts[a], cuts[b]) = (n as u16, n as u16);
            return;
        }
    }
    for j in (0..cuts.len()).filter(|&j| usable(j)) {
        at.clear();
        candidates(spot(j), template(j), skip(j), at);
        if let Some(&n) = at.iter().find(|&&n| stands_alone(past(j, n), template(j))) {
            cuts[j] = n as u16;
        }
    }
    // A mate too poor to show it still ends where the other does, if it agrees at all.
    if let Some((a, b)) = mates {
        for (a, b) in [(a, b), (b, a)] {
            let n = usize::from(cuts[a]);
            if cuts[a] != Tails::NONE && cuts[b] == Tails::NONE && n < spot(b).len() {
                let limit = past(b, n).len() * 2 / 5;
                if tail_mismatches(template(b), past(b, n), limit) <= limit {
                    cuts[b] = n as u16;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{Rng, random_bases};
    use crate::{
        ChunkLiterals, Encoder, Params, ReferenceDecoder, decode_slice, decode_slice_matched,
    };
    use fqxv_dna::revcomp;
    use fqxv_range::wide;
    use proptest::prelude::*;

    const LEN: usize = 151;
    const AFTER: [&[u8]; 2] = [
        b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACTTAGGCATCTCGTATGCCGTCTTCTGCTTG",
        b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    ];

    /// The insert of spot `i`.
    fn insert_of(i: usize) -> usize {
        i * 37 % 260
    }

    /// Pairs with inserts of every length, among them none, with errors, dark cycles and N.
    /// Random bases, as many as `heads` says, precede each insert, and those of the mate
    /// come after it.
    fn pairs(spots: usize, heads: [usize; 2]) -> Vec<u8> {
        let mut r = Rng(9);
        let genome = random_bases(60_000, 5);
        let mut seq = Vec::new();
        for i in 0..spots {
            let at = r.below(genome.len() - 300);
            let insert = &genome[at..at + insert_of(i)];
            let own = heads.map(|n| random_bases(n, r.next()));
            for j in 0..2 {
                let insert = if j == 0 {
                    insert.to_vec()
                } else {
                    revcomp(insert)
                };
                let mut s = [&own[j][..], &insert, &revcomp(&own[1 - j]), AFTER[j]].concat();
                s.resize(LEN.max(s.len()), b'G');
                s.truncate(LEN);
                if r.below(8) == 0 && insert.len() + 30 < LEN {
                    s[insert.len() + 30..].fill(b'G');
                }
                for _ in 0..r.below(3) {
                    s[r.below(LEN)] = b"ACGTN"[r.below(5)];
                }
                seq.extend(s);
            }
        }
        seq
    }

    /// Mark the tails of `reads` by what is learned from them.
    fn marked(mut reads: Reads) -> Reads {
        let t = learn(&reads).unwrap();
        reads.tails = Some(Tails {
            cuts: find(&reads, &t),
            templates: Arc::new(t),
        });
        reads
    }

    /// The head has nothing in this crate that finds it, but decodes: archives can have it
    /// without anything new.
    #[test]
    fn round_trips_with_and_without_heads() {
        for heads in [[0, 0], [5, 7]] {
            let seq = pairs(6000, heads);
            let lens = vec![LEN as u32; 12_000];
            let mut reads = Reads::new(seq.clone(), &lens, 2).unwrap();
            reads.heads[..2].copy_from_slice(&heads.map(|n| n as u8));
            let reads = marked(reads);
            let t = &reads.tails.as_ref().unwrap();
            for j in 0..2 {
                let learned = &t.templates.tails[j][heads[1 - j]..];
                assert!(learned.starts_with(&AFTER[j][..50]));
            }
            let right = |i: &usize| {
                let n = insert_of(*i);
                let tail = n + heads[0].max(heads[1]) < LEN;
                t.cuts[2 * i] == if tail { n as u16 } else { Tails::NONE }
            };
            let right = (0..6000).filter(right).count();
            assert!(right > 5700, "{right}");

            let params = Params {
                note_matches: true,
                ..Params::default()
            };
            let mut enc = Encoder::new(params).unwrap();
            let mut c = enc.begin_chunk(&reads, &[], &[6000]).unwrap();
            let noted = c.matches().unwrap();
            let c = c.finish().unwrap();
            let mut dec = ReferenceDecoder::new(1 << 30);
            let hist = dec.extend(&c.extend).unwrap();
            assert_eq!(hist.templates, reads.templates());
            let literals = c.literals.encode(|_| false).unwrap();
            let literals = ChunkLiterals::decode(&literals, 1 << 30).unwrap();
            let own = || literals.slice(0).unwrap();
            let (rf, slice) = (dec.reference(), &c.blocks[0][0]);
            let got = decode_slice_matched(rf, &hist, own(), slice, 2, 6000, seq.len(), true);
            let (l, s, m) = got.unwrap();
            assert!(l == lens && s == seq);
            assert_eq!(m, noted[0]);

            // Damage gives an error or other bases, and nothing worse.
            let mut r = Rng(3);
            for _ in 0..60 {
                let mut bad = slice.clone();
                let at = r.below(bad.len());
                bad[at] ^= 1 << r.below(8);
                let got = decode_slice(rf, &hist, own(), &bad, 2, 6000, seq.len());
                assert!(got.map_or(true, |(_, s)| s.len() <= seq.len()));
            }
        }
    }

    #[test]
    fn learns_from_known_starts_without_mates() {
        let seq = pairs(6000, [0, 0]);
        let first: Vec<u8> = seq
            .chunks(2 * LEN)
            .flat_map(|s| &s[..LEN])
            .copied()
            .collect();
        let reads = marked(Reads::new(first, &[LEN as u32; 6000], 1).unwrap());
        let t = reads.tails.unwrap();
        assert!(t.templates.tails[0].starts_with(AFTER[0]));
        let right = |i: &usize| {
            let n = insert_of(*i);
            // Too little of an adapter could be anything.
            let tail = n + EVIDENCE <= LEN;
            t.cuts[*i] == if tail { n as u16 } else { Tails::NONE }
        };
        assert!((0..6000).filter(right).count() > 5700);
    }

    #[test]
    fn finds_nothing_where_there_is_nothing() {
        let genome = random_bases(50_000, 6);
        let mut r = Rng(7);
        let mut seq = Vec::new();
        for _ in 0..5000 {
            let at = r.below(genome.len() - 400);
            seq.extend(&genome[at..at + LEN]);
            seq.extend(revcomp(&genome[at + 200..at + 200 + LEN]));
        }
        for g in [1, 2] {
            let reads = Reads::new(seq.clone(), &[LEN as u32; 10_000], g).unwrap();
            assert_eq!(learn(&reads), None);
        }
        assert_eq!(learn(&Reads::new(vec![], &[], 2).unwrap()), None);
    }

    #[test]
    fn dark_cycles_are_expected_to_go_on() {
        let t = b"ACGTACGTGGGGGACC";
        let mut w = Walk::new();
        for (k, &b) in b"ACGTGGG".iter().enumerate() {
            assert!(!w.dark);
            w.step(t, k, b);
        }
        assert_eq!(w.expect(t, 7), b'T');
        w.step(t, 7, b'G');
        assert_eq!(w.expect(t, 13), b'G');
        w.step(t, 8, b'A');
        assert_eq!(w.expect(t, 13), b'A');
        // What the template has too does not show it.
        for k in 8..13 {
            w.step(t, k, b'G');
        }
        assert_eq!(w.expect(t, 13), b'A');
        assert_eq!(w.expect(t, 99), b'G');
    }

    proptest! {
        #[test]
        fn templates_round_trip(
            tails in proptest::array::uniform4(proptest::collection::vec(
                proptest::sample::select(&b"ACGT"[..]), 0..=MAX_TEMPLATE_LEN)),
            heads in proptest::array::uniform4(0..=MAX_HEAD as u8),
        ) {
            let t = Templates { tails, heads };
            let mut e = wide::Encoder::new();
            t.code(&mut e).unwrap();
            let bytes = e.finish();
            let back = Templates::default().code(&mut wide::Decoder::new(&bytes)).unwrap();
            prop_assert_eq!(back, t);
        }

        #[test]
        fn any_template_is_bounded(src: Vec<u8>) {
            if let Ok(t) = Templates::default().code(&mut wide::Decoder::new(&src)) {
                prop_assert!(t.tails.iter().all(|t| t.len() <= MAX_TEMPLATE_LEN));
                prop_assert!(t.heads.iter().all(|&h| u64::from(h) <= MAX_HEAD));
            }
        }
    }
}
