//! K-mer graph coder for noisy long reads: predicts each base from what followed the
//! same place of the genome in *all* earlier reads of the block.
//!
//! Coding a read against one earlier read pays for the errors of both. This coder
//! instead counts, for every k-mer, the bases that followed it, on both strands
//! (`Table`). At depth the counts outvote the errors of single reads, and what is left
//! to pay for is mostly the errors of the read being coded.
//!
//! - **Following the graph through errors** (`Tracker`). An error in the read would
//!   break its next `k` k-mers. So the coder looks up not the k-mer of the read but the
//!   one the genome is thought to have here. After a base that was not expected it goes
//!   on with several hypotheses, *substituted*, *inserted*, *deleted* or *a variant*,
//!   each with a cost, and the next bases tell them apart. Only the encoded bases drive
//!   this, so no position, strand or alignment is stored.
//! - **Learning.** After a read, the cheapest hypothesis says which k-mer each base was
//!   read at, and the base is counted there. Where the graph is not sure yet, the k-mers
//!   the read itself has are counted too, so that a first reader's error is outvoted.
//! - **Coding** (`Mixer`). The bases are ranked by likelihood, and up to three "is it
//!   this one?" decisions are coded. Each is predicted by the graph, by contexts in which
//!   sequencers err (the genome's bases here, homopolymers) and by two order-k models.
//!
//! Reads are independent of each other only through the table, which one call starts
//! empty, so blocks stay independent. Coding uses integer arithmetic only; its two
//! tables come from additions, products and quotients that IEEE 754 defines exactly.
//!
//! # Stream
//!
//! ```text
//! [1] version (1)
//! [1] k           k-mer length, 8..=31
//! [1] table_bits  log2 of the table's entries
//! [ ] read lengths (`fqxv_bytes::write_lens`)
//! [ ] exceptions  as in `matchcm`
//! [ ] range-coded payload
//! ```
//!
//! Memory, both directions, is one byte per base, the table (four bytes per base, at
//! most eight) and about 40 MB.
//!
//! ```
//! let lens = [8u32, 9];
//! let seq = b"ACGTACGTTTGNNNACG";
//! let coded = fqxv_seq::graphcm::encode(&lens, seq).unwrap();
//! let (l, s) = fqxv_seq::graphcm::decode(&coded).unwrap();
//! assert_eq!((&l[..], &s[..]), (&lens[..], &seq[..]));
//! ```

use std::sync::OnceLock;

use fqxv_bytes::{read_lens, write_lens};
use fqxv_dna::{BASE_LUT, SYM2BASE};
use fqxv_range::{Decoder, Encoder, prefetch};

use crate::matchcm::{read_exceptions, write_exceptions, zeroed};
use crate::{ByteReader, Error, Result, log2_floor};

const VERSION: u8 = 1;

/// Most bases one stream can hold.
pub const MAX_BASES: usize = (1 << 31) - 1;

/// Upper bound on bases per payload byte, the decompression-bomb guard. A decision is
/// capped at probability `1 - P_MIN / 65536`, so a base costs at least 0.00052 bits
/// (15.2k bases per byte).
const MAX_BASES_PER_BYTE: usize = 1 << 14;
/// Least probability, of 65536, either outcome of a decision can reach.
const P_MIN: u32 = 24;

/// K-mer length. 16 is ambiguous even in a bacterial genome, and each base more takes a
/// longer stretch without errors to find the place again.
const K: usize = 18;
const MIN_TABLE_BITS: u32 = 12;
/// 1 GiB.
const MAX_TABLE_BITS: u32 = 28;

/// Table size for a block: at least one entry per base. The first reads of a locus
/// leave some fifteen k-mers per error, and a table half this size loses 6 to 9%.
fn table_bits(bases: usize) -> u32 {
    let bits = log2_floor(bases.max(1)) + u32::from(!bases.is_power_of_two());
    bits.clamp(MIN_TABLE_BITS, MAX_TABLE_BITS)
}

/// Bytes of the table [`encode`] and [`decode`] use for a block of `bases`, which with
/// one byte per base is nearly all of their memory.
#[must_use]
pub fn table_bytes(bases: usize) -> u64 {
    4 << table_bits(bases)
}

// --- range-coder direction ------------------------------------------------------

/// One side of the coder. The encoder writes the `known` outcome; the decoder ignores it
/// and returns what it reads.
trait Coder {
    const ENCODES: bool;
    /// Code a binary event whose probability of `true` is `p / 65536`.
    fn flag(&mut self, p: u32, known: bool) -> bool;
}

impl Coder for Encoder {
    const ENCODES: bool = true;
    #[inline(always)]
    fn flag(&mut self, p: u32, known: bool) -> bool {
        if known {
            self.encode(0, p, 1 << 16);
        } else {
            self.encode(p, (1 << 16) - p, 1 << 16);
        }
        known
    }
}

impl Coder for Decoder<'_> {
    const ENCODES: bool = false;
    #[inline(always)]
    fn flag(&mut self, p: u32, _known: bool) -> bool {
        self.decode_bit(p, 16) == 1
    }
}

// --- the graph --------------------------------------------------------------------

/// How often each base followed a k-mer: four bits per base, the first base lowest.
#[derive(Clone, Copy, Default, PartialEq, Eq)]
struct Counts(u16);

impl Counts {
    #[inline(always)]
    fn of(self, s: usize) -> u32 {
        u32::from(self.0 >> (4 * s)) & 15
    }
    #[inline(always)]
    fn total(self) -> u32 {
        let pairs = (self.0 & 0x0f0f) + ((self.0 >> 4) & 0x0f0f);
        u32::from((pairs + (pairs >> 8)) & 63)
    }
    #[inline(always)]
    fn is_empty(self) -> bool {
        self.0 == 0
    }
    /// The most frequent base, the first of those that tie.
    #[inline(always)]
    fn top(self) -> usize {
        let key = |s: usize| self.of(s) << 2 | (3 - s as u32);
        3 - (key(0).max(key(1)).max(key(2).max(key(3))) & 3) as usize
    }
    #[inline(always)]
    fn add(self, s: usize) -> Self {
        let n = if self.of(s) == 15 {
            (self.0 >> 1) & 0x7777
        } else {
            self.0
        };
        Counts(n + (1 << (4 * s)))
    }
}

/// [`Counts`] by k-mer: buckets of four entries, each a 16-bit check above the counts.
struct Table {
    slots: Vec<u32>,
    shift: u32,
}

const WAYS: usize = 4;

impl Table {
    fn new(bits: u32) -> Result<Self> {
        Ok(Table {
            slots: zeroed(1 << bits)?,
            shift: 64 - (bits - WAYS.trailing_zeros()),
        })
    }

    /// First slot of the bucket of `kmer`, and its check.
    #[inline(always)]
    fn place(&self, kmer: u64) -> (usize, u32) {
        let h = crate::matchcm::mix64(kmer);
        ((h >> self.shift) as usize * WAYS, h as u32 & 0xffff)
    }

    #[inline(always)]
    fn prefetch(&self, kmer: u64) {
        prefetch(self.slots.as_ptr().wrapping_add(self.place(kmer).0));
    }

    #[inline(always)]
    fn find(&self, kmer: u64) -> Counts {
        let (at, check) = self.place(kmer);
        // At most one entry has the check, but for empty ones, which add nothing.
        let hit = self.slots[at..at + WAYS].iter().fold(0, |hit, &e| {
            hit | if e >> 16 == check { e as u16 } else { 0 }
        });
        Counts(hit)
    }

    /// Count base `s` after `kmer`. A new k-mer replaces the rarest of a full bucket, the
    /// oldest of those that tie.
    #[inline(always)]
    fn count(&mut self, kmer: u64, s: usize) {
        let (at, check) = self.place(kmer);
        let bucket = &mut self.slots[at..at + WAYS];
        let (mut rarest, mut least) = (0, u32::MAX);
        for i in 0..WAYS {
            let n = Counts(bucket[i] as u16);
            if bucket[i] >> 16 == check && !n.is_empty() {
                bucket[i] = check << 16 | u32::from(n.add(s).0);
                bucket.swap(i, i.saturating_sub(1));
                return;
            }
            if n.total() <= least {
                (rarest, least) = (i, n.total());
            }
        }
        bucket.copy_within(0..rarest, 1);
        bucket[0] = check << 16 | u32::from(Counts(0).add(s).0);
    }
}

// --- following it -----------------------------------------------------------------

/// Costs of the ways a read and the graph can part, in 1/16 bit. These are part of the
/// format: the decoder has to rank hypotheses as the encoder did.
mod cost {
    pub(super) const SUBSTITUTED: u32 = 80;
    pub(super) const INSERTED: u32 = 96;
    /// The inserted base repeats the one before it.
    pub(super) const INSERTED_REPEAT: u32 = 72;
    pub(super) const DELETED: u32 = 66;
    /// The deleted base repeats the one before it.
    pub(super) const DELETED_REPEAT: u32 = 48;
    pub(super) const DELETED_TWO: u32 = 70;
    /// A base the graph has never seen here is right.
    pub(super) const NOVEL: u32 = 192;
    /// A base after a k-mer the graph does not have.
    pub(super) const UNKNOWN: u32 = 32;
    /// The read is somewhere else in the graph.
    pub(super) const MOVED: u32 = 160;
    /// The same, when the best hypothesis has left the graph.
    pub(super) const MOVED_LOST: u32 = 64;
    /// A hypothesis this much worse than the best is dropped.
    pub(super) const HOPELESS: u32 = 192;
}
/// Most hypotheses kept.
const BEAM: usize = 12;
/// Of the last 16 bases, how many unexpected ones make the coder look elsewhere.
const LOST_MISSES: u32 = 6;
/// Counts below which the graph's favourite may be an error of the first reads.
const UNSURE: u32 = 3;

/// Steps of a path through the graph, above the genome's base in the low two bits.
mod step {
    pub(super) const MATCHED: u8 = 0;
    pub(super) const SUBSTITUTED: u8 = 1 << 2;
    pub(super) const INSERTED: u8 = 2 << 2;
    pub(super) const DELETED: u8 = 3 << 2;
    /// The path goes on from the k-mer the read has.
    pub(super) const MOVED: u8 = 4 << 2;
    pub(super) const KIND: u8 = 7 << 2;
    pub(super) const NONE: u8 = 255;
}

/// Parent of a path's first step.
const ROOT: u32 = u32::MAX;
/// Steps after which a long read is learnt from before its end, to bound the memory.
const MAX_STEPS: usize = 1 << 20;

/// Where the genome may be at.
#[derive(Clone, Copy, Default)]
struct Hypothesis {
    kmer: u64,
    /// In 1/16 bit, above that of the best.
    cost: u32,
    /// Last step of its path.
    step: u32,
    /// What followed `kmer`; empty if the graph does not have it.
    counts: Counts,
    /// The most frequent of these, and what followed the k-mer that makes.
    top: usize,
    next: Counts,
}

/// A hypothesis for after the next base. Its counts are looked up only if it is kept.
#[derive(Clone, Copy)]
struct Candidate {
    kmer: u64,
    cost: u32,
    parent: u32,
    steps: [u8; 3],
}

/// A base to count: the k-mer of the path, that of the read, and whether the read parted
/// from the path here.
#[derive(Clone, Copy)]
struct Vote {
    kmer: u64,
    own: u64,
    base: u8,
    parted: bool,
}

struct Tracker {
    k: usize,
    mask: u64,
    table: Table,
    /// Best first, never empty.
    beam: Vec<Hypothesis>,
    candidates: Vec<Candidate>,
    /// Cost above which a candidate cannot be kept.
    limit: u32,
    parents: Vec<u32>,
    steps: Vec<u8>,
    /// The last k bases of the read.
    own: u64,
    /// Bases of the read so far, and how many of them have been learnt.
    seen: usize,
    learnt: usize,
    /// The path's k-mer and the read's at `learnt`.
    learnt_at: (u64, u64),
    path: Vec<u8>,
    votes: Vec<Vote>,
    log2: &'static [u32; 64],
    /// `2^20 / n`.
    inverse: [u32; 1024],
}

/// `16 * log2(x)` rounded down, for `x < 64`; 0 for 0.
fn log2_table() -> &'static [u32; 64] {
    static TABLE: OnceLock<[u32; 64]> = OnceLock::new();
    TABLE.get_or_init(|| {
        core::array::from_fn(|x| {
            let whole = log2_floor(x.max(1));
            let mut m = ((x.max(1) as u64) << 30) >> whole;
            let mut log = whole;
            for _ in 0..4 {
                m = (m * m) >> 30;
                log = 2 * log + u32::from(m >= 2 << 30);
                m >>= u32::from(m >= 2 << 30);
            }
            log
        })
    })
}

/// `65536 * 2^(-i / 16)`.
const EXP2: [u32; 16] = [
    65536, 62757, 60097, 57549, 55109, 52772, 50535, 48393, 46341, 44376, 42495, 40693, 38968,
    37316, 35734, 34219,
];

impl Tracker {
    fn new(k: usize, bits: u32) -> Result<Self> {
        Ok(Tracker {
            k,
            mask: u64::MAX >> (64 - 2 * k),
            table: Table::new(bits)?,
            beam: Vec::with_capacity(BEAM + 1),
            candidates: Vec::new(),
            limit: 0,
            parents: Vec::new(),
            steps: Vec::new(),
            own: 0,
            seen: 0,
            learnt: 0,
            learnt_at: (0, 0),
            path: Vec::new(),
            votes: Vec::new(),
            log2: log2_table(),
            inverse: core::array::from_fn(|n| (1 << 20) / (n as u32).max(1)),
        })
    }

    fn start_read(&mut self) {
        self.beam.clear();
        self.beam.push(Hypothesis {
            step: ROOT,
            ..Hypothesis::default()
        });
        self.parents.clear();
        self.steps.clear();
        (self.own, self.seen, self.learnt) = (0, 0, 0);
        self.learnt_at = (0, 0);
    }

    #[inline(always)]
    fn add_step(&mut self, parent: u32, step: u8) -> u32 {
        self.parents.push(parent);
        self.steps.push(step);
        (self.steps.len() - 1) as u32
    }

    #[inline(always)]
    fn after(&self, kmer: u64, s: usize) -> u64 {
        (kmer << 2 | s as u64) & self.mask
    }

    /// Fill in what depends on `h.counts`.
    #[inline(always)]
    fn look_ahead(&self, h: &mut Hypothesis) {
        if !h.counts.is_empty() {
            h.top = h.counts.top();
            let kmer = self.after(h.kmer, h.top);
            h.next = self.table.find(kmer);
            self.table.prefetch(self.after(kmer, h.next.top()));
        }
    }

    /// Before a base is coded: if the track may be lost, take in the k-mer the read has.
    #[inline(always)]
    fn relocate(&mut self, misses: u64) {
        let best = self.beam[0];
        let lost = best.counts.is_empty();
        if self.seen < self.k || !(lost || (misses & 0xffff).count_ones() >= LOST_MISSES) {
            return;
        }
        if self.beam.iter().any(|h| h.kmer == self.own) {
            return;
        }
        let counts = self.table.find(self.own);
        if counts.is_empty() {
            return;
        }
        let mut h = Hypothesis {
            kmer: self.own,
            cost: best.cost + if lost { cost::MOVED_LOST } else { cost::MOVED },
            step: self.add_step(best.step, step::MOVED),
            counts,
            ..Hypothesis::default()
        };
        self.look_ahead(&mut h);
        self.beam.push(h);
    }

    /// Weights of the four bases for the next position, 65536 in all but for rounding.
    /// The counts are smoothed towards the graph's favourite, the base after that (it
    /// comes next if this one was deleted) and a repeat of the last base.
    #[inline(always)]
    fn predict(&self) -> [u32; 4] {
        let last = (self.own & 3) as usize;
        let mut p = [0u32; 4];
        let mut sum = 0u32;
        for h in &self.beam {
            let weight = EXP2[(h.cost & 15) as usize] >> (h.cost >> 4).min(31);
            sum += weight;
            if h.counts.is_empty() {
                p = p.map(|x| x + (weight >> 2));
                continue;
            }
            let mut f: [u32; 4] = core::array::from_fn(|s| 1 + 16 * h.counts.of(s));
            f[h.top] += 6;
            f[last] += 2;
            if !h.next.is_empty() {
                f[h.next.top()] += 3;
            }
            // At most 65536 * 2^20 / f.
            let share = u64::from(weight) * u64::from(self.inverse[f.iter().sum::<u32>() as usize]);
            for s in 0..4 {
                p[s] += ((share * u64::from(f[s])) >> 20) as u32;
            }
        }
        if self.beam.len() > 1 {
            let scale = (1u64 << 32) / u64::from(sum);
            p = p.map(|x| ((u64::from(x) * scale) >> 16) as u32);
        }
        p
    }

    #[inline(always)]
    fn consider(&mut self, c: Candidate) {
        if c.cost > self.limit {
            return;
        }
        self.limit = self.limit.min(c.cost + cost::HOPELESS);
        match self.candidates.iter_mut().find(|o| o.kmer == c.kmer) {
            Some(o) if c.cost < o.cost => *o = c,
            Some(_) => {}
            None => self.candidates.push(c),
        }
    }

    /// Move every hypothesis past base `b` of the read.
    #[inline(always)]
    fn advance(&mut self, b: usize) {
        let last = (self.own & 3) as usize;
        self.own = self.after(self.own, b);
        self.seen += 1;
        let matched = step::MATCHED | b as u8;
        // The usual case: one hypothesis, which was right.
        if let [h] = self.beam[..]
            && !h.counts.is_empty()
            && h.top == b
        {
            let mut h = Hypothesis {
                kmer: self.after(h.kmer, b),
                step: self.add_step(h.step, matched),
                counts: h.next,
                ..h
            };
            self.look_ahead(&mut h);
            self.beam[0] = h;
            return;
        }
        self.branch(b, last, matched);
        self.keep_best();
    }

    /// Collect the candidates for after base `b`.
    #[inline(always)]
    fn branch(&mut self, b: usize, last: usize, matched: u8) {
        const NONE: u8 = step::NONE;
        let (log2, mask) = (self.log2, self.mask);
        // Cost of `s` among `n`.
        let share = |n: Counts, s: usize| log2[n.total() as usize] - log2[n.of(s) as usize];
        self.candidates.clear();
        self.limit = u32::MAX;
        for i in 0..self.beam.len() {
            let h = self.beam[i];
            let mut consider = |kmer, cost, steps| {
                self.consider(Candidate {
                    kmer,
                    cost,
                    parent: h.step,
                    steps,
                });
            };
            let after = |kmer: u64, s: usize| (kmer << 2 | s as u64) & mask;
            let straight = after(h.kmer, b);
            if h.counts.is_empty() {
                consider(straight, h.cost + cost::UNKNOWN, [matched, NONE, NONE]);
                continue;
            }
            let c = if h.counts.of(b) > 0 {
                share(h.counts, b)
            } else {
                cost::NOVEL
            };
            consider(straight, h.cost + c, [matched, NONE, NONE]);
            if b == h.top {
                continue;
            }
            for s in (0..4).filter(|&s| s != b) {
                let n = h.counts.of(s);
                if n > 0 && 2 * n >= h.counts.of(h.top) {
                    let c = h.cost + share(h.counts, s) + cost::SUBSTITUTED;
                    consider(
                        after(h.kmer, s),
                        c,
                        [step::SUBSTITUTED | s as u8, NONE, NONE],
                    );
                }
            }
            let c = if b == last {
                cost::INSERTED_REPEAT
            } else {
                cost::INSERTED
            };
            consider(h.kmer, h.cost + c, [step::INSERTED, NONE, NONE]);
            if h.next.is_empty() {
                continue;
            }
            let skipped = h.cost + share(h.counts, h.top);
            let one = after(h.kmer, h.top);
            let first = step::DELETED | h.top as u8;
            if h.next.of(b) > 0 {
                let c = if h.top == (h.kmer & 3) as usize {
                    cost::DELETED_REPEAT
                } else {
                    cost::DELETED
                };
                let c = skipped + c + share(h.next, b);
                consider(after(one, b), c, [first, matched, NONE]);
            }
            if skipped + cost::DELETED_TWO > self.limit {
                continue;
            }
            let second = h.next.top();
            let two = after(one, second);
            let n = self.table.find(two);
            if n.of(b) > 0 {
                let c = skipped + cost::DELETED_TWO + share(h.next, second) + share(n, b);
                self.consider(Candidate {
                    kmer: after(two, b),
                    cost: c,
                    parent: h.step,
                    steps: [first, step::DELETED | second as u8, matched],
                });
            }
        }
    }

    /// Make the cheapest candidates the beam.
    #[inline(always)]
    fn keep_best(&mut self) {
        let mut candidates = std::mem::take(&mut self.candidates);
        // The best few, in order; the first of those that tie comes first.
        for i in 1..candidates.len() {
            let c = candidates[i];
            let mut j = i.min(BEAM);
            if i > BEAM && c.cost >= candidates[BEAM - 1].cost {
                continue;
            }
            while j > 0 && candidates[j - 1].cost > c.cost {
                candidates[j] = candidates[j - 1];
                j -= 1;
            }
            candidates[j] = c;
        }
        let best = candidates[0].cost;
        self.beam.clear();
        for c in candidates.iter().take(BEAM) {
            if c.cost - best > cost::HOPELESS {
                break;
            }
            let mut step = c.parent;
            for &s in c.steps.iter().take_while(|&&s| s != step::NONE) {
                step = self.add_step(step, s);
            }
            self.table.prefetch(c.kmer);
            self.beam.push(Hypothesis {
                kmer: c.kmer,
                cost: c.cost - best,
                step,
                ..Hypothesis::default()
            });
        }
        self.candidates = candidates;
        if self.seen < self.k {
            return;
        }
        // All the first look-ups, then all the second, so that their misses overlap.
        for h in &mut self.beam {
            h.counts = self.table.find(h.kmer);
            h.top = h.counts.top();
            self.table
                .prefetch((h.kmer << 2 | h.top as u64) & self.mask);
        }
        for i in 0..self.beam.len() {
            let mut h = self.beam[i];
            self.look_ahead(&mut h);
            self.beam[i] = h;
        }
    }

    /// Learn from the bases since the last time, the end of `read`, along the path of
    /// the best hypothesis.
    fn learn(&mut self, read: &[u8]) {
        let best = self.beam[0];
        let mut path = std::mem::take(&mut self.path);
        path.clear();
        let mut at = best.step;
        while at != ROOT {
            path.push(self.steps[at as usize]);
            at = self.parents[at as usize];
        }
        let bases = &read[self.learnt..];
        self.count_along(
            path.iter().rev().copied(),
            bases.iter().map(|b| b & 3),
            self.learnt_at,
            self.learnt,
            false,
        );
        // The other strand: the same path backwards.
        self.count_along(
            path.iter().map(|&s| match s & step::KIND {
                step::INSERTED | step::MOVED => s,
                _ => s ^ 3,
            }),
            bases.iter().rev().map(|b| 3 - (b & 3)),
            (0, 0),
            0,
            true,
        );
        self.path = path;
        self.learnt = read.len();
        self.learnt_at = (best.kmer, self.own);
        self.parents.clear();
        self.steps.clear();
        self.beam.truncate(1);
        self.beam[0].step = ROOT;
        self.beam[0].cost = 0;
    }

    /// Count each of the bases `read` after the k-mer that `path` is at. `at` is the
    /// k-mer of the path and that of the read at the start, `known` bases into the read.
    fn count_along(
        &mut self,
        path: impl Iterator<Item = u8>,
        mut read: impl Iterator<Item = u8>,
        (mut kmer, mut own): (u64, u64),
        mut known: usize,
        backwards: bool,
    ) {
        let mut votes = std::mem::take(&mut self.votes);
        votes.clear();
        // The k-mer the next base of the read is counted at. A deletion leaves it.
        let mut before = kmer;
        let mut parted = false;
        for s in path {
            let kind = s & step::KIND;
            if kind == step::DELETED {
                kmer = self.after(kmer, usize::from(s & 3));
                parted = true;
                continue;
            }
            if kind == step::MOVED {
                if !backwards {
                    kmer = own;
                    before = own;
                }
                continue;
            }
            let Some(base) = read.next() else { break };
            if known >= self.k {
                votes.push(Vote {
                    kmer: before,
                    own,
                    base,
                    parted: parted || kind != step::MATCHED,
                });
            }
            own = self.after(own, usize::from(base));
            known += 1;
            parted = false;
            if kind != step::INSERTED {
                kmer = self.after(kmer, usize::from(s & 3));
            }
            before = kmer;
        }
        // Bases left to count at the read's own k-mers as well.
        let mut unsure = 0;
        for (i, v) in votes.iter().enumerate() {
            if let Some(ahead) = votes.get(i + 16) {
                self.table.prefetch(ahead.kmer);
            }
            let base = usize::from(v.base);
            if v.parted {
                let n = self.table.find(v.kmer);
                let top = n.of(n.top());
                if top < UNSURE || 3 * n.of(base) >= top {
                    unsure = self.k + 1;
                }
            }
            self.table.count(v.kmer, base);
            if unsure > 0 {
                unsure -= 1;
                if v.own != v.kmer {
                    self.table.count(v.own, base);
                }
            }
        }
        self.votes = votes;
    }
}

// --- coding a base ------------------------------------------------------------------

/// Lookup tables of the logistic function and of the counter rates.
struct Tables {
    /// 16-bit probability of a logit in `[-2048, 2047]`, 256 to the unit.
    squash: [u16; 4096],
    /// Logit of a 12-bit probability.
    stretch: [i16; 4097],
    /// `65536 / (n + 1.5)`.
    rate: [u32; 1024],
}

impl Tables {
    fn get() -> &'static Tables {
        static TABLES: OnceLock<Tables> = OnceLock::new();
        TABLES.get_or_init(Tables::build)
    }

    /// Only operations that IEEE 754 defines exactly, so every platform builds the same.
    fn build() -> Self {
        /// `exp(1 / 256)`.
        const STEP: f64 = 1.003_913_889_338_347_6;
        let mut odds = [1f64; 2049];
        for i in 1..odds.len() {
            odds[i] = odds[i - 1] * STEP;
        }
        let logistic = |i: usize| {
            let o = odds[i.abs_diff(2048)];
            if i >= 2048 {
                o / (1.0 + o)
            } else {
                1.0 / (1.0 + o)
            }
        };
        let squash = core::array::from_fn(|i| {
            (logistic(i) * 65536.0 + 0.5).clamp(f64::from(P_MIN), f64::from(65536 - P_MIN)) as u16
        });
        // The smallest logit whose 12-bit probability reaches `p`.
        let mut stretch = [2047i16; 4097];
        let mut filled = 0;
        for x in 0..4096usize {
            let p = (logistic(x) * 4096.0 + 0.5).clamp(1.0, 4095.0) as usize;
            while filled <= p {
                stretch[filled] = (x as i32 - 2048) as i16;
                filled += 1;
            }
        }
        Tables {
            squash,
            stretch,
            rate: core::array::from_fn(|n| (131_072 / (2 * n as u32 + 3)).min(65_535)),
        }
    }

    /// Logit of a 12-bit probability.
    #[inline(always)]
    fn stretch(&self, p: u32) -> i32 {
        i32::from(self.stretch[p.min(4096) as usize])
    }

    /// 16-bit probability of a logit within `+-2047`.
    #[inline(always)]
    fn squash(&self, x: i32) -> i32 {
        i32::from(self.squash[(x + 2048) as usize & 4095])
    }
}

/// Decisions per base: is it the likeliest, the second, the third?
const DECISIONS: usize = 3;
/// Context tables, and log2 of the contexts each has per decision.
const TIERS: usize = 4;
const TIER_BITS: [u32; TIERS] = [13, 18, 14, 20];
/// Predictions from frequencies: the graph's, and an order-3 and order-11 model's.
const FREQS: usize = 3;
/// Mixer inputs: those and a constant.
const INPUTS: usize = TIERS + FREQS + 1;
/// Weight sets, averaged, and the contexts that select one of each.
const SETS: usize = 3;
const SET_CONTEXTS: usize = 256;
/// Contexts and interpolation points of the final correction.
const APM_CONTEXTS: usize = 1024;
const APM_POINTS: usize = 33;
/// Weights are Q14 and held within +-4, which keeps the dot product inside `i32`: at
/// most `8 * 2^16 * 2047`.
const MAX_WEIGHT: i32 = 1 << 16;
const LEARNING_SHIFT: u32 = 17;

/// What a decision is predicted from.
struct Context {
    tiers: [usize; TIERS],
    /// Logits.
    freqs: [i32; FREQS],
    sets: [usize; SETS],
    apm: usize,
}

struct Mixer {
    t: &'static Tables,
    /// 22-bit probabilities above 10-bit observation counts.
    tiers: [Vec<u32>; TIERS],
    weights: Vec<[i32; INPUTS]>,
    apm: Vec<u16>,
}

impl Mixer {
    fn new() -> Self {
        let t = Tables::get();
        let mut even = [(1 << 14) / 5; INPUTS];
        even[INPUTS - 1] = 0;
        let map: [u16; APM_POINTS] =
            core::array::from_fn(|i| t.squash((i as i32 * 128 - 2048).clamp(-2047, 2047)) as u16);
        Mixer {
            t,
            tiers: core::array::from_fn(|i| vec![1 << 31; DECISIONS << TIER_BITS[i]]),
            weights: vec![even; SETS * DECISIONS * SET_CONTEXTS],
            apm: map.repeat(DECISIONS * APM_CONTEXTS),
        }
    }

    /// Code decision `d` and learn from it.
    #[inline(always)]
    fn code<C: Coder>(&mut self, io: &mut C, d: usize, c: &Context, known: bool) -> bool {
        let t = self.t;
        let mut x = [256i32; INPUTS];
        let mut slots = [0usize; TIERS];
        for i in 0..TIERS {
            slots[i] = (d << TIER_BITS[i]) + c.tiers[i];
            x[i] = t.stretch(self.tiers[i][slots[i]] >> 20);
        }
        x[TIERS..TIERS + FREQS].copy_from_slice(&c.freqs);

        let rows: [usize; SETS] =
            core::array::from_fn(|s| (s * DECISIONS + d) * SET_CONTEXTS + c.sets[s]);
        let logits = rows.map(|r| {
            let w = &self.weights[r];
            let dot: i32 = (0..INPUTS).map(|i| x[i] * w[i]).sum();
            (dot >> 14).clamp(-2047, 2047)
        });
        let logit = logits.iter().sum::<i32>() / SETS as i32;

        let at = (logit + 2048) as usize;
        let near = (d * APM_CONTEXTS + c.apm) * APM_POINTS + (at >> 7);
        let right = (at & 127) as i32;
        let (a, b) = (i32::from(self.apm[near]), i32::from(self.apm[near + 1]));
        let refined = (a * (128 - right) + b * right) >> 7;
        let p = ((t.squash(logit) + refined) / 2) as u32;
        let bit = io.flag(p.clamp(P_MIN, 65536 - P_MIN), known);

        let one = if bit { 65535 } else { 0 };
        let m = &mut self.apm[near + (right >> 6) as usize];
        *m = (i32::from(*m) + ((one - i32::from(*m)) >> 6)) as u16;
        for s in 0..SETS {
            let err = one - t.squash(logits[s]);
            let w = &mut self.weights[rows[s]];
            for i in 0..INPUTS {
                let step = (err * x[i] + (1 << (LEARNING_SHIFT - 1))) >> LEARNING_SHIFT;
                w[i] = (w[i] + step).clamp(-MAX_WEIGHT, MAX_WEIGHT);
            }
        }
        let goal = if bit { (1i64 << 22) - 1 } else { 0 };
        for i in 0..TIERS {
            let e = &mut self.tiers[i][slots[i]];
            let (p, n) = (i64::from(*e >> 10), *e & 1023);
            let p = p + (((goal - p) * i64::from(t.rate[n as usize])) >> 16);
            *e = (p as u32) << 10 | (n + 1).min(1023);
        }
        bit
    }
}

/// Counts of the bases seen after one context of an order-k model. All start at zero and
/// count as one more.
type Freqs = [u16; 4];

struct OrderK {
    freqs: Vec<Freqs>,
    /// Weight of one base, and the total at which all are halved.
    step: u16,
    max: u32,
}

impl OrderK {
    fn new(k: u32, step: u16, max: u32) -> Result<Self> {
        Ok(OrderK {
            freqs: zeroed(1 << (2 * k))?,
            step,
            max,
        })
    }
    #[inline(always)]
    fn slot(&self, history: u64) -> usize {
        history as usize & (self.freqs.len() - 1)
    }
    #[inline(always)]
    fn at(&self, history: u64) -> [u32; 4] {
        self.freqs[self.slot(history)].map(|x| u32::from(x) + 1)
    }
    /// Fetch what any base after `history` will need.
    #[inline(always)]
    fn prefetch(&self, history: u64) {
        prefetch(self.freqs.as_ptr().wrapping_add(self.slot(history << 2)));
    }
    #[inline(always)]
    fn count(&mut self, history: u64, s: usize) {
        let i = self.slot(history);
        let f = &mut self.freqs[i];
        f[s] += self.step;
        if f.iter().map(|&x| u32::from(x)).sum::<u32>() > self.max {
            *f = f.map(|x| x >> 1);
        }
    }
}

struct Model {
    tracker: Tracker,
    mixer: Mixer,
    short: OrderK,
    long: OrderK,
}

impl Model {
    fn new(k: usize, bits: u32) -> Result<Self> {
        Ok(Model {
            tracker: Tracker::new(k, bits)?,
            mixer: Mixer::new(),
            short: OrderK::new(3, 8, 1 << 14)?,
            long: OrderK::new(11, 16, 1 << 11)?,
        })
    }

    /// Code every base of `bases`, which holds them (two bits each) when encoding and
    /// gets them when decoding.
    #[inline(always)]
    fn run<C: Coder>(&mut self, io: &mut C, lens: &[u32], bases: &mut [u8]) {
        let mut rest = bases;
        for &len in lens {
            let (read, after) = rest.split_at_mut(len as usize);
            rest = after;
            self.tracker.start_read();
            let mut place = Place::default();
            for i in 0..read.len() {
                self.tracker.relocate(place.misses);
                let known = usize::from(read[i] & 3);
                let s = self.base(io, &mut place, known);
                read[i] = s as u8;
                self.tracker.advance(s);
                if self.tracker.steps.len() >= MAX_STEPS {
                    self.tracker.learn(&read[..=i]);
                }
            }
            self.tracker.learn(read);
        }
    }

    #[inline(always)]
    fn base<C: Coder>(&mut self, io: &mut C, at: &mut Place, known: usize) -> usize {
        let graph = self.tracker.predict();
        let beam = &self.tracker.beam;
        // The best hypothesis that is in the graph.
        let h = beam.iter().find(|h| !h.counts.is_empty());
        let on = usize::from(h.is_some());
        let h = h.unwrap_or(&beam[0]);
        let many = beam.len().min(4) - 1;
        let (short, long) = (self.short.at(at.history), self.long.at(at.history));
        let mut left = [graph, short, long].map(|f| f.iter().sum::<u32>().max(1));

        // The largest is the likeliest base not refuted yet, the first of those that tie.
        let score = if on == 1 { graph } else { long };
        let mut keys: [u32; 4] = core::array::from_fn(|s| score[s] << 3 | (7 - s as u32));
        let mut likeliest = move || {
            let s = 7 - (keys[0].max(keys[1]).max(keys[2].max(keys[3])) & 7) as usize;
            keys[s & 3] = 0;
            s & 3
        };

        let last = (at.history & 3) as usize;
        let next = if h.next.is_empty() { 4 } else { h.next.top() };
        let recent = (at.misses & 0xffff).count_ones() as usize;
        let missed = at.misses as usize & 1;
        let genome = if on == 1 { h.kmer } else { at.history };
        // Length of the homopolymer the genome is in.
        let repeats = genome ^ ((genome & 3) * 0x5555_5555_5555_5555);
        let repeats = (repeats.trailing_zeros() as usize / 2).min(7);
        let all = h.counts.total() as usize;

        let mut refuted = 0;
        let mut s = 4;
        for d in 0..DECISIONS {
            let r = likeliest();
            refuted += r;
            let logit = |f: u32, of: u32| self.mixer.t.stretch((f * 4096 / of).clamp(1, 4095));
            let freqs = [
                logit(graph[r], left[0]),
                logit(short[r], left[1]),
                logit(long[r], left[2]),
            ];
            let sure = ((freqs[0] + 2048) >> 7) as usize;
            let count = h.counts.of(r) as usize;
            let others = (all - count).min(7);
            let relation = usize::from(r == last) | usize::from(r == next) << 1;
            let c = Context {
                tiers: [
                    count
                        | others << 4
                        | (recent.min(7) / 2) << 7
                        | relation << 9
                        | on << 11
                        | many.min(1) << 12,
                    genome as usize & 0xfff
                        | r << 12
                        | next.min(3) << 14
                        | on << 16
                        | usize::from(count >= 4) << 17,
                    at.run.min(7)
                        | repeats << 3
                        | relation << 6
                        | missed << 8
                        | (count / 4) << 9
                        | on << 11
                        | others.min(3) << 12,
                    (at.history as usize & 0xfff) << 6
                        | r << 4
                        | (genome as usize & 3) << 1
                        | on
                        | missed << 18
                        | usize::from(count >= 8) << 19,
                ],
                freqs,
                sets: [
                    sure | many << 5 | on << 7,
                    recent.min(15) | on << 4 | relation << 5,
                    count | others << 4 | on << 7,
                ],
                apm: genome as usize & 0xff | r << 8,
            };
            let hit = self.mixer.code(io, d, &c, C::ENCODES && r == known);
            if d == 0 {
                at.misses = at.misses << 1 | u64::from(!hit);
            }
            if hit {
                s = r;
                break;
            }
            for (left, f) in left.iter_mut().zip([&graph, &short, &long]) {
                *left = (*left - f[r]).max(1);
            }
        }
        if s == 4 {
            s = 6 - refuted;
        }

        self.short.count(at.history, s);
        self.long.count(at.history, s);
        at.run = if s == last { at.run + 1 } else { 1 };
        at.history = at.history << 2 | s as u64;
        self.long.prefetch(at.history);
        s
    }
}

/// What is known of a read at the base to be coded.
#[derive(Default)]
struct Place {
    /// The last 32 bases, newest lowest.
    history: u64,
    /// One bit per base, set where the likeliest was wrong, newest lowest.
    misses: u64,
    /// Length of the homopolymer the read is in.
    run: usize,
}

/// [`Model::run`], compiled for AVX2 where the CPU has it. Both give the same bytes.
fn run<C: Coder>(model: &mut Model, io: &mut C, lens: &[u32], bases: &mut [u8]) {
    #[cfg(target_arch = "x86_64")]
    if has_fast_features() {
        // SAFETY: every feature `run_avx2` enables was just detected.
        return unsafe { run_avx2(model, io, lens, bases) };
    }
    model.run(io, lens, bases);
}

#[cfg(target_arch = "x86_64")]
fn has_fast_features() -> bool {
    std::is_x86_feature_detected!("avx2")
        && std::is_x86_feature_detected!("bmi1")
        && std::is_x86_feature_detected!("bmi2")
        && std::is_x86_feature_detected!("lzcnt")
        && std::is_x86_feature_detected!("popcnt")
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
fn run_avx2<C: Coder>(model: &mut Model, io: &mut C, lens: &[u32], bases: &mut [u8]) {
    model.run(io, lens, bases);
}

// --- framing ----------------------------------------------------------------------

/// Encode per-read sequences.
///
/// # Errors
/// [`Error::LengthMismatch`] if `lens` does not sum to `seq.len()`, and
/// [`Error::Malformed`] above [`MAX_BASES`] or if the table cannot be allocated.
pub fn encode(lens: &[u32], seq: &[u8]) -> Result<Vec<u8>> {
    let total: usize = lens.iter().map(|&l| l as usize).sum();
    if total != seq.len() {
        return Err(Error::LengthMismatch {
            lens: total,
            seq: seq.len(),
        });
    }
    if total > MAX_BASES {
        return Err(Error::Malformed("graphcm: too many bases"));
    }
    let bits = table_bits(total);
    let mut out = vec![VERSION, K as u8, bits as u8];
    write_lens(&mut out, lens);
    write_exceptions(&mut out, seq);
    let mut bases: Vec<u8> = seq
        .iter()
        .map(|&b| match BASE_LUT[usize::from(b)] {
            s @ 0..=3 => s,
            _ => 0,
        })
        .collect();
    let mut enc = Encoder::new();
    run(&mut Model::new(K, bits)?, &mut enc, lens, &mut bases);
    out.extend_from_slice(&enc.finish());
    Ok(out)
}

/// Inverse of [`encode`].
///
/// # Errors
/// [`Error::Malformed`] on a truncated or inconsistent stream.
pub fn decode(src: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
    let mut r = ByteReader::new(src);
    if r.u8()? != VERSION {
        return Err(Error::Malformed("graphcm: unsupported version"));
    }
    let (k, bits) = (usize::from(r.u8()?), u32::from(r.u8()?));
    if !(8..=31).contains(&k) || !(MIN_TABLE_BITS..=MAX_TABLE_BITS).contains(&bits) {
        return Err(Error::Malformed("graphcm: parameters out of range"));
    }
    let lens = read_lens(&mut r)?;
    let total = lens
        .iter()
        .try_fold(0usize, |acc, &l| acc.checked_add(l as usize))
        .filter(|&t| t <= MAX_BASES)
        .ok_or(Error::Malformed("graphcm: declared length too large"))?;
    // Every bound is checked before anything is allocated from it.
    if total > (r.rest().len().saturating_add(4)).saturating_mul(MAX_BASES_PER_BYTE) {
        return Err(Error::Malformed(
            "graphcm: declared length exceeds payload capacity",
        ));
    }
    if bits > table_bits(total) {
        return Err(Error::Malformed("graphcm: table exceeds declared length"));
    }
    let exceptions = read_exceptions(&mut r, total)?;
    let mut seq: Vec<u8> = zeroed(total)?;
    run(
        &mut Model::new(k, bits)?,
        &mut Decoder::new(r.rest()),
        &lens,
        &mut seq,
    );
    for b in &mut seq {
        *b = SYM2BASE[usize::from(*b & 3)];
    }
    for (at, run, byte) in exceptions {
        seq[at..at + run].fill(byte);
    }
    Ok((lens, seq))
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    struct Rng(u64);
    impl Rng {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 % n as u64) as usize
        }
    }

    /// `n` reads of `len` bases from both strands of a `genome`-base genome, with an
    /// error every `every` bases or so.
    fn reads(seed: u64, genome: usize, n: usize, len: usize, every: usize) -> (Vec<u32>, Vec<u8>) {
        let mut rng = Rng(seed);
        let g: Vec<u8> = (0..genome).map(|_| b"ACGT"[rng.below(4)]).collect();
        let (mut lens, mut seq) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let a = rng.below(genome - len);
            let mut r = Vec::new();
            for &b in &g[a..a + len] {
                match rng.below(3 * every) {
                    0 => r.push(b"ACGT"[rng.below(4)]),
                    1 => r.extend([b, b"ACGT"[rng.below(4)]]),
                    2 => {}
                    _ => r.push(b),
                }
            }
            if rng.below(2) == 1 {
                r = fqxv_dna::revcomp(&r);
            }
            lens.push(r.len() as u32);
            seq.extend_from_slice(&r);
        }
        (lens, seq)
    }

    fn roundtrip(lens: &[u32], seq: &[u8]) -> usize {
        let coded = encode(lens, seq).unwrap();
        let (l, s) = decode(&coded).unwrap();
        assert_eq!(l, lens);
        assert!(s == seq, "sequence differs");
        coded.len()
    }

    /// The point of the coder: at depth, noisy reads cost little more than their own
    /// errors. At one in ten these are about 0.8 bits a base, and a copy of one earlier
    /// read, with its errors on top, is about twice that.
    #[test]
    fn noisy_reads_cost_about_their_own_errors() {
        let (lens, seq) = reads(7, 20_000, 400, 2_000, 10);
        let graph = roundtrip(&lens, &seq);
        let copy = crate::matchcm::encode(&lens, &seq).unwrap().len();
        assert!(
            graph * 8 < seq.len(),
            "{graph} bytes for {} bases",
            seq.len()
        );
        assert!(graph * 10 < copy * 7, "graph {graph}, copies {copy}");
    }

    #[test]
    fn edge_cases() {
        roundtrip(&[], b"");
        roundtrip(&[0], b"");
        roundtrip(&[0, 3, 0], b"ACN");
        roundtrip(&[5], b"nnnnn");
        roundtrip(&[1; 40], &[b'G'; 40]);
        // Its own reverse complement throughout.
        roundtrip(&[4_000], &b"ACGT".repeat(1_000));
        roundtrip(&[70_000], &vec![b'A'; 70_000]);
        let every_byte: Vec<u8> = (0..=255).collect();
        roundtrip(&[100, 156], &every_byte);
        assert!(matches!(
            encode(&[3], b"AC"),
            Err(Error::LengthMismatch { lens: 3, seq: 2 })
        ));
    }

    /// A read is learnt from in parts once its path is long enough.
    #[test]
    fn a_read_longer_than_its_path_may_be() {
        let mut rng = Rng(3);
        let unit: Vec<u8> = (0..300_000).map(|_| b"ACGT"[rng.below(4)]).collect();
        let mut seq = unit.repeat(5);
        for _ in 0..100_000 {
            let at = rng.below(seq.len());
            seq[at] = b"ACGT"[rng.below(4)];
        }
        roundtrip(&[seq.len() as u32], &seq);
    }

    /// The vectorized build must write and read the same bytes as the portable one.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn avx2_matches_scalar() {
        if !has_fast_features() {
            return;
        }
        let (lens, seq) = reads(11, 5_000, 60, 1_000, 12);
        let mut bases: Vec<u8> = seq.iter().map(|&b| BASE_LUT[usize::from(b)]).collect();
        let bits = table_bits(seq.len());
        let mut fast = Encoder::new();
        run(
            &mut Model::new(K, bits).unwrap(),
            &mut fast,
            &lens,
            &mut bases,
        );
        let mut slow = Encoder::new();
        let mut model = Model::new(K, bits).unwrap();
        model.run(&mut slow, &lens, &mut bases);
        let coded = fast.finish();
        assert!(coded == slow.finish());
        let mut back = vec![0; seq.len()];
        let mut model = Model::new(K, bits).unwrap();
        model.run(&mut Decoder::new(&coded), &lens, &mut back);
        assert!(back == bases);
    }

    /// The tables are part of the format.
    #[test]
    fn tables_do_not_change() {
        let t = Tables::get();
        let sum = |x: &mut dyn Iterator<Item = u64>| {
            x.fold(0u64, |h, v| (h ^ v).wrapping_mul(0x0100_0000_01b3))
        };
        assert_eq!(t.squash[2048], 32768);
        assert_eq!(
            [t.squash[0], t.squash[1024], t.squash[3072], t.squash[4095]],
            [24, 1179, 64357, 65512]
        );
        assert_eq!(
            [t.stretch[1], t.stretch[2048], t.stretch[4095]],
            [-2048, 0, 2026]
        );
        assert_eq!(log2_table()[..8], [0, 0, 16, 25, 32, 37, 41, 44]);
        assert_eq!(
            [
                sum(&mut t.squash.iter().map(|&x| u64::from(x))),
                sum(&mut t.stretch.iter().map(|&x| x as u64)),
            ],
            [10_531_556_285_303_245_188, 124_687_750_602_078_418]
        );
    }

    /// Headers that ask for more than the stream can hold are refused before anything
    /// is allocated.
    #[test]
    fn oversized_claims_are_refused() {
        let header = |p: [u8; 3], lens: &[u32]| {
            let mut s = p.to_vec();
            write_lens(&mut s, lens);
            fqxv_bytes::write_varint(&mut s, 0);
            s.extend_from_slice(&[0; 8]);
            s
        };
        let good = [VERSION, 18, 12];
        assert!(decode(&header(good, &[100])).is_ok());
        assert!(decode(&header(good, &[u32::MAX])).is_err());
        assert!(decode(&header(good, &[1 << 30; 4])).is_err());
        for bad in [
            [2, 18, 12],
            [VERSION, 7, 12],
            [VERSION, 32, 12],
            [VERSION, 18, 11],
            [VERSION, 18, 13],
            [VERSION, 18, 29],
        ] {
            assert!(decode(&header(bad, &[100])).is_err(), "{bad:?}");
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(32))]

        #[test]
        fn roundtrip_reads(
            seed in 1u64..,
            genome in 200usize..5_000,
            n in 1usize..60,
            every in 4usize..200,
        ) {
            let (lens, seq) = reads(seed, genome, n, genome / 3, every);
            roundtrip(&lens, &seq);
        }

        #[test]
        fn roundtrip_arbitrary_bytes(
            parts in proptest::collection::vec(proptest::collection::vec(any::<u8>(), 0..200), 0..30),
        ) {
            let lens: Vec<u32> = parts.iter().map(|p| p.len() as u32).collect();
            roundtrip(&lens, &parts.concat());
        }

        #[test]
        fn decode_never_panics(
            bytes in proptest::collection::vec(any::<u8>(), 0..300),
            flips in proptest::collection::vec((any::<prop::sample::Index>(), any::<u8>()), 1..6),
        ) {
            let _ = decode(&bytes);
            let (lens, seq) = reads(9, 2_000, 12, 500, 12);
            let mut coded = encode(&lens, &seq).unwrap();
            for (at, b) in flips {
                let at = at.index(coded.len());
                coded[at] ^= b;
            }
            let _ = decode(&coded);
            let _ = decode(&coded[..coded.len() / 2]);
        }
    }
}
