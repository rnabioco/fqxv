//! How much of what short reads hold is new, as more of them are read: what
//! [`estimate_compressed`](super::estimate_compressed) needs to tell how a shared
//! reference grows with the size of a file.
//!
//! One k-mer in [`SAMPLING`] is kept, chosen by its hash, so that every copy of a k-mer
//! is kept or none. A read most of whose kept k-mers have not been seen before adds its
//! bases to the content; one that mostly repeats earlier reads adds nothing. A single
//! sequencing error spoils too few of a read's k-mers to make it look new.

use std::collections::HashSet;
use std::hash::{BuildHasherDefault, Hasher};

use rayon::prelude::*;

use super::REORDER_MAX_MEAN_LEN;

/// Length of the k-mers.
const K: usize = 21;
/// log2 of how many k-mers there are for each that is kept.
const SAMPLING: u32 = 4;
/// Bases of a long read that are judged together.
const PIECE: usize = 150;

/// The keys are hashes already.
#[derive(Default)]
struct Identity(u64);

impl Hasher for Identity {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, _: &[u8]) {
        unreachable!("only u64 keys");
    }

    fn write_u64(&mut self, n: u64) {
        // The low bits pick the bucket, and the high ones were used to sample.
        self.0 = n.rotate_left(32);
    }
}

/// Reads and bases so far, and the bases of those that were new.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Depth {
    pub(super) reads: u64,
    pub(super) bases: u64,
    pub(super) new: u64,
}

#[derive(Default)]
pub(super) struct Sketch {
    seen: HashSet<u64, BuildHasherDefault<Identity>>,
    total: Depth,
    /// The counts after every batch.
    marks: Vec<Depth>,
}

/// Append the kept hashes of a read's k-mers, on whichever strand, to `out`.
fn hashes(read: &[u8], out: &mut Vec<u64>) {
    let mask = (1u64 << (2 * K)) - 1;
    let (mut fwd, mut rev, mut valid) = (0u64, 0u64, 0usize);
    for &b in read {
        let sym = fqxv_dna::code_fold(b);
        if sym == fqxv_dna::NON_ACGT {
            valid = 0;
            continue;
        }
        let sym = u64::from(sym);
        fwd = ((fwd << 2) | sym) & mask;
        rev = (rev >> 2) | ((3 - sym) << (2 * (K - 1)));
        valid += 1;
        if valid < K {
            continue;
        }
        // The finalizer of SplitMix64.
        let mut h = fwd.min(rev);
        h = (h ^ (h >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        h = (h ^ (h >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        h ^= h >> 31;
        if h >> (64 - SAMPLING) == 0 {
            out.push(h);
        }
    }
}

impl Sketch {
    /// Add reads, in file order: `lens` cuts `seq` into them.
    pub(super) fn add(&mut self, lens: &[u32], seq: &[u8]) {
        let mut at = 0;
        let mut reads: Vec<&[u8]> = Vec::with_capacity(lens.len());
        for &l in lens {
            let read = &seq[at..at + l as usize];
            at += l as usize;
            // A long read overlaps others in part, so it is judged a piece at a time.
            if read.len() as u64 > REORDER_MAX_MEAN_LEN {
                reads.extend(read.chunks(PIECE));
            } else {
                reads.push(read);
            }
        }
        let kept: Vec<Vec<u64>> = reads
            .par_iter()
            .map(|read| {
                let mut out = Vec::new();
                hashes(read, &mut out);
                out
            })
            .collect();
        for (read, kept) in reads.iter().zip(&kept) {
            let mut unseen = 0;
            for &h in kept {
                unseen += usize::from(self.seen.insert(h));
            }
            // A read with no k-mer to show says nothing either way.
            if kept.is_empty() {
                continue;
            }
            self.total.reads += 1;
            self.total.bases += read.len() as u64;
            if 2 * unseen > kept.len() {
                self.total.new += read.len() as u64;
            }
        }
        self.marks.push(self.total);
    }

    /// Drop the k-mers, which take far more memory than the counts, once all reads are
    /// added.
    pub(super) fn finish(&mut self) {
        self.seen = HashSet::default();
    }

    /// The counts after batch `i`.
    pub(super) fn mark(&self, i: usize) -> Depth {
        self.marks.get(i).copied().unwrap_or(self.total)
    }

    /// Batches added.
    pub(super) fn batches(&self) -> usize {
        self.marks.len()
    }

    /// New bases after `reads` reads, interpolating between batches.
    fn new_at(&self, reads: f64) -> f64 {
        let mut last = Depth::default();
        for &m in &self.marks {
            if m.reads as f64 >= reads {
                let span = (m.reads - last.reads).max(1) as f64;
                let part = (reads - last.reads as f64) / span;
                return last.new as f64 + part * (m.new - last.new) as f64;
            }
            last = m;
        }
        last.new as f64
    }

    /// New bases that a file of `reads` reads is expected to hold, at least as many as
    /// were seen.
    ///
    /// The share of new bases `q` falls as reads come in. Past the reads looked at, it
    /// goes on falling exponentially, at the rate seen over their second half against
    /// the quarter before. For reads spread evenly over a genome that is how the share
    /// falls (Lander and Waterman), and the content levels off near the genome's size.
    pub(super) fn new_bases(&self, bases: f64) -> f64 {
        // As many reads as the file has, were they like those looked at.
        let reads = bases * self.total.reads as f64 / self.total.bases.max(1) as f64;
        let seen = self.total.reads as f64;
        if reads <= seen || seen == 0.0 {
            return self.new_at(reads);
        }
        let (quarter, half, all) = (
            self.new_at(seen / 4.0),
            self.new_at(seen / 2.0),
            self.total.new as f64,
        );
        let per_read = self.total.bases as f64 / seen;
        let early = (half - quarter) / (seen / 4.0 * per_read);
        let late = (all - half) / (seen / 2.0 * per_read);
        if late <= 0.0 {
            return all;
        }
        // The rate per `seen` reads, from the shares at the middles of the two spans,
        // which are 3/8 of them apart.
        let rate = ((early / late).ln() / 0.375).clamp(MIN_RATE, MAX_RATE);
        let now = late * (-rate / 4.0).exp();
        let more = (reads / seen - 1.0) * rate;
        all + now * per_read * seen * (1.0 - (-more).exp()) / rate
    }
}

/// Bounds on how fast the share of new bases falls, per as many reads again as were
/// looked at. The lower one keeps a short or noisy run from reading as new for ever.
const MIN_RATE: f64 = 0.2;
const MAX_RATE: f64 = 4.0;

#[cfg(test)]
mod tests {
    use super::*;

    /// Reads of 100 bases spread over a genome: the content of many is about its size.
    #[test]
    fn content_levels_off_near_the_genome() {
        let mut state = 1u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            state >> 33
        };
        let genome: Vec<u8> = (0..1 << 20).map(|_| b"ACGT"[next() as usize & 3]).collect();
        let mut sketch = Sketch::default();
        // Half of one time over the genome.
        for _ in 0..8 {
            let mut seq = Vec::new();
            for _ in 0..656 {
                let at = next() as usize % (genome.len() - 100);
                seq.extend_from_slice(&genome[at..at + 100]);
            }
            sketch.add(&[100; 656], &seq);
        }
        let seen = sketch.mark(7).new as f64;
        let deep = sketch.new_bases(30.0 * genome.len() as f64);
        assert!(deep > 1.5 * seen, "{deep} from {seen}");
        assert!((0.6..1.5).contains(&(deep / genome.len() as f64)), "{deep}");
    }
}
