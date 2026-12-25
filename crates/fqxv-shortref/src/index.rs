//! K-mer index over the reference.

use rayon::prelude::*;

use crate::kmer::{K, sampled_kmers};
use crate::reference::{PAD, Reference};

/// The table is split by the top hash bits so that shards fill in parallel.
const SHARDS: usize = 256;
/// Most entries sharing a tag along one probe sequence. Highly repeated k-mers cost
/// lookup time and never identify a placement.
const MAX_PER_TAG: usize = 8;
/// Reference bases indexed per round, which bounds the memory for unsorted entries.
const ROUND: usize = 1 << 27;
/// Reference bases per task within a round.
const PIECE: usize = 1 << 20;

/// Open-addressing table from sampled canonical 24-mers to reference positions, at
/// five bytes a slot: a 32-bit position, and a byte holding seven more hash bits and
/// the strand. The k-mer itself is not stored, so a hit is a candidate to verify.
///
/// The contents depend only on the reference and on the sequence of
/// [`add`](Index::add) calls, never on thread count.
#[derive(Debug)]
pub struct Index {
    /// Reference position, or 0 for an empty slot. Position 0 is padding.
    pos: Vec<u32>,
    tag: Vec<u8>,
    /// Slots per shard.
    slots: usize,
    /// Entries per shard.
    used: Vec<usize>,
    sample_bits: u32,
}

#[inline]
fn shard_of(h: u64) -> usize {
    (h >> 56) as usize
}

/// Home slot within a shard of `slots`, from 32 hash bits the shard and the tag do
/// not use.
#[inline]
fn home(h: u64, slots: usize) -> usize {
    ((((h >> 24) & 0xFFFF_FFFF) * slots as u64) >> 32) as usize
}

/// Hash bits kept in the slot. The low bit is left for the strand.
#[inline]
fn tag_of(h: u64) -> u8 {
    (h >> 8) as u8 & 0xFE
}

impl Index {
    /// An empty index that keeps 1 in `2^sample_bits` k-mers.
    #[must_use]
    pub fn new(sample_bits: u32) -> Self {
        let mut ix = Index {
            pos: Vec::new(),
            tag: Vec::new(),
            slots: 0,
            used: Vec::new(),
            sample_bits: sample_bits.min(8),
        };
        ix.reset(256);
        ix
    }

    /// An index of the whole of `rf`.
    #[must_use]
    pub fn build(rf: &Reference, sample_bits: u32) -> Self {
        let mut ix = Self::new(sample_bits);
        ix.add(rf, PAD);
        ix
    }

    /// log2 of the k-mer sampling rate.
    pub(crate) fn sample_bits(&self) -> u32 {
        self.sample_bits
    }

    fn reset(&mut self, slots: usize) {
        // Free the old table before allocating the larger one.
        self.pos = Vec::new();
        self.tag = Vec::new();
        self.pos = vec![0; slots * SHARDS];
        self.tag = vec![0; slots * SHARDS];
        self.used = vec![0; SHARDS];
        self.slots = slots;
    }

    /// Index the reference from position `from` to its end. `from` must be the end
    /// of the sequence indexed so far, or [`PAD`] for an empty index.
    pub fn add(&mut self, rf: &Reference, from: usize) {
        let from = from.max(PAD);
        let expected = (rf.end().saturating_sub(from) >> self.sample_bits) * 21 / 20 + 20_000;
        let need = self.used.iter().sum::<usize>() + expected;
        // Keep the load at or below 3/4, growing by at least a quarter.
        if need * 4 > self.pos.len() * 3 {
            self.reset((need * 4 / 3).max(self.pos.len() * 5 / 4).div_ceil(SHARDS));
            self.fill(rf, PAD);
        } else {
            self.fill(rf, from);
        }
    }

    fn fill(&mut self, rf: &Reference, from: usize) {
        let (end, slots, sample_bits) = (rf.end(), self.slots, self.sample_bits);
        let mut start = from;
        while start < end {
            let stop = (start + ROUND).min(end);
            let pieces: Vec<Vec<Vec<(u64, u64)>>> = (start..stop)
                .into_par_iter()
                .step_by(PIECE)
                .map(|a| {
                    let mut by_shard = vec![Vec::new(); SHARDS];
                    let mut bases = Vec::new();
                    // Overlap the next piece so no k-mer is missed at the seam.
                    let e = (a.saturating_add(PIECE).min(stop) + K - 1).min(end);
                    rf.seq.unpack_into(a, e - a, &mut bases);
                    sampled_kmers(&bases, sample_bits, |i, h, rev| {
                        by_shard[shard_of(h)].push((h, (a + i) as u64 * 2 + u64::from(rev)));
                    });
                    by_shard
                })
                .collect();
            self.pos
                .par_chunks_mut(slots)
                .zip(self.tag.par_chunks_mut(slots))
                .zip(self.used.par_iter_mut())
                .enumerate()
                .for_each(|(shard, ((pos, tag), used))| {
                    for &(h, at) in pieces.iter().flat_map(|p| &p[shard]) {
                        // A probe ends at an empty slot, so one must remain.
                        if *used + 1 >= slots {
                            break;
                        }
                        let t = tag_of(h);
                        let mut i = home(h, slots);
                        let mut same = 0;
                        while pos[i] != 0 && same < MAX_PER_TAG {
                            same += usize::from(tag[i] & 0xFE == t);
                            i = if i + 1 == slots { 0 } else { i + 1 };
                        }
                        if pos[i] == 0 && same < MAX_PER_TAG {
                            pos[i] = (at >> 1) as u32;
                            tag[i] = t | (at & 1) as u8;
                            *used += 1;
                        }
                    }
                });
            start = stop;
        }
    }

    /// Hint the home slot of `h` into cache.
    #[inline]
    pub(crate) fn prefetch(&self, h: u64) {
        let i = shard_of(h) * self.slots + home(h, self.slots);
        fqxv_range::prefetch(self.pos.as_ptr().wrapping_add(i));
        fqxv_range::prefetch(self.tag.as_ptr().wrapping_add(i));
    }

    /// Call `f(position, reversed)` for every entry that may be the k-mer hashed to
    /// `h`.
    #[inline]
    pub(crate) fn lookup(&self, h: u64, mut f: impl FnMut(usize, bool)) {
        let base = shard_of(h) * self.slots;
        let pos = &self.pos[base..base + self.slots];
        let tag = &self.tag[base..base + self.slots];
        let t = tag_of(h);
        let mut i = home(h, self.slots);
        while pos[i] != 0 {
            if tag[i] & 0xFE == t {
                f(pos[i] as usize, tag[i] & 1 == 1);
            }
            i = if i + 1 == self.slots { 0 } else { i + 1 };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::random_bases;

    #[test]
    fn finds_every_sampled_kmer() {
        let g = random_bases(50_000, 7);
        let rf = Reference::from_bases(&g).unwrap();
        let ix = Index::build(&rf, 2);
        let mut n = 0;
        sampled_kmers(&g, 2, |i, h, rev| {
            let mut found = false;
            ix.lookup(h, |p, r| found |= (p, r) == (PAD + i, rev));
            assert!(found, "k-mer at {i}");
            n += 1;
        });
        assert!(n > 10_000);
    }

    #[test]
    fn repeats_are_capped_and_terminate() {
        let rf = Reference::from_bases(&b"ACGGT".repeat(20_000)).unwrap();
        let ix = Index::build(&rf, 0);
        assert!(ix.used.iter().sum::<usize>() <= 5 * MAX_PER_TAG);
        sampled_kmers(&b"ACGGT".repeat(10), 0, |_, h, _| ix.lookup(h, |_, _| {}));
    }

    #[test]
    fn growing_in_steps_finds_the_same_kmers() {
        let g = random_bases(600_000, 11);
        let mut rf = Reference::new();
        let mut ix = Index::new(3);
        for part in g.chunks(150_000) {
            let from = rf.end();
            rf.open();
            rf.seq.extend_bases(part);
            rf.close();
            ix.add(&rf, from);
        }
        let mut missing = 0;
        sampled_kmers(&g, 3, |i, h, rev| {
            let mut found = false;
            ix.lookup(h, |p, r| found |= (p, r) == (PAD + i, rev));
            missing += usize::from(!found);
        });
        // Only k-mers spanning two parts may be absent.
        assert!(missing <= 3 * (K - 1), "{missing} missing");
    }
}
