//! Coverage of the reference by one chunk's reads, which makes free-standing
//! positions cheaper to code where coverage is uneven.

use std::sync::Arc;

use fqxv_dna::{SYM2BASE, code_strict};
use fqxv_range::wide::{Decoder, Encoder};
use rayon::prelude::*;

use crate::align::Alignment;
use crate::model::{Coder, Tree};
use crate::reads::Reads;
use crate::reference::Reference;
use crate::slice::free_positions;
use crate::tail::Templates;
use crate::{Error, Result};

/// Weights sum to `2^TOTAL_BITS`.
const TOTAL_BITS: u32 = fqxv_range::wide::MAX_INTERVAL_BITS;
/// Bins are `2^MIN_SHIFT` to `2^MAX_SHIFT` bases wide.
const MIN_SHIFT: u32 = 9;
const MAX_SHIFT: u32 = 24;
/// Aim for this many reads a bin, so that the histogram itself stays small.
const READS_PER_BIN: usize = 48;
/// Counts are kept to half a bit: level 0 is an empty bin and level `q` stands for
/// `2^((q - 1) / 2)` reads.
const LEVELS: usize = 64;

/// A quantized histogram of read positions over the reference, and the coder for
/// positions it implies.
#[derive(Debug, Clone)]
pub struct Histogram {
    shift: u32,
    levels: Vec<u8>,
    /// Start of each bin's interval, and the total.
    cum: Vec<u32>,
    /// Whether the chunk's spots are in order of position. See
    /// [`Histogram::of_sorted`].
    sorted: bool,
    /// What follows the inserts of reads that run past theirs.
    pub(crate) tails: Option<Arc<Templates>>,
}

/// Set in the first byte if the reads are coded with regard to their tails.
const TAILS: u8 = 0x40;
/// Set in the first byte of a stored histogram if the chunk's spots are sorted.
const SORTED: u8 = 0x80;

impl Histogram {
    /// Bins needed for a reference of `len` bases.
    fn bins(len: usize, shift: u32) -> usize {
        (len >> shift) + 1
    }

    /// Bin width for a chunk of `reads` reads.
    fn shift_for(len: usize, reads: usize) -> u32 {
        (MIN_SHIFT..MAX_SHIFT)
            .find(|&s| (len >> s).saturating_mul(READS_PER_BIN) <= reads)
            .unwrap_or(MAX_SHIFT)
    }

    /// The coverage of `rf` by a batch of reads.
    ///
    /// # Panics
    /// If there is not one alignment for each read.
    #[must_use]
    pub fn of(rf: &Reference, reads: &Reads, alignments: &[Alignment]) -> Self {
        assert_eq!(reads.len(), alignments.len());
        let positions: Vec<u32> = (0..reads.spots())
            .into_par_iter()
            .with_min_len(4096)
            .flat_map_iter(|i| free_positions(reads, alignments, i, false))
            .collect();
        Histogram {
            tails: reads.tails.as_ref().map(|t| Arc::clone(&t.templates)),
            ..Self::build(rf, reads.len(), positions.into_iter())
        }
    }

    /// As [`Histogram::of`], for a batch whose spots will be coded in order of
    /// position. Every slice coded with it stores the first position of a spot as the
    /// distance from the spot before, so the histogram leaves those out.
    ///
    /// # Panics
    /// If there is not one alignment for each read.
    #[must_use]
    pub fn of_sorted(rf: &Reference, reads: &Reads, alignments: &[Alignment]) -> Self {
        assert_eq!(reads.len(), alignments.len());
        let positions: Vec<u32> = (0..reads.spots())
            .into_par_iter()
            .with_min_len(4096)
            .flat_map_iter(|i| free_positions(reads, alignments, i, true))
            .collect();
        let hist = Self::build(rf, positions.len(), positions.into_iter());
        Histogram {
            sorted: true,
            tails: reads.tails.as_ref().map(|t| Arc::clone(&t.templates)),
            ..hist
        }
    }

    /// Whether spots are coded in order of position.
    pub(crate) fn sorted(&self) -> bool {
        self.sorted
    }

    /// Count `positions` over the reference. `reads` sets the resolution.
    fn build(rf: &Reference, reads: usize, positions: impl Iterator<Item = u32>) -> Self {
        let shift = Self::shift_for(rf.len(), reads);
        let mut counts = vec![0u32; Self::bins(rf.len(), shift)];
        for p in positions {
            counts[p as usize >> shift] += 1;
        }
        Self::from_levels(shift, counts.into_iter().map(level_of).collect())
    }

    /// `levels` holds at least one entry and at most `2^(32 - MIN_SHIFT) + 1`, each
    /// below [`LEVELS`].
    fn from_levels(shift: u32, levels: Vec<u8>) -> Self {
        let sum: u64 = levels.iter().map(|&q| weight(q)).sum();
        // Every bin keeps a frequency of at least one so that any position can be
        // coded. The rest of the total is shared out by weight.
        let spare = (1u64 << TOTAL_BITS) - levels.len() as u64;
        let mut freq = [0u32; LEVELS];
        for (q, f) in freq.iter_mut().enumerate() {
            let share = u128::from(weight(q as u8)) * u128::from(spare) / u128::from(sum);
            // A level that no bin has may exceed the whole total. It is never used.
            *f = 1 + share.min(u128::from(spare)) as u32;
        }
        let mut cum = Vec::with_capacity(levels.len() + 1);
        let mut c = 0u32;
        for &q in &levels {
            cum.push(c);
            c += freq[q as usize];
        }
        // Rounding leaves a little over; the last bin takes it.
        cum.push(1 << TOTAL_BITS);
        Histogram {
            shift,
            levels,
            cum,
            sorted: false,
            tails: None,
        }
    }

    /// Serialize.
    #[must_use]
    pub fn encode(&self) -> Vec<u8> {
        let mut e = Encoder::new();
        let sorted = if self.sorted { SORTED } else { 0 };
        let tails = if self.tails.is_some() { TAILS } else { 0 };
        e.raw(u64::from(self.shift | u32::from(sorted | tails)), 8);
        if let Some(t) = &self.tails {
            e.raw(u64::from(t.overlap), 8);
            for &l in &t.leads {
                e.raw(u64::from(l), 8);
            }
            for t in &t.of {
                e.raw(t.len() as u64, 8);
                for &b in t {
                    e.raw(u64::from(code_strict(b) & 3), 2);
                }
            }
        }
        code_levels(&mut e, self.levels.len(), |i| self.levels[i], |_| Ok(()))
            .expect("encoding does not fail");
        e.finish()
    }

    /// Read back a histogram for a reference of `rf`'s length.
    ///
    /// # Errors
    /// If the histogram is damaged or belongs to another reference.
    pub fn decode(src: &[u8], rf: &Reference) -> Result<Self> {
        const BAD: Error = Error::Malformed("bad coverage histogram");
        let mut d = Decoder::new(src);
        let head = d.raw(8) as u8;
        let (shift, sorted) = (u32::from(head & !(SORTED | TAILS)), head & SORTED != 0);
        let mut tails = None;
        if head & TAILS != 0 {
            let mut t = Templates {
                overlap: d.raw(8) != 0,
                ..Templates::default()
            };
            for l in &mut t.leads {
                *l = d.raw(8) as u8;
            }
            for t in &mut t.of {
                for _ in 0..d.raw(8) {
                    t.push(SYM2BASE[d.raw(2) as usize & 3]);
                }
            }
            tails = Some(Arc::new(t));
        }
        if !(MIN_SHIFT..=MAX_SHIFT).contains(&shift) {
            return Err(BAD);
        }
        let n = Self::bins(rf.len(), shift);
        let levels = code_levels(
            &mut d,
            n,
            |_| 0,
            |d| if d.overrun() { Err(BAD) } else { Ok(()) },
        )?;
        if !d.finished() {
            return Err(BAD);
        }
        Ok(Histogram {
            sorted,
            tails,
            ..Self::from_levels(shift, levels)
        })
    }

    /// Whether the histogram covers a reference of this length.
    pub(crate) fn fits(&self, rf: &Reference) -> bool {
        self.levels.len() == Self::bins(rf.len(), self.shift)
    }

    /// Code a position. A decoded one may lie past the end of the reference.
    #[inline]
    pub(crate) fn code_position<C: Coder>(&self, c: &mut C, pos: u32) -> u64 {
        let at = |b: usize| (self.cum[b], self.cum[b + 1] - self.cum[b]);
        let mut bin = (pos as usize >> self.shift).min(self.levels.len() - 1);
        c.interval(at(bin), TOTAL_BITS, |t| {
            bin = self.cum.partition_point(|&x| x <= t) - 1;
            at(bin)
        });
        let low = c.raw(u64::from(pos) & ((1 << self.shift) - 1), self.shift);
        (bin as u64) << self.shift | low
    }
}

/// Code `n` levels, each given the one before. `check` can stop a decoder early.
fn code_levels<C: Coder>(
    c: &mut C,
    n: usize,
    level: impl Fn(usize) -> u8,
    check: impl Fn(&C) -> Result<()>,
) -> Result<Vec<u8>> {
    let mut models = vec![Tree::new(LEVELS.ilog2()); LEVELS];
    let mut out = Vec::new();
    let mut last = 0usize;
    for i in 0..n {
        if i % 1024 == 0 {
            check(c)?;
        }
        let q = models[last].code(c, u32::from(level(i))) as u8;
        out.push(q);
        last = q as usize;
    }
    Ok(out)
}

/// `16 * 2^((q - 1) / 2)`, rounded, and 1 for an empty bin.
fn weight(q: u8) -> u64 {
    /// `2^0.5` in 32-bit fixed point.
    const SQRT2: u64 = 6_074_001_000;
    match q {
        0 => 1,
        q if q % 2 == 1 => 16 << (q / 2),
        q => (SQRT2 << (q / 2 - 1)) >> 28,
    }
}

/// The level nearest `count` on a logarithmic scale: `round(1 + 2 log2(count))`.
fn level_of(count: u32) -> u8 {
    if count == 0 {
        return 0;
    }
    // round(2 log2 c) = floor(log2(c^2 * 2^0.5)).
    let x = u128::from(count) * u128::from(count) * 92_682; // 2^0.5 in 16 bits
    ((x >> 16).max(1).ilog2() + 1).min(LEVELS as u32 - 1) as u8
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::PAD;
    use proptest::prelude::*;

    #[test]
    fn levels_are_monotone_and_near_the_count() {
        assert_eq!([0, 1, 2, 3, 4].map(level_of), [0, 1, 3, 4, 5]);
        let mut last = 0;
        for c in 1..5000u32 {
            let q = level_of(c);
            assert!(q >= last);
            last = q;
            // Half a level is a factor of 2^0.25.
            let ratio = weight(q) * 1000 / (16 * u64::from(c));
            assert!((830..1200).contains(&ratio), "{c}: {ratio}");
        }
        assert_eq!(level_of(u32::MAX), LEVELS as u8 - 1);
        assert!((1..LEVELS as u8).all(|q| weight(q) > weight(q - 1)));
    }

    #[test]
    fn extreme_levels_keep_every_bin_codable() {
        for v in [vec![63u8; 1 << 14], vec![0; 1 << 14], {
            let mut v = vec![0u8; 1 << 14];
            v[5] = 63;
            v
        }] {
            let h = Histogram::from_levels(9, v);
            assert!(h.cum.windows(2).all(|w| w[0] < w[1]));
        }
    }

    proptest! {
        #[test]
        fn round_trips(
            n in 1usize..200_000,
            pos in proptest::collection::vec(any::<u32>(), 0..300),
            reads in 0usize..100_000,
        ) {
            let rf = Reference::from_bases(&vec![b'C'; n]).unwrap();
            let pos: Vec<u32> = pos.iter().map(|p| p % rf.len() as u32).collect();
            let h = Histogram::build(&rf, reads, pos.iter().copied());
            let bytes = h.encode();
            let back = Histogram::decode(&bytes, &rf).unwrap();
            prop_assert_eq!(&back.cum, &h.cum);
            prop_assert!(back.fits(&rf));
            let mut e = Encoder::new();
            for &p in &pos {
                h.code_position(&mut e, p);
            }
            let bytes = e.finish();
            let mut d = Decoder::new(&bytes);
            for &p in &pos {
                prop_assert_eq!(back.code_position(&mut d, 0), u64::from(p));
            }
        }

        #[test]
        fn garbage_never_panics(src: Vec<u8>, n in 0usize..5000) {
            let rf = Reference::from_bases(&vec![b'C'; n * PAD]).unwrap();
            let _ = Histogram::decode(&src, &rf);
        }
    }
}
