//! Sequence held at two bits a base while it waits to be coded.

use fqxv_dna::is_acgt;
use fqxv_shortref::PackedSeq;
use rayon::prelude::*;
use std::borrow::Cow;
use std::ops::Range;

/// Bases one task looks at.
const PIECE: usize = 1 << 20;

/// Bases of any kind, packed if nearly all of them are A/C/G/T.
#[derive(Debug)]
pub(crate) enum PackedBases {
    Packed {
        seq: PackedSeq,
        /// Runs of one other byte: where each starts, its length and the byte.
        other: Vec<(u32, u32, u8)>,
    },
    /// The bytes themselves, where runs would take more.
    Raw(Vec<u8>),
}

impl Default for PackedBases {
    fn default() -> Self {
        PackedBases::Raw(Vec::new())
    }
}

impl PackedBases {
    pub(crate) fn new(seq: Vec<u8>) -> Self {
        Self::pack(&seq).unwrap_or(Self::Raw(seq))
    }

    fn pack(seq: &[u8]) -> Option<Self> {
        let most = seq.len() / 4 / size_of::<(u32, u32, u8)>();
        if u32::try_from(seq.len()).is_err() {
            return None;
        }
        let mut other: Vec<(u32, u32, u8)> = Vec::new();
        let mut at = 0;
        for run in seq.chunk_by(|&a, &b| a == b || (is_acgt(a) && is_acgt(b))) {
            if !is_acgt(run[0]) {
                if other.len() == most {
                    return None;
                }
                other.push((at as u32, run.len() as u32, run[0]));
            }
            at += run.len();
        }
        Some(Self::Packed {
            seq: PackedSeq::from_bases(seq),
            other,
        })
    }

    /// [`PackedBases::new`], by many threads.
    pub(crate) fn new_parallel(seq: Vec<u8>) -> Self {
        let most = seq.len() / 4 / size_of::<(u32, u32, u8)>();
        if u32::try_from(seq.len()).is_err() {
            return Self::Raw(seq);
        }
        let runs = |(k, piece): (usize, &[u8])| {
            let mut runs: Vec<(u32, u32, u8)> = Vec::new();
            for (i, &b) in piece.iter().enumerate().filter(|b| !is_acgt(*b.1)) {
                push_run(&mut runs, ((k * PIECE + i) as u32, 1, b));
            }
            runs
        };
        let pieces: Vec<_> = seq.par_chunks(PIECE).enumerate().map(runs).collect();
        let mut other = Vec::new();
        for run in pieces.into_iter().flatten() {
            push_run(&mut other, run);
            if other.len() > most {
                return Self::Raw(seq);
            }
        }
        Self::Packed {
            seq: PackedSeq::from_bases_parallel(&seq),
            other,
        }
    }

    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Packed { seq, .. } => seq.len(),
            Self::Raw(seq) => seq.len(),
        }
    }

    /// About how many bytes this takes. The same bases give the same number anywhere.
    pub(crate) fn size(&self) -> usize {
        match self {
            Self::Packed { seq, other } => {
                seq.len() / 4 + other.len() * size_of::<(u32, u32, u8)>()
            }
            Self::Raw(seq) => seq.len(),
        }
    }

    /// The bases, copied only if they are packed.
    pub(crate) fn bases(&self) -> Cow<'_, [u8]> {
        match self {
            Self::Packed { .. } => Cow::Owned(self.to_vec()),
            Self::Raw(seq) => Cow::Borrowed(seq),
        }
    }

    /// Write the bases to `out`, which is exactly as long.
    pub(crate) fn unpack(&self, out: &mut [u8]) {
        let (seq, other) = match self {
            Self::Packed { seq, other } => (seq, other),
            Self::Raw(seq) => return out.copy_from_slice(seq),
        };
        const STEP: usize = 1 << 14;
        let mut piece = Vec::new();
        for (k, out) in out.chunks_mut(STEP).enumerate() {
            piece.clear();
            seq.unpack_into(k * STEP, out.len(), &mut piece);
            out.copy_from_slice(&piece);
        }
        for &(start, n, b) in other {
            out[start as usize..][..n as usize].fill(b);
        }
    }

    /// Append the bases at `at` to `out`.
    pub(crate) fn extend_into(&self, at: Range<usize>, out: &mut Vec<u8>) {
        let (seq, other) = match self {
            Self::Packed { seq, other } => (seq, other),
            Self::Raw(seq) => return out.extend_from_slice(&seq[at]),
        };
        let from = out.len();
        seq.unpack_into(at.start, at.len(), out);
        let first = other.partition_point(|&(start, n, _)| (start + n) as usize <= at.start);
        for &(start, n, b) in &other[first..] {
            let run = (start as usize).max(at.start)..((start + n) as usize).min(at.end);
            if run.is_empty() {
                break;
            }
            out[from..][run.start - at.start..run.end - at.start].fill(b);
        }
    }

    pub(crate) fn to_vec(&self) -> Vec<u8> {
        let mut out = vec![0; self.len()];
        self.unpack(&mut out);
        out
    }
}

/// Append a run, joining it to the last if they touch and hold the same byte.
fn push_run(runs: &mut Vec<(u32, u32, u8)>, (start, n, b): (u32, u32, u8)) {
    match runs.last_mut() {
        Some(r) if r.0 + r.1 == start && r.2 == b => r.1 += n,
        _ => runs.push((start, n, b)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn any_bytes_come_back(
            runs in proptest::collection::vec((
                prop_oneof![9 => prop::sample::select(&b"ACGT"[..]), 1 => any::<u8>()],
                1usize..60,
            ), 0..600),
            ends in any::<[prop::sample::Index; 2]>(),
        ) {
            let seq: Vec<u8> = runs.iter().flat_map(|&(b, n)| vec![b; n]).collect();
            let packed = PackedBases::new(seq.clone());
            prop_assert_eq!(packed.len(), seq.len());
            prop_assert!(packed.size() <= seq.len());
            prop_assert_eq!(&packed.to_vec(), &seq);
            prop_assert_eq!(&PackedBases::new_parallel(seq.clone()).to_vec(), &seq);
            let mut ends = ends.map(|e| e.index(seq.len() + 1));
            ends.sort_unstable();
            let mut part = b"before".to_vec();
            packed.extend_into(ends[0]..ends[1], &mut part);
            prop_assert_eq!(&part[..6], b"before");
            prop_assert_eq!(&part[6..], &seq[ends[0]..ends[1]]);
        }
    }

    #[test]
    fn many_threads_pack_as_one_does() {
        // Runs of other bytes across the ends of the pieces, and too many of them.
        let mut seq = b"ACGTTGCAGGTCA".repeat(3 * PIECE / 13 + 1);
        for at in [0, PIECE - 5, 2 * PIECE] {
            seq[at..at + 20].fill(b'N');
        }
        seq[PIECE + 40] = b'R';
        let same = |seq: &[u8]| match (
            PackedBases::new(seq.to_vec()),
            PackedBases::new_parallel(seq.to_vec()),
        ) {
            (PackedBases::Packed { other: a, .. }, PackedBases::Packed { other: b, .. }) => a == b,
            (PackedBases::Raw(_), PackedBases::Raw(_)) => true,
            _ => false,
        };
        assert!(same(&seq));
        assert_eq!(PackedBases::new_parallel(seq.clone()).to_vec(), seq);
        seq.iter_mut().step_by(3).for_each(|b| *b = b'N');
        assert!(same(&seq));
        assert_eq!(PackedBases::new_parallel(seq.clone()).to_vec(), seq);
    }

    #[test]
    fn unusual_sequence_is_kept_as_it_is() {
        assert!(matches!(
            PackedBases::new(b"acgtacgtacgt".to_vec()),
            PackedBases::Raw(_)
        ));
        let mut seq = b"ACGT".repeat(100);
        seq[7..90].fill(b'N');
        let packed = PackedBases::new(seq.clone());
        assert!(matches!(packed, PackedBases::Packed { .. }));
        assert_eq!(packed.to_vec(), seq);
    }
}
