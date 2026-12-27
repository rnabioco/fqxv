//! Sequence held at two bits a base while it waits to be coded.

use fqxv_dna::is_acgt;
use fqxv_shortref::PackedSeq;
use std::ops::Range;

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
        let most = seq.len() / 4 / size_of::<(u32, u32, u8)>();
        if u32::try_from(seq.len()).is_err() {
            return Self::Raw(seq);
        }
        let mut other: Vec<(u32, u32, u8)> = Vec::new();
        let mut at = 0;
        for run in seq.chunk_by(|&a, &b| a == b || (is_acgt(a) && is_acgt(b))) {
            if !is_acgt(run[0]) {
                if other.len() == most {
                    return Self::Raw(seq);
                }
                other.push((at as u32, run.len() as u32, run[0]));
            }
            at += run.len();
        }
        Self::Packed {
            seq: PackedSeq::from_bases(&seq),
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
            let mut ends = ends.map(|e| e.index(seq.len() + 1));
            ends.sort_unstable();
            let mut part = b"before".to_vec();
            packed.extend_into(ends[0]..ends[1], &mut part);
            prop_assert_eq!(&part[..6], b"before");
            prop_assert_eq!(&part[6..], &seq[ends[0]..ends[1]]);
        }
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
