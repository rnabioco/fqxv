//! Sampled canonical k-mers.

use fqxv_dna::{NON_ACGT, code_strict};

/// K-mer length for the index and for assembly.
pub(crate) const K: usize = 24;

/// An invertible 64-bit mixer, so that low hashes are a uniform sample of k-mers.
#[inline]
fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 31)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 29)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^ (x >> 32)
}

/// Call `f(start, hash, reversed)` for the canonical k-mers of `s` whose hash has
/// its low `sample_bits` bits clear, a fixed 1 in `2^sample_bits` of all k-mers.
/// `reversed` says the canonical form is the reverse complement. K-mers spanning
/// anything but A/C/G/T are skipped.
#[inline]
pub(crate) fn sampled_kmers(s: &[u8], sample_bits: u32, mut f: impl FnMut(usize, u64, bool)) {
    const MASK: u64 = (1 << (2 * K)) - 1;
    let sample = (1u64 << sample_bits) - 1;
    let (mut fwd, mut rev, mut run) = (0u64, 0u64, 0usize);
    for (i, &b) in s.iter().enumerate() {
        let c = code_strict(b);
        if c == NON_ACGT {
            run = 0;
            continue;
        }
        fwd = (fwd << 2 | u64::from(c)) & MASK;
        rev = rev >> 2 | u64::from(3 - c) << (2 * K - 2);
        run += 1;
        if run >= K {
            let h = mix(fwd.min(rev));
            if h & sample == 0 {
                f(i + 1 - K, h, rev < fwd);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fqxv_dna::revcomp;
    use proptest::prelude::*;

    fn collect(s: &[u8], bits: u32) -> Vec<(usize, u64, bool)> {
        let mut v = Vec::new();
        sampled_kmers(s, bits, |i, h, r| v.push((i, h, r)));
        v
    }

    proptest! {
        /// The two strands sample the same k-mers, in opposite orientation. No
        /// 24-mer in these inputs is its own reverse complement by chance alone,
        /// but the test tolerates it.
        #[test]
        fn strands_agree(s in proptest::collection::vec(prop::sample::select(&b"ACGTN"[..]), 0..200)) {
            let a = collect(&s, 1);
            let mut b: Vec<_> = collect(&revcomp(&s), 1)
                .into_iter()
                .map(|(i, h, r)| (s.len() - K - i, h, !r))
                .collect();
            b.reverse();
            prop_assert_eq!(a.len(), b.len());
            for (x, y) in a.iter().zip(&b) {
                prop_assert_eq!((x.0, x.1), (y.0, y.1));
                let k = &s[x.0..x.0 + K];
                prop_assert!(x.2 == y.2 || revcomp(k) == k);
            }
        }
    }
}
