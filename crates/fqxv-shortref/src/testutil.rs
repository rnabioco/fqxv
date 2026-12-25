//! Deterministic synthetic data for tests.

use fqxv_dna::SYM2BASE;

/// A small splitmix generator.
pub(crate) struct Rng(pub(crate) u64);

impl Rng {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub(crate) fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

pub(crate) fn random_bases(n: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng(seed);
    (0..n).map(|_| SYM2BASE[r.below(4)]).collect()
}

/// Substitute `n` distinct bases, away from the ends.
pub(crate) fn mutate(s: &[u8], n: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng(seed ^ 0xABCD);
    let mut v = s.to_vec();
    let mut left = n;
    while left > 0 {
        let i = r.below(v.len());
        if v[i] == s[i] {
            v[i] = SYM2BASE[(fqxv_dna::code_strict(s[i]) as usize + 1 + r.below(3)) & 3];
            left -= 1;
        }
    }
    v
}
