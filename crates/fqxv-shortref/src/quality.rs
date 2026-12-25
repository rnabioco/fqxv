//! How many errors a read's qualities predict.

/// Units of [`expected_errors`] per error.
pub const ERROR_UNIT: u32 = 1 << 16;

/// Phred offset of FASTQ qualities.
const OFFSET: u8 = 33;

/// Error probability by Phred score, in units of `1 / ERROR_UNIT`. Integers keep the
/// encoder's choices, and so its output, the same on every platform.
static PROBABILITY: [u32; 94] = {
    /// `10^(-1/10)` in 32-bit fixed point.
    const STEP: u64 = 3_411_613_798;
    let mut t = [0u32; 94];
    let mut p = 1u64 << 32;
    let mut q = 0;
    while q < 94 {
        t[q] = (p >> 16) as u32;
        p = (p * STEP) >> 32;
        q += 1;
    }
    // Scores 0 and 1 both mean a base that was not called.
    t[0] = t[1];
    t
};

/// The number of errors in a read predicted by its FASTQ quality string, in units of
/// [`ERROR_UNIT`].
#[must_use]
pub fn expected_errors(quality: &[u8]) -> u32 {
    quality.iter().fold(0, |sum: u32, &q| {
        let q = usize::from(q.saturating_sub(OFFSET)).min(PROBABILITY.len() - 1);
        sum.saturating_add(PROBABILITY[q])
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_the_phred_scale() {
        for (q, permille) in [(b'+', 100), (b'5', 10), (b'?', 1)] {
            let e = expected_errors(&[q; 100]) / 100;
            assert!(e.abs_diff(ERROR_UNIT * permille / 1000) <= 1, "{q}: {e}");
        }
        assert_eq!(expected_errors(b"!"), expected_errors(b"\""));
        assert_eq!(expected_errors(b""), 0);
        assert!(expected_errors(&[b'!'; 100_000]) > 1 << 31);
    }
}
