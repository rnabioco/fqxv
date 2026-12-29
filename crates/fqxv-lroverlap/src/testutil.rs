//! Input generators shared by the test modules. `codec`, `tile` and `refine` keep
//! their own `rand_seq`: each draws different bases, and their tests are tuned to them.

/// A linear congruential generator's next draw.
fn draw(x: &mut u32) -> usize {
    *x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
    (*x >> 16) as usize
}

/// `n` pseudo-random bases.
pub(crate) fn rand_seq(n: usize, seed: u32) -> Vec<u8> {
    let mut x = seed;
    (0..n).map(|_| b"ACGT"[draw(&mut x) % 4]).collect()
}

/// Introduce substitutions, insertions and deletions in equal shares at `rate`.
pub(crate) fn mutate(s: &[u8], rate: f64, seed: u32) -> Vec<u8> {
    let mut x = seed;
    let mut next = || draw(&mut x);
    let mut out = Vec::with_capacity(s.len());
    for &b in s {
        if ((next() % 10_000) as f64 / 10_000.0) < rate {
            match next() % 3 {
                0 => {} // deletion
                1 => {
                    // insertion, then the base
                    out.push(b"ACGT"[next() % 4]);
                    out.push(b);
                }
                _ => out.push(b"ACGT"[next() % 4]), // substitution
            }
        } else {
            out.push(b);
        }
    }
    out
}
