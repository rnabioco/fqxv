//! Throughput benchmarks for the two aligners, `align_banded` and `wfa_align`.
//!
//! Each aligns the same 13 kb pair at two error rates: HiFi-like (0.5%, mostly
//! substitutions) and ONT-like (10%, mostly indels). The banded aligner's work
//! depends on the band and the wavefront aligner's on the distance, so a change
//! can help one regime and hurt the other. Throughput is in query bases.
//!
//! Run on a compute node: `cargo bench -p fqxv-align`.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use fqxv_align::{align_banded, apply, wfa_align};
use std::hint::black_box;

/// SplitMix64: deterministic, no RNG dependency.
struct Rng(u64);

impl Rng {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)) % n
    }

    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

/// A reference and an errorful copy of it, with `per_mille` errors per 1000 bases,
/// `sub_pct` percent of them substitutions and the rest split between insertions and
/// deletions. Also returns the band that covers the copy's drift, plus the codec's
/// margin of 32.
fn pair(len: usize, per_mille: u64, sub_pct: u64) -> (Vec<u8>, Vec<u8>, usize) {
    let mut rng = Rng(per_mille);
    let refr: Vec<u8> = (0..len).map(|_| rng.base()).collect();
    let mut query = Vec::with_capacity(len + len / 8);
    let (mut drift, mut widest) = (0i64, 0i64);
    for &b in &refr {
        if rng.below(1000) >= per_mille {
            query.push(b);
        } else if rng.below(100) < sub_pct {
            query.push(if b == b'A' { b'C' } else { b'A' });
        } else if rng.below(2) == 0 {
            query.extend([b, rng.base()]);
            drift += 1;
        } else {
            drift -= 1;
        }
        widest = widest.max(drift.abs());
    }
    (refr, query, widest as usize + 32)
}

fn bench_align(c: &mut Criterion) {
    for (name, per_mille, sub_pct) in [("hifi", 5, 80), ("ont", 100, 35)] {
        let (refr, query, band) = pair(13_000, per_mille, sub_pct);
        let cap = refr.len() as u32;
        let (dp, wfa) = (
            align_banded(&refr, &query, band),
            wfa_align(&refr, &query, cap),
        );
        assert_eq!(apply(&refr, &dp.ops), query, "banded script");
        assert_eq!(apply(&refr, &wfa.ops), query, "wavefront script");
        assert_eq!(dp.dist, wfa.dist, "same cost model, same distance");

        let mut g = c.benchmark_group("align_13kb");
        g.throughput(Throughput::Bytes(query.len() as u64));
        g.bench_function(BenchmarkId::new("banded", name), |b| {
            b.iter(|| align_banded(black_box(&refr), black_box(&query), band))
        });
        g.bench_function(BenchmarkId::new("wfa", name), |b| {
            b.iter(|| wfa_align(black_box(&refr), black_box(&query), cap))
        });
        g.finish();
    }
}

criterion_group!(benches, bench_align);
criterion_main!(benches);
