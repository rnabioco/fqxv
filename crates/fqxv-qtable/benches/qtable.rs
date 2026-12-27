//! Throughput benchmarks for static-table quality coding, on each backend the CPU
//! has (scalar, AVX2, AVX-512, NEON), next to `fqxv-fqzcomp` on the same qualities:
//! the coder an archive without a table uses, and what a path has to beat.
//!
//! The qualities take four values, as on a NovaSeq, in runs that get shorter towards
//! the end of a read. Reads are 2x150 pairs. Throughput is in qualities.
//!
//! Run on a compute node: `cargo bench -p fqxv-qtable`.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use fqxv_fqzcomp::QualityBinning::Lossless;
use fqxv_qtable::{Path, Reads, Table, decode_with, encode_with};
use std::hint::black_box;

const READ: usize = 150;
const READS: usize = 28_000; // ~4 MiB of qualities

/// Four-value qualities and the bases under them.
fn simulate() -> (Vec<u8>, Vec<u8>) {
    let mut state = 0x1234_5678u32;
    let mut below = |n: u32| {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state % n
    };
    let (mut quals, mut bases) = (Vec::new(), Vec::new());
    for _ in 0..READS {
        let mut q = b'F';
        for i in 0..READ as u32 {
            // Drops get likelier along the read, and most last one base.
            if q != b'F' && below(4) != 0 {
                q = b'F';
            } else if below(600) < 10 + i / 5 {
                q = b":,,#"[below(4) as usize];
            }
            quals.push(q);
            bases.push(if q == b'#' {
                b'N'
            } else {
                b"ACGT"[below(4) as usize]
            });
        }
    }
    (quals, bases)
}

fn bench_qtable(c: &mut Criterion) {
    let (quals, bases) = simulate();
    let lens = vec![READ as u32; READS];
    let reads = Reads {
        quals: &quals,
        bases: &bases,
        lens: &lens,
        group: 2,
    };
    let table = Table::fit(&reads).expect("fit");
    let coded = encode_with(Path::Scalar, &table, &reads).expect("encode");
    let paths = Path::ALL.into_iter().filter(|p| p.available());

    let mut g = c.benchmark_group("qtable_4MiB");
    g.sample_size(20);
    g.throughput(Throughput::Bytes(quals.len() as u64));
    for path in paths {
        let name = format!("{path:?}").to_lowercase();
        // Every backend writes and reads the same bytes.
        assert_eq!(encode_with(path, &table, &reads).unwrap(), coded);
        assert_eq!(
            decode_with(path, &table, &coded, &bases, &lens, 2).unwrap(),
            quals
        );
        g.bench_function(BenchmarkId::new("encode", &name), |b| {
            b.iter(|| encode_with(path, &table, black_box(&reads)).unwrap())
        });
        g.bench_function(BenchmarkId::new("decode", &name), |b| {
            b.iter(|| decode_with(path, &table, black_box(&coded), &bases, &lens, 2).unwrap())
        });
    }
    let theirs = fqxv_fqzcomp::encode(&lens, &quals, Lossless).expect("encode");
    assert_eq!(fqxv_fqzcomp::decode(&theirs).unwrap().1, quals);
    g.bench_function(BenchmarkId::new("encode", "fqzcomp"), |b| {
        b.iter(|| fqxv_fqzcomp::encode(&lens, black_box(&quals), Lossless).unwrap())
    });
    g.bench_function(BenchmarkId::new("decode", "fqzcomp"), |b| {
        b.iter(|| fqxv_fqzcomp::decode(black_box(&theirs)).unwrap())
    });
    g.finish();
}

criterion_group!(benches, bench_qtable);
criterion_main!(benches);
