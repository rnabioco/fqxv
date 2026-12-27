//! Throughput benchmarks for the order-k ACGT sequence context model and for the
//! match model (`matchcm`).
//!
//! The order-k model codes deterministic pseudo-random ACGT with a sprinkling of
//! `N`, so the exception path is exercised without dominating. The match model needs
//! repeats to follow, so it gets long reads from both strands of a small genome.
//!
//! Run on a compute node: `cargo bench -p fqxv-seq`.

use criterion::{Criterion, Throughput, criterion_group, criterion_main};
use fqxv_dna::revcomp;
use fqxv_seq::{decode, encode, matchcm};

/// Deterministic ACGT bytes with rare `N` (~1 in 4096), no RNG dependency.
fn acgt_like(n: usize) -> Vec<u8> {
    const LUT: [u8; 4] = *b"ACGT";
    let mut v = Vec::with_capacity(n);
    let mut state = 0x2545_f491u32;
    for _ in 0..n {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        if state & 0xfff == 0 {
            v.push(b'N');
        } else {
            v.push(LUT[(state & 3) as usize]);
        }
    }
    v
}

fn bench_seq(c: &mut Criterion) {
    let read_len = 150usize;
    let n_reads = (2 << 20) / read_len; // ~2 MiB of bases
    let total = n_reads * read_len;
    let seq = acgt_like(total);
    let lens = vec![read_len as u32; n_reads];
    // Order 8: exercises the per-base context loop without the ~42 MB model
    // allocation of MAX_ORDER dominating each iteration.
    let order = 8;
    let enc = encode(&lens, &seq, order).expect("encode");
    assert_eq!(decode(&enc).unwrap().1, seq, "roundtrip");

    let mut g = c.benchmark_group("seq_acgt_2MiB");
    g.throughput(Throughput::Bytes(total as u64));
    g.bench_function("encode_order8", |b| {
        b.iter(|| encode(&lens, std::hint::black_box(&seq), order).unwrap())
    });
    g.bench_function("decode", |b| {
        b.iter(|| decode(std::hint::black_box(&enc)).unwrap())
    });
    g.finish();
}

/// 10 kb reads at 8x, alternating strands, with ~1% substitutions.
fn long_reads(n_reads: usize, read_len: usize) -> Vec<u8> {
    let genome = acgt_like(n_reads * read_len / 8);
    let mut state = 0x9e37_79b9u32;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state as usize % n
    };
    let mut seq = Vec::with_capacity(n_reads * read_len);
    for i in 0..n_reads {
        let at = below(genome.len() - read_len);
        let read = &genome[at..at + read_len];
        if i % 2 == 0 {
            seq.extend_from_slice(read);
        } else {
            seq.extend(revcomp(read));
        }
    }
    for _ in 0..seq.len() / 100 {
        let at = below(seq.len());
        seq[at] = b"ACGT"[below(4)];
    }
    seq
}

fn bench_matchcm(c: &mut Criterion) {
    let read_len = 10_000usize;
    let n_reads = (2 << 20) / read_len;
    let seq = long_reads(n_reads, read_len);
    let lens = vec![read_len as u32; n_reads];
    let enc = matchcm::encode(&lens, &seq).expect("encode");
    assert_eq!(matchcm::decode(&enc).unwrap().1, seq, "roundtrip");
    // Well under the 2 bits a base that no match would cost.
    assert!(enc.len() < seq.len() / 8, "the model found no matches");

    let mut g = c.benchmark_group("matchcm_2MiB");
    g.sample_size(10);
    g.throughput(Throughput::Bytes(seq.len() as u64));
    g.bench_function("encode", |b| {
        b.iter(|| matchcm::encode(&lens, std::hint::black_box(&seq)).unwrap())
    });
    g.bench_function("decode", |b| {
        b.iter(|| matchcm::decode(std::hint::black_box(&enc)).unwrap())
    });
    g.finish();
}

criterion_group!(benches, bench_seq, bench_matchcm);
criterion_main!(benches);
