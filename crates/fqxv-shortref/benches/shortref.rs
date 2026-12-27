//! Throughput benchmarks for coding short reads against a shared reference:
//! indexing the reference, mapping reads to it, and coding a slice of them.
//!
//! The reads are 2x150 pairs from a random genome with 0.3% errors and a few `N`s,
//! and the genome itself is the reference. A tenth of the pairs come from elsewhere,
//! so that reads which do not map are covered too.
//!
//! Real reads spend much of the mapping time on what those barely touch: looking for a
//! read beside its mate, and splitting reads. `map_hard` maps pairs in which one mate
//! has many errors or joins two places. `chunk` builds a reference from the reads of a
//! small genome and codes them against it.
//!
//! Everything runs on one thread, so that results compare between machines with
//! different core counts. Throughput is in bases: of the reference for the index, of
//! the reads for the rest.
//!
//! Run on a compute node: `cargo bench -p fqxv-shortref`.

use criterion::{Criterion, Throughput, criterion_group, criterion_main};
use fqxv_dna::revcomp;
use fqxv_shortref::{
    Encoder, Histogram, Index, Literals, PackedSeq, Params, Reads, Reference, decode_slice,
    encode_slice, literal_bases, map_reads,
};
use std::hint::black_box;

const GENOME: usize = 4_000_000;
const SPOTS: usize = 20_000;
const READ: usize = 150;

fn bench_shortref(c: &mut Criterion) {
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build_global()
        .expect("thread pool");

    let mut state = 1u64;
    let mut below = |n: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as usize % n
    };
    let genome: Vec<u8> = (0..GENOME).map(|_| b"ACGT"[below(4)]).collect();
    let elsewhere: Vec<u8> = (0..GENOME / 10).map(|_| b"ACGT"[below(4)]).collect();
    let mut seq = Vec::with_capacity(SPOTS * 2 * READ);
    for _ in 0..SPOTS {
        let from = if below(10) == 0 { &elsewhere } else { &genome };
        let (at, template) = (below(from.len() - 500), 300 + below(200));
        seq.extend_from_slice(&from[at..at + READ]);
        seq.extend(revcomp(&from[at + template - READ..at + template]));
    }
    for _ in 0..seq.len() * 3 / 1000 {
        let at = below(seq.len());
        seq[at] = b"ACGTACGTACGTN"[below(13)];
    }
    let bases = seq.len();

    let bits = Params::default().index_sample_bits;
    let rf = Reference::from_bases(&genome).expect("reference");
    let index = Index::build(&rf, bits);
    let reads = Reads::new(seq.clone(), &vec![READ as u32; 2 * SPOTS], 2).expect("reads");
    let alignments = map_reads(&rf, &index, &reads).expect("map");
    let mapped = alignments.iter().filter(|a| a.placements() > 0).count();
    assert!(mapped > SPOTS * 3 / 2, "only {mapped} reads mapped");
    let hist = Histogram::of(&rf, &reads, &alignments);
    let slice = encode_slice(&rf, &hist, &reads, &alignments, 0..SPOTS).expect("encode");
    let mut literals = Vec::new();
    literal_bases(&reads, &alignments, 0..SPOTS, &mut literals);
    let literals = PackedSeq::from_bases(&literals);
    let decode = |src: &[u8]| {
        let own = Literals::new(&literals, 0..literals.len()).unwrap();
        decode_slice(&rf, &hist, own, src, 2, SPOTS, bases).unwrap()
    };
    assert_eq!(decode(&slice).1, seq, "round trip");

    // One mate of each pair has 8% errors, or its second half from elsewhere.
    let mut hard = Vec::with_capacity(SPOTS * 2 * READ);
    for i in 0..SPOTS {
        let (at, template) = (below(GENOME - 500), 300 + below(200));
        hard.extend_from_slice(&genome[at..at + READ]);
        let mut mate = revcomp(&genome[at + template - READ..at + template]);
        if i % 2 == 0 {
            for _ in 0..READ * 8 / 100 {
                mate[below(READ)] = b"ACGT"[below(4)];
            }
        } else {
            let at = below(GENOME - READ);
            mate[READ / 2..].copy_from_slice(&genome[at..at + READ - READ / 2]);
        }
        hard.extend(mate);
    }
    let hard = Reads::new(hard, &vec![READ as u32; 2 * SPOTS], 2).expect("reads");
    // 30x of a small genome, from both strands.
    let mut deep = Vec::with_capacity(SPOTS * 2 * READ);
    for _ in 0..SPOTS {
        let (at, template) = (below(bases / 30 - 500), 300 + below(200));
        let mut pair = genome[at..at + READ].to_vec();
        pair.extend(revcomp(&genome[at + template - READ..at + template]));
        if below(2) == 0 {
            pair[below(2 * READ)] = b"ACGT"[below(4)];
        }
        deep.extend(pair);
    }
    let deep = Reads::new(deep, &vec![READ as u32; 2 * SPOTS], 2).expect("reads");

    let mut g = c.benchmark_group("shortref");
    g.sample_size(20);
    g.throughput(Throughput::Bytes(GENOME as u64));
    g.bench_function("index_4Mb", |b| {
        b.iter(|| Index::build(black_box(&rf), bits))
    });
    g.throughput(Throughput::Bytes(bases as u64));
    g.bench_function("map_6Mb", |b| {
        b.iter(|| map_reads(&rf, &index, black_box(&reads)).unwrap())
    });
    g.bench_function("map_hard_6Mb", |b| {
        b.iter(|| map_reads(&rf, &index, black_box(&hard)).unwrap())
    });
    g.bench_function("chunk_6Mb", |b| {
        b.iter(|| {
            let mut e = Encoder::new(Params::default()).unwrap();
            e.encode_chunk(black_box(&deep), &[], &[SPOTS]).unwrap()
        })
    });
    g.bench_function("encode_slice_6Mb", |b| {
        b.iter(|| encode_slice(&rf, &hist, black_box(&reads), &alignments, 0..SPOTS).unwrap())
    });
    g.bench_function("decode_slice_6Mb", |b| b.iter(|| decode(black_box(&slice))));
    g.finish();
}

criterion_group!(benches, bench_shortref);
criterion_main!(benches);
