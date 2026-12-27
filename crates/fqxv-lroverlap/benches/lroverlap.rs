//! Throughput benchmarks for the long-read overlap codec, stage by stage and as a
//! whole block.
//!
//! Reads are drawn from both strands of a random genome at 20x, at HiFi-like and
//! ONT-like error rates. The stages are finding minimizers, building the index from
//! them, the overlap search (which includes chaining), and layout plus consensus. The
//! whole-block rows cover both codecs the container tries: the consensus one
//! (`encode`/`decode`) and the tiler (`tile_encode`/`tile_decode`), each with the
//! settings the container's default mode uses.
//!
//! Everything runs on one thread, so that results compare between machines with
//! different core counts. Throughput is in bases.
//!
//! Run on a compute node: `cargo bench -p fqxv-lroverlap`.

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use fqxv_dna::revcomp;
use fqxv_lroverlap::{
    ChainOpts, ConsensusOpts, EncodeOpts, Index, LayoutOpts, Overlap, Repeat, SeedScheme, Sketch,
    consensus, decode, encode, find_overlaps, layout, minimizers, tile_decode, tile_encode,
};
use std::hint::black_box;

const GENOME: usize = 100_000;
const COVERAGE: usize = 20;
/// The tiler's band and candidate count in the CLI's default mode.
const TILE_BAND: usize = 768;
const TILE_MAX_REFS: usize = 4;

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

/// Reads of `mean` bases, give or take half, with `per_mille` errors per 1000 bases:
/// `sub_pct` percent substitutions, the rest split between insertions and deletions.
fn reads(mean: usize, per_mille: u64, sub_pct: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng(per_mille);
    let genome: Vec<u8> = (0..GENOME).map(|_| rng.base()).collect();
    let (mut out, mut bases) = (Vec::new(), 0);
    while bases < GENOME * COVERAGE {
        let len = mean / 2 + rng.below(mean as u64) as usize;
        let at = rng.below((GENOME - len) as u64) as usize;
        let mut read = Vec::with_capacity(len + len / 8);
        for &b in &genome[at..at + len] {
            if rng.below(1000) >= per_mille {
                read.push(b);
            } else if rng.below(100) < sub_pct {
                read.push(if b == b'A' { b'C' } else { b'A' });
            } else if rng.below(2) == 0 {
                read.extend([b, rng.base()]);
            }
        }
        if rng.below(2) == 0 {
            read = revcomp(&read);
        }
        bases += read.len();
        out.push(read);
    }
    out
}

fn overlaps(idx: &Index, reads: &[Vec<u8>]) -> Vec<Vec<Overlap>> {
    reads
        .iter()
        .enumerate()
        .map(|(r, s)| find_overlaps(idx, r as u32, s, ChainOpts::default()))
        .collect()
}

/// Contigs from the overlaps, and a consensus for each with more than one read, as
/// `build_reference` does it. Returns the consensus bases.
fn assemble(lens: &[u32], reads: &[Vec<u8>], ovs: &[Vec<Overlap>], sketch: Sketch) -> usize {
    let opts = ConsensusOpts {
        sketch,
        ..ConsensusOpts::default()
    };
    layout(lens, ovs, LayoutOpts::default())
        .iter()
        .filter(|c| c.reads.len() > 1)
        .map(|c| {
            let mut by_id = vec![Vec::new(); reads.len()];
            for p in &c.reads {
                let r = &reads[p.read as usize];
                by_id[p.read as usize] = if p.flip { revcomp(r) } else { r.clone() };
            }
            consensus(c, &by_id, opts).len()
        })
        .sum()
}

fn bench_lroverlap(c: &mut Criterion) {
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build_global()
        .expect("thread pool");

    // The container seeds a block's own reads with minimizers on both platforms.
    let ont = Sketch {
        scheme: SeedScheme::Minimizer,
        ..Sketch::ont()
    };
    for (name, sketch, reads) in [
        ("hifi", Sketch::hifi(), reads(13_000, 5, 80)),
        ("ont", ont, reads(9_000, 100, 35)),
    ] {
        let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
        let seq = reads.concat();
        let opts = EncodeOpts {
            sketch,
            tile_band: TILE_BAND,
            tile_max_refs: TILE_MAX_REFS,
            ..EncodeOpts::default()
        };

        let idx = Index::build(&lens, &seq, sketch, Repeat::default()).expect("index");
        let ovs = overlaps(&idx, &reads);
        let built = assemble(&lens, &reads, &ovs, sketch);
        assert!(built > GENOME / 2, "{name}: the reads did not assemble");
        let coded = encode(&lens, &seq, &opts).expect("encode");
        assert_eq!(decode(&coded).unwrap().1, seq, "round trip");
        let tiled = tile_encode(&lens, &seq, &opts).expect("tile encode");
        assert_eq!(tile_decode(&tiled).unwrap().1, seq, "tile round trip");

        let mut g = c.benchmark_group("lroverlap_2Mb");
        g.sample_size(10);
        g.throughput(Throughput::Bytes(seq.len() as u64));
        g.bench_function(BenchmarkId::new("minimizers", name), |b| {
            b.iter(|| {
                let count = |r: &Vec<u8>| minimizers(black_box(r), sketch.w, sketch.k).len();
                reads.iter().map(count).sum::<usize>()
            })
        });
        g.bench_function(BenchmarkId::new("index", name), |b| {
            b.iter(|| Index::build(&lens, black_box(&seq), sketch, Repeat::default()).unwrap())
        });
        g.bench_function(BenchmarkId::new("overlap_search", name), |b| {
            b.iter(|| overlaps(black_box(&idx), &reads))
        });
        g.bench_function(BenchmarkId::new("layout_consensus", name), |b| {
            b.iter(|| assemble(&lens, &reads, black_box(&ovs), sketch))
        });
        g.bench_function(BenchmarkId::new("encode", name), |b| {
            b.iter(|| encode(&lens, black_box(&seq), &opts).unwrap())
        });
        g.bench_function(BenchmarkId::new("decode", name), |b| {
            b.iter(|| decode(black_box(&coded)).unwrap())
        });
        g.bench_function(BenchmarkId::new("tile_encode", name), |b| {
            b.iter(|| tile_encode(&lens, black_box(&seq), &opts).unwrap())
        });
        g.bench_function(BenchmarkId::new("tile_decode", name), |b| {
            b.iter(|| tile_decode(black_box(&tiled)).unwrap())
        });
        g.finish();
    }
}

criterion_group!(benches, bench_lroverlap);
criterion_main!(benches);
