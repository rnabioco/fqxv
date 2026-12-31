//! Reads that run past their insert: encode with regard to that, then decode with nothing
//! but the bytes.

use fqxv_dna::revcomp;
use fqxv_shortref::{ChunkLiterals, Encoder, Params, Reads, ReferenceDecoder, decode_slice};
use proptest::prelude::*;

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 16) as usize % n.max(1)
    }

    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

/// How to sequence a genome.
#[derive(Debug, Clone)]
struct Run {
    seed: u64,
    group: usize,
    spots: usize,
    genome: usize,
    /// Longest insert.
    inserts: usize,
    /// Read lengths are drawn from this range.
    len: (usize, usize),
    /// One base in this many is wrong.
    error_every: usize,
}

const AFTER: [&[u8]; 2] = [
    b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACTTAGGCATCTCGTATGCCG",
    b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCG",
];

/// The mates come first in a spot. Others are short, as indexes are.
fn sequence(run: &Run) -> (Vec<u8>, Vec<u32>) {
    let mut r = Rng(run.seed | 1);
    let genome = r.bases(run.genome + run.inserts);
    let (mut seq, mut lens) = (Vec::new(), Vec::new());
    for i in 0..run.spots {
        let n = r.below(run.inserts + 1);
        let at = r.below(run.genome);
        let mut insert = genome[at..at + n].to_vec();
        if i % 20 == 0 {
            insert = r.bases(n); // from nowhere
        }
        for j in 0..run.group {
            let len = match j {
                0 | 1 => run.len.0 + r.below(run.len.1 - run.len.0 + 1),
                _ => 8,
            };
            let mut s = match j {
                0 => [&insert, AFTER[0]].concat(),
                1 => [&revcomp(&insert), AFTER[1]].concat(),
                _ => b"ACGTACGT".to_vec(),
            };
            s.resize(len, b'G');
            for b in &mut s {
                if r.below(run.error_every) == 0 {
                    *b = b"ACGTNacgtRY."[r.below(12)];
                }
            }
            seq.extend(s);
            lens.push(len as u32);
        }
    }
    (seq, lens)
}

/// What a chunk adds to the reference, its literals, its slice and how many spots it has.
type Chunk = (Vec<u8>, Vec<u8>, Vec<u8>, usize);

struct Coded {
    chunks: Vec<Chunk>,
    /// The new order of the spots, if they have one.
    order: Vec<u32>,
    tails: bool,
}

impl Coded {
    fn size(&self) -> usize {
        let sizes = self
            .chunks
            .iter()
            .map(|c| c.0.len() + c.1.len() + c.2.len());
        sizes.sum()
    }
}

/// Encode in chunks of `chunk` spots, each one slice. With `learn`, all are seen before the
/// first is coded for good, as when a file has more than one.
fn encode(
    input: &(Vec<u8>, Vec<u32>),
    group: usize,
    params: &Params,
    chunk: usize,
    learn: bool,
) -> Coded {
    let mut enc = Encoder::new(params.clone()).unwrap();
    let mut at = 0;
    let mut chunks: Vec<Reads> = Vec::new();
    for lens in input.1.chunks(chunk * group) {
        let n = lens.iter().map(|&l| l as usize).sum::<usize>();
        chunks.push(Reads::new(input.0[at..at + n].to_vec(), lens, group).unwrap());
        at += n;
    }
    // A lone chunk has nothing to learn from after it.
    if learn
        && chunks.len() > 1
        && let Some((first, rest)) = chunks.split_first_mut()
    {
        let blocks = [first.spots()];
        enc.begin_chunk_by_tails(first, &[], &blocks).unwrap();
        for c in rest {
            enc.find_tails(c);
            enc.learn(c, &[]).unwrap();
        }
        enc.end_learning();
    }
    let mut out = Coded {
        chunks: Vec::new(),
        order: Vec::new(),
        tails: false,
    };
    let mut from = 0;
    for mut c in chunks {
        let blocks = [c.spots()];
        let coded = enc.begin_chunk_by_tails(&mut c, &[], &blocks).unwrap();
        let coded = coded.finish().unwrap();
        out.order
            .extend(coded.order.iter().flatten().map(|i| from + i));
        from += c.spots() as u32;
        let literals = coded.literals.encode(|_| false).unwrap();
        let slice = coded.blocks[0][0].clone();
        out.chunks.push((coded.extend, literals, slice, c.spots()));
    }
    out.tails = enc.has_tails();
    out
}

fn decode(coded: &Coded, group: usize) -> (Vec<u8>, Vec<u32>) {
    const MAX: usize = 1 << 26;
    let mut dec = ReferenceDecoder::new(1 << 30);
    let (mut seq, mut lens) = (Vec::new(), Vec::new());
    for (extend, literals, slice, spots) in &coded.chunks {
        let hist = dec.extend(extend).unwrap();
        let literals = ChunkLiterals::decode(literals, MAX).unwrap();
        let own = literals.slice(0).unwrap();
        let (n, s) = decode_slice(dec.reference(), &hist, own, slice, group, *spots, MAX).unwrap();
        lens.extend(n);
        seq.extend(s);
    }
    (seq, lens)
}

fn small() -> Params {
    Params {
        index_sample_bits: 2,
        assembly_sample_bits: 2,
        rewrite_after: Vec::new(),
        ..Params::default()
    }
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 40, failure_persistence: None, ..ProptestConfig::default() })]

    #[test]
    fn round_trips(
        seed: u64,
        group in 1usize..=4,
        spots in 1usize..2500,
        genome in 100usize..20_000,
        inserts in 1usize..300,
        min in 0usize..200,
        spread in prop_oneof![Just(0usize), 0usize..100, 900usize..1000],
        error_every in 15usize..1000,
        chunk in 1200usize..3000,
        learn: bool,
        sort_spots: bool,
    ) {
        let run = Run { seed, group, spots, genome, inserts, len: (min, min + spread), error_every };
        let input = sequence(&run);
        let params = Params { sort_spots, ..small() };
        let coded = encode(&input, group, &params, chunk, learn);
        let decoded = decode(&coded, group);
        if sort_spots {
            let all = Reads::new(input.0, &input.1, group).unwrap();
            let mut seen = coded.order.clone();
            seen.sort_unstable();
            prop_assert!(seen.into_iter().eq(0..spots as u32));
            prop_assert!(decoded == all.gather(&coded.order));
        } else {
            prop_assert!(decoded == input);
        }
    }
}

fn usual(group: usize) -> Run {
    Run {
        seed: 5,
        group,
        spots: 6000,
        genome: 40_000,
        inserts: 300,
        len: (100, 100),
        error_every: 300,
    }
}

#[test]
fn tails_make_it_smaller() {
    for group in 1..=4 {
        let input = sequence(&usual(group));
        for sort_spots in [false, true] {
            let params = |find_tails| Params {
                find_tails,
                sort_spots,
                ..small()
            };
            for learn in [false, true] {
                let with = encode(&input, group, &params(true), 3000, learn);
                let without = encode(&input, group, &params(false), 3000, learn);
                assert!(with.tails && !without.tails);
                let (a, b) = (with.size(), without.size());
                assert!(a * 100 < b * 95, "{group}: {a} of {b}");
            }
        }
    }
}

/// Tails that a reference holds as well as any template, and next to nothing else: the
/// chunk is then as it is without looking for them.
#[test]
fn what_does_not_pay_is_not_used() {
    let mut r = Rng(11);
    let (insert, mut seq) = (r.bases(60), Vec::new());
    for _ in 0..5000 {
        let first = [&insert, &AFTER[0][..40]].concat();
        let second = [&revcomp(&insert), &AFTER[1][..40]].concat();
        seq.extend([first, second].concat());
    }
    let input = (seq, vec![100; 10_000]);
    let with = encode(&input, 2, &small(), 5000, false);
    let plain = Params {
        find_tails: false,
        ..small()
    };
    let without = encode(&input, 2, &plain, 5000, false);
    assert!(with.size() <= without.size());
    assert!(with.tails || with.chunks == without.chunks);
    assert!(decode(&with, 2) == input);
}

#[test]
fn output_does_not_depend_on_thread_count() {
    let input = sequence(&usual(2));
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
        pool.unwrap()
            .install(|| encode(&input, 2, &small(), 2500, true).chunks)
    };
    let one = run(1);
    assert!([2, 7].map(run).iter().all(|r| *r == one));
}
