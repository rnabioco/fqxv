//! Building the reference from reads: encode chunks, then decode with nothing but the
//! bytes.

use fqxv_dna::revcomp;
use fqxv_shortref::{
    Ahead, ChunkLiterals, Encoder, Error, Matches, Params, Reads, ReferenceDecoder, SLICE_SPOTS,
    decode_slice, decode_slice_matched, expected_errors,
};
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
    /// Read lengths are drawn from this range.
    len: (usize, usize),
    /// One base in this many is wrong.
    error_every: usize,
}

/// Reads from the ends of 400-base fragments, with qualities over the full range.
fn sequence(genome: &[u8], run: &Run) -> (Vec<u8>, Vec<u32>, Vec<u32>) {
    let mut r = Rng(run.seed | 1);
    let (mut seq, mut lens, mut errors) = (Vec::new(), Vec::new(), Vec::new());
    for _ in 0..run.spots {
        let at = r.below(genome.len() - 400 + 1);
        let fragment = &genome[at..at + 400];
        let ends = [fragment.to_vec(), revcomp(fragment)];
        let flip = r.below(2);
        for j in 0..run.group {
            let n = run.len.0 + r.below(run.len.1 - run.len.0 + 1);
            let mut s = ends[(j + flip) & 1][..n].to_vec();
            let mut q: Vec<u8> = (0..n).map(|_| b'!' + 30 + r.below(64) as u8).collect();
            for _ in 0..n {
                if r.below(run.error_every) == 0 {
                    let i = r.below(n);
                    s[i] = b"ACGTN"[r.below(5)];
                    q[i] = b'!' + r.below(20) as u8;
                }
            }
            errors.push(expected_errors(&q));
            seq.extend(s);
            lens.push(n as u32);
        }
    }
    (seq, lens, errors)
}

/// What the encoder produced, in order.
enum Piece {
    /// What it adds to the reference, its literals, its blocks and their sizes, and the
    /// new order of its spots if they have one.
    Chunk(
        Vec<u8>,
        Vec<u8>,
        Vec<Vec<Vec<u8>>>,
        Vec<usize>,
        Option<Vec<u32>>,
    ),
    Rewrite(Vec<u8>),
}

/// Encode in chunks of `chunk` spots and blocks of `block`.
fn encode(
    input: &(Vec<u8>, Vec<u32>, Vec<u32>),
    group: usize,
    params: &Params,
    sizes: (usize, usize),
) -> (Vec<Piece>, usize) {
    encode_after_learning(0, input, group, params, sizes)
}

/// [`encode`], with the reference built from the first `learn` chunks beforehand.
fn encode_after_learning(
    learn: usize,
    input: &(Vec<u8>, Vec<u32>, Vec<u32>),
    group: usize,
    params: &Params,
    (chunk, block): (usize, usize),
) -> (Vec<Piece>, usize) {
    let (seq, lens, errors) = input;
    let mut enc = Encoder::new(params.clone()).unwrap();
    let mut at = 0;
    let chunks = lens.chunks(chunk * group).zip(errors.chunks(chunk * group));
    for (i, (lens, errors)) in chunks.take(learn).enumerate() {
        let bases = lens.iter().map(|&l| l as usize).sum::<usize>();
        let reads = Reads::new(seq[at..at + bases].to_vec(), lens, group).unwrap();
        at += bases;
        // Having encoded the first already makes no difference to what is allowed.
        if i == 0 && learn.is_multiple_of(2) && lens.len() < input.1.len() {
            let blocks = [reads.spots()];
            enc.encode_chunk(&reads, errors, &blocks).unwrap();
        } else {
            enc.learn(&reads, errors).unwrap();
        }
    }
    enc.end_learning();
    let mut out = Vec::new();
    let mut at = 0;
    for (lens, errors) in lens.chunks(chunk * group).zip(errors.chunks(chunk * group)) {
        let bases = lens.iter().map(|&l| l as usize).sum::<usize>();
        let reads = Reads::new(seq[at..at + bases].to_vec(), lens, group).unwrap();
        at += bases;
        let blocks: Vec<usize> = (0..reads.spots())
            .step_by(block)
            .map(|a| block.min(reads.spots() - a))
            .collect();
        let c = enc.encode_chunk(&reads, errors, &blocks).unwrap();
        let literals = c.literals.encode(|_| false).unwrap();
        out.push(Piece::Chunk(c.extend, literals, c.blocks, blocks, c.order));
        out.extend(enc.rewrite().unwrap().map(Piece::Rewrite));
    }
    (out, enc.reference().len())
}

fn decode(pieces: &[Piece], group: usize, limit: usize) -> Result<(Vec<u8>, Vec<u32>), Error> {
    const MAX: usize = 1 << 26;
    let mut dec = ReferenceDecoder::new(limit);
    let (mut seq, mut lens) = (Vec::new(), Vec::new());
    for (i, p) in pieces.iter().enumerate() {
        // Both ways of applying a piece have to do.
        let ahead = |src: &[u8], rewrite| (i % 2 == 0).then(|| Ahead::decode(src, rewrite).ok());
        match p {
            Piece::Rewrite(r) => dec.rewrite_with(r, ahead(r, true).flatten())?,
            Piece::Chunk(extend, literals, coded, blocks, _) => {
                let hist = dec.extend_with(extend, ahead(extend, false).flatten())?;
                let literals = ChunkLiterals::decode(literals, MAX)?;
                let mut k = 0;
                for (b, &n) in coded.iter().zip(blocks) {
                    // Every slice but a block's last is full, and these blocks have one.
                    assert_eq!(b.len(), 1);
                    let l = literals.slice(k)?;
                    let (n, s) = decode_slice(dec.reference(), &hist, l, &b[0], group, n, MAX)?;
                    lens.extend(n);
                    seq.extend(s);
                    k += 1;
                }
                assert_eq!(k, literals.slices());
            }
        }
    }
    Ok((seq, lens))
}

fn bytes(pieces: &[Piece]) -> Vec<&[u8]> {
    let mut v: Vec<&[u8]> = Vec::new();
    for p in pieces {
        match p {
            Piece::Rewrite(r) => v.push(r),
            Piece::Chunk(extend, literals, coded, ..) => {
                v.extend([&extend[..], literals]);
                v.extend(coded.iter().flatten().map(Vec::as_slice));
            }
        }
    }
    v
}

fn size(pieces: &[Piece]) -> usize {
    bytes(pieces).iter().map(|b| b.len()).sum()
}

/// The reads in the order that a sorted archive has them in.
fn sorted(
    (seq, lens, _): &(Vec<u8>, Vec<u32>, Vec<u32>),
    group: usize,
    pieces: &[Piece],
) -> (Vec<u8>, Vec<u32>) {
    let all = Reads::new(seq.clone(), lens, group).unwrap();
    let mut spots = Vec::new();
    for p in pieces {
        if let Piece::Chunk(.., order) = p {
            let from = spots.len() as u32;
            spots.extend(order.as_ref().unwrap().iter().map(|i| from + i));
        }
    }
    let mut seen = spots.clone();
    seen.sort_unstable();
    assert!(seen.into_iter().eq(0..all.spots() as u32));
    all.gather(&spots)
}

/// Settings scaled down to match small tests.
fn small() -> Params {
    Params {
        index_sample_bits: 2,
        single_read_spots: 3000,
        rewrite_after: vec![1500, 4000],
        ..Params::default()
    }
}

fn paired(seed: u64, spots: usize) -> Run {
    Run {
        seed,
        group: 2,
        spots,
        len: (150, 150),
        error_every: 300,
    }
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 40, failure_persistence: None, ..ProptestConfig::default() })]

    #[test]
    fn round_trips(
        seed: u64,
        group in 1usize..=4,
        sample in 0u32..=4,
        spots in 0usize..1500,
        min in 0usize..200,
        spread in 0usize..200,
        error_every in 20usize..1000,
        genome in 400usize..40_000,
        chunk in 1usize..900,
        block in 50usize..500,
        limit in prop_oneof![Just(1usize << 30), 2048usize..30_000],
        memory in prop_oneof![Just(1usize << 30), 1usize..100_000],
        rewrite_after in proptest::collection::vec(1u64..1500, 0..3),
        learn in 0usize..10,
    ) {
        let run = Run { seed, group, spots, len: (min, min + spread), error_every };
        let reads = sequence(&Rng(seed | 1).bases(genome), &run);
        let mut rewrite_after = rewrite_after;
        rewrite_after.sort_unstable();
        let params = Params {
            index_sample_bits: 1,
            assembly_sample_bits: sample,
            max_reference: limit,
            assembly_memory: memory,
            rewrite_after,
            ..Params::default()
        };
        // Many chunks of few spots are slow and no harder.
        let chunk = chunk.max(spots / 8 + 1);
        let sizes = (chunk, block);
        let (pieces, reference) = encode_after_learning(learn, &reads, group, &params, sizes);
        prop_assert!(reference <= limit);
        let (seq, lens) = decode(&pieces, group, limit).unwrap();
        prop_assert!(seq == reads.0 && lens == reads.1);

        // The same with its spots sorted: all there, whole, in the order it says.
        let params = Params { sort_spots: true, ..params };
        let (pieces, _) = encode(&reads, group, &params, (chunk, block));
        let decoded = decode(&pieces, group, limit).unwrap();
        prop_assert!(decoded == sorted(&reads, group, &pieces));
    }
}

/// What the encoder says of where reads match is what a decoder finds, and it changes
/// nothing else.
#[test]
fn both_sides_agree_on_matches() {
    let mut run = paired(77, SLICE_SPOTS + 4000);
    (run.len, run.error_every) = ((40, 60), 30);
    let genome = Rng(78).bases(200_000);
    let mut input = sequence(&genome, &run);
    // A few reads from elsewhere.
    let junk = Rng(79).bases(3000);
    input.0[90_000..93_000].copy_from_slice(&junk);
    for sort_spots in [false, true] {
        let coded = |note_matches| {
            let params = Params {
                sort_spots,
                note_matches,
                ..small()
            };
            let mut enc = Encoder::new(params).unwrap();
            let reads = Reads::new(input.0.clone(), &input.1, 2).unwrap();
            // The first block has two slices.
            let first = SLICE_SPOTS + 1000;
            let blocks = [first, reads.spots() - first];
            let mut chunk = enc.begin_chunk(&reads, &input.2, &blocks).unwrap();
            let matches = chunk.matches();
            assert!(chunk.matches().is_none());
            let (literals, _) = chunk.detach();
            let literals = literals.encode(|_| false).unwrap();
            (chunk.finish().unwrap(), literals, matches, blocks)
        };
        let (chunk, literals, noted, blocks) = coded(true);
        let (same, same_literals, none, _) = coded(false);
        assert!(none.is_none());
        assert!(chunk.extend == same.extend && chunk.blocks == same.blocks);
        assert!(literals == same_literals);

        let mut dec = ReferenceDecoder::new(1 << 30);
        let hist = dec.extend_with(&chunk.extend, None).unwrap();
        let literals = ChunkLiterals::decode(&literals, 1 << 26).unwrap();
        let mut k = 0;
        let mut seen = [0; 6];
        for ((slices, noted), spots) in chunk.blocks.iter().zip(noted.unwrap()).zip(blocks) {
            let mut found = Matches::default();
            let mut lens = Vec::new();
            for (i, s) in slices.iter().enumerate() {
                let n = SLICE_SPOTS.min(spots - i * SLICE_SPOTS);
                let own = literals.slice(k).unwrap();
                let rf = dec.reference();
                let got = decode_slice_matched(rf, &hist, own, s, 2, n, 1 << 26, true).unwrap();
                let own = literals.slice(k).unwrap();
                let plain = decode_slice(rf, &hist, own, s, 2, n, 1 << 26).unwrap();
                assert!((&got.0, &got.1) == (&plain.0, &plain.1));
                lens.extend(got.0);
                found.append(&got.2);
                k += 1;
            }
            assert!(found == noted);
            // The classes say how many mismatches lie within each read.
            assert!(found.mismatches.is_sorted_by(|a, b| a < b));
            let (mut from, mut at) = (0, 0);
            assert_eq!(lens.len(), found.classes.len());
            for (&len, &class) in lens.iter().zip(&found.classes) {
                at += len;
                let to = found.mismatches.partition_point(|&p| p < at);
                if class == Matches::LITERAL {
                    assert_eq!(from, to);
                } else {
                    assert_eq!(class, Matches::class(to - from));
                }
                seen[usize::from(class)] += 1;
                from = to;
            }
            assert_eq!(from, found.mismatches.len());
        }
        assert!(seen.iter().all(|&n| n > 0), "{seen:?}");
    }
}

/// Without their order, spots at 30-fold coverage and more hardly need positions.
#[test]
fn sorted_spots_take_less() {
    let genome = Rng(81).bases(20_000);
    let run = Run {
        group: 1,
        ..paired(7, 12_000)
    };
    let reads = sequence(&genome, &run);
    let kept = size(&encode(&reads, 1, &small(), (6000, 6000)).0);
    let params = Params {
        sort_spots: true,
        ..small()
    };
    let (pieces, _) = encode(&reads, 1, &params, (6000, 6000));
    assert!(decode(&pieces, 1, 1 << 20).unwrap() == sorted(&reads, 1, &pieces));
    // log2(6000!) bits for each chunk is what the order holds.
    let order = 2 * (6000.0 * (6000f64.log2() - std::f64::consts::LOG2_E) / 8.0) as usize;
    let saved = kept - size(&pieces);
    assert!(saved * 10 > order * 8, "{saved} of {order}");
}

#[test]
fn a_small_genome_is_assembled_and_rewritten() {
    let genome = Rng(77).bases(60_000);
    let reads = sequence(&genome, &paired(3, 6000));
    let (pieces, reference) = encode(&reads, 2, &small(), (1000, 1000));
    let rewrites = pieces
        .iter()
        .filter(|p| matches!(p, Piece::Rewrite(_)))
        .count();
    assert!(rewrites > 0);
    assert!(reference < 90_000, "{reference}");
    // Coverage is 30, so nearly everything but the first reads is predicted. Packed
    // to 2 bits it is 450,000 bytes.
    let n = size(&pieces);
    assert!(n < 75_000, "{n} bytes");
    let (seq, lens) = decode(&pieces, 2, reference * 2).unwrap();
    assert!(seq == reads.0 && lens == reads.1);
}

#[test]
fn a_reference_learned_first_is_smaller() {
    let genome = Rng(77).bases(60_000);
    let reads = sequence(&genome, &paired(3, 6000));
    let (as_it_comes, _) = encode(&reads, 2, &small(), (1000, 1000));
    let (pieces, reference) = encode_after_learning(5, &reads, 2, &small(), (1000, 1000));
    assert!(pieces.iter().all(|p| matches!(p, Piece::Chunk(..))));
    assert!(size(&pieces) < size(&as_it_comes));
    let (seq, lens) = decode(&pieces, 2, reference * 2).unwrap();
    assert!(seq == reads.0 && lens == reads.1);
}

#[test]
fn learned_reads_must_be_encoded_before_others() {
    let mut enc = Encoder::new(small()).unwrap();
    let seq = Rng(83).bases(3000);
    let reads = |n: usize| Reads::new(seq[..100 * n].to_vec(), &vec![100; n], 1).unwrap();
    enc.end_learning(); // nothing to end
    enc.learn(&reads(20), &[]).unwrap();
    assert!(enc.learn(&reads(20), &[0]).is_err());
    assert!(enc.encode_chunk(&reads(20), &[], &[20]).is_err());
    assert!(enc.rewrite().unwrap().is_none());
    enc.end_learning();
    assert!(enc.learn(&reads(20), &[]).is_err());
    assert!(enc.encode_chunk(&reads(30), &[], &[30]).is_err());
    assert!(enc.encode_chunk(&reads(20), &[], &[20]).is_ok());
    assert!(enc.encode_chunk(&reads(30), &[], &[30]).is_ok());
}

#[test]
fn output_does_not_depend_on_thread_count() {
    let genome = Rng(78).bases(40_000);
    let reads = sequence(&genome, &paired(4, 4500));
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
        pool.unwrap()
            .install(|| encode(&reads, 2, &small(), (1500, 500)).0)
    };
    let one = run(1);
    assert!(bytes(&one) == bytes(&run(8)));
    assert!(bytes(&one) == bytes(&run(32)));
}

#[test]
fn a_full_reference_still_decodes() {
    let genome = Rng(79).bases(200_000);
    let reads = sequence(&genome, &paired(5, 6000));
    for limit in [2048, 30_000, 100_000] {
        let params = Params {
            max_reference: limit,
            ..small()
        };
        let (pieces, reference) = encode(&reads, 2, &params, (1000, 1000));
        assert!(reference <= limit);
        assert!(reference * 10 >= limit * 8, "{reference} of {limit}");
        let (seq, _) = decode(&pieces, 2, limit).unwrap();
        assert!(seq == reads.0);
    }
}

#[test]
fn the_decoder_refuses_a_reference_over_its_limit() {
    let genome = Rng(80).bases(50_000);
    let reads = sequence(&genome, &paired(6, 3000));
    let (pieces, _) = encode(&reads, 2, &small(), (3000, 3000));
    let e = decode(&pieces, 2, 10_000).unwrap_err();
    assert!(
        matches!(e, Error::ReferenceLimit { limit: 10_000, .. }),
        "{e}"
    );
}

#[test]
fn a_failed_piece_ends_decoding() {
    let mut dec = ReferenceDecoder::new(1 << 20);
    assert!(dec.extend(&[9, 9, 9]).is_err());
    let genome = Rng(81).bases(1000);
    let reads = sequence(&genome, &paired(7, 100));
    let (pieces, _) = encode(&reads, 2, &small(), (100, 100));
    let Piece::Chunk(extend, ..) = &pieces[0] else {
        panic!("chunk comes first")
    };
    assert!(dec.extend(extend).is_err());
    assert!(ReferenceDecoder::new(1 << 20).extend(extend).is_ok());
}

#[test]
fn a_block_can_be_left_out_of_the_literals() {
    // Unrelated reads, so that all are literals.
    let seq = Rng(82).bases(3000);
    let reads = Reads::new(seq.clone(), &[100; 30], 1).unwrap();
    let mut enc = Encoder::new(Params::default()).unwrap();
    let errors = [u32::MAX; 30];
    let c = enc.encode_chunk(&reads, &errors, &[10, 10, 10]).unwrap();
    assert_eq!([0, 1, 2].map(|b| c.literals.of_block(b)), [1000; 3]);
    let coded = c.literals.encode(|b| b == 1).unwrap();
    assert_eq!(ChunkLiterals::count(&coded, 2000).unwrap(), 2000);
    assert!(ChunkLiterals::count(&coded, 1999).is_err());
    let literals = ChunkLiterals::decode(&coded, 2000).unwrap();
    let mut dec = ReferenceDecoder::new(1 << 20);
    let hist = dec.extend(&c.extend).unwrap();
    for (b, want) in seq.chunks(1000).enumerate() {
        let l = literals.slice(b).unwrap();
        let got = decode_slice(dec.reference(), &hist, l, &c.blocks[b][0], 1, 10, 1000);
        match b {
            1 => assert!(got.is_err()),
            _ => assert_eq!(got.unwrap().1, want),
        }
    }
}

#[test]
fn mismatched_arguments_are_refused() {
    let mut enc = Encoder::new(Params::default()).unwrap();
    let reads = Reads::new(b"ACGT".to_vec(), &[2, 2], 1).unwrap();
    assert!(enc.encode_chunk(&reads, &[1], &[2]).is_err());
    assert!(enc.encode_chunk(&reads, &[], &[1]).is_err());
    assert!(enc.encode_chunk(&reads, &[], &[1, 1]).is_ok());
    let max_reference = usize::MAX;
    let bad = Params {
        max_reference,
        ..Params::default()
    };
    assert!(Encoder::new(bad).is_err());
}

proptest! {
    #![proptest_config(ProptestConfig { cases: 60, failure_persistence: None, ..ProptestConfig::default() })]

    #[test]
    fn damage_never_panics(hits in proptest::collection::vec((any::<usize>(), any::<usize>(), any::<u8>()), 1..5)) {
        use std::sync::LazyLock;
        type Input = (Vec<u8>, Vec<u32>, Vec<u32>);
        static READS: LazyLock<Input> =
            LazyLock::new(|| sequence(&Rng(82).bases(20_000), &paired(8, 2000)));
        static CLEAN: LazyLock<Vec<Vec<u8>>> = LazyLock::new(|| {
            bytes(&encode(&READS, 2, &small(), (500, 500)).0).iter().map(|b| b.to_vec()).collect()
        });
        let mut pieces = CLEAN.clone();
        for (p, i, b) in hits {
            let p = p % pieces.len();
            let n = pieces[p].len().max(1);
            if let Some(x) = pieces[p].get_mut(i % n) {
                *x = b;
            }
        }
        // Whatever a piece is, both of these must survive it.
        for p in &pieces {
            for rewrite in [false, true] {
                let whole = |ahead: bool| {
                    let mut dec = ReferenceDecoder::new(1 << 20);
                    let _ = dec.extend(&pieces[0]);
                    // As a reader does: nothing is decoded ahead before its size is known.
                    let fits = Ahead::size(p, rewrite).is_ok_and(|a| a.bases <= 1 << 20);
                    let ahead = (ahead && fits).then(|| Ahead::decode(p, rewrite).ok()).flatten();
                    let ok = match rewrite {
                        true => dec.rewrite_with(p, ahead).is_ok(),
                        false => dec.extend_with(p, ahead).is_ok(),
                    };
                    (ok, format!("{:?}", dec.reference()))
                };
                assert!(whole(false) == whole(true));
            }
            let _ = ChunkLiterals::decode(p, 1 << 22);
        }
    }
}
