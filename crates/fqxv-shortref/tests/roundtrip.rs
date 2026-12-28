//! Round trips through the public API, and hostile input.

use fqxv_dna::revcomp;
use fqxv_shortref::{
    Alignment, Encoder, Histogram, Index, Literals, MAX_GROUP, PackedSeq, Params, Reads, Reference,
    decode_slice, encode_slice, literal_bases, map_reads,
};
use proptest::prelude::*;

/// What to simulate for one read.
#[derive(Debug, Clone)]
struct Sim {
    at: usize,
    len: usize,
    rc: bool,
    /// Continue from here after the middle, as if across a junction.
    jump: Option<usize>,
    /// Replace base `.0` (modulo the length) by byte `.1`.
    edits: Vec<(usize, u8)>,
    lower: Option<(usize, usize)>,
    junk: bool,
}

const GENOME: usize = 30_000;

fn genome() -> Vec<u8> {
    let mut x = 0x0123_4567_89AB_CDEF_u64;
    let mut g: Vec<u8> = (0..GENOME)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 40) as usize & 3]
        })
        .collect();
    // A dispersed repeat, one copy reversed, and a tandem one.
    let unit = g[5000..5600].to_vec();
    g[15_000..15_600].copy_from_slice(&unit);
    g[20_000..20_600].copy_from_slice(&revcomp(&unit));
    for i in 25_000..25_400 {
        g[i] = g[25_000 + i % 7];
    }
    g
}

fn length() -> impl Strategy<Value = usize> {
    prop_oneof![
        5 => 90usize..160,
        3 => 0usize..90,
        2 => 160usize..520,
        1 => 1000usize..1100,
    ]
}

fn sim() -> impl Strategy<Value = Sim> {
    let edits = prop_oneof![
        3 => Just(vec![]),
        3 => proptest::collection::vec(
            (any::<usize>(), prop::sample::select(&b"ACGTNNacgtRYn.\0\xff"[..])), 1..6),
        1 => proptest::collection::vec(
            (any::<usize>(), prop::sample::select(&b"ACGT"[..])), 6..60),
    ];
    (
        0..GENOME,
        length(),
        any::<bool>(),
        proptest::option::weighted(0.15, 0..GENOME),
        edits,
        proptest::option::weighted(0.1, (any::<usize>(), 0usize..80)),
        proptest::bool::weighted(0.1),
    )
        .prop_map(|(at, len, rc, jump, edits, lower, junk)| Sim {
            at,
            len,
            rc,
            jump,
            edits,
            lower,
            junk,
        })
}

impl Sim {
    fn bases(&self, g: &[u8]) -> Vec<u8> {
        let span = |at: usize, n: usize| {
            let at = at.min(g.len() - n);
            &g[at..at + n]
        };
        let mut s = match self.jump {
            Some(j) => [
                span(self.at, self.len / 2),
                span(j, self.len - self.len / 2),
            ]
            .concat(),
            None => span(self.at, self.len).to_vec(),
        };
        if self.junk {
            let mut x = self.at as u32 | 1;
            for b in &mut s {
                x = x.wrapping_mul(747_796_405).wrapping_add(2_891_336_453);
                *b = b"ACGT"[(x >> 28) as usize & 3];
            }
        }
        if self.rc {
            s = revcomp(&s);
        }
        for &(i, b) in &self.edits {
            let n = s.len().max(1);
            if let Some(x) = s.get_mut(i % n) {
                *x = b;
            }
        }
        if let Some((i, n)) = self.lower {
            let a = i % (s.len() + 1);
            let e = (a + n).min(s.len());
            s[a..e].make_ascii_lowercase();
        }
        s
    }
}

/// Spots of `group` reads. Some are followed by copies of themselves, and in some
/// the reads face each other as mates do.
fn batch() -> impl Strategy<Value = (usize, Vec<Vec<u8>>)> {
    (1usize..=MAX_GROUP).prop_flat_map(|group| {
        let spot = (
            proptest::collection::vec(sim(), group),
            proptest::option::weighted(0.6, 0usize..700),
            0usize..3,
        );
        proptest::collection::vec(spot, 0..40).prop_map(move |spots| {
            let g = genome();
            let mut reads = Vec::new();
            for (mut sims, template, copies) in spots {
                if let Some(t) = template {
                    for j in 1..sims.len() {
                        sims[j].at = sims[0].at + t;
                        sims[j].rc = !sims[0].rc;
                    }
                }
                let spot: Vec<Vec<u8>> = sims.iter().map(|s| s.bases(&g)).collect();
                for _ in 0..=copies {
                    reads.extend(spot.iter().cloned());
                }
            }
            (group, reads)
        })
    })
}

struct Coded {
    rf: Reference,
    hist: Histogram,
    alignments: Vec<Alignment>,
    literals: PackedSeq,
    /// Each slice, its spots, and where its literals start.
    slices: Vec<(Vec<u8>, usize, usize)>,
}

fn encode(rf: Reference, group: usize, seq: &[u8], lens: &[u32], slice_spots: usize) -> Coded {
    let reads = Reads::new(seq.to_vec(), lens, group).unwrap();
    let alignments = map_reads(&rf, &Index::build(&rf, 3), &reads).unwrap();
    let hist = Histogram::of(&rf, &reads, &alignments);
    let mut literals = Vec::new();
    let mut slices = Vec::new();
    for a in (0..reads.spots()).step_by(slice_spots) {
        let spots = a..(a + slice_spots).min(reads.spots());
        let start = literals.len();
        literal_bases(&reads, &alignments, spots.clone(), &mut literals);
        let s = encode_slice(&rf, &hist, &reads, &alignments, spots.clone()).unwrap();
        slices.push((s, spots.len(), start));
    }
    let hist = Histogram::decode(&hist.encode(), &rf).unwrap();
    Coded {
        rf,
        hist,
        alignments,
        literals: PackedSeq::from_bases(&literals),
        slices,
    }
}

impl Coded {
    fn decode(&self, group: usize, max: usize) -> fqxv_shortref::Result<(Vec<u32>, Vec<u8>)> {
        let mut out = (Vec::new(), Vec::new());
        for (i, (s, spots, start)) in self.slices.iter().enumerate() {
            let end = self.slices.get(i + 1).map_or(self.literals.len(), |n| n.2);
            let own = Literals::new(&self.literals, *start..end)?;
            let (l, b) = decode_slice(&self.rf, &self.hist, own, s, group, *spots, max)?;
            out.0.extend(l);
            out.1.extend(b);
        }
        Ok(out)
    }
}

fn lengths(reads: &[Vec<u8>]) -> Vec<u32> {
    reads.iter().map(|r| r.len() as u32).collect()
}

proptest! {
    // Integration tests have no source tree for proptest to keep failures in.
    #![proptest_config(ProptestConfig { failure_persistence: None, ..ProptestConfig::default() })]

    #[test]
    fn round_trips((group, reads) in batch(), slice_spots in 1usize..60) {
        let (seq, lens) = (reads.concat(), lengths(&reads));
        let rf = Reference::from_bases(&genome()).unwrap();
        let c = encode(rf, group, &seq, &lens, slice_spots);
        let (l, s) = c.decode(group, seq.len()).unwrap();
        prop_assert_eq!(l, lens);
        prop_assert!(s == seq, "bases differ");
    }

    /// Damage never panics, and never yields more than was asked for.
    #[test]
    fn damage_is_contained(
        (group, reads) in batch(),
        hits in proptest::collection::vec((any::<usize>(), any::<u8>()), 1..5),
        cut in proptest::option::of(any::<usize>()),
    ) {
        let (seq, lens) = (reads.concat(), lengths(&reads));
        let rf = Reference::from_bases(&genome()).unwrap();
        let mut c = encode(rf, group, &seq, &lens, usize::MAX);
        for (s, ..) in &mut c.slices {
            for &(i, b) in &hits {
                let n = s.len();
                s[i % n] = b;
            }
            if let Some(cut) = cut {
                s.truncate(cut % (s.len() + 1));
            }
        }
        if let Ok((l, s)) = c.decode(group, seq.len()) {
            prop_assert_eq!(l.iter().map(|&x| x as usize).sum::<usize>(), s.len());
            prop_assert!(s.len() <= seq.len());
        }
    }

    #[test]
    fn garbage_never_panics(
        src: Vec<u8>, hist: Vec<u8>, group in 0usize..6, spots in 0usize..100_000,
    ) {
        let rf = Reference::from_bases(&genome()).unwrap();
        let hist = Histogram::decode(&hist, &rf)
            .or_else(|_| Histogram::decode(&Histogram::of(
                &rf, &Reads::new(vec![], &[], 1).unwrap(), &[]).encode(), &rf))
            .unwrap();
        let lits = PackedSeq::from_bases(&genome()[..2000]);
        let own = Literals::new(&lits, 0..2000).unwrap();
        let _ = decode_slice(&rf, &hist, own, &src, group, spots, 1 << 20);
    }
}

/// Without a reference every read is a literal, and that still round-trips.
#[test]
fn empty_reference_and_empty_input() {
    for reads in [vec![], vec![genome()[..150].to_vec(), Vec::new()]] {
        let (seq, lens) = (reads.concat(), lengths(&reads));
        let c = encode(Reference::new(), 2, &seq, &lens, 10);
        assert!(c.alignments.iter().all(|a| a.placements() == 0));
        assert_eq!(c.decode(2, seq.len()).unwrap(), (lens, seq));
    }
}

/// Reads of the reference cost far less than two bits a base. This guards against a
/// change that round-trips but stops finding placements.
#[test]
fn reads_of_the_reference_are_small() {
    let g = genome();
    let mut seq = Vec::new();
    let spots = 4000;
    for i in 0..spots {
        let p = i * 7919 % (GENOME - 400);
        seq.extend_from_slice(&g[p..p + 150]);
        seq.extend(revcomp(&g[p + 200 + i % 40..p + 350 + i % 40]));
    }
    let rf = Reference::from_bases(&g).unwrap();
    let c = encode(rf, 2, &seq, &vec![150; 2 * spots], usize::MAX);
    assert_eq!(c.decode(2, seq.len()).unwrap().1, seq);
    // The tandem repeat has only seven k-mers, perhaps none of them sampled.
    assert!(c.literals.len() < seq.len() / 50);
    let bits = c.slices[0].0.len() * 8 / spots;
    // About 15 for the first position, 1 for its strand and 6 for the template.
    assert!(bits < 30, "{bits} bits a spot");
}

/// A slice says how many bases it holds only by holding them, so the caller's limit
/// must stop it.
#[test]
fn refuses_more_bases_than_allowed() {
    let g = genome();
    let seq = g[..3000].repeat(3);
    let rf = Reference::from_bases(&g).unwrap();
    let c = encode(rf, 1, &seq, &[100; 90], usize::MAX);
    assert!(c.decode(1, seq.len()).is_ok());
    assert!(c.decode(1, seq.len() - 1).is_err());
}

/// The first chunk of an [`Encoder`] over `spots`: the length of the reference it
/// built, and its literal bases.
fn first_chunk(group: usize, spots: &[Vec<Vec<u8>>]) -> (usize, usize) {
    let reads: Vec<Vec<u8>> = spots.concat();
    let lens = lengths(&reads);
    let reads = Reads::new(reads.concat(), &lens, group).unwrap();
    let params = Params {
        index_sample_bits: 2,
        assembly_sample_bits: 2,
        ..Params::default()
    };
    let mut encoder = Encoder::new(params).unwrap();
    let chunk = encoder.begin_chunk(&reads, &[], &[reads.spots()]).unwrap();
    (encoder.reference().len(), chunk.literals(0))
}

/// In pairs like those of 10x, the barcode read is stored as it is and adds nothing to
/// the reference. Where both reads are as short, both are still placed.
#[test]
fn only_short_members_beside_long_ones_stay_out() {
    let g = genome();
    let at = |i: usize, n: usize| g[i..i + n].to_vec();
    let spots = 2000;
    // The barcode reads come from the genome too, so they would be placed if asked.
    let cdna: Vec<Vec<Vec<u8>>> = (0..spots).map(|i| vec![at(i * 13 % 4000, 90)]).collect();
    let pairs: Vec<Vec<Vec<u8>>> = (0..spots)
        .map(|i| vec![at(10_000 + i * 17 % 4000, 28), cdna[i][0].clone()])
        .collect();
    let (alone, alone_literals) = first_chunk(1, &cdna);
    let (paired, paired_literals) = first_chunk(2, &pairs);
    assert_eq!(paired, alone);
    assert_eq!(paired_literals, alone_literals + 28 * spots);

    // As 2x28: both are placed, and the reference holds both regions.
    let short: Vec<Vec<Vec<u8>>> = (0..spots)
        .map(|i| vec![at(i * 13 % 4000, 28), at(10_000 + i * 17 % 4000, 28)])
        .collect();
    let (len, literals) = first_chunk(2, &short);
    assert!(len > 6000, "{len} bases of reference");
    // Most of them: a fifth or so hold no sampled k-mer.
    assert!(literals < 28 * spots, "{literals} literal bases");
}
