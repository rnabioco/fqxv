//! Code simulated read pairs against a known reference and report the size.
//!
//! ```bash
//! cargo run --release -p fqxv-shortref --example shortref
//! ```

use fqxv_dna::revcomp;
use fqxv_shortref::{
    Histogram, Index, Literals, PackedSeq, Reads, Reference, decode_slice, encode_slice,
    literal_bases, map_reads,
};

fn main() -> fqxv_shortref::Result<()> {
    let mut state = 1u64;
    let mut below = |n: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as usize % n
    };
    let genome: Vec<u8> = (0..1_000_000).map(|_| b"ACGT"[below(4)]).collect();
    let spots = 100_000;
    let mut seq = Vec::new();
    for _ in 0..spots {
        let (p, template) = (below(genome.len() - 500), 300 + below(200));
        let at = seq.len();
        seq.extend_from_slice(&genome[p..p + 150]);
        seq.extend(revcomp(&genome[p + template - 150..p + template]));
        if below(2) == 0 {
            seq[at + below(300)] = b"ACGTN"[below(5)];
        }
    }
    let reads = Reads::new(seq.clone(), &vec![150; 2 * spots], 2)?;

    let rf = Reference::from_bases(&genome)?;
    let alignments = map_reads(&rf, &Index::build(&rf, 4), &reads)?;
    let hist = Histogram::of(&rf, &reads, &alignments);
    let slice = encode_slice(&rf, &hist, &reads, &alignments, 0..spots)?;
    let mut literals = Vec::new();
    literal_bases(&reads, &alignments, 0..spots, &mut literals);
    println!(
        "{} bases: {} bytes, {} literal bases, histogram {} bytes",
        seq.len(),
        slice.len(),
        literals.len(),
        hist.encode().len(),
    );

    let literals = PackedSeq::from_bases(&literals);
    let own = Literals::new(&literals, 0..literals.len())?;
    let (_, back) = decode_slice(&rf, &hist, own, &slice, 2, spots, seq.len())?;
    assert_eq!(back, seq);
    println!("round trip ok");
    Ok(())
}
