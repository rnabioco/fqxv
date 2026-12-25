//! Assemble a reference from simulated read pairs and code them against it.
//!
//! ```bash
//! cargo run --release -p fqxv-shortref --example shortref
//! ```

use fqxv_dna::revcomp;
use fqxv_shortref::{
    ChunkLiterals, Encoder, MAX_REFERENCE, Params, Reads, ReferenceDecoder, decode_slice,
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

    // One chunk of one block. Real chunks are larger, and follow one another.
    let mut encoder = Encoder::new(Params::default())?;
    let chunk = encoder.encode_chunk(&reads, &[], &[spots])?;
    let literals = chunk.literals.encode(|_| false)?;
    let slices = &chunk.blocks[0];
    println!(
        "{} bases: reference {} bytes, literals {}, slices {}",
        seq.len(),
        chunk.extend.len(),
        literals.len(),
        slices.iter().map(Vec::len).sum::<usize>(),
    );

    let mut decoder = ReferenceDecoder::new(MAX_REFERENCE);
    let hist = decoder.extend(&chunk.extend)?;
    let literals = ChunkLiterals::decode(&literals, seq.len())?;
    let (_, back) = decode_slice(
        decoder.reference(),
        &hist,
        literals.slice(0)?,
        &slices[0],
        2,
        spots,
        seq.len(),
    )?;
    assert_eq!(back, seq);
    println!("round trip ok");
    Ok(())
}
