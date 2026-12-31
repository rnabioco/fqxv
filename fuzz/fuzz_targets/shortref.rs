#![no_main]
//! Fuzz the shared-reference decoders: the coverage histogram and the slice coder.
//!
//! Layout: `[group][spots: u16][histogram length: u8][histogram][slice]`. When the
//! histogram does not decode, a valid one takes its place so that the slice is
//! reached anyway. With the top bit of the group set, that is one of a chunk whose reads
//! run past their inserts, so the slice codes tails.

use std::sync::LazyLock;

use fqxv_shortref::{
    Encoder, Histogram, Literals, PackedSeq, Params, Reads, Reference, ReferenceDecoder,
    decode_slice,
};
use libfuzzer_sys::fuzz_target;

/// Most bases a slice may yield, well under the fuzzer's memory limit.
const MAX_BASES: usize = 1 << 22;

struct Fixed {
    rf: Reference,
    hist: Histogram,
    literals: PackedSeq,
    tailed: (ReferenceDecoder, Histogram),
}

/// The reference and histogram of a chunk of pairs that run into an adapter.
fn tailed() -> (ReferenceDecoder, Histogram) {
    const AFTER: [&[u8]; 2] = [
        b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
        b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA",
    ];
    let mut x = 0x0123_4567_89AB_CDEF_u64;
    let mut base = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x >> 40) as usize & 3
    };
    let codes: Vec<usize> = (0..20_000).map(|_| base()).collect();
    let mut seq = Vec::new();
    for i in 0..3000 {
        let at = i * 37 % (codes.len() - 200);
        let insert = &codes[at..at + i * 7 % 200];
        let forward = insert.iter().map(|&b| b"ACGT"[b]).collect();
        let reverse = insert.iter().rev().map(|&b| b"TGCA"[b]).collect();
        for (mut s, after) in [forward, reverse].into_iter().zip(AFTER) {
            Vec::extend(&mut s, after);
            s.resize(100, b'G');
            seq.extend(s);
        }
    }
    let mut reads = Reads::new(seq, &[100; 6000], 2).unwrap();
    let mut encoder = Encoder::new(Params::default()).unwrap();
    let chunk = encoder.begin_chunk_by_tails(&mut reads, &[], &[3000]).unwrap();
    assert!(encoder.has_tails());
    let mut decoder = ReferenceDecoder::new(1 << 20);
    let hist = decoder.extend(&chunk.finish().unwrap().extend).unwrap();
    (decoder, hist)
}

static FIXED: LazyLock<Fixed> = LazyLock::new(|| {
    let bases: Vec<u8> = (0..60_000u32)
        .map(|i| b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 13) as usize & 3])
        .collect();
    let rf = Reference::from_bases(&bases).unwrap();
    let hist = Histogram::of(&rf, &Reads::new(vec![], &[], 1).unwrap(), &[]);
    Fixed {
        rf,
        hist,
        literals: PackedSeq::from_bases(&bases[..5000]),
        tailed: tailed(),
    }
});

fuzz_target!(|data: &[u8]| {
    let Some((&[group, lo, hi, n], rest)) = data.split_first_chunk() else {
        return;
    };
    let f = &*FIXED;
    let (rf, fixed) = match group & 0x80 {
        0 => (&f.rf, &f.hist),
        _ => (f.tailed.0.reference(), &f.tailed.1),
    };
    let group = usize::from(group & 0x7f);
    let (hist, slice) = rest.split_at(rest.len().min(n as usize));
    let hist = Histogram::decode(hist, rf);
    let hist = hist.as_ref().unwrap_or(fixed);
    let literals = Literals::new(&f.literals, 0..f.literals.len()).unwrap();
    let spots = usize::from(u16::from_le_bytes([lo, hi]));
    if let Ok((lens, seq)) = decode_slice(rf, hist, literals, slice, group, spots, MAX_BASES) {
        assert!(seq.len() <= MAX_BASES);
        assert_eq!(lens.len(), spots * group);
    }
});
