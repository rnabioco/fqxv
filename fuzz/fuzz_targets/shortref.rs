#![no_main]
//! Fuzz the shared-reference decoders: the coverage histogram and the slice coder.
//!
//! Layout: `[group][spots: u16][histogram length: u8][histogram][slice]`. When the
//! histogram does not decode, a valid one takes its place so that the slice is
//! reached anyway.

use std::sync::LazyLock;

use fqxv_shortref::{Histogram, Literals, PackedSeq, Reads, Reference, decode_slice};
use libfuzzer_sys::fuzz_target;

/// Most bases a slice may yield, well under the fuzzer's memory limit.
const MAX_BASES: usize = 1 << 22;

struct Fixed {
    rf: Reference,
    hist: Histogram,
    literals: PackedSeq,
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
    }
});

fuzz_target!(|data: &[u8]| {
    let Some((&[group, lo, hi, n], rest)) = data.split_first_chunk() else {
        return;
    };
    let f = &*FIXED;
    let (hist, slice) = rest.split_at(rest.len().min(n as usize));
    let hist = Histogram::decode(hist, &f.rf);
    let hist = hist.as_ref().unwrap_or(&f.hist);
    let literals = Literals::new(&f.literals, 0..f.literals.len()).unwrap();
    let spots = usize::from(u16::from_le_bytes([lo, hi]));
    if let Ok((lens, seq)) =
        decode_slice(&f.rf, hist, literals, slice, usize::from(group), spots, MAX_BASES)
    {
        assert!(seq.len() <= MAX_BASES);
        assert_eq!(lens.len(), spots * usize::from(group));
    }
});
