#![no_main]
//! Fuzz what rebuilds the shared reference: a chunk's additions, a rewrite, and the
//! bases of literal reads.
//!
//! Layout: `[which][data]`. The additions and the rewrite apply to a reference that
//! already holds something to copy from.

use std::sync::LazyLock;

use fqxv_shortref::{ChunkLiterals, Encoder, Params, Reads, ReferenceDecoder};
use libfuzzer_sys::fuzz_target;

/// Longest reference, and most literal bases, allowed. Well under the fuzzer's memory
/// limit.
const MAX: usize = 1 << 20;

/// A chunk that adds a few thousand bases to an empty reference.
static FIRST: LazyLock<Vec<u8>> = LazyLock::new(|| {
    let seq: Vec<u8> = (0..6000u32)
        .map(|i| b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 13) as usize & 3])
        .collect();
    let reads = Reads::new(seq, &[100; 60], 1).unwrap();
    let chunk = Encoder::new(Params::default())
        .unwrap()
        .encode_chunk(&reads, &[], &[60])
        .unwrap();
    chunk.extend
});

fuzz_target!(|data: &[u8]| {
    let Some((&which, data)) = data.split_first() else {
        return;
    };
    if which % 3 == 2 {
        if let Ok(l) = ChunkLiterals::decode(data, MAX) {
            for i in 0..l.slices() {
                l.slice(i).unwrap();
            }
        }
        return;
    }
    let mut d = ReferenceDecoder::new(MAX);
    d.extend(&FIRST).unwrap();
    let ok = if which % 3 == 0 {
        d.extend(data).is_ok()
    } else {
        d.rewrite(data).is_ok()
    };
    assert!(!ok || d.reference().len() <= MAX);
});
