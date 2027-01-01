#![no_main]
//! Fuzz the quality-score (fqzcomp) decoder.

use libfuzzer_sys::fuzz_target;

/// A constant sequence long enough to satisfy any plausible fuzzed length
/// array, so the sequence-conditioned modes are reachable (below).
static SEQ: [u8; 1 << 16] = [b'A'; 1 << 16];

fuzz_target!(|data: &[u8]| {
    // Bounded as the container bounds it: a few bytes can declare gigabytes.
    let decode = |seq: &[u8]| fqxv_fqzcomp::decode_seq_bounded(data, seq, 1 << 20);
    let _ = decode(&[]);
    // The sequence-conditioned modes (3-7) reject any decode whose sequence
    // length differs from the declared total, so the bare `decode` above never
    // reaches their payload paths — including the chunk-table parse and segment
    // fan of modes 5-7. Offer a few fixed sequence
    // lengths; the fuzzer learns length arrays summing to one of them.
    for n in [64usize, 4096, SEQ.len()] {
        let _ = decode(&SEQ[..n]);
    }
    // A stream that stores no read lengths takes those of the sequence: reads of 64.
    for n in [64usize, 4096] {
        let lens = vec![64; n / 64];
        let _ = fqxv_fqzcomp::decode_with_lens(data, &SEQ[..n], Some(&lens), 1 << 20);
    }
});
