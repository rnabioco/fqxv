#![no_main]
//! Fuzz the read-name tokenizer: the decoder on any bytes (the op-RLE, delta-plane,
//! string-list and coordinate paths all size allocations from stream-supplied counts),
//! and the round trip of any names.

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    // A stream opens with its version. Encoding takes far longer than refusing one.
    if let Some(0..=3) = data.first() {
        let _ = fqxv_tokenizer::decode(data);
        return;
    }
    // Other bytes are names, one a line: both forms restore them, and the compact one is no
    // larger.
    let names: Vec<&[u8]> = data.split(|&b| b == b'\n').collect();
    let plain = fqxv_tokenizer::encode(&names).expect("encode");
    let compact = fqxv_tokenizer::encode_compact(&names).expect("encode_compact");
    assert!(compact.len() <= plain.len());
    for coded in [&plain, &compact] {
        assert!(fqxv_tokenizer::decode(coded).expect("decode") == names);
    }
});
