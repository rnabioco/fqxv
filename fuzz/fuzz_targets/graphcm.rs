#![no_main]
//! Fuzz the k-mer graph sequence decoder: raw bytes, then the same bytes as the payload
//! of a well-formed header, so that every input reaches the model loop.

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let _ = fqxv_seq::graphcm::decode(data);
    if let [k, payload @ ..] = data {
        // Version and parameters, then two reads of 1000 bases and no exceptions.
        let mut s = vec![1, 8 + k % 24, 12];
        s.extend_from_slice(&[2, 1, 0xE8, 0x07, 0]);
        s.extend_from_slice(payload);
        let decoded = fqxv_seq::graphcm::decode(&s);
        assert_eq!(decoded.expect("valid header").1.len(), 2000);
    }
});
