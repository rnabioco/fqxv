#![no_main]
//! Fuzz the match-model sequence decoder: raw bytes, then the same bytes as the
//! payload of a well-formed header, so that every input reaches the model loop.

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let _ = fqxv_seq::matchcm::decode(data);
    if let [k, sample, order, payload @ ..] = data {
        // Version and parameters, then two reads of 1000 bases and no exceptions.
        let mut s = vec![1, 8 + k % 25, sample % 4, 12, 1 + order % 6];
        s.extend_from_slice(&[2, 1, 0xE8, 0x07, 0]);
        s.extend_from_slice(payload);
        match fqxv_seq::matchcm::decode(&s) {
            Ok((_, seq)) => assert_eq!(seq.len(), 2000),
            // The header is valid, so all that can be wrong is a payload too short for it.
            Err(e) => assert!(e.to_string().contains("payload ends"), "{e}"),
        }
    }
});
