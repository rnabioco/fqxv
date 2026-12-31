#![no_main]
//! Fuzz the k-mer graph sequence decoder: raw bytes, then the same bytes as the payload
//! of a well-formed header, so that every input reaches the model loop. Under
//! `--cfg fuzzing` the coder has several lanes in a block of this size.

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let _ = fqxv_seq::graphcm::decode(data);
    if let [k, payload @ ..] = data {
        // Version and parameters, then two reads of 5000 bases and no exceptions.
        let lanes = 1 + (k >> 5) % 2;
        let mut s = vec![2, 8 + k % 24, 12, lanes];
        s.extend_from_slice(&[2, 1, 0x88, 0x27, 0]);
        // The payload, cut between the lanes.
        let first = payload.len() / usize::from(lanes);
        for len in [first, payload.len() - first].into_iter().take(usize::from(lanes)) {
            let mut len = len;
            while len >= 0x80 {
                s.push(len as u8 | 0x80);
                len >>= 7;
            }
            s.push(len as u8);
        }
        s.extend_from_slice(payload);
        match fqxv_seq::graphcm::decode(&s) {
            Ok((_, seq)) => assert_eq!(seq.len(), 10_000),
            // The header is valid, so all that can be wrong is a payload too short for it.
            Err(e) => assert!(e.to_string().contains("payload ends"), "{e}"),
        }
    }
});
