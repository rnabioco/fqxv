#![no_main]
//! Fuzz the read-name tokenizer: the decoder on any bytes (the op-RLE, delta-plane,
//! string-list, coordinate, UUID and number-list paths all size allocations from
//! stream-supplied counts), and the round trip of any names.

use libfuzzer_sys::fuzz_target;

/// What bytes from 0xF0 on stand for in a name, since chance does not find a UUID.
const PIECES: [&str; 16] = [
    "2a7a3c74-d27f-4a25-8807-5a851b2b495c",
    "ebfe2afa-b410-4c4a-a1a0-bec2df5d2c77",
    "EBFE2AFA-B410-4C4A-A1A0-BEC2DF5D2C77",
    "01234567-0123-0123-0123-012345678901",
    "2a7a3c74-d27f-4a25-8807-",
    "-8807-5a851b2b495c",
    ",0,0,0,0,1",
    ",5,1,0,0,0,0,1,0",
    ",255,17,3,999999999",
    ",01",
    ",-1",
    "\tmv:B:c",
    "\tML:B:C",
    " runid=",
    ",",
    ",1",
];

fuzz_target!(|data: &[u8]| {
    // A stream opens with its version. Encoding takes far longer than refusing one.
    if let Some(0..=4) = data.first() {
        let _ = fqxv_tokenizer::decode(data);
        return;
    }
    // Other bytes are names, one a line: every form restores them, and the newer ones are
    // no larger.
    let mut text = Vec::new();
    for &b in data {
        match b.checked_sub(0xF0) {
            Some(i) => text.extend_from_slice(PIECES[usize::from(i)].as_bytes()),
            None => text.push(b),
        }
    }
    let names: Vec<&[u8]> = text.split(|&b| b == b'\n').collect();
    let plain = fqxv_tokenizer::encode(&names).expect("encode");
    let compact = fqxv_tokenizer::encode_compact(&names).expect("encode_compact");
    let units = fqxv_tokenizer::encode_units(&names).expect("encode_units");
    assert!(compact.len() <= plain.len());
    assert!(units.len() <= compact.len());
    for coded in [&plain, &compact, &units] {
        assert!(fqxv_tokenizer::decode(coded).expect("decode") == names);
    }
});
