#![no_main]
//! Fuzz the container decode entries. Every one must return `Ok`/`Err` on any
//! input, never panic or abort.
//!
//! `verify` is intentionally omitted: its reorder path is the same decode
//! `decompress` already drives, its plain path is a whole-file CRC (not a
//! decode), and it would build an all-cores rayon pool per case. The entries
//! here all stay on a single-thread pool.
//!
//! Seed the corpus from `crates/fqxv/tests/fixtures/*.fqxv` so mutation starts
//! past the magic and the header CRC. Without seeds this target is close to
//! worthless: it has to guess `FQXV` *and* a valid CRC-32C over the 21-byte header
//! prefix before it reaches a single decode path.

use libfuzzer_sys::fuzz_target;
use std::io::{sink, Cursor};

fuzz_target!(|data: &[u8]| {
    let opts = fqxv::DecodeOptions {
        threads: 1,
        // A few bytes can state a repetitive reference of any length.
        max_reference: Some(1 << 22),
        ..Default::default()
    };
    let _ = fqxv::decompress(Cursor::new(data), sink(), opts.clone());
    let _ = fqxv::decompress_recover(Cursor::new(data), sink(), opts);
    let _ = fqxv::inspect(Cursor::new(data));
    let _ = fqxv::expected_reads(Cursor::new(data));
    let Ok(index) = fqxv::Index::read(Cursor::new(data)) else {
        return;
    };
    let groups = index.groups().len();
    if let Ok(mut reader) = fqxv::SequenceReader::new(data, index, Some(1 << 22)) {
        let mut fetch = |r: std::ops::Range<u64>| {
            data.get(r.start as usize..r.end as usize)
                .map(<[u8]>::to_vec)
                .ok_or_else(|| std::io::ErrorKind::UnexpectedEof.into())
        };
        for g in (0..groups.min(4)).rev() {
            let _ = reader.sequence(g, &mut fetch);
            let _ = reader.block(g, &mut fetch);
        }
    }
});
