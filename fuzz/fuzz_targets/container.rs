#![no_main]
//! Fuzz the container decode entries. Every one must return `Ok`/`Err` on any
//! input, never panic or abort.
//!
//! `verify` runs only where there is a footer: without one it is the same decode
//! `decompress` already drives. Everything stays on a single-thread pool.
//! `container_records` drives the record readers and `decompress_split`.
//!
//! Seed the corpus from `crates/fqxv/tests/fixtures/*.fqxv`. A fuzz build does not check
//! CRCs (`crc_holds` in `crates/fqxv/src/crc.rs`), so a mutated payload gets to its
//! decoder, but from an empty corpus this target would still have to guess a header,
//! the block framing and a footer first.

use libfuzzer_sys::fuzz_target;
use std::io::{Cursor, sink};

fuzz_target!(|data: &[u8]| {
    let opts = fqxv::DecodeOptions {
        threads: 1,
        // A few bytes can state a repetitive reference of any length.
        max_reference: Some(1 << 22),
        ..Default::default()
    };
    let _ = fqxv::decompress(Cursor::new(data), sink(), opts.clone());
    let _ = fqxv::decompress_recover(Cursor::new(data), sink(), opts.clone());
    let _ = fqxv::inspect(Cursor::new(data));
    if let Ok(Some(_)) = fqxv::expected_reads(Cursor::new(data)) {
        let _ = fqxv::verify(Cursor::new(data), opts);
    }
    let Ok(index) = fqxv::Index::read(Cursor::new(data)) else {
        return;
    };
    let groups = index.groups().len();
    let slice = |r: std::ops::Range<u64>| data.get(r.start as usize..r.end as usize);
    // Quality coded from a quality table, read as a projection would read it.
    let table = index
        .quality_table_ranges()
        .into_iter()
        .flatten()
        .find_map(|r| index.decode_quality_table(slice(r)?).ok());
    if let Some(table) = &table {
        for g in index.groups().iter().take(4) {
            let (Some(seq), Some(qual)) = (
                slice(g.stream_range(fqxv::Stream::Sequence)),
                slice(g.stream_range(fqxv::Stream::Quality)),
            ) else {
                continue;
            };
            if let Ok((lens, bases)) = fqxv::decode_sequence(seq) {
                let _ = fqxv::decode_quality_with_table(qual, &lens, &bases, table);
            }
        }
    }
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
