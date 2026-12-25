#![no_main]
//! Fuzz the static-table quality decoder and the table reader.
//!
//! Layout: `[reads per spot: top bit | reads: low six bits][one length byte per read]`
//! `[table length: u16][table][stream]`. When the table does not parse, a fixed one
//! takes its place so that the stream decoder is reached anyway.

use std::sync::LazyLock;

use fqxv_qtable::{ROWS, Table, decode};
use libfuzzer_sys::fuzz_target;

static FIXED: LazyLock<Table> = LazyLock::new(|| {
    let mut s = 0x9E37_79B9_7F4A_7C15u64;
    let rows = (0..ROWS)
        .map(|_| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            [s as i8, (s >> 8) as i8, (s >> 16) as i8]
        })
        .collect();
    Table::from_parts(b"F:,#", rows).unwrap()
});

fuzz_target!(|data: &[u8]| {
    let Some((&head, rest)) = data.split_first() else {
        return;
    };
    let group = 1 + usize::from(head >> 7);
    let n = usize::from(head & 0x3F) / group * group;
    if rest.len() < n + 2 {
        return;
    }
    let lens: Vec<u32> = rest[..n].iter().map(|&b| u32::from(b)).collect();
    let rest = &rest[n..];
    let table_len = usize::from(u16::from_le_bytes([rest[0], rest[1]])).min(rest.len() - 2);
    let (table, stream) = rest[2..].split_at(table_len);
    let table = Table::from_bytes(table).ok();
    let total: usize = lens.iter().map(|&l| l as usize).sum();
    let bases: Vec<u8> = (0..total).map(|i| b"ACGTN"[i % 5]).collect();
    let _ = decode(table.as_ref().unwrap_or(&FIXED), stream, &bases, &lens, group);
});
