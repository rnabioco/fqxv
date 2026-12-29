#![no_main]
//! Fuzz the static-table quality decoder and the table reader.
//!
//! Layout: `[head][one length byte per read][table][stream]`.
//!
//! - `head`: the top bit asks for two reads per spot, the next for lengths counted in
//!   threes (so that reads pass the 252 bases where the cycle context stops growing),
//!   and the low six bits give the number of reads.
//! - `table`: a mode byte. Low three bits above 4 pick a fixed table with every row
//!   set. Otherwise they give the number of quality values, bit 3 asks for rows drawn
//!   from a two-byte seed, and the top four bits count rows given outright as
//!   `[row: u16][three logits]`. The table then goes through its byte form, which
//!   `[bytes cut from its end][changes: low two bits]` and that many `[offset: u16][xor]`
//!   changes damage before it is read back.
//!
//! Every decoder the CPU can run is tried (`decode` picks the fastest; the scalar one
//! is the specification), and they must agree: the same bytes, or an error from each.
//!
//! A table's byte form is 8 KB or more, above the fuzzer's default input length: built
//! from this short form, the table reader and tables of every size are within reach.

use std::sync::LazyLock;

use fqxv_qtable::{CLASSES, Path, ROWS, Table, decode, decode_any, decode_with};
use libfuzzer_sys::fuzz_target;

/// Every row set, from a seed.
fn noise(seed: u64) -> Vec<[i8; 3]> {
    let mut s = seed | 1;
    (0..ROWS)
        .map(|_| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            [s as i8, (s >> 8) as i8, (s >> 16) as i8]
        })
        .collect()
}

static FIXED: LazyLock<Table> =
    LazyLock::new(|| Table::from_parts(b"F:,#", noise(0x9E37_79B9_7F4A_7C15)).unwrap());

/// The input, taken a field at a time.
struct Bytes<'a>(&'a [u8]);

impl Bytes<'_> {
    fn u8(&mut self) -> Option<u8> {
        let (&b, rest) = self.0.split_first()?;
        self.0 = rest;
        Some(b)
    }

    fn u16(&mut self) -> Option<u16> {
        Some(u16::from(self.u8()?) | u16::from(self.u8()?) << 8)
    }
}

/// A table built from the short form and read back from its damaged byte form.
/// `None` when the input runs out or the reader refuses the bytes.
fn built(mode: u8, src: &mut Bytes<'_>) -> Option<Table> {
    let values = &b"F:,#"[..usize::from(mode & 7)];
    let mut rows = if mode & 8 != 0 {
        noise(u64::from(src.u16()?))
    } else {
        vec![[0; 3]; ROWS]
    };
    for _ in 0..mode >> 4 {
        let row = usize::from(src.u16()?) % ROWS;
        rows[row] = [src.u8()? as i8, src.u8()? as i8, src.u8()? as i8];
    }
    let mut bytes = Table::from_parts(values, rows).unwrap().to_bytes();
    let cut = usize::from(src.u8()?);
    bytes.truncate(bytes.len() - cut);
    for _ in 0..src.u8()? & 3 {
        let at = usize::from(src.u16()?) % bytes.len();
        bytes[at] ^= src.u8()?;
    }
    let table = Table::from_bytes(&bytes).ok()?;
    // The reader takes one spelling of each table and no other.
    assert_eq!(table.to_bytes(), bytes);
    Some(table)
}

fuzz_target!(|data: &[u8]| {
    let mut src = Bytes(data);
    let Some(head) = src.u8() else {
        return;
    };
    let group = 1 + usize::from(head >> 7);
    let scale = 1 + 2 * u32::from(head >> 6 & 1);
    let n = usize::from(head & 0x3F) / group * group;
    if src.0.len() < n {
        return;
    }
    let (lens, rest) = src.0.split_at(n);
    let lens: Vec<u32> = lens.iter().map(|&b| u32::from(b) * scale).collect();
    src.0 = rest;
    let Some(mode) = src.u8() else {
        return;
    };
    let own;
    let table = if mode & 7 > 4 {
        &*FIXED
    } else {
        let Some(table) = built(mode, &mut src) else {
            return;
        };
        own = table;
        &own
    };
    let total: usize = lens.iter().map(|&l| l as usize).sum();
    let bases: Vec<u8> = (0..total).map(|i| b"ACGTN"[i % 5]).collect();
    let scalar = decode_with(Path::Scalar, table, src.0, &bases, &lens, group).ok();
    assert!(
        decode(table, src.0, &bases, &lens, group).ok() == scalar,
        "decode and the scalar decoder disagree"
    );
    let classes: Vec<u8> = (0..lens.len()).map(|i| i as u8 % CLASSES).collect();
    let classed = |path| {
        let classes = Some(&classes[..]);
        decode_any(path, table, src.0, &bases, &lens, group, classes).ok()
    };
    let scalar_classed = classed(Path::Scalar);
    for path in [Path::Avx2, Path::Avx512] {
        if path.available() {
            assert!(
                classed(path) == scalar_classed,
                "{path:?} and the scalar decoder disagree on reads with classes"
            );
            let fast = decode_with(path, table, src.0, &bases, &lens, group).ok();
            assert!(fast == scalar, "{path:?} and the scalar decoder disagree");
        }
    }
});
