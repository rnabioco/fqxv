//! Code a block of reads held as arrays and report sizes, speeds and a hash of the stream.
//!
//! `qtable_probe PREFIX fit` fits a table to the reads; `qtable_probe PREFIX TABLE.msq`
//! uses a table in the design prototype's layout (40 header bytes, then three bytes a
//! row), so that this crate's stream can be compared with the prototype's.
//! `PREFIX.q.npy` holds quality scores, `PREFIX.b.npy` base codes (0-3, 4 for other) and
//! `PREFIX.len.npy` 32-bit read lengths; reads are pairs.

use std::time::Instant;

use fqxv_qtable::{ROWS, Reads, Table, decode, encode};

fn npy(path: &str) -> Vec<u8> {
    let d = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let header = u16::from_le_bytes([d[8], d[9]]) as usize;
    d[10 + header..].to_vec()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let prefix = &a[1];
    let quals: Vec<u8> = npy(&format!("{prefix}.q.npy"))
        .iter()
        .map(|&q| q + 33)
        .collect();
    let bases: Vec<u8> = npy(&format!("{prefix}.b.npy"))
        .iter()
        .map(|&b| b"ACGTN"[usize::from(b.min(4))])
        .collect();
    let lens: Vec<u32> = npy(&format!("{prefix}.len.npy"))
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| u32::from_le_bytes(*c))
        .collect();
    let all = Reads {
        quals: &quals,
        bases: &bases,
        lens: &lens,
        group: 2,
    };

    let t0 = Instant::now();
    let table = if a[2] == "fit" {
        Table::fit(&all).expect("fit")
    } else {
        let d = std::fs::read(&a[2]).expect("table");
        let rows: Vec<[i8; 3]> = d[40..]
            .as_chunks::<3>()
            .0
            .iter()
            .map(|r| r.map(|v| v as i8))
            .collect();
        assert_eq!(rows.len(), ROWS);
        let mut values: Vec<u8> = quals.clone();
        values.sort_unstable_by(|x, y| y.cmp(x));
        values.dedup();
        Table::from_parts(&values, rows).expect("table")
    };
    let fit_s = t0.elapsed().as_secs_f64();

    // Blocks of a million reads, as the prototype cuts them.
    let (mut bytes, mut hash, mut ok) = (0usize, 0xcbf2_9ce4_8422_2325u64, true);
    let (mut enc_s, mut dec_s) = (0f64, 0f64);
    let (mut r0, mut at) = (0usize, 0usize);
    while r0 < lens.len() {
        let r1 = (r0 + 1_000_000).min(lens.len());
        let n: usize = lens[r0..r1].iter().map(|&l| l as usize).sum();
        let block = Reads {
            quals: &quals[at..at + n],
            bases: &bases[at..at + n],
            lens: &lens[r0..r1],
            group: 2,
        };
        let t0 = Instant::now();
        let coded = encode(&table, &block).expect("encode");
        enc_s += t0.elapsed().as_secs_f64();
        for &b in &coded {
            hash = (hash ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
        bytes += coded.len();
        let t0 = Instant::now();
        let back = decode(&table, &coded, block.bases, block.lens, 2).expect("decode");
        dec_s += t0.elapsed().as_secs_f64();
        ok &= back == block.quals;
        (r0, at) = (r1, at + n);
    }
    let mb = quals.len() as f64 / 1e6;
    println!(
        "{{\"arr\":\"{prefix}\",\"table\":\"{}\",\"verified\":{ok},\"bytes\":{bytes},\"stream_fnv\":\"{hash:016x}\",\"table_bytes\":{},\"rows_used\":{},\"fit_s\":{fit_s:.2},\"enc_MBps\":{:.1},\"dec_MBps\":{:.1}}}",
        a[2],
        table.to_bytes().len(),
        table.rows_used(),
        mb / enc_s,
        mb / dec_s
    );
}
