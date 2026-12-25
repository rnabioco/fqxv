//! Code a block of reads held as arrays on every path the CPU has, check that they
//! all write the same bytes, and report sizes, speeds and a hash of the stream.
//!
//! `qtable_probe PREFIX fit` fits a table to the reads; `qtable_probe PREFIX TABLE.msq`
//! uses a table in the design prototype's layout (40 header bytes, then three bytes a
//! row), so that this crate's stream can be compared with the prototype's.
//! `PREFIX.q.npy` holds quality scores, `PREFIX.b.npy` base codes (0-3, 4 for other) and
//! `PREFIX.len.npy` 32-bit read lengths; reads are pairs.
//!
//! `QTABLE_PROBE_PATHS=avx2,avx512` limits the run to the paths named.
//!
//! Speeds are MB of qualities per second on one thread, the best of
//! `QTABLE_PROBE_REPS` passes (default 3) over each block, as the prototype timed
//! itself. Encoding takes quality bytes and base letters, as the crate does.

use std::time::Instant;

use fqxv_qtable::{Path, ROWS, Reads, Table, decode_with, encode_with};

fn npy(path: &str) -> Vec<u8> {
    let d = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let header = u16::from_le_bytes([d[8], d[9]]) as usize;
    d[10 + header..].to_vec()
}

/// The shortest of `reps` runs of `f`, in seconds.
fn best(reps: usize, mut f: impl FnMut()) -> f64 {
    (0..reps)
        .map(|_| {
            let t0 = Instant::now();
            f();
            t0.elapsed().as_secs_f64()
        })
        .fold(f64::MAX, f64::min)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let prefix = &a[1];
    let reps: usize = std::env::var("QTABLE_PROBE_REPS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(3)
        .max(1);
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

    // Every path the CPU has, or those named in QTABLE_PROBE_PATHS (comma separated).
    let only = std::env::var("QTABLE_PROBE_PATHS").unwrap_or_default();
    let paths: Vec<Path> = Path::ALL
        .into_iter()
        .filter(|p| p.available())
        .filter(|p| {
            only.is_empty()
                || only
                    .split(',')
                    .any(|n| n == format!("{p:?}").to_lowercase())
        })
        .collect();
    assert!(
        !paths.is_empty(),
        "QTABLE_PROBE_PATHS names no path this CPU has"
    );
    // A first small block on every path, so that nothing one-off (the vector
    // coders' form of the table) lands in a timed pass.
    let first = lens.len().min(2);
    let n: usize = lens[..first].iter().map(|&l| l as usize).sum();
    let warm = Reads {
        quals: &quals[..n],
        bases: &bases[..n],
        lens: &lens[..first],
        group: 2,
    };
    for &path in &paths {
        encode_with(path, &table, &warm).expect("encode");
    }

    // Blocks of a million reads, as the prototype cuts them.
    let (mut bytes, mut hash, mut ok) = (0usize, 0xcbf2_9ce4_8422_2325u64, true);
    let (mut enc_s, mut dec_s) = (vec![0f64; paths.len()], vec![0f64; paths.len()]);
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
        let mut coded: Option<Vec<u8>> = None;
        for (i, &path) in paths.iter().enumerate() {
            let mut c = Vec::new();
            enc_s[i] += best(reps, || {
                c = encode_with(path, &table, &block).expect("encode");
            });
            match &coded {
                None => coded = Some(c),
                Some(first) => assert!(*first == c, "{path:?} wrote different bytes"),
            }
        }
        let coded = coded.expect("at least one path runs");
        for &b in &coded {
            hash = (hash ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
        bytes += coded.len();
        for (i, &path) in paths.iter().enumerate() {
            let mut back = Vec::new();
            dec_s[i] += best(reps, || {
                back =
                    decode_with(path, &table, &coded, block.bases, block.lens, 2).expect("decode");
            });
            ok &= back == block.quals;
        }
        (r0, at) = (r1, at + n);
    }
    let mb = quals.len() as f64 / 1e6;
    let speeds: Vec<String> = paths
        .iter()
        .enumerate()
        .map(|(i, path)| {
            let name = format!("{path:?}").to_lowercase();
            format!(
                "\"{name}_enc_MBps\":{:.1},\"{name}_dec_MBps\":{:.1}",
                mb / enc_s[i],
                mb / dec_s[i]
            )
        })
        .collect();
    println!(
        "{{\"arr\":\"{prefix}\",\"table\":\"{}\",\"verified\":{ok},\"paths_same_bytes\":true,\"bytes\":{bytes},\"stream_fnv\":\"{hash:016x}\",\"table_bytes\":{},\"rows_used\":{},\"fit_s\":{fit_s:.2},\"reps\":{reps},{}}}",
        a[2],
        table.to_bytes().len(),
        table.rows_used(),
        speeds.join(",")
    );
}
