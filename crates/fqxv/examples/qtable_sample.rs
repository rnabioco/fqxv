//! What a quality table fitted to the head of a file costs against one fitted to an
//! even sample of all of it (`docs/design/static-quality.md`, "Where the table comes
//! from").
//!
//! `qtable_sample fastq R1.fastq [R2.fastq]` reads a FASTQ file or pair;
//! `qtable_sample npy PREFIX...` reads the arrays `fqxv-qtable`'s `qtable_probe` reads
//! (`PREFIX.q.npy`, `PREFIX.b.npy`, `PREFIX.len.npy`, pairs), several prefixes end to
//! end. The reads are cut into blocks of `QTABLE_SAMPLE_BLOCK` reads (default 2^20, the
//! container's default) and every block's qualities are coded four ways: with today's
//! coder, and with a table fitted to an even sample of the whole input, to its first
//! 80,000 spots, and to its first block. Every stream is decoded and compared. A block
//! with a quality value its table lacks is counted at today's coder's size, which is
//! what the container would store.
//!
//! Prints one tab-separated line per block and a JSON summary.

use std::time::Instant;

use fqxv_fqzcomp::QualityBinning;
use fqxv_qtable::{Reads, Table, decode, encode};
use rayon::prelude::*;

/// Quality bytes, base letters and read lengths, reads of a spot adjacent.
#[derive(Default)]
struct Input {
    quals: Vec<u8>,
    bases: Vec<u8>,
    lens: Vec<u32>,
    group: usize,
}

fn npy(path: &str) -> Vec<u8> {
    let d = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let header = u16::from_le_bytes([d[8], d[9]]) as usize;
    d[10 + header..].to_vec()
}

fn from_npy(prefixes: &[String]) -> Input {
    let mut input = Input {
        group: 2,
        ..Input::default()
    };
    for prefix in prefixes {
        input
            .quals
            .extend(npy(&format!("{prefix}.q.npy")).iter().map(|&q| q + 33));
        input.bases.extend(
            npy(&format!("{prefix}.b.npy"))
                .iter()
                .map(|&b| b"ACGTN"[usize::from(b.min(4))]),
        );
        input.lens.extend(
            npy(&format!("{prefix}.len.npy"))
                .as_chunks::<4>()
                .0
                .iter()
                .map(|c| u32::from_le_bytes(*c)),
        );
    }
    input
}

/// The sequence and quality lines of the next record of `text` at `*at`.
fn record<'a>(text: &'a [u8], at: &mut usize) -> Option<(&'a [u8], &'a [u8])> {
    let mut line = || {
        let rest = text.get(*at..).filter(|r| !r.is_empty())?;
        let end = memchr::memchr(b'\n', rest).unwrap_or(rest.len());
        *at += end + 1;
        Some(rest[..end].strip_suffix(b"\r").unwrap_or(&rest[..end]))
    };
    line()?;
    let seq = line()?;
    line()?;
    Some((seq, line()?))
}

fn from_fastq(paths: &[String]) -> Input {
    let texts: Vec<Vec<u8>> = paths
        .iter()
        .map(|p| std::fs::read(p).unwrap_or_else(|e| panic!("{p}: {e}")))
        .collect();
    let mut at = vec![0usize; texts.len()];
    let mut input = Input {
        group: texts.len(),
        ..Input::default()
    };
    'spots: loop {
        for (text, at) in texts.iter().zip(&mut at) {
            let Some((seq, qual)) = record(text, at) else {
                break 'spots;
            };
            assert_eq!(
                seq.len(),
                qual.len(),
                "sequence and quality differ in length"
            );
            input.bases.extend_from_slice(seq);
            input.quals.extend_from_slice(qual);
            input.lens.push(seq.len() as u32);
        }
    }
    input
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let input = match a.get(1).map(String::as_str) {
        Some("fastq") => from_fastq(&a[2..]),
        Some("npy") => from_npy(&a[2..]),
        _ => panic!("usage: qtable_sample fastq R1 [R2] | qtable_sample npy PREFIX..."),
    };
    let g = input.group;
    let block_reads: usize = std::env::var("QTABLE_SAMPLE_BLOCK")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1 << 20);
    let block_reads = (block_reads / g).max(1) * g;
    let mut starts = Vec::with_capacity(input.lens.len() + 1);
    let mut at = 0usize;
    for &l in &input.lens {
        starts.push(at);
        at += l as usize;
    }
    starts.push(at);
    let reads = |r0: usize, r1: usize| Reads {
        quals: &input.quals[starts[r0]..starts[r1]],
        bases: &input.bases[starts[r0]..starts[r1]],
        lens: &input.lens[r0..r1],
        group: g,
    };
    let n = input.lens.len();

    let fit = |label: &str, r1: usize| {
        let t0 = Instant::now();
        let table = Table::fit(&reads(0, r1)).expect("fit");
        (label.to_string(), table, t0.elapsed().as_secs_f64())
    };
    let tables = [
        fit("even", n),
        fit("head80k", n.min(80_000 * g)),
        fit("block0", n.min(block_reads)),
    ];

    let blocks: Vec<(usize, usize)> = (0..n)
        .step_by(block_reads)
        .map(|r0| (r0, (r0 + block_reads).min(n)))
        .collect();
    // Per block: qualities, today's coder, then each table's stream (None: a value it lacks).
    let rows: Vec<(usize, usize, Vec<Option<usize>>)> = blocks
        .par_iter()
        .map(|&(r0, r1)| {
            let block = reads(r0, r1);
            let shipped = fqxv_fqzcomp::encode(block.lens, block.quals, QualityBinning::Lossless)
                .expect("shipped coder");
            let (_, back) = fqxv_fqzcomp::decode(&shipped).expect("shipped decoder");
            assert!(back == block.quals, "shipped coder round trip");
            let sizes = tables
                .iter()
                .map(|(_, table, _)| {
                    let coded = match encode(table, &block) {
                        Ok(c) => c,
                        Err(fqxv_qtable::Error::UnknownValue(_)) => return None,
                        Err(e) => panic!("encode: {e}"),
                    };
                    let back = decode(table, &coded, block.bases, block.lens, g).expect("decode");
                    assert!(back == block.quals, "table coder round trip");
                    Some(coded.len())
                })
                .collect();
            (block.quals.len(), shipped.len(), sizes)
        })
        .collect();

    println!("block\treads\tquals\tshipped\teven\thead80k\tblock0");
    let mut total = [0usize; 4];
    let mut fallbacks = [0usize; 3];
    let mut quals = 0usize;
    for (i, ((r0, r1), (nq, shipped, sizes))) in blocks.iter().zip(&rows).enumerate() {
        let cells: Vec<String> = sizes
            .iter()
            .map(|s| s.map_or_else(|| "-".to_string(), |v| v.to_string()))
            .collect();
        println!("{i}\t{}\t{nq}\t{shipped}\t{}", r1 - r0, cells.join("\t"));
        quals += nq;
        total[0] += shipped;
        for (t, s) in sizes.iter().enumerate() {
            total[t + 1] += s.unwrap_or(*shipped);
            fallbacks[t] += usize::from(s.is_none());
        }
    }
    let per = |t: usize| {
        let (label, table, secs) = &tables[t];
        format!(
            "\"{label}\":{{\"bytes\":{},\"table_bytes\":{},\"values\":{:?},\"fit_s\":{secs:.2},\"fallback_blocks\":{}}}",
            total[t + 1],
            table.to_bytes().len(),
            table.values(),
            fallbacks[t]
        )
    };
    println!(
        "{{\"input\":{:?},\"group\":{g},\"reads\":{n},\"quals\":{quals},\"blocks\":{},\"block_reads\":{block_reads},\"shipped\":{},{},{},{}}}",
        &a[2..],
        blocks.len(),
        total[0],
        per(0),
        per(1),
        per(2)
    );
}
