//! Code the sequences of a long-read FASTQ file with the match model and the k-mer graph
//! coder, and report sizes and times.
//!
//! ```text
//! cargo run --release -p fqxv-seq --example longread -- reads.fastq [megabases per block]
//! ```

use std::io::{BufRead, BufReader};
use std::time::Instant;

type Encode = fn(&[u32], &[u8]) -> fqxv_seq::Result<Vec<u8>>;
type Decode = fn(&[u8]) -> fqxv_seq::Result<(Vec<u32>, Vec<u8>)>;

fn report(lens: &[u32], seq: &[u8]) {
    let coders: [(&str, Encode, Decode); 2] = [
        (
            "matchcm",
            fqxv_seq::matchcm::encode,
            fqxv_seq::matchcm::decode,
        ),
        (
            "graphcm",
            fqxv_seq::graphcm::encode,
            fqxv_seq::graphcm::decode,
        ),
    ];
    for (name, encode, decode) in coders {
        let start = Instant::now();
        let coded = encode(lens, seq).expect("encode");
        let encoded = start.elapsed();
        let start = Instant::now();
        let back = decode(&coded).expect("decode");
        let decoded = start.elapsed();
        assert!(
            back.0 == lens && back.1 == seq,
            "{name} does not round-trip"
        );
        println!(
            "{name}: {} bases in {} bytes, {:.4} bits/base, {:.1} s to encode, {:.1} s to decode",
            seq.len(),
            coded.len(),
            coded.len() as f64 * 8.0 / seq.len().max(1) as f64,
            encoded.as_secs_f64(),
            decoded.as_secs_f64(),
        );
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: longread FASTQ [MEGABASES]");
    let block = args.next().map_or(64, |a| a.parse().expect("megabases")) * 1_000_000;
    let file = std::fs::File::open(path).expect("open");
    let (mut lens, mut seq) = (Vec::new(), Vec::new());
    for line in BufReader::new(file).lines().skip(1).step_by(4) {
        let line = line.expect("read");
        lens.push(line.len() as u32);
        seq.extend_from_slice(line.as_bytes());
        if seq.len() >= block {
            report(&lens, &seq);
            lens.clear();
            seq.clear();
        }
    }
    if !lens.is_empty() {
        report(&lens, &seq);
    }
}
