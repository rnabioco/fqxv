//! Setup shared by the reorder probes: read a FASTQ's sequences and put them in the
//! clustered, oriented form the container hands the reorder codec.

use std::fs::File;
use std::io::BufReader;
use std::time::Instant;

/// Minimizer k for clustering — matches the container's `REORDER_K`.
pub(crate) const REORDER_K: usize = 15;

/// The read lengths and concatenated bases of the FASTQ at `path`.
pub(crate) fn read_seqs(path: &str) -> (Vec<u32>, Vec<u8>) {
    let mut reader =
        noodles_fastq::io::Reader::new(BufReader::new(File::open(path).expect("open fastq")));
    let mut rec = noodles_fastq::Record::default();
    let mut lens: Vec<u32> = Vec::new();
    let mut seq: Vec<u8> = Vec::new();
    while reader.read_record(&mut rec).expect("read record") != 0 {
        let s: &[u8] = rec.sequence();
        lens.push(s.len() as u32);
        seq.extend_from_slice(s);
    }
    (lens, seq)
}

/// Global minimizer clustering, as the container computes it over the whole file:
/// the oriented reads in clustered order, and their minimizer anchors.
pub(crate) fn cluster(lens: &[u32], seq: &[u8], k: usize) -> (Vec<Vec<u8>>, Vec<u32>) {
    let t = Instant::now();
    let plan = fqxv_reorder::plan(lens, seq, k);
    eprintln!("plan: {:.1}s", t.elapsed().as_secs_f64());

    // Cumulative offsets into the concatenated seq.
    let mut offs = Vec::with_capacity(lens.len() + 1);
    let mut acc = 0usize;
    for &l in lens {
        offs.push(acc);
        acc += l as usize;
    }
    offs.push(acc);

    let reads = plan
        .order
        .iter()
        .map(|&oi| {
            let oi = oi as usize;
            let s = &seq[offs[oi]..offs[oi + 1]];
            if plan.flip[oi] {
                fqxv_reorder::revcomp(s)
            } else {
                s.to_vec()
            }
        })
        .collect();
    let anchors = plan
        .order
        .iter()
        .map(|&oi| plan.anchor[oi as usize])
        .collect();
    (reads, anchors)
}
