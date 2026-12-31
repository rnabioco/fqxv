//! Research diagnostics: what each field costs, on reads with a tail and without.
#![allow(clippy::float_arithmetic, clippy::print_stderr, clippy::cast_precision_loss)]

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

use fqxv_range::wide::Encoder;

use crate::model::Coder;

pub(crate) const FIELDS: [&str; 13] = [
    "lengths", "n", "cut", "placements", "free_pos", "template", "long_short", "break",
    "imperfect", "mismatch_flag", "substitute", "repeat", "literal_bases",
];
pub(crate) const REGIONS: [&str; 3] = ["whole_reads", "tail_read_insert", "tail"];
pub(crate) const TAGS: usize = FIELDS.len() * REGIONS.len();
/// 1/1024 bit.
pub(crate) static BITS: [AtomicU64; TAGS] = [const { AtomicU64::new(0) }; TAGS];
/// Reads whole, reads with a tail, tail bases, mismatches by region, literal reads and
/// splits among whole and tail reads.
pub(crate) static COUNTS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];

pub(crate) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("FQXV_METER").is_some())
}

pub(crate) fn count(i: usize, n: usize) {
    COUNTS[i].fetch_add(n as u64, Relaxed);
}

/// What a slice is written with.
pub(crate) trait Sink: Coder {
    fn new() -> Self;
    fn finish(self) -> Vec<u8>;
}

impl Sink for Encoder {
    fn new() -> Self {
        Encoder::new()
    }
    fn finish(self) -> Vec<u8> {
        Encoder::finish(self)
    }
}

pub(crate) struct Meter {
    e: Encoder,
    t: usize,
    bits: [f64; TAGS],
}

impl Sink for Meter {
    fn new() -> Self {
        Meter { e: Encoder::new(), t: 0, bits: [0.0; TAGS] }
    }
    fn finish(self) -> Vec<u8> {
        for (d, b) in BITS.iter().zip(self.bits) {
            d.fetch_add((b * 1024.0) as u64, Relaxed);
        }
        self.e.finish()
    }
}

impl Coder for Meter {
    #[inline]
    fn bit(&mut self, p: u32, bit: bool) -> bool {
        let q = if bit { p } else { 65536 - p };
        self.bits[self.t] += 16.0 - f64::from(q).log2();
        Encoder::bit(&mut self.e, p, bit);
        bit
    }
    #[inline]
    fn interval(&mut self, known: (u32, u32), bits: u32, _f: impl FnOnce(u32) -> (u32, u32)) -> (u32, u32) {
        self.bits[self.t] += f64::from(bits) - f64::from(known.1).log2();
        Encoder::interval(&mut self.e, known.0, known.1, bits);
        known
    }
    #[inline]
    fn raw(&mut self, v: u64, bits: u32) -> u64 {
        self.bits[self.t] += f64::from(bits);
        Encoder::raw(&mut self.e, v, bits);
        v
    }
    #[inline]
    fn tag(&mut self, t: usize) {
        self.t = t;
    }
}

/// Print the sums since the start. The last line printed holds the total, and what the
/// first chunk was coded for on trial must be taken off: `label` tells the lines apart.
pub(crate) fn report(label: &str) {
    if !on() {
        return;
    }
    for (r, region) in REGIONS.iter().enumerate() {
        let mut line = format!("METER {label} {region}");
        for (f, name) in FIELDS.iter().enumerate() {
            let b = BITS[f * 3 + r].load(Relaxed) as f64 / 8192.0;
            line += &format!(" {name}={b:.0}");
        }
        eprintln!("{line}");
    }
    let c: Vec<u64> = COUNTS.iter().map(|c| c.load(Relaxed)).collect();
    eprintln!("METER {label} counts reads_whole={} reads_tail={} tail_bases={} mm_whole={} mm_insert={} mm_tail={} lit_whole={} lit_tail={} split_whole={} split_tail={} dimers={} mirrored={}",
        c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8], c[9], c[10], c[11]);
}
