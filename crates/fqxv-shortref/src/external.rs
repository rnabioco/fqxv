//! RESEARCH PROTOTYPE, not for release: a reference the user supplies.
//!
//! Environment variables steer it, so that no interface has to be settled:
//!
//! - `FQXV_EXT`: plain FASTA files, joined by `:`. Encoder and decoder need the same.
//! - `FQXV_EXT_HINT`: more FASTA files, for the encoder only. The reference starts from them
//!   too, but what it keeps of them is stored as copies of `FQXV_EXT`, so that a decoder
//!   does not need them.
//! - `FQXV_EXT_MODE`: `source` builds the reference from the reads as always and only
//!   stores it as copies of the external one. `seed` starts from the external reference
//!   and adds what the reads have besides. `used` (the default) is `seed`, then drops
//!   what no read lies on.
//! - `FQXV_EXT_GAP`: in `used`, unread stretches up to this long are kept.
//! - `FQXV_EXT_VOTE=0`: do not correct the reference by the learned reads.
//! - `FQXV_EXT_SPLIT=1`: split reads may be assembled into contigs of their own.
//! - `FQXV_EXT_MINREADS`: fewest reads in an added contig. `FQXV_EXT_SINGLE=0`: never add
//!   a read on its own.
//! - `FQXV_EXT_HET=n`: list the sites where at least `n` learned reads, and a fifth, have
//!   one other base, and code which of the two each read has.
//! - `FQXV_EXT_PRUNE=1`: drop added contigs that save the learned reads less than they cost.
//! - `FQXV_METER=1`: account for the bytes of every field.
//!
//! In every mode the archive opens with a rewrite frame whose copies come from the
//! external reference, so a decoder only has to start from that instead of from nothing.
#![allow(clippy::float_arithmetic, clippy::print_stderr, missing_docs)]

use std::io::BufRead;
use std::sync::{Mutex, OnceLock};

use crate::packed::PackedSeq;
use crate::reference::Reference;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode {
    Source,
    Seed,
    Used,
}

#[derive(Debug)]
pub(crate) struct External {
    pub(crate) rf: Reference,
    /// With the hints.
    hinted: Option<Reference>,
    pub(crate) digest: u64,
    pub(crate) mode: Mode,
}

impl External {
    /// What the encoder starts from.
    pub(crate) fn seed(&self) -> &Reference {
        self.hinted.as_ref().unwrap_or(&self.rf)
    }
}

pub(crate) fn number(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// The external reference, if there is one.
pub(crate) fn get() -> Option<&'static External> {
    static EXT: OnceLock<Option<External>> = OnceLock::new();
    EXT.get_or_init(|| {
        let paths = std::env::var("FQXV_EXT").ok().filter(|p| !p.is_empty())?;
        let mode = match std::env::var("FQXV_EXT_MODE").as_deref() {
            Ok("source") => Mode::Source,
            Ok("seed") => Mode::Seed,
            Ok("used") | Err(_) => Mode::Used,
            Ok(m) => panic!("FQXV_EXT_MODE={m}?"),
        };
        let start = std::time::Instant::now();
        let mut rf = Reference::new();
        rf.open();
        for path in paths.split(':') {
            load(path, &mut rf.seq);
        }
        rf.close();
        assert!(
            rf.len() < crate::MAX_REFERENCE,
            "the external reference is over 2^32 bases"
        );
        let digest = digest(&rf.seq);
        eprintln!(
            "EXT bases={} digest={digest:016x} mode={mode:?} load_s={:.1}",
            rf.end() - crate::PAD,
            start.elapsed().as_secs_f64()
        );
        let hints = std::env::var("FQXV_EXT_HINT")
            .ok()
            .filter(|p| !p.is_empty());
        let hinted = hints.map(|paths| {
            let mut all = rf.clone();
            all.open();
            for path in paths.split(':') {
                load(path, &mut all.seq);
            }
            all.close();
            assert!(all.len() < crate::MAX_REFERENCE, "over 2^32 bases");
            eprintln!("EXT hint_bases={}", all.len() - rf.len());
            all
        });
        Some(External {
            rf,
            hinted,
            digest,
            mode,
        })
    })
    .as_ref()
}

/// What the chain of reference states starts from: 0 without an external reference.
#[must_use]
pub fn external_digest() -> u64 {
    get().map_or(0, |e| e.digest)
}

/// Append the bases of a FASTA file, without N and without alternate loci.
fn load(path: &str, out: &mut PackedSeq) {
    let f = std::fs::File::open(path).unwrap_or_else(|e| panic!("reference {path}: {e}"));
    let mut r = std::io::BufReader::with_capacity(1 << 22, f);
    let mut line = Vec::new();
    let mut skip = false;
    let mut kept = Vec::new();
    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line).expect("read reference");
        if n == 0 || line[0] == b'>' {
            if kept.len() > 1 << 24 || n == 0 {
                out.extend_bases(&kept);
                kept.clear();
            }
            if n == 0 {
                break;
            }
            let name = line.split(u8::is_ascii_whitespace).next().unwrap_or(&[]);
            skip = name.ends_with(b"_alt");
            continue;
        }
        if !skip {
            kept.extend(
                line.iter()
                    .map(u8::to_ascii_uppercase)
                    .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T')),
            );
        }
    }
}

fn digest(s: &PackedSeq) -> u64 {
    let mut h = s.len() as u64 ^ 0x9E37_79B9_7F4A_7C15;
    for i in (0..s.len()).step_by(32) {
        h = (h ^ s.word(i)).wrapping_mul(0xFF51_AFD7_ED55_8CCD);
        h ^= h >> 32;
    }
    h | 1
}

pub(crate) fn metering() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("FQXV_METER").is_some())
}

pub(crate) const FIELDS: [&str; 14] = [
    "len_repeat_n",
    "placements",
    "class",
    "pos_lead",
    "pos_mate",
    "pos_split",
    "strand",
    "template",
    "long_short",
    "break",
    "imperfect",
    "mm_flag",
    "mm_base",
    "site_base",
];
pub(crate) const PATHS: [&str; 4] = ["external", "both", "novel", "literal"];

/// Bits by field, and bits, reads and mismatches by path.
#[derive(Debug, Clone, Default)]
pub(crate) struct Tally {
    pub(crate) field: [f64; FIELDS.len()],
    pub(crate) path_bits: [f64; 4],
    pub(crate) path_reads: [u64; 4],
    pub(crate) path_bases: [u64; 4],
    pub(crate) split_reads: u64,
    pub(crate) imperfect_reads: u64,
    pub(crate) mismatches: u64,
}

static TALLY: Mutex<Option<Tally>> = Mutex::new(None);

pub(crate) fn add_tally(t: &Tally) {
    let mut g = TALLY.lock().expect("tally");
    let a = g.get_or_insert_default();
    for (x, y) in a.field.iter_mut().zip(&t.field) {
        *x += y;
    }
    for i in 0..4 {
        a.path_bits[i] += t.path_bits[i];
        a.path_reads[i] += t.path_reads[i];
        a.path_bases[i] += t.path_bases[i];
    }
    a.split_reads += t.split_reads;
    a.imperfect_reads += t.imperfect_reads;
    a.mismatches += t.mismatches;
}

pub(crate) fn reset_tally() {
    *TALLY.lock().expect("tally") = None;
}

/// The totals so far. The last such line of a run counts.
pub(crate) fn print_tally() {
    let g = TALLY.lock().expect("tally");
    let Some(t) = g.as_ref() else { return };
    let f: Vec<String> = FIELDS
        .iter()
        .zip(&t.field)
        .map(|(n, b)| format!("{n}={:.0}", b / 8.0))
        .collect();
    let total: f64 = t.field.iter().sum::<f64>() / 8.0;
    eprintln!(
        "METER slices={total:.0} {} split_reads={} imperfect_reads={} mismatches={}",
        f.join(" "),
        t.split_reads,
        t.imperfect_reads,
        t.mismatches
    );
    for i in 0..4 {
        eprintln!(
            "METERPATH {} reads={} bases={} slice_bytes={:.0}",
            PATHS[i],
            t.path_reads[i],
            t.path_bases[i],
            t.path_bits[i] / 8.0
        );
    }
}
