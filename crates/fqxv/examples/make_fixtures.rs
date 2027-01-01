//! Regenerate the golden archive fixtures in `crates/fqxv/tests/fixtures/`.
//!
//! ```text
//! cargo run --release -p fqxv --example make_fixtures -- crates/fqxv/tests/fixtures
//! ```
//!
//! The fixtures exist so a later release can prove it still decodes archives an
//! earlier one wrote — the one compatibility property the rest of the suite cannot
//! check, because every other test compares a build against itself.
//!
//! **Regenerating them is almost always the wrong fix for a failing golden test.**
//! A mismatch means this build no longer reproduces what a previous one wrote,
//! which is exactly the regression the fixtures exist to catch. Regenerate only
//! when deliberately adding a fixture, or when a format change has been made
//! knowingly and gated (see the evolution policy in `docs/design/container.md`) —
//! and in that case keep the old fixtures too, since they must still decode.
//!
//! Inputs are generated here rather than checked in: only the archives and a
//! manifest of the expected decode (length + CRC-32C) are stored, which keeps the
//! directory small enough that each input can have the coverage its codec needs.
//! A fixture whose input is too thin silently falls back to another codec and pins
//! nothing new, so each one is checked against the on-disk bytes it is meant to
//! carry (`tests/support/mod.rs`) before it is written.
//!
//! A fixture that already exists is never rewritten; only missing ones are
//! generated. Those in `fixtures/releases/` were written by release binaries and are no
//! concern of this program.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use fqxv::{
    DecodeOptions, EncryptSpec, KdfParams, Params, Platform, QualityBinning, SharedReference,
    compress, compress_auto, compress_multi,
};

#[path = "../tests/support/mod.rs"]
mod support;

/// Deterministic, dependency-free PRNG (xorshift64*). Reproducibility across
/// platforms matters more here than statistical quality — the fixtures must come
/// out byte-identical wherever they are regenerated.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    /// Roughly normal via the sum of three uniforms; enough structure that the
    /// quality model has something real to model.
    fn quality(&mut self, lo: u8, hi: u8) -> u8 {
        let span = u64::from(hi - lo);
        let s = (self.next() % span + self.next() % span + self.next() % span) / 3;
        lo + s as u8
    }
}

const ACGT: [u8; 4] = *b"ACGT";

fn genome(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| ACGT[rng.below(4)]).collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn mutate(rng: &mut Rng, s: &[u8], per_mille: u64) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    for &b in s {
        match rng.next() % 1000 {
            r if r < per_mille * 6 / 10 => out.push(ACGT[rng.below(4)]),
            r if r < per_mille * 8 / 10 => {}
            r if r < per_mille => {
                out.push(b);
                out.push(ACGT[rng.below(4)]);
            }
            _ => out.push(b),
        }
    }
    out
}

fn illumina(rng: &mut Rng, n: usize, rlen: usize, reference: &[u8], mate: Option<u8>) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let p = rng.below(reference.len() - rlen);
        let mut s = mutate(rng, &reference[p..p + rlen], 2);
        s.resize(rlen, b'A');
        let q: Vec<u8> = (0..s.len()).map(|_| 33 + rng.quality(20, 41)).collect();
        let mut name = format!(
            "@INST7:41:HFXXX:2:{}:{}:{}",
            1101 + i % 8,
            1000 + i,
            2000 + i * 3
        );
        if let Some(m) = mate {
            let _ = write!(name, " {m}:N:0:ATCACG");
        }
        out.extend_from_slice(name.as_bytes());
        out.push(b'\n');
        out.extend_from_slice(&s);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&q);
        out.push(b'\n');
    }
    out
}

fn longread(rng: &mut Rng, n: usize, lo: usize, hi: usize, reference: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let len = lo + rng.below(hi - lo);
        let p = rng.below(reference.len().saturating_sub(len).max(1));
        let mut s = reference[p..(p + len).min(reference.len())].to_vec();
        if rng.next().is_multiple_of(2) {
            s = revcomp(&s);
        }
        let s = mutate(rng, &s, 60);
        let q: Vec<u8> = (0..s.len()).map(|_| 33 + rng.quality(8, 30)).collect();
        out.extend_from_slice(format!("@read_{i:05} runid=fixture\n").as_bytes());
        out.extend_from_slice(&s);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&q);
        out.push(b'\n');
    }
    out
}

/// CRC-32C (Castagnoli), the same polynomial the container uses. Duplicated here
/// rather than exposed from the crate: the manifest is test scaffolding, not API.
fn crc32c(data: &[u8]) -> u32 {
    let mut crc = !0u32;
    for &b in data {
        crc ^= u32::from(b);
        for _ in 0..8 {
            crc = (crc >> 1) ^ (0x82F6_3B78 & (!(crc & 1)).wrapping_add(1));
        }
    }
    !crc
}

fn interleave(a: &[u8], b: &[u8]) -> Vec<u8> {
    let recs = |s: &[u8]| -> Vec<Vec<u8>> {
        let lines: Vec<&[u8]> = s.split(|&c| c == b'\n').collect();
        lines
            .chunks(4)
            .filter(|c| c.len() == 4)
            .map(|c| {
                let mut r = c.join(&b'\n');
                r.push(b'\n');
                r
            })
            .collect()
    };
    let (ra, rb) = (recs(a), recs(b));
    let mut out = Vec::new();
    for (x, y) in ra.iter().zip(&rb) {
        out.extend_from_slice(x);
        out.extend_from_slice(y);
    }
    out
}

/// Records of a FASTQ buffer as `(name, sequence, quality)`.
fn records(s: &[u8]) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
    let lines: Vec<&[u8]> = s.split(|&c| c == b'\n').collect();
    lines
        .chunks(4)
        .filter(|c| c.len() == 4)
        .map(|c| (c[0].to_vec(), c[1].to_vec(), c[3].to_vec()))
        .collect()
}

/// What a fixture's decode must preserve of its input.
#[derive(Clone, Copy)]
enum Expect {
    /// Byte-exact.
    Exact,
    /// Same reads and qualities, in any order, possibly renamed.
    Reordered,
    /// Same names and sequences in order; quality is binned.
    Lossy,
}

struct Fixtures<'a> {
    dir: &'a Path,
    old_manifest: String,
    manifest: String,
}

impl Fixtures<'_> {
    /// Write `name.fqxv` unless it already exists. An existing fixture is never
    /// rewritten and keeps its manifest row verbatim: what an earlier build wrote,
    /// and what it decoded to, is the whole point.
    fn emit(
        &mut self,
        name: &str,
        expect: Expect,
        note: &str,
        build: impl FnOnce() -> (Vec<u8>, Vec<u8>),
    ) {
        let path = self.dir.join(format!("{name}.fqxv"));
        if let Ok(archive) = fs::read(&path) {
            let row = self
                .old_manifest
                .lines()
                .find(|l| l.split('\t').next() == Some(name))
                .unwrap_or_else(|| panic!("`{name}` exists but has no manifest row"));
            let _ = writeln!(self.manifest, "{row}");
            support::assert_exercises(name, &archive);
            println!("  {name:<20} kept      {:?}", support::traits(&archive));
            return;
        }
        let (archive, input) = build();
        let mut decoded = Vec::new();
        fqxv::decompress(
            &archive[..],
            &mut decoded,
            DecodeOptions {
                threads: 1,
                password: Some(support::PASSPHRASE.to_vec()),
                ..DecodeOptions::default()
            },
        )
        .unwrap_or_else(|e| panic!("fixture `{name}` does not round-trip: {e}"));
        match expect {
            Expect::Exact => assert!(decoded == input, "`{name}` did not round-trip"),
            Expect::Reordered => {
                let sorted = |s: &[u8]| {
                    let mut r: Vec<_> = records(s).into_iter().map(|r| (r.1, r.2)).collect();
                    // A read may come back with its quality, in either order.
                    r.sort();
                    r
                };
                assert!(sorted(&decoded) == sorted(&input), "`{name}` lost reads");
            }
            Expect::Lossy => {
                let kept =
                    |s: &[u8]| -> Vec<_> { records(s).into_iter().map(|r| (r.0, r.1)).collect() };
                assert!(
                    kept(&decoded) == kept(&input),
                    "`{name}` did not round-trip"
                );
                assert!(decoded != input, "`{name}` binned nothing");
            }
        }
        let traits = support::traits(&archive);
        println!("  {name:<20} {:>8} B {traits:?}", archive.len());
        support::assert_exercises(name, &archive);
        fs::write(&path, &archive).expect("write fixture");
        let _ = writeln!(
            self.manifest,
            "{name}\t{}\t{}\t{note}",
            decoded.len(),
            crc32c(&decoded)
        );
    }
}

fn run(input: Vec<u8>, params: Params) -> (Vec<u8>, Vec<u8>) {
    let mut out = Vec::new();
    compress(&input[..], &mut out, params).expect("compress");
    (out, input)
}

/// The buffered entry point, the only one that takes the shared-reference path.
fn run_auto(input: Vec<u8>, params: Params) -> (Vec<u8>, Vec<u8>) {
    let mut out = Vec::new();
    compress_auto(&input[..], &mut out, params).expect("compress_auto");
    (out, input)
}

fn record(out: &mut Vec<u8>, name: &str, seq: &[u8], qual: &[u8]) {
    for part in [name.as_bytes(), b"\n", seq, b"\n+\n", qual, b"\n"] {
        out.extend_from_slice(part);
    }
}

/// Reads with a near-constant quality (so the archive stays small) over a
/// reference, with `per_mille` errors.
fn flat_reads(
    rng: &mut Rng,
    n: usize,
    len: usize,
    reference: &[u8],
    per_mille: u64,
    name: impl Fn(usize) -> String,
) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let p = rng.below(reference.len() - len);
        let s = mutate(rng, &reference[p..p + len], per_mille);
        let q: Vec<u8> = (0..s.len())
            .map(|_| if rng.below(500) == 0 { b'5' } else { b'I' })
            .collect();
        record(&mut out, &name(i), &s, &q);
    }
    out
}

/// Reverse-complement every other read: an overlap codec sees through the strand,
/// a plain LZ does not.
fn both_strands(input: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, (name, s, q)) in records(input).into_iter().enumerate() {
        let s = if i % 2 == 0 { s } else { revcomp(&s) };
        record(&mut out, &String::from_utf8(name).unwrap(), &s, &q);
    }
    out
}

/// Reads over a reference whose four quality values follow the bases. Only the
/// table-driven quality coder can use that, so a table pays for itself within a few
/// thousand reads. Reads `wide` take a fifth value, which that coder cannot code.
fn tabled_reads(
    rng: &mut Rng,
    n: usize,
    reference: &[u8],
    wide: std::ops::Range<usize>,
    name: impl Fn(usize) -> String,
) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        let p = rng.below(reference.len() - 100);
        let s = &reference[p..p + 100];
        let mut q: Vec<u8> = s
            .iter()
            .map(|&b| match b {
                b'C' => b':',
                b'G' => b',',
                _ => b'F',
            })
            .collect();
        if wide.contains(&i) {
            q.fill(b'F');
            q[..4].copy_from_slice(b"I5:,");
        } else {
            for v in &mut q {
                if rng.below(25) == 0 {
                    *v = b'#';
                }
            }
        }
        record(&mut out, &name(i), s, &q);
    }
    out
}

fn long_name(i: usize) -> String {
    format!("@read_{i:05} runid=fixture")
}

/// Error-free long reads totalling just over the 16 MiB of quality bases below
/// which quality is never chunked. Everything is highly repetitive so that the
/// archive stays small. `quals` gives the quality at a read position.
fn chunk_sized(rng: &mut Rng, quals: impl Fn(&mut Rng, usize) -> u8) -> Vec<u8> {
    let reference = genome(rng, 30_000);
    let mut out = Vec::new();
    for i in 0..1_700 {
        let p = rng.below(reference.len() - 10_000);
        let q: Vec<u8> = (0..10_000).map(|j| quals(rng, j)).collect();
        record(&mut out, &long_name(i), &reference[p..p + 10_000], &q);
    }
    out
}

/// Each input gets its own seed, so adding a fixture never changes another's.
fn rng(seed: u64) -> Rng {
    Rng(0x5EED_0000_0000_0001 ^ (seed << 20))
}

fn illumina_name(i: usize) -> String {
    format!(
        "@INST7:41:HFXXX:2:{}:{}:{}",
        1101 + i % 8,
        1000 + i,
        2000 + i * 3
    )
}

/// Long reads grouped by overlap, as an archive and its input.
fn grouped_reads(encrypt: Option<EncryptSpec>) -> (Vec<u8>, Vec<u8>) {
    let mut r = rng(21);
    // Reads of four genomes dealt out in turn, so that neighbours in the file
    // have nothing in common.
    let sets: Vec<Vec<u8>> = (0..4)
        .map(|k| {
            let reference = genome(&mut r, 20_000);
            both_strands(&flat_reads(&mut r, 40, 3_000, &reference, 5, |i| {
                long_name(4 * i + k)
            }))
        })
        .collect();
    let lines: Vec<Vec<&[u8]>> = sets
        .iter()
        .map(|s| s.split_inclusive(|&c| c == b'\n').collect())
        .collect();
    let input: Vec<u8> = (0..40)
        .flat_map(|i| lines.iter().flat_map(move |l| &l[4 * i..4 * i + 4]))
        .flat_map(|l| l.iter().copied())
        .collect();
    run_auto(
        input,
        Params {
            platform: Some(Platform::PacBio),
            group_reads: true,
            encrypt,
            block_seq_bytes: 130_000,
            ..Params::default()
        },
    )
}

/// Pairs that are coded against a shared reference, but for one block.
fn shared_pairs(encrypt: Option<EncryptSpec>) -> (Vec<u8>, Vec<u8>) {
    let mut r = rng(30);
    let reference = genome(&mut r, 60_000);
    let (mut r1, mut r2) = (Vec::new(), Vec::new());
    for i in 0..6_000 {
        let name = |m: u8| format!("{} {m}:N:0:ATCACG", illumina_name(i));
        // One block is unlike the genome, too doubtful to enter the reference,
        // and easy for order-k.
        let (mut a, mut b, q) = if (4_500..5_000).contains(&i) {
            let mut low = || (0..100).map(|_| b"AC"[r.below(2)]).collect::<Vec<u8>>();
            (low(), low(), b'+')
        } else {
            let at = r.below(reference.len() - 300);
            let end = at + 200 + r.below(100);
            let a = reference[at..at + 100].to_vec();
            (a, revcomp(&reference[end - 100..end]), b'I')
        };
        if i % 50 == 0 {
            a[r.below(100)] = b'N';
            b[40..50].make_ascii_lowercase();
        }
        if i % 7 == 0 {
            b.truncate(60 + r.below(40));
        }
        record(&mut r1, &name(1), &a, &vec![q; a.len()]);
        record(&mut r2, &name(2), &b, &vec![q; b.len()]);
    }
    let mut out = Vec::new();
    compress_multi(
        vec![Box::new(&r1[..]), Box::new(&r2[..])],
        &mut out,
        Params {
            block_reads: 1_000,
            member_labels: vec!["R1".into(), "R2".into()],
            shared_reference: Some(SharedReference {
                // Too few to cover the genome, so later chunks fill gaps and
                // the rewrite has something to merge.
                first_chunk_spots: 1_000,
                chunk_spots: 1_000,
                rewrite_after: vec![3_000],
                build_first_spots: 0,
                ..SharedReference::default()
            }),
            encrypt,
            ..Params::default()
        },
    )
    .expect("shared_pairs");
    (out, interleave(&r1, &r2))
}

/// Pairs coded against a shared reference, with qualities coded from a table, but for
/// one block of a later chunk. With `unordered`, spots lose their order and names. With
/// `matched`, reads have errors of poor quality, and the table goes by them.
fn shared_static(
    encrypt: Option<EncryptSpec>,
    unordered: bool,
    matched: bool,
) -> (Vec<u8>, Vec<u8>) {
    let mut r = rng(32);
    let reference = genome(&mut r, 30_000);
    let name = |m: u8| move |i: usize| format!("{} {m}:N:0:ATCACG", illumina_name(i));
    let mut reads = |m| {
        let mut f = tabled_reads(&mut r, 9_000, &reference, 6_000..7_500, name(m));
        // Most of the doubtful bases go: with so many, few reads enter the reference.
        let mut nth = 0;
        for q in f.iter_mut().filter(|q| **q == b'#') {
            nth += 1;
            if nth % 8 != 0 {
                *q = b'F';
            }
        }
        if !matched {
            return f;
        }
        let mut out = Vec::new();
        for (i, (name, mut s, mut q)) in records(&f).into_iter().enumerate() {
            for v in q.iter_mut().filter(|v| b",#".contains(v)) {
                *v = b'F';
            }
            if i % 50 == 0 {
                q[7] = b',';
            }
            for _ in 0..[0, 0, 1, 4][i % 4] {
                let at = r.below(s.len());
                s[at] = if s[at] == b'A' { b'C' } else { b'A' };
                q[at] = b'#';
            }
            record(&mut out, std::str::from_utf8(&name).expect("ASCII"), &s, &q);
        }
        out
    };
    let (r1, r2) = (reads(1), reads(2));
    let mut out = Vec::new();
    compress_multi(
        vec![Box::new(&r1[..]), Box::new(&r2[..])],
        &mut out,
        Params {
            block_reads: 3_000,
            static_quality: true,
            shared_reference: Some(SharedReference {
                first_chunk_spots: 6_000,
                chunk_spots: 1_500,
                build_first_spots: 0,
                quality_matches: matched,
                ..SharedReference::default()
            }),
            encrypt,
            reorder: unordered,
            regenerate_names: unordered,
            ..Params::default()
        },
    )
    .expect("shared_static");
    (out, interleave(&r1, &r2))
}

/// Reads that run past their insert, into an adapter: pairs, or the first mates alone.
fn shared_tails(paired: bool) -> (Vec<u8>, Vec<u8>) {
    const AFTER: [&[u8]; 2] = [
        b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACTTAGGCATCTCGTATGCCG",
        b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCG",
    ];
    let mut r = rng(35);
    let reference = genome(&mut r, 30_000);
    let mut files = [Vec::new(), Vec::new()];
    for i in 0..6_000 {
        // Some spots have no insert at all.
        let n = r.below(240).saturating_sub(10);
        let at = r.below(reference.len() - n);
        let insert = &reference[at..at + n];
        for (m, f) in files.iter_mut().enumerate() {
            let insert = if m == 0 {
                insert.to_vec()
            } else {
                revcomp(insert)
            };
            let mut s = [&insert, AFTER[m]].concat();
            s.resize(if i % 7 == 0 { 60 + r.below(40) } else { 100 }, b'G');
            let mut q = vec![b'I'; s.len()];
            if i % 4 == 0 {
                let at = r.below(s.len());
                (s[at], q[at]) = (b"ACGTNa"[r.below(6)], b'5');
            }
            let name = format!("{} {}:N:0:ATCACG", illumina_name(i), m + 1);
            record(f, &name, &s, &q);
        }
    }
    let params = Params {
        block_reads: if paired { 2_000 } else { 1_000 },
        shared_reference: Some(SharedReference {
            first_chunk_spots: 3_000,
            chunk_spots: 1_000,
            build_first_spots: 0,
            ..SharedReference::default()
        }),
        ..Params::default()
    };
    let [r1, r2] = files;
    if !paired {
        return run(r1, params);
    }
    let mut out = Vec::new();
    let readers: Vec<Box<dyn std::io::Read + Send>> = vec![Box::new(&r1[..]), Box::new(&r2[..])];
    compress_multi(readers, &mut out, params).expect("shared_tails");
    (out, interleave(&r1, &r2))
}

/// Short reads of a genome, 18 to 60 bases, with quality over a wide range.
fn uneven_reads(seed: u64, mate: u8) -> Vec<u8> {
    let mut r = rng(seed);
    let reference = genome(&mut r, 5_000);
    let mut r = rng(seed * 8 + u64::from(mate));
    let mut out = Vec::new();
    for i in 0..1_200 {
        let len = 40 + r.below(40);
        let at = r.below(reference.len() - len);
        let q: Vec<u8> = (0..len).map(|_| 33 + r.quality(34, 38)).collect();
        let name = format!("{} {mate}:N:0:ATCACG", illumina_name(i));
        record(&mut out, &name, &reference[at..at + len], &q);
    }
    out
}

fn new_fixtures(f: &mut Fixtures<'_>) {
    let encrypt = || {
        Some(EncryptSpec {
            passphrase: support::PASSPHRASE.to_vec(),
            kdf: KdfParams::DEFAULT,
        })
    };

    f.emit(
        "nonacgt",
        Expect::Exact,
        "order-k exceptions: N, lowercase and IUPAC bases",
        || {
            let mut r = rng(1);
            let reference = genome(&mut r, 5_000);
            let mut out = Vec::new();
            for i in 0..200 {
                let p = r.below(reference.len() - 100);
                let mut s = reference[p..p + 100].to_vec();
                for _ in 0..3 {
                    let at = r.below(100);
                    s[at] = *b"NnacgtRY".get(r.below(8)).unwrap();
                }
                record(&mut out, &illumina_name(i), &s, &[b'F'; 100]);
            }
            run(out, Params::default())
        },
    );

    f.emit(
        "hashed",
        Expect::Exact,
        "hashed high-order sequence tier (-l8+)",
        || {
            let mut r = rng(2);
            let unit = genome(&mut r, 400);
            let reference: Vec<u8> = (0..60).flat_map(|_| mutate(&mut r, &unit, 40)).collect();
            let input = flat_reads(&mut r, 1_500, 100, &reference, 1, illumina_name);
            run(
                input,
                Params {
                    seq_hash_order: 13,
                    seq_hash_bits: 25,
                    ..Params::default()
                },
            )
        },
    );

    f.emit(
        "multiblock",
        Expect::Exact,
        "several row groups in one plain-layout footer",
        || {
            let mut r = rng(3);
            let reference = genome(&mut r, 5_000);
            let input = flat_reads(&mut r, 600, 100, &reference, 2, illumina_name);
            run(
                input,
                Params {
                    block_reads: 200,
                    ..Params::default()
                },
            )
        },
    );

    for (name, binning, note) in [
        (
            "bin8",
            QualityBinning::Bin8,
            "lossy Illumina 8-level binning",
        ),
        (
            "bin4",
            QualityBinning::Bin4,
            "lossy Illumina 4-level binning",
        ),
        ("bin2", QualityBinning::Bin2, "lossy 2-level binning"),
    ] {
        f.emit(name, Expect::Lossy, note, || {
            let mut r = rng(4);
            let reference = genome(&mut r, 5_000);
            let input = illumina(&mut r, 200, 100, &reference, None);
            run(
                input,
                Params {
                    quality_binning: binning,
                    ..Params::default()
                },
            )
        });
    }
    for (name, binning, platform, note) in [
        (
            "bin_ont",
            QualityBinning::BinOnt,
            Platform::Nanopore,
            "lossy ONT binning, long-read quality",
        ),
        (
            "bin_hifi",
            QualityBinning::BinHifi,
            Platform::PacBio,
            "lossy HiFi binning, long-read quality",
        ),
    ] {
        f.emit(name, Expect::Lossy, note, || {
            let mut r = rng(5);
            let reference = genome(&mut r, 3_000);
            let input = longread(&mut r, 30, 800, 1_500, &reference);
            run(
                input,
                Params {
                    quality_binning: binning,
                    platform: Some(platform),
                    ..Params::default()
                },
            )
        });
    }

    f.emit(
        "ont_tiled",
        Expect::Exact,
        "Nanopore multi-reference tiled sequence (best-of-4, wide band)",
        || {
            let mut r = rng(6);
            let reference = genome(&mut r, 6_000);
            let input = longread(&mut r, 120, 1_200, 2_500, &reference);
            let params = |refs| Params {
                platform: Some(Platform::Nanopore),
                tile_band: 768,
                tile_max_refs: refs,
                ..Params::default()
            };
            let single = run(input.clone(), params(1)).0;
            let multi = run(input, params(4));
            assert!(multi.0 != single, "best-of-4 chose nothing new");
            multi
        },
    );

    f.emit(
        "lzma",
        Expect::Exact,
        "raw-sequence LZMA long-read codec",
        || {
            let mut r = rng(7);
            let segments: Vec<Vec<u8>> = (0..20).map(|_| genome(&mut r, 700)).collect();
            let mut out = Vec::new();
            for i in 0..150 {
                // Exact segments in shuffled combinations: long matches, but no
                // linear genome for a consensus to assemble.
                let s: Vec<u8> = (0..3).flat_map(|_| segments[r.below(20)].clone()).collect();
                record(&mut out, &long_name(i), &s, &vec![b'I'; s.len()]);
            }
            run(
                out,
                Params {
                    platform: Some(Platform::PacBio),
                    ..Params::default()
                },
            )
        },
    );

    let hifi = |seed: u64| {
        let mut r = rng(seed);
        let reference = genome(&mut r, 30_000);
        both_strands(&flat_reads(&mut r, 400, 2_000, &reference, 1, long_name))
    };
    let hifi_params = || Params {
        platform: Some(Platform::PacBio),
        block_reads: 25,
        ..Params::default()
    };
    f.emit(
        "longread_ref",
        Expect::Exact,
        "shared whole-file long-read reference frame",
        || run_auto(hifi(8), hifi_params()),
    );

    f.emit(
        "quality_chunked",
        Expect::Exact,
        "chunked long-read quality, context mode 5",
        || {
            let mut r = rng(9);
            let input = chunk_sized(&mut r, |r, _| if r.below(2_000) == 0 { b'5' } else { b'I' });
            // Nanopore never trials the quantizer, so this is mode 5 by construction.
            run(
                input,
                Params {
                    platform: Some(Platform::Nanopore),
                    ..Params::default()
                },
            )
        },
    );
    f.emit(
        "quality_chunked_q",
        Expect::Exact,
        "chunked long-read quality with per-block quantizer, context mode 6",
        || {
            let mut r = rng(10);
            // Neighbouring values that the fixed `q >> 1` context cannot tell
            // apart but that have different successors.
            let input = chunk_sized(&mut r, |r, j| {
                if r.below(2_000) == 0 {
                    b'5'
                } else {
                    b"FHGI"[j % 4]
                }
            });
            run(
                input,
                Params {
                    platform: Some(Platform::PacBio),
                    ..Params::default()
                },
            )
        },
    );

    f.emit(
        "quality_geometry",
        Expect::Exact,
        "long-read quality with sequence-geometry contexts, context mode 7",
        || {
            let mut r = rng(22);
            let reference = genome(&mut r, 6_000);
            let input = longread(&mut r, 30, 800, 1_500, &reference);
            run(
                input,
                Params {
                    platform: Some(Platform::Nanopore),
                    ..Params::default()
                },
            )
        },
    );
    f.emit(
        "quality_feature",
        Expect::Exact,
        "context mode 7 announced by its required-features bit",
        || {
            let mut r = rng(24);
            let reference = genome(&mut r, 4_000);
            let input = longread(&mut r, 8, 600, 900, &reference);
            run(
                input,
                Params {
                    platform: Some(Platform::Nanopore),
                    ..Params::default()
                },
            )
        },
    );
    f.emit(
        "quality_geometry_chunked",
        Expect::Exact,
        "chunked context mode 7 over a small alphabet (ranked symbols)",
        || {
            let mut r = rng(23);
            let input = chunk_sized(&mut r, |r, _| match r.below(4_000) {
                0 => b'5',
                1 => b'+',
                _ => b'I',
            });
            run(
                input,
                Params {
                    platform: Some(Platform::PacBio),
                    ..Params::default()
                },
            )
        },
    );

    let deep = |seed: u64, n: usize| {
        let mut r = rng(seed);
        let reference = genome(&mut r, 30_000);
        flat_reads(&mut r, n, 150, &reference, 0, illumina_name)
    };
    let reorder = || Params {
        reorder: true,
        rescue: true,
        ..Params::default()
    };
    f.emit(
        "reorder_keep",
        Expect::Exact,
        "reorder layout with a stored permutation (--order any)",
        || {
            run(
                deep(11, 8_000),
                Params {
                    keep_order: true,
                    ..reorder()
                },
            )
        },
    );
    f.emit(
        "reorder_discard",
        Expect::Reordered,
        "reorder layout, names coded in clustered order, no permutation",
        || {
            let mut r = rng(12);
            let reference = genome(&mut r, 30_000);
            let input = flat_reads(&mut r, 8_000, 150, &reference, 0, |i| {
                // Unrelated names, so original order buys nothing over clustered.
                let h = Rng(0x9E37_79B9_7F4A_7C15 ^ (i as u64 + 1)).next();
                format!("@{h:016x}")
            });
            run(input, reorder())
        },
    );
    f.emit(
        "reorder_norescue",
        Expect::Reordered,
        "reorder layout with single-contig sequence blocks (--no-rescue)",
        || {
            run(
                deep(13, 6_000),
                Params {
                    rescue: false,
                    regenerate_names: true,
                    ..reorder()
                },
            )
        },
    );
    f.emit(
        "reorder_paired",
        Expect::Exact,
        "G=2 reorder layout (permutation forced)",
        || {
            let mut r = rng(14);
            let reference = genome(&mut r, 30_000);
            let name = |m: u8| move |i: usize| format!("{} {m}:N:0:ATCACG", illumina_name(i));
            let r1 = flat_reads(&mut r, 5_000, 150, &reference, 0, name(1));
            let r2 = flat_reads(&mut r, 5_000, 150, &reference, 0, name(2));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                reorder(),
            )
            .expect("reorder_paired");
            (out, interleave(&r1, &r2))
        },
    );

    f.emit(
        "reorder_rescue",
        Expect::Exact,
        "reorder layout with literal-rescue sequence blocks, no global reference",
        || {
            // Reads that hardly overlap, so a shared reference cannot pay.
            let mut r = rng(17);
            let reference = genome(&mut r, 1_000_000);
            let name = |m: u8| move |i: usize| format!("{} {m}:N:0:ATCACG", illumina_name(i));
            let r1 = flat_reads(&mut r, 40, 100, &reference, 1, name(1));
            let r2 = flat_reads(&mut r, 40, 100, &reference, 1, name(2));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                reorder(),
            )
            .expect("reorder_rescue");
            (out, interleave(&r1, &r2))
        },
    );
    f.emit(
        "reorder_ref_orderk",
        Expect::Exact,
        "reorder global reference coded order-k (not 2-bit LZ)",
        || {
            // Strong short-range structure and no long repeats: an order-k model
            // beats LZ over the 2-bit packing.
            let mut r = rng(18);
            let mut reference = genome(&mut r, 2);
            for i in 2..30_000 {
                let ctx = usize::from(reference[i - 2]) * 7 + usize::from(reference[i - 1]);
                let b = if r.below(100) < 25 {
                    ACGT[r.below(4)]
                } else {
                    ACGT[(ctx / 2) % 4]
                };
                reference.push(b);
            }
            let name = |m: u8| move |i: usize| format!("{} {m}:N:0:ATCACG", illumina_name(i));
            let r1 = flat_reads(&mut r, 4_000, 150, &reference, 0, name(1));
            let r2 = flat_reads(&mut r, 4_000, 150, &reference, 0, name(2));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                reorder(),
            )
            .expect("reorder_ref_orderk");
            (out, interleave(&r1, &r2))
        },
    );

    f.emit(
        "overlap",
        Expect::Exact,
        "per-block overlap-consensus long-read codec",
        || {
            let mut r = rng(19);
            let reference = genome(&mut r, 30_000);
            let input = flat_reads(&mut r, 200, 2_000, &reference, 1, long_name);
            run(
                both_strands(&input),
                Params {
                    platform: Some(Platform::PacBio),
                    ..Params::default()
                },
            )
        },
    );

    f.emit(
        "match_model",
        Expect::Exact,
        "match-model long-read sequence codec, with non-ACGT runs",
        || {
            let mut r = rng(20);
            let reference = genome(&mut r, 40_000);
            let mut input = both_strands(&flat_reads(&mut r, 160, 3_000, &reference, 5, long_name));
            // The sequence line of every seventh read.
            for text in input.split_mut(|&c| c == b'\n').skip(1).step_by(28) {
                text[500..540].fill(b'N');
                text[900] = b'r';
            }
            run(
                input,
                Params {
                    platform: Some(Platform::PacBio),
                    block_reads: 80,
                    ..Params::default()
                },
            )
        },
    );

    f.emit(
        "grouped",
        Expect::Exact,
        "overlapping long reads grouped into blocks, original order stored",
        || grouped_reads(None),
    );

    f.emit(
        "shared_paired",
        Expect::Exact,
        "G=2 short reads against a shared reference: rewritten, extended, one block without it",
        || shared_pairs(None),
    );
    f.emit(
        "shared_parity",
        Expect::Exact,
        "the same reads, with parity on every reference frame",
        || shared_pairs(None),
    );
    f.emit(
        "encrypted_shared",
        Expect::Exact,
        "the same reads encrypted: sealed reference frames",
        || shared_pairs(encrypt()),
    );
    f.emit(
        "shared_single",
        Expect::Exact,
        "short single-end reads against a shared reference",
        || {
            let mut r = rng(31);
            let reference = genome(&mut r, 20_000);
            let input = flat_reads(&mut r, 6_000, 50, &reference, 1, illumina_name);
            run(
                input,
                Params {
                    shared_reference: Some(SharedReference::default()),
                    ..Params::default()
                },
            )
        },
    );

    f.emit(
        "encrypted",
        Expect::Exact,
        "encrypted plain layout (test passphrase)",
        || {
            let mut r = rng(15);
            let reference = genome(&mut r, 5_000);
            let input = illumina(&mut r, 300, 100, &reference, None);
            run(
                input,
                Params {
                    encrypt: encrypt(),
                    ..Params::default()
                },
            )
        },
    );
    f.emit(
        "metadata",
        Expect::Exact,
        "G=2 plain layout with a record of its source files and the user's JSON",
        || {
            let mut r = rng(34);
            let reference = genome(&mut r, 5_000);
            let r1 = illumina(&mut r, 100, 100, &reference, Some(1));
            let r2 = illumina(&mut r, 100, 100, &reference, Some(2));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                Params {
                    member_labels: vec!["R1".into(), "R2".into()],
                    metadata: Some(support::metadata().into()),
                    ..Params::default()
                },
            )
            .expect("metadata");
            (out, interleave(&r1, &r2))
        },
    );
    f.emit(
        "static_paired",
        Expect::Exact,
        "G=2 qualities coded from a quality table; the middle block has a fifth value",
        || {
            let mut r = rng(18);
            let reference = genome(&mut r, 20_000);
            let name = |m: u8| move |i: usize| format!("{} {m}:N:0:ATCACG", illumina_name(i));
            let r1 = tabled_reads(&mut r, 9_000, &reference, 4_000..8_000, name(1));
            let r2 = tabled_reads(&mut r, 9_000, &reference, 4_000..8_000, name(2));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                Params {
                    block_reads: 8_000,
                    static_quality: true,
                    ..Params::default()
                },
            )
            .expect("static_paired");
            (out, interleave(&r1, &r2))
        },
    );
    f.emit(
        "shared_static",
        Expect::Exact,
        "G=2 short reads against a shared reference, qualities coded from a quality table",
        || shared_static(None, false, false),
    );
    f.emit(
        "shared_matched",
        Expect::Exact,
        "G=2 short reads with errors, qualities coded beside where the reads match the reference",
        || shared_static(None, false, true),
    );
    f.emit(
        "shared_tails_paired",
        Expect::Exact,
        "G=2 short reads that run into adapters, coded by templates beside a shared reference",
        || shared_tails(true),
    );
    f.emit(
        "shared_tails_single",
        Expect::Exact,
        "the first mates of the same reads alone",
        || shared_tails(false),
    );
    f.emit(
        "encrypted_shared_static",
        Expect::Exact,
        "the same reads encrypted: sealed reference frames and quality table",
        || shared_static(encrypt(), false, false),
    );
    f.emit(
        "shared_unordered",
        Expect::Reordered,
        "the same reads with their spots sorted by position and numbered",
        || shared_static(None, true, false),
    );
    f.emit(
        "static_reorder",
        Expect::Exact,
        "G=2 reorder layout with qualities coded from a quality table",
        || {
            let mut r = rng(19);
            let reference = genome(&mut r, 20_000);
            let name = |m: u8| move |i: usize| format!("{} {m}:N:0:ATCACG", illumina_name(i));
            let r1 = tabled_reads(&mut r, 6_000, &reference, 0..0, name(1));
            let r2 = tabled_reads(&mut r, 6_000, &reference, 0..0, name(2));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                Params {
                    static_quality: true,
                    ..reorder()
                },
            )
            .expect("static_reorder");
            (out, interleave(&r1, &r2))
        },
    );
    f.emit(
        "names_compact",
        Expect::Exact,
        "G=2 names with flowcell coordinates on a grid; the middle block has other names",
        || {
            let mut r = rng(33);
            let reference = genome(&mut r, 20_000);
            let mut names = Vec::new();
            let (mut x, mut y) = (0, 0);
            for i in 0..9_000 {
                x += 1 + r.below(12) * r.below(4);
                if x > 3_000 {
                    (x, y) = (r.below(9), y + 1);
                }
                let index = [
                    "ATCACGTT+GGCTCTGA",
                    "ATCACGTT+GGCTCAGA",
                    "ATCNCGTT+GGCTCTGA",
                ][r.below(30).saturating_sub(27)];
                names.push(if (4_000..8_000).contains(&i) {
                    format!("@other.{i}")
                } else {
                    // A pitch of 9.04 by 15.66, and a few reads off the grid.
                    let stray = usize::from(r.below(500) == 0) * 4;
                    let (x, y) = (1000 + x * 904 / 100 + stray, 1000 + y * 1566 / 100);
                    format!("@A7:46:HV3:2:1101:{x}:{y} {{}}:N:0:{index}")
                });
            }
            let name = |m: &'static str| |i: usize| names[i].replace("{}", m);
            let r1 = flat_reads(&mut r, 9_000, 40, &reference, 1, name("1"));
            let r2 = flat_reads(&mut r, 9_000, 40, &reference, 1, name("2"));
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                Params {
                    block_reads: 8_000,
                    compact_names: Some(true),
                    ..Params::default()
                },
            )
            .expect("names_compact");
            (out, interleave(&r1, &r2))
        },
    );
    f.emit(
        "names_units",
        Expect::Exact,
        "names with UUIDs and number lists; the middle block has other names",
        || {
            let mut r = rng(41);
            let reference = genome(&mut r, 20_000);
            let mut hex = |n: usize| -> String {
                let digit = |_| char::from(b"0123456789abcdef"[r.below(16)]);
                (0..n).map(digit).collect()
            };
            let mut uuid = || [hex(8), hex(4), hex(4), hex(4), hex(12)].join("-");
            let runs = [uuid(), uuid()];
            let ids: Vec<_> = (0..3_000).map(|_| uuid()).collect();
            let names: Vec<_> = (0..3_000)
                .map(|i| {
                    if (1_000..2_000).contains(&i) {
                        return format!("@other.{i}");
                    }
                    let (id, run) = (&ids[i], &runs[r.below(20) / 19]);
                    // Some reads are a part of another.
                    let parent = if r.below(9) == 0 { &ids[i / 2] } else { id };
                    let mut name =
                        format!("@{id}\tch:i:{}\tRG:Z:{run}\tpi:Z:{parent}", r.below(512));
                    name.push_str("\tsp:B:i,4,8,15,16\tmv:B:c,6");
                    for _ in 0..r.below(60) {
                        name.push_str([",0", ",0", ",0", ",1"][r.below(4)]);
                    }
                    name.push_str("\tML:B:C");
                    for _ in 0..r.below(12) {
                        name.push_str(&format!(",{}", r.below(256)));
                    }
                    name
                })
                .collect();
            let reads = flat_reads(&mut r, 3_000, 40, &reference, 1, |i| names[i].clone());
            run(
                reads,
                Params {
                    block_reads: 1_000,
                    name_units: Some(true),
                    ..Params::default()
                },
            )
        },
    );
    // Read lengths coded, or left to the sequence stream (`CODED_LENS`). Small inputs
    // would not save enough for the writer to choose it, so it is asked for.
    f.emit(
        "lens_orderk",
        Expect::Exact,
        "uneven short reads: lengths coded in method 0, left out of quality",
        || {
            run(
                uneven_reads(50, 1),
                Params {
                    block_reads: 500,
                    coded_lens: Some(1),
                    ..Params::default()
                },
            )
        },
    );
    f.emit(
        "lens_shared",
        Expect::Exact,
        "G=2 uneven reads on a shared reference: quality without lengths",
        || {
            let [r1, r2] = [uneven_reads(51, 1), uneven_reads(51, 2)];
            let mut out = Vec::new();
            let readers: Vec<Box<dyn std::io::Read + Send>> =
                vec![Box::new(&r1[..]), Box::new(&r2[..])];
            let params = Params {
                block_reads: 800,
                coded_lens: Some(2),
                shared_reference: Some(SharedReference {
                    first_chunk_spots: 600,
                    chunk_spots: 400,
                    build_first_spots: 0,
                    always: true,
                    ..SharedReference::default()
                }),
                ..Params::default()
            };
            compress_multi(readers, &mut out, params).expect("lens_shared");
            (out, interleave(&r1, &r2))
        },
    );
    f.emit(
        "lens_reorder",
        Expect::Reordered,
        "reorder layout: lengths coded in the quality stream",
        || {
            run(
                uneven_reads(52, 1),
                Params {
                    reorder: true,
                    keep_order: false,
                    regenerate_names: true,
                    rescue: true,
                    coded_lens: Some(1),
                    ..Params::default()
                },
            )
        },
    );
    for (name, platform, note) in [
        (
            "lens_match",
            Platform::PacBio,
            "uneven long reads: lengths coded in method 5",
        ),
        (
            "lens_graph",
            Platform::Nanopore,
            "uneven long reads: lengths coded in method 7",
        ),
    ] {
        f.emit(name, Expect::Exact, note, || {
            let mut r = rng(53);
            let reference = genome(&mut r, 20_000);
            let mut input = Vec::new();
            for i in 0..160 {
                let len = 1_500 + r.below(1_500);
                let read = flat_reads(&mut r, 1, len, &reference, 5, |_| long_name(i));
                input.extend_from_slice(&read);
            }
            run(
                both_strands(&input),
                Params {
                    platform: Some(platform),
                    block_reads: 80,
                    coded_lens: Some(1),
                    sequence_graph: platform == Platform::Nanopore,
                    ..Params::default()
                },
            )
        });
    }

    f.emit(
        "encrypted_grouped",
        Expect::Exact,
        "the reads of `grouped` encrypted: sealed read order",
        || grouped_reads(encrypt()),
    );
    f.emit(
        "encrypted_longread",
        Expect::Exact,
        "encrypted archive with a sealed long-read reference frame",
        || {
            run_auto(
                hifi(16),
                Params {
                    encrypt: encrypt(),
                    ..hifi_params()
                },
            )
        },
    );
}

fn main() {
    let dir = std::env::args().nth(1).unwrap_or_else(|| {
        eprintln!("usage: make_fixtures <output-dir>");
        std::process::exit(2)
    });
    let dir = Path::new(&dir);
    fs::create_dir_all(dir).expect("create fixture dir");

    let mut rng = Rng(0x0F9C_0DEC_5EED_1234);
    let ref_short = genome(&mut rng, 20_000);
    let ref_long = genome(&mut rng, 6_000);
    let ref_dense = genome(&mut rng, 1_200);
    let mut f = Fixtures {
        dir,
        old_manifest: fs::read_to_string(dir.join("manifest.tsv")).unwrap_or_default(),
        manifest: String::from("# name\texpected_len\texpected_crc32c\tnote\n"),
    };

    // 1. Plain layout, order-k sequence codec — the default path.
    let se = illumina(&mut rng, 400, 100, &ref_short, None);
    f.emit(
        "plain_se",
        Expect::Exact,
        "plain layout, order-k sequence",
        || run(se.clone(), Params::default()),
    );

    // 2. G=2 interleaved, and the only user of the header extension region: the
    //    member-label record, non-critical tag 0x01.
    let r1 = illumina(&mut rng, 200, 100, &ref_short, Some(1));
    let r2 = illumina(&mut rng, 200, 100, &ref_short, Some(2));
    f.emit(
        "paired_labels",
        Expect::Exact,
        "G=2 interleaved, header extension tag 0x01 (member labels)",
        || {
            let mut out = Vec::new();
            compress_multi(
                vec![Box::new(&r1[..]), Box::new(&r2[..])],
                &mut out,
                Params {
                    member_labels: vec!["R1".into(), "R2".into()],
                    ..Params::default()
                },
            )
            .expect("paired_labels");
            (out, interleave(&r1, &r2))
        },
    );

    // 3. The whole-file reorder layout — a different header and block structure
    //    entirely. Order is discarded here because that is the only configuration
    //    in which the layout wins its never-worse gate at a size worth checking in;
    //    with the permutation stored, plain is genuinely smaller and the gate
    //    rightly says so.
    let ro = illumina(&mut rng, 4_000, 100, &ref_dense, None);
    f.emit(
        "reorder",
        Expect::Reordered,
        "whole-file global-cluster reorder layout (order discarded)",
        || {
            run(
                ro.clone(),
                Params {
                    reorder: true,
                    keep_order: false,
                    // What `--order shuffle` sets. Regenerating names is most of why
                    // this layout wins here: it drops the name stream entirely rather
                    // than coding it, which is what tips the never-worse gate at
                    // fixture scale.
                    regenerate_names: true,
                    rescue: true,
                    ..Params::default()
                },
            )
        },
    );

    // 4. Long reads at real coverage, so a cross-read codec wins its gate and the
    //    fixture pins a sequence method byte other than 0. The read names mark it
    //    Nanopore, so that codec is the tiler.
    let lr = longread(&mut rng, 120, 1_200, 2_500, &ref_long);
    f.emit(
        "longread",
        Expect::Exact,
        "Nanopore long reads: tiling sequence codec, single reference",
        || run(lr.clone(), Params::default()),
    );

    new_fixtures(&mut f);

    fs::write(dir.join("manifest.tsv"), f.manifest).expect("write manifest");
    println!("wrote manifest.tsv");
}
