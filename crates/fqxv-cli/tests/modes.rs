//! End-to-end tests of the default, `--fast`, `--max-lossy` and the deprecated `--max`.

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

const FQXV: &str = env!("CARGO_BIN_EXE_fqxv");

fn tmp(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name)
}

fn run(args: &[&str]) -> Output {
    let mut cmd = Command::new(FQXV);
    cmd.args(args).args(["--threads", "2"]);
    cmd.env("FQXV_PASSWORD", "a passphrase");
    let out = cmd.output().expect("spawn fqxv");
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    out
}

/// `spots` reads of one mate, covering a small genome many times.
fn reads(mate: u64, spots: usize) -> Vec<u8> {
    let mut state = 1u64;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    let genome: Vec<u8> = (0..20_000).map(|_| b"ACGT"[below(4)]).collect();
    let mut out = Vec::new();
    for i in 0..spots {
        let at = (below(genome.len() - 100) + mate as usize * 37) % (genome.len() - 100);
        out.extend_from_slice(format!("@r:{i} {mate}:N:0\n").as_bytes());
        out.extend_from_slice(&genome[at..at + 100]);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&[b'I'; 100]);
        out.push(b'\n');
    }
    out
}

/// The required-feature byte of an archive's header.
fn features(archive: &str) -> u8 {
    fs::read(archive).unwrap()[6]
}

#[test]
fn single_end_keeps_its_order() {
    let (input, archive, output) = (tmp("m1.fastq"), tmp("m1.fqxv"), tmp("m1.out.fastq"));
    let [i, a, o] = [&input, &archive, &output].map(|p| p.to_str().unwrap());
    fs::write(&input, reads(1, 6000)).unwrap();
    run(&["compress", i, "-o", a, "-f", "--verify"]);
    // The shared-reference bit.
    assert_eq!(features(a), 0x8);
    run(&["decompress", a, "-o", o, "-f"]);
    assert!(fs::read(&output).unwrap() == reads(1, 6000));
}

#[test]
fn pairs_can_be_encrypted() {
    let inputs = [tmp("m2_1.fastq"), tmp("m2_2.fastq")];
    let (archive, prefix) = (tmp("m2.fqxv"), tmp("m2.out"));
    let [i1, i2] = [&inputs[0], &inputs[1]].map(|p| p.to_str().unwrap());
    let [a, o] = [&archive, &prefix].map(|p| p.to_str().unwrap());
    fs::write(&inputs[0], reads(1, 3000)).unwrap();
    fs::write(&inputs[1], reads(2, 3000)).unwrap();
    run(&["compress", i1, i2, "-o", a, "-f", "--encrypt"]);
    // Both feature bits.
    assert_eq!(features(a), 0xa);
    run(&["verify", a]);
    let plain = run(&["decompress", a, "-Z"]).stdout;
    assert_eq!(
        plain.len(),
        reads(1, 3000).len() + reads(2, 3000).len(),
        "{o}"
    );
}

/// Compress `input` with `args` and give the archive.
fn archive(input: &str, name: &str, args: &[&str]) -> (Vec<u8>, String) {
    let path = tmp(name);
    let a = path.to_str().unwrap();
    let out = run(&[&["compress", input, "-o", a, "-f"], args].concat());
    let said = String::from_utf8(out.stderr).unwrap();
    (fs::read(&path).unwrap(), said)
}

/// The quality lines of FASTQ, and everything else.
fn split_quality(fastq: &[u8]) -> (Vec<&[u8]>, Vec<&[u8]>) {
    let lines = fastq.split(|&b| b == b'\n').enumerate();
    let (quality, rest): (Vec<_>, Vec<_>) = lines.partition(|(i, _)| i % 4 == 3);
    (
        quality.into_iter().map(|(_, l)| l).collect(),
        rest.into_iter().map(|(_, l)| l).collect(),
    )
}

#[test]
fn max_is_the_default_and_fast_is_level_5() {
    let input = tmp("m3.fastq");
    let i = input.to_str().unwrap();
    fs::write(&input, reads(1, 6000)).unwrap();
    let (default, said) = archive(i, "m3.fqxv", &[]);
    assert!(!said.contains("deprecated"), "{said}");
    // Whatever else is asked for, `--max` stays lossless and in order.
    let (max, said) = archive(i, "m3m.fqxv", &["--max", "--order", "shuffle", "-l", "2"]);
    assert!(said.contains("deprecated"), "{said}");
    assert!(max == default);

    let (fast, _) = archive(i, "m3f.fqxv", &["--fast"]);
    assert_eq!(fast[6], 0);
    assert!(fast.len() > default.len());
    assert!(fast == archive(i, "m3l.fqxv", &["--level", "5"]).0);
}

#[test]
fn wide_spots_keep_their_order_and_can_be_encrypted() {
    let input = tmp("m4.fastq");
    let i = input.to_str().unwrap();
    fs::write(&input, reads(1, 6000)).unwrap();
    for extra in [&[][..], &["--encrypt"]] {
        let args = [&["--interleaved", "6"], extra].concat();
        archive(i, "m4.fqxv", &args);
        let a = tmp("m4.fqxv");
        let out = run(&["decompress", a.to_str().unwrap(), "-Z"]).stdout;
        assert!(out == reads(1, 6000), "{extra:?}");
    }
}

/// `n` reads named `name` of `len` bases, with qualities from `low` up.
fn varied(name: &str, n: usize, len: usize, low: u8) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        out.extend_from_slice(format!("@{name}.{i} {i}\n").as_bytes());
        out.extend((0..len).map(|j| b"ACGT"[(i * 7 + j * j / 3) % 4]));
        out.extend_from_slice(b"\n+\n");
        out.extend((0..len).map(|j| low + ((i + j * j) % 30) as u8));
        out.push(b'\n');
    }
    out
}

#[test]
fn max_lossy_rounds_quality_and_nothing_else() {
    // Names from SRA say nothing of the platform, so length and quality must.
    let cases = [
        ("short", varied("SRR1", 3000, 100, b'#'), 2, "3"),
        ("ont", varied("SRR2", 40, 3000, b'#'), 4, "4"),
        ("hifi", varied("SRR3", 40, 3000, b'A'), 5, "5"),
    ];
    for (name, fastq, levels, tag) in cases {
        let input = tmp(&format!("m5_{name}.fastq"));
        fs::write(&input, &fastq).unwrap();
        let file = format!("m5_{name}.fqxv");
        // A stream has no name to record, and the archives are compared below.
        let args = ["--max-lossy", "--source-info", "checksums"];
        let (bytes, said) = archive(input.to_str().unwrap(), &file, &args);
        assert!(
            said.contains(&format!("to {levels} levels")),
            "{name}: {said}"
        );
        assert_eq!(bytes[15].to_string(), tag, "{name}");
        let out = run(&["decompress", tmp(&file).to_str().unwrap(), "-Z"]).stdout;
        let ((q0, rest0), (q1, rest1)) = (split_quality(&fastq), split_quality(&out));
        assert!(rest0 == rest1, "{name}");
        assert!(q0 != q1, "{name}");
        let kept: std::collections::HashSet<u8> = q1.concat().into_iter().collect();
        assert!(kept.len() <= levels, "{name}: {kept:?}");

        // From a pipe, whose first reads cannot be read twice.
        let piped = tmp(&format!("m5_{name}.pipe.fqxv"));
        let status = Command::new(FQXV)
            .args([
                "-q",
                "compress",
                "-",
                "--max-lossy",
                "-f",
                "--threads",
                "2",
                "-o",
            ])
            .arg(&piped)
            .stdin(fs::File::open(&input).unwrap())
            .status()
            .unwrap();
        assert!(status.success());
        assert!(fs::read(&piped).unwrap() == bytes, "{name}");
    }
}

#[test]
fn modes_that_contradict_each_other_are_refused() {
    for other in [
        &["--fast"][..],
        &["-l", "3"],
        &["--quality-bin", "bin8"],
        &["--max"],
    ] {
        let out = Command::new(FQXV)
            .args(["compress", "x.fastq", "--max-lossy"])
            .args(other)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{other:?}");
    }
}
