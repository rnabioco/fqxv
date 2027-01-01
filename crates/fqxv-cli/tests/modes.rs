//! End-to-end tests of the default, `--fast`, `--lossy-quality` and the deprecated `--max`.

use std::fs;
use std::process::{Command, Output};

mod common;
use common::{FQXV, covering_reads, succeed, tmp};

fn run(args: &[&str]) -> Output {
    let mut cmd = Command::new(FQXV);
    cmd.args(args).args(["--threads", "2"]);
    succeed(cmd.env("FQXV_PASSWORD", "a passphrase"))
}

/// `spots` reads of one mate, covering a small genome many times.
fn reads(mate: u64, spots: usize) -> Vec<u8> {
    covering_reads(spots, mate as usize * 37, |i| format!("r:{i} {mate}:N:0"))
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
    let (max, said) = archive(i, "m3m.fqxv", &["--max", "--renumber", "-l", "2"]);
    assert!(said.contains("deprecated"), "{said}");
    assert!(max == default);

    let (fast, _) = archive(i, "m3f.fqxv", &["--fast"]);
    assert_eq!(fast[6], 0);
    assert!(fast.len() > default.len());
    assert!(fast == archive(i, "m3l.fqxv", &["--fast-level", "5"]).0);
}

#[test]
fn wide_spots_keep_their_order_and_can_be_encrypted() {
    let input = tmp("m4.fastq");
    let i = input.to_str().unwrap();
    fs::write(&input, reads(1, 6000)).unwrap();
    for extra in [&[][..], &["--encrypt"]] {
        let args = [&["--reads-per-spot", "6"], extra].concat();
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
fn lossy_quality_rounds_quality_and_nothing_else() {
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
        let args = ["--lossy-quality", "--source-info", "checksums"];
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
                "--lossy-quality",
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
fn max_lossy_is_a_deprecated_name_for_lossy_quality() {
    let input = tmp("m6.fastq");
    fs::write(&input, varied("SRR4", 3000, 100, b'#')).unwrap();
    let path = input.to_str().unwrap();
    let args = ["--lossy-quality", "--source-info", "checksums"];
    let (new, said) = archive(path, "m6_new.fqxv", &args);
    assert!(!said.contains("deprecated"), "{said}");
    let args = ["--max-lossy", "--source-info", "checksums"];
    let (old, said) = archive(path, "m6_old.fqxv", &args);
    assert!(said.contains("--max-lossy is deprecated"), "{said}");
    assert!(new == old);
}

#[test]
fn old_spellings_warn_and_write_what_the_new_ones_write() {
    let input = tmp("m7.fastq");
    fs::write(&input, varied("SRR5", 3000, 100, b'#')).unwrap();
    let path = input.to_str().unwrap();
    let made = |file: &str, extra: &[&str]| {
        let args = [extra, &["--source-info", "checksums"]].concat();
        archive(path, file, &args)
    };
    let cases: [(&[&str], &[&str]); 5] = [
        (&["--order", "shuffle"], &["--renumber"]),
        (&["--quality-bin", "bin4"], &["--lossy-quality=bin4"]),
        (&["--level", "3"], &["--fast-level", "3"]),
        (&["--interleaved", "2"], &["--reads-per-spot", "2"]),
        (&["--order", "preserve"], &[]),
    ];
    for (i, (old, new)) in cases.into_iter().enumerate() {
        let (was, said) = made(&format!("m7_{i}_old.fqxv"), old);
        assert!(said.contains("is deprecated"), "{old:?}: {said}");
        let (is, said) = made(&format!("m7_{i}_new.fqxv"), new);
        assert!(!said.contains("is deprecated"), "{new:?}: {said}");
        assert!(was == is, "{old:?}");
    }
    // A lossy table can be named with --fast, and the bare flag picks one.
    assert!(
        made("m7_fast.fqxv", &["--fast", "--lossy-quality"])
            .1
            .contains("to 2 levels")
    );
}

#[test]
fn modes_that_contradict_each_other_are_refused() {
    for other in [&["--quality-bin", "bin8"][..], &["--max-lossy"], &["--max"]] {
        let out = Command::new(FQXV)
            .args(["compress", "x.fastq", "--lossy-quality"])
            .args(other)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{other:?}");
    }
}
