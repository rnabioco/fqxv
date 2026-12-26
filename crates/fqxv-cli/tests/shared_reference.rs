//! End-to-end CLI tests of the experimental `--shared-reference`.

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
    cmd.output().expect("spawn fqxv")
}

/// Reads that cover a small genome many times.
fn reads() -> Vec<u8> {
    let mut state = 1u64;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    let genome: Vec<u8> = (0..20_000).map(|_| b"ACGT"[below(4)]).collect();
    let mut out = Vec::new();
    for i in 0..6000 {
        let at = below(genome.len() - 100);
        out.extend_from_slice(format!("@r{i}\n").as_bytes());
        out.extend_from_slice(&genome[at..at + 100]);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&[b'I'; 100]);
        out.push(b'\n');
    }
    out
}

#[test]
fn damage_is_reported_and_repaired_on_request() {
    let (input, archive, output) = (tmp("sr.fastq"), tmp("sr.fqxv"), tmp("sr.out.fastq"));
    let [i, a, o] = [&input, &archive, &output].map(|p| p.to_str().unwrap());
    fs::write(&input, reads()).unwrap();
    let out = run(&["compress", i, "-o", a, "-f", "--shared-reference"]);
    assert!(out.status.success());

    let mut bytes = fs::read(&archive).unwrap();
    let frame = bytes.windows(4).position(|w| w == b"FQXR").unwrap();
    bytes[frame + 40] ^= 1;
    fs::write(&archive, &bytes).unwrap();
    let out = run(&["verify", a, "--tsv"]);
    assert!(!out.status.success());
    let report = String::from_utf8(out.stdout).unwrap();
    assert!(report.contains("can be repaired: 0"), "{report}");
    assert!(!run(&["decompress", a, "-o", o, "-f"]).status.success());
    let out = run(&["decompress", a, "-o", o, "-f", "--recover"]);
    assert!(out.status.success());
    assert!(fs::read(&output).unwrap() == reads());
    let said = String::from_utf8(out.stderr).unwrap();
    assert!(said.contains("repaired 1 damaged"), "{said}");

    // Past repair, everything that needs it is lost.
    bytes[frame + 40..frame + 600].fill(0);
    fs::write(&archive, &bytes).unwrap();
    let out = run(&["decompress", a, "-o", o, "-f", "--recover"]);
    let said = String::from_utf8(out.stderr).unwrap();
    assert!(said.contains("could not be repaired"), "{said}");
    assert!(said.contains("6000 read(s) lost"), "{said}");
}

#[test]
fn it_can_be_encrypted() {
    let (input, archive, output) = (tmp("sre.fastq"), tmp("sre.fqxv"), tmp("sre.out.fastq"));
    let [i, a, o] = [&input, &archive, &output].map(|p| p.to_str().unwrap());
    fs::write(&input, reads()).unwrap();
    let args = ["compress", i, "-o", a, "-f", "--shared-reference"];
    let out = run(&[&args[..], &["--encrypt", "--verify"]].concat());
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    // Both feature bits.
    assert_eq!(fs::read(&archive).unwrap()[6], 0xa);
    assert!(run(&["verify", a]).status.success());
    assert!(run(&["decompress", a, "-o", o, "-f"]).status.success());
    assert!(fs::read(&output).unwrap() == reads());
}
