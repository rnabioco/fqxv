//! End-to-end tests of `--max` on short reads.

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
    run(&["compress", i, "-o", a, "-f", "--max", "--verify"]);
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
    run(&["compress", i1, i2, "-o", a, "-f", "--max", "--encrypt"]);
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
