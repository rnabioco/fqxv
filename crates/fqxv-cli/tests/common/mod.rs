//! What the CLI tests share. Each test binary compiles its own copy and uses part of it.
#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// The fqxv binary under test (set by Cargo for integration tests).
pub(crate) const FQXV: &str = env!("CARGO_BIN_EXE_fqxv");

/// A path in the temporary directory that Cargo manages. All test binaries share the
/// directory, so names must differ between them.
pub(crate) fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

/// An empty directory of the test's own, whatever other test binaries call theirs.
pub(crate) fn dir(name: &str) -> PathBuf {
    let dir = tmp(&format!("{}-{name}", env!("CARGO_CRATE_NAME")));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Run `cmd`, which must succeed.
pub(crate) fn succeed(cmd: &mut Command) -> Output {
    let out = cmd.output().expect("spawn fqxv");
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{cmd:?} failed: {said}");
    out
}

/// Run fqxv with `args`, which must succeed.
pub(crate) fn run(args: &[&str]) -> Output {
    succeed(Command::new(FQXV).args(args))
}

/// Reads of 100 bases that cover a small genome many times, moved along it by `shift`.
pub(crate) fn covering_reads(
    reads: usize,
    shift: usize,
    name: impl Fn(usize) -> String,
) -> Vec<u8> {
    let mut state = 1u64;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    let genome: Vec<u8> = (0..20_000).map(|_| b"ACGT"[below(4)]).collect();
    let mut out = Vec::new();
    for i in 0..reads {
        let at = (below(genome.len() - 100) + shift) % (genome.len() - 100);
        out.extend_from_slice(format!("@{}\n", name(i)).as_bytes());
        out.extend_from_slice(&genome[at..at + 100]);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&[b'I'; 100]);
        out.push(b'\n');
    }
    out
}
