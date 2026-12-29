//! The default codes PacBio quality in segments that decode in parallel, without
//! changing what comes out or letting the thread count change the archive.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

/// The fqxv binary under test (set by Cargo for integration tests).
const FQXV: &str = env!("CARGO_BIN_EXE_fqxv");

fn tmp(name: &str) -> PathBuf {
    let mut p = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    p.push(name);
    p
}

fn run(args: &[&str]) {
    let out = Command::new(FQXV).args(args).output().expect("spawn fqxv");
    assert!(
        out.status.success(),
        "fqxv {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

/// PacBio-named long reads with Revio's seven quality values, just over the 16 MiB of
/// bases a block needs for its quality to be segmented.
fn revio_like() -> Vec<u8> {
    const QUALS: &[u8] = b"$+5:?DI";
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = move |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    let mut out = Vec::new();
    for i in 0..900 {
        out.extend_from_slice(format!("@m84000_240101_000000_s1/{i}/ccs\n").as_bytes());
        // Unrelated reads, so that no sequence codec finds overlaps to spend time on.
        out.extend((0..20_000).map(|_| b"ACGT"[next(4)]));
        out.extend_from_slice(b"\n+\n");
        let mut q = 6;
        for _ in 0..20_000 {
            if next(8) == 0 {
                q = next(QUALS.len());
            }
            out.push(QUALS[q]);
        }
        out.push(b'\n');
    }
    out
}

/// Quality-model copies each block's stream calls for: one per segment decoded in
/// parallel, none for a serial stream.
fn copies(archive: &[u8]) -> Vec<usize> {
    let index = fqxv::Index::read(std::io::Cursor::new(archive)).unwrap();
    index
        .groups()
        .iter()
        .map(|g| {
            let r = g.stream_range(fqxv::Stream::Quality);
            let stream = &archive[r.start as usize..r.end as usize];
            fqxv_fqzcomp::decode_memory(stream).unwrap().copies
        })
        .collect()
}

#[test]
fn default_segments_pacbio_quality_and_level_9_does_not() {
    let input = revio_like();
    let fastq = tmp("revio.fastq");
    fs::write(&fastq, &input).unwrap();
    let compress = |name: &str, extra: &[&str]| {
        let out = tmp(name);
        let mut args = vec!["compress", fastq.to_str().unwrap(), "-f", "-q", "-o"];
        args.push(out.to_str().unwrap());
        args.extend_from_slice(extra);
        run(&args);
        (fs::read(&out).unwrap(), out)
    };

    let (archive, path) = compress("revio.fqxv", &["--threads", "4"]);
    assert_eq!(copies(&archive), [7]);
    let (one_thread, _) = compress("revio.1.fqxv", &["--threads", "1"]);
    // The header names no thread count, but the recorded command line does.
    let quality = |a: &[u8]| {
        let index = fqxv::Index::read(std::io::Cursor::new(a)).unwrap();
        let r = index.groups()[0].stream_range(fqxv::Stream::Quality);
        a[r.start as usize..r.end as usize].to_vec()
    };
    assert!(quality(&one_thread) == quality(&archive));

    let out = tmp("revio.out.fastq");
    for threads in ["1", "4"] {
        run(&[
            "decompress",
            path.to_str().unwrap(),
            "-f",
            "-q",
            "--threads",
            threads,
            "-o",
            out.to_str().unwrap(),
        ]);
        assert!(fs::read(&out).unwrap() == input, "{threads} threads");
    }

    let (serial, _) = compress("revio.9.fqxv", &["--level", "9", "--threads", "4"]);
    assert_eq!(copies(&serial), [0]);
}
