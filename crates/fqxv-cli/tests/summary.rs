//! What compress and decompress report when they are done (#466).

use std::fs::{self, File};
use std::process::Command;

mod common;
use common::{FQXV, covering_reads, dir, run, succeed};

fn said(out: std::process::Output) -> String {
    String::from_utf8(out.stderr).unwrap()
}

#[test]
fn summary_reports_what_the_archive_holds() {
    let d = dir("holds");
    let path = |name: &str| d.join(name).to_str().unwrap().to_string();
    let (i, a) = (path("in.fastq"), path("a.fqxv"));
    fs::write(&i, covering_reads(6000, 0, |i| format!("r:{i} 1:N:0"))).unwrap();
    let compress = |extra: &[&str]| said(run(&[&["compress", &i, "-o", &a, "-f"], extra].concat()));
    let decompress = |extra: &[&str]| said(run(&[&["decompress", &a, "-Z"], extra].concat()));

    let default = compress(&[]);
    let third = default.lines().nth(3).unwrap();
    assert_eq!(
        third, "  single-end · 6,000 reads · unknown platform · lossless",
        "{default}"
    );
    assert!(!default.contains("block") && !default.contains("iB"));
    assert!(!decompress(&[]).contains("note:"));

    // How it was coded is for those who ask.
    let detailed = compress(&["-v", "--threads", "1"]);
    assert!(
        detailed.contains("1 block · shared reference (") && detailed.contains("· 1 thread"),
        "{detailed}"
    );

    let set = compress(&["--platform", "nanopore", "--quality-bin", "bin2"]);
    assert!(
        set.contains("· Oxford Nanopore (set) · LOSSY quality (2 levels)\n"),
        "{set}"
    );
    let note = "note: differs from the original: quality scores were rounded to 2 levels\n";
    assert!(decompress(&[]).ends_with(note));
    assert!(!decompress(&["--fasta"]).contains("note:"));
    assert!(!decompress(&["-q"]).contains("note:"));

    let shuffled = compress(&["--order", "shuffle"]);
    assert!(
        shuffled.contains("· lossless sequence and quality · order and names discarded\n"),
        "{shuffled}"
    );
    // The same is known of an archive that is piped in.
    let mut piped = Command::new(FQXV);
    piped.args(["decompress", "-", "-Z"]);
    let piped = said(succeed(piped.stdin(File::open(&a).unwrap())));
    assert!(
        piped.ends_with("read order and names were discarded\n"),
        "{piped}"
    );
}

#[test]
fn stdin_is_measured_by_what_was_read() {
    let d = dir("stdin");
    let (i, a) = (d.join("in.fastq"), d.join("a.fqxv"));
    fs::write(&i, covering_reads(3000, 0, |i| format!("r{i}"))).unwrap();
    let size = |out| said(out).lines().nth(2).unwrap().to_string();
    let from_file = Command::new(FQXV)
        .args(["compress", "-f", "--source-info", "none", "-o"])
        .args([&a, &i])
        .output()
        .unwrap();
    let from_pipe = Command::new(FQXV)
        .args(["compress", "-f", "--source-info", "none", "-", "-o"])
        .arg(&a)
        .stdin(File::open(&i).unwrap())
        .output()
        .unwrap();
    let line = size(from_file);
    assert!(line.contains("saved"), "{line}");
    assert_eq!(size(from_pipe), line);
}
