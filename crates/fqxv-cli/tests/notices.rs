//! Warnings about options that do nothing, or that discard data (#320).

use std::path::PathBuf;
use std::process::Command;

fn fqxv(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .args(args)
        .output()
        .unwrap();
    let said = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{args:?}: {said}");
    said
}

/// A small single-end FASTQ, and where to put its archive.
fn input(name: &str) -> (PathBuf, PathBuf) {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let file = |ext| dir.join(format!("notices-{name}.{ext}"));
    let mut text = String::new();
    for i in 0..200 {
        text.push_str(&format!("@SRR1.{i} {i}\nACGTACGTTGCA\n+\nIIIIIIIIIIII\n"));
    }
    std::fs::write(file("fastq"), text).unwrap();
    (file("fastq"), file("fqxv"))
}

#[test]
fn options_without_effect_warn() {
    let (i, a) = input("effect");
    let base = [
        "compress",
        i.to_str().unwrap(),
        "-f",
        "-o",
        a.to_str().unwrap(),
    ];
    let said = |extra: &[&str]| fqxv(&[&base, extra].concat());

    assert!(!said(&[]).contains("WARN"));
    assert!(said(&["--keep-order"]).contains("--keep-order has no effect"));
    assert!(said(&["--no-rescue"]).contains("--no-rescue has no effect"));
    assert!(!said(&["--block-reads", "50"]).contains("WARN"));
    assert!(!said(&["--order", "any", "--block-reads", "50"]).contains("WARN"));
    let reordered = &["--order", "any", "--no-rescue", "--block-reads", "50"];
    assert!(said(reordered).contains("--block-reads does not apply"));
    // Where they act, or are only reordered by default, nothing is said of them.
    assert!(!said(&["--order", "any", "--keep-order", "--no-rescue"]).contains("WARN"));
    assert!(!said(&["--interleaved", "5", "--no-rescue"]).contains("--no-rescue"));
    // `--max` puts `--order` back to `preserve`.
    let max = said(&["--max", "--order", "any", "--keep-order"]);
    assert!(max.contains("--keep-order has no effect"), "{max}");
}

#[test]
fn shuffle_says_what_it_discards() {
    let (i, a) = input("shuffle");
    let base = [
        "compress",
        i.to_str().unwrap(),
        "-f",
        "-o",
        a.to_str().unwrap(),
    ];
    let shuffle = [&base[..], &["--order", "shuffle"]].concat();
    let said = |extra: &[&str]| fqxv(&[&shuffle, extra].concat());

    assert!(said(&[]).contains("discards the original read order"));
    let kept = said(&["--keep-order"]);
    assert!(kept.contains("overrides --order shuffle") && !kept.contains("discards"));
    assert!(said(&["--interleaved", "2"]).contains("discards the original read order"));
    for clustered in [
        &["--interleaved", "5"][..],
        &["--interleaved", "2", "--no-rescue"],
    ] {
        let kept = said(clustered);
        assert!(kept.contains("order and names are kept") && !kept.contains("discards"));
    }
    assert_eq!(said(&["-q"]), "");
    // Nothing is written, so nothing is lost.
    assert!(!said(&["--estimate"]).contains("discards"));
}

#[test]
fn reordering_a_large_input_says_what_it_holds() {
    // A sparse file over the threshold, which fails to parse as soon as it is read.
    let (i, a) = input("large");
    std::fs::write(&i, "not FASTQ\n").unwrap();
    let f = std::fs::File::options().write(true).open(&i).unwrap();
    f.set_len(3 << 30).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .args(["compress", i.to_str().unwrap(), "-o", a.to_str().unwrap()])
        .args(["--order", "any", "--no-rescue", "--interleaved", "1"])
        .output()
        .unwrap();
    std::fs::remove_file(&i).unwrap();
    let said = String::from_utf8(out.stderr).unwrap();
    assert!(said.contains("in memory: at least 6.44 GB"), "{said}");
}

#[test]
fn blocks_that_are_mostly_overhead_warn() {
    let (i, a) = input("blocks");
    let text: String = (0..10_001).map(|i| format!("@r{i}\nA\n+\nI\n")).collect();
    std::fs::write(&i, text).unwrap();
    let base = [
        "compress",
        i.to_str().unwrap(),
        "-f",
        "-o",
        a.to_str().unwrap(),
    ];
    let said = |extra: &[&str]| fqxv(&[&base, extra].concat());

    // Just under the number of blocks it takes.
    assert!(!said(&["--block-reads", "2"]).contains("WARN"));
    let warned = said(&["--block-reads", "1"]);
    let size = std::fs::metadata(&a).unwrap().len();
    std::fs::remove_file(&a).unwrap();
    assert_eq!(
        warned.matches("10000 blocks written").count(),
        1,
        "{warned}"
    );
    // Written as asked, at the cost the documentation gives.
    assert!((5000..6000).contains(&(size / 10_001)), "{size}");
}

#[test]
fn all_cores_by_default() {
    let out = Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .args(["compress", "--help"])
        .output()
        .unwrap();
    let help = String::from_utf8(out.stdout).unwrap();
    let threads = help.split("--threads").nth(1).unwrap();
    let default = threads.split("[default: ").nth(1).unwrap();
    assert!(default.starts_with("0]"), "{default}");
}
