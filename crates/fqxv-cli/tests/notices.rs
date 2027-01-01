//! Warnings about options that do nothing, or that discard data (#320).

use std::path::PathBuf;
use std::process::Command;

mod common;
use common::{FQXV, run, tmp};

/// Run fqxv, which must succeed, for what it says.
fn fqxv(args: &[&str]) -> String {
    String::from_utf8(run(args).stderr).unwrap()
}

/// A small single-end FASTQ, and where to put its archive.
fn input(name: &str) -> (PathBuf, PathBuf) {
    let file = |ext| tmp(&format!("notices-{name}.{ext}"));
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

    assert!(!said(&[]).contains("warning:"));
    // One warning each for a deprecated option that does nothing.
    for old in ["--keep-order", "--no-rescue"] {
        let told = said(&[old]);
        assert_eq!(told.matches("warning:").count(), 1, "{told}");
        assert!(told.contains(&format!("{old} is deprecated")), "{told}");
    }
    assert!(!said(&["--block-reads", "50"]).contains("warning:"));
    assert!(!said(&["--order", "any", "--block-reads", "50"]).contains("does not apply"));
    let reordered = &["--order", "any", "--no-rescue", "--block-reads", "50"];
    assert!(said(reordered).contains("--block-reads does not apply"));
    // A lossy table is warned of, whether it is named or picked.
    let lost = "warning: --lossy-quality rounds quality scores to";
    assert!(said(&["--lossy-quality"]).contains(lost));
    assert!(said(&["--lossy-quality=bin4"]).contains(&format!("{lost} 4 levels")));
    assert_eq!(said(&["--lossy-quality", "-q"]), "");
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
    let shuffle = [&base[..], &["--renumber"]].concat();
    let said = |extra: &[&str]| fqxv(&[&shuffle, extra].concat());

    assert!(said(&[]).contains("discards the original read order"));
    let kept = fqxv(&[&base[..], &["--order", "shuffle", "--keep-order"]].concat());
    assert!(kept.contains("overrides --order shuffle") && !kept.contains("discards"));
    assert!(said(&["--reads-per-spot", "2"]).contains("discards the original read order"));
    for clustered in [
        &["--reads-per-spot", "5"][..],
        &["--reads-per-spot", "2", "--no-rescue"],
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
    let out = Command::new(FQXV)
        .args(["compress", i.to_str().unwrap(), "-o", a.to_str().unwrap()])
        .args(["--order", "any", "--no-rescue", "--reads-per-spot", "1"])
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
    assert!(!said(&["--block-reads", "2"]).contains("warning:"));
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
    let out = Command::new(FQXV)
        .args(["compress", "--help"])
        .output()
        .unwrap();
    let help = String::from_utf8(out.stdout).unwrap();
    let threads = help.split("--threads").nth(1).unwrap();
    let default = threads.split("[default: ").nth(1).unwrap();
    assert!(default.starts_with("0]"), "{default}");
}

#[test]
fn losing_q93_warns() {
    use std::process::Stdio;

    /// What a warning about Q93 says.
    const LOST: &str = "does not keep Q93";

    let (with, without) = (tmp("notices-q93.fastq"), tmp("notices-noq93.fastq"));
    let archive = tmp("notices-q93.fqxv");
    // Names hold `~` in both, which is not a quality.
    let text = |last: char| -> String {
        (0..200)
            .map(|i| format!("@r~{i}\nACGTACGTTGCA\n+\n!+5?II!+5?I{last}\n"))
            .collect()
    };
    std::fs::write(&with, text('~')).unwrap();
    std::fs::write(&without, text('I')).unwrap();
    let out = archive.to_str().unwrap();
    let said = |inputs: &[&PathBuf], extra: &[&str]| {
        let inputs: Vec<&str> = inputs.iter().map(|p| p.to_str().unwrap()).collect();
        let args = [&["compress", "-f", "-o", out][..], &inputs, extra].concat();
        fqxv(&args)
    };

    for table in ["ont", "bin8", "bin4", "bin2"] {
        let told = said(&[&with], &[&format!("--lossy-quality={table}")]);
        assert_eq!(told.matches(LOST).count(), 1, "{table}: {told}");
        assert!(told.contains(&format!("warning: the {table} quality table")));
        assert!(told.contains("use --lossy-quality=hifi"), "{told}");
        assert!(!said(&[&without], &[&format!("--lossy-quality={table}")]).contains(LOST));
    }
    assert!(!said(&[&with], &["--lossy-quality=hifi"]).contains(LOST));
    assert!(!said(&[&with], &[]).contains(LOST));
    assert_eq!(said(&[&with], &["--lossy-quality=ont", "-q"]), "");
    // Q93 in the second of two inputs only.
    assert!(said(&[&without, &with], &["--lossy-quality=ont"]).contains(LOST));
    let lossy_quality = ["--lossy-quality", "--platform", "nanopore"];
    assert!(said(&[&with], &lossy_quality).contains(LOST));
    assert!(!said(&[&with], &["--lossy-quality", "--platform", "pacbio"]).contains(LOST));

    // Piped input, which cannot be peeked at.
    let piped = |file: &PathBuf, extra: &[&str]| {
        let done = Command::new(FQXV)
            .args(["compress", "-", "-f", "-o", out])
            .args(extra)
            .stdin(Stdio::from(std::fs::File::open(file).unwrap()))
            .output()
            .expect("spawn fqxv");
        let told = String::from_utf8(done.stderr).unwrap();
        assert!(done.status.success(), "{told}");
        told
    };
    assert!(piped(&with, &["--lossy-quality=ont"]).contains(LOST));
    assert!(piped(&with, &lossy_quality).contains(LOST));
    assert!(!piped(&without, &["--lossy-quality=ont"]).contains(LOST));
    assert!(!piped(&with, &["--lossy-quality=hifi"]).contains(LOST));
}
