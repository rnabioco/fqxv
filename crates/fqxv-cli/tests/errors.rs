//! Errors name the file and say what to do; logs are plain text (#466).

use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

mod common;
use common::{FQXV, covering_reads, dir};

const READ: &str = "@a\nACGT\n+\nIIII\n";

/// Run fqxv in `d` with `args`, split at spaces.
fn fqxv(d: &Path, args: &str) -> Output {
    Command::new(FQXV)
        .current_dir(d)
        .args(args.split(' '))
        .env_remove("FQXV_PASSWORD")
        .output()
        .unwrap()
}

/// What a run says that must fail with exit code `code`.
fn fails(d: &Path, args: &str, code: i32) -> String {
    let out = fqxv(d, args);
    let said = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.code(), Some(code), "{args}: {said}");
    said
}

#[test]
fn bad_input_is_named() {
    let d = dir("input");
    let write = |name: &str, text: &[u8]| fs::write(d.join(name), text).unwrap();
    write("good.fq", READ.repeat(3).as_bytes());
    write("short.fq", READ.as_bytes());
    write("not.txt", b"hello\n");
    write("cut.fq", format!("{READ}@b\nAC\n").as_bytes());
    write("lens.fq", format!("{READ}@b\nAC\n+\nI\n").as_bytes());
    write("z.fq.zst", &[0x28, 0xb5, 0x2f, 0xfd, 0, 0]);
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gz.write_all(&covering_reads(500, 0, |i| format!("r{i}")))
        .unwrap();
    let gz = gz.finish().unwrap();
    write("cut.fq.gz", &gz[..gz.len() / 2]);
    let mut damaged = gz.clone();
    damaged.truncate(gz.len());
    damaged.extend_from_slice(b"more");
    write("tail.fq.gz", &damaged);
    assert!(fqxv(&d, "compress good.fq -o good.fqxv").status.success());

    for (args, said) in [
        (
            "not.txt",
            "not.txt: read 1: invalid FASTQ: a record must start with '@'",
        ),
        ("not.txt --fast", "not.txt: read 1: "),
        ("not.txt --estimate", "not.txt: read 1: "),
        ("not.txt --max-lossy", "not.txt: read 1: "),
        ("cut.fq", "cut.fq: read 2: invalid FASTQ: no '+' line"),
        ("cut.fq --order any --no-rescue", "cut.fq: read 2: "),
        (
            "lens.fq",
            "lens.fq: read 2: invalid FASTQ: sequence length 2 but quality length 1",
        ),
        ("good.fq cut.fq", "cut.fq: read 2: "),
        (
            "good.fq short.fq",
            "short.fq ends after 1 read, before the others",
        ),
        (
            "short.fq good.fq",
            "short.fq ends after 1 read, before the others",
        ),
        (
            "good.fq --interleaved 2",
            "good.fq: the number of reads is not a multiple of 2",
        ),
        ("cut.fq.gz", "cut.fq.gz: the gzip data ends too early"),
        ("tail.fq.gz", "tail.fq.gz: the gzip data"),
        ("good.fqxv", "good.fqxv is already an fqxv archive"),
        ("z.fq.zst", "z.fq.zst is compressed with zstd"),
        (".", "reading ."),
    ] {
        let all = fails(&d, &format!("compress {args} -o out.fqxv"), 1);
        assert!(all.contains(said), "{args}: {all}");
        assert!(!all.contains("fqxv block"), "{args}: {all}");
    }
    assert!(!d.join("out.fqxv").exists());
}

#[test]
fn bad_archives_are_named() {
    let d = dir("archive");
    fs::write(
        d.join("in.fq"),
        covering_reads(3000, 0, |i| format!("r{i}")),
    )
    .unwrap();
    fs::write(d.join("pw"), "a passphrase").unwrap();
    assert!(fqxv(&d, "compress in.fq --fast -o a.fqxv").status.success());
    let sealed = fqxv(&d, "compress in.fq --encrypt --password-file pw -o e.fqxv");
    assert!(sealed.status.success());
    let archive = fs::read(d.join("a.fqxv")).unwrap();
    fs::write(d.join("cut.fqxv"), &archive[..archive.len() / 2]).unwrap();
    fs::write(d.join("few"), "few").unwrap();

    let cut = fails(&d, "decompress cut.fqxv -o out.fq", 1);
    assert!(
        cut.contains("cut.fqxv is damaged or cut short")
            && cut.contains("fqxv decompress --recover cut.fqxv -o FILE"),
        "{cut}"
    );
    for name in ["in.fq", "few"] {
        let said = fails(&d, &format!("decompress {name} -o out.fq"), 1);
        assert!(
            said.contains(&format!("{name} is not an fqxv archive")),
            "{said}"
        );
    }
    let locked = fails(&d, "decompress e.fqxv -o out.fq", 1);
    for part in ["e.fqxv is encrypted", "--password-file", "FQXV_PASSWORD"] {
        assert!(locked.contains(part), "{locked}");
    }
    let wrong = fails(&d, "decompress e.fqxv --password-file few -o out.fq", 1);
    assert!(
        wrong.contains("e.fqxv: ") && wrong.contains("wrong passphrase"),
        "{wrong}"
    );

    let piped = Command::new(FQXV)
        .args(["decompress", "-", "-Z"])
        .stdin(File::open(d.join("cut.fqxv")).unwrap())
        .output()
        .unwrap();
    let piped = String::from_utf8(piped.stderr).unwrap();
    assert!(
        piped.contains("standard input is damaged or cut short"),
        "{piped}"
    );
}

#[test]
fn bad_usage_is_refused() {
    let d = dir("usage");
    fs::write(d.join("in.fq"), READ).unwrap();
    assert!(fqxv(&d, "compress in.fq -o a.fqxv").status.success());
    for args in [
        "compress",
        "info",
        "verify",
        "compress in.fq -l 0",
        "compress in.fq -l 10",
        "decompress a.fqxv -o x.fq.gz --no-gzip",
        "decompress a.fqxv -Z --mate-style num",
    ] {
        fails(&d, args, 2);
    }
    // Before a pipe is waited for.
    assert!(fails(&d, "decompress -", 1).contains("no output specified"));
    let said = fails(&d, "compress in.fq -o none/b.fqxv", 1);
    assert!(said.contains("the folder none does not exist"), "{said}");
    assert!(fails(&d, "decompress a.fqxv -f -o .", 1).contains("is a directory"));
    #[cfg(unix)]
    for args in ["compress in.fq", "decompress a.fqxv"] {
        let said = fails(&d, &format!("{args} -f -o /dev/null"), 1);
        assert!(said.contains("/dev/null is not a regular file"), "{said}");
    }
}

#[test]
fn redirected_logs_have_no_color() {
    let d = dir("color");
    fs::write(
        d.join("in.fq"),
        covering_reads(3000, 0, |i| format!("r{i}")),
    )
    .unwrap();
    for level in ["-v", "-vvv"] {
        let out = fqxv(
            &d,
            &format!("compress in.fq --keep-order {level} -f -o a.fqxv"),
        );
        let said = String::from_utf8(out.stderr).unwrap();
        assert!(!said.contains('\u{1b}'), "{said}");
        assert_eq!(said.contains("\ninfo: "), level == "-v", "{said}");
        assert!(
            level != "-v" || said.starts_with("warning: --keep-order"),
            "{said}"
        );
    }
}
