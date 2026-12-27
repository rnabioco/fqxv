//! `decompress --original` gives back the `.gz` files that `compress` read.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use fqxv_deflate::{Blocks, Encoder, End};
use serde_json::{Value, json};

fn dir(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("original-{name}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("out")).unwrap();
    dir
}

fn fqxv(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .args(args)
        .current_dir(dir)
        .env_remove("FQXV_PASSWORD")
        .output()
        .unwrap()
}

/// Runs a command that has to work, and gives what it says.
fn ok(dir: &Path, args: &[&str]) -> String {
    let out = fqxv(dir, args);
    let said = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(out.status.success(), "{args:?}: {said}");
    said
}

/// Runs a command that has to fail, and gives what it says.
fn fails(dir: &Path, args: &[&str]) -> String {
    let out = fqxv(dir, args);
    assert!(!out.status.success(), "{args:?}");
    String::from_utf8_lossy(&out.stderr).into_owned()
}

fn gzip_info(dir: &Path, archive: &str, i: usize) -> Value {
    let out = fqxv(dir, &["info", "--json", archive]);
    let info: Value = serde_json::from_slice(&out.stdout).unwrap();
    info["sources"][i]["gzip"].clone()
}

fn files(dir: &Path) -> Vec<String> {
    let names = fs::read_dir(dir).unwrap();
    let names = names.map(|e| e.unwrap().file_name().into_string().unwrap());
    let mut names: Vec<_> = names.collect();
    names.sort();
    names
}

fn reads(mate: u8, n: u64) -> String {
    let mut x = u64::from(mate);
    let mut below = |n: u64| {
        x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(11);
        (x >> 33) % n
    };
    let mut text = String::new();
    for i in 0..n {
        let bases: String = (0..80)
            .map(|_| b"ACGT"[below(4) as usize] as char)
            .collect();
        let quality: String = (0..80)
            .map(|_| b"FFFF:#"[below(6) as usize] as char)
            .collect();
        text += &format!("@run:{i} {mate}\n{bases}\n+\n{quality}\n");
    }
    text
}

const NAMED: &[u8] = b"\x1f\x8b\x08\x08\x01\x02\x03\x04\x00\x03x.fastq\0";
const BGZF: &[u8] = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\0\0";

fn member(header: &[u8], level: u8, blocks: Blocks, text: &str) -> Vec<u8> {
    let mut e = Encoder::new(level, blocks);
    e.write(text.as_bytes());
    e.finish(End::Finish);
    let mut out = [header, &e.take()].concat();
    let mut crc = flate2::Crc::new();
    crc.update(text.as_bytes());
    out.extend(crc.sum().to_le_bytes());
    out.extend((text.len() as u32).to_le_bytes());
    if header == BGZF {
        let size = (out.len() - 1) as u16;
        out[16..18].copy_from_slice(&size.to_le_bytes());
    }
    out
}

fn bgzf(text: &str) -> Vec<u8> {
    let mut out = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let (piece, after) = rest.split_at(rest.len().min(65_280));
        out.extend(member(BGZF, 4, Blocks::Zlib9, piece));
        rest = after;
    }
    out.extend(member(BGZF, 4, Blocks::Zlib9, ""));
    out
}

#[test]
fn mates_come_back_as_they_were() {
    let d = dir("mates");
    let r1 = member(NAMED, 6, Blocks::Gzip, &reads(1, 3000));
    let r2 = bgzf(&reads(2, 3000));
    fs::write(d.join("x_R1.fq.gz"), &r1).unwrap();
    fs::write(d.join("x_R2.fq.gz"), &r2).unwrap();
    fs::write(d.join("pw"), "open sesame").unwrap();
    let pw = ["--password-file", "pw"];
    let sealed = [&["--encrypt"][..], &pw].concat();
    for (how, open) in [
        (&[][..], &[][..]),
        (&["--fast"], &[]),
        (&["--order", "any"], &[]),
        (&["--fast", "--prove-gzip"], &[]),
        (&sealed, &pw),
    ] {
        let args = ["compress", "x_R1.fq.gz", "x_R2.fq.gz", "-f", "-o", "x.fqxv"];
        ok(&d, &[&args, how].concat());
        if open.is_empty() {
            let proven = how.contains(&"--prove-gzip");
            let level = |s| json!({"strategy": s, "proven": proven});
            assert_eq!(gzip_info(&d, "x.fqxv", 0), level("gzip level 6"));
            assert_eq!(
                gzip_info(&d, "x.fqxv", 1),
                level("zlib level 4 (memLevel 9)")
            );
            let table = fqxv(&d, &["info", "x.fqxv"]).stdout;
            let table = String::from_utf8(table).unwrap();
            let label = if proven { ", proven" } else { ", unproven" };
            assert_eq!(table.matches(label).count(), 2, "{table}");
        }
        let back = ["decompress", "x.fqxv", "--original", "out", "-f"];
        ok(&d, &[&back, open].concat());
        assert!(fs::read(d.join("out/x_R1.fq.gz")).unwrap() == r1, "{how:?}");
        assert!(fs::read(d.join("out/x_R2.fq.gz")).unwrap() == r2, "{how:?}");
        assert_eq!(files(&d.join("out")).len(), 2);
    }
    let said = fails(
        &d,
        &["decompress", "x.fqxv", "--original", "out", pw[0], pw[1]],
    );
    assert!(said.contains("--force"), "{said}");
}

#[test]
fn plain_and_interleaved_files_come_back() {
    let d = dir("plain");
    let text = reads(1, 500);
    fs::write(d.join("x.fastq"), &text).unwrap();
    fs::write(d.join("i.fq.gz"), bgzf(&text)).unwrap();
    // Without a name, that of the archive serves.
    let args = ["compress", "x.fastq", "-o", "p.fqxv", "--source-info"];
    ok(&d, &[&args[..], &["checksums"]].concat());
    ok(
        &d,
        &["compress", "i.fq.gz", "--interleaved", "2", "-o", "i.fqxv"],
    );
    for archive in ["p.fqxv", "i.fqxv"] {
        ok(&d, &["decompress", archive, "--original", "out"]);
    }
    assert_eq!(files(&d.join("out")), ["i.fq.gz", "p.fastq"]);
    assert!(fs::read(d.join("out/p.fastq")).unwrap() == text.as_bytes());
    assert!(fs::read(d.join("out/i.fq.gz")).unwrap() == bgzf(&text));
}

/// More of one kind than are looked at, and then another.
fn mixed() -> Vec<u8> {
    let text = reads(1, 100);
    let mut gz = member(NAMED, 6, Blocks::Zlib8, &text).repeat(20);
    gz.extend(member(NAMED, 1, Blocks::Zlib8, &text));
    gz
}

#[test]
fn a_wrong_guess_is_noticed() {
    let d = dir("wrong");
    fs::write(d.join("x.fq.gz"), mixed()).unwrap();
    let args = ["compress", "x.fq.gz", "-f", "-o", "x.fqxv"];
    let said = ok(&d, &args);
    assert!(!said.contains("cannot"), "{said}");
    assert_eq!(gzip_info(&d, "x.fqxv", 0)["proven"], false);
    let said = fails(&d, &["decompress", "x.fqxv", "--original", "out"]);
    assert!(said.contains("cannot be rebuilt exactly"), "{said}");
    assert!(files(&d.join("out")).is_empty());

    let said = ok(&d, &[&args[..], &["--prove-gzip"]].concat());
    assert!(said.contains("x.fq.gz cannot be rebuilt"), "{said}");
    assert!(gzip_info(&d, "x.fqxv", 0).is_null());
    let said = fails(&d, &["decompress", "x.fqxv", "--original", "out"]);
    assert!(said.contains("does not record how"), "{said}");
    assert!(files(&d.join("out")).is_empty());
}

#[test]
fn sources_are_deleted_only_with_the_proof_asked_for() {
    let d = dir("rm");
    let args = ["compress", "x.fq.gz", "-f", "-o", "x.fqxv", "--rm-source"];
    let proven = [&args[..], &["--prove-gzip"]].concat();
    fs::write(d.join("x.fq.gz"), mixed()).unwrap();
    let said = fails(&d, &proven);
    assert!(said.contains("no input was deleted"), "{said}");
    assert!(fs::read(d.join("x.fq.gz")).unwrap() == mixed());
    // The archive is good.
    ok(&d, &["verify", "--source", "x.fqxv"]);

    let said = ok(&d, &args);
    assert!(said.contains("--prove-gzip"), "{said}");
    assert!(!d.join("x.fq.gz").exists());

    let gz = bgzf(&reads(1, 1000));
    fs::write(d.join("x.fq.gz"), &gz).unwrap();
    let said = ok(&d, &proven);
    assert!(!said.contains("note:"), "{said}");
    assert!(!d.join("x.fq.gz").exists());
    ok(&d, &["decompress", "x.fqxv", "--original", "."]);
    assert!(fs::read(d.join("x.fq.gz")).unwrap() == gz);
}

#[test]
fn what_cannot_be_restored_is_said() {
    let d = dir("cannot");
    fs::write(d.join("x.fq.gz"), bgzf(&reads(1, 200))).unwrap();
    // Text that is left out of archives, and a gzip file that no known program wrote.
    let plus = reads(1, 200).replace("\n+\n", "\n+x\n");
    fs::write(d.join("plus.fq.gz"), bgzf(&plus)).unwrap();
    let text = b"@a\nA\n+\nI\n";
    let mut crc = flate2::Crc::new();
    crc.update(text);
    let stored = [
        NAMED,
        &[1, 9, 0, 246, 255],
        text,
        &crc.sum().to_le_bytes(),
        &[9, 0, 0, 0],
    ];
    fs::write(d.join("odd.fq.gz"), stored.concat()).unwrap();
    for (input, how, why) in [
        ("x.fq.gz", &["--source-info", "none"][..], "source files"),
        ("x.fq.gz", &["--max-lossy"], "does not keep"),
        ("x.fq.gz", &["--order", "shuffle"], "does not keep"),
        // The header has a file name.
        (
            "odd.fq.gz",
            &["--source-info", "checksums"],
            "does not record how",
        ),
        ("plus.fq.gz", &["--fast"], "does not keep"),
        ("odd.fq.gz", &["--fast"], "does not record how"),
    ] {
        ok(
            &d,
            &[&["compress", input, "-f", "-o", "x.fqxv"], how].concat(),
        );
        assert!(gzip_info(&d, "x.fqxv", 0).is_null(), "{input} {how:?}");
        let said = fails(&d, &["decompress", "x.fqxv", "--original", "out"]);
        assert!(said.contains(why) && said.contains("--split"), "{said}");
        assert!(files(&d.join("out")).is_empty());
    }
    for how in [&["--source-info", "none"][..], &["--order", "shuffle"]] {
        let args = ["compress", "x.fq.gz", "-f", "-o", "x.fqxv", "--prove-gzip"];
        let said = fails(&d, &[&args, how].concat());
        assert!(said.contains("--prove-gzip"), "{said}");
    }
}
