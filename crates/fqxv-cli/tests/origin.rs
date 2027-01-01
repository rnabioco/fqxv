//! What `compress` records about its inputs, and `info` and `verify --source` with it.

use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

use md5::{Digest, Md5};
use serde_json::{Value, json};

mod common;
use common::{FQXV, dir};

fn fqxv(dir: &Path, args: &[&str]) -> Output {
    Command::new(FQXV)
        .args(args)
        .current_dir(dir)
        .env_remove("FQXV_PASSWORD")
        .output()
        .unwrap()
}

fn ok(dir: &Path, args: &[&str]) -> String {
    let out = fqxv(dir, args);
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{args:?}: {said}");
    String::from_utf8(out.stdout).unwrap()
}

fn info(dir: &Path, args: &[&str]) -> Value {
    serde_json::from_str(&ok(dir, &[&["info", "--json"], args].concat())).unwrap()
}

fn source_check(dir: &Path, archive: &str) -> (bool, String) {
    let out = fqxv(dir, &["verify", "--source", "--json", archive]);
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    let checks = report["checks"].as_array().unwrap();
    let check = checks.iter().find(|c| c["name"] == "source fastq").unwrap();
    assert_eq!(out.status.success(), report["passed"] == true);
    let detail = check["detail"].as_str().unwrap().to_string();
    (check["ok"] == true, detail)
}

/// Its hash is that of `xxh128sum`.
const READS: &str = "@a 1\nACGT\n+\nIIII\n@b 1\nGG\n+\nI#\n";
const READS_XXH: &str = "1270a8661f61fc9f1ae98f8d1b2be89e";

fn gzip(text: &str) -> Vec<u8> {
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(text.as_bytes()).unwrap();
    gz.finish().unwrap()
}

#[test]
fn names_and_checksums_are_recorded_by_default() {
    let d = dir("default");
    fs::write(d.join("x.fastq"), READS).unwrap();
    // Two members, as `cat a.gz b.gz` gives.
    let (one, two) = READS.split_at(READS.len() / 2);
    let gz = [gzip(one), gzip(two)].concat();
    fs::write(d.join("x.fastq.gz"), &gz).unwrap();
    let gz_md5: String = Md5::digest(&gz)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();

    ok(&d, &["compress", "x.fastq", "-o", "plain.fqxv"]);
    let i = info(&d, &["plain.fqxv"]);
    assert_eq!(
        i["sources"],
        json!([{
            "name": "x.fastq", "fastq_bytes": READS.len(), "fastq_xxh128": READS_XXH,
            "fastq_restored": true,
        }])
    );
    assert!(i.get("metadata").is_none());

    let path = d.join("x.fastq.gz");
    for how in [
        &[][..],
        &["--fast"],
        &["--order", "any"],
        &["--lossy-quality"],
    ] {
        let args = ["compress", path.to_str().unwrap(), "-f", "-o", "gz.fqxv"];
        ok(&d, &[&args, how].concat());
        let i = info(&d, &["gz.fqxv"]);
        let s = &i["sources"][0];
        assert_eq!(s["name"], "x.fastq.gz", "{how:?}");
        assert_eq!(s["bytes"], gz.len(), "{how:?}");
        assert_eq!(s["md5"], gz_md5, "{how:?}");
        assert_eq!(s["fastq_xxh128"], READS_XXH, "{how:?}");
        assert_eq!(s["fastq_restored"], how != ["--lossy-quality"], "{how:?}");
    }
    let said = ok(&d, &["info", "plain.fqxv"]);
    assert!(
        said.contains("x.fastq") && said.contains(READS_XXH),
        "{said}"
    );
}

#[test]
fn less_is_recorded_on_request() {
    let d = dir("less");
    fs::write(d.join("x.fastq"), READS).unwrap();
    let args = |what| {
        [
            "compress",
            "x.fastq",
            "-f",
            "-o",
            "x.fqxv",
            "--source-info",
            what,
        ]
    };
    ok(&d, &args("checksums"));
    let i = info(&d, &["x.fqxv"]);
    assert!(i["sources"][0].get("name").is_none());
    assert_eq!(i["sources"][0]["fastq_xxh128"], READS_XXH);
    let bytes = fs::read(d.join("x.fqxv")).unwrap();
    assert!(!bytes.windows(7).any(|w| w == b"x.fastq"));
    ok(&d, &args("none"));
    assert!(info(&d, &["x.fqxv"]).get("sources").is_none());
    let (passed, said) = source_check(&d, "x.fqxv");
    assert!(passed && said.starts_with("skipped"), "{said}");
}

#[test]
fn a_stream_has_checksums_and_no_name() {
    let d = dir("stream");
    for how in [&[][..], &["--lossy-quality"]] {
        let mut child = Command::new(FQXV)
            .args([&["compress", "-", "-f", "-o", "x.fqxv"], how].concat())
            .current_dir(&d)
            .stdin(Stdio::piped())
            .spawn()
            .unwrap();
        let mut stdin = child.stdin.take().unwrap();
        stdin.write_all(&gzip(READS)).unwrap();
        drop(stdin);
        assert!(child.wait().unwrap().success());
        let i = info(&d, &["x.fqxv"]);
        assert_eq!(i["sources"].as_array().unwrap().len(), 1, "{how:?}");
        assert!(i["sources"][0].get("name").is_none());
        assert_eq!(i["sources"][0]["fastq_xxh128"], READS_XXH, "{how:?}");
    }
}

#[test]
fn sources_are_checked_file_by_file() {
    let d = dir("check");
    let mate = READS.replace(" 1\n", " 2\n");
    fs::write(d.join("x_R1.fastq"), READS).unwrap();
    fs::write(d.join("x_R2.fastq"), &mate).unwrap();
    fs::write(d.join("both.fastq"), format!("{READS}{mate}")).unwrap();
    ok(
        &d,
        &["compress", "x_R1.fastq", "x_R2.fastq", "-o", "pair.fqxv"],
    );
    let i = info(&d, &["pair.fqxv"]);
    assert_eq!(i["sources"][0]["name"], "x_R1.fastq");
    assert_eq!(i["sources"][1]["name"], "x_R2.fastq");
    assert_eq!(source_check(&d, "pair.fqxv"), (true, "2/2 match".into()));
    ok(&d, &["compress", "both.fastq", "-o", "one.fqxv"]);
    assert_eq!(source_check(&d, "one.fqxv"), (true, "1/1 match".into()));

    // Differences an archive has by design are not reported as damage.
    fs::write(d.join("plus.fastq"), READS.replace("+\nIIII", "+a 1\nIIII")).unwrap();
    ok(&d, &["compress", "plus.fastq", "-o", "plus.fqxv"]);
    let (passed, said) = source_check(&d, "plus.fqxv");
    assert!(passed && said.starts_with("skipped"), "{said}");
    assert_eq!(
        info(&d, &["plus.fqxv"])["sources"][0]["fastq_restored"],
        false
    );
}

#[test]
fn user_metadata_comes_back_as_it_was_written() {
    let d = dir("user");
    fs::write(d.join("x.fastq"), READS).unwrap();
    // The order of keys and the form of numbers are the user's.
    let text = "{\"z\": 1.50, \"a\": [\"é\", 12345678901234567890123]}";
    fs::write(d.join("m.json"), format!("{text}\n")).unwrap();
    let args = [
        "compress",
        "x.fastq",
        "-o",
        "x.fqxv",
        "--metadata",
        "m.json",
    ];
    ok(&d, &[&args[..], &["--source-info", "none"]].concat());
    let json = ok(&d, &["info", "--json", "x.fqxv"]);
    assert!(json.contains(text), "{json}");
    assert!(ok(&d, &["info", "x.fqxv"]).contains(text));

    for bad in ["{\"a\": }", "", "{} {}"] {
        fs::write(d.join("m.json"), bad).unwrap();
        fs::remove_file(d.join("x.fqxv")).ok();
        let out = fqxv(&d, &args);
        assert!(!out.status.success(), "{bad:?}");
        let said = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(said.contains("not valid JSON"), "{said}");
        assert!(!d.join("x.fqxv").exists());
    }
}

#[test]
fn encryption_covers_the_metadata() {
    let d = dir("sealed");
    fs::write(d.join("patient.fastq"), READS).unwrap();
    fs::write(d.join("m.json"), "{\"id\": \"ward-7\"}").unwrap();
    fs::write(d.join("pw"), "open sesame").unwrap();
    let args = [
        "compress",
        "patient.fastq",
        "-o",
        "x.fqxv",
        "--metadata",
        "m.json",
    ];
    let sealed = ["--encrypt", "--password-file", "pw"];
    ok(&d, &[&args[..], &sealed].concat());

    let i = info(&d, &["x.fqxv"]);
    assert!(i.get("sources").is_none() && i.get("metadata").is_none());
    assert!(i["metadata_error"].as_str().unwrap().contains("passphrase"));
    let i = info(&d, &["x.fqxv", "--password-file", "pw"]);
    assert_eq!(i["sources"][0]["name"], "patient.fastq");
    assert_eq!(i["metadata"], json!({"id": "ward-7"}));
}

#[test]
fn archives_do_not_depend_on_threads() {
    let d = dir("threads");
    let mut text = String::new();
    for i in 0..60_000 {
        text += &format!(
            "@r{i}\nACGTTGCA{}\n+\nIIIIIIII{}\n",
            "ACGT".repeat(9),
            "F".repeat(36)
        );
    }
    fs::write(d.join("x.fastq.gz"), gzip(&text)).unwrap();
    let mut made = Vec::new();
    for threads in ["1", "3"] {
        ok(
            &d,
            &[
                "--threads",
                threads,
                "compress",
                "x.fastq.gz",
                "-f",
                "-o",
                "x.fqxv",
            ],
        );
        assert!(source_check(&d, "x.fqxv").0);
        made.push(fs::read(d.join("x.fqxv")).unwrap());
    }
    assert!(made[0] == made[1]);
}

#[test]
fn a_default_name_goes_to_the_current_directory_or_to_the_one_given() {
    let d = dir("default-place");
    for sub in ["in", "work", "out"] {
        fs::create_dir(d.join(sub)).unwrap();
    }
    fs::write(d.join("in/x_1.fastq"), READS).unwrap();
    fs::write(d.join("in/x_2.fastq"), READS).unwrap();
    let inputs = ["compress", "../in/x_1.fastq", "../in/x_2.fastq"];
    ok(&d.join("work"), &inputs);
    assert!(d.join("work/x.fqxv").is_file());
    assert!(!d.join("in/x.fqxv").exists());
    ok(&d.join("work"), &[&inputs[..], &["-o", "../out"]].concat());
    assert!(d.join("out/x.fqxv").is_file());
}

#[test]
fn an_archive_among_the_inputs_is_named_before_the_output_is() {
    let d = dir("archive-input");
    fs::write(d.join("x_1.fastq"), READS).unwrap();
    ok(&d, &["compress", "x_1.fastq"]);
    // As `x_*` gives them: the old archive would also be the default output.
    let out = fqxv(&d, &["compress", "x_1.fastq", "x_1.fqxv"]);
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        said.contains("x_1.fqxv is already an fqxv archive"),
        "{said}"
    );
}

#[test]
fn files_of_different_runs_are_not_taken_for_mates() {
    let d = dir("unrelated");
    fs::write(d.join("a_1.fastq"), READS).unwrap();
    fs::write(
        d.join("b_1.fastq"),
        "@c 1\nACGT\n+\nIIII\n@d 1\nGG\n+\nI#\n",
    )
    .unwrap();
    let inputs = ["compress", "a_1.fastq", "b_1.fastq", "-o", "ab.fqxv"];
    let out = fqxv(&d, &inputs);
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(said.contains("are not mates"), "{said}");
    assert!(!d.join("ab.fqxv").exists());
    ok(&d, &[&inputs[..], &["--allow-mismatched-names"]].concat());
    assert!(d.join("ab.fqxv").is_file());
}

#[test]
fn decompress_writes_to_the_current_directory_unless_told_where() {
    let d = dir("default-decode");
    for sub in ["in", "work"] {
        fs::create_dir(d.join(sub)).unwrap();
    }
    fs::write(d.join("in/x_1.fastq"), READS).unwrap();
    fs::write(d.join("in/x_2.fastq"), READS).unwrap();
    ok(&d.join("in"), &["compress", "x_1.fastq", "x_2.fastq"]);
    ok(&d.join("in"), &["compress", "x_1.fastq", "-o", "one.fqxv"]);
    let work = d.join("work");

    ok(&work, &["decompress", "../in/x.fqxv", "--no-gzip"]);
    assert_eq!(fs::read_to_string(work.join("x_1.fastq")).unwrap(), READS);
    assert_eq!(fs::read_to_string(work.join("x_2.fastq")).unwrap(), READS);
    // Nothing is overwritten unasked.
    let out = fqxv(&work, &["decompress", "../in/x.fqxv", "--no-gzip"]);
    assert!(!out.status.success());

    fs::create_dir(work.join("out")).unwrap();
    ok(
        &work,
        &["decompress", "../in/x.fqxv", "--split", "out", "--no-gzip"],
    );
    assert!(work.join("out/x_1.fastq").is_file());
    ok(&work, &["decompress", "../in/one.fqxv", "-o", "out"]);
    assert!(work.join("out/one.fastq.gz").is_file());
    ok(&work, &["decompress", "../in/one.fqxv"]);
    assert!(work.join("one.fastq.gz").is_file());
    ok(
        &work,
        &["decompress", "../in/one.fqxv", "--fasta", "--no-gzip"],
    );
    assert!(work.join("one.fasta").is_file());
}
