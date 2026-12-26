//! End-to-end tests of `compress --rm-source`: the inputs go only when the archive is
//! known to hold them (#201).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

/// An empty directory of the test's own.
fn dir(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("rm-source-{name}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Run `fqxv` in `dir`.
fn fqxv(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .current_dir(dir)
        .args(args)
        .env("FQXV_PASSWORD", "a passphrase")
        .stdin(Stdio::null())
        .output()
        .unwrap()
}

fn reads(n: usize, len: usize, mate: u8) -> String {
    let mut state = 7u32 + u32::from(mate);
    let mut out = String::new();
    for i in 0..n {
        let mut line = |of: &[u8]| -> String {
            (0..len)
                .map(|_| {
                    state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    char::from(of[(state >> 24) as usize % of.len()])
                })
                .collect()
        };
        let (seq, qual) = (line(b"ACGTN"), line(b"#,:F"));
        out.push_str(&format!("@x:{i} {mate}:N:0\n{seq}\n+\n{qual}\n"));
    }
    out
}

/// `args` must be refused with `why`, leaving `dir` as it was.
fn refused(dir: &Path, args: &[&str], why: &str) {
    let list = || {
        let mut names: Vec<_> = fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .collect();
        names.sort();
        names
    };
    let before = list();
    let out = fqxv(dir, args);
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{args:?}");
    assert!(said.contains(why), "{args:?}: {said}");
    assert_eq!(list(), before, "{args:?}");
}

#[test]
fn inputs_go_once_the_archive_holds_them() {
    let d = dir("ok");
    let cases: [&[&str]; 7] = [
        &[],
        &["--fast"],
        &["--encrypt"],
        &["--block-reads", "100"],
        &["--order", "any", "--keep-order"],
        &["--interleaved", "5"],
        &["-q"],
    ];
    for extra in cases {
        let text = reads(1000, 60, 1);
        fs::write(d.join("a.fq"), &text).unwrap();
        let out = fqxv(
            &d,
            &[&["compress", "a.fq", "-f", "--rm-source"], extra].concat(),
        );
        let said = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{extra:?}: {said}");
        assert!(!d.join("a.fq").exists(), "{extra:?}");
        assert_eq!(said.contains("deleted: a.fq"), extra != ["-q"], "{said}");
        let back = fqxv(&d, &["decompress", "a.fqxv", "-Z"]).stdout;
        assert!(back == text.as_bytes(), "{extra:?}");
    }
}

#[test]
fn pairs_and_long_reads_go_too() {
    let d = dir("pairs");
    fs::write(d.join("a_1.fq"), reads(500, 80, 1)).unwrap();
    fs::write(d.join("a_2.fq"), reads(500, 50, 2)).unwrap();
    fs::write(d.join("long.fq"), reads(40, 3000, 1)).unwrap();
    for args in [&["a_1.fq", "a_2.fq", "-o", "a.fqxv"][..], &["long.fq"]] {
        let out = fqxv(&d, &[&["compress", "--rm-source"], args].concat());
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    let mut left: Vec<_> = fs::read_dir(&d)
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect();
    left.sort();
    assert_eq!(left, ["a.fqxv", "long.fqxv"]);
}

#[test]
fn what_cannot_be_kept_or_deleted_safely_is_refused() {
    let d = dir("refused");
    fs::write(d.join("a.fq"), reads(50, 60, 1)).unwrap();
    fs::write(d.join("b.fq"), reads(50, 60, 2)).unwrap();
    fs::write(d.join("crlf.fq"), "@a\r\nA\r\n+\r\nI\r\n").unwrap();
    let base = ["compress", "--rm-source", "-f", "-o", "o.fqxv"];
    let no = |args: &[&str], why: &str| refused(&d, &[&base, args].concat(), why);

    no(&["-"], "not stdin");
    no(&["a.fq", "-"], "not stdin");
    no(&["a.fq", "a.fq"], "more than once");
    no(&["a.fq", "./a.fq"], "more than once");
    no(&["crlf.fq"], "Windows line endings");
    no(&["."], "not a regular file");
    no(&["a.fq", "--quality-bin", "bin8"], "lossy --quality-bin");
    no(&["a.fq", "--max-lossy"], "cannot be used with");
    no(&["a.fq", "--estimate"], "cannot be used with");
    no(&["a.fq", "--order", "shuffle"], "needs read order");
    no(
        &["a.fq", "--order", "shuffle", "--keep-order"],
        "needs read order",
    );
    no(&["a.fq", "--order", "any"], "needs read order");
    // The output is an input, by the same name or not.
    let over = ["compress", "--rm-source", "-f", "-o"];
    refused(
        &d,
        &[&over, &["a.fq", "a.fq"][..]].concat(),
        "also the output",
    );
    refused(
        &d,
        &[&over, &["b.fq", "a.fq", "b.fq"][..]].concat(),
        "also the output",
    );
    // An archive is there already.
    fs::write(d.join("a.fqxv"), "mine").unwrap();
    refused(&d, &["compress", "--rm-source", "a.fq"], "already exists");
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("a.fq", d.join("link.fq")).unwrap();
        no(&["link.fq"], "symbolic link");
        fs::hard_link(d.join("a.fq"), d.join("hard.fq")).unwrap();
        no(&["a.fq", "hard.fq"], "more than once");
        refused(
            &d,
            &[&over, &["hard.fq", "a.fq"][..]].concat(),
            "also the output",
        );
    }
    assert_eq!(
        fs::read_to_string(d.join("a.fq")).unwrap(),
        reads(50, 60, 1)
    );
}

#[test]
fn an_archive_that_differs_keeps_the_inputs() {
    let d = dir("differs");
    // The second record's line endings are not kept, which only the comparison sees.
    let text = format!("{}@b\r\nA\r\n+\r\nI\r\n", reads(1, 60, 1));
    fs::write(d.join("a.fq"), &text).unwrap();
    let plain = fqxv(&d, &["compress", "a.fq", "--verify", "-o", "v.fqxv"]);
    assert!(plain.status.success());
    let out = fqxv(&d, &["compress", "a.fq", "--rm-source"]);
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(said.contains("differs from the input at read 2"), "{said}");
    assert_eq!(fs::read_to_string(d.join("a.fq")).unwrap(), text);
    assert!(!d.join("a.fqxv").exists());

    // Nor does input that does not parse to its end.
    let cut = &reads(20, 60, 1)[..2000];
    fs::write(d.join("a.fq"), cut).unwrap();
    assert!(
        !fqxv(&d, &["compress", "a.fq", "--rm-source"])
            .status
            .success()
    );
    assert_eq!(fs::read_to_string(d.join("a.fq")).unwrap(), cut);
}

#[cfg(unix)]
#[test]
fn an_interrupted_run_keeps_the_inputs() {
    let d = dir("signal");
    let text = reads(60_000, 100, 1);
    fs::write(d.join("a.fq"), &text).unwrap();
    let mut run = Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .current_dir(&d)
        .args(["compress", "a.fq", "--rm-source", "-q"])
        .spawn()
        .unwrap();
    let partial = d.join(format!(".a.fqxv.{}.partial", run.id()));
    while !partial.exists() {
        assert!(run.try_wait().unwrap().is_none(), "finished too soon");
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
    let kill = Command::new("kill")
        .args(["-TERM", &run.id().to_string()])
        .status();
    assert!(kill.unwrap().success());
    assert!(!run.wait().unwrap().success());
    assert!(fs::read_to_string(d.join("a.fq")).unwrap() == text);
    assert!(!d.join("a.fqxv").exists());
}
