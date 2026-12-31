//! What the CLI says, and how it exits, when an archive or an input is not as it should be.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

mod common;
use common::{FQXV, covering_reads, dir, run};

/// Run fqxv in `dir`, whatever comes of it.
fn fqxv(dir: &Path, args: &[&str]) -> Output {
    Command::new(FQXV)
        .args(args)
        .current_dir(dir)
        .env_remove("FQXV_PASSWORD")
        .output()
        .expect("spawn fqxv")
}

fn out(o: &Output) -> String {
    String::from_utf8_lossy(&o.stdout).into_owned()
}

fn err(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// A directory with `a.fq` and `a.fqxv`, made with `args`, in blocks of 100 reads.
fn archive(name: &str, reads: usize, args: &[&str]) -> PathBuf {
    let d = dir(name);
    fs::write(
        d.join("a.fq"),
        covering_reads(reads, 0, |i| format!("r{i}")),
    )
    .unwrap();
    let all = ["compress", "a.fq", "-o", "a.fqxv", "--block-reads", "100"];
    let made = fqxv(&d, &[&all[..], args].concat());
    assert!(made.status.success(), "{}", err(&made));
    d
}

/// Copy the first `keep` bytes of `a.fqxv` to `cut.fqxv`.
fn cut(d: &Path, keep: impl Fn(usize) -> usize) {
    let whole = fs::read(d.join("a.fqxv")).unwrap();
    fs::write(d.join("cut.fqxv"), &whole[..keep(whole.len())]).unwrap();
}

#[test]
fn recover_says_that_a_cut_archive_lacks_reads() {
    // With and without a shared reference, which are recovered by different code.
    for (name, args) in [("rec_plain", &["--fast"][..]), ("rec_shared", &[])] {
        let d = archive(name, 2000, args);
        cut(&d, |n| n * 3 / 4);
        let o = fqxv(&d, &["decompress", "--recover", "cut.fqxv", "-o", "out.fq"]);
        assert!(o.status.success(), "{}", err(&o));
        assert!(err(&o).contains("how many reads are missing is unknown"));
        assert!(fs::metadata(d.join("out.fq")).unwrap().len() > 0);

        let o = fqxv(&d, &["decompress", "--recover", "a.fqxv", "-o", "all.fq"]);
        assert!(o.status.success());
        assert!(!err(&o).contains("warning"), "{}", err(&o));
    }
}

#[test]
fn recovering_nothing_is_a_failure() {
    let d = archive("rec_none", 200, &["--fast"]);
    cut(&d, |_| 200);
    let o = fqxv(&d, &["decompress", "--recover", "cut.fqxv", "-o", "out.fq"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(err(&o).contains("no reads could be recovered from cut.fqxv"));
    assert!(!d.join("out.fq").exists());

    // Nothing was lost of an archive that holds nothing.
    fs::write(d.join("none.fq"), "").unwrap();
    assert!(
        fqxv(&d, &["compress", "none.fq", "-o", "none.fqxv"])
            .status
            .success()
    );
    let o = fqxv(&d, &["decompress", "--recover", "none.fqxv", "-o", "n.fq"]);
    assert!(o.status.success(), "{}", err(&o));
}

#[test]
fn info_says_that_a_cut_archive_is_incomplete() {
    let d = archive("info_cut", 1000, &["--fast"]);
    cut(&d, |n| n / 2);
    let o = fqxv(&d, &["info", "cut.fqxv"]);
    assert!(o.status.success());
    assert!(out(&o).contains("INCOMPLETE"));
    let o = fqxv(&d, &["info", "cut.fqxv", "--json"]);
    assert!(out(&o).contains("\"complete\": false"));
    let o = fqxv(&d, &["info", "cut.fqxv", "--tsv"]);
    assert!(err(&o).contains("cut.fqxv is cut short"));
    assert_eq!(out(&o).lines().count(), 2);

    assert!(!out(&fqxv(&d, &["info", "a.fqxv"])).contains("INCOMPLETE"));
    let o = fqxv(&d, &["info", "a.fqxv", "--json"]);
    assert!(out(&o).contains("\"complete\": true"));
    assert_eq!(err(&fqxv(&d, &["info", "a.fqxv", "--tsv"])), "");
}

#[test]
fn verify_tells_a_wrong_passphrase_from_damage() {
    let d = dir("verdict");
    fs::write(d.join("pw"), "right\n").unwrap();
    fs::write(d.join("no"), "wrong\n").unwrap();
    fs::write(d.join("a.fq"), covering_reads(200, 0, |i| format!("r{i}"))).unwrap();
    let made = fqxv(
        &d,
        &["compress", "a.fq", "--encrypt", "--password-file", "pw"],
    );
    assert!(made.status.success(), "{}", err(&made));

    let verify = |args: &[&str]| {
        let o = fqxv(&d, &[&["verify", "a.fqxv"], args].concat());
        (o.status.code(), out(&o))
    };
    for args in [&["--password-file", "no"][..], &["--source"]] {
        let (code, said) = verify(args);
        assert_eq!(code, Some(1));
        assert!(said.ends_with("a.fqxv: NOT CHECKED\n"), "{said}");
        assert!(!said.contains("FAIL"), "{said}");
        let (code, said) = verify(&[args, &["--json"]].concat());
        assert_eq!(code, Some(1));
        assert!(said.contains("\"passed\": false"));
        assert!(said.contains("\"verdict\": \"not_checked\""));
    }
    for args in [&[][..], &["--password-file", "pw", "--source"]] {
        let (code, said) = verify(args);
        assert_eq!(code, Some(0));
        assert!(said.ends_with("a.fqxv: OK\n"), "{said}");
    }

    // Damage counts for more than the passphrase.
    let mut bytes = fs::read(d.join("a.fqxv")).unwrap();
    let mid = bytes.len() / 2;
    bytes[mid] ^= 0xff;
    fs::write(d.join("a.fqxv"), bytes).unwrap();
    let (code, said) = verify(&["--password-file", "no"]);
    assert_eq!(code, Some(1));
    assert!(said.ends_with("a.fqxv: CORRUPT\n"), "{said}");
}

#[test]
fn an_empty_passphrase_is_refused_when_compressing_only() {
    let d = dir("empty_pw");
    fs::write(d.join("a.fq"), "@a\nACGT\n+\nIIII\n").unwrap();
    fs::write(d.join("empty"), "\n").unwrap();
    let args = ["compress", "a.fq", "--encrypt"];
    let from_file = fqxv(&d, &[&args[..], &["--password-file", "empty"]].concat());
    let from_env = Command::new(FQXV)
        .args(args)
        .current_dir(&d)
        .env("FQXV_PASSWORD", "")
        .output()
        .unwrap();
    for o in [from_file, from_env] {
        assert_eq!(o.status.code(), Some(1));
        assert!(err(&o).contains("is empty"), "{}", err(&o));
    }
    assert!(!d.join("a.fqxv").exists());

    // An archive made with one before still opens.
    let mut old = Vec::new();
    let params = fqxv::Params {
        encrypt: Some(fqxv::EncryptSpec {
            passphrase: Vec::new(),
            kdf: fqxv::KdfParams::DEFAULT,
        }),
        ..Default::default()
    };
    fqxv::compress(&fs::read(d.join("a.fq")).unwrap()[..], &mut old, params).unwrap();
    fs::write(d.join("old.fqxv"), old).unwrap();
    let args = ["decompress", "old.fqxv", "-Z", "--password-file", "empty"];
    let o = fqxv(&d, &args);
    assert!(o.status.success(), "{}", err(&o));
    assert_eq!(out(&o), "@a\nACGT\n+\nIIII\n");
}

#[test]
fn compress_does_not_write_a_file_named_dash() {
    let d = dir("dash");
    fs::write(d.join("a.fq"), "@a\nACGT\n+\nIIII\n").unwrap();
    let o = fqxv(&d, &["compress", "a.fq", "-o", "-"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(err(&o).contains("compress cannot write to stdout; pass -o FILE"));
    assert!(!d.join("-").exists());
}

#[test]
fn windows_line_endings_are_warned_about() {
    let d = dir("crlf");
    fs::write(d.join("dos.fq"), "@a\r\nACGT\r\n+\r\nIIII\r\n").unwrap();
    fs::write(d.join("unix.fq"), "@a\nACGT\n+\nIIII\n").unwrap();
    let warning = "Windows line endings";
    let o = fqxv(&d, &["compress", "dos.fq", "-o", "dos.fqxv"]);
    assert!(o.status.success());
    assert!(err(&o).contains(warning), "{}", err(&o));
    let o = fqxv(&d, &["decompress", "dos.fqxv", "-Z"]);
    assert_eq!(out(&o), "@a\nACGT\n+\nIIII\n");

    // The second of two files, and stdin.
    let o = fqxv(&d, &["compress", "unix.fq", "dos.fq", "-o", "pair.fqxv"]);
    assert!(o.status.success());
    assert!(err(&o).contains("dos.fq has Windows line endings"));
    let o = Command::new(FQXV)
        .args(["compress", "-", "-o", "stdin.fqxv"])
        .current_dir(&d)
        .stdin(fs::File::open(d.join("dos.fq")).unwrap())
        .output()
        .unwrap();
    assert!(o.status.success());
    assert!(err(&o).contains(warning), "{}", err(&o));

    let o = fqxv(&d, &["compress", "unix.fq", "-o", "unix.fqxv"]);
    assert!(!err(&o).contains(warning), "{}", err(&o));
}

#[test]
fn a_bad_file_does_not_stop_a_batch() {
    let d = archive("batch", 100, &["--fast"]);
    fs::write(d.join("junk.fqxv"), "this is not an archive at all").unwrap();
    let files = ["junk.fqxv", "gone.fqxv", "a.fqxv"];

    for format in [&[][..], &["--tsv"], &["--json"]] {
        let o = fqxv(&d, &[&["info"], &files[..], format].concat());
        assert_eq!(o.status.code(), Some(1));
        assert!(out(&o).contains("a.fqxv"), "{}", out(&o));
        let said = err(&o);
        assert!(said.contains("junk.fqxv") && said.contains("gone.fqxv"));
        assert!(said.contains("2 of 3 inputs could not be read"), "{said}");
    }

    let o = fqxv(&d, &[&["verify"], &files[..]].concat());
    assert_eq!(o.status.code(), Some(1));
    let said = out(&o);
    assert!(said.contains("junk.fqxv: CORRUPT"), "{said}");
    assert!(said.contains("gone.fqxv: NOT CHECKED"), "{said}");
    assert!(said.contains("a.fqxv: OK"), "{said}");

    // One file: an error that names it.
    let o = fqxv(&d, &["info", "junk.fqxv"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(err(&o).contains("junk.fqxv"));
}

#[cfg(unix)]
mod signals {
    use super::*;
    use std::os::unix::process::ExitStatusExt;
    use std::time::{Duration, Instant};

    /// Run fqxv with a stdout that nobody reads.
    fn unread(d: &Path, args: &[&str]) -> Output {
        let (reader, writer) = std::io::pipe().unwrap();
        drop(reader);
        Command::new(FQXV)
            .args(args)
            .current_dir(d)
            .stdout(writer)
            .stderr(Stdio::piped())
            .spawn()
            .unwrap()
            .wait_with_output()
            .unwrap()
    }

    #[test]
    fn a_closed_pipe_ends_the_run_quietly() {
        let d = archive("pipe", 5000, &["--fast"]);
        for args in [
            &["info", "a.fqxv"][..],
            &["info", "a.fqxv", "--json"],
            &["verify", "a.fqxv"],
            &["verify", "a.fqxv", "--tsv"],
            &["compress", "a.fq", "--estimate"],
            &["-q", "decompress", "a.fqxv", "-Z"],
        ] {
            let o = unread(&d, args);
            assert_eq!(o.status.code(), Some(141), "{args:?}: {}", err(&o));
            assert_eq!(err(&o), "", "{args:?}");
        }
        // The result of a check does not depend on who reads it.
        cut(&d, |n| n / 2);
        assert_eq!(unread(&d, &["verify", "cut.fqxv"]).status.code(), Some(1));
    }

    /// Send `signal` to a compress that waits for input, started by `sh` after `setup`.
    /// Gives its status, having closed its input if the signal did not end it.
    fn interrupt(name: &str, setup: &str, signal: &str) -> (PathBuf, std::process::ExitStatus) {
        let d = dir(name);
        let mut child = Command::new("sh")
            .args([
                "-c",
                &format!("{setup} exec \"$0\" -q compress - -o s.fqxv"),
            ])
            .arg(FQXV)
            .current_dir(&d)
            .stdin(Stdio::piped())
            .spawn()
            .unwrap();
        let deadline = Instant::now() + Duration::from_secs(60);
        while fs::read_dir(&d).unwrap().count() == 0 {
            assert!(Instant::now() < deadline, "no temporary file");
            std::thread::sleep(Duration::from_millis(10));
        }
        let pid = child.id().to_string();
        run_kill(&[signal, &pid]);
        if !setup.is_empty() {
            // It must outlive the signal, so give that time to arrive.
            std::thread::sleep(Duration::from_millis(300));
            drop(child.stdin.take());
        }
        // Not `wait`, which would close the input.
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            assert!(Instant::now() < deadline, "still running");
            std::thread::sleep(Duration::from_millis(10));
        };
        (d, status)
    }

    fn run_kill(args: &[&str]) {
        assert!(Command::new("kill").args(args).status().unwrap().success());
    }

    #[test]
    fn signals_leave_no_partial_file() {
        for signal in ["-INT", "-TERM", "-HUP"] {
            let (d, status) = interrupt(&format!("signal{signal}"), "", signal);
            assert_eq!(status.code(), Some(130), "{signal}: {:?}", status.signal());
            assert_eq!(fs::read_dir(&d).unwrap().count(), 0, "{signal}");
        }
    }

    #[test]
    fn a_hangup_that_nohup_ignores_stays_ignored() {
        let (d, status) = interrupt("nohup", "trap '' HUP;", "-HUP");
        assert!(status.success(), "{status:?}");
        assert!(d.join("s.fqxv").exists());
        run(&["verify", d.join("s.fqxv").to_str().unwrap()]);
    }
}

#[test]
fn verify_does_not_call_a_fastq_corrupt() {
    let dir = dir("verify_not_archive");
    std::fs::write(dir.join("a.fq"), "@r\nACGT\n+\nIIII\n").unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_fqxv"))
        .current_dir(&dir)
        .args(["verify", "a.fq", "--source"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(
        said.contains("a.fq is not an fqxv archive; --source takes no file names"),
        "{said}"
    );
}
