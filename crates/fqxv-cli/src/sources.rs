//! `compress --rm-source`: deciding whether the inputs may be deleted.
//!
//! Everything here fails closed. The inputs are deleted only by [`Sources::remove`], the
//! last step of a run in which each of these held:
//!
//! 1. every input is a regular file of its own ([`Sources::check`]);
//! 2. the archive decodes to the records of the inputs, read again and compared byte for
//!    byte ([`Compare`]). `fqxv::verify_roundtrip` alone would not do: it proves that the
//!    archive holds what the parser saw, which is not evidence about the parser;
//! 3. the archive and the directory entry naming it were flushed to disk;
//! 4. every input is still the file that was read, by identity, size and time.
//!
//! Any error, or a signal, before the last step leaves all inputs. Once it has begun, the
//! archive is complete, whatever happens to the rest of the deletions.

use std::fs::{self, Metadata};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::time::SystemTime;

use anyhow::Context;

/// What tells one file from another.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Identity {
    /// Device and inode, or the resolved path where there are none.
    #[cfg(unix)]
    file: (u64, u64),
    #[cfg(not(unix))]
    file: PathBuf,
}

impl Identity {
    fn of(path: &Path, meta: &Metadata) -> io::Result<Self> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let _ = path;
            Ok(Identity {
                file: (meta.dev(), meta.ino()),
            })
        }
        #[cfg(not(unix))]
        {
            let _ = meta;
            Ok(Identity {
                file: fs::canonicalize(path)?,
            })
        }
    }
}

/// An input as it was before it was read.
#[derive(Debug, PartialEq, Eq)]
struct Source {
    path: PathBuf,
    identity: Identity,
    len: u64,
    modified: Option<SystemTime>,
}

impl Source {
    fn look(path: &Path) -> anyhow::Result<Self> {
        let shown = path.display();
        if path.as_os_str() == "-" {
            anyhow::bail!("--rm-source needs files, not stdin");
        }
        // Of the path itself, not of what a link points to.
        let meta = fs::symlink_metadata(path).with_context(|| format!("opening input {shown}"))?;
        if meta.file_type().is_symlink() {
            anyhow::bail!("--rm-source: {shown} is a symbolic link; give the file it points to");
        }
        if !meta.is_file() {
            anyhow::bail!("--rm-source: {shown} is not a regular file");
        }
        Ok(Source {
            path: path.to_path_buf(),
            identity: Identity::of(path, &meta)?,
            len: meta.len(),
            modified: meta.modified().ok(),
        })
    }
}

/// The inputs of a run that is to delete them.
#[derive(Debug)]
pub(crate) struct Sources(Vec<Source>);

impl Sources {
    /// Refuse inputs that could not be deleted safely. Call before reading them.
    pub(crate) fn check(inputs: &[PathBuf], output: &Path) -> anyhow::Result<Self> {
        let mut sources: Vec<Source> = Vec::with_capacity(inputs.len());
        // An output that does not exist yet cannot be one of the inputs.
        let output_file = match fs::metadata(output) {
            Ok(meta) => Some(Identity::of(output, &meta)?),
            Err(e) if e.kind() == io::ErrorKind::NotFound => None,
            Err(e) => return Err(e).with_context(|| format!("opening {}", output.display())),
        };
        for path in inputs {
            let source = Source::look(path)?;
            let shown = path.display();
            if output_file.as_ref() == Some(&source.identity) {
                anyhow::bail!("--rm-source: {shown} is also the output");
            }
            if sources.iter().any(|s| s.identity == source.identity) {
                anyhow::bail!("--rm-source: {shown} is given more than once");
            }
            sources.push(source);
        }
        Ok(Sources(sources))
    }

    /// Delete the inputs, if none has changed since [`Sources::check`]. Gives their
    /// paths.
    pub(crate) fn remove(self) -> anyhow::Result<Vec<PathBuf>> {
        for source in &self.0 {
            if Source::look(&source.path)? != *source {
                anyhow::bail!(
                    "{} changed while it was being compressed; no input was deleted",
                    source.path.display()
                );
            }
        }
        let mut removed = Vec::with_capacity(self.0.len());
        for source in self.0 {
            fs::remove_file(&source.path)
                .with_context(|| format!("deleting input {}", source.path.display()))?;
            removed.push(source.path);
        }
        Ok(removed)
    }
}

/// Read the start of `input`, past the end of its first line unless that is very long.
/// Gives what was read, and whether the line ends as on Windows.
pub(crate) fn first_line(input: &mut impl Read) -> io::Result<(Vec<u8>, bool)> {
    let mut head = Vec::new();
    while head.len() < 1 << 20 {
        let start = head.len();
        if input.by_ref().take(1 << 13).read_to_end(&mut head)? == 0 {
            break;
        }
        if let Some(at) = head[start..].iter().position(|&b| b == b'\n') {
            let crlf = head[..start + at].ends_with(b"\r");
            return Ok((head, crlf));
        }
    }
    Ok((head, false))
}

/// Refuse input with Windows line endings before a long run, rather than after it.
/// Archives do not keep them, so [`Compare`] would find a difference in every line.
pub(crate) fn refuse_crlf(mut input: impl Read, path: &Path) -> anyhow::Result<()> {
    let (_, crlf) =
        first_line(&mut input).with_context(|| format!("reading input {}", path.display()))?;
    if crlf {
        anyhow::bail!(
            "--rm-source: {} has Windows line endings, which an archive does not keep",
            path.display()
        );
    }
    Ok(())
}

/// Takes the FASTQ an archive decodes to, and fails at the first difference from the
/// inputs it was made of, one record from each in turn.
///
/// Two differences are allowed: text after the `+` of a separator line, which archives
/// drop by design, and a missing newline at the end of an input.
pub(crate) struct Compare<R> {
    inputs: Vec<BufReader<R>>,
    /// Records taken from the inputs.
    records: u64,
    /// The last of them, and how much of it has been matched.
    record: Vec<u8>,
    at: usize,
}

impl<R: Read> Compare<R> {
    pub(crate) fn new(inputs: Vec<R>) -> Self {
        Compare {
            inputs: inputs
                .into_iter()
                .map(|r| BufReader::with_capacity(1 << 20, r))
                .collect(),
            records: 0,
            record: Vec::new(),
            at: 0,
        }
    }

    /// Take the next record from the inputs; `false` at the end of the one it is due
    /// from.
    fn advance(&mut self) -> io::Result<bool> {
        let member = (self.records % self.inputs.len() as u64) as usize;
        let input = &mut self.inputs[member];
        self.record.clear();
        self.at = 0;
        for line in 0..4 {
            let start = self.record.len();
            if input.read_until(b'\n', &mut self.record)? == 0 && line == 0 {
                return Ok(false);
            }
            if line == 2 && self.record.get(start) == Some(&b'+') {
                self.record.truncate(start + 1);
            }
            if self.record.len() == start || self.record.last() != Some(&b'\n') {
                self.record.push(b'\n');
            }
        }
        self.records += 1;
        Ok(true)
    }

    fn differs(&self) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "the archive differs from the input at read {}",
                self.records
            ),
        )
    }

    /// Check that nothing is left of the inputs. Gives the number of records.
    pub(crate) fn finish(mut self) -> io::Result<u64> {
        if self.at != self.record.len() {
            return Err(self.differs());
        }
        for input in &mut self.inputs {
            if !input.fill_buf()?.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "the input holds more than the archive",
                ));
            }
        }
        Ok(self.records)
    }
}

impl<R: Read> Write for Compare<R> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut rest = buf;
        while !rest.is_empty() {
            if self.at == self.record.len() && !self.advance()? {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "the archive holds more than the input",
                ));
            }
            let n = rest.len().min(self.record.len() - self.at);
            if rest[..n] != self.record[self.at..self.at + n] {
                return Err(self.differs());
            }
            self.at += n;
            rest = &rest[n..];
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Compare `decoded`, written in pieces of every small size, with `inputs`.
    fn compare(inputs: &[&str], decoded: &str) -> Result<u64, String> {
        let mut results = (1..=decoded.len().clamp(1, 9)).map(|step| {
            let mut c = Compare::new(inputs.iter().map(|s| s.as_bytes()).collect());
            for piece in decoded.as_bytes().chunks(step) {
                c.write_all(piece).map_err(|e| e.to_string())?;
            }
            c.finish().map_err(|e| e.to_string())
        });
        let first = results.next().unwrap();
        assert!(results.all(|r| r == first));
        first
    }

    const A: &str = "@a\nAC\n+\nII\n";
    const B: &str = "@b\nG\n+\nI\n";

    #[test]
    fn equal_records_match_in_turn() {
        assert_eq!(compare(&[""], ""), Ok(0));
        assert_eq!(compare(&[&format!("{A}{B}")], &format!("{A}{B}")), Ok(2));
        assert_eq!(compare(&[A, B], &format!("{A}{B}")), Ok(2));
        // The two differences archives have by design.
        assert_eq!(compare(&["@a\nAC\n+a\nII"], A), Ok(1));
        // A read without bases, at the end of a file without a last newline.
        assert_eq!(compare(&["@a\n\n+\n"], "@a\n\n+\n\n"), Ok(1));
    }

    #[test]
    fn any_other_difference_is_found() {
        for (at, _) in A.char_indices() {
            let mut bad = A.as_bytes().to_vec();
            bad[at] ^= 1;
            let bad = String::from_utf8(bad).unwrap();
            assert!(compare(&[A], &bad).is_err(), "{at}");
        }
        assert!(compare(&[B, A], &format!("{A}{B}")).is_err());
        assert!(compare(&[&A.replace('\n', "\r\n")], A).is_err());
        assert!(compare(&[A], "").unwrap_err().contains("input holds more"));
        let twice = format!("{A}{A}");
        assert!(
            compare(&[A], &twice)
                .unwrap_err()
                .contains("archive holds more")
        );
        assert!(compare(&[A], &A[..A.len() - 1]).is_err());
        // One file of a pair is longer.
        assert!(compare(&[&twice, B], &format!("{A}{B}")).is_err());
    }

    #[test]
    fn a_changed_input_keeps_them_all() {
        let dir = std::env::temp_dir().join(format!("fqxv-sources-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let inputs = [dir.join("1.fq"), dir.join("2.fq")];
        for i in &inputs {
            fs::write(i, A).unwrap();
        }
        let sources = Sources::check(&inputs, &dir.join("out.fqxv")).unwrap();
        fs::write(&inputs[1], format!("{A}{B}")).unwrap();
        let said = sources.remove().unwrap_err().to_string();
        assert!(said.contains("2.fq changed"), "{said}");
        assert!(inputs.iter().all(|i| i.exists()));

        // The same, for another file put in its place.
        let sources = Sources::check(&inputs, &dir.join("out.fqxv")).unwrap();
        fs::rename(&inputs[1], dir.join("3.fq")).unwrap();
        assert!(sources.remove().is_err());
        assert!(inputs[0].exists());

        let sources = Sources::check(&inputs[..1], &dir.join("out.fqxv")).unwrap();
        assert_eq!(sources.remove().unwrap(), inputs[..1]);
        assert!(!inputs[0].exists());
        fs::remove_dir_all(&dir).unwrap();
    }
}
