//! Errors that name the file and say what to do about it.
//!
//! The library reports what is wrong with the bytes it was given. It does not know which
//! file they came from, nor what the command line offers. [`Subject::explain`] adds both to
//! what a command failed with.

use std::fs::File;
use std::io::{self, Read};
use std::path::{Path, PathBuf};

use fqxv::Error;

/// What a command works on.
pub(crate) enum Subject {
    /// FASTQ to be compressed.
    Fastq(Vec<PathBuf>),
    /// An archive to be decompressed. `recover` is whether that was asked for.
    Archive { path: PathBuf, recover: bool },
    /// Several archives, reported one by one.
    Batch,
}

/// A path as it is called in messages.
pub(crate) fn name_of(path: &Path) -> String {
    if path.as_os_str() == "-" {
        "standard input".to_string()
    } else {
        path.display().to_string()
    }
}

impl Subject {
    /// Explain an error of the library that nothing else has been said about.
    pub(crate) fn explain(&self, e: anyhow::Error) -> anyhow::Error {
        let bare = e.chain().next().and_then(|e| e.downcast_ref::<Error>());
        let Some(error) = bare else { return e };
        let said = match self {
            Subject::Fastq(inputs) => explain_fastq(inputs, error),
            Subject::Archive { path, recover } => explain_archive(path, *recover, error),
            Subject::Batch => None,
        };
        said.map_or(e, anyhow::Error::msg)
    }
}

fn explain_fastq(inputs: &[PathBuf], error: &Error) -> Option<String> {
    let names: Vec<String> = inputs.iter().map(|p| name_of(p)).collect();
    let all = names.join(" + ");
    Some(match error {
        Error::Input { input, .. } => {
            let name = names.get(*input).unwrap_or(&all);
            format!("{name}: {error}")
        }
        Error::InvalidFastq(_) | Error::RecordLengthMismatch { .. } => format!("{all}: {error}"),
        Error::UnequalInputs { shortest, reads } => {
            let name = names.get(*shortest).unwrap_or(&all);
            format!(
                "{name} ends after {} read{}, before the others. Files that are compressed \
                 together need the same reads in the same order: check that they \
                 belong together and that none is cut short",
                crate::report::thousands(*reads),
                if *reads == 1 { "" } else { "s" }
            )
        }
        Error::PartialSpot(g) => format!(
            "{all}: {error}. The file may be cut short; if its reads are not in groups of {g}, \
             pass --reads-per-spot 1"
        ),
        // Reading an input fails with an error that names it ([`NamedReader`]).
        Error::Io(io) if io.raw_os_error().is_some() => {
            format!("writing the archive or a temporary file: {io}")
        }
        _ => return None,
    })
}

fn explain_archive(path: &Path, recover: bool, error: &Error) -> Option<String> {
    let name = name_of(path);
    let stdin = path.as_os_str() == "-";
    let ends = matches!(error, Error::Truncated)
        || matches!(error, Error::Io(e) if e.kind() == io::ErrorKind::UnexpectedEof);
    Some(match error {
        // A header copy that is whole says it was one.
        Error::BadMagic if !recover && !stdin && has_header_copy(path) => format!(
            "{name} has a damaged header. To get back its reads: fqxv decompress --recover \
             {name} -o FILE"
        ),
        Error::BadMagic => format!("{name} is not an fqxv archive"),
        // Too short for a header, which hides that it is something else.
        _ if ends && !stdin && !has_magic(path) => format!("{name} is not an fqxv archive"),
        Error::PasswordRequired => format!(
            "{name} is encrypted: give its passphrase with --password-file or FQXV_PASSWORD"
        ),
        Error::Io(_) if !ends => return None,
        _ if ends || matches!(error, Error::Corrupt { .. }) || footer_is_lost(path) => {
            let mut said = format!("{name} is damaged or cut short: {error}");
            if stdin {
                said.push_str(
                    ". Check that the command before the pipe succeeded; to get back what is \
                     intact, write the archive to a file and use --recover",
                );
            } else if !recover && has_footer(path) {
                said.push_str(&format!(
                    ". To get back the reads that are intact: fqxv decompress --recover {name} \
                     -o FILE"
                ));
            }
            said
        }
        _ => format!("{name}: {error}"),
    })
}

pub(crate) fn has_magic(path: &Path) -> bool {
    let mut magic = [0u8; 4];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .is_ok_and(|()| magic == *b"FQXV")
}

fn has_header_copy(path: &Path) -> bool {
    File::open(path).is_ok_and(|f| fqxv::peek_recover(f).is_ok())
}

fn footer(path: &Path) -> Option<fqxv::Result<Option<u64>>> {
    File::open(path).ok().map(fqxv::expected_reads)
}

fn footer_is_lost(path: &Path) -> bool {
    matches!(footer(path), Some(Err(_)))
}

/// Whether the archive has a footer, or had one: `--recover` cannot help the layout that
/// has none.
fn has_footer(path: &Path) -> bool {
    !matches!(footer(path), Some(Ok(None)))
}

/// Compressed formats that are told from FASTQ by how they start, and the tool for each.
const OTHER_FORMATS: [(&[u8], &str, &str); 3] = [
    (&[0x28, 0xb5, 0x2f, 0xfd], "zstd", "zstd -dc"),
    (b"BZh", "bzip2", "bzip2 -dc"),
    (&[0xfd, b'7', b'z', b'X', b'Z'], "xz", "xz -dc"),
];

/// Refuse input that starts as a format which is not FASTQ, plain or gzipped.
pub(crate) fn refuse_other_formats(path: &Path, start: &[u8]) -> anyhow::Result<()> {
    let name = name_of(path);
    if start.starts_with(b"FQXV") {
        anyhow::bail!("{name} is already an fqxv archive; `fqxv decompress` restores its FASTQ");
    }
    for (magic, format, tool) in OTHER_FORMATS {
        if start.starts_with(magic) {
            anyhow::bail!(
                "{name} is compressed with {format}, which fqxv does not read; decompress it \
                 on the way in: {tool} FILE | fqxv compress - -o OUT.fqxv"
            );
        }
    }
    Ok(())
}

/// A pass-through reader whose errors name the file.
pub(crate) struct NamedReader<R> {
    pub(crate) inner: R,
    pub(crate) name: String,
    pub(crate) gzipped: bool,
}

impl<R: Read> Read for NamedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.inner.read(buf).map_err(|e| {
            let name = &self.name;
            let said = match e.kind() {
                io::ErrorKind::Interrupted => return e,
                io::ErrorKind::UnexpectedEof if self.gzipped => format!(
                    "{name}: the gzip data ends too early, so the file is cut short; copy or \
                     download it again"
                ),
                io::ErrorKind::InvalidData | io::ErrorKind::InvalidInput if self.gzipped => {
                    format!("{name}: the gzip data is damaged ({e})")
                }
                _ => format!("reading {name}: {e}"),
            };
            io::Error::new(e.kind(), said)
        })
    }
}
