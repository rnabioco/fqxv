//! `decompress --original`: the source files as they were, `.gz` included.
//!
//! Which files there were, and how each was compressed, is in the archive's metadata
//! ([`crate::origin`]). Nothing is published unless every file has the MD5 recorded for it.

use std::fs::File;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{SyncSender, sync_channel};
use std::thread::JoinHandle;

use anyhow::Context;
use fqxv::{Checksum, DecodeOptions, Info, Metadata, SourceFile, Stats};
use fqxv_deflate::{Rebuilder, Recipe};

use crate::CountingSink;
use crate::origin::{Both, Hasher, printable, recipe, restores};
use crate::output::AtomicOutput;

/// Text handed over at once, and how many such pieces may wait.
const PIECE: usize = 1 << 20;
const WAITING: usize = 8;

/// One file to restore.
#[derive(Debug)]
pub(crate) struct Plan {
    path: PathBuf,
    expected: Checksum,
    text: Option<Checksum>,
    /// `None` if the file was not compressed.
    recipe: Option<Recipe>,
}

/// The name to restore a source under: never a path, because it comes from the archive.
fn file_name(source: &SourceFile, archive: &Path, member: Option<usize>, gz: bool) -> String {
    let plain = |name: &&str| {
        !matches!(*name, "" | "." | "..")
            && !name.contains(['/', '\\', ':'])
            && name.chars().all(|c| printable(c) == c)
    };
    if let Some(name) = source.name.as_deref().filter(plain) {
        return name.to_string();
    }
    let stem = archive.file_stem().map(|s| s.to_string_lossy());
    let stem = stem.as_deref().unwrap_or("source");
    let member = member.map(|i| format!("_{}", i + 1)).unwrap_or_default();
    format!("{stem}{member}.fastq{}", if gz { ".gz" } else { "" })
}

/// Work out what to write into `dir`, or say why that cannot be done.
pub(crate) fn plan(
    info: &Info,
    metadata: Option<&Metadata>,
    archive: &Path,
    dir: &Path,
) -> anyhow::Result<Vec<Plan>> {
    let instead = "use -o or --split for its reads";
    let sources = metadata.map_or(&[][..], |m| &m.sources);
    if sources.is_empty() {
        anyhow::bail!("--original: the archive does not record its source files; {instead}");
    }
    let many = sources.len() > 1;
    let mut plans: Vec<Plan> = Vec::new();
    for (i, source) in sources.iter().enumerate() {
        let gz = source.file != source.text;
        let name = file_name(source, archive, many.then_some(i), gz);
        let Some(expected) = source.file else {
            anyhow::bail!("--original: the archive has no checksum for {name}; {instead}");
        };
        if !restores(info, source) {
            anyhow::bail!(
                "--original: {name} had text or detail that the archive does not keep; {instead}"
            );
        }
        let recipe = recipe(source).filter(|_| gz);
        if gz && recipe.is_none() {
            anyhow::bail!(
                "--original: the archive does not record how {name} was compressed; {instead}"
            );
        }
        let path = dir.join(name);
        if plans.iter().any(|p| p.path == path) {
            anyhow::bail!(
                "--original: two source files were named {}; {instead}",
                path.display()
            );
        }
        plans.push(Plan {
            path,
            expected,
            text: source.text,
            recipe,
        });
    }
    Ok(plans)
}

/// A file of known size. A damaged or hostile archive could go on for ever.
struct Upto {
    file: File,
    left: u64,
}

impl Write for Upto {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.file.write(buf)?;
        let left = self.left.checked_sub(n as u64);
        self.left = left.ok_or_else(|| io::Error::other("it gets longer than it was"))?;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

/// Where the text of a file goes.
enum Out {
    Plain(Both<Upto, Hasher>),
    Gzip(Box<Both<Rebuilder<Both<Upto, Hasher>>, Hasher>>),
}

impl Out {
    fn write(&mut self, piece: &[u8]) -> io::Result<()> {
        match self {
            Out::Plain(out) => out.write_all(piece),
            Out::Gzip(out) => out.write_all(piece),
        }
    }

    /// The checksums of the file and of the text.
    fn finish(self) -> io::Result<(Checksum, Checksum)> {
        match self {
            Out::Plain(Both(_, hasher)) => {
                let sum = hasher.finish();
                Ok((sum, sum))
            }
            Out::Gzip(out) => {
                let Both(rebuilder, text) = *out;
                let Both(_, file) = rebuilder.finish()?;
                Ok((file.finish(), text.finish()))
            }
        }
    }
}

/// Writes a file on its own thread, so that mates are compressed side by side.
pub(crate) struct Behind {
    buf: Vec<u8>,
    to: Option<SyncSender<Vec<u8>>>,
    thread: JoinHandle<io::Result<(Checksum, Checksum)>>,
}

impl Behind {
    fn new(mut out: Out) -> io::Result<Self> {
        let (to, from) = sync_channel::<Vec<u8>>(WAITING);
        let thread = std::thread::Builder::new()
            .name("original".into())
            .spawn(move || {
                for piece in from {
                    out.write(&piece)?;
                }
                out.finish()
            })?;
        Ok(Behind {
            buf: Vec::with_capacity(PIECE),
            to: Some(to),
            thread,
        })
    }

    fn send(&mut self) -> io::Result<()> {
        let piece = std::mem::replace(&mut self.buf, Vec::with_capacity(PIECE));
        let sent = self.to.as_ref().is_some_and(|to| to.send(piece).is_ok());
        // `finish` has the reason.
        match sent {
            true => Ok(()),
            false => Err(io::Error::other("writing the file failed")),
        }
    }

    fn finish(mut self) -> io::Result<(Checksum, Checksum)> {
        // If this fails, the thread says why.
        let _ = self.send();
        self.to = None;
        let done = self.thread.join();
        done.unwrap_or_else(|_| Err(io::Error::other("the writing thread was lost")))
    }
}

impl Write for Behind {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        // The decoder may hand over hundreds of megabytes at once.
        let n = buf.len().min(PIECE - self.buf.len());
        self.buf.extend_from_slice(&buf[..n]);
        if self.buf.len() == PIECE {
            self.send()?;
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Decode `archive` into the files of `plans`. `watch` is put in front of each to follow
/// the progress.
pub(crate) fn restore(
    archive: impl Read,
    plans: Vec<Plan>,
    force: bool,
    opts: DecodeOptions,
    watch: &dyn Fn(Behind) -> CountingSink<Behind>,
) -> anyhow::Result<Stats> {
    let mut pending = Vec::new();
    let mut files = Vec::new();
    for plan in &plans {
        let (output, file) = AtomicOutput::create(&plan.path, force)?;
        let out = Both(
            Upto {
                file,
                left: plan.expected.bytes,
            },
            Hasher::default(),
        );
        files.push(watch(Behind::new(match &plan.recipe {
            None => Out::Plain(out),
            Some(recipe) => Out::Gzip(Box::new(Both(
                Rebuilder::new(recipe.clone(), out),
                Hasher::default(),
            ))),
        })?));
        pending.push(output);
    }
    let decoded = match &mut files[..] {
        [one] => fqxv::decompress(archive, one, opts),
        all => fqxv::decompress_split(archive, all, opts),
    };
    // A file that failed explains why decoding stopped, so look at those first.
    for (plan, file) in plans.iter().zip(files) {
        let name = plan.path.display();
        let done = file.into_inner().finish();
        if let (Err(fqxv::Error::Io(_)), Err(_)) | (Ok(_), Err(_)) = (&decoded, &done) {
            done.with_context(|| format!("restoring {name}"))?;
            continue;
        }
        let (Ok(_), Ok((sum, text))) = (&decoded, done) else {
            continue;
        };
        if plan.text.is_some_and(|t| t != text) {
            anyhow::bail!("the archive does not decode to the text that {name} had");
        }
        if sum != plan.expected {
            anyhow::bail!(
                "{name} cannot be rebuilt exactly: how it was compressed was a guess from its \
                 start, which does not hold for the rest. Its text is intact; use -o or --split"
            );
        }
    }
    let stats = decoded?;
    for output in pending {
        output.commit()?;
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_from_an_archive_stay_in_the_directory() {
        let name = |stored: &str| {
            let source = SourceFile {
                name: Some(stored.into()),
                ..SourceFile::default()
            };
            file_name(&source, Path::new("dir/x.fqxv"), Some(1), true)
        };
        assert_eq!(name("a b_R2.fq.gz"), "a b_R2.fq.gz");
        for bad in [
            "", ".", "..", "../a", "/etc/a", "a/b", "c:\\a", "a\n", "a\0",
        ] {
            assert_eq!(name(bad), "x_2.fastq.gz", "{bad:?}");
        }
    }
}
