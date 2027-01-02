//! What `compress` records about its input files, and `info` and `verify` do with it.
//!
//! The FASTQ of every input passes through a [`Tap`], which hashes it with XXH3 on a
//! thread of its own. A gzipped input has a second one, which takes the MD5 of the file as
//! it is. MD5 is what such files are delivered with, but too slow for the FASTQ in them.

use std::io::{self, Read, Write};
use std::path::Path;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use anyhow::Context;
use fqxv::{Checksum, Info, Metadata, MetadataSource, SourceFile};
use md5::{Digest, Md5};
use serde::Serialize;
use serde_json::value::RawValue;
use tracing::warn;
use xxhash_rust::xxh3::Xxh3;

/// Bytes handed to a hashing thread at a time, and how many such pieces may wait.
const PIECE: usize = 1 << 20;
const PIECES: usize = 4;

enum Hash {
    /// For a compressed file.
    Md5(Md5),
    /// For FASTQ. 128 bits, so that it can also tell files apart in a large collection.
    Xxh3(Box<Xxh3>),
}

/// Takes the checksum of a file or of FASTQ.
struct Hasher {
    hash: Hash,
    bytes: u64,
}

impl Hasher {
    fn new(text: bool) -> Self {
        let hash = match text {
            true => Hash::Xxh3(Box::default()),
            false => Hash::Md5(Md5::default()),
        };
        Hasher { hash, bytes: 0 }
    }

    fn take(&mut self, piece: &[u8]) {
        match &mut self.hash {
            Hash::Md5(h) => Digest::update(h, piece),
            Hash::Xxh3(h) => h.update(piece),
        }
        self.bytes += piece.len() as u64;
    }

    /// Size and hash of everything written.
    fn finish(self) -> Checksum {
        Checksum {
            bytes: self.bytes,
            hash: match self.hash {
                Hash::Md5(h) => h.finalize().into(),
                Hash::Xxh3(h) => h.digest128().to_be_bytes(),
            },
        }
    }
}

impl Write for Hasher {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.take(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Follows the lines of FASTQ, looking for what an archive does not keep.
#[derive(Default)]
struct Lines {
    /// Line ends seen, and the bytes of the line since, as far as they matter.
    ended: u64,
    len: u64,
    last: u8,
    /// Something was found.
    differs: bool,
}

impl Lines {
    fn take(&mut self, piece: &[u8]) {
        if self.differs {
            return;
        }
        let mut from = 0;
        for end in memchr::memchr_iter(b'\n', piece) {
            self.part(&piece[from..end]);
            // The third line of a record is a bare `+`, and no line ends in `\r`.
            self.differs |= self.last == b'\r' || self.ended % 4 == 2 && self.len != 1;
            self.ended += 1;
            (self.len, self.last) = (0, 0);
            from = end + 1;
        }
        self.part(&piece[from..]);
    }

    fn part(&mut self, part: &[u8]) {
        if let Some(&last) = part.last() {
            self.len += part.len() as u64;
            self.last = last;
        }
    }

    /// Whether fqxv would write the same text. It ends with the end of a record.
    fn exact(&self) -> bool {
        !self.differs && self.len == 0 && self.ended.is_multiple_of(4)
    }
}

/// What becomes of the bytes passing through a [`Tap`].
enum Tapped {
    /// The end of the input has not been reached.
    Reading,
    Hashing(JoinHandle<(Checksum, bool)>),
    Done(Checksum, bool),
    /// The hashing thread was lost.
    Failed,
}

/// The result of a [`Tap`], for when it has passed on its last byte.
#[derive(Clone)]
struct Tally(Arc<Mutex<Tapped>>);

impl Tally {
    /// Checksum, and whether fqxv writes the same text. `None` if the input was not read
    /// to its end. Waits for the hashing thread, but never for the reader.
    fn get(&self) -> Option<(Checksum, bool)> {
        let mut state = self.0.lock().expect("no panic while held");
        if matches!(*state, Tapped::Hashing(_))
            && let Tapped::Hashing(thread) = std::mem::replace(&mut *state, Tapped::Failed)
            && let Ok((sum, exact)) = thread.join()
        {
            *state = Tapped::Done(sum, exact);
        }
        match *state {
            Tapped::Done(sum, exact) => Some((sum, exact)),
            _ => None,
        }
    }
}

/// Passes a reader's bytes on, and to a thread that hashes them.
struct Tap<R> {
    inner: R,
    piece: Vec<u8>,
    /// Pieces to hash, and used ones to fill again. `None` once the input has ended.
    to: Option<SyncSender<Vec<u8>>>,
    back: Receiver<Vec<u8>>,
    thread: Option<JoinHandle<(Checksum, bool)>>,
    tally: Tally,
}

impl<R: Read> Tap<R> {
    /// `text` says that it is FASTQ and not a compressed file.
    fn new(inner: R, text: bool) -> io::Result<(Self, Tally)> {
        let (to, pieces) = sync_channel::<Vec<u8>>(PIECES);
        // Never full: there are fewer pieces than places.
        let (used, back) = sync_channel(PIECES + 2);
        let thread = std::thread::Builder::new()
            .name("checksum".into())
            .spawn(move || {
                let mut hasher = Hasher::new(text);
                let mut lines = Lines::default();
                for mut piece in pieces {
                    hasher.take(&piece);
                    if text {
                        lines.take(&piece);
                    }
                    piece.clear();
                    let _ = used.try_send(piece);
                }
                (hasher.finish(), lines.exact())
            })?;
        let tally = Tally(Arc::new(Mutex::new(Tapped::Reading)));
        let tap = Tap {
            inner,
            piece: Vec::with_capacity(PIECE),
            to: Some(to),
            back,
            thread: Some(thread),
            tally: tally.clone(),
        };
        Ok((tap, tally))
    }

    fn hand_over(&mut self) {
        let next = self.back.try_recv();
        let next = next.unwrap_or_else(|_| Vec::with_capacity(PIECE));
        let piece = std::mem::replace(&mut self.piece, next);
        if let Some(to) = &self.to {
            // It fails only if the thread has died, which `Tally::get` reports.
            let _ = to.send(piece);
        }
    }
}

impl<R: Read> Read for Tap<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(out)?;
        if self.to.is_none() || out.is_empty() {
            return Ok(n);
        }
        if n == 0 {
            self.hand_over();
            self.to = None;
            if let Some(thread) = self.thread.take() {
                *self.tally.0.lock().expect("no panic while held") = Tapped::Hashing(thread);
            }
            return Ok(0);
        }
        // One read may return gigabytes, as `read_to_end` does, so cut it into pieces:
        // the queue then holds no more than a few of them.
        let mut rest = &out[..n];
        while !rest.is_empty() {
            let (now, after) = rest.split_at(rest.len().min(PIECE - self.piece.len()));
            self.piece.extend_from_slice(now);
            rest = after;
            if self.piece.len() >= PIECE {
                self.hand_over();
            }
        }
        Ok(n)
    }
}

/// One input as it is being read.
struct Input {
    name: Option<String>,
    /// `None` for an input that is not compressed.
    file: Option<Tally>,
    text: Option<Tally>,
}

/// Gathers what to record about the inputs while they are read.
#[derive(Clone)]
pub(crate) struct Recorder {
    names: bool,
    inputs: Arc<Mutex<Vec<Input>>>,
}

impl Recorder {
    /// `names` says to record file names too.
    pub(crate) fn new(names: bool) -> Self {
        Recorder {
            names,
            inputs: Arc::default(),
        }
    }

    /// Start on the next input, whose bytes `raw` reads.
    pub(crate) fn file(
        &self,
        path: &Path,
        raw: Box<dyn Read + Send>,
        compressed: bool,
    ) -> io::Result<Box<dyn Read + Send>> {
        // A pipe such as `/dev/fd/63` has no name worth keeping.
        let is_file = std::fs::metadata(path).is_ok_and(|m| m.is_file());
        let name = path.file_name().filter(|_| self.names && is_file);
        let (tap, tally) = Tap::new(raw, !compressed)?;
        let (file, text) = match compressed {
            true => (Some(tally), None),
            false => (None, Some(tally)),
        };
        self.inputs
            .lock()
            .expect("no panic while held")
            .push(Input {
                name: name.map(|n| n.to_string_lossy().into_owned()),
                file,
                text,
            });
        Ok(Box::new(tap))
    }

    /// The FASTQ in the input that was started last, which is compressed.
    pub(crate) fn text(&self, text: Box<dyn Read + Send>) -> io::Result<Box<dyn Read + Send>> {
        let (tap, tally) = Tap::new(text, true)?;
        if let Some(input) = self.inputs.lock().expect("no panic while held").last_mut() {
            input.text = Some(tally);
        }
        Ok(Box::new(tap))
    }

    fn sources(&self) -> Vec<SourceFile> {
        let inputs = self.inputs.lock().expect("no panic while held");
        let source = |input: &Input| {
            let file = input.file.as_ref().and_then(Tally::get);
            let text = input.text.as_ref().and_then(Tally::get);
            if text.is_none() || file.is_none() && input.file.is_some() {
                warn!("an input was not read to its end, so its checksum is not recorded");
            }
            SourceFile {
                name: input.name.clone(),
                file: file.map(|f| f.0),
                text: text.map(|t| t.0),
                exact: text.is_some_and(|t| t.1),
            }
        };
        inputs.iter().map(source).collect()
    }
}

/// What to give the library as [`fqxv::Params::metadata`].
pub(crate) fn metadata_source(
    recorder: Option<Recorder>,
    user: Option<String>,
) -> Option<MetadataSource> {
    if recorder.is_none() && user.is_none() {
        return None;
    }
    Some(MetadataSource::new(move || Metadata {
        sources: recorder.as_ref().map(Recorder::sources).unwrap_or_default(),
        user: user.clone(),
    }))
}

/// Read `--metadata`'s file, which has to be JSON. The text is kept as it is.
pub(crate) fn read_user_metadata(path: &Path) -> anyhow::Result<String> {
    /// Leaves room for the rest below the library's limit.
    const MOST: usize = 15 << 20;
    let shown = path.display();
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {shown}"))?;
    // Some editors put a byte order mark first, which is not JSON.
    let text = text.trim_start_matches('\u{feff}').trim();
    if text.len() > MOST {
        anyhow::bail!("--metadata: {shown} is larger than 15 MiB");
    }
    serde_json::from_str::<&RawValue>(text)
        .with_context(|| format!("--metadata: {shown} is not valid JSON"))?;
    Ok(text.to_string())
}

/// Whether decompressing gives back `source.text` byte for byte.
fn restores(info: &Info, source: &SourceFile) -> bool {
    source.exact && info.quality_binning == 0 && info.keep_order && !info.regenerated_names
}

/// A source file in `info --json`.
#[derive(Debug, Serialize)]
pub(crate) struct SourceJson {
    #[serde(skip_serializing_if = "Option::is_none")]
    name: Option<String>,
    /// The file as it was given, if it was compressed.
    #[serde(skip_serializing_if = "Option::is_none")]
    bytes: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    md5: Option<String>,
    /// The FASTQ in it.
    #[serde(skip_serializing_if = "Option::is_none")]
    fastq_bytes: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    fastq_xxh128: Option<String>,
    /// Whether decompressing gives FASTQ with that hash.
    fastq_restored: bool,
}

pub(crate) fn sources_json(info: &Info, m: &Metadata) -> Vec<SourceJson> {
    let json = |s: &SourceFile| SourceJson {
        name: s.name.clone(),
        bytes: s.file.map(|c| c.bytes),
        md5: s.file.map(|c| c.hex()),
        fastq_bytes: s.text.map(|c| c.bytes),
        fastq_xxh128: s.text.map(|c| c.hex()),
        fastq_restored: restores(info, s),
    };
    m.sources.iter().map(json).collect()
}

/// The user's metadata for `info --json`: itself if it is JSON, as the CLI makes sure,
/// or a string holding whatever another program stored.
pub(crate) fn user_json(user: &str) -> serde_json::Result<Box<RawValue>> {
    RawValue::from_string(user.to_string()).or_else(|_| serde_json::value::to_raw_value(user))
}

/// Rows for the human `info` table.
pub(crate) fn source_rows(info: &Info, m: &Metadata) -> Vec<[String; 2]> {
    let mut rows = Vec::new();
    let many = m.sources.len() > 1;
    for (i, s) in m.sources.iter().enumerate() {
        let key = |what: &str| match many {
            true => format!("{what} {}", i + 1),
            false => what.to_string(),
        };
        if let Some(name) = &s.name {
            // It comes from the archive, and must not reach the terminal as controls.
            let shown: String = name.chars().map(printable).collect();
            rows.push([key("source file"), shown]);
        }
        if let Some(c) = &s.file {
            rows.push([key("source md5"), c.hex()]);
        }
        if let Some(c) = &s.text {
            rows.push([key("fastq xxh128"), c.hex()]);
        }
        if s.text.is_some() && !restores(info, s) {
            let why = "decompressing gives other bytes than the source had";
            rows.push([key("fastq note"), why.to_string()]);
        }
    }
    rows
}

fn printable(c: char) -> char {
    if c.is_control() { '\u{fffd}' } else { c }
}

/// The user's metadata for a terminal. JSON needs no other control characters.
pub(crate) fn user_text(user: &str) -> String {
    let keep = |c: char| {
        if c == '\n' || c == '\t' {
            c
        } else {
            printable(c)
        }
    };
    user.replace("\r\n", "\n").chars().map(keep).collect()
}

/// Decode an archive and compare it with the hashes of the FASTQ it was made from. Gives
/// one line on what was found. An error means a mismatch, or a failure to decode.
pub(crate) fn check_sources(
    archive: &mut std::fs::File,
    opts: fqxv::DecodeOptions,
) -> anyhow::Result<String> {
    use std::io::Seek;
    archive.rewind()?;
    let info = fqxv::peek(&mut *archive)?;
    archive.rewind()?;
    let m = fqxv::read_metadata(&mut *archive, opts.clone())?.unwrap_or_default();
    archive.rewind()?;
    let n = m.sources.len();
    if n == 0 || m.sources.iter().any(|s| s.text.is_none()) {
        return Ok("skipped (the archive records no source checksums)".into());
    }
    if !m.sources.iter().all(|s| restores(&info, s)) {
        return Ok("skipped (the source had text or detail that the archive does not keep)".into());
    }
    let mut found: Vec<Hasher> = (0..n).map(|_| Hasher::new(true)).collect();
    if let [one] = &mut found[..] {
        fqxv::decompress(archive, one, opts)?;
    } else {
        fqxv::decompress_split(archive, &mut found, opts)?;
    }
    for (i, (s, hasher)) in m.sources.iter().zip(found).enumerate() {
        let found = hasher.finish();
        if s.text != Some(found) {
            anyhow::bail!("source {} decodes to XXH3-128 {}", i + 1, found.hex());
        }
    }
    Ok(format!("{n}/{n} match"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exact(text: &str) -> bool {
        let mut found = (1..=text.len().max(1)).map(|step| {
            let mut lines = Lines::default();
            text.as_bytes().chunks(step).for_each(|p| lines.take(p));
            lines.exact()
        });
        let first = found.next().unwrap();
        assert!(found.all(|f| f == first), "{text:?}");
        first
    }

    #[test]
    fn text_an_archive_does_not_keep_is_noticed() {
        assert!(exact(""));
        assert!(exact("@a\nAC\n+\nII\n"));
        assert!(exact("@a\n\n+\n\n@b\nA\n+\n+\n"));
        for text in [
            "@a\nAC\n+a\nII\n",
            "@a\nAC\n+\nII",
            "@a\r\nAC\r\n+\r\nII\r\n",
            "@a\nAC\n+\nII\r\n",
            "@a\nAC\n+\nII\n\n",
        ] {
            assert!(!exact(text), "{text:?}");
        }
    }

    #[test]
    fn a_tap_hashes_what_passes_and_never_waits_for_the_reader() {
        let text = b"@a\nAC\n+\nII\n".repeat(300_000);
        let (mut tap, tally) = Tap::new(&text[..], true).unwrap();
        let mut start = vec![0; 1000];
        tap.read_exact(&mut start).unwrap();
        assert_eq!(tally.get(), None);
        let mut rest = Vec::new();
        tap.read_to_end(&mut rest).unwrap();
        assert!([start, rest].concat() == text);
        let mut whole = Hasher::new(true);
        whole.write_all(&text).unwrap();
        let expected = Some((whole.finish(), true));
        assert_eq!(tally.get(), expected);
        assert_eq!(tally.get(), expected);

        let (mut empty, tally) = Tap::new(&b""[..], true).unwrap();
        assert_eq!(empty.read(&mut [0; 9]).unwrap(), 0);
        let (sum, exact) = tally.get().unwrap();
        assert_eq!(sum.hex(), "99aa06d3014798d86001c324468d497f");
        assert!(exact);

        let (mut empty, tally) = Tap::new(&b""[..], false).unwrap();
        assert_eq!(empty.read(&mut [0; 9]).unwrap(), 0);
        let (sum, _) = tally.get().unwrap();
        assert_eq!(sum.hex(), "d41d8cd98f00b204e9800998ecf8427e");
    }
}
