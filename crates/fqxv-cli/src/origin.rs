//! What `compress` records about its input files, and `info` and `verify` do with it.
//!
//! Every byte read from an input passes through a [`Tap`], which hashes it on a thread
//! of its own: MD5 is slower than reading, and than parsing on many cores. A gzipped
//! input has two, one for the file as it is and one for the FASTQ in it.
//!
//! MD5 cannot be split, and at some 500 MB/s it is also slower than the pool takes in
//! text. So compression does not wait for it: what the hashing thread has no room for it
//! reads again from the file ([`Again`]), and it catches up while compression is busy
//! with other things. Only a pipe, which cannot be read again, has to wait.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::mpsc::{Receiver, Sender, channel};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use anyhow::Context;
use fqxv::{Checksum, Info, Metadata, MetadataSource, SourceFile};
use md5::{Digest, Md5};
use noodles_bgzf::io::{MultithreadedReader, Seek as _};
use serde::Serialize;
use serde_json::value::RawValue;
use tracing::warn;
use xxhash_rust::xxh3::xxh3_64;

/// Bytes handed to a hashing thread at a time, and how many such pieces may wait.
const PIECE: usize = 1 << 20;
const PIECES: usize = 4;

/// Hashes FASTQ and tells whether it is written the way fqxv writes it.
#[derive(Default)]
pub(crate) struct Hasher {
    md5: Md5,
    bytes: u64,
    lines: Lines,
}

impl Hasher {
    fn take(&mut self, piece: &[u8]) {
        self.md5.update(piece);
        self.bytes += piece.len() as u64;
    }

    /// Size and MD5 of everything written.
    pub(crate) fn finish(self) -> Checksum {
        Checksum {
            bytes: self.bytes,
            md5: self.md5.finalize().into(),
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

/// An input opened a second time, for the hashing thread to read what it was too slow to
/// be handed.
enum Again {
    Plain(File),
    /// The text of a BGZF file.
    Bgzf(Box<MultithreadedReader<File>>),
}

impl Again {
    /// Most inflate workers. Two are faster than MD5.
    const WORKERS: usize = 2;

    /// `None` if `path` is not a file that can be read twice.
    fn open(path: &Path, bgzf: bool) -> Option<Self> {
        // Where opening `/dev/stdin` or `/dev/fd/3` duplicates the descriptor, the two
        // would share their position in the file.
        if !is_file(path) || path.starts_with("/dev") {
            return None;
        }
        let file = File::open(path).ok()?;
        Some(if bgzf {
            let workers = rayon::current_num_threads().clamp(1, Self::WORKERS);
            let workers = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);
            Again::Bgzf(Box::new(MultithreadedReader::with_worker_count(
                workers, file,
            )))
        } else {
            Again::Plain(file)
        })
    }

    /// Read what `gap` left out into `piece`. Fails if the file has changed since.
    fn read(&mut self, gap: &Gap, piece: &mut Vec<u8>) -> io::Result<()> {
        piece.resize(gap.len, 0);
        match self {
            Again::Plain(file) => {
                file.seek(SeekFrom::Start(gap.at))?;
                file.read_exact(piece)?;
            }
            Again::Bgzf(text) => {
                // Seeking throws away what has been inflated ahead.
                if u64::from(text.virtual_position()) != gap.at {
                    text.seek_to_virtual_position(gap.at.into())?;
                }
                text.read_exact(piece)?;
            }
        }
        if xxh3_64(piece) != gap.hash {
            return Err(io::Error::other("the file has changed"));
        }
        Ok(())
    }
}

/// Whether `path` names a file, and not standard input or a pipe such as `/dev/fd/63`.
fn is_file(path: &Path) -> bool {
    path.as_os_str() != "-" && std::fs::metadata(path).is_ok_and(|m| m.is_file())
}

/// A piece that the hashing thread has to read for itself.
struct Gap {
    /// Where it starts: an offset, or a virtual position in BGZF.
    at: u64,
    len: usize,
    /// To tell that the same bytes are read again.
    hash: u64,
}

/// What a hashing thread is given, in order.
enum Piece {
    Bytes(Vec<u8>),
    Gap(Gap),
}

/// The work of a hashing thread. `None` if a gap could not be filled.
fn hash_pieces(
    pieces: Receiver<Piece>,
    used: &Sender<Vec<u8>>,
    text: bool,
    mut again: Option<Again>,
) -> Option<Hasher> {
    let mut hasher = Hasher::default();
    let mut filled = Vec::new();
    let mut take = |piece: &[u8]| {
        hasher.take(piece);
        if text {
            hasher.lines.take(piece);
        }
    };
    for piece in pieces {
        match piece {
            Piece::Bytes(mut piece) => {
                take(&piece);
                piece.clear();
                // It fails only once the input has ended.
                let _ = used.send(piece);
            }
            Piece::Gap(gap) => {
                again.as_mut()?.read(&gap, &mut filled).ok()?;
                take(&filled);
            }
        }
    }
    Some(hasher)
}

/// What becomes of the bytes passing through a [`Tap`].
enum Tapped {
    /// The end of the input has not been reached.
    Reading,
    Hashing(JoinHandle<Option<Hasher>>),
    Done(Checksum, bool),
    /// The hashing thread was lost, or could not read again what it had to.
    Failed,
}

/// The result of a [`Tap`], for when it has passed on its last byte.
#[derive(Clone)]
struct Tally(Arc<Mutex<Tapped>>);

impl Tally {
    /// Checksum, and whether fqxv writes the same text. `None` if the input was not read
    /// to its end, or changed meanwhile. Waits for the hashing thread, but never for the reader.
    fn get(&self) -> Option<(Checksum, bool)> {
        let mut state = self.0.lock().expect("no panic while held");
        if matches!(*state, Tapped::Hashing(_))
            && let Tapped::Hashing(thread) = std::mem::replace(&mut *state, Tapped::Failed)
            && let Ok(Some(hasher)) = thread.join()
        {
            let exact = hasher.lines.exact();
            *state = Tapped::Done(hasher.finish(), exact);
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
    /// Where `piece` starts, as [`Gap::at`] has it, and what gives that for the next
    /// byte of `inner`, of which so many have been read.
    at: u64,
    place: fn(&R, u64) -> u64,
    read: u64,
    /// Whether the hashing thread can read a [`Gap`].
    gaps: bool,
    /// Pieces to hash, and used ones to fill again. `None` once the input has ended.
    to: Option<Sender<Piece>>,
    back: Receiver<Vec<u8>>,
    /// Pieces handed over that have not come back.
    waiting: usize,
    thread: Option<JoinHandle<Option<Hasher>>>,
    tally: Tally,
}

impl<R: Read> Tap<R> {
    /// `text` says to look at the lines as well.
    fn new(
        inner: R,
        text: bool,
        again: Option<Again>,
        place: fn(&R, u64) -> u64,
    ) -> io::Result<(Self, Tally)> {
        let (to, pieces) = channel();
        let (used, back) = channel();
        let gaps = again.is_some();
        let thread = std::thread::Builder::new()
            .name("md5".into())
            .spawn(move || hash_pieces(pieces, &used, text, again))?;
        let tally = Tally(Arc::new(Mutex::new(Tapped::Reading)));
        let tap = Tap {
            inner,
            piece: Vec::with_capacity(PIECE),
            at: 0,
            place,
            read: 0,
            gaps,
            to: Some(to),
            back,
            waiting: 0,
            thread: Some(thread),
            tally: tally.clone(),
        };
        Ok((tap, tally))
    }

    fn hand_over(&mut self) {
        let Some(to) = self.to.as_ref().filter(|_| !self.piece.is_empty()) else {
            return;
        };
        let mut next = self.back.try_recv().ok();
        if next.is_none() && self.waiting == PIECES {
            if self.gaps {
                let gap = Gap {
                    at: self.at,
                    len: self.piece.len(),
                    hash: xxh3_64(&self.piece),
                };
                let _ = to.send(Piece::Gap(gap));
                self.piece.clear();
                return;
            }
            next = self.back.recv().ok();
        }
        self.waiting += usize::from(next.is_none());
        let next = next.unwrap_or_else(|| Vec::with_capacity(PIECE));
        // It fails only if the thread has stopped, which `Tally::get` reports.
        let _ = to.send(Piece::Bytes(std::mem::replace(&mut self.piece, next)));
    }
}

impl<R: Read> Read for Tap<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.piece.is_empty() {
            self.at = (self.place)(&self.inner, self.read);
        }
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
        self.read += n as u64;
        self.piece.extend_from_slice(&out[..n]);
        if self.piece.len() >= PIECE {
            self.hand_over();
        }
        Ok(n)
    }
}

/// One input as it is being read.
struct Input {
    name: Option<String>,
    file: Option<Tally>,
    /// `None` for an input that is not compressed: it would be the same as `file`.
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
        // A pipe has no name worth keeping.
        let name = path.file_name().filter(|_| self.names && is_file(path));
        let (tap, tally) = Tap::new(raw, !compressed, Again::open(path, false), |_, read| read)?;
        self.inputs
            .lock()
            .expect("no panic while held")
            .push(Input {
                name: name.map(|n| n.to_string_lossy().into_owned()),
                file: Some(tally),
                text: None,
            });
        Ok(Box::new(tap))
    }

    /// The FASTQ in the input that was started last, which is compressed.
    pub(crate) fn text(&self, text: Box<dyn Read + Send>) -> io::Result<Box<dyn Read + Send>> {
        // Inflating one stream is slower than MD5, so there is nothing to catch up with.
        self.tap_text(text, None, |_, read| read)
    }

    /// [`Recorder::text`] for the BGZF file at `path`, which several threads inflate.
    pub(crate) fn bgzf_text<R: Read + Send + 'static>(
        &self,
        path: &Path,
        text: MultithreadedReader<R>,
    ) -> io::Result<Box<dyn Read + Send>> {
        self.tap_text(text, Again::open(path, true), |text, _| {
            text.virtual_position().into()
        })
    }

    fn tap_text<R: Read + Send + 'static>(
        &self,
        text: R,
        again: Option<Again>,
        place: fn(&R, u64) -> u64,
    ) -> io::Result<Box<dyn Read + Send>> {
        let (tap, tally) = Tap::new(text, true, again, place)?;
        if let Some(input) = self.inputs.lock().expect("no panic while held").last_mut() {
            input.text = Some(tally);
        }
        Ok(Box::new(tap))
    }

    fn sources(&self) -> Vec<SourceFile> {
        let inputs = self.inputs.lock().expect("no panic while held");
        let source = |input: &Input| {
            let file = input.file.as_ref().and_then(Tally::get);
            let text = match &input.text {
                Some(t) => t.get(),
                None => file,
            };
            if file.is_none() || text.is_none() {
                warn!(
                    "an input was not read to its end, or changed while it was read, so its \
                     checksum is not recorded"
                );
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
    /// The file as it was given.
    #[serde(skip_serializing_if = "Option::is_none")]
    bytes: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    md5: Option<String>,
    /// The FASTQ in it.
    #[serde(skip_serializing_if = "Option::is_none")]
    fastq_bytes: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    fastq_md5: Option<String>,
    /// Whether decompressing gives FASTQ with that MD5.
    fastq_restored: bool,
}

pub(crate) fn sources_json(info: &Info, m: &Metadata) -> Vec<SourceJson> {
    let json = |s: &SourceFile| SourceJson {
        name: s.name.clone(),
        bytes: s.file.map(|c| c.bytes),
        md5: s.file.map(|c| c.md5_hex()),
        fastq_bytes: s.text.map(|c| c.bytes),
        fastq_md5: s.text.map(|c| c.md5_hex()),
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
            rows.push([key("source md5"), c.md5_hex()]);
        }
        if let Some(c) = s.text.filter(|t| Some(*t) != s.file) {
            rows.push([key("fastq md5"), c.md5_hex()]);
        }
        if s.text.is_some() && !restores(info, s) {
            let why = "decompressing gives other bytes than the source had";
            rows.push([key("fastq md5 note"), why.to_string()]);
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

/// Decode an archive and compare it with the MD5s of the FASTQ it was made from. Gives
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
    let mut found: Vec<Hasher> = (0..n).map(|_| Hasher::default()).collect();
    if let [one] = &mut found[..] {
        fqxv::decompress(archive, one, opts)?;
    } else {
        fqxv::decompress_split(archive, &mut found, opts)?;
    }
    for (i, (s, hasher)) in m.sources.iter().zip(found).enumerate() {
        let found = hasher.finish();
        if s.text != Some(found) {
            anyhow::bail!("source {} decodes to MD5 {}", i + 1, found.md5_hex());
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
        let (mut tap, tally) = Tap::new(&text[..], true, None, |_, n| n).unwrap();
        let mut start = vec![0; 1000];
        tap.read_exact(&mut start).unwrap();
        assert_eq!(tally.get(), None);
        let mut rest = Vec::new();
        tap.read_to_end(&mut rest).unwrap();
        assert!([start, rest].concat() == text);
        let mut whole = Hasher::default();
        whole.write_all(&text).unwrap();
        let expected = Some((whole.finish(), true));
        assert_eq!(tally.get(), expected);
        assert_eq!(tally.get(), expected);

        let (mut empty, tally) = Tap::new(&b""[..], true, None, |_, n| n).unwrap();
        assert_eq!(empty.read(&mut [0; 9]).unwrap(), 0);
        let (sum, exact) = tally.get().unwrap();
        assert_eq!(sum.md5_hex(), "d41d8cd98f00b204e9800998ecf8427e");
        assert!(exact);
    }

    /// Hash `inner`, the text of the file at `path`, with `waiting` pieces on their way
    /// from the start.
    fn tapped<R: Read>(
        inner: R,
        path: &Path,
        bgzf: bool,
        place: fn(&R, u64) -> u64,
        waiting: usize,
    ) -> Option<(Checksum, bool)> {
        let again = Again::open(path, bgzf);
        assert!(again.is_some());
        let (mut tap, tally) = Tap::new(inner, true, again, place).unwrap();
        tap.waiting = waiting;
        io::copy(&mut tap, &mut io::sink()).unwrap();
        tally.get()
    }

    #[test]
    fn what_was_not_handed_over_is_read_again() {
        let dir = std::env::temp_dir().join(format!("fqxv-origin-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut text = Vec::new();
        for i in 0..400_000 {
            writeln!(text, "@r{i}\nACGTACGTAC\n+\nIIIIIIIIII").unwrap();
        }
        let mut whole = Hasher::default();
        whole.write_all(&text).unwrap();
        let expected = Some((whole.finish(), true));

        let plain = dir.join("x.fastq");
        std::fs::write(&plain, &text).unwrap();
        let bgzf = dir.join("x.fastq.gz");
        let mut writer = noodles_bgzf::io::Writer::new(File::create(&bgzf).unwrap());
        // An empty block in the middle, too.
        let (one, two) = text.split_at(5_000_000);
        writer.write_all(one).unwrap();
        writer.flush().unwrap();
        let mut file = writer.finish().unwrap();
        file.flush().unwrap();
        let mut writer = noodles_bgzf::io::Writer::new(file);
        writer.write_all(two).unwrap();
        writer.finish().unwrap();
        let inflate = || MultithreadedReader::new(File::open(&bgzf).unwrap());

        // With all places taken every piece is a gap. With some, those at the start are
        // not, and with none it is as the threads have it.
        for waiting in [PIECES, PIECES - 1, 0] {
            let found = tapped(&text[..], &plain, false, |_, n| n, waiting);
            assert_eq!(found, expected, "{waiting}");
            let place = |text: &MultithreadedReader<File>, _| text.virtual_position().into();
            let found = tapped(inflate(), &bgzf, true, place, waiting);
            assert_eq!(found, expected, "{waiting}");
        }

        // A file that is no longer what was read has no checksum.
        let mut other = text.clone();
        other[3_000_000] ^= 1;
        assert_eq!(tapped(&other[..], &plain, false, |_, n| n, PIECES), None);
        std::fs::write(&plain, &text[..2_000_000]).unwrap();
        assert_eq!(tapped(&text[..], &plain, false, |_, n| n, PIECES), None);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
