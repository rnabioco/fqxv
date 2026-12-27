//! What `compress` records about its input files, and `info` and `verify` do with it.
//!
//! Every byte read from an input passes through a [`Tap`], which hashes it on a thread
//! of its own: MD5 is slower than reading, and than parsing on many cores. A gzipped
//! input has two, one for the file as it is and one for the FASTQ in it.

use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use anyhow::Context;
use fqxv::{Checksum, Info, Metadata, MetadataSource, SourceFile};
use fqxv_deflate::{BgzfMembers, GzipReader, LayoutBuilder, Member, Rebuilder, Recipe, Strategy};
use md5::{Digest, Md5};
use serde::Serialize;
use serde_json::value::RawValue;
use tracing::warn;

/// Bytes handed to a hashing thread at a time, and how many such pieces may wait.
const PIECE: usize = 1 << 20;
const PIECES: usize = 4;

/// Hashes what is written to it.
#[derive(Default)]
pub(crate) struct Hasher {
    md5: Md5,
    bytes: u64,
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

/// Bytes at the start of a gzip file to guess from how it was compressed.
const HEAD: usize = 1 << 20;
/// Bytes at its end that matter for that.
const TAIL: usize = 14;

/// Looks at a gzip file as it is.
#[derive(Default)]
struct Raw {
    head: Vec<u8>,
    tail: Vec<u8>,
    guess: Option<JoinHandle<Option<fqxv_deflate::Guess>>>,
    /// Finds the members of a BGZF file. Those of others are found by decompressing.
    bgzf: Option<(BgzfMembers, Sender<Member>)>,
}

impl Raw {
    fn take(&mut self, piece: &[u8]) {
        if self.guess.is_none() {
            let n = piece.len().min(HEAD - self.head.len());
            self.head.extend_from_slice(&piece[..n]);
            if self.head.len() == HEAD {
                let head = std::mem::take(&mut self.head);
                let guess = std::thread::Builder::new().name("gzip".into());
                self.guess = guess.spawn(move || Strategy::guess(&head)).ok();
            }
        }
        self.tail
            .extend_from_slice(&piece[piece.len().saturating_sub(TAIL)..]);
        self.tail.drain(..self.tail.len().saturating_sub(TAIL));
        if let Some((members, to)) = &mut self.bgzf {
            members.read(piece, |m| {
                let _ = to.send(m);
            });
        }
    }

    /// How the file was compressed, as far as its start tells.
    fn strategy(self) -> Option<Strategy> {
        if self.bgzf.is_some_and(|(members, _)| !members.is_complete()) {
            return None;
        }
        let guess = match self.guess {
            Some(thread) => thread.join().ok()?,
            None => Strategy::guess(&self.head),
        };
        Some(guess?.with_tail(&self.tail))
    }
}

/// What else a [`Tap`]'s thread does with the bytes.
enum Watch {
    /// The FASTQ is not compressed.
    Plain(Lines),
    Gzip(Raw),
    /// The FASTQ in a gzip file, whose members come through the channel.
    Text(Lines, Option<(LayoutBuilder, Receiver<Member>)>),
}

impl Watch {
    fn take(&mut self, piece: &[u8]) {
        match self {
            Watch::Plain(lines) => lines.take(piece),
            Watch::Gzip(raw) => raw.take(piece),
            Watch::Text(lines, layout) => {
                lines.take(piece);
                if let Some((layout, members)) = layout {
                    members.try_iter().for_each(|m| layout.member(m));
                    layout.text(piece);
                }
            }
        }
    }

    fn exact(&self) -> bool {
        match self {
            Watch::Plain(lines) | Watch::Text(lines, _) => lines.exact(),
            Watch::Gzip(_) => false,
        }
    }
}

/// What becomes of the bytes passing through a [`Tap`].
enum Tapped {
    /// The end of the input has not been reached.
    Reading,
    Hashing(JoinHandle<(Hasher, Watch)>),
    /// Checksum, whether fqxv writes the same text, and what has not been asked for.
    Done(Checksum, bool, Option<Box<Watch>>),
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
            && let Ok((hasher, watch)) = thread.join()
        {
            *state = Tapped::Done(hasher.finish(), watch.exact(), Some(Box::new(watch)));
        }
        match *state {
            Tapped::Done(sum, exact, _) => Some((sum, exact)),
            _ => None,
        }
    }

    /// What was seen, for the first who asks after [`Tally::get`].
    fn watch(&self) -> Option<Watch> {
        match &mut *self.0.lock().expect("no panic while held") {
            Tapped::Done(_, _, watch) => watch.take().map(|w| *w),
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
    thread: Option<JoinHandle<(Hasher, Watch)>>,
    tally: Tally,
}

impl<R: Read> Tap<R> {
    fn new(inner: R, mut watch: Watch) -> io::Result<(Self, Tally)> {
        let (to, pieces) = sync_channel::<Vec<u8>>(PIECES);
        // Never full: there are fewer pieces than places.
        let (used, back) = sync_channel(PIECES + 2);
        let thread = std::thread::Builder::new()
            .name("md5".into())
            .spawn(move || {
                let mut hasher = Hasher::default();
                for mut piece in pieces {
                    hasher.take(&piece);
                    watch.take(&piece);
                    piece.clear();
                    let _ = used.try_send(piece);
                }
                (hasher, watch)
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
        self.piece.extend_from_slice(&out[..n]);
        if self.piece.len() >= PIECE {
            self.hand_over();
        }
        Ok(n)
    }
}

type Reader = Box<dyn Read + Send>;

/// How an input is compressed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Packing {
    None,
    Gzip,
    Bgzf,
}

/// One input as it is being read.
struct Input {
    path: PathBuf,
    name: Option<String>,
    file: Tally,
    /// `None` for an input that is not compressed: it would be the same as `file`.
    text: Option<Tally>,
    /// Members of a gzip file, until its text is read.
    members: Option<Receiver<Member>>,
    /// What to record, once it has been worked out.
    source: Option<SourceFile>,
}

/// What a [`Recorder`] is to do.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Wanted {
    /// Record file names too.
    pub(crate) names: bool,
    /// Find out how gzip files were compressed.
    pub(crate) recipes: bool,
    /// Make sure of it.
    pub(crate) proof: bool,
}

/// Gathers what to record about the inputs while they are read.
#[derive(Clone)]
pub(crate) struct Recorder {
    wanted: Wanted,
    inputs: Arc<Mutex<Vec<Input>>>,
}

impl Recorder {
    pub(crate) fn new(wanted: Wanted) -> Self {
        Recorder {
            wanted,
            inputs: Arc::default(),
        }
    }

    /// Start on the next input, whose bytes `raw` reads. The members of a gzip file that
    /// is not BGZF are to be sent to the channel.
    pub(crate) fn file(
        &self,
        path: &Path,
        raw: Reader,
        packing: Packing,
    ) -> io::Result<(Reader, Option<Sender<Member>>)> {
        // A pipe such as `/dev/fd/63` has no name worth keeping.
        let is_file = std::fs::metadata(path).is_ok_and(|m| m.is_file());
        let name = path.file_name().filter(|_| self.wanted.names && is_file);
        let (mut to, mut members) = (None, None);
        if packing != Packing::None && self.wanted.recipes {
            let (a, b) = channel();
            (to, members) = (Some(a), Some(b));
        }
        let watch = match packing {
            Packing::None => Watch::Plain(Lines::default()),
            Packing::Gzip => Watch::Gzip(Raw::default()),
            Packing::Bgzf => Watch::Gzip(Raw {
                bgzf: to.take().map(|to| (BgzfMembers::default(), to)),
                ..Raw::default()
            }),
        };
        let (tap, tally) = Tap::new(raw, watch)?;
        self.inputs
            .lock()
            .expect("no panic while held")
            .push(Input {
                path: path.to_path_buf(),
                name: name.map(|n| n.to_string_lossy().into_owned()),
                file: tally,
                text: None,
                members,
                source: None,
            });
        Ok((Box::new(tap), to))
    }

    /// The FASTQ in the input that was started last, which is compressed.
    pub(crate) fn text(&self, text: Reader) -> io::Result<Reader> {
        let mut inputs = self.inputs.lock().expect("no panic while held");
        let Some(input) = inputs.last_mut() else {
            return Ok(text);
        };
        let layout = input.members.take().map(|m| (LayoutBuilder::default(), m));
        let (tap, tally) = Tap::new(text, Watch::Text(Lines::default(), layout))?;
        input.text = Some(tally);
        Ok(Box::new(tap))
    }

    fn sources(&self) -> Vec<SourceFile> {
        let mut inputs = self.inputs.lock().expect("no panic while held");
        // Side by side, because a proof takes as long as compressing did.
        std::thread::scope(|scope| {
            let work = inputs.iter_mut().map(|input| {
                scope.spawn(|| {
                    if input.source.is_none() {
                        input.source = Some(input.look(self.wanted));
                    }
                    input.source.clone()
                })
            });
            let work: Vec<_> = work.collect();
            let done = work.into_iter().map(|w| w.join().ok().flatten());
            done.map(Option::unwrap_or_default).collect()
        })
    }

    /// The gzipped inputs that it is not certain can be rebuilt, once they are recorded.
    pub(crate) fn unproven(&self) -> Vec<PathBuf> {
        let inputs = self.inputs.lock().expect("no panic while held");
        let unproven = inputs.iter().filter(|input| {
            let recipe = input.source.as_ref().and_then(recipe);
            input.text.is_some() && recipe.is_none_or(|r| !r.proven)
        });
        unproven.map(|input| input.path.clone()).collect()
    }
}

/// How to rebuild a source file, if that is recorded and this release knows how.
pub(crate) fn recipe(source: &SourceFile) -> Option<Recipe> {
    Recipe::from_bytes(source.recipe.as_deref()?)
}

impl Input {
    fn look(&self, wanted: Wanted) -> SourceFile {
        let file = self.file.get();
        let text = match &self.text {
            Some(t) => t.get(),
            None => file,
        };
        if file.is_none() || text.is_none() {
            warn!("an input was not read to its end, so its checksum is not recorded");
        }
        let mut source = SourceFile {
            name: self.name.clone(),
            file: file.map(|f| f.0),
            text: text.map(|t| t.0),
            exact: text.is_some_and(|t| t.1),
            recipe: None,
        };
        // Without the exact text there is nothing to rebuild it from.
        let recipe = self.recipe(wanted.names).filter(|_| source.exact);
        if wanted.proof && self.text.is_some() && recipe.is_none() {
            let why = match source.exact {
                true => "it is not known how it was compressed",
                false => "it has text that archives do not keep",
            };
            warn!("{} cannot be rebuilt: {why}", self.path.display());
        }
        if let Some(mut recipe) = recipe {
            let proof = wanted.proof.then(|| prove(&recipe, &self.path, &source));
            match proof {
                Some(Err(e)) => {
                    let path = self.path.display();
                    warn!("{path} cannot be rebuilt: {e:#}");
                }
                proof => {
                    recipe.proven = proof.is_some();
                    source.recipe = Some(recipe.to_bytes());
                }
            }
        }
        source
    }

    fn recipe(&self, names: bool) -> Option<Recipe> {
        let raw = self.file.watch()?;
        let text = self.text.as_ref()?.watch()?;
        let (Watch::Gzip(raw), Watch::Text(_, Some((mut layout, members)))) = (raw, text) else {
            return None;
        };
        let strategy = raw.strategy()?;
        // Both threads have ended, so all members have been sent.
        members.try_iter().for_each(|m| layout.member(m));
        layout.finish(strategy, names)
    }
}

/// Compares what is written with what a reader gives.
struct Same<R> {
    with: R,
    buf: Vec<u8>,
}

impl<R: Read> Write for Same<R> {
    fn write(&mut self, out: &[u8]) -> io::Result<usize> {
        self.buf.resize(out.len(), 0);
        self.with.read_exact(&mut self.buf)?;
        if self.buf != out {
            return Err(io::Error::other("other bytes come out"));
        }
        Ok(out.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Make sure that `recipe` gives the file at `path`, which `source` describes.
fn prove(recipe: &Recipe, path: &Path, source: &SourceFile) -> anyhow::Result<()> {
    let open = || std::fs::File::open(path).map(|f| io::BufReader::with_capacity(PIECE, f));
    let same = Same {
        with: open()?,
        buf: Vec::new(),
    };
    let mut out = Rebuilder::new(recipe.clone(), Both(same, Hasher::default()));
    let mut text = GzipReader::new(open()?, |_| {});
    copy(&mut text, &mut out)?;
    let Both(_, hasher) = out.finish()?;
    if Some(hasher.finish()) != source.file {
        anyhow::bail!("the file changed while it was read");
    }
    Ok(())
}

/// [`io::copy`] in larger pieces.
fn copy(from: &mut impl Read, to: &mut impl Write) -> io::Result<()> {
    let mut buf = vec![0; PIECE];
    loop {
        let n = from.read(&mut buf)?;
        if n == 0 {
            return Ok(());
        }
        to.write_all(&buf[..n])?;
    }
}

/// Writes everything twice.
pub(crate) struct Both<A, B>(pub(crate) A, pub(crate) B);

impl<A: Write, B: Write> Write for Both<A, B> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.write_all(buf)?;
        self.1.write_all(buf)?;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()?;
        self.1.flush()
    }
}

/// Room for the user's JSON and the recipes, below the library's limit.
const ROOM: usize = 15 << 20;

/// What to give the library as [`fqxv::Params::metadata`].
pub(crate) fn metadata_source(
    recorder: Option<Recorder>,
    user: Option<String>,
) -> Option<MetadataSource> {
    if recorder.is_none() && user.is_none() {
        return None;
    }
    Some(MetadataSource::new(move || {
        let mut sources = recorder.as_ref().map(Recorder::sources).unwrap_or_default();
        let mut room = ROOM - user.as_ref().map_or(0, String::len).min(ROOM);
        for s in &mut sources {
            let size = s.recipe.as_ref().map_or(0, Vec::len);
            if size > room {
                warn!("too many blocks to record how a gzip file was compressed");
                s.recipe = None;
            } else {
                room -= size;
            }
        }
        Metadata {
            sources,
            user: user.clone(),
        }
    }))
}

/// Read `--metadata`'s file, which has to be JSON. The text is kept as it is.
pub(crate) fn read_user_metadata(path: &Path) -> anyhow::Result<String> {
    let shown = path.display();
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {shown}"))?;
    // Some editors put a byte order mark first, which is not JSON.
    let text = text.trim_start_matches('\u{feff}').trim();
    if text.len() > ROOM {
        anyhow::bail!("--metadata: {shown} is larger than 15 MiB");
    }
    serde_json::from_str::<&RawValue>(text)
        .with_context(|| format!("--metadata: {shown} is not valid JSON"))?;
    Ok(text.to_string())
}

/// Whether decompressing gives back `source.text` byte for byte.
pub(crate) fn restores(info: &Info, source: &SourceFile) -> bool {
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
    /// How the file was compressed, if it was and that is known.
    #[serde(skip_serializing_if = "Option::is_none")]
    gzip: Option<GzipJson>,
}

#[derive(Debug, Serialize)]
struct GzipJson {
    /// Such as `zlib level 6`.
    strategy: String,
    /// Whether it was made sure that this gives the file back. If not, it was seen to
    /// give the start of the file.
    proven: bool,
}

pub(crate) fn sources_json(info: &Info, m: &Metadata) -> Vec<SourceJson> {
    let json = |s: &SourceFile| SourceJson {
        name: s.name.clone(),
        bytes: s.file.map(|c| c.bytes),
        md5: s.file.map(|c| c.md5_hex()),
        fastq_bytes: s.text.map(|c| c.bytes),
        fastq_md5: s.text.map(|c| c.md5_hex()),
        fastq_restored: restores(info, s),
        gzip: recipe(s).filter(|_| restores(info, s)).map(|r| GzipJson {
            strategy: r.strategy.to_string(),
            proven: r.proven,
        }),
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
        if s.text != s.file && restores(info, s) {
            let how = match recipe(s) {
                Some(r) if r.proven => {
                    format!("{}, proven to give the exact .gz", r.strategy)
                }
                Some(r) => format!("{}, unproven (a guess from its start)", r.strategy),
                None => "unknown, so the exact .gz cannot be restored".to_string(),
            };
            rows.push([key("source gzip"), how]);
        }
        if s.text.is_some() && !restores(info, s) {
            let why = "decompressing gives other bytes than the source had";
            rows.push([key("fastq md5 note"), why.to_string()]);
        }
    }
    rows
}

pub(crate) fn printable(c: char) -> char {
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
        let (mut tap, tally) = Tap::new(&text[..], Watch::Plain(Lines::default())).unwrap();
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

        let (mut empty, tally) = Tap::new(&b""[..], Watch::Plain(Lines::default())).unwrap();
        assert_eq!(empty.read(&mut [0; 9]).unwrap(), 0);
        let (sum, exact) = tally.get().unwrap();
        assert_eq!(sum.md5_hex(), "d41d8cd98f00b204e9800998ecf8427e");
        assert!(exact);
    }
}
