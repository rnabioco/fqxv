//! Making a gzip file from its text.

use std::io::{self, Write};

use flate2::Crc;
use rayon::prelude::*;

use crate::encoder::Encoder;
use crate::gzip::{TRAILER, size_field};
use crate::recipe::{Layout, Recipe};
use crate::strategy::{PIGZ_PIECE, Program};

/// Text to collect before it is compressed on all threads.
const BATCH: usize = 32 << 20;
/// Members longer than this are compressed as the text comes.
const LONG: u64 = 8 << 20;
/// Text that pigz lets a piece refer to.
const WINDOW: usize = 32 << 10;

/// Takes text and writes the gzip file that a [`Recipe`] describes.
///
/// Members are compressed in parallel, and so are the pieces of a pigz file. A file with
/// one long member of another kind is compressed on one thread, as it was made.
#[derive(Debug)]
pub struct Rebuilder<W> {
    out: W,
    recipe: Recipe,
    plan: Plan,
    /// Text not yet compressed. For pigz, the end of the text before it comes first.
    text: Vec<u8>,
    /// Members in `text` that are complete: where they end, and their headers.
    ready: Vec<(usize, u64)>,
    /// Where the next member starts in `text`, and how far records have been counted.
    next: usize,
    counted: Counted,
    /// Length and header of the next member, once known.
    member: Option<(u64, u64)>,
    long: Option<Long>,
}

/// Records counted for the next member.
#[derive(Debug, Default)]
struct Counted {
    /// Text looked at, from the start of the member, and line ends since the last record.
    text: usize,
    lines: u8,
    records: u64,
    /// End of the last one.
    end: usize,
}

/// A long member being written.
#[derive(Debug)]
struct Long {
    left: u64,
    len: u64,
    crc: Crc,
    /// `None` for pigz.
    encoder: Option<Box<Encoder>>,
    /// Text of the member before `text`'s unread part, for pigz.
    before: usize,
}

/// Goes through the runs and exceptions of a recipe.
#[derive(Debug, Default)]
struct Plan {
    header: (usize, u64),
    run: (usize, u64),
    /// Members handed out, and since the last exception.
    members: u64,
    since: u64,
}

/// What is known of a member before its text.
enum Next {
    Length(u64),
    /// This many records.
    Records(u64),
    /// As many as fit.
    Fit(u64),
    /// There is none.
    End,
}

impl Plan {
    fn header(&mut self, r: &Recipe) -> Option<u64> {
        let (i, used) = &mut self.header;
        while r.header_runs.get(*i)?.1 == *used {
            (*i, *used) = (*i + 1, 0);
        }
        *used += 1;
        Some(r.header_runs[*i].0)
    }

    /// Look at the next member. [`Plan::advance`] moves past it.
    fn peek(&mut self, layout: &Layout) -> Next {
        match layout {
            Layout::Lengths(runs) => {
                while runs.get(self.run.0).is_some_and(|r| r.1 == self.run.1) {
                    self.run = (self.run.0 + 1, 0);
                }
                runs.get(self.run.0)
                    .map_or(Next::End, |r| Next::Length(r.0))
            }
            Layout::Records {
                limit,
                members,
                exceptions,
            } => match exceptions.get(self.run.0) {
                _ if self.members == *members => Next::End,
                Some((gap, records)) if *gap == self.since => Next::Records(*records),
                _ => Next::Fit(*limit),
            },
        }
    }

    fn advance(&mut self, layout: &Layout) {
        self.members += 1;
        match layout {
            Layout::Lengths(_) => self.run.1 += 1,
            Layout::Records { exceptions, .. } => match exceptions.get(self.run.0) {
                Some((gap, _)) if *gap == self.since => {
                    self.run.0 += 1;
                    self.since = 0;
                }
                _ => self.since += 1,
            },
        }
    }
}

fn mismatch() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "the text is not divided as the gzip file was",
    )
}

impl<W: Write> Rebuilder<W> {
    /// Write to `out` as `recipe` says.
    pub fn new(recipe: Recipe, out: W) -> Self {
        Rebuilder {
            out,
            recipe,
            plan: Plan::default(),
            text: Vec::new(),
            ready: Vec::new(),
            next: 0,
            counted: Counted::default(),
            member: None,
            long: None,
        }
    }

    /// Write what is left, and give the writer back. An error if there was more or less
    /// text than the file had.
    pub fn finish(mut self) -> io::Result<W> {
        self.advance(true)?;
        self.compress_ready()?;
        let ended = matches!(self.plan.peek(&self.recipe.layout), Next::End);
        if !ended || self.member.is_some() || self.long.is_some() || !self.text.is_empty() {
            return Err(mismatch());
        }
        self.out.flush()?;
        Ok(self.out)
    }

    /// Learn the length of the next member. `false` if that takes more text, or there is
    /// none.
    fn know_next(&mut self, all: bool) -> io::Result<bool> {
        if self.member.is_some() {
            return Ok(true);
        }
        let len = match self.plan.peek(&self.recipe.layout) {
            Next::End => return Ok(false),
            Next::Length(len) => len,
            Next::Records(n) => match self.count(n, u64::MAX, all) {
                Some(len) => len,
                None => return Ok(false),
            },
            Next::Fit(limit) => match self.count(u64::MAX, limit, all) {
                Some(len) => len,
                None => return Ok(false),
            },
        };
        self.counted = Counted::default();
        self.plan.advance(&self.recipe.layout);
        let header = self.plan.header(&self.recipe).ok_or_else(mismatch)?;
        self.member = Some((len, header));
        Ok(true)
    }

    /// Length of the next `most` records, or fewer if more would exceed `limit` bytes.
    fn count(&mut self, most: u64, limit: u64, all: bool) -> Option<u64> {
        let c = &mut self.counted;
        if most == 0 {
            return Some(0);
        }
        let text = &self.text[self.next..];
        let from = c.text;
        for i in memchr::memchr_iter(b'\n', &text[from..]) {
            c.lines += 1;
            if c.lines < 4 {
                continue;
            }
            c.lines = 0;
            let end = from + i + 1;
            if end as u64 > limit {
                return Some(c.end as u64);
            }
            c.end = end;
            c.records += 1;
            if c.records == most {
                return Some(end as u64);
            }
        }
        c.text = text.len();
        // Without the next record, the end of the text decides.
        (all && most == u64::MAX).then_some(c.end as u64)
    }

    /// Do what can be done with the text there is.
    fn advance(&mut self, all: bool) -> io::Result<()> {
        loop {
            if self.long.is_some() {
                self.compress_long(all)?;
                if self.long.is_some() {
                    return Ok(());
                }
            }
            if !self.know_next(all)? {
                break;
            }
            let Some((len, header)) = self.member else {
                break;
            };
            if len > LONG {
                self.compress_ready()?;
                self.start_long(len, header)?;
                self.member = None;
                continue;
            }
            if ((self.text.len() - self.next) as u64) < len {
                break;
            }
            self.next += len as usize;
            self.ready.push((self.next, header));
            self.member = None;
            if self.next >= BATCH || self.ready.len() >= 1 << 16 {
                self.compress_ready()?;
            }
        }
        Ok(())
    }

    /// Compress the complete members in `text`.
    fn compress_ready(&mut self) -> io::Result<()> {
        let starts = std::iter::once(0).chain(self.ready.iter().map(|r| r.0));
        let members: Vec<_> = starts.zip(&self.ready).collect();
        let (text, recipe) = (&self.text, &self.recipe);
        let done = members.par_iter().map(|&(start, &(end, header))| {
            let text = &text[start..end];
            let mut out = recipe.headers[header as usize].clone();
            let size = size_field(&out);
            out.extend(recipe.strategy.deflate(text));
            let mut crc = Crc::new();
            crc.update(text);
            out.extend(trailer(&crc, text.len() as u64));
            if let Some(at) = size {
                let size = u16::try_from(out.len() - 1).map_err(|_| mismatch())?;
                out[at..at + 2].copy_from_slice(&size.to_le_bytes());
            }
            Ok(out)
        });
        for member in done.collect::<io::Result<Vec<_>>>()? {
            self.out.write_all(&member)?;
        }
        self.ready.clear();
        self.text.drain(..self.next);
        self.next = 0;
        Ok(())
    }

    fn start_long(&mut self, len: u64, header: u64) -> io::Result<()> {
        let header = &self.recipe.headers[header as usize];
        if size_field(header).is_some() {
            return Err(mismatch());
        }
        self.out.write_all(header)?;
        let s = &self.recipe.strategy;
        self.long = Some(Long {
            left: len,
            len,
            crc: Crc::new(),
            encoder: match s.program {
                Program::Stream(blocks) => Some(Box::new(Encoder::new(s.level, blocks))),
                Program::Pigz => None,
            },
            before: 0,
        });
        Ok(())
    }

    /// Go on with the long member, which starts or continues at the start of `text`.
    fn compress_long(&mut self, all: bool) -> io::Result<()> {
        let Some(long) = &mut self.long else {
            return Ok(());
        };
        let strategy = self.recipe.strategy;
        let there = (self.text.len() - long.before) as u64;
        if let Some(encoder) = &mut long.encoder {
            let n = there.min(long.left) as usize;
            let text = &self.text[..n];
            long.crc.update(text);
            encoder.write(text);
            long.left -= n as u64;
            if long.left == 0 {
                encoder.finish(strategy.end);
            }
            self.out.write_all(&encoder.take())?;
            self.text.drain(..n);
        } else {
            let ends = there >= long.left;
            if !ends && there < BATCH as u64 && !all {
                return Ok(());
            }
            // Whole pieces, but for the last.
            let n = match ends {
                true => long.left as usize,
                false => there as usize / PIGZ_PIECE * PIGZ_PIECE,
            };
            let from = long.before;
            let text = &self.text[..from + n];
            long.crc.update(&text[from..]);
            let starts: Vec<usize> = (from..from + n).step_by(PIGZ_PIECE).collect();
            let done = starts.par_iter().map(|&at| {
                let last = ends && at + PIGZ_PIECE >= text.len();
                strategy.pigz_piece(text, at, last)
            });
            for piece in done.collect::<Vec<_>>() {
                self.out.write_all(&piece)?;
            }
            long.left -= n as u64;
            long.before = if long.left == 0 {
                0
            } else {
                WINDOW.min(from + n)
            };
            self.text.drain(..from + n - long.before);
        }
        if long.left == 0 {
            self.out.write_all(&trailer(&long.crc, long.len))?;
            self.long = None;
        }
        Ok(())
    }
}

fn trailer(crc: &Crc, len: u64) -> [u8; TRAILER] {
    let mut out = [0; TRAILER];
    out[..4].copy_from_slice(&crc.sum().to_le_bytes());
    out[4..].copy_from_slice(&(len as u32).to_le_bytes());
    out
}

impl<W: Write> Write for Rebuilder<W> {
    fn write(&mut self, text: &[u8]) -> io::Result<usize> {
        self.text.extend_from_slice(text);
        if self.text.len() > 2 * BATCH + (1 << 20)
            && matches!(self.plan.peek(&self.recipe.layout), Next::End)
            && self.member.is_none()
            && self.long.is_none()
        {
            return Err(mismatch());
        }
        self.advance(false)?;
        Ok(text.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    use proptest::prelude::{ProptestConfig, any, prop, proptest};

    use crate::strategy::tests::{any_strategy, fastq};
    use crate::{BgzfMembers, End, GzipReader, LayoutBuilder, Strategy};

    const PLAIN: &[u8] = &[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3];
    const NAMED: &[u8] = &[0x1f, 0x8b, 8, 8, 1, 2, 3, 4, 0, 3, b'a', 0];
    const BGZF: &[u8] = &[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0,
    ];

    fn member(s: &Strategy, header: &[u8], text: &[u8]) -> Vec<u8> {
        let mut out = header.to_vec();
        out.extend(s.deflate(text));
        let mut crc = Crc::new();
        crc.update(text);
        out.extend(trailer(&crc, text.len() as u64));
        if let Some(at) = size_field(header) {
            let size = (out.len() - 1) as u16;
            out[at..at + 2].copy_from_slice(&size.to_le_bytes());
        }
        out
    }

    /// Read a file as the CLI does, with text and members coming in pieces of `step`.
    fn recipe(gz: &[u8], s: Strategy, step: usize) -> (Vec<u8>, Option<Recipe>) {
        let mut found = Vec::new();
        let mut text = Vec::new();
        GzipReader::new(gz, |m| found.push(m))
            .read_to_end(&mut text)
            .unwrap();
        if size_field(gz).is_some() {
            let mut raw = Vec::new();
            let mut members = BgzfMembers::default();
            gz.chunks(step)
                .for_each(|p| members.read(p, |m| raw.push(m)));
            assert!(members.is_complete());
            assert!(raw == found);
        }
        let mut layout = LayoutBuilder::default();
        let mut found = found.into_iter();
        for piece in text.chunks(step) {
            layout.text(piece);
            found.by_ref().take(2).for_each(|m| layout.member(m));
        }
        found.for_each(|m| layout.member(m));
        (text, layout.finish(s, true))
    }

    fn rebuild(recipe: &Recipe, text: &[u8], step: usize) -> io::Result<Vec<u8>> {
        let mut out = Rebuilder::new(recipe.clone(), Vec::new());
        for piece in text.chunks(step) {
            out.write_all(piece)?;
        }
        out.finish()
    }

    fn check(gz: &[u8], s: Strategy, step: usize) -> Recipe {
        let (text, recipe) = recipe(gz, s, step);
        let recipe = recipe.unwrap();
        assert_eq!(Recipe::from_bytes(&recipe.to_bytes()), Some(recipe.clone()));
        assert!(rebuild(&recipe, &text, step).unwrap() == gz);
        recipe
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(48))]

        #[test]
        fn any_division_comes_back(
            s in any_strategy(),
            headers in prop::collection::vec(prop::sample::select(vec![PLAIN, NAMED]), 1..4),
            lens in prop::collection::vec(0..30_000usize, 1..12),
            step in 1000..200_000usize,
        ) {
            let text = fastq(lens.iter().sum());
            let (mut gz, mut at) = (Vec::new(), 0);
            for (i, len) in lens.iter().enumerate() {
                gz.extend(member(&s, headers[i % headers.len()], &text[at..at + len]));
                at += len;
            }
            check(&gz, s, step);
        }

        #[test]
        fn damaged_recipes_are_errors_or_harmless(
            at in 0..60usize, byte in any::<u8>(), cut in 0..60usize,
        ) {
            let s = Strategy::guess(&member(&zlib(4), PLAIN, b"@a\nA\n+\nI\n")).unwrap().with_tail(&[]);
            let gz = [&b"@a\nA\n+\nI\n"[..], b"@b\n", b"C\n+\nI\n"].map(|t| member(&s, NAMED, t)).concat();
            let (text, recipe) = recipe(&gz, s, 100);
            let mut bytes = recipe.unwrap().to_bytes();
            let n = bytes.len();
            bytes[at % n] = byte;
            if cut < n {
                let _ = Recipe::from_bytes(&bytes[..cut]);
            }
            if let Some(r) = Recipe::from_bytes(&bytes) {
                // Members without text could go on for a long time, so stop.
                struct Short(usize);
                impl Write for Short {
                    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                        self.0 = self.0.checked_sub(b.len()).ok_or(io::ErrorKind::StorageFull)?;
                        Ok(b.len())
                    }
                    fn flush(&mut self) -> io::Result<()> { Ok(()) }
                }
                let mut out = Rebuilder::new(r, Short(1 << 16));
                let _ = out.write_all(&text).and_then(|()| out.finish().map(|_| ()));
            }
        }
    }

    fn zlib(level: u8) -> Strategy {
        Strategy {
            program: Program::Stream(crate::Blocks::Zlib9),
            level,
            end: End::Finish,
        }
    }

    /// Whole records up to a limit, as BCL Convert writes them, with a short member where
    /// a thread's share ended.
    #[test]
    fn members_of_whole_records_take_little_room() {
        let text = fastq(3_000_000);
        let text = &text[..memchr::memrchr(b'@', &text).unwrap()];
        let ends: Vec<usize> = memchr::memchr_iter(b'\n', text)
            .skip(3)
            .step_by(4)
            .map(|i| i + 1)
            .collect();
        let s = zlib(4);
        let (mut gz, mut start, mut n) = (Vec::new(), 0, 0);
        while start < text.len() {
            let limit = start + if n % 20 == 19 { 20_000 } else { 65_494 };
            let end = ends[ends.partition_point(|e| *e <= limit) - 1];
            gz.extend(member(&s, BGZF, &text[start..end]));
            (start, n) = (end, n + 1);
        }
        gz.extend(member(&s, BGZF, b""));
        for step in [10_000, 100_000, 5_000_000] {
            let r = check(&gz, s, step);
            assert!(matches!(r.layout, Layout::Records { .. }));
            assert!(r.to_bytes().len() < 60);
        }
        let guess = Strategy::guess(&gz[..gz.len() / 3]).unwrap();
        assert_eq!(guess.with_tail(&gz[gz.len() - 14..]), s);
    }

    #[test]
    fn long_members_are_written_as_the_text_comes() {
        // The second is more than the text of a batch, and handed over at once.
        for (program, text, step) in [
            (Program::Pigz, fastq(9_000_000), 3_000_000),
            (
                Program::Stream(crate::Blocks::Gzip),
                vec![b'A'; 70 << 20],
                70 << 20,
            ),
        ] {
            let s = Strategy {
                program,
                level: 1,
                end: End::Finish,
            };
            let gz = member(&s, PLAIN, &text);
            let (_, recipe) = recipe(&gz, s, 1 << 20);
            let recipe = recipe.unwrap();
            assert!(rebuild(&recipe, &text, step).unwrap() == gz);
            assert!(rebuild(&recipe, &text[1..], 1 << 20).is_err());
            assert!(rebuild(&recipe, &[&text[..], b"\n"].concat(), 1 << 20).is_err());
        }
    }

    #[test]
    fn the_program_is_found() {
        let text = fastq(80_000);
        for (_, program) in crate::strategy::tests::PROGRAMS {
            for (level, end) in [(1, End::Finish), (6, End::Sync), (9, End::Block)] {
                let s = Strategy {
                    program,
                    level,
                    end,
                };
                let gz = member(&s, PLAIN, &text);
                // Some give the same, such as zlib with memLevel 9 and gzip at level 9.
                let found = Strategy::guess(&gz).unwrap().with_tail(&[]);
                assert!(member(&found, PLAIN, &text) == gz, "{found:?} is not {s:?}");
            }
        }
        // Not something these programs write.
        let mut other = PLAIN.to_vec();
        other.extend([1, 3, 0, 252, 255, b'a', b'a', b'a', 0, 0, 0, 0, 3, 0, 0, 0]);
        assert!(Strategy::guess(&other).is_none());
        assert!(Strategy::guess(b"@a\nA\n+\nI\n").is_none());
    }

    #[test]
    fn a_name_in_the_header_can_be_kept_out() {
        let gz = member(&zlib(6), NAMED, b"abc");
        for (names, kept) in [(true, true), (false, false)] {
            let mut layout = LayoutBuilder::default();
            GzipReader::new(&gz[..], |m| layout.member(m))
                .read_to_end(&mut Vec::new())
                .unwrap();
            assert_eq!(layout.finish(zlib(6), names).is_some(), kept);
        }
    }
}
