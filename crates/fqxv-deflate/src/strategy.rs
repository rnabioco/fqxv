//! Which program compressed a file, and at which level.

use flate2::{Decompress, FlushDecompress, Status};

use crate::encoder::{Blocks, Encoder, End};
use crate::gzip::{TRAILER, header_len};

/// Text that pigz compresses at a time.
pub(crate) const PIGZ_PIECE: usize = 128 << 10;
/// Text of a member that is enough to decide on a strategy.
const ENOUGH: usize = 8 << 20;
/// Members to compare.
const MEMBERS: usize = 12;

/// The programs whose output can be reproduced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Program {
    /// Anything that uses zlib, or gzip.
    Stream(Blocks),
    /// pigz, whose threads compress 128 KiB each.
    Pigz,
}

/// How a gzip file was compressed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Strategy {
    /// By which program.
    pub program: Program,
    /// 1 to 9.
    pub level: u8,
    /// How each member ends.
    pub end: End,
}

impl std::fmt::Display for Strategy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = match self.program {
            Program::Stream(Blocks::Gzip) => "gzip",
            Program::Stream(_) => "zlib",
            Program::Pigz => "pigz",
        };
        write!(f, "{name} level {}", self.level)?;
        if self.program == Program::Stream(Blocks::Zlib9) {
            f.write_str(" (memLevel 9)")?;
        }
        Ok(())
    }
}

impl Strategy {
    /// Compress a whole member.
    pub(crate) fn deflate(&self, text: &[u8]) -> Vec<u8> {
        match self.program {
            Program::Stream(blocks) => {
                let mut e = Encoder::new(self.level, blocks);
                e.write(text);
                e.finish(self.end);
                e.take()
            }
            Program::Pigz => {
                let n = text.len().div_ceil(PIGZ_PIECE).max(1);
                let piece = |i: usize| self.pigz_piece(text, i * PIGZ_PIECE, i + 1 == n);
                (0..n).flat_map(piece).collect()
            }
        }
    }

    /// Compress the piece of `text` that starts at `from`, after what comes before it.
    pub(crate) fn pigz_piece(&self, text: &[u8], from: usize, last: bool) -> Vec<u8> {
        let mut e = Encoder::new(self.level, Blocks::Zlib8);
        e.set_dictionary(&text[..from]);
        e.write(&text[from..text.len().min(from + PIGZ_PIECE)]);
        match last {
            true => e.finish(self.end),
            false => e.finish_piece(),
        }
        e.take()
    }

    /// Whether this gives `raw` for `text`, which may both have been cut off.
    fn gives(&self, m: &Sample) -> bool {
        let same = |out: &[u8], at: usize| {
            let n = out.len().min(m.raw.len().saturating_sub(at));
            out[..n] == m.raw[at..at + n] && (n == out.len() || !m.complete)
        };
        let mut at = 0;
        match self.program {
            Program::Stream(blocks) => {
                let mut e = Encoder::new(self.level, blocks);
                for piece in m.text.chunks(PIGZ_PIECE) {
                    e.write(piece);
                    let out = e.take();
                    if !same(&out, at) {
                        return false;
                    }
                    at += out.len();
                }
                if m.complete {
                    e.finish(self.end);
                    let out = e.take();
                    return same(&out, at) && at + out.len() == m.raw.len();
                }
            }
            Program::Pigz => {
                let n = m.text.len().div_ceil(PIGZ_PIECE).max(1);
                // The last piece of a cut text has no end to compare.
                for i in 0..if m.complete { n } else { n - 1 } {
                    let out = self.pigz_piece(&m.text, i * PIGZ_PIECE, i + 1 == n);
                    if !same(&out, at) {
                        return false;
                    }
                    at += out.len();
                }
                if m.complete {
                    return at == m.raw.len();
                }
            }
        }
        at > 0
    }

    /// Find the strategy that gives `head`, the first bytes of a gzip file. A megabyte is
    /// a good length. Whether the rest of the file was compressed the same way remains to
    /// be seen.
    #[must_use]
    pub fn guess(head: &[u8]) -> Option<Guess> {
        let samples = samples(head);
        let first = samples.first()?;
        // Common ones first. Where two levels give the same, it does not matter which.
        const LEVELS: [u8; 9] = [6, 4, 1, 9, 5, 2, 3, 7, 8];
        const PROGRAMS: [Program; 4] = [
            Program::Stream(Blocks::Gzip),
            Program::Stream(Blocks::Zlib8),
            Program::Stream(Blocks::Zlib9),
            Program::Pigz,
        ];
        let ends = match first.complete {
            true => &[End::Finish, End::Sync, End::Block][..],
            false => &[End::Finish],
        };
        for level in LEVELS {
            for program in PROGRAMS {
                for &end in ends {
                    let s = Strategy {
                        program,
                        level,
                        end,
                    };
                    if samples.iter().all(|m| s.gives(m)) {
                        return Some(Guess {
                            strategy: s,
                            saw_end: first.complete,
                        });
                    }
                }
            }
        }
        None
    }
}

/// What the start of a file tells of its [`Strategy`].
#[derive(Debug, Clone, Copy)]
pub struct Guess {
    strategy: Strategy,
    /// Whether that includes how a member ends.
    saw_end: bool,
}

impl Guess {
    /// Complete the guess with the last bytes of the file, 14 or more.
    #[must_use]
    pub fn with_tail(self, tail: &[u8]) -> Strategy {
        let mut strategy = self.strategy;
        let deflate = tail.len().checked_sub(TRAILER).map(|n| &tail[..n]);
        // An empty stored block, and an empty last one.
        let synced = deflate.is_some_and(|d| d.ends_with(&[0, 0, 0xff, 0xff, 3, 0]));
        if !self.saw_end && synced {
            strategy.end = End::Sync;
        }
        strategy
    }
}

/// A member to compare with, or the start of one.
struct Sample {
    raw: Vec<u8>,
    text: Vec<u8>,
    complete: bool,
}

/// The first members in `head` that are not empty.
fn samples(head: &[u8]) -> Vec<Sample> {
    let mut out: Vec<Sample> = Vec::new();
    let mut at = 0;
    let mut total = 0;
    while out.len() < MEMBERS && total < ENOUGH {
        let Some(n) = header_len(&head[at..]) else {
            break;
        };
        at += n;
        let mut inflate = Decompress::new(false);
        let mut text = Vec::new();
        let complete = loop {
            text.reserve(1 << 20);
            let raw = &head[at + inflate.total_in() as usize..];
            let before = (inflate.total_in(), text.len());
            match inflate.decompress_vec(raw, &mut text, FlushDecompress::None) {
                Ok(Status::StreamEnd) => break true,
                Ok(_) if before != (inflate.total_in(), text.len()) && text.len() < ENOUGH => {}
                Ok(_) => break false,
                Err(_) => return out,
            }
        };
        let end = at + inflate.total_in() as usize;
        // A second member that is cut off adds nothing.
        if !text.is_empty() && (complete || out.is_empty()) {
            total += text.len();
            // Without the last block, the text goes further than what was compared.
            let raw = if complete { end } else { head.len() };
            out.push(Sample {
                raw: head[at..raw].to_vec(),
                text,
                complete,
            });
        }
        if !complete || end + TRAILER > head.len() {
            break;
        }
        at = end + TRAILER;
    }
    out
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use std::io::Read;

    use proptest::prelude::{ProptestConfig, prop, prop_assert, proptest};
    use proptest::strategy::Strategy as Generate;

    /// The generator of `tests/programs.py`, as are the texts below.
    struct Random(u64);

    impl Random {
        fn below(&mut self, n: usize) -> usize {
            let x = self.0.wrapping_mul(6364136223846793005);
            self.0 = x.wrapping_add(1442695040888963407);
            (self.0 >> 33) as usize % n
        }
    }

    pub(crate) fn fastq(size: usize) -> Vec<u8> {
        let (mut r, mut out) = (Random(1), Vec::new());
        while out.len() < size {
            let name = format!("@run:1:{}:{}\n", 1000 + out.len() / 5000, r.below(20000));
            out.extend(name.into_bytes());
            out.extend((0..100).map(|_| b"ACGT"[r.below(4)]));
            out.extend(b"\n+\n");
            out.extend((0..100).map(|_| b"FFFFFFFF:,#"[r.below(11)]));
            out.push(b'\n');
        }
        out.truncate(size);
        out
    }

    fn noise(size: usize) -> Vec<u8> {
        let mut r = Random(1);
        (0..size).map(|_| r.below(256) as u8).collect()
    }

    fn runs(size: usize) -> Vec<u8> {
        let (mut r, mut out) = (Random(1), Vec::new());
        while out.len() < size {
            let b = b'A' + r.below(4) as u8;
            out.resize(out.len() + r.below(300), b);
        }
        out.truncate(size);
        out
    }

    fn copies(size: usize) -> Vec<u8> {
        let (mut r, mut out) = (Random(1), b"start".to_vec());
        while out.len() < size {
            let at = out.len() - 1 - r.below(out.len().min(40000));
            let end = out.len().min(at + r.below(40));
            out.extend_from_within(at..end);
            out.push(r.below(256) as u8);
        }
        out.truncate(size);
        out
    }

    pub(crate) const PROGRAMS: [(&str, Program); 4] = [
        ("zlib8", Program::Stream(Blocks::Zlib8)),
        ("zlib9", Program::Stream(Blocks::Zlib9)),
        ("gzip", Program::Stream(Blocks::Gzip)),
        ("pigz", Program::Pigz),
    ];

    /// `programs.txt` has the CRCs of what the programs themselves write.
    #[test]
    fn output_is_that_of_the_programs() {
        for line in include_str!("../tests/programs.txt").lines() {
            let mut words = line.split(' ');
            let name = words.next().unwrap();
            let text = match name {
                "fastq" => fastq(200_000),
                "noise" => noise(100_000),
                "runs" => runs(150_000),
                "copies" => copies(150_000),
                _ => b"hello hello hello".to_vec(),
            };
            let program = words.next().unwrap();
            let program = PROGRAMS.iter().find(|p| p.0 == program).unwrap().1;
            for (level, sum) in (1..).zip(words) {
                let end = End::Finish;
                let out = Strategy {
                    program,
                    level,
                    end,
                }
                .deflate(&text);
                let mut crc = flate2::Crc::new();
                crc.update(&out);
                assert_eq!(
                    format!("{:08x}", crc.sum()),
                    sum,
                    "{name} {program:?} {level}"
                );
            }
        }
    }

    pub(crate) fn any_strategy() -> impl Generate<Value = Strategy> {
        let end = prop::sample::select(vec![End::Finish, End::Block, End::Sync]);
        (0..4usize, 1..=9u8, end).prop_map(|(i, level, end)| Strategy {
            program: PROGRAMS[i].1,
            level,
            end,
        })
    }

    fn inflate(deflated: &[u8]) -> Vec<u8> {
        let mut text = Vec::new();
        let mut d = flate2::read::DeflateDecoder::new(deflated);
        d.read_to_end(&mut text).unwrap();
        text
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn text_comes_back(s in any_strategy(), text in prop::collection::vec(0..4u8, 0..5000), n in 1..70usize) {
            let text = text.repeat(n);
            prop_assert!(inflate(&s.deflate(&text)) == text);
        }

        #[test]
        fn pieces_do_not_matter(level in 1..=9u8, i in 0..3usize, cuts in prop::collection::vec(0..150_000usize, 0..6)) {
            let Program::Stream(blocks) = PROGRAMS[i].1 else { unreachable!() };
            let text = copies(150_000);
            let mut cuts = [cuts, vec![0, text.len()]].concat();
            cuts.sort_unstable();
            let mut e = Encoder::new(level, blocks);
            let mut out = Vec::new();
            for c in cuts.windows(2) {
                e.write(&text[c[0]..c[1]]);
                out.extend(e.take());
            }
            e.finish(End::Finish);
            out.extend(e.take());
            let s = Strategy { program: PROGRAMS[i].1, level, end: End::Finish };
            prop_assert!(out == s.deflate(&text));
        }
    }
}
