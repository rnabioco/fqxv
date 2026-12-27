//! All that is needed to make a gzip file from its text, and how that is stored.

use std::collections::VecDeque;

use crate::encoder::{Blocks, End};
use crate::gzip::{Member, has_text, header_len};
use crate::strategy::{Program, Strategy};

/// Most text that Illumina's software puts in one BGZF member, always whole records.
const RECORDS_LIMIT: u64 = 65_494;
/// Record ends to keep until the member they belong to is known. BGZF needs a few
/// megabytes' worth.
const MAX_WAITING: usize = 4 << 20;
/// Entries a layout may have before it is given up.
const MAX_ENTRIES: usize = 1 << 22;
/// Different headers to tell apart.
const MAX_HEADERS: usize = 1 << 12;
/// Lines of a FASTQ record.
const LINES: u8 = 4;

/// How the text is divided among the members.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Layout {
    /// Lengths in bytes, each with how many members in a row have it.
    Lengths(Vec<(u64, u64)>),
    /// Each member has as many whole records as fit in `limit` bytes, but for these: how
    /// many members come before it since the last exception, and how many records it has.
    Records {
        limit: u64,
        members: u64,
        exceptions: Vec<(u64, u64)>,
    },
}

/// How to make a gzip file from its text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Recipe {
    /// How each member is compressed.
    pub strategy: Strategy,
    /// Whether this is known to give the whole file. If not, only its start was compared.
    pub proven: bool,
    /// The headers that occur, with 0 for the size in those that have it.
    pub(crate) headers: Vec<Vec<u8>>,
    /// Which header, and for how many members in a row.
    pub(crate) header_runs: Vec<(u64, u64)>,
    pub(crate) layout: Layout,
}

/// Follows a gzip file and its text, to learn how the text is divided.
#[derive(Debug)]
pub struct LayoutBuilder {
    headers: Vec<Vec<u8>>,
    header_runs: Vec<(u64, u64)>,
    lengths: Option<Vec<(u64, u64)>>,
    /// Too many different headers.
    failed: bool,

    records: Option<Vec<(u64, u64)>>,
    members: u64,
    since: u64,
    /// Members not yet compared with the records, and where the next one starts.
    waiting: VecDeque<u64>,
    start: u64,
    /// Ends of records from there on.
    ends: VecDeque<u64>,
    /// Text seen, and line ends since the last record.
    text: u64,
    lines: u8,
}

impl Default for LayoutBuilder {
    fn default() -> Self {
        LayoutBuilder {
            headers: Vec::new(),
            header_runs: Vec::new(),
            lengths: Some(Vec::new()),
            failed: false,
            records: Some(Vec::new()),
            members: 0,
            since: 0,
            waiting: VecDeque::new(),
            start: 0,
            ends: VecDeque::new(),
            text: 0,
            lines: 0,
        }
    }
}

fn add_to_runs(runs: &mut Vec<(u64, u64)>, value: u64) {
    match runs.last_mut() {
        Some((v, n)) if *v == value => *n += 1,
        _ => runs.push((value, 1)),
    }
}

impl LayoutBuilder {
    /// The next bytes of text. They may come before or after the members they are in.
    pub fn text(&mut self, text: &[u8]) {
        if self.records.is_some() {
            for i in memchr::memchr_iter(b'\n', text) {
                self.lines += 1;
                if self.lines == LINES {
                    self.lines = 0;
                    self.ends.push_back(self.text + i as u64 + 1);
                }
            }
            if self.ends.len() > MAX_WAITING {
                self.no_records();
            }
        }
        self.text += text.len() as u64;
        self.compare(false);
    }

    /// The next member.
    pub fn member(&mut self, Member { header, len }: Member) {
        let known = self.headers.iter().position(|h| *h == header);
        let i = known.unwrap_or_else(|| {
            self.headers.push(header);
            self.headers.len() - 1
        });
        add_to_runs(&mut self.header_runs, i as u64);
        self.failed |= self.headers.len() > MAX_HEADERS || self.header_runs.len() > MAX_ENTRIES;
        if let Some(lengths) = &mut self.lengths {
            add_to_runs(lengths, len);
            if lengths.len() > MAX_ENTRIES {
                self.lengths = None;
            }
        }
        if self.records.is_some() {
            self.waiting.push_back(len);
        }
    }

    fn no_records(&mut self) {
        self.records = None;
        self.waiting = VecDeque::new();
        self.ends = VecDeque::new();
    }

    /// Compare the members that are waiting with the records. A decision takes the record
    /// after the member too, unless this is the end.
    fn compare(&mut self, all: bool) {
        while let Some(&len) = self.waiting.front() {
            let end = self.start + len;
            if !all && self.ends.back().is_none_or(|e| *e <= end) {
                return;
            }
            let fits = self
                .ends
                .iter()
                .take_while(|e| **e - self.start <= RECORDS_LIMIT);
            let fits = fits.count() as u64;
            let has = self.ends.iter().take_while(|e| **e <= end).count();
            let whole = match has {
                0 => len == 0,
                n => self.ends[n - 1] == end,
            };
            let Some(exceptions) = self.records.as_mut().filter(|_| whole) else {
                return self.no_records();
            };
            self.waiting.pop_front();
            self.ends.drain(..has);
            self.start = end;
            self.members += 1;
            if has as u64 == fits {
                self.since += 1;
            } else {
                exceptions.push((self.since, has as u64));
                self.since = 0;
                if exceptions.len() > MAX_ENTRIES {
                    return self.no_records();
                }
            }
        }
    }

    /// The recipe for a file that has ended, if its members are known. `names` says
    /// whether it may hold a file name, as many gzip headers do.
    #[must_use]
    pub fn finish(mut self, strategy: Strategy, names: bool) -> Option<Recipe> {
        self.compare(true);
        if self.failed
            || self.headers.is_empty()
            || !names && self.headers.iter().any(|h| has_text(h))
        {
            return None;
        }
        let records = self.records.map(|exceptions| Layout::Records {
            limit: RECORDS_LIMIT,
            members: self.members,
            exceptions,
        });
        let lengths = self.lengths.map(Layout::Lengths);
        let size = |l: &Layout| match l {
            Layout::Lengths(v) => v.len(),
            Layout::Records { exceptions, .. } => exceptions.len(),
        };
        Some(Recipe {
            strategy,
            proven: false,
            headers: self.headers,
            header_runs: self.header_runs,
            layout: lengths.into_iter().chain(records).min_by_key(size)?,
        })
    }
}

/// Written first. A recipe for another format, or another way to write this, gets another
/// number.
const GZIP: u8 = 1;
const PROVEN: u8 = 1;

fn put(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push(v as u8 | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

/// Reads what [`Recipe::to_bytes`] wrote.
struct Parser<'a>(&'a [u8]);

impl Parser<'_> {
    fn byte(&mut self) -> Option<u8> {
        self.0.split_off_first().copied()
    }

    fn number(&mut self) -> Option<u64> {
        let mut v = 0;
        for shift in (0..64).step_by(7) {
            let b = self.byte()?;
            v |= u64::from(b & 0x7f).checked_shl(shift)?;
            if b < 0x80 {
                return Some(v);
            }
        }
        None
    }

    fn pairs(&mut self) -> Option<Vec<(u64, u64)>> {
        let n = self.number()?;
        // No more than there are bytes for.
        (n <= self.0.len() as u64 / 2).then_some(())?;
        (0..n)
            .map(|_| Some((self.number()?, self.number()?)))
            .collect()
    }
}

fn put_pairs(out: &mut Vec<u8>, pairs: &[(u64, u64)]) {
    put(out, pairs.len() as u64);
    for (a, b) in pairs {
        put(out, *a);
        put(out, *b);
    }
}

const PROGRAMS: [Program; 4] = [
    Program::Stream(Blocks::Zlib8),
    Program::Stream(Blocks::Zlib9),
    Program::Stream(Blocks::Gzip),
    Program::Pigz,
];
const ENDS: [End; 3] = [End::Finish, End::Block, End::Sync];

fn place<T: PartialEq>(all: &[T], one: &T) -> u8 {
    all.iter().position(|x| x == one).expect("all are listed") as u8
}

impl Recipe {
    /// This recipe as bytes. All numbers are LEB128:
    ///
    /// ```text
    /// [1] 1: gzip  [1] flags (bit 0: proven)
    /// [1] program (0 zlib, 1 zlib with memLevel 9, 2 GNU gzip, 3 pigz)
    /// [1] level    [1] end of each member (0 last block, 1 empty block, 2 sync flush)
    /// headers: count, then for each its length and bytes, the BGZF size being 0
    /// header runs: count, then for each which header and for how many members
    /// [1] layout
    ///   0: count, then for each run the length of its members and how many they are
    ///   1: limit, members, count, then for each exception the members since the last
    ///      and its records
    /// ```
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        let s = &self.strategy;
        let mut out = vec![
            GZIP,
            if self.proven { PROVEN } else { 0 },
            place(&PROGRAMS, &s.program),
            s.level,
            place(&ENDS, &s.end),
        ];
        put(&mut out, self.headers.len() as u64);
        for h in &self.headers {
            put(&mut out, h.len() as u64);
            out.extend_from_slice(h);
        }
        put_pairs(&mut out, &self.header_runs);
        match &self.layout {
            Layout::Lengths(runs) => {
                out.push(0);
                put_pairs(&mut out, runs);
            }
            Layout::Records {
                limit,
                members,
                exceptions,
            } => {
                out.push(1);
                put(&mut out, *limit);
                put(&mut out, *members);
                put_pairs(&mut out, exceptions);
            }
        }
        out
    }

    /// Read a recipe. `None` if it is damaged, or of a kind this release does not know.
    #[must_use]
    pub fn from_bytes(bytes: &[u8]) -> Option<Recipe> {
        let mut p = Parser(bytes);
        (p.byte()? == GZIP).then_some(())?;
        let proven = p.byte()? & PROVEN != 0;
        let program = *PROGRAMS.get(p.byte()? as usize)?;
        let level = p.byte().filter(|l| (1..=9).contains(l))?;
        let end = *ENDS.get(p.byte()? as usize)?;
        let n = p.number()?;
        (n <= p.0.len() as u64).then_some(())?;
        let headers = (0..n).map(|_| {
            let len = usize::try_from(p.number()?).ok()?;
            let h = p.0.split_off(..len)?;
            (header_len(h) == Some(len)).then(|| h.to_vec())
        });
        let headers = headers.collect::<Option<Vec<_>>>()?;
        let header_runs = p.pairs()?;
        let known = |i: u64| i < headers.len() as u64;
        header_runs.iter().all(|r| known(r.0)).then_some(())?;
        let layout = match p.byte()? {
            0 => Layout::Lengths(p.pairs()?),
            1 => Layout::Records {
                limit: p.number()?,
                members: p.number()?,
                exceptions: p.pairs()?,
            },
            _ => return None,
        };
        Some(Recipe {
            strategy: Strategy {
                program,
                level,
                end,
            },
            proven,
            headers,
            header_runs,
            layout,
        })
    }
}
