//! The search for matches, and where one block ends and the next begins.

use crate::bits::BitWriter;
use crate::huffman::{Counts, DIST_EXTRA, Symbol, dist_code, length_code, write_block};
use crate::huffman::{D_CODES, LITERALS};

const WINDOW: usize = 1 << 15;
const MIN_MATCH: usize = 3;
const MAX_MATCH: usize = 258;
/// Text there has to be ahead before a decision is taken, unless it is the last.
const LOOKAHEAD: usize = MAX_MATCH + MIN_MATCH + 1;
/// Longest distance of a match.
const MAX_DIST: usize = WINDOW - LOOKAHEAD;
/// A match of three bytes further away than this costs more than three literals.
const TOO_FAR: usize = 4096;
/// Text behind the current position that is kept. The search needs `WINDOW`, and a block
/// may be stored as it is, which is only smaller if it is short.
const KEEP: usize = 1 << 17;
/// Text to collect before what is behind is dropped.
const SLIDE: usize = 1 << 20;

/// How hard a level searches.
#[derive(Debug, Clone, Copy)]
struct Effort {
    /// A match at least this long quarters the search for a better one.
    good: usize,
    /// A match at least this long is taken without trying the next position. For levels
    /// that never try it, the longest match whose inside is indexed.
    lazy: usize,
    /// A match at least this long ends the search.
    nice: usize,
    /// Candidates to look at.
    chain: usize,
}

const EFFORT: [Effort; 9] = {
    const fn e(good: usize, lazy: usize, nice: usize, chain: usize) -> Effort {
        Effort {
            good,
            lazy,
            nice,
            chain,
        }
    }
    [
        e(4, 4, 8, 4),
        e(4, 5, 16, 8),
        e(4, 6, 32, 32),
        e(4, 4, 16, 16),
        e(8, 16, 32, 32),
        e(8, 16, 128, 128),
        e(8, 32, 128, 256),
        e(32, 128, 258, 1024),
        e(32, 258, 258, 4096),
    ]
};

/// Which program's habits to follow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Blocks {
    /// zlib with `memLevel` 8, its default: a block has up to 16,383 symbols.
    Zlib8,
    /// zlib with `memLevel` 9: up to 32,767 symbols, and a larger hash table.
    Zlib9,
    /// GNU gzip: up to 32,767 symbols, and fewer when the block compresses well.
    Gzip,
}

/// How a deflate stream ends. zlib's callers differ in what they do before the end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// The last block with symbols is marked as the last.
    Finish,
    /// An empty block follows it.
    Block,
    /// An empty stored block follows it, and then an empty last one.
    Sync,
}

/// Compresses one deflate stream as zlib or gzip would.
///
/// The output does not depend on how the text is divided among calls.
#[derive(Debug)]
pub struct Encoder {
    level: u8,
    effort: Effort,
    /// Levels 4 and up look at the next position before they take a match.
    lazy: bool,
    blocks: Blocks,
    most_symbols: usize,
    hash_bits: u32,
    /// Latest position of each hash, and before that the previous one with the same hash.
    /// They count from the start of `text`. The very first position is never found,
    /// because 0 means none.
    head: Vec<u32>,
    prev: Vec<u32>,

    text: Vec<u8>,
    /// Next position to look at, and where the current block starts, which may be before
    /// the start of `text`.
    at: usize,
    block: i64,
    /// No matches are looked for past this position.
    blind: usize,
    /// `text` starts with a dictionary that is not indexed yet.
    dictionary: bool,
    /// The match found at the position before, `MIN_MATCH - 1` if none.
    match_len: usize,
    match_at: usize,
    /// The byte before `at` has not been coded yet.
    waiting: bool,

    symbols: Vec<Symbol>,
    counts: Counts,
    matches: usize,
    out: BitWriter,
}

impl Encoder {
    /// `level` is 1 to 9; others are taken as the nearest.
    #[must_use]
    pub fn new(level: u8, blocks: Blocks) -> Self {
        let level = level.clamp(1, 9);
        let hash_bits = match blocks {
            Blocks::Zlib9 => 16,
            _ => 15,
        };
        let most_symbols = match blocks {
            Blocks::Zlib8 => (1 << 14) - 1,
            _ => (1 << 15) - 1,
        };
        Encoder {
            level,
            effort: EFFORT[level as usize - 1],
            lazy: level > 3,
            blocks,
            most_symbols,
            hash_bits,
            head: vec![0; 1 << hash_bits],
            prev: vec![0; WINDOW],
            text: Vec::new(),
            at: 0,
            block: 0,
            blind: usize::MAX,
            dictionary: false,
            match_len: MIN_MATCH - 1,
            match_at: 0,
            waiting: false,
            symbols: Vec::with_capacity(most_symbols),
            counts: Counts::new(),
            matches: 0,
            out: BitWriter::default(),
        }
    }

    /// Start with `text` as what came before, of which the last 32 KiB count. Only
    /// before the first [`Encoder::write`].
    pub fn set_dictionary(&mut self, text: &[u8]) {
        debug_assert!(self.text.is_empty());
        let text = &text[text.len().saturating_sub(WINDOW)..];
        self.text.extend_from_slice(text);
        self.at = text.len();
        self.block = text.len() as i64;
        // Its last positions can be indexed when the bytes after them are known.
        self.dictionary = !text.is_empty();
    }

    /// Compress `text`, as far as that can be decided yet.
    pub fn write(&mut self, text: &[u8]) {
        for part in text.chunks(SLIDE) {
            self.slide();
            self.text.extend_from_slice(part);
            self.run(false);
        }
    }

    /// End the stream. Take the output with [`Encoder::take`].
    pub fn finish(&mut self, end: End) {
        self.run(true);
        match end {
            End::Finish => {}
            End::Block => self.end_block_if_any(),
            End::Sync => {
                self.end_block_if_any();
                self.sync();
            }
        }
        self.end_block(true);
        self.out.align();
    }

    /// End a piece of a stream as pigz does, on a whole byte, to append another
    /// encoder's output.
    pub(crate) fn finish_piece(&mut self) {
        self.run(true);
        self.end_block_if_any();
        if self.out.loose() % 2 == 1 {
            self.sync();
        }
        while self.out.loose() != 0 {
            // An empty block in the fixed code.
            self.out.put(2, 10);
        }
        self.out.align();
    }

    /// The output so far that is certain: whole bytes.
    pub fn take(&mut self) -> Vec<u8> {
        self.out.take()
    }

    fn sync(&mut self) {
        self.out.put(0, 3);
        self.out.stored(&[]);
    }

    /// Drop text that is too far behind to matter.
    fn slide(&mut self) {
        let from = self.at.saturating_sub(KEEP);
        if from < SLIDE {
            return;
        }
        // `prev` is indexed by position, so they have to keep their place in it.
        let from = from / WINDOW * WINDOW;
        self.text.drain(..from);
        self.at -= from;
        self.match_at = self.match_at.saturating_sub(from);
        self.block -= from as i64;
        for p in self.head.iter_mut().chain(&mut self.prev) {
            *p = p.saturating_sub(from as u32);
        }
    }

    /// Index position `p`, and return the latest one with the same hash.
    #[inline]
    fn insert(&mut self, p: usize) -> usize {
        let b: [u8; MIN_MATCH] = self.text[p..p + MIN_MATCH].try_into().expect("3 bytes");
        let shift = self.hash_bits.div_ceil(3);
        let h = u32::from(b[0]) << (2 * shift) ^ u32::from(b[1]) << shift ^ u32::from(b[2]);
        let h = h as usize & (self.head.len() - 1);
        let before = std::mem::replace(&mut self.head[h], p as u32);
        self.prev[p % WINDOW] = before;
        before as usize
    }

    /// Search from `candidate` back for a match at `at` longer than `best`. Gives its
    /// length and sets `match_at`, or gives `best`.
    fn search(&mut self, mut candidate: usize, mut best: usize) -> usize {
        let at = self.at;
        let ahead = self.text.len() - at;
        let most = ahead.min(MAX_MATCH);
        if best >= most {
            return best.min(ahead);
        }
        let mut left = self.effort.chain;
        if best >= self.effort.good {
            left >>= 2;
        }
        let nice = self.effort.nice.min(ahead);
        let limit = at.saturating_sub(MAX_DIST);
        let scan = &self.text[at..at + most];
        loop {
            let there = &self.text[candidate..candidate + most];
            if there[best] == scan[best]
                && there[best - 1] == scan[best - 1]
                && there[..2] == scan[..2]
            {
                let len = common(there, scan);
                if len > best {
                    self.match_at = candidate;
                    best = len;
                    if len >= nice {
                        break;
                    }
                }
            }
            candidate = self.prev[candidate % WINDOW] as usize;
            left -= 1;
            if candidate <= limit || left == 0 {
                break;
            }
        }
        best
    }

    fn run(&mut self, all: bool) {
        if all && self.blocks == Blocks::Gzip {
            // gzip does not search where its buffer of two windows ends. It moves the
            // buffer on by a window when little text is left ahead and it is as far as
            // that, unless it saw the end of the text before.
            let end = 2 * WINDOW - LOOKAHEAD;
            let mut start = self
                .text
                .len()
                .saturating_sub(2 * WINDOW)
                .next_multiple_of(WINDOW);
            if self.at >= start + end {
                start += WINDOW;
            }
            self.blind = start + end;
        }
        if self.dictionary && (all || self.text.len() - self.at >= LOOKAHEAD) {
            self.dictionary = false;
            for p in 0..self.at.min(self.text.len().saturating_sub(MIN_MATCH - 1)) {
                self.insert(p);
            }
        }
        match self.lazy {
            true => self.run_lazy(all),
            false => self.run_greedy(all),
        }
    }

    fn more(&self, all: bool) -> bool {
        let ahead = self.text.len() - self.at;
        ahead >= LOOKAHEAD || all && ahead > 0
    }

    /// Index the current position if there is enough text for it.
    fn insert_here(&mut self) -> Option<usize> {
        if self.text.len() - self.at < MIN_MATCH {
            return None;
        }
        let c = self.insert(self.at);
        (c != 0 && self.at - c <= MAX_DIST && self.at <= self.blind).then_some(c)
    }

    fn run_greedy(&mut self, all: bool) {
        while self.more(all) {
            let mut len = 0;
            if let Some(c) = self.insert_here() {
                len = self.search(c, MIN_MATCH - 1);
            }
            let full;
            if len >= MIN_MATCH {
                full = self.push_match(self.at - self.match_at, len);
                let ahead = self.text.len() - self.at - len;
                if len <= self.effort.lazy && ahead >= MIN_MATCH {
                    for p in self.at + 1..self.at + len {
                        self.insert(p);
                    }
                }
                self.at += len;
            } else {
                full = self.push_literal(self.text[self.at]);
                self.at += 1;
            }
            if full {
                self.end_block(false);
            }
        }
    }

    fn run_lazy(&mut self, all: bool) {
        while self.more(all) {
            let candidate = self.insert_here();
            let (len_before, at_before) = (self.match_len, self.match_at);
            self.match_len = MIN_MATCH - 1;
            if let Some(c) = candidate
                && len_before < self.effort.lazy
            {
                let len = self.search(c, len_before);
                let far = self.at - self.match_at > TOO_FAR;
                if len > MIN_MATCH || len == MIN_MATCH && !far {
                    self.match_len = len;
                }
            }
            if len_before >= MIN_MATCH && self.match_len <= len_before {
                // The match at the position before is better.
                let full = self.push_match(self.at - 1 - at_before, len_before);
                let end = self.at - 1 + len_before;
                let known = self.text.len() - (MIN_MATCH - 1);
                for p in self.at + 1..end.min(known) {
                    self.insert(p);
                }
                self.at = end;
                self.waiting = false;
                self.match_len = MIN_MATCH - 1;
                if full {
                    self.end_block(false);
                }
            } else {
                if self.waiting && self.push_literal(self.text[self.at - 1]) {
                    self.end_block(false);
                }
                self.waiting = true;
                self.at += 1;
            }
        }
        if all && self.waiting {
            self.push_literal(self.text[self.at - 1]);
            self.waiting = false;
        }
    }

    /// Add a literal, and tell whether the block has to end.
    #[inline]
    fn push_literal(&mut self, value: u8) -> bool {
        self.symbols.push(Symbol { dist: 0, value });
        self.counts.l[value as usize] += 1;
        self.is_full()
    }

    #[inline]
    fn push_match(&mut self, dist: usize, len: usize) -> bool {
        let (dist, value) = (dist as u16, (len - MIN_MATCH) as u8);
        self.symbols.push(Symbol { dist, value });
        self.counts.l[length_code(value) + LITERALS + 1] += 1;
        self.counts.d[dist_code(dist - 1)] += 1;
        self.matches += 1;
        self.is_full()
    }

    #[inline]
    fn is_full(&self) -> bool {
        let n = self.symbols.len();
        n >= self.most_symbols || n.is_multiple_of(4096) && self.pays_to_stop()
    }

    /// gzip also ends a block that has shrunk to less than half and has few matches.
    #[cold]
    fn pays_to_stop(&self) -> bool {
        if self.blocks != Blocks::Gzip || self.level < 3 {
            return false;
        }
        let n = self.symbols.len();
        let dist =
            (0..D_CODES).map(|i| u64::from(self.counts.d[i]) * (5 + u64::from(DIST_EXTRA[i])));
        let coded = (n as u64 * 8 + dist.sum::<u64>()) >> 3;
        let text = (self.at as i64 - self.block) as u64;
        self.matches < n / 2 && coded < text / 2
    }

    fn end_block_if_any(&mut self) {
        if !self.symbols.is_empty() {
            self.end_block(false);
        }
    }

    /// Write the symbols as a block. It ends before the position still to be decided on.
    fn end_block(&mut self, last: bool) {
        // Too long to be stored if its start is gone.
        let text = usize::try_from(self.block).ok();
        let text = text.map(|from| &self.text[from..self.at]);
        write_block(&mut self.out, &self.symbols, &self.counts, text, last);
        self.symbols.clear();
        self.counts = Counts::new();
        self.matches = 0;
        self.block = self.at as i64;
    }
}

/// Length of the common start of two slices of equal length.
#[inline]
fn common(a: &[u8], b: &[u8]) -> usize {
    let mut n = 0;
    for (x, y) in a.as_chunks::<8>().0.iter().zip(b.as_chunks::<8>().0) {
        let x = u64::from_le_bytes(*x);
        let y = u64::from_le_bytes(*y);
        if x != y {
            return n + ((x ^ y).trailing_zeros() / 8) as usize;
        }
        n += 8;
    }
    n + a[n..]
        .iter()
        .zip(&b[n..])
        .take_while(|(x, y)| x == y)
        .count()
}
