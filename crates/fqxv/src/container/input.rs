//! Cutting FASTQ input into blocks of whole spots.
//!
//! Input is a stream, so one thread has to find where each block ends, and everything
//! else waits for it. It does no more than that: [`Cutter`] reads the text, finds the
//! line ends, checks each record and counts its bases, and hands over the text of a
//! block as it is. Taking the text apart ([`TextBlock::parse`]) is left to the pool.

use super::*;
use std::sync::{Arc, Mutex};

/// Most bytes asked of an input at once. Every read is a call through `dyn Read`,
/// usually into a decompressor or a pipe.
const READ_SIZE: usize = 1 << 20;
/// Most text buffers kept for another block. A new one costs page faults on the
/// thread that can least afford them.
const MAX_SPARE: usize = 2;

/// One input, and the part of its text that belongs to the block being cut.
struct Input<R> {
    inner: R,
    /// Text up to `filled`, and room to read into.
    text: Vec<u8>,
    filled: usize,
    /// End of the last line taken.
    at: usize,
    eof: bool,
}

impl<R: Read> Input<R> {
    /// Read more text. False at the end of the input.
    fn more(&mut self) -> Result<bool> {
        if self.eof {
            return Ok(false);
        }
        if self.text.len() - self.filled < READ_SIZE {
            let grown = self.filled + self.filled / 8 + 4 * READ_SIZE;
            self.text.resize(grown, 0);
        }
        let room = &mut self.text[self.filled..][..READ_SIZE];
        loop {
            match self.inner.read(room) {
                Ok(n) => {
                    self.filled += n;
                    self.eof = n == 0;
                    return Ok(n > 0);
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e.into()),
            }
        }
    }

    /// Take the next line, without its end as [`take_line`] defines it. At the end of
    /// the input lines are empty.
    fn line(&mut self) -> Result<&[u8]> {
        let start = self.at;
        let mut from = start;
        let end = loop {
            if let Some(k) = memchr::memchr(b'\n', &self.text[from..self.filled]) {
                self.at = from + k + 1;
                let end = from + k;
                break end - usize::from(end > start && self.text[end - 1] == b'\r');
            }
            from = self.filled;
            if !self.more()? {
                self.at = self.filled;
                break self.filled;
            }
        };
        Ok(&self.text[start..end])
    }

    /// Take a record, giving its length, or `None` at the end of the input. The checks
    /// are those of [`read_raw_record`], in the same order.
    fn record(&mut self) -> Result<Option<usize>> {
        if self.at == self.filled && !self.more()? {
            return Ok(None);
        }
        if self.line()?.first() != Some(&b'@') {
            return Err(Error::InvalidFastq(NO_NAME_LINE));
        }
        let seq = self.line()?.len();
        if self.line()?.first() != Some(&b'+') {
            return Err(Error::InvalidFastq(NO_PLUS_LINE));
        }
        let qual = self.line()?.len();
        if seq != qual {
            return Err(Error::RecordLengthMismatch { seq, qual });
        }
        Ok(Some(seq))
    }

    /// Give up the text of the lines taken so far, and carry on in `next`.
    fn cut(&mut self, mut next: Vec<u8>) -> Text {
        let rest = &self.text[self.at..self.filled];
        if next.len() < rest.len() {
            next.resize(rest.len(), 0);
        }
        next[..rest.len()].copy_from_slice(rest);
        self.filled = rest.len();
        Text {
            buf: std::mem::replace(&mut self.text, next),
            end: std::mem::take(&mut self.at),
        }
    }
}

/// Whole records of one input: `buf` up to `end`.
struct Text {
    buf: Vec<u8>,
    end: usize,
}

/// What the blocks of one run have in common.
#[derive(Default)]
struct Common {
    /// Text buffers for later blocks. `None` once there are none to come.
    spare: Mutex<Option<Vec<Vec<u8>>>>,
    cohere: Mutex<SpotCoherence>,
}

/// Cuts inputs into blocks of spots of `g` reads, either one from each input or all
/// from the only one.
pub(crate) struct Cutter<R> {
    inputs: Vec<Input<R>>,
    g: usize,
    /// Reads and bases of the block being cut, and the lengths of its first reads.
    reads: usize,
    bases: usize,
    lens: Vec<u32>,
    /// Spots in the blocks before.
    spots: u64,
    /// The inputs have ended.
    done: bool,
    common: Arc<Common>,
}

impl<R: Read> Cutter<R> {
    pub(crate) fn new(readers: Vec<R>, g: usize) -> Self {
        let input = |inner| Input {
            inner,
            text: Vec::new(),
            filled: 0,
            at: 0,
            eof: false,
        };
        Cutter {
            inputs: readers.into_iter().map(input).collect(),
            g,
            reads: 0,
            bases: 0,
            lens: Vec::new(),
            spots: 0,
            done: false,
            common: Arc::new(Common {
                spare: Mutex::new(Some(Vec::new())),
                ..Common::default()
            }),
        }
    }

    /// Take a spot into the block. False if there is none left.
    fn spot(&mut self) -> Result<bool> {
        if self.done {
            return Ok(false);
        }
        let files = self.inputs.len();
        // Spots before this one.
        let spots = self.spots + (self.reads / self.g) as u64;
        for j in 0..self.g {
            // With one input, all reads of the spot come from it.
            let (from, read) = match files {
                1 => (0, spots * self.g as u64 + j as u64 + 1),
                _ => (j, spots + 1),
            };
            let record = self.inputs[from].record();
            let Some(len) = record.map_err(|e| e.at_read(from, read))? else {
                if j > 0 {
                    return Err(match files {
                        1 => Error::PartialSpot(self.g),
                        _ => Error::UnequalInputs {
                            shortest: j,
                            reads: spots,
                        },
                    });
                }
                // The other inputs must have ended too. A short first one would
                // otherwise drop the rest of them in silence.
                for (i, input) in self.inputs.iter_mut().enumerate().skip(1) {
                    let record = input.record().map_err(|e| e.at_read(i, spots + 1));
                    if record?.is_some() {
                        return Err(Error::UnequalInputs {
                            shortest: 0,
                            reads: spots,
                        });
                    }
                }
                self.done = true;
                return Ok(false);
            };
            if self.lens.len() < LENS_KEPT {
                self.lens.push(len as u32);
            }
            self.bases += len;
        }
        self.reads += self.g;
        Ok(true)
    }

    /// Take the first spot into the first block, and give its headers and the lengths
    /// of its reads. Both are empty if there is no input.
    pub(crate) fn first_spot(&mut self) -> Result<(Vec<Vec<u8>>, Vec<u32>)> {
        self.spot()?;
        let mut at = vec![0; self.inputs.len()];
        let headers = (0..self.reads).map(|i| {
            let j = i % self.inputs.len();
            let input = &self.inputs[j];
            let r = record_at(&input.text, &mut at[j], input.at);
            r.0.to_vec()
        });
        Ok((headers.collect(), self.lens.clone()))
    }

    /// The next block: spots up to `max_reads` reads, or until it has `max_bases`
    /// bases. `None` at the end of the input.
    pub(crate) fn block(
        &mut self,
        max_reads: usize,
        max_bases: usize,
    ) -> Result<Option<TextBlock>> {
        while self.reads < max_reads && self.bases < max_bases {
            if !self.spot()? {
                break;
            }
        }
        if self.reads == 0 {
            return Ok(None);
        }
        let first_spot = self.spots;
        self.spots += (self.reads / self.g) as u64;
        let mut spare = self.common.spare.lock().expect("no panic while held");
        let texts = self.inputs.iter_mut().map(|input| {
            let next = spare.as_mut().and_then(Vec::pop).unwrap_or_default();
            input.cut(next)
        });
        let texts = texts.collect();
        if self.done {
            *spare = None;
        }
        Ok(Some(TextBlock {
            texts,
            g: self.g,
            reads: std::mem::take(&mut self.reads),
            bases: std::mem::take(&mut self.bases),
            lens: std::mem::take(&mut self.lens),
            first_spot,
            common: Arc::clone(&self.common),
        }))
    }

    /// Warn of spots whose reads have different names, once every block is parsed.
    pub(crate) fn report(&self) {
        let cohere = self.common.cohere.lock().expect("no panic while held");
        cohere.finish(self.g);
    }
}

/// Read lengths a [`TextBlock`] knows before it is parsed: as many as
/// [`is_long_read`] looks at.
const LENS_KEPT: usize = 256;

/// The text of a block of whole spots, checked but not taken apart.
pub(crate) struct TextBlock {
    /// One for each input.
    texts: Vec<Text>,
    g: usize,
    reads: usize,
    bases: usize,
    /// Lengths of the first reads.
    lens: Vec<u32>,
    /// Spots before this block.
    first_spot: u64,
    common: Arc<Common>,
}

impl TextBlock {
    /// Whether these are long reads.
    pub(crate) fn is_long(&self) -> bool {
        is_long_read(&self.lens)
    }

    /// Bases in it.
    pub(crate) fn bases(&self) -> u64 {
        self.bases as u64
    }

    /// Reads in it.
    pub(crate) fn reads(&self) -> usize {
        self.reads
    }

    /// Bytes of text.
    pub(crate) fn text_len(&self) -> usize {
        self.texts.iter().map(|t| t.end).sum()
    }

    /// Mean length of the first reads.
    pub(crate) fn mean_len(&self) -> u64 {
        mean_read_len(&self.lens)
    }

    /// The first `n` reads, or all if there are fewer, as [`TextBlock::parse`] gives them.
    pub(crate) fn head(&self, n: usize) -> RawBlock {
        let mut b = RawBlock::default();
        let mut at = vec![0; self.texts.len()];
        for i in 0..self.reads.min(n) {
            let j = i % self.texts.len();
            let t = &self.texts[j];
            let (header, seq, qual) = record_at(&t.buf, &mut at[j], t.end);
            b.push_raw(header, seq, qual);
        }
        b
    }

    /// Take the text apart.
    pub(crate) fn parse(self) -> RawBlock {
        let text = self.text_len();
        let mut b = RawBlock::default();
        b.seq.reserve_exact(self.bases);
        b.qual.reserve_exact(self.bases);
        b.lens.reserve_exact(self.reads);
        b.header_ends.reserve_exact(self.reads);
        // All that is not bases, qualities, line ends or the two marks.
        let headers = text.saturating_sub(2 * self.bases + RECORD_FRAMING * self.reads);
        b.header_buf.reserve_exact(headers);
        let mut cohere = SpotCoherence::default();
        let mut at = vec![0; self.texts.len()];
        let mut headers: Vec<&[u8]> = Vec::with_capacity(self.g);
        for i in 0..self.reads {
            let j = i % self.texts.len();
            let t = &self.texts[j];
            let (header, seq, qual) = record_at(&t.buf, &mut at[j], t.end);
            b.push_raw(header, seq, qual);
            if self.g > 1 {
                headers.push(header);
                if headers.len() == self.g {
                    cohere.observe(&headers);
                    headers.clear();
                }
            }
        }
        if self.g > 1 {
            let mut all = self.common.cohere.lock().expect("no panic while held");
            all.add(self.first_spot, &cohere);
        }
        let mut spare = self.common.spare.lock().expect("no panic while held");
        if let Some(spare) = spare.as_mut() {
            let room = MAX_SPARE.saturating_sub(spare.len());
            spare.extend(self.texts.into_iter().map(|t| t.buf).take(room));
        }
        b
    }
}

/// A block on its way to the pool: the first may have been needed sooner.
pub(crate) enum Cut {
    Text(TextBlock),
    Parsed(RawBlock),
}

impl From<TextBlock> for Cut {
    fn from(b: TextBlock) -> Self {
        Cut::Text(b)
    }
}

impl From<RawBlock> for Cut {
    fn from(b: RawBlock) -> Self {
        Cut::Parsed(b)
    }
}

impl Cut {
    pub(crate) fn parse(self) -> RawBlock {
        match self {
            Cut::Text(b) => b.parse(),
            Cut::Parsed(b) => b,
        }
    }
}

/// The header, sequence and quality of the record at `at`, which moves past it. The
/// record has been checked, and ends by `end`.
fn record_at<'a>(text: &'a [u8], at: &mut usize, end: usize) -> (&'a [u8], &'a [u8], &'a [u8]) {
    let mut line = || {
        let (from, len, next) = take_line(text, *at, end);
        *at = next;
        &text[from..from + len]
    };
    let header = line();
    let seq = line();
    line();
    (&header[1..], seq, line())
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    /// Gives its text a few bytes at a time.
    struct Drip<'a>(&'a [u8], usize);

    impl Read for Drip<'_> {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            let n = self.1.min(self.0.len()).min(out.len());
            out[..n].copy_from_slice(&self.0[..n]);
            self.0 = &self.0[n..];
            Ok(n)
        }
    }

    type Blocks = std::result::Result<Vec<RawBlock>, String>;

    /// Cut as [`Cutter`] does, a record at a time with [`read_raw_record`].
    fn reference(texts: &[&[u8]], g: usize, reads: usize, bases: usize) -> Blocks {
        let mut files: Vec<&[u8]> = texts.to_vec();
        let (mut d, mut s, mut q) = (Vec::new(), Vec::new(), Vec::new());
        let mut blocks = vec![RawBlock::default()];
        let unequal = |shortest, reads| {
            let e = match texts.len() {
                1 => Error::PartialSpot(g),
                _ => Error::UnequalInputs { shortest, reads },
            };
            Err(e.to_string())
        };
        // Reads taken from each file.
        let mut taken = vec![0u64; files.len()];
        loop {
            let b = blocks.last_mut().unwrap();
            if b.n_reads() >= reads || b.seq.len() >= bases {
                blocks.push(RawBlock::default());
                continue;
            }
            for j in 0..g {
                let f = j % files.len();
                let more = read_raw_record(&mut files[f], &mut d, &mut s, &mut q);
                if more.map_err(|e| e.at_read(f, taken[f] + 1).to_string())? {
                    taken[f] += 1;
                    b.push_raw(&d, &s, &q);
                    continue;
                }
                if j > 0 {
                    return unequal(j, taken[f]);
                }
                for (f, file) in files.iter_mut().enumerate().skip(1) {
                    let more = read_raw_record(file, &mut d, &mut s, &mut q);
                    if more.map_err(|e| e.at_read(f, taken[f] + 1).to_string())? {
                        return unequal(0, taken[0]);
                    }
                }
                blocks.retain(|b| b.n_reads() > 0);
                return Ok(blocks);
            }
        }
    }

    fn cut(texts: &[&[u8]], g: usize, reads: usize, bases: usize, step: usize) -> Blocks {
        let mut c = Cutter::new(texts.iter().map(|t| Drip(t, step)).collect(), g);
        let mut blocks = Vec::new();
        let (headers, lens) = c.first_spot().map_err(|e| e.to_string())?;
        while let Some(b) = c.block(reads, bases).map_err(|e| e.to_string())? {
            let head = b.head(7);
            let b = b.parse();
            let n = b.n_reads().min(7);
            assert_eq!(head.header_refs(), b.header_refs()[..n]);
            assert_eq!(head.lens, b.lens[..n]);
            blocks.push(b);
        }
        if let Some(b) = blocks.first() {
            assert_eq!(headers, b.header_refs()[..g]);
            assert_eq!(lens, b.lens[..g]);
        }
        Ok(blocks)
    }

    fn same(texts: &[&[u8]], g: usize, reads: usize, bases: usize, step: usize) {
        let key = |b: Blocks| {
            b.map(|b| {
                b.into_iter()
                    .map(|b| (b.header_buf, b.header_ends, b.lens, b.seq, b.qual))
                    .collect::<Vec<_>>()
            })
        };
        let (a, b) = (
            key(cut(texts, g, reads, bases, step)),
            key(reference(texts, g, reads, bases)),
        );
        assert!(a == b, "{texts:?} {g} {reads} {bases} {step}: {a:?} {b:?}");
    }

    #[test]
    fn odd_endings_are_read_as_before() {
        for text in [
            "",
            "\n",
            "@a",
            "@a\n",
            "@a\nAC",
            "@a\nAC\n",
            "@a\nAC\n+",
            "@a\nAC\n+\n",
            "@a\nAC\n+\nII",
            "@a\nAC\n+\nII\r",
            "@a\nAC\n+\nII\n",
            "@a\nAC\n+\nII\n\n",
            "@a\r\nAC\r\n+a\r\nII\r\n@b\r\n\r\n+\r\n\r\n",
            "@a\n\n+",
            "@a\n\n+\n",
            "a\nAC\n+\nII\n",
            "@a\nAC\n-\nII\n",
            "@a\nAC\n+\nI\n",
            "@\nA\n+\n@\n",
        ] {
            for step in [1, 3, 100] {
                same(&[text.as_bytes()], 1, 10, 100, step);
                same(&[text.as_bytes()], 2, 10, 100, step);
                same(&[b"@a\nAC\n+\nII\n", text.as_bytes()], 2, 10, 100, step);
                same(&[text.as_bytes(), b"@a\nAC\n+\nII\n"], 2, 10, 100, step);
            }
        }
    }

    proptest! {
        #[test]
        fn blocks_are_cut_as_before(
            lens in proptest::collection::vec(0usize..30, 0..60),
            files in 1usize..4,
            per_file in 1usize..3,
            reads in 1usize..5,
            bases in 1usize..200,
            step in 1usize..40,
            missing in 0usize..2,
        ) {
            let per_file = if files == 1 { per_file } else { 1 };
            let g = files * per_file;
            let mut texts = vec![Vec::new(); files];
            for (i, &n) in lens[..lens.len() / g * g].iter().enumerate() {
                let t = &mut texts[i % files];
                t.extend_from_slice(format!("@r{i} x\n{}\n+\n{}\n", "G".repeat(n), "@".repeat(n)).as_bytes());
            }
            if missing == 1 && lens.len() % 5 == 0 {
                texts[lens.len() % files].extend_from_slice(b"@more\nA\n+\nI\n");
            }
            let texts: Vec<&[u8]> = texts.iter().map(Vec::as_slice).collect();
            same(&texts, g, reads * g, bases, step);
        }
    }
}
