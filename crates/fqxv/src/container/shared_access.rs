//! Random access to the sequence of a shared-reference archive.

use super::*;
use fqxv_shortref::{ChunkLiterals, Matches};
use std::ops::Range;

/// Reads the sequence and quality of single row groups, also where that needs the archive's shared
/// reference ([`crate::feature::SHARED_REFERENCE`]). It works for any archive that has an
/// [`Index`], except that long reads coded against a whole-file reference are refused,
/// as by [`decode_sequence`].
///
/// Like the rest of the index it does no IO itself, but asks for byte ranges. A row
/// group of such an archive needs every extend and rewrite frame before it. The reader
/// keeps the reference as it goes, so going through row groups in file order fetches and
/// applies each frame once; going back to before a frame starts over. Memory is as for
/// decompression, and [`DecodeOptions::max_reference`] says what the limit means.
///
/// ```no_run
/// # fn main() -> Result<(), fqxv::Error> {
/// use std::io::{Read, Seek, SeekFrom};
/// let mut file = std::fs::File::open("reads.fqxv")?;
/// let index = fqxv::Index::read(&mut file)?;
/// file.seek(SeekFrom::Start(0))?;
/// let mut reader = fqxv::SequenceReader::new(&mut file, index, None)?;
/// let (lengths, bases) = reader.sequence(3, |range| {
///     let mut buf = vec![0; (range.end - range.start) as usize];
///     file.seek(SeekFrom::Start(range.start))?;
///     file.read_exact(&mut buf)?;
///     Ok(buf)
/// })?;
/// # Ok(())
/// # }
/// ```
pub struct SequenceReader {
    index: Index,
    group: usize,
    limit: Option<u64>,
    follower: Follower,
    /// Frames of the index gone past.
    passed: usize,
    /// The quality table, once a row group has needed it.
    table: Option<QualityTable>,
    /// The literals used last, and their frame.
    literals: Option<(u32, ChunkLiterals)>,
}

impl std::fmt::Debug for SequenceReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SequenceReader")
            .field("group_size", &self.group)
            .field("frames_applied", &self.passed)
            .finish_non_exhaustive()
    }
}

impl SequenceReader {
    /// `header` reads the archive from its first byte, and is not used past the header,
    /// which is at most [`SequenceReader::MAX_HEADER`] bytes. `max_reference` is
    /// [`DecodeOptions::max_reference`].
    pub fn new<R: Read>(mut header: R, index: Index, max_reference: Option<u64>) -> Result<Self> {
        let header = read_header(&mut header)?;
        if header.encryption.is_some() {
            return Err(Error::EncryptedArchiveNotSupported);
        }
        if header.is_shared() != index.needs_reference() {
            return Err(Error::Malformed(
                "footer and header disagree about the shared reference",
            ));
        }
        Ok(SequenceReader {
            index,
            group: usize::from(header.group_size.max(1)),
            limit: max_reference,
            follower: Follower::new(max_reference),
            passed: 0,
            table: None,
            literals: None,
        })
    }

    /// Longest a header can be.
    pub const MAX_HEADER: usize = HEADER_LEN + u16::MAX as usize;

    /// The sequence of a row group, as [`decode_sequence`] returns it. `fetch` returns
    /// the bytes of the archive in a range. Everything it returns is checked.
    pub fn sequence(
        &mut self,
        group: usize,
        mut fetch: impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<(Vec<u32>, Vec<u8>)> {
        let (lens, bases, _) = self.sequence_half(group, &mut fetch, false)?;
        Ok((lens, bases))
    }

    /// The qualities of a row group, as [`decode_quality`] returns them, however they are
    /// coded. Fetches the group's sequence and the quality table too if they are needed.
    pub fn quality(
        &mut self,
        group: usize,
        mut fetch: impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<(Vec<u32>, Vec<u8>)> {
        let coded = fetch(self.loc(group)?.stream_range(Stream::Quality))?;
        self.index.verify_stream(group, Stream::Quality, &coded)?;
        if !quality_needs_sequence(&coded) {
            return decode_quality(&coded);
        }
        let (lens, _, quals) = self.beside(group, &coded, &mut fetch)?;
        Ok((lens, quals))
    }

    /// The read lengths, bases and qualities of a row group: [`sequence`](Self::sequence)
    /// and [`quality`](Self::quality) for the work of one of them, where quality depends on
    /// sequence.
    #[allow(clippy::type_complexity)]
    pub fn sequence_and_quality(
        &mut self,
        group: usize,
        mut fetch: impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<(Vec<u32>, Vec<u8>, Vec<u8>)> {
        let coded = fetch(self.loc(group)?.stream_range(Stream::Quality))?;
        self.index.verify_stream(group, Stream::Quality, &coded)?;
        self.beside(group, &coded, &mut fetch)
    }

    /// The sequence of a row group, and its qualities, which are `coded`.
    #[allow(clippy::type_complexity)]
    fn beside(
        &mut self,
        group: usize,
        coded: &[u8],
        fetch: &mut impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<(Vec<u32>, Vec<u8>, Vec<u8>)> {
        let half = self.sequence_half(group, fetch, is_matched(coded))?;
        let (lens, mut bases, matches) = half;
        if !is_static(coded) {
            let quals = decode_quality_with_lens(coded, &lens, &bases)?.1;
            return Ok((lens, bases, quals));
        }
        if self.table.is_none() {
            self.table = Some(self.fetch_table(fetch)?);
        }
        let quals = decode_beside(coded, self.table.as_ref(), &lens, &mut bases, &matches)?;
        Ok((lens, bases, quals))
    }

    fn sequence_half(
        &mut self,
        group: usize,
        fetch: &mut impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
        matched: bool,
    ) -> SequenceHalf {
        let loc = self.loc(group)?;
        let coded = fetch(loc.stream_range(Stream::Sequence))?;
        self.index.verify_stream(group, Stream::Sequence, &coded)?;
        if coded.first() != Some(&SEQ_METHOD_SHARED) {
            let (lens, bases) = decode_sequence(&coded)?;
            let none = Matches::none(lens.len());
            return Ok((lens, bases, none));
        }
        let refs = BlockRefs::parse(&coded)?.0;
        self.prepare(loc.block_offset, &refs, fetch)?;
        let (rf, hist, literals) = self.at(&refs)?;
        let n = loc.read_count as usize;
        decode_slices(&coded, n, (rf, hist), literals, self.group, matched)
    }

    /// A whole row group, as [`decode_block_contents`] returns it, checked against the
    /// digests of what was compressed.
    pub fn block(
        &mut self,
        group: usize,
        mut fetch: impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<BlockContents> {
        let loc = self.loc(group)?;
        // Quality is the last stream.
        let start = loc.block_offset + FRAME_HEAD_LEN as u64;
        let end = loc.stream_range(Stream::Quality).end.max(start);
        let payload = fetch(start..end)?;
        let view = BlockView::parse(&payload)?;
        // Damaged quality can take minutes to decode to nothing of use.
        for (stream, coded) in [
            (Stream::Names, view.names),
            (Stream::Sequence, view.seq),
            (Stream::Quality, view.qual),
        ] {
            self.index.verify_stream(group, stream, coded)?;
        }
        if view.n_reads as u64 != u64::from(loc.read_count) {
            return Err(Error::Malformed(
                "footer and block disagree about the reads",
            ));
        }
        if is_static(view.qual) && self.table.is_none() {
            self.table = Some(self.fetch_table(&mut fetch)?);
        }
        if view.seq.first() != Some(&SEQ_METHOD_SHARED) {
            return decode_block_contents_with_table(&payload, self.table.as_ref());
        }
        let refs = BlockRefs::parse(view.seq)?.0;
        self.prepare(loc.block_offset, &refs, &mut fetch)?;
        let (rf, hist, literals) = self.at(&refs)?;
        let table = self.table.as_ref();
        let parts = decode_block_against(&view, (rf, hist), literals, self.group, table)?;
        Ok(BlockContents::from(parts))
    }

    /// The archive's quality table, from whichever copy is intact.
    fn fetch_table(
        &self,
        fetch: &mut impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<QualityTable> {
        let mut failed = Error::Malformed("the archive has no quality table");
        for range in self.index.quality_table_ranges().into_iter().flatten() {
            match self.index.decode_quality_table(&fetch(range)?) {
                // The index may not have seen the header, but this has.
                Ok(table) => return Ok(table.for_group(self.group as u8)),
                Err(e) => failed = e,
            }
        }
        Err(failed)
    }

    fn loc(&self, group: usize) -> Result<GroupLoc> {
        let loc = self.index.groups().get(group);
        loc.copied()
            .ok_or(Error::Malformed("row-group index out of range"))
    }

    /// Bring the reference and the literals to where a block at `offset` needs them.
    fn prepare(
        &mut self,
        offset: u64,
        refs: &BlockRefs,
        fetch: &mut impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<()> {
        let frames = self.index.frames();
        let before = frames.partition_point(|f| f.offset < offset);
        let changes = |f: &FrameLoc| f.kind != FrameKind::Literals as u8;
        if before < self.passed && frames[before..self.passed].iter().any(changes) {
            self.follower = Follower::new(self.limit);
            self.passed = 0;
        }
        for (i, f) in frames[..before].iter().enumerate().skip(self.passed) {
            if changes(f) {
                let applied = fetch_frame(f, i, fetch).and_then(|f| self.follower.apply(&f));
                if applied.is_err() {
                    // So that a failed fetch can be tried again.
                    self.follower = Follower::new(self.limit);
                    self.passed = 0;
                    return applied;
                }
            }
            self.passed = i + 1;
        }
        if self.literals.as_ref().is_none_or(|l| l.0 != refs.literals) {
            self.literals = None;
            let i = refs.literals as usize;
            let f = frames[..before]
                .get(i)
                .filter(|f| !changes(f))
                .ok_or(Error::Malformed("block's literal bases are missing"))?;
            let f = fetch_frame(f, i, fetch)?;
            let bases = f.literal_bases()? as usize;
            self.literals = Some((refs.literals, ChunkLiterals::decode(f.body(), bases)?));
        }
        Ok(())
    }

    /// What [`prepare`](Self::prepare) got ready.
    #[allow(clippy::type_complexity)]
    fn at(
        &self,
        refs: &BlockRefs,
    ) -> Result<(
        &fqxv_shortref::Reference,
        &fqxv_shortref::Histogram,
        &ChunkLiterals,
    )> {
        match (self.follower.at(refs.digest), &self.literals) {
            (Some((rf, hist)), Some((_, literals))) => Ok((rf, hist, literals)),
            _ => Err(Error::Malformed(
                "block belongs to another state of the reference",
            )),
        }
    }
}

/// Fetch and check frame `i`.
fn fetch_frame(
    f: &FrameLoc,
    i: usize,
    fetch: &mut impl FnMut(Range<u64>) -> io::Result<Vec<u8>>,
) -> Result<Frame> {
    let start = f.offset + FRAME_HEAD as u64;
    let payload = fetch(start..start + f.len)?;
    if payload.len() as u64 != f.len || !crc_holds(crc32c(&payload), f.crc) {
        return Err(Error::Corrupt {
            what: format!("reference frame {i}"),
        });
    }
    let frame = Frame::parse(payload)?;
    if frame.ordinal as usize != i || frame.kind as u8 != f.kind {
        return Err(Error::Malformed("reference frame missing or out of order"));
    }
    Ok(frame)
}
