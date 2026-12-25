//! Following the encoder's reference.

use crate::bases::decode_parts;
use crate::copies::{Target, decode};
use crate::histogram::Histogram;
use crate::packed::PackedSeq;
use crate::patch;
use crate::reference::{MAX_REFERENCE, Reference};
use crate::slice::Literals;
use crate::{ByteReader, Error, Result};

/// The decoder's copy of the shared reference. Give it every
/// [`EncodedChunk::extend`](crate::EncodedChunk::extend) and every rewrite in the
/// order they were written.
///
/// It does not check that a piece belongs where it is given: applying one out of order
/// may fail, or may leave a wrong reference. The caller must rule that out.
#[derive(Debug)]
pub struct ReferenceDecoder {
    rf: Reference,
    max: usize,
    /// Set while a piece is being applied, and left so if that fails.
    broken: bool,
}

impl ReferenceDecoder {
    /// An empty reference that may grow to `max` bases, padding included. A stream that
    /// needs a longer one is refused before memory is allocated for it.
    #[must_use]
    pub fn new(max: usize) -> Self {
        ReferenceDecoder {
            rf: Reference::new(),
            max: max.min(MAX_REFERENCE),
            broken: false,
        }
    }

    /// The reference as it stands.
    #[must_use]
    pub fn reference(&self) -> &Reference {
        &self.rf
    }

    fn start(&mut self) -> Result<()> {
        if self.broken {
            return Err(Error::Malformed("an earlier reference frame was damaged"));
        }
        self.broken = true;
        Ok(())
    }

    /// Read a count of new bases that may be added to `len`.
    fn new_bases(&self, r: &mut ByteReader<'_>, len: usize) -> Result<usize> {
        let n = r.varint()?;
        if n > (self.max.saturating_sub(len)) as u64 {
            return Err(Error::ReferenceLimit {
                needed: n.saturating_add(len as u64),
                limit: self.max as u64,
            });
        }
        Ok(n as usize)
    }

    /// Apply what a chunk adds to the reference, and return its histogram.
    ///
    /// # Errors
    /// If the data is damaged or the reference would exceed its limit. The reference
    /// is unusable afterwards, and every later call fails.
    pub fn extend(&mut self, src: &[u8]) -> Result<Histogram> {
        self.start()?;
        let mut r = ByteReader::new(src);
        patch::decode_onto(r.take_stream()?, &mut self.rf)?;
        let n = self.new_bases(&mut r, self.rf.len())?;
        self.rf.open();
        decode(&mut r, Target::Extend(&mut self.rf.seq), n)?;
        self.rf.close();
        let hist = Histogram::decode(r.rest(), &self.rf)?;
        self.broken = false;
        Ok(hist)
    }

    /// Replace the reference by a rewrite of it.
    ///
    /// # Errors
    /// As for [`extend`](Self::extend).
    pub fn rewrite(&mut self, src: &[u8]) -> Result<()> {
        self.start()?;
        let mut r = ByteReader::new(src);
        let mut new = Reference::new();
        let n = self.new_bases(&mut r, new.len())?;
        new.open();
        decode(&mut r, Target::Rewrite(&mut new.seq, &self.rf), n)?;
        new.close();
        if !r.rest().is_empty() {
            return Err(Error::Malformed("bytes after a reference rewrite"));
        }
        self.rf = new;
        self.broken = false;
        Ok(())
    }
}

/// The bases of one chunk's literal reads.
#[derive(Debug)]
pub struct ChunkLiterals {
    seq: PackedSeq,
    /// Where each slice's bases end.
    ends: Vec<usize>,
}

impl ChunkLiterals {
    /// Decode what [`ChunkBases::encode`](crate::ChunkBases::encode) wrote, refusing
    /// more than `max_bases` bases.
    ///
    /// # Errors
    /// If the data is damaged or holds too many bases.
    pub fn decode(src: &[u8], max_bases: usize) -> Result<Self> {
        let mut r = ByteReader::new(src);
        let ends = Self::ends(&mut r, max_bases)?;
        let seq = decode_parts(&mut r, ends.last().copied().unwrap_or(0))?;
        if !r.rest().is_empty() {
            return Err(Error::Malformed("bytes after literal bases"));
        }
        Ok(ChunkLiterals { seq, ends })
    }

    /// How many bases `src` holds, without decoding them.
    ///
    /// # Errors
    /// If the counts are damaged or sum to more than `max_bases`.
    pub fn count(src: &[u8], max_bases: usize) -> Result<usize> {
        let ends = Self::ends(&mut ByteReader::new(src), max_bases)?;
        Ok(ends.last().copied().unwrap_or(0))
    }

    /// Read where each slice's bases end.
    fn ends(r: &mut ByteReader<'_>, max_bases: usize) -> Result<Vec<usize>> {
        let mut ends = Vec::new();
        let mut total = 0usize;
        // Each count takes a byte or more, so the input bounds the list.
        for _ in 0..r.varint()? {
            total = usize::try_from(r.varint()?)
                .ok()
                .and_then(|n| total.checked_add(n))
                .filter(|&t| t <= max_bases)
                .ok_or(Error::Malformed("more literal bases than expected"))?;
            ends.push(total);
        }
        Ok(ends)
    }

    /// Number of slices.
    #[must_use]
    pub fn slices(&self) -> usize {
        self.ends.len()
    }

    /// The literals of slice `i` of the chunk, counting through its blocks.
    ///
    /// # Errors
    /// If there is no such slice.
    pub fn slice(&self, i: usize) -> Result<Literals<'_>> {
        let end = *self
            .ends
            .get(i)
            .ok_or(Error::Malformed("no literals for this slice"))?;
        let start = if i > 0 { self.ends[i - 1] } else { 0 };
        Literals::new(&self.seq, start..end)
    }
}
