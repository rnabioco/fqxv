//! Following the encoder's reference.

use crate::bases::decode_parts;
use crate::copies::{Target, Uncopied, decode};
use crate::histogram::Histogram;
use crate::packed::PackedSeq;
use crate::patch;
use crate::reference::{MAX_REFERENCE, Reference};
use crate::slice::Literals;
use crate::{ByteReader, Error, Result};

/// What of an extension or a rewrite can be decoded without the reference it is for,
/// which is most of the work. It can be done well before the piece is applied.
#[derive(Debug)]
pub struct Ahead(Uncopied);

/// How much a piece adds to a reference, as it states itself.
#[derive(Debug, Clone, Copy)]
pub struct Added {
    /// Bases of new sequence.
    pub bases: u64,
    /// Those of them that [`Ahead::decode`] would decode.
    pub ahead: u64,
}

impl Ahead {
    /// Get past what precedes the new sequence, and read its length.
    fn start(src: &[u8], rewrite: bool) -> Result<(ByteReader<'_>, u64)> {
        let mut r = ByteReader::new(src);
        if !rewrite {
            r.take_stream()?; // patches
        }
        let n = r.varint()?;
        Ok((r, n))
    }

    /// Read how much `src` adds, decoding nothing. `rewrite` says which kind it is.
    ///
    /// # Errors
    /// If the data is damaged.
    pub fn size(src: &[u8], rewrite: bool) -> Result<Added> {
        let (mut r, bases) = Self::start(src, rewrite)?;
        r.take_stream()?;
        let ahead = r.varint()?;
        Ok(Added { bases, ahead })
    }

    /// Decode what can be. The caller must have found the result of [`Ahead::size`]
    /// acceptable, since it decides how much memory this takes.
    ///
    /// # Errors
    /// If the data is damaged.
    pub fn decode(src: &[u8], rewrite: bool) -> Result<Self> {
        let (mut r, n) = Self::start(src, rewrite)?;
        let n = usize::try_from(n).map_err(|_| Error::Malformed("bad reference tokens"))?;
        Uncopied::decode(&mut r, n).map(Ahead)
    }
}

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
            rf: crate::external::get().map_or_else(Reference::new, |e| e.rf.clone()),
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
        self.extend_with(src, None)
    }

    /// [`extend`](Self::extend), given what [`Ahead::decode`] made of `src`.
    ///
    /// # Errors
    /// As for [`extend`](Self::extend).
    pub fn extend_with(&mut self, src: &[u8], ahead: Option<Ahead>) -> Result<Histogram> {
        self.start()?;
        let mut r = ByteReader::new(src);
        patch::decode_onto(r.take_stream()?, &mut self.rf)?;
        let n = self.new_bases(&mut r, self.rf.len())?;
        self.rf.open();
        decode(
            &mut r,
            Target::Extend(&mut self.rf.seq),
            n,
            ahead.map(|a| a.0),
        )?;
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
        self.rewrite_with(src, None)
    }

    /// [`rewrite`](Self::rewrite), given what [`Ahead::decode`] made of `src`.
    ///
    /// # Errors
    /// As for [`extend`](Self::extend).
    pub fn rewrite_with(&mut self, src: &[u8], ahead: Option<Ahead>) -> Result<()> {
        self.start()?;
        let mut r = ByteReader::new(src);
        let mut new = Reference::new();
        let n = self.new_bases(&mut r, new.len())?;
        new.open();
        decode(
            &mut r,
            Target::Rewrite(&mut new.seq, &self.rf),
            n,
            ahead.map(|a| a.0),
        )?;
        new.close();
        if !r.rest().is_empty() {
            let sites = patch::decode_list(r.rest(), new.end())?;
            new.marks = Some(crate::reference::Marks::new(sites, new.len()).into());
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
