//! The shared reference: assembled sequence between two runs of padding.

use crate::packed::PackedSeq;
use crate::{Error, Result};

/// Bases of `A` before the first and after the last contig. A read may overhang the
/// end of the assembled sequence by up to this much, so placements near the ends
/// need no special case.
pub const PAD: usize = 1024;

/// Longest reference, padding included. Positions are 32-bit.
pub const MAX_REFERENCE: usize = u32::MAX as usize;

/// The reference reads are coded against. Positions count from the start of the
/// leading padding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    pub(crate) seq: PackedSeq,
    /// PROTOTYPE: sites where the sample has two bases.
    pub(crate) marks: Option<std::sync::Arc<Marks>>,
}

/// Sites in order of position, and the base besides the reference's.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Marks {
    pub(crate) sites: Vec<(u32, u8)>,
    /// The first site at or past each multiple of 256.
    first: Vec<u32>,
}

impl Marks {
    pub(crate) fn new(sites: Vec<(u32, u8)>, len: usize) -> Self {
        let mut k = 0;
        let first = (0..(len >> 8) + 2)
            .map(|b| {
                while k < sites.len() && (sites[k].0 >> 8) < b as u32 {
                    k += 1;
                }
                k as u32
            })
            .collect();
        Marks { sites, first }
    }

    /// The sites in `lo..hi`.
    #[inline]
    pub(crate) fn within(&self, lo: usize, hi: usize) -> &[(u32, u8)] {
        let mut a = self
            .first
            .get(lo >> 8)
            .map_or(self.sites.len(), |&k| k as usize);
        while a < self.sites.len() && (self.sites[a].0 as usize) < lo {
            a += 1;
        }
        let mut b = a;
        while b < self.sites.len() && (self.sites[b].0 as usize) < hi {
            b += 1;
        }
        &self.sites[a..b]
    }
}

impl Default for Reference {
    fn default() -> Self {
        Self::new()
    }
}

impl Reference {
    /// A reference holding no sequence.
    #[must_use]
    pub fn new() -> Self {
        let mut seq = PackedSeq::new();
        seq.extend_bases(&[b'A'; 2 * PAD]);
        Reference { seq, marks: None }
    }

    /// A reference holding `bases`. Anything but uppercase A/C/G/T becomes `A`.
    ///
    /// # Errors
    /// If the result would be longer than [`MAX_REFERENCE`].
    pub fn from_bases(bases: &[u8]) -> Result<Self> {
        if bases.len() > MAX_REFERENCE - 2 * PAD {
            return Err(Error::ReferenceTooLong);
        }
        let mut r = Self::new();
        r.open();
        r.seq.extend_bases(bases);
        r.close();
        Ok(r)
    }

    /// Length in bases, padding included.
    #[must_use]
    #[allow(clippy::len_without_is_empty)] // never empty: the padding is always there
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// End of the assembled sequence, where the trailing padding starts.
    #[must_use]
    pub fn end(&self) -> usize {
        self.seq.len() - PAD
    }

    /// Drop the trailing padding so sequence can be appended. Pair with
    /// [`close`](Self::close).
    pub(crate) fn open(&mut self) {
        self.seq.truncate(self.seq.len() - PAD);
    }

    /// Restore the trailing padding.
    pub(crate) fn close(&mut self) {
        self.seq.extend_bases(&[b'A'; PAD]);
    }

    /// Whether a read of `len` bases placed at `pos` lies inside the reference.
    #[inline]
    pub(crate) fn holds(&self, pos: i64, len: usize) -> bool {
        usize::try_from(pos)
            .ok()
            .and_then(|p| p.checked_add(len))
            .is_some_and(|e| e <= self.len())
    }
}
