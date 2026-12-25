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
        Reference { seq }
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
