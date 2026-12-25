//! Bases packed two bits each, 32 to a word.

use fqxv_dna::{NON_ACGT, SYM2BASE, code_strict};

/// Bases per word.
pub(crate) const WORD: usize = 32;

/// Four bases of a packed byte, as ASCII.
static UNPACK: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut i = 0;
    while i < 256 {
        let mut j = 0;
        while j < 4 {
            t[i][j] = SYM2BASE[(i >> (2 * j)) & 3];
            j += 1;
        }
        i += 1;
    }
    t
};

/// Mask covering the low `n` bases of a word.
#[inline]
pub(crate) fn low_bases(n: usize) -> u64 {
    if n >= WORD { !0 } else { (1 << (2 * n)) - 1 }
}

/// A growable sequence over A/C/G/T at two bits a base.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PackedSeq {
    /// Base `i` is at bits `2 * (i % 32)` of word `i / 32`. Bits past `len` in the
    /// last word are zero.
    words: Vec<u64>,
    len: usize,
}

impl PackedSeq {
    /// An empty sequence.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Pack ASCII bases. Anything but uppercase A/C/G/T becomes `A`.
    #[must_use]
    pub fn from_bases(bases: &[u8]) -> Self {
        let mut s = Self::new();
        s.extend_bases(bases);
        s
    }

    /// Number of bases.
    #[must_use]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the sequence is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Make room for `extra` more bases. Large sequences grow by a fifth at a time,
    /// because doubling a gigabyte is wasteful.
    fn reserve(&mut self, extra: usize) {
        let need = (self.len + extra).div_ceil(WORD);
        if need > self.words.capacity() {
            let grown = need.max(self.words.len() + self.words.len() / 5).max(128);
            self.words.reserve_exact(grown - self.words.len());
        }
    }

    /// Append the low `n` bases of `w`.
    #[inline]
    pub(crate) fn push_word(&mut self, w: u64, n: usize) {
        debug_assert!((1..=WORD).contains(&n));
        let w = w & low_bases(n);
        let at = self.len % WORD;
        if at == 0 {
            if self.words.len() == self.words.capacity() {
                self.reserve(n);
            }
            self.words.push(w);
        } else {
            if let Some(last) = self.words.last_mut() {
                *last |= w << (2 * at);
            }
            if at + n > WORD {
                if self.words.len() == self.words.capacity() {
                    self.reserve(n);
                }
                self.words.push(w >> (2 * (WORD - at)));
            }
        }
        self.len += n;
    }

    /// Append ASCII bases. Anything but uppercase A/C/G/T becomes `A`.
    pub fn extend_bases(&mut self, bases: &[u8]) {
        self.reserve(bases.len());
        for c in bases.chunks(WORD) {
            let w = c.iter().enumerate().fold(0u64, |w, (i, &b)| {
                let code = code_strict(b);
                w | u64::from(if code == NON_ACGT { 0 } else { code }) << (2 * i)
            });
            self.push_word(w, c.len());
        }
    }

    /// The 32 bases from `i`, padded with zeros past the end.
    #[inline]
    pub(crate) fn word(&self, i: usize) -> u64 {
        let (w, s) = (i / WORD, 2 * (i % WORD));
        let lo = self.words.get(w).copied().unwrap_or(0) >> s;
        if s == 0 {
            lo
        } else {
            lo | self.words.get(w + 1).copied().unwrap_or(0) << (64 - s)
        }
    }

    /// Hint base `i` into cache.
    #[inline]
    pub(crate) fn prefetch(&self, i: usize) {
        fqxv_range::prefetch(self.words.as_ptr().wrapping_add(i / WORD));
    }

    /// The 2-bit code of base `i`.
    ///
    /// # Panics
    /// If `i` is out of range.
    #[inline]
    #[must_use]
    pub fn code(&self, i: usize) -> u8 {
        assert!(i < self.len, "base {i} out of {}", self.len);
        (self.words[i / WORD] >> (2 * (i % WORD)) & 3) as u8
    }

    /// Replace base `i` by the base with 2-bit code `code`.
    ///
    /// # Panics
    /// If `i` is out of range.
    pub fn set_code(&mut self, i: usize, code: u8) {
        assert!(i < self.len, "base {i} out of {}", self.len);
        let s = 2 * (i % WORD);
        let w = &mut self.words[i / WORD];
        *w = *w & !(3 << s) | u64::from(code & 3) << s;
    }

    /// Shorten to `n` bases. Does nothing if the sequence is already that short.
    pub fn truncate(&mut self, n: usize) {
        if n >= self.len {
            return;
        }
        self.len = n;
        self.words.truncate(n.div_ceil(WORD));
        if !n.is_multiple_of(WORD)
            && let Some(last) = self.words.last_mut()
        {
            *last &= low_bases(n % WORD);
        }
    }

    /// Append bases `start..start + n` as ASCII to `out`.
    ///
    /// # Panics
    /// If the range runs past the end.
    #[inline]
    pub fn unpack_into(&self, start: usize, n: usize, out: &mut Vec<u8>) {
        assert!(
            start.checked_add(n).is_some_and(|e| e <= self.len),
            "range past the end of a packed sequence"
        );
        out.reserve(n + WORD);
        let end = out.len() + n;
        let mut i = start;
        while out.len() < end {
            for b in self.word(i).to_le_bytes() {
                out.extend_from_slice(&UNPACK[b as usize]);
            }
            i += WORD;
        }
        out.truncate(end);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn bases(max: usize) -> impl Strategy<Value = Vec<u8>> {
        proptest::collection::vec(prop::sample::select(&b"ACGT"[..]), 0..max)
    }

    fn unpack(p: &PackedSeq) -> Vec<u8> {
        let mut v = Vec::new();
        p.unpack_into(0, p.len(), &mut v);
        v
    }

    proptest! {
        #[test]
        fn matches_a_byte_vector(parts in proptest::collection::vec(bases(100), 0..6), cut: u16) {
            let mut p = PackedSeq::new();
            let mut v = Vec::new();
            for x in &parts {
                p.extend_bases(x);
                v.extend_from_slice(x);
            }
            prop_assert_eq!(unpack(&p), v.clone());
            for i in 0..v.len() {
                prop_assert_eq!(SYM2BASE[p.code(i) as usize], v[i]);
            }
            let cut = cut as usize % (v.len() + 1);
            p.truncate(cut);
            p.extend_bases(b"GATTACA");
            v.truncate(cut);
            v.extend_from_slice(b"GATTACA");
            prop_assert_eq!(&unpack(&p), &v);
            prop_assert_eq!(p, PackedSeq::from_bases(&v));
        }

        #[test]
        fn set_code_changes_one_base(s in bases(80).prop_filter("nonempty", |s| !s.is_empty()), i: usize, c in 0u8..4) {
            let i = i % s.len();
            let mut p = PackedSeq::from_bases(&s);
            p.set_code(i, c);
            let mut v = s.clone();
            v[i] = SYM2BASE[c as usize];
            prop_assert_eq!(p, PackedSeq::from_bases(&v));
        }
    }

    #[test]
    fn other_bytes_pack_as_a() {
        assert_eq!(unpack(&PackedSeq::from_bases(b"NaR.T")), b"AAAAT");
    }
}
