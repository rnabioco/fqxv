//! Bases packed two bits each, 32 to a word.

use fqxv_dna::{NON_ACGT, SYM2BASE, code_strict};
use rayon::prelude::*;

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

/// Reverse complement of the low `n` bases of `w`, in the low `n` bases.
#[inline]
pub(crate) fn revcomp_word(w: u64, n: usize) -> u64 {
    debug_assert!((1..=WORD).contains(&n));
    let mut x = (!w).swap_bytes();
    x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
    x >> (2 * (WORD - n))
}

/// Up to 32 ASCII bases as a word. Anything but uppercase A/C/G/T becomes `A`.
#[inline]
fn pack(bases: &[u8]) -> u64 {
    bases.iter().enumerate().fold(0u64, |w, (i, &b)| {
        let code = code_strict(b);
        w | u64::from(if code == NON_ACGT { 0 } else { code }) << (2 * i)
    })
}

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

    /// [`from_bases`](Self::from_bases), by many threads.
    #[must_use]
    pub fn from_bases_parallel(bases: &[u8]) -> Self {
        let mut s = Self::new();
        s.extend_all(&[bases]);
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
            self.push_word(pack(c), c.len());
        }
    }

    /// [`extend_bases`](Self::extend_bases) for each of `seqs` in order, packed by many
    /// threads.
    pub(crate) fn extend_all(&mut self, seqs: &[&[u8]]) {
        /// Words filled by one task.
        const PIECE: usize = 1 << 15;
        // Where each starts, with the first moved back to the start of a word.
        let lead = self.len % WORD;
        let mut starts = Vec::with_capacity(seqs.len() + 1);
        let mut end = lead;
        for s in seqs {
            starts.push(end);
            end += s.len();
        }
        self.reserve(end - lead);
        let first = self.len / WORD;
        let kept = self.words.get(first).copied().unwrap_or(0);
        self.len += end - lead;
        self.words.resize(self.len.div_ceil(WORD), 0);
        self.words[first..]
            .par_chunks_mut(PIECE)
            .enumerate()
            .for_each(|(k, words)| {
                let from = k * PIECE * WORD;
                let (mut at, to) = (from.max(lead), (from + words.len() * WORD).min(end));
                // The last that starts at or before `at`. Empty ones are stepped over.
                let mut i = starts.partition_point(|&s| s <= at).max(1) - 1;
                while at < to {
                    let mut rest = &seqs[i][at - starts[i]..];
                    rest = &rest[..rest.len().min(to - at)];
                    while !rest.is_empty() {
                        let room = WORD - at % WORD;
                        let (c, left) = rest.split_at(rest.len().min(room));
                        words[(at - from) / WORD] |= pack(c) << (2 * (at % WORD));
                        at += c.len();
                        rest = left;
                    }
                    i += 1;
                }
            });
        if let Some(w) = self.words.get_mut(first) {
            *w |= kept;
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

    /// Append bases `start..start + n` of `from`.
    ///
    /// The caller checks that the range lies inside `from`.
    pub(crate) fn extend_from(&mut self, from: &Self, start: usize, n: usize) {
        debug_assert!(start + n <= from.len);
        let mut done = 0;
        while done < n {
            let k = (n - done).min(WORD);
            self.push_word(from.word(start + done), k);
            done += k;
        }
    }

    /// Append `n` bases of this sequence from `start` on, which may run into the
    /// bases being appended. The caller checks that `start < len`.
    pub(crate) fn extend_from_self(&mut self, start: usize, n: usize) {
        debug_assert!(start < self.len);
        let mut done = 0;
        while done < n {
            let k = (n - done).min(WORD).min(self.len - (start + done));
            self.push_word(self.word(start + done), k);
            done += k;
        }
    }

    /// The reverse complement of the `n` bases of this sequence that end with base
    /// `last`. The caller checks that they exist.
    #[inline]
    pub(crate) fn revcomp_ending(&self, last: usize, n: usize) -> u64 {
        debug_assert!(last < self.len && n <= last + 1);
        revcomp_word(self.word(last + 1 - n), n)
    }

    /// Length of the common prefix, up to `max`, of this sequence from `i` and `o`
    /// from `j`.
    #[inline]
    pub(crate) fn common_prefix(&self, i: usize, o: &Self, j: usize, max: usize) -> usize {
        let mut n = 0;
        while n < max {
            let same = (self.word(i + n) ^ o.word(j + n)).trailing_zeros() as usize / 2;
            n += same;
            if same < WORD {
                break;
            }
        }
        n.min(max)
    }

    /// Length of the common prefix, up to `max`, of this sequence from `i` and the
    /// reverse complement of `o` read backwards from base `j`. `max` is at most
    /// `j + 1`.
    #[inline]
    pub(crate) fn common_prefix_rc(&self, i: usize, o: &Self, j: usize, max: usize) -> usize {
        debug_assert!(max <= j + 1);
        let mut n = 0;
        while n < max {
            let k = (max - n).min(WORD);
            let x = self.word(i + n) ^ o.revcomp_ending(j - n, k);
            let same = (x.trailing_zeros() as usize / 2).min(k);
            n += same;
            if same < k {
                break;
            }
        }
        n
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
    use fqxv_dna::revcomp;
    use proptest::prelude::*;

    fn bases(max: usize) -> impl Strategy<Value = Vec<u8>> {
        proptest::collection::vec(prop::sample::select(&b"ACGT"[..]), 0..max)
    }

    fn unpack(p: &PackedSeq) -> Vec<u8> {
        let mut v = Vec::new();
        p.unpack_into(0, p.len(), &mut v);
        v
    }

    #[test]
    fn many_at_once_equal_one_after_another() {
        // Long enough for more than one task, and empty ones where they may matter.
        let long = b"ACGTTGCAGGTCA".repeat(100_000);
        for lead in [0, 1, 31, 32, 45] {
            for seqs in [
                &[][..],
                &[&b""[..]],
                &[b"", b"ACG", b"", b"", &long, b"T", &long[5..], b""],
            ] {
                let mut one = PackedSeq::from_bases(&long[..lead]);
                let mut all = one.clone();
                seqs.iter().for_each(|s| one.extend_bases(s));
                all.extend_all(seqs);
                assert!(one == all, "{lead} {}", seqs.len());
            }
        }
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
        fn revcomp_word_matches_bytes(s in bases(33).prop_filter("nonempty", |s| !s.is_empty())) {
            let w = PackedSeq::from_bases(&s).word(0);
            let r = PackedSeq::from_bases(&revcomp(&s)).word(0);
            prop_assert_eq!(revcomp_word(w, s.len()), r);
        }

        #[test]
        fn copies_match_bytes(s in bases(200).prop_filter("nonempty", |s| !s.is_empty()), a: usize, n in 0usize..300) {
            let a = a % s.len();
            let from = PackedSeq::from_bases(&s);
            let k = n.min(s.len() - a);
            let mut p = PackedSeq::from_bases(b"ACG");
            p.extend_from(&from, a, k);
            prop_assert_eq!(unpack(&p), [b"ACG", &s[a..a + k]].concat());
            let (mut p, mut v) = (from, s);
            p.extend_from_self(a, n);
            for i in 0..n {
                v.push(v[a + i]);
            }
            prop_assert_eq!(unpack(&p), v);
        }

        #[test]
        fn common_prefixes_match_bytes(
            s in bases(150).prop_filter("nonempty", |s| !s.is_empty()), i: usize, edit: usize,
        ) {
            let i = i % s.len();
            let n = s.len() - i;
            let mut t = s[i..].to_vec();
            let e = edit % (2 * n);
            if e < n {
                t[e] = crate::align::complement(t[e]);
            }
            let (p, q) = (PackedSeq::from_bases(&s), PackedSeq::from_bases(&t));
            prop_assert_eq!(p.common_prefix(i, &q, 0, n), e.min(n));
            let q = PackedSeq::from_bases(&revcomp(&t));
            prop_assert_eq!(p.common_prefix_rc(i, &q, n - 1, n), e.min(n));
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
