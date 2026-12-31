//! A batch of reads in file order, normalized for mapping.

use std::ops::Range;
use std::sync::Arc;

use fqxv_bytes::{read_varint, write_varint};
use rayon::prelude::*;

use crate::align::mates;
use crate::tail::{Tails, Templates};
use crate::{Error, MAX_GROUP, Result};

/// Bases normalized per task.
const PIECE: usize = 1 << 20;

/// A member of the spots whose reads are shorter than this on average is short.
const SHORT_MEMBER: u64 = 32;

/// Where each read starts.
#[derive(Debug)]
enum Offsets {
    Fixed(usize),
    /// One more entry than there are reads.
    Variable(Vec<u64>),
}

/// Reads grouped into spots of one to four.
///
/// Sequence is held as uppercase A/C/G/T/N. Lowercase runs and other bytes, which
/// are rare, are kept on the side so that decoding restores them exactly.
#[derive(Debug)]
pub struct Reads {
    seq: Vec<u8>,
    offsets: Offsets,
    n: usize,
    group: usize,
    /// Which members of a spot are tags, as a bit each. See [`tags_of`].
    tags: u8,
    odd: Odd,
    /// Where inserts end, if some reads run past theirs.
    pub(crate) tails: Option<Tails>,
    /// Bases before the insert in each member's reads. See [`Templates::heads`].
    pub(crate) heads: [u8; MAX_GROUP],
}

/// The bytes of a read set that are not uppercase A/C/G/T/N.
#[derive(Debug, Default)]
struct Odd {
    /// Runs of lowercase letters, `(start, length)`, in order.
    lower: Vec<(u64, u64)>,
    /// Bytes other than A/C/G/T/N once uppercased, `offset << 8 | byte`, in order.
    other: Vec<u64>,
}

impl Reads {
    /// Take a batch of reads laid end to end in `seq`. Reads `i * group ..
    /// (i + 1) * group` make up spot `i`.
    ///
    /// # Errors
    /// If `group` is not 1 to 4, the read count is not a multiple of it, or the
    /// lengths do not sum to `seq.len()`.
    pub fn new(mut seq: Vec<u8>, lens: &[u32], group: usize) -> Result<Self> {
        if !(1..=MAX_GROUP).contains(&group) || !lens.len().is_multiple_of(group) {
            return Err(Error::Input("reads do not form whole spots of one to four"));
        }
        if lens.iter().map(|&l| u64::from(l)).sum::<u64>() != seq.len() as u64 {
            return Err(Error::Input(
                "read lengths do not sum to the sequence length",
            ));
        }
        let offsets = match lens.first() {
            Some(&l) if lens.iter().any(|&x| x != l) => {
                let mut v = Vec::with_capacity(lens.len() + 1);
                let mut at = 0u64;
                v.push(0);
                for &l in lens {
                    at += u64::from(l);
                    v.push(at);
                }
                Offsets::Variable(v)
            }
            first => Offsets::Fixed(first.map_or(0, |&l| l as usize)),
        };
        let tags = tags_of(lens, group);
        let odd = normalize(&mut seq);
        Ok(Reads {
            seq,
            offsets,
            n: lens.len(),
            group,
            tags,
            odd,
            tails: None,
            heads: [0; MAX_GROUP],
        })
    }

    /// Number of reads.
    #[must_use]
    pub fn len(&self) -> usize {
        self.n
    }

    /// Whether there are no reads.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Reads per spot.
    #[must_use]
    pub fn group(&self) -> usize {
        self.group
    }

    /// Number of spots.
    #[must_use]
    pub fn spots(&self) -> usize {
        self.n / self.group
    }

    /// Total bases.
    #[must_use]
    pub fn bases(&self) -> usize {
        self.seq.len()
    }

    /// Which members of a spot are tags, bit `j` for member `j`.
    pub(crate) fn tags(&self) -> u8 {
        self.tags
    }

    /// Whether read `i` belongs to a tag member: it is coded as a literal and never
    /// enters the reference.
    #[inline]
    pub(crate) fn is_tag(&self, i: usize) -> bool {
        self.tags >> (i % self.group) & 1 != 0
    }

    fn span(&self, reads: Range<usize>) -> Range<usize> {
        match &self.offsets {
            Offsets::Fixed(l) => reads.start * l..reads.end * l,
            Offsets::Variable(v) => v[reads.start] as usize..v[reads.end] as usize,
        }
    }

    /// Which bases of the batch belong to the given spots.
    ///
    /// # Panics
    /// If the range is out of bounds.
    #[must_use]
    pub fn span_of(&self, spots: Range<usize>) -> Range<usize> {
        self.span(spots.start * self.group..spots.end * self.group)
    }

    /// The lengths of the given spots' reads.
    ///
    /// # Panics
    /// If there is no such spot.
    #[must_use]
    pub fn lens_of(&self, spots: &[u32]) -> Vec<u32> {
        let g = self.group;
        let lens = spots.iter().flat_map(|&i| {
            let first = i as usize * g;
            (first..first + g).map(|r| self.raw(r).len() as u32)
        });
        lens.collect()
    }

    /// Normalized bases of read `i`, all of them.
    ///
    /// # Panics
    /// If `i` is out of range.
    #[inline]
    pub(crate) fn raw(&self, i: usize) -> &[u8] {
        &self.seq[self.span(i..i + 1)]
    }

    /// Read `i` from the start of its insert, with any tail.
    #[inline]
    pub(crate) fn whole(&self, i: usize) -> &[u8] {
        let s = self.raw(i);
        &s[usize::from(self.heads[i % self.group]).min(s.len())..]
    }

    /// The insert of read `i`: what is placed on the reference, and all of the read unless
    /// something was found around it.
    #[inline]
    pub(crate) fn read(&self, i: usize) -> &[u8] {
        let s = self.whole(i);
        match &self.tails {
            Some(t) if t.cuts[i] != Tails::NONE => &s[..usize::from(t.cuts[i])],
            _ => s,
        }
    }

    /// Which reads of a spot are mates.
    #[inline]
    pub(crate) fn pair(&self, spot: usize) -> Option<(usize, usize)> {
        let mut lens = [0; MAX_GROUP];
        for (j, l) in lens[..self.group].iter_mut().enumerate() {
            *l = self.raw(spot * self.group + j).len();
        }
        mates(&lens[..self.group])
    }

    /// If both mates of a spot run past an insert of one length, their places in the spot
    /// and that length.
    #[inline]
    pub(crate) fn mirrored(&self, spot: usize) -> Option<(usize, usize, usize)> {
        let t = self.tails.as_ref()?;
        let (a, b) = self.pair(spot)?;
        let cut = |j: usize| t.cuts[spot * self.group + j];
        (cut(a) != Tails::NONE && cut(a) == cut(b)).then(|| (a, b, usize::from(cut(a))))
    }

    /// What the reads are coded by besides the reference.
    pub(crate) fn templates(&self) -> Option<Arc<Templates>> {
        self.tails.as_ref().map(|t| Arc::clone(&t.templates))
    }

    /// The bases of the given spots as they were passed in.
    ///
    /// # Panics
    /// If the range is out of bounds.
    #[must_use]
    pub fn original(&self, spots: Range<usize>) -> Vec<u8> {
        let span = self.span(spots.start * self.group..spots.end * self.group);
        let mut seq = self.seq[span.clone()].to_vec();
        let (lo, hi) = (span.start as u64, span.end as u64);
        let a = self.odd.other.partition_point(|&x| x >> 8 < lo);
        for &x in self.odd.other[a..].iter().take_while(|&&x| x >> 8 < hi) {
            seq[((x >> 8) - lo) as usize] = x as u8;
        }
        let a = self.odd.lower.partition_point(|&(s, n)| s + n <= lo);
        for &(s, n) in self.odd.lower[a..].iter().take_while(|&&(s, _)| s < hi) {
            let run = (s.max(lo) - lo) as usize..((s + n).min(hi) - lo) as usize;
            seq[run].make_ascii_lowercase();
        }
        seq
    }

    /// The bases of the given spots as they were passed in, end to end, and the lengths of
    /// their reads.
    ///
    /// # Panics
    /// If there is no such spot.
    #[must_use]
    pub fn gather(&self, spots: &[u32]) -> (Vec<u8>, Vec<u32>) {
        let plain = self.odd.lower.is_empty() && self.odd.other.is_empty();
        let lens = self.lens_of(spots);
        let mut seq = Vec::with_capacity(lens.iter().map(|&l| l as usize).sum());
        for &i in spots {
            let spot = i as usize..i as usize + 1;
            if plain {
                seq.extend_from_slice(&self.seq[self.span_of(spot)]);
            } else {
                seq.extend_from_slice(&self.original(spot));
            }
        }
        (seq, lens)
    }

    /// Serialize the odd bytes of the given spots, relative to their first base.
    /// Empty when there are none.
    pub(crate) fn write_odd(&self, spots: Range<usize>, out: &mut Vec<u8>) {
        let span = self.span(spots.start * self.group..spots.end * self.group);
        let (lo, hi) = (span.start as u64, span.end as u64);
        let a = self.odd.lower.partition_point(|&(s, n)| s + n <= lo);
        let b = self.odd.lower.partition_point(|&(s, _)| s < hi);
        let c = self.odd.other.partition_point(|&x| x >> 8 < lo);
        let d = self.odd.other.partition_point(|&x| x >> 8 < hi);
        if a == b && c == d {
            return;
        }
        let mut at = lo;
        write_varint(out, (b - a) as u64);
        for &(s, n) in &self.odd.lower[a..b] {
            let (s, e) = (s.max(lo), (s + n).min(hi));
            write_varint(out, s - at);
            write_varint(out, e - s);
            at = e;
        }
        let mut at = lo;
        write_varint(out, (d - c) as u64);
        for &x in &self.odd.other[c..d] {
            write_varint(out, (x >> 8) - at);
            out.push(x as u8);
            at = x >> 8;
        }
    }
}

/// Restore the odd bytes written by [`Reads::write_odd`] into decoded sequence.
pub(crate) fn apply_odd(mut src: &[u8], seq: &mut [u8]) -> Result<()> {
    const BAD: Error = Error::Malformed("bad exception list");
    if src.is_empty() {
        return Ok(());
    }
    fn varint(src: &mut &[u8]) -> Result<usize> {
        let mut p = 0;
        let v = read_varint(src, &mut p).ok_or(BAD)?;
        *src = &src[p..];
        usize::try_from(v).map_err(|_| BAD)
    }
    // Lowercasing comes last, so find the end of its list first.
    let runs = src;
    for _ in 0..varint(&mut src)? {
        varint(&mut src)?;
        varint(&mut src)?;
    }
    let mut at = 0usize;
    for _ in 0..varint(&mut src)? {
        at = at.checked_add(varint(&mut src)?).ok_or(BAD)?;
        let (&b, rest) = src.split_first().ok_or(BAD)?;
        src = rest;
        *seq.get_mut(at).ok_or(BAD)? = b;
    }
    if !src.is_empty() {
        return Err(BAD);
    }
    let mut src = runs;
    let mut at = 0usize;
    for _ in 0..varint(&mut src)? {
        let start = at.checked_add(varint(&mut src)?).ok_or(BAD)?;
        at = start.checked_add(varint(&mut src)?).ok_or(BAD)?;
        seq.get_mut(start..at).ok_or(BAD)?.make_ascii_lowercase();
    }
    Ok(())
}

/// The members that hold tags, such as the barcode and UMI read of a 10x pair, rather
/// than sequence: those whose reads are short on average while another member's are
/// not. Tags differ from spot to spot and from any genome, so placing them costs more
/// than their bases, and adding them to the reference grows it for nothing. Where every
/// member is short, as in a 2x25 library, none is a tag.
///
/// It is decided for a member over the whole batch, not for each read, so that a mate
/// trimmed short is still placed beside its partner.
fn tags_of(lens: &[u32], group: usize) -> u8 {
    let mut bases = [0u64; MAX_GROUP];
    for spot in lens.chunks_exact(group) {
        for (sum, &l) in bases.iter_mut().zip(spot) {
            *sum += u64::from(l);
        }
    }
    let limit = SHORT_MEMBER * (lens.len() / group) as u64;
    let short = (0..group).filter(|&j| bases[j] < limit);
    let short = short.fold(0u8, |mask, j| mask | 1 << j);
    if short.count_ones() as usize == group {
        0
    } else {
        short
    }
}

/// Uppercase `seq` and replace anything but A/C/G/T/N by N, returning what is
/// needed to undo it.
fn normalize(seq: &mut [u8]) -> Odd {
    let pieces: Vec<Odd> = seq
        .par_chunks_mut(PIECE)
        .enumerate()
        .map(|(k, piece)| {
            let mut odd = Odd::default();
            if piece
                .iter()
                .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
            {
                return odd;
            }
            for (i, b) in piece.iter_mut().enumerate() {
                let at = (k * PIECE + i) as u64;
                if b.is_ascii_lowercase() {
                    b.make_ascii_uppercase();
                    push_run(&mut odd.lower, at, 1);
                }
                if !matches!(b, b'A' | b'C' | b'G' | b'T' | b'N') {
                    odd.other.push(at << 8 | u64::from(*b));
                    *b = b'N';
                }
            }
            odd
        })
        .collect();
    let mut all = Odd::default();
    for p in pieces {
        for (s, n) in p.lower {
            push_run(&mut all.lower, s, n);
        }
        all.other.extend(p.other);
    }
    all
}

/// Append a run, joining it to the last one if they touch.
fn push_run(runs: &mut Vec<(u64, u64)>, start: u64, len: u64) {
    match runs.last_mut() {
        Some(r) if r.0 + r.1 == start => r.1 += len,
        _ => runs.push((start, len)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn odd_bytes_round_trip(
            seq in proptest::collection::vec(prop_oneof![
                6 => prop::sample::select(&b"ACGTN"[..]),
                2 => prop::sample::select(&b"acgtn"[..]),
                1 => any::<u8>(),
            ], 0..300),
            cut in 0usize..300,
        ) {
            // Two spots of one read each, so runs are split at the boundary.
            let cut = cut.min(seq.len());
            let r = Reads::new(seq.clone(), &[cut as u32, (seq.len() - cut) as u32], 1).unwrap();
            let mut back = Vec::new();
            prop_assert_eq!(&[r.original(0..1), r.original(1..2)].concat(), &seq);
            prop_assert_eq!(&r.original(0..2), &seq);
            for i in 0..2 {
                let mut s = r.read(i).to_vec();
                prop_assert!(s.iter().all(|b| b"ACGTN".contains(b)));
                let mut odd = Vec::new();
                r.write_odd(i..i + 1, &mut odd);
                apply_odd(&odd, &mut s).unwrap();
                back.extend(s);
            }
            prop_assert_eq!(back, seq);
        }

        #[test]
        fn hostile_lists_never_panic(src: Vec<u8>, n in 0usize..200) {
            let _ = apply_odd(&src, &mut vec![b'A'; n]);
        }
    }

    #[test]
    fn short_members_beside_long_ones_are_tags() {
        let tags = |spot: &[u32]| tags_of(&spot.repeat(10), spot.len());
        assert_eq!(tags(&[26, 90]), 0b01);
        assert_eq!(tags(&[90, 28]), 0b10);
        assert_eq!(tags(&[8, 28, 90, 8]), 0b1011);
        assert_eq!(tags(&[25, 25]), 0);
        assert_eq!(tags(&[31, 31, 8]), 0);
        assert_eq!(tags(&[32, 90]), 0);
        assert_eq!(tags(&[26]), 0);
        assert_eq!(tags_of(&[], 2), 0);
        // A few mates trimmed short do not make their member one.
        assert_eq!(tags_of(&[150, 150, 150, 20, 20, 150], 2), 0);
    }

    #[test]
    fn rejects_bad_shapes() {
        assert!(Reads::new(vec![b'A'; 4], &[2, 2], 3).is_err());
        assert!(Reads::new(vec![b'A'; 4], &[2, 1], 2).is_err());
        assert!(Reads::new(vec![b'A'; 5], &[1; 5], 5).is_err());
        assert!(Reads::new(vec![], &[], 0).is_err());
        assert!(Reads::new(vec![], &[], 2).unwrap().is_empty());
    }
}
