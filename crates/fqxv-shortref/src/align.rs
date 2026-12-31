//! Where a read sits on the reference.

use crate::reference::{PAD, Reference};

/// Longest read that is placed on the reference. Longer ones are literals.
pub const MAX_PLACED: usize = 1023;

/// Template lengths a pair may imply and still count as properly paired.
pub(crate) const MAX_TEMPLATE: i64 = 1024;

/// An ungapped placement of a whole read: the read, reverse complemented if `rc`,
/// starts at reference position `pos`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Placement {
    /// Leftmost reference position.
    pub pos: u32,
    /// Whether the read matches the reverse strand.
    pub rc: bool,
}

/// How a read is described: as a literal, by one placement, or by two placements
/// that each cover part of it.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Alignment {
    /// Position of the placement covering the end of the read.
    main: u32,
    /// Position of the placement covering the first `break` bases, if split.
    first: u32,
    /// `break << 4 | first.rc << 3 | main.rc << 2 | placements`.
    bits: u16,
    /// Estimated cost, capped at `u16::MAX`. Only the encoder uses it.
    pub(crate) cost: u16,
}

impl std::fmt::Debug for Alignment {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match (self.first(), self.main()) {
            (_, None) => write!(f, "Literal"),
            (None, Some(m)) => write!(f, "Whole({m:?})"),
            (Some((b, a)), Some(m)) => write!(f, "Split({a:?}, {b}, {m:?})"),
        }
    }
}

impl Alignment {
    /// A read stored base by base.
    pub(crate) const LITERAL: Self = Alignment {
        main: 0,
        first: 0,
        bits: 0,
        cost: u16::MAX,
    };

    /// A read covered by one placement.
    pub(crate) fn whole(p: Placement, cost: u32) -> Self {
        Alignment {
            main: p.pos,
            first: 0,
            bits: 1 | u16::from(p.rc) << 2,
            cost: cost.min(u32::from(u16::MAX)) as u16,
        }
    }

    /// A read whose first `at` bases follow `first` and the rest `main`. Both are
    /// placements of the whole read. `at` is at most [`MAX_PLACED`].
    pub(crate) fn split(first: Placement, at: usize, main: Placement, cost: u32) -> Self {
        debug_assert!(at <= MAX_PLACED);
        Alignment {
            main: main.pos,
            first: first.pos,
            bits: 2 | u16::from(main.rc) << 2 | u16::from(first.rc) << 3 | (at as u16) << 4,
            cost: cost.min(u32::from(u16::MAX)) as u16,
        }
    }

    /// Number of placements: 0 for a literal, 1, or 2 for a split read.
    #[inline]
    #[must_use]
    pub fn placements(&self) -> usize {
        usize::from(self.bits & 3)
    }

    /// The placement covering the end of the read, unless it is a literal.
    #[inline]
    #[must_use]
    pub fn main(&self) -> Option<Placement> {
        (self.placements() > 0).then_some(Placement {
            pos: self.main,
            rc: self.bits & 4 != 0,
        })
    }

    /// For a split read, how many leading bases the other placement covers, and
    /// that placement.
    #[inline]
    #[must_use]
    pub fn first(&self) -> Option<(usize, Placement)> {
        (self.placements() == 2).then_some((
            usize::from(self.bits >> 4),
            Placement {
                pos: self.first,
                rc: self.bits & 8 != 0,
            },
        ))
    }

    /// Where the reverse complement of a read of `len` bases is, if the read is here.
    pub(crate) fn mirrored(&self, len: usize) -> Self {
        let flip = |p: Placement| Placement { rc: !p.rc, ..p };
        let cost = u32::from(self.cost);
        match (self.first(), self.main()) {
            (_, None) => *self,
            (None, Some(m)) => Alignment::whole(flip(m), cost),
            (Some((at, f)), Some(m)) => {
                Alignment::split(flip(m), len.saturating_sub(at), flip(f), cost)
            }
        }
    }

    /// The same placements at another cost.
    pub(crate) fn costing(self, cost: u32) -> Self {
        Alignment {
            cost: cost.min(u32::from(u16::MAX)) as u16,
            ..self
        }
    }

    /// The parts of a read of `len` bases, as `(start, end, placement)` in read
    /// order. An unsplit read gives an empty first part.
    #[inline]
    pub(crate) fn parts(&self, len: usize) -> impl Iterator<Item = (usize, usize, Placement)> {
        let first = self.first();
        let at = first.map_or(0, |(b, _)| b);
        first
            .map(|(b, p)| (0, b, p))
            .into_iter()
            .chain(self.main().map(|p| (at, len, p)))
    }

    /// Orders reads by where they are, whatever they cost.
    pub(crate) fn sort_key(&self) -> (u32, u32, u16) {
        (self.main, self.first, self.bits)
    }

    /// The same placements with the cost cleared, for comparing reads by where they
    /// are.
    pub(crate) fn costless(&self) -> Self {
        Alignment { cost: 0, ..*self }
    }
}

/// The template length implied if a read of `len` bases at `a` is the mate of one
/// of `mate_len` bases at `mate`: the span from the outer end of one to the outer
/// end of the other. `None` unless they face each other over less than
/// [`MAX_TEMPLATE`] bases.
#[inline]
pub(crate) fn template_length(
    mate: Placement,
    mate_len: usize,
    a: Placement,
    len: usize,
) -> Option<i64> {
    if mate.rc == a.rc {
        return None;
    }
    let t = if mate.rc {
        i64::from(mate.pos) + mate_len as i64 - i64::from(a.pos)
    } else {
        i64::from(a.pos) + len as i64 - i64::from(mate.pos)
    };
    (0..MAX_TEMPLATE).contains(&t).then_some(t)
}

/// Which two reads of a spot are mates. In a spot of two they always are. In a
/// larger one, where some members are barcodes or indexes, the two longest are if
/// neither is more than twice the other.
pub(crate) fn mates(lens: &[usize]) -> Option<(usize, usize)> {
    if lens.len() < 3 {
        return (lens.len() == 2).then_some((0, 1));
    }
    let longest = |skip: usize| {
        (0..lens.len())
            .filter(|&i| i != skip)
            .max_by_key(|&i| (lens[i], usize::MAX - i))
    };
    let a = longest(usize::MAX)?;
    let b = longest(a)?;
    (lens[b] * 2 >= lens[a] && lens[b] > 0).then_some((a.min(b), a.max(b)))
}

/// Write to `out` what the reference predicts for bases `start..end` of a read of
/// `len` bases at `p`, in read orientation. The placement must lie inside `rf`.
#[inline]
pub(crate) fn predict(
    rf: &Reference,
    p: Placement,
    len: usize,
    (start, end): (usize, usize),
    out: &mut Vec<u8>,
) {
    let at = out.len();
    if p.rc {
        rf.seq
            .unpack_into(p.pos as usize + len - end, end - start, out);
        let s = &mut out[at..];
        s.reverse();
        for b in s {
            *b = complement(*b);
        }
    } else {
        rf.seq.unpack_into(p.pos as usize + start, end - start, out);
    }
}

/// Complement of an uppercase base. The two-bit trick is exact for A/C/G/T.
#[inline]
pub(crate) fn complement(b: u8) -> u8 {
    // A = 0x41, T = 0x54; C = 0x43, G = 0x47. Bit 1 tells the pairs apart.
    b ^ if b & 2 == 0 { 0x15 } else { 0x04 }
}

const _: () = assert!(MAX_PLACED < PAD);

#[cfg(test)]
mod tests {
    use super::*;
    use fqxv_dna::revcomp;

    #[test]
    fn complements() {
        for (a, b) in [(b'A', b'T'), (b'C', b'G'), (b'G', b'C'), (b'T', b'A')] {
            assert_eq!(complement(a), b);
        }
    }

    #[test]
    fn packs_every_field() {
        let (a, b) = (
            Placement { pos: 7, rc: true },
            Placement {
                pos: u32::MAX,
                rc: false,
            },
        );
        let s = Alignment::split(a, MAX_PLACED, b, 12);
        assert_eq!(s.first(), Some((MAX_PLACED, a)));
        assert_eq!(s.main(), Some(b));
        assert_eq!(Alignment::whole(a, 0).main(), Some(a));
        assert_eq!(Alignment::whole(a, 0).first(), None);
        assert_eq!(Alignment::LITERAL.main(), None);
        assert_eq!(size_of::<Alignment>(), 12);
    }

    #[test]
    fn mirrors_placements() {
        let (a, b) = (
            Placement { pos: 70, rc: true },
            Placement {
                pos: 900,
                rc: false,
            },
        );
        for x in [
            Alignment::LITERAL,
            Alignment::whole(a, 4),
            Alignment::split(a, 30, b, 5),
        ] {
            assert_eq!(x.mirrored(100).mirrored(100), x);
        }
        let m = Alignment::split(a, 30, b, 5).mirrored(100);
        let part = |p: Placement| Placement { rc: !p.rc, ..p };
        assert_eq!((m.first(), m.main()), (Some((70, part(b))), Some(part(a))));
    }

    #[test]
    fn mate_choice() {
        assert_eq!(mates(&[100]), None);
        assert_eq!(mates(&[28, 91]), Some((0, 1)));
        assert_eq!(mates(&[28, 91, 8]), None);
        assert_eq!(mates(&[8, 151, 24, 150]), Some((1, 3)));
        assert_eq!(mates(&[0, 0, 0]), None);
    }

    #[test]
    fn predicts_both_strands() {
        let g = b"ACGTTGCAAGGCTTAC";
        let rf = Reference::from_bases(g).unwrap();
        let pos = PAD as u32 + 2;
        let read = &g[2..12];
        let mut v = Vec::new();
        predict(&rf, Placement { pos, rc: false }, 10, (3, 9), &mut v);
        assert_eq!(v, read[3..9]);
        v.clear();
        predict(&rf, Placement { pos, rc: true }, 10, (3, 9), &mut v);
        assert_eq!(v, revcomp(read)[3..9]);
    }
}
