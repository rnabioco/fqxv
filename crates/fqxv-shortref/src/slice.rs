//! Coding a run of spots against the reference.
//!
//! A slice has its own models, so slices code and decode in parallel. It needs the
//! reference as it stood when the slice was coded, the coverage histogram of its
//! chunk, and the chunk's literal bases.
//!
//! ```text
//! varint  length of the exception list
//! [ ]     exception list: lowercase runs, then bytes other than A/C/G/T/N
//! [ ]     range-coded spots
//! ```

use std::collections::HashMap;
use std::ops::Range;

use fqxv_bytes::{read_varint, write_varint};
use fqxv_dna::{SYM2BASE, code_strict};
use fqxv_range::wide::{Decoder, Encoder};

use crate::align::{Alignment, MAX_PLACED, Placement, complement, mates, predict, template_length};
use crate::histogram::Histogram;
use crate::model::{Coder, Flag, Number, Tree};
use crate::packed::PackedSeq;
use crate::reads::{Reads, apply_odd};
use crate::meter::{self, Meter, Sink};
use crate::reference::Reference;
use crate::tail::{Templates, Walk, mirror_mismatches};
use crate::{Error, MAX_GROUP, Result};

/// Spots a slice should hold: enough to train its models, few enough that a block
/// has several to decode in parallel.
pub const SLICE_SPOTS: usize = 131_072;

/// log2 of how many spots back a repeat can be.
const REPEAT_BITS: u32 = 9;
/// A second placement is coded relative to the first within this distance.
const SHORT_RANGE: i64 = 512;
/// A position is coded relative to the mate's, or the first placement's, within
/// this distance.
const LONG_RANGE: i64 = 60_000;
/// Bits for where a split falls, in reads of up to 256 bases and in longer ones.
const BREAK_BITS: (u32, u32) = (8, 10);

/// How a position is coded.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Class {
    /// By the coverage histogram.
    Free = 0,
    /// As the template length it implies.
    Template = 1,
    /// As a distance from the mate or the first placement, either strand.
    Long = 2,
    /// As a distance from the first placement, same strand.
    Short = 3,
}

impl Class {
    fn of(
        a: Placement,
        len: usize,
        mate: Option<(Placement, usize)>,
        main: Option<Placement>,
    ) -> Self {
        let distance = |o: Placement| (i64::from(o.pos) - i64::from(a.pos)).abs();
        match (main, mate) {
            (Some(o), _) if o.rc == a.rc && distance(o) < SHORT_RANGE => Class::Short,
            (Some(o), _) if distance(o) < LONG_RANGE => Class::Long,
            (Some(_), _) => Class::Free,
            (None, Some((o, l))) if template_length(o, l, a, len).is_some() => Class::Template,
            (None, Some((o, _))) if distance(o) < LONG_RANGE => Class::Long,
            _ => Class::Free,
        }
    }

    fn from_symbol(s: u32) -> Self {
        match s {
            1 => Class::Template,
            2 => Class::Long,
            3 => Class::Short,
            _ => Class::Free,
        }
    }
}

/// What coding a read learns from its mate.
#[derive(Clone, Copy)]
struct Mate {
    at: Alignment,
    /// Of the insert.
    len: usize,
    imperfect: bool,
    /// Whether the read runs past its insert, and if so whether the tail has mismatches.
    tail: Option<bool>,
}

/// How spots in order of position are coded: the first free-standing position of each as
/// the distance from the spot before.
struct Sorted {
    last: u32,
    /// Moving average of the distance, times 16.
    average: u64,
    /// By the bit length of the average: coverage is uneven, but changes slowly.
    gap: Vec<Number>,
}

/// Contexts of [`Sorted::gap`].
const GAP_CONTEXTS: usize = 24;

impl Sorted {
    fn new() -> Self {
        Sorted {
            last: 0,
            average: 0,
            gap: vec![Number::new(); GAP_CONTEXTS],
        }
    }

    /// Code a position. A decoded one may lie past the end of the reference.
    fn code<C: Coder>(&mut self, c: &mut C, pos: u32) -> i64 {
        let k = (u64::BITS - self.average.leading_zeros()) as usize;
        let gap = u64::from(pos.wrapping_sub(self.last));
        let gap = self.gap[k.min(GAP_CONTEXTS - 1)].code(c, gap);
        // A damaged stream may give any number.
        let gap = gap.min(1 << 32);
        self.average = self.average - self.average / 4 + gap * 4;
        let pos = i64::from(self.last) + gap as i64;
        self.last = pos.min(i64::from(u32::MAX)) as u32;
        pos
    }
}

/// Where a slice's reads differ from the reference, which both directions know once the
/// slice is coded. Sequence does not need it; it is there for what may be coded beside
/// sequence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Matches {
    /// Bases that are not the one the reference has there, in increasing order, counted
    /// through the reads laid end to end. N counts as no difference.
    pub mismatches: Vec<u32>,
    /// How far each read differs altogether: [`Matches::class`] of its number of
    /// mismatches, or [`Matches::LITERAL`].
    pub classes: Vec<u8>,
    /// Bases of all the reads.
    bases: usize,
}

impl Matches {
    /// The class of a read that is not placed on the reference.
    pub const LITERAL: u8 = 5;

    /// The class of a placed read with this many mismatches: 0, 1, 2, 3 for 3 or 4, and
    /// 4 for more.
    #[must_use]
    pub fn class(mismatches: usize) -> u8 {
        match mismatches {
            0..=2 => mismatches as u8,
            3 | 4 => 3,
            _ => 4,
        }
    }

    /// Reads none of which is on the reference.
    #[must_use]
    pub fn none(reads: usize) -> Self {
        Matches {
            mismatches: Vec::new(),
            classes: vec![Self::LITERAL; reads],
            bases: 0,
        }
    }

    /// Append those of the slice that follows.
    pub fn append(&mut self, next: &Matches) {
        // A block has far fewer than 2^32 bases.
        let moved = next.mismatches.iter().map(|&p| self.bases as u32 + p);
        self.mismatches.extend(moved);
        self.bases += next.bases;
        self.classes.extend_from_slice(&next.classes);
    }
}

struct Models {
    repeat: Flag,
    repeat_distance: Tree,
    same_len: [Flag; MAX_GROUP],
    len: Number,
    has_n: Flag,
    /// By whether the previous base is N.
    n: [Flag; 2],
    /// Whether a read has other than one placement, then whether it has two. By the
    /// mate's number of placements.
    placements: [[Flag; 2]; 4],
    /// By whether there is a mate, or a main placement, to refer to.
    class: [Tree; 2],
    free_rc: Flag,
    long_rc: [Flag; 2],
    template: Tree,
    long: Number,
    short: Number,
    break_at: Tree,
    /// By what is known of the mate, and whether the read is split.
    imperfect: [Flag; 12],
    mismatch: Vec<Flag>,
    /// By the reference base and the one before it.
    substitute: [[Flag; 2]; 20],
    /// By whether the mate has a tail.
    has_tail: [Flag; 3],
    same_cut: Flag,
    cut: Tree,
    /// Whether a read lies on its mate exactly.
    mirrored: [Flag; 2],
    imperfect_tail: [Flag; 12],
    tail_mismatch: Vec<Flag>,
    tail_substitute: Vec<[Flag; 2]>,
    /// By member, place and the base before, and if the mate's tail has it, whether it agrees.
    lead: Vec<Tree>,
    lead_as_mate: Flag,
    /// By whether the mate differs from the reference there, given an overlap.
    beside: Vec<Flag>,
    /// Whether a mismatch is the one the mate has.
    as_mate: Flag,
}

/// Contexts of [`Models::beside`]: whether the mate differs, mismatches so far, recent
/// ones, whether the last was one, and place in the read.
const BESIDE_CONTEXTS: usize = 2 * 8 * 4 * 2 * 16;

/// Contexts of the mismatch flag: mismatches so far, mismatches among the last 20
/// bases, whether the last base was one, position in the read, whether there is a
/// mate.
const MISMATCH_CONTEXTS: usize = 8 * 4 * 2 * 16 * 2;
/// Mismatches so far, in eight classes.
const SO_FAR: [u8; 26] = [
    0, 1, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7,
];

impl Models {
    fn new() -> Self {
        Models {
            repeat: Flag::at(3000),
            repeat_distance: Tree::new(REPEAT_BITS),
            same_len: [Flag::EVEN; MAX_GROUP],
            len: Number::new(),
            has_n: Flag::EVEN,
            n: [Flag::EVEN; 2],
            placements: [[Flag::EVEN; 2]; 4],
            class: [Tree::new(2), Tree::new(2)],
            free_rc: Flag::EVEN,
            long_rc: [Flag::EVEN; 2],
            template: Tree::new(10),
            long: Number::new(),
            short: Number::new(),
            break_at: Tree::new(BREAK_BITS.0),
            imperfect: [Flag::EVEN; 12],
            mismatch: vec![Flag::at(1500); MISMATCH_CONTEXTS],
            substitute: [[Flag::EVEN; 2]; 20],
            has_tail: [Flag::EVEN; 3],
            same_cut: Flag::EVEN,
            cut: Tree::new(BREAK_BITS.0),
            mirrored: [Flag::EVEN; 2],
            imperfect_tail: [Flag::EVEN; 12],
            tail_mismatch: vec![Flag::at(1500); 129 * 4 * 2],
            tail_substitute: vec![[Flag::EVEN; 2]; 129 * 4],
            lead: vec![Tree::new(2); MAX_GROUP * 32 * 4],
            lead_as_mate: Flag::EVEN,
            beside: vec![Flag::at(1500); BESIDE_CONTEXTS],
            as_mate: Flag::EVEN,
        }
    }
}

/// A chunk's literal bases, and which of them belong to one slice.
#[derive(Debug, Clone)]
pub struct Literals<'a> {
    seq: &'a PackedSeq,
    range: Range<usize>,
}

impl<'a> Literals<'a> {
    /// The literals of a slice are bases `range` of `seq`.
    ///
    /// # Errors
    /// If the range runs past the end of `seq`.
    pub fn new(seq: &'a PackedSeq, range: Range<usize>) -> Result<Self> {
        if range.start > range.end || range.end > seq.len() {
            return Err(Error::Malformed("literal range past the end"));
        }
        Ok(Literals { seq, range })
    }

    fn take(&mut self, n: usize, out: &mut Vec<u8>) -> Result<()> {
        if n > self.range.len() {
            return Err(Error::Malformed("literal bases run out"));
        }
        self.seq.unpack_into(self.range.start, n, out);
        self.range.start += n;
        Ok(())
    }
}

/// Everything both directions share while coding a slice.
struct Slice<'a, C> {
    coder: C,
    m: Models,
    rf: &'a Reference,
    hist: &'a Histogram,
    /// The slice's literal bases. `None` when encoding, where they are collected
    /// separately.
    literals: Option<Literals<'a>>,
    /// If the spots are in order of position.
    sorted: Option<Sorted>,
    /// Whether this spot's first free-standing position is still to come.
    leads: bool,
    /// Scratch: the bases expected from the reference.
    expected: Vec<u8>,
    /// Where the reads so far match the reference, if anybody asks.
    matches: Option<Matches>,
    /// What follows the insert, if reads run past theirs.
    tails: Option<&'a Templates>,
    /// The insert of the first mate.
    first: Vec<u8>,
    /// What it starts with before that, and what follows it.
    first_lead: Vec<u8>,
    first_tail: Vec<u8>,
    /// What the first mate says each base is, or 0 where they do not overlap.
    beside: Vec<u8>,
    /// Where the read being coded starts among those of [`Matches`].
    base: usize,
    /// Diagnostics: the part of a read being coded, 0 to 2.
    region: usize,
    /// Diagnostics: where the tail starts in a read coded without regard to it.
    mark: usize,
}

impl<C: Coder> Slice<'_, C> {
    #[inline]
    fn tag(&mut self, field: usize) {
        self.coder.tag(field * 3 + self.region);
    }

    /// Code what a read starts with before its insert.
    fn lead(&mut self, head: &mut [u8], j: usize, mate: Option<Mate>) {
        self.tag(12);
        let (c, m) = (&mut self.coder, &mut self.m);
        let len = head.len();
        let mut last = 0;
        for (i, b) in head.iter_mut().enumerate() {
            if *b == b'N' {
                continue;
            }
            let code = u32::from(code_strict(*b) & 3);
            let known = mate.and_then(|_| self.first_tail.get(len - 1 - i));
            let known = known.filter(|&&b| b != b'N').map(|&b| complement(b));
            *b = match known {
                Some(k) if m.lead_as_mate.code(c, *b == k) => k,
                _ => SYM2BASE[m.lead[(j * 32 + i.min(31)) * 4 + last].code(c, code) as usize & 3],
            };
            last = usize::from(code_strict(*b) & 3);
        }
    }

    /// Code where a read's insert ends. `known` is that, or its length.
    fn cut(&mut self, known: usize, len: usize, mate: Option<Mate>) -> Result<usize> {
        self.tag(2);
        let (c, m) = (&mut self.coder, &mut self.m);
        let k = mate.map_or(0, |m| 1 + usize::from(m.tail.is_some()));
        if let Some(o) = mate.filter(|o| k == 2 && o.len < len)
            && m.same_cut.code(c, known == o.len)
        {
            return Ok(o.len);
        }
        if !m.has_tail[k].code(c, known < len) {
            return Ok(len);
        }
        let v = if len <= 1 << BREAK_BITS.0 {
            m.cut.code(c, known as u32) as usize
        } else {
            c.raw(known as u64, BREAK_BITS.1) as usize
        };
        if v >= len {
            return Err(Error::Malformed("tail starts past the end of its read"));
        }
        Ok(v)
    }

    /// Code what follows the insert, the bases `from..` of a read. Returns the number of
    /// mismatches.
    fn tail(&mut self, s: &mut [u8], from: usize, j: usize, mate: Option<Mate>) -> usize {
        let decoding = self.literals.is_some();
        self.tag(8);
        let template = self.tails.map_or(&[][..], |t| &t.of[j]);
        let (c, m) = (&mut self.coder, &mut self.m);
        let t = &mut s[from..];
        let k = match t.len() {
            0..=7 => 0,
            8..=19 => 1,
            20..=49 => 2,
            _ => 3,
        };
        let k = k * 3 + mate.and_then(|m| m.tail).map_or(0, |x| 1 + usize::from(x));
        let start = Walk::new();
        let differs = !decoding && {
            let mut w = start;
            t.iter().enumerate().any(|(k, &b)| {
                let e = self.first_lead.len().checked_sub(k + 1).filter(|_| mate.is_some());
                let e = match e.map(|i| self.first_lead[i]) {
                    Some(b) if b != b'N' => complement(b),
                    _ => w.expect(template, k),
                };
                if b != b'N' {
                    w.step(template, k, b);
                }
                b != e && b != b'N'
            })
        };
        let differs = m.imperfect_tail[k].code_steady(c, differs);
        let mut w = start;
        let (mut n, mut recent, mut last) = (0, 0u32, false);
        for (k, b) in t.iter_mut().enumerate() {
            if *b == b'N' {
                continue;
            }
            let e = self.first_lead.len().checked_sub(k + 1).filter(|_| mate.is_some());
            let e = match e.map(|i| self.first_lead[i]) {
                Some(b) if b != b'N' => complement(b),
                _ => w.expect(template, k),
            };
            last = differs && {
                let x = if w.dark { 128 } else { k.min(127) };
                let x = (x * 4 + (recent.count_ones() as usize).min(3)) * 2 + usize::from(last);
                self.coder.tag(9 * 3 + self.region);
                m.tail_mismatch[x].code_steady(&mut self.coder, *b != e)
            };
            recent = (recent << 1 | u32::from(last)) & 0xFFF;
            if last {
                n += 1;
                if let Some(m) = &mut self.matches {
                    m.mismatches.push((self.base + from + k) as u32);
                }
                let e = usize::from(code_strict(e) & 3);
                let step = (usize::from(code_strict(*b) & 3) + 4 - e) & 3;
                let f = &mut m.tail_substitute[(if w.dark { 128 } else { k.min(127) }) * 4 + e];
                self.coder.tag(10 * 3 + self.region);
                let step = if f[0].code(&mut self.coder, step == 1) {
                    1
                } else {
                    2 + usize::from(f[1].code(&mut self.coder, step == 3))
                };
                *b = SYM2BASE[(e + step) & 3];
            } else {
                *b = e;
            }
            w.step(template, k, *b);
        }
        n
    }

    /// Set [`Slice::beside`] for a read of insert `len` at `at`, whose mate is `mate`.
    fn lay_beside(&mut self, at: Alignment, len: usize, mate: Mate) {
        self.beside.clear();
        self.beside.resize(len, 0);
        let on = |p: Placement, len: usize, i: usize| {
            i64::from(p.pos) + if p.rc { len - 1 - i } else { i } as i64
        };
        for (from, to, p) in at.parts(len) {
            for (f, t, q) in mate.at.parts(mate.len) {
                for i in from..to {
                    // The base of the mate at the same place.
                    let k = on(p, len, i) - i64::from(q.pos);
                    let k = if q.rc { mate.len as i64 - 1 - k } else { k };
                    if (f as i64..t as i64).contains(&k) {
                        let b = self.first[k as usize];
                        if b != b'N' {
                            self.beside[i] = if p.rc == q.rc { b } else { complement(b) };
                        }
                    }
                }
            }
        }
    }

    fn check(&self, pos: i64, len: usize, rc: bool) -> Result<Placement> {
        if !self.rf.holds(pos, len) {
            return Err(Error::Malformed("read placed outside the reference"));
        }
        Ok(Placement {
            pos: pos as u32,
            rc,
        })
    }

    /// Code where `a` is, given the mate's main placement or this read's own.
    fn placement(
        &mut self,
        a: Placement,
        len: usize,
        mate: Option<(Placement, usize)>,
        main: Option<Placement>,
    ) -> Result<Placement> {
        self.tag(3);
        let region = self.region;
        let (c, m) = (&mut self.coder, &mut self.m);
        let split = usize::from(main.is_some());
        let anchor = main.or(mate.map(|m| m.0));
        let mut class = Class::Free;
        if anchor.is_some() {
            let known = Class::of(a, len, mate, main);
            class = Class::from_symbol(m.class[split].code(c, known as u32));
        }
        let (pos, rc) = match (class, anchor, mate) {
            (Class::Template, _, Some((o, l))) if split == 0 => {
                let t = template_length(o, l, a, len).unwrap_or(0);
                c.tag(5 * 3 + region);
                let t = i64::from(m.template.code(c, t as u32));
                if o.rc {
                    (i64::from(o.pos) + l as i64 - t, false)
                } else {
                    (i64::from(o.pos) + t - len as i64, true)
                }
            }
            (Class::Long | Class::Short, Some(o), _) => {
                let d = fqxv_bytes::zigzag(i64::from(a.pos) - i64::from(o.pos));
                c.tag(6 * 3 + region);
                let (d, rc) = if class == Class::Short {
                    (m.short.code(c, d), o.rc)
                } else {
                    let d = m.long.code(c, d);
                    (d, m.long_rc[split].code(c, a.rc != o.rc) != o.rc)
                };
                (i64::from(o.pos).wrapping_add(fqxv_bytes::unzigzag(d)), rc)
            }
            (Class::Free, ..) => {
                c.tag(4 * 3 + region);
                let p = match &mut self.sorted {
                    Some(s) if std::mem::take(&mut self.leads) => s.code(c, a.pos),
                    _ => self.hist.code_position(c, a.pos) as i64,
                };
                (p, m.free_rc.code(c, a.rc))
            }
            _ => return Err(Error::Malformed("placement refers to nothing")),
        };
        self.check(pos, len, rc)
    }

    /// Code how a read is placed.
    fn alignment(&mut self, a: Alignment, len: usize, mate: Option<Mate>) -> Result<Alignment> {
        self.tag(3);
        let (c, m) = (&mut self.coder, &mut self.m);
        let f = &mut m.placements[mate.map_or(0, |m| 1 + m.at.placements())];
        let n = match f[0].code(c, a.placements() != 1) {
            false => 1,
            true => 2 * usize::from(f[1].code(c, a.placements() == 2)),
        };
        if n == 0 {
            return Ok(Alignment::LITERAL);
        }
        if len > MAX_PLACED {
            return Err(Error::Malformed("placed read is too long"));
        }
        let anchor = mate.and_then(|m| Some((m.at.main()?, m.len)));
        let main = self.placement(a.main().unwrap_or_default(), len, anchor, None)?;
        if n == 1 {
            return Ok(Alignment::whole(main, 0));
        }
        let (at, first) = a.first().unwrap_or_default();
        self.tag(7);
        let at = if len <= 1 << BREAK_BITS.0 {
            self.m.break_at.code(&mut self.coder, at as u32) as usize
        } else {
            self.coder.raw(at as u64, BREAK_BITS.1) as usize
        };
        if at > len {
            return Err(Error::Malformed("read split past its end"));
        }
        let first = self.placement(first, len, None, Some(main))?;
        Ok(Alignment::split(first, at, main, 0))
    }

    /// Code a read. The encoder passes its bases and alignment; the decoder passes a
    /// buffer to fill. Returns the alignment and whether any base differed from it.
    /// `cut` is where its insert ends, for the encoder.
    #[allow(clippy::too_many_arguments)]
    fn read(
        &mut self,
        s: &mut [u8],
        a: Alignment,
        mate: Option<Mate>,
        repeat: Option<Alignment>,
        j: usize,
        cut: usize,
    ) -> Result<Mate> {
        self.tag(1);
        let (c, m) = (&mut self.coder, &mut self.m);
        if m.has_n.code(c, s.contains(&b'N')) {
            let mut last = false;
            for b in s.iter_mut() {
                last = m.n[usize::from(last)].code(c, *b == b'N');
                *b = if last { b'N' } else { *b };
            }
        }
        if let Some(m) = &mut self.matches {
            self.base = m.bases;
            m.bases += s.len();
        }
        let lead = self.tails.map_or(0, |t| usize::from(t.leads[j])).min(s.len());
        let (head, s) = s.split_at_mut(lead);
        if lead > 0 {
            self.lead(head, j, mate);
            self.base += lead;
        }
        let whole = s.len();
        let tailed = self.tails.is_some_and(|t| !t.of[j].is_empty()) && whole <= MAX_PLACED;
        let cut = match tailed {
            true => self.cut(cut, whole, mate)?,
            false => whole,
        };
        if cut == whole {
            return self.insert(s, a, mate, repeat, whole).map(|d| d.0);
        }
        let mut done = (
            Mate {
                at: Alignment::LITERAL,
                len: 0,
                imperfect: false,
                tail: None,
            },
            0,
        );
        if self.region == 0 {
            self.region = 1;
        }
        if cut > 0 {
            done = self.insert(&mut s[..cut], a, mate, repeat, whole)?;
        }
        self.region = 2;
        let n = self.tail(s, cut, j, mate);
        done.0.tail = Some(n > 0);
        if let Some(m) = &mut self.matches {
            // A read that is all tail is as well known as one on the reference.
            let class = match cut == 0 || done.0.at.placements() > 0 {
                true => Matches::class(done.1 + n),
                false => Matches::LITERAL,
            };
            if cut == 0 {
                m.classes.push(class);
            } else if let Some(c) = m.classes.last_mut() {
                *c = class;
            }
        }
        Ok(done.0)
    }

    /// Code the insert of a read that is `whole` bases long. Also returns the number of
    /// mismatches.
    fn insert(
        &mut self,
        s: &mut [u8],
        a: Alignment,
        mate: Option<Mate>,
        repeat: Option<Alignment>,
        whole: usize,
    ) -> Result<(Mate, usize)> {
        let len = s.len();
        let decoding = self.literals.is_some();
        // Two reads of one short insert are each other's reverse complement.
        let mirror = mate.filter(|m| len < whole && m.tail.is_some() && m.len == len);
        let at = match (repeat, mirror) {
            (Some(r), _) => {
                // The encoder repeats only reads with one placement. This one may
                // differ in length, so the placement is checked again.
                let p = r.main().filter(|_| r.placements() == 1);
                let p = p.ok_or(Error::Malformed("repeat of a split or literal read"))?;
                if len > MAX_PLACED {
                    return Err(Error::Malformed("placed read is too long"));
                }
                self.check(i64::from(p.pos), len, p.rc)?;
                r
            }
            (None, Some(o)) => {
                self.tag(3);
                let lit = o.at.placements() == 0;
                let is = if lit {
                    a.placements() == 0 && !decoding && mirrors(&self.first, s)
                } else {
                    a.costless() == o.at.mirrored(len).costless()
                };
                match (self.m.mirrored[usize::from(lit)].code(&mut self.coder, is), lit) {
                    (true, true) => return self.from_mate(s, mate),
                    (true, false) => o.at.mirrored(len),
                    (false, _) => self.alignment(a, len, mate)?,
                }
            }
            (None, None) => self.alignment(a, len, mate)?,
        };
        let mut done = Mate {
            at,
            len,
            imperfect: false,
            tail: None,
        };
        self.expected.clear();
        if let Some(m) = &mut self.matches {
            // Until a mismatch is found.
            m.classes.push(match at.placements() {
                0 => Matches::LITERAL,
                _ => Matches::class(0),
            });
        }
        if at.placements() == 0 {
            if let Some(l) = &mut self.literals {
                l.take(len, &mut self.expected)?;
                fill(s, &self.expected);
            }
            return Ok((done, 0));
        }
        for (from, to, p) in at.parts(len) {
            predict(self.rf, p, len, (from, to), &mut self.expected);
        }
        let overlap = self.tails.is_some_and(|t| t.overlap);
        let mut other = false;
        self.beside.clear();
        if let Some(o) = mate.filter(|m| overlap && m.at.placements() > 0) {
            self.lay_beside(at, len, o);
            let mut differ = self.beside.iter().zip(&self.expected);
            other = o.imperfect && differ.any(|(&b, &e)| b != 0 && b != e);
        }
        let known = match mate {
            Some(m) if m.at.placements() > 0 => 1 + usize::from(m.imperfect),
            _ => 0,
        };
        self.tag(8);
        let split = usize::from(at.placements() == 2);
        let differs = !decoding && s.iter().zip(&self.expected).any(|(a, b)| a != b && *a != b'N');
        let (c, m) = (&mut self.coder, &mut self.m);
        done.imperfect = m.imperfect[known + 3 * split + 6 * usize::from(other)].code_steady(c, differs);
        if !done.imperfect {
            if decoding {
                fill(s, &self.expected);
            }
            return Ok((done, 0));
        }
        let n = self.differences(s, whole, mate.is_some());
        if let Some(class) = self.matches.as_mut().and_then(|m| m.classes.last_mut()) {
            *class = Matches::class(n);
        }
        Ok((done, n))
    }

    /// Code where a read differs from [`Slice::expected`].
    fn differences(&mut self, s: &mut [u8], whole: usize, mated: bool) -> usize {
        let expected = &self.expected[..];
        let (c, m) = (&mut self.coder, &mut self.m);
        let (mut so_far, mut last) = (0usize, false);
        let mut recent = 0u32;
        for i in 0..s.len() {
            if s[i] == b'N' {
                continue;
            }
            // What the mate has there.
            let seen = self.beside.get(i).copied().filter(|&b| b != 0);
            let e = expected[i];
            let region = if self.region == 1 && i >= self.mark { 2 } else { self.region };
            let k = usize::from(SO_FAR[so_far.min(SO_FAR.len() - 1)]);
            let k = k * 4 + (recent.count_ones() as usize).min(3);
            let k = k * 2 + usize::from(last);
            let k = k * 16 + i * 16 / whole;
            c.tag(9 * 3 + region);
            let f = if seen.is_some() {
                &mut m.beside[k * 2 + usize::from(seen != Some(e))]
            } else {
                &mut m.mismatch[k * 2 + usize::from(mated)]
            };
            last = f.code_steady(c, s[i] != e);
            recent = (recent << 1 | u32::from(last)) & 0xF_FFFF;
            if !last {
                s[i] = e;
                continue;
            }
            so_far += 1;
            if let Some(b) = seen.filter(|&b| b != e) {
                c.tag(10 * 3 + region);
                if m.as_mate.code(c, s[i] == b) {
                    // Two sequencers' errors would not agree: the reference is off.
                    s[i] = b;
                    continue;
                }
            }
            // Which of the other three bases, counting on from the expected one.
            let e = usize::from(code_strict(e) & 3);
            let before = if i > 0 {
                usize::from(code_strict(expected[i - 1]) & 3)
            } else {
                4
            };
            let step = (usize::from(code_strict(s[i]) & 3) + 4 - e) & 3;
            let f = &mut m.substitute[e * 5 + before];
            c.tag(10 * 3 + region);
            let step = if f[0].code(c, step == 1) {
                1
            } else {
                2 + usize::from(f[1].code(c, step == 3))
            };
            s[i] = SYM2BASE[(e + step) & 3];
            if let Some(m) = &mut self.matches {
                m.mismatches.push((self.base + i) as u32);
            }
        }
        so_far
    }

    /// Code a literal insert that is, all but a few bases, that of its mate.
    fn from_mate(&mut self, s: &mut [u8], mate: Option<Mate>) -> Result<(Mate, usize)> {
        self.expected.clear();
        self.beside.clear();
        // An N of the mate's says nothing.
        let rc = self.first.iter().rev().map(|&b| match b {
            b'N' => b'A',
            b => complement(b),
        });
        self.expected.extend(rc);
        if self.expected.len() != s.len() {
            return Err(Error::Malformed("mates differ in length"));
        }
        if let Some(m) = &mut self.matches {
            m.classes.push(Matches::LITERAL);
        }
        let n = self.differences(s, s.len(), mate.is_some());
        let done = Mate {
            at: Alignment::LITERAL,
            len: s.len(),
            imperfect: n > 0,
            tail: None,
        };
        Ok((done, n))
    }

    /// Code the lengths of a spot's reads.
    fn lengths(&mut self, lens: &mut [u32], last: &mut [u32; MAX_GROUP]) -> Result<()> {
        for (j, l) in lens.iter_mut().enumerate() {
            if !self.m.same_len[j].code(&mut self.coder, *l == last[j]) {
                let v = self.m.len.code(&mut self.coder, u64::from(*l));
                last[j] = u32::try_from(v).map_err(|_| Error::Malformed("read too long"))?;
            }
            *l = last[j];
        }
        Ok(())
    }

    /// Code whether a spot repeats an earlier one, and how far back that is.
    fn repeat(&mut self, distance: usize) -> usize {
        if !self.m.repeat.code(&mut self.coder, distance > 0) {
            return 0;
        }
        let d = distance.saturating_sub(1) as u32;
        self.m.repeat_distance.code(&mut self.coder, d) as usize + 1
    }

    /// Code the reads of a spot, laid end to end in `seq`.
    fn spot(
        &mut self,
        seq: &mut [u8],
        lens: &[u32],
        known: &[Alignment],
        repeat: Option<&[Alignment]>,
        out: &mut [Alignment],
        cuts: [usize; MAX_GROUP],
        marks: [usize; MAX_GROUP],
    ) -> Result<()> {
        let mut widths = [0usize; MAX_GROUP];
        for (w, &l) in widths.iter_mut().zip(lens) {
            *w = l as usize;
        }
        let pair = mates(&widths[..lens.len()]);
        self.leads = true;
        let mut first = None;
        let mut rest = seq;
        for j in 0..lens.len() {
            let (s, tail) = rest.split_at_mut(widths[j]);
            rest = tail;
            let mate = pair.filter(|p| p.1 == j).and(first);
            self.mark = marks[j];
            let bare = widths[j].saturating_sub(self.tails.map_or(0, |t| usize::from(t.leads[j])));
            self.region = usize::from(marks[j] < bare);
            let done = self.read(s, known[j], mate, repeat.map(|r| r[j]), j, cuts[j])?;
            if pair.is_some_and(|p| p.0 == j) {
                self.first.clear();
                if self.tails.is_some() {
                    let lead = self.tails.map_or(0, |t| usize::from(t.leads[j])).min(s.len());
                    self.first.extend_from_slice(&s[lead..lead + done.len]);
                    self.first_lead.clear();
                    self.first_lead.extend_from_slice(&s[..lead]);
                    self.first_tail.clear();
                    if done.tail.is_some() {
                        self.first_tail.extend_from_slice(&s[lead + done.len..]);
                    }
                }
                first = Some(done);
            }
            out[j] = done.at;
        }
        Ok(())
    }
}

/// Copy `from` to the bases of `s` that are not N.
fn fill(s: &mut [u8], from: &[u8]) {
    for (b, &f) in s.iter_mut().zip(from) {
        if *b != b'N' {
            *b = f;
        }
    }
}

/// Positions a chunk codes without reference to another placement, which is what its
/// histogram should count. If the spots are to be `sorted`, that is without each one's
/// first.
pub(crate) fn free_positions(
    reads: &Reads,
    alignments: &[Alignment],
    spot: usize,
    sorted: bool,
) -> Vec<u32> {
    let g = reads.group();
    let al = &alignments[spot * g..(spot + 1) * g];
    let mut lens = [0; MAX_GROUP];
    for (j, l) in lens[..g].iter_mut().enumerate() {
        *l = reads.read(spot * g + j).len();
    }
    let pair = mates(&lens[..g]);
    let mut out = Vec::new();
    for j in 0..g {
        let Some(main) = al[j].main() else { continue };
        if let Some((a, b)) = pair.filter(|p| p.1 == j)
            && let Some(n) = reads.same_cut(spot * g + a, spot * g + b)
            && al[a].mirrored(n).costless() == al[b].costless()
        {
            continue;
        }
        let mate = pair
            .filter(|p| p.1 == j)
            .and_then(|(a, _)| Some((al[a].main()?, lens[a])));
        if Class::of(main, lens[j], mate, None) == Class::Free {
            out.push(main.pos);
        }
        if let Some((_, f)) = al[j].first()
            && Class::of(f, lens[j], None, Some(main)) == Class::Free
        {
            out.push(f.pos);
        }
    }
    if sorted && !out.is_empty() {
        out.remove(0);
    }
    out
}

/// The position that decides a spot's place when a chunk is sorted: that of its first
/// placed read, which is what [`Sorted`] codes. Spots with none go last.
pub(crate) fn sort_position(alignments: &[Alignment]) -> u32 {
    let placed = alignments.iter().find_map(Alignment::main);
    placed.map_or(u32::MAX, |p| p.pos)
}

/// Append the bases of the literal reads among `spots`, in order.
pub fn literal_bases(
    reads: &Reads,
    alignments: &[Alignment],
    spots: Range<usize>,
    out: &mut Vec<u8>,
) {
    let g = reads.group();
    for i in spots.start * g..spots.end * g {
        if alignments[i].placements() == 0 && !from_mate(reads, alignments, i) {
            out.extend_from_slice(reads.read(i));
        }
    }
}

/// Whether two inserts of one length are near enough each other's reverse complement for
/// one to be coded by the other.
fn mirrors(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len() && !a.is_empty() && mirror_mismatches(a, b, a.len() / 6) <= a.len() / 6
}

/// Whether the insert of read `i`, a literal, is coded by that of its mate.
fn from_mate(reads: &Reads, alignments: &[Alignment], i: usize) -> bool {
    let g = reads.group();
    if reads.tails.is_none() {
        return false;
    }
    let first = i - i % g;
    let mut lens = [0; MAX_GROUP];
    for (j, l) in lens[..g].iter_mut().enumerate() {
        *l = reads.whole(first + j).len();
    }
    mates(&lens[..g]).is_some_and(|(a, b)| {
        first + b == i
            && reads.same_cut(first + a, i).is_some()
            && alignments[first + a].placements() == 0
            && mirrors(reads.read(first + a), reads.read(i))
    })}

/// Code `spots` of `reads`. `alignments` holds one entry for every read of the
/// batch, against `rf`, and `hist` is the batch's histogram.
///
/// The bases of literal reads are not included. Get them from [`literal_bases`].
///
/// # Errors
/// If the alignments or the histogram belong to another batch or reference.
pub fn encode_slice(
    rf: &Reference,
    hist: &Histogram,
    reads: &Reads,
    alignments: &[Alignment],
    spots: Range<usize>,
) -> Result<Vec<u8>> {
    Ok(encode_slice_matched(rf, hist, reads, alignments, spots, false)?.0)
}

/// [`encode_slice`], also saying where the reads match if `matched`.
pub(crate) fn encode_slice_matched(
    rf: &Reference,
    hist: &Histogram,
    reads: &Reads,
    alignments: &[Alignment],
    spots: Range<usize>,
    matched: bool,
) -> Result<(Vec<u8>, Matches)> {
    if alignments.len() != reads.len() || spots.end > reads.spots() || !hist.fits(rf) {
        return Err(Error::Input("alignments do not match the reads"));
    }
    if meter::on() {
        encode_with::<Meter>(rf, hist, reads, alignments, spots, matched)
    } else {
        encode_with::<Encoder>(rf, hist, reads, alignments, spots, matched)
    }
}

fn encode_with<C: Sink>(
    rf: &Reference,
    hist: &Histogram,
    reads: &Reads,
    alignments: &[Alignment],
    spots: Range<usize>,
    matched: bool,
) -> Result<(Vec<u8>, Matches)> {
    let g = reads.group();
    let mut x = Slice {
        coder: C::new(),
        m: Models::new(),
        rf,
        hist,
        literals: None,
        sorted: hist.sorted().then(Sorted::new),
        leads: false,
        expected: Vec::new(),
        matches: matched.then(Matches::default),
        tails: hist.tails.as_deref(),
        first: Vec::new(),
        first_lead: Vec::new(),
        first_tail: Vec::new(),
        beside: Vec::new(),
        base: 0,
        region: 0,
        mark: usize::MAX,
    };
    let mut seen: HashMap<[Alignment; MAX_GROUP], usize> = HashMap::new();
    let mut last = [0u32; MAX_GROUP];
    let mut lens = [0u32; MAX_GROUP];
    let mut coded = [Alignment::LITERAL; MAX_GROUP];
    let (mut cuts, mut marks) = ([0; MAX_GROUP], [0; MAX_GROUP]);
    let mut seq = Vec::new();
    let mut before = 0;
    for i in spots.clone() {
        let al = &alignments[i * g..(i + 1) * g];
        seq.clear();
        for j in 0..g {
            let r = reads.raw(i * g + j);
            lens[j] = r.len() as u32;
            let len = reads.whole(i * g + j).len();
            let at = |v: Option<&u16>| v.map_or(len, |&c| len.min(usize::from(c)));
            cuts[j] = at(reads.tails.as_ref().and_then(|t| t.cuts.get(i * g + j)));
            marks[j] = cuts[j].min(at(reads.marks.get(i * g + j)));
            if meter::on() {
                meter_read(rf, reads, al, i * g + j, marks[j]);
            }
            seq.extend_from_slice(r);
        }
        if hist.sorted() {
            let at = sort_position(al);
            if at < before {
                return Err(Error::Input("spots are not in order of position"));
            }
            before = at;
        }
        x.region = 0;
        x.tag(0);
        x.lengths(&mut lens[..g], &mut last)?;
        x.tag(11);
        let mut back = 0;
        if al.iter().all(|a| a.placements() == 1) {
            // Costs differ between reads placed alike, so leave them out of the key.
            let mut key = [Alignment::LITERAL; MAX_GROUP];
            for (k, a) in key.iter_mut().zip(al) {
                *k = a.costless();
            }
            back = seen
                .insert(key, i)
                .map(|z| i - z)
                .filter(|&d| d <= 1 << REPEAT_BITS)
                .unwrap_or(0);
        }
        x.repeat(back);
        let repeat = (back > 0).then_some(al);
        x.spot(&mut seq, &lens[..g], al, repeat, &mut coded[..g], cuts, marks)?;
        debug_assert!(
            coded
                .iter()
                .zip(al)
                .all(|(a, b)| a.costless() == b.costless())
        );
    }
    let mut odd = Vec::new();
    reads.write_odd(spots, &mut odd);
    let mut out = Vec::new();
    write_varint(&mut out, odd.len() as u64);
    out.extend_from_slice(&odd);
    out.extend_from_slice(&x.coder.finish());
    Ok((out, x.matches.unwrap_or_default()))
}

/// Diagnostics on one read, which ends at `mark` but for its tail.
fn meter_read(rf: &Reference, reads: &Reads, al: &[Alignment], i: usize, mark: usize) {
    let (s, a) = (reads.whole(i), al[i % al.len()]);
    let r = reads.read(i);
    let tail = usize::from(mark < s.len());
    meter::count(tail, 1);
    meter::count(2, s.len() - mark);
    meter::count(6 + tail, usize::from(a.placements() == 0));
    meter::count(8 + tail, usize::from(a.placements() == 2));
    meter::count(10, usize::from(mark == 0));
    let mut e = Vec::new();
    for (from, to, p) in a.parts(r.len()) {
        predict(rf, p, r.len(), (from, to), &mut e);
    }
    for (k, (&e, &b)) in e.iter().zip(r).enumerate() {
        if e != b && b != b'N' {
            meter::count(if k >= mark { 5 } else { 3 + tail }, 1);
        }
    }
}

/// Decode a slice of `spots` spots of `group` reads, returning the read lengths and
/// their bases end to end. Both counts come from the caller's own framing, as does
/// `max_bases`, above which the slice is refused.
///
/// # Errors
/// If the slice is damaged, or was not coded against this reference, histogram and
/// literals. Not every such mismatch can be detected here: the caller must make sure
/// of the reference by other means.
pub fn decode_slice(
    rf: &Reference,
    hist: &Histogram,
    literals: Literals<'_>,
    src: &[u8],
    group: usize,
    spots: usize,
    max_bases: usize,
) -> Result<(Vec<u32>, Vec<u8>)> {
    let slice = decode_slice_matched(rf, hist, literals, src, group, spots, max_bases, false)?;
    Ok((slice.0, slice.1))
}

/// [`decode_slice`], also saying where the reads match the reference if `matched`. What it
/// says is what the encoder saw.
///
/// # Errors
/// As [`decode_slice`].
#[allow(clippy::too_many_arguments)]
pub fn decode_slice_matched(
    rf: &Reference,
    hist: &Histogram,
    literals: Literals<'_>,
    src: &[u8],
    group: usize,
    spots: usize,
    max_bases: usize,
    matched: bool,
) -> Result<(Vec<u32>, Vec<u8>, Matches)> {
    if !(1..=MAX_GROUP).contains(&group) || !hist.fits(rf) {
        return Err(Error::Malformed("slice does not fit the reference"));
    }
    let mut p = 0;
    let odd = read_varint(src, &mut p)
        .and_then(|n| p.checked_add(usize::try_from(n).ok()?))
        .and_then(|e| Some((src.get(p..e)?, src.get(e..)?)));
    let Some((odd, coded)) = odd else {
        return Err(Error::Malformed("truncated slice"));
    };
    let mut x = Slice {
        coder: Decoder::new(coded),
        m: Models::new(),
        rf,
        hist,
        literals: Some(literals),
        sorted: hist.sorted().then(Sorted::new),
        leads: false,
        expected: Vec::new(),
        matches: matched.then(Matches::default),
        tails: hist.tails.as_deref(),
        first: Vec::new(),
        first_lead: Vec::new(),
        first_tail: Vec::new(),
        beside: Vec::new(),
        base: 0,
        region: 0,
        mark: usize::MAX,
    };
    // The last spots, for repeats. Grows as they are decoded, never from `spots`.
    let mut window: Vec<[Alignment; MAX_GROUP]> = Vec::new();
    let mut last = [0u32; MAX_GROUP];
    let mut lens: Vec<u32> = Vec::new();
    let mut seq: Vec<u8> = Vec::new();
    for i in 0..spots {
        let mut l = [0u32; MAX_GROUP];
        x.lengths(&mut l[..group], &mut last)?;
        let back = x.repeat(0);
        let n = l[..group].iter().map(|&l| l as usize).sum::<usize>();
        if n > max_bases - seq.len() {
            return Err(Error::Malformed("slice holds more bases than stated"));
        }
        let repeat = match back {
            0 => None,
            b if b <= i => Some(window[(i - b) % (1 << REPEAT_BITS)]),
            _ => return Err(Error::Malformed("repeat of a spot before the slice")),
        };
        let at = seq.len();
        seq.resize(at + n, 0);
        let mut done = [Alignment::LITERAL; MAX_GROUP];
        x.spot(
            &mut seq[at..],
            &l[..group],
            &[Alignment::LITERAL; MAX_GROUP],
            repeat.as_ref().map(|r| &r[..group]),
            &mut done[..group],
            [0; MAX_GROUP],
            [usize::MAX; MAX_GROUP],
        )?;
        // Past its end the input reads as zeros, which would decode for ever.
        if x.coder.overrun() {
            return Err(Error::Malformed("truncated slice"));
        }
        lens.extend_from_slice(&l[..group]);
        if window.len() < 1 << REPEAT_BITS {
            window.push(done);
        } else {
            window[i % (1 << REPEAT_BITS)] = done;
        }
    }
    if !x.coder.finished() || x.literals.is_some_and(|l| !l.range.is_empty()) {
        return Err(Error::Malformed("slice holds more than its spots"));
    }
    apply_odd(odd, &mut seq)?;
    Ok((lens, seq, x.matches.unwrap_or_default()))
}
