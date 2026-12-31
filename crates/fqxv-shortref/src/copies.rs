//! Coding new reference sequence as copies of sequence already known, and the bases
//! in between.
//!
//! ```text
//! varint  length of the token stream
//! [ ]     tokens, range coded
//! varint  bases that are not copied
//! [ ]     those bases, see `bases`
//! ```
//!
//! The new sequence is cut into segments of 2^20 bases that are parsed in parallel. A
//! segment is a token count, a count of uncopied bases, and tokens. A token is some
//! uncopied bases then a copy, or a single base then a copy that resumes where the
//! last one stopped, as across a substitution. Uncopied bases left over end the
//! segment.

use fqxv_bytes::write_varint;
use fqxv_dna::SYM2BASE;
use fqxv_range::wide::{Decoder, Encoder};
use rayon::prelude::*;

use crate::bases::{PART, PARTS_AT_ONCE, decode_parts, encode_parts};
use crate::index::Index;
use crate::kmer::{K, sampled_kmers};
use crate::model::{Coder, Flag, Number};
use crate::packed::PackedSeq;
use crate::reference::{PAD, Reference};
use crate::{ByteReader, Error, Result};

/// Bases per segment.
const SEGMENT: usize = 1 << 20;
/// Segments parsed before their tokens are written out.
const SEGMENTS_AT_ONCE: usize = 128;
/// Shortest copy worth a position.
const MIN_COPY: usize = 28;
/// Shortest copy worth resuming.
const MIN_RESUME: usize = 12;

/// Where copies come from.
#[derive(Clone, Copy)]
pub(crate) enum Source<'a> {
    /// The new sequence is the end of this reference, and may copy whatever comes
    /// before it, new sequence included.
    Before(&'a Reference),
    /// Another reference, all of it.
    Other(&'a Reference),
}

impl<'a> Source<'a> {
    fn reference(self) -> &'a Reference {
        match self {
            Source::Before(r) | Source::Other(r) => r,
        }
    }

    /// Whether base `q` is known by the time base `i` of the new sequence is.
    fn knows(self, q: usize, i: usize) -> bool {
        match self {
            Source::Before(_) => q < i,
            Source::Other(r) => q < r.end(),
        }
    }
}

/// `n` bases copied from `at` forwards, or as the reverse complement backwards from
/// it.
#[derive(Debug, Clone, Copy)]
struct Copy {
    at: usize,
    n: usize,
    rc: bool,
}

impl Copy {
    /// The base a longer copy would have continued with after skipping one, if there
    /// is one.
    fn resume(self) -> Option<usize> {
        if self.rc {
            self.at.checked_sub(self.n + 1)
        } else {
            self.at.checked_add(self.n + 1)
        }
    }
}

#[derive(Debug)]
enum Token {
    /// One uncopied base, then `n` copied from where the last copy would be.
    Resume(usize),
    /// Some uncopied bases, then a copy.
    Fresh(usize, Copy),
}

#[derive(Default, Debug)]
struct Segment {
    tokens: Vec<Token>,
    uncopied: Vec<u8>,
}

/// Parse bases `a..b` of `new`. `ix` indexes the source.
fn parse(new: &PackedSeq, a: usize, b: usize, source: Source<'_>, ix: &Index) -> Segment {
    let src = &source.reference().seq;
    let mut seeds = Vec::new();
    let mut bases = Vec::new();
    new.unpack_into(a, b - a, &mut bases);
    sampled_kmers(&bases, ix.sample_bits(), |i, h, rev| {
        seeds.push((a + i, h, rev));
    });
    let mut seeds = seeds.into_iter().peekable();
    let mut out = Segment::default();
    let src_end = source.reference().end();
    // Longest forward copy to `i` from `q`, and longest reverse one.
    let forward = |i: usize, q: usize| match source {
        Source::Before(_) => new.common_prefix(i, src, q, b - i),
        Source::Other(_) => new.common_prefix(i, src, q, (b - i).min(src_end - q)),
    };
    let reverse = |i: usize, q: usize| new.common_prefix_rc(i, src, q, (b - i).min(q + 1 - PAD));

    let mut i = a; // next base to code
    let mut last: Option<Copy> = None; // the copy that ended at `i`
    while i < b {
        // A copy that stopped at a substitution usually carries on after it.
        if let Some((q, rc)) = last.take().and_then(|c| Some((c.resume()?, c.rc)))
            && i + 1 < b
            && q >= PAD
            && source.knows(q, i + 1)
        {
            let n = if rc {
                reverse(i + 1, q)
            } else {
                forward(i + 1, q)
            };
            if n >= MIN_RESUME {
                out.uncopied.push(SYM2BASE[new.code(i) as usize]);
                out.tokens.push(Token::Resume(n));
                i += 1 + n;
                last = Some(Copy { at: q, n, rc });
                continue;
            }
        }
        while seeds.next_if(|s| s.0 < i).is_some() {}
        let Some((p, h, rev)) = seeds.next() else {
            break;
        };
        let mut best: Option<(usize, Copy)> = None;
        ix.lookup(h, |q, qrev| {
            if !source.knows(q, p) {
                return;
            }
            // Extend back over bases not yet coded, then forward.
            let (at, start, n) = if rev == qrev {
                let mut k = 0;
                while p - k > i && q - k > PAD && new.code(p - k - 1) == src.code(q - k - 1) {
                    k += 1;
                }
                (q - k, p - k, forward(p - k, q - k))
            } else {
                let q = q + K - 1;
                let mut k = 0;
                while p - k > i
                    && source.knows(q + k + 1, p - k - 1)
                    && new.code(p - k - 1) == 3 - src.code(q + k + 1)
                {
                    k += 1;
                }
                if !source.knows(q + k, p - k) {
                    return;
                }
                (q + k, p - k, reverse(p - k, q + k))
            };
            if n >= MIN_COPY && best.is_none_or(|(_, c)| n > c.n) {
                let rc = rev != qrev;
                best = Some((start, Copy { at, n, rc }));
            }
        });
        if let Some((start, c)) = best {
            new.unpack_into(i, start - i, &mut out.uncopied);
            out.tokens.push(Token::Fresh(start - i, c));
            i = start + c.n;
            last = Some(c);
        }
    }
    new.unpack_into(i, b - i, &mut out.uncopied);
    out
}

/// PROTOTYPE: about how many bits a stretch of new sequence takes.
pub(crate) fn bits(
    new: &PackedSeq,
    (a, b): (usize, usize),
    source: Source<'_>,
    ix: &Index,
) -> usize {
    let s = parse(new, a, b, source, ix);
    let token = |t: &Token| match t {
        Token::Resume(_) => 12,
        Token::Fresh(..) => 52,
    };
    s.tokens.iter().map(token).sum::<usize>() + 2 * s.uncopied.len()
}

struct Models {
    resume: Flag,
    rc: Flag,
    resumed: Number,
    uncopied: Number,
    copied: Number,
    /// Bits in a source position.
    position_bits: u32,
}

impl Models {
    /// `limit` is above every source position.
    fn new(limit: usize) -> Self {
        Models {
            resume: Flag::EVEN,
            rc: Flag::EVEN,
            resumed: Number::new(),
            uncopied: Number::new(),
            copied: Number::new(),
            position_bits: usize::BITS - limit.leading_zeros(),
        }
    }

    /// Code a token. The decoder passes anything.
    fn token<C: Coder>(&mut self, c: &mut C, t: &Token) -> Token {
        let known = match *t {
            Token::Resume(n) => (
                0,
                Copy {
                    at: 0,
                    n,
                    rc: false,
                },
            ),
            Token::Fresh(u, copy) => (u, copy),
        };
        if self.resume.code(c, matches!(t, Token::Resume(_))) {
            return Token::Resume(self.resumed.code(c, known.1.n as u64) as usize);
        }
        let u = self.uncopied.code(c, known.0 as u64) as usize;
        let n = self.copied.code(c, known.1.n as u64) as usize;
        let rc = self.rc.code(c, known.1.rc);
        let at = c.raw(known.1.at as u64, self.position_bits) as usize;
        Token::Fresh(u, Copy { at, n, rc })
    }
}

/// The copies found in a stretch of new sequence, not yet coded.
#[derive(Debug)]
pub(crate) struct Parsed {
    segments: Vec<Segment>,
    /// The length of the reference copied from, which sets the width of a position.
    limit: usize,
}

/// Find the copies in bases `from..to` of `new`, to be coded by [`Parsed::encode`]
/// once `source` and `ix` are free to change.
pub(crate) fn parse_all(
    new: &PackedSeq,
    (from, to): (usize, usize),
    source: Source<'_>,
    ix: &Index,
) -> Parsed {
    let starts: Vec<usize> = (from..to).step_by(SEGMENT).collect();
    Parsed {
        segments: starts
            .par_iter()
            .map(|&a| parse(new, a, (a + SEGMENT).min(to), source, ix))
            .collect(),
        limit: source.reference().len(),
    }
}

impl Parsed {
    /// Roughly how many bytes [`Parsed::encode`] will make of this, rather more than less.
    pub(crate) fn size_hint(&self) -> usize {
        let bytes = |s: &Segment| s.tokens.len() * 6 + s.uncopied.len() / 4;
        self.segments.iter().map(bytes).sum()
    }

    /// Code them: the bytes [`encode`] would have written.
    pub(crate) fn encode(self, out: &mut Vec<u8>) -> Result<()> {
        encode_segments(self.limit, std::iter::once(self.segments), out)
    }
}

/// Code bases `from..to` of `new`.
pub(crate) fn encode(
    new: &PackedSeq,
    (from, to): (usize, usize),
    source: Source<'_>,
    ix: &Index,
    out: &mut Vec<u8>,
) -> Result<()> {
    let starts: Vec<usize> = (from..to).step_by(SEGMENT).collect();
    let groups = starts.chunks(SEGMENTS_AT_ONCE).map(|group| {
        group
            .par_iter()
            .map(|&a| parse(new, a, (a + SEGMENT).min(to), source, ix))
            .collect()
    });
    encode_segments(source.reference().len(), groups, out)
}

/// Code parsed segments, in order, whatever groups they come in.
fn encode_segments(
    limit: usize,
    groups: impl Iterator<Item = Vec<Segment>>,
    out: &mut Vec<u8>,
) -> Result<()> {
    let mut e = Encoder::new();
    let mut m = Models::new(limit);
    let mut uncopied = Vec::new();
    let mut parts = Vec::new();
    let mut total = 0u64;
    for segments in groups {
        for s in segments {
            e.raw(s.tokens.len() as u64, 32);
            e.raw(s.uncopied.len() as u64, 32);
            for t in &s.tokens {
                m.token(&mut e, t);
            }
            total += s.uncopied.len() as u64;
            uncopied.extend_from_slice(&s.uncopied);
        }
        if uncopied.len() >= PART * PARTS_AT_ONCE {
            let whole = uncopied.len() / PART * PART;
            encode_parts(&uncopied[..whole], total as usize, &mut parts)?;
            uncopied.drain(..whole);
        }
    }
    encode_parts(&uncopied, total as usize, &mut parts)?;
    let tokens = e.finish();
    write_varint(out, tokens.len() as u64);
    out.extend_from_slice(&tokens);
    write_varint(out, total);
    out.extend_from_slice(&parts);
    Ok(())
}

/// Where decoded sequence goes, and where its copies come from.
pub(crate) enum Target<'a> {
    /// Append to a reference that is open, copying from what it holds.
    Extend(&'a mut PackedSeq),
    /// Append to `.0`, copying from `.1`.
    Rewrite(&'a mut PackedSeq, &'a Reference),
}

impl Target<'_> {
    fn out(&mut self) -> &mut PackedSeq {
        match self {
            Target::Extend(s) | Target::Rewrite(s, _) => s,
        }
    }

    /// Append a copy, or fail if it refers to bases that do not exist.
    fn copy(&mut self, c: Copy) -> Result<()> {
        const BAD: Error = Error::Malformed("copy from outside the reference");
        let known = match self {
            Target::Extend(s) => s.len(),
            Target::Rewrite(_, old) => old.len(),
        };
        if c.at >= known || (c.rc && c.n > c.at + 1) {
            return Err(BAD);
        }
        match self {
            // A forward copy may run into the bases it appends.
            Target::Extend(s) if !c.rc => s.extend_from_self(c.at, c.n),
            Target::Rewrite(s, old) if !c.rc => {
                if c.n > known - c.at {
                    return Err(BAD);
                }
                s.extend_from(&old.seq, c.at, c.n);
            }
            _ => {
                let mut done = 0;
                while done < c.n {
                    let n = (c.n - done).min(32);
                    let w = match self {
                        Target::Extend(s) => s.revcomp_ending(c.at - done, n),
                        Target::Rewrite(_, old) => old.seq.revcomp_ending(c.at - done, n),
                    };
                    self.out().push_word(w, n);
                    done += n;
                }
            }
        }
        Ok(())
    }
}

/// The bases of a stream written by [`encode`] that are not copied. They depend on
/// nothing, so they can be decoded before the sequence that the rest are copied from is
/// there.
#[derive(Debug)]
pub(crate) struct Uncopied {
    bases: PackedSeq,
    /// Bytes of input left after them.
    rest: usize,
}

impl Uncopied {
    /// Decode those of the stream `r` is at. A stream of `n` bases holds no more.
    pub(crate) fn decode(r: &mut ByteReader<'_>, n: usize) -> Result<Self> {
        r.take_stream()?;
        Self::after_tokens(r, n)
    }

    fn after_tokens(r: &mut ByteReader<'_>, n: usize) -> Result<Self> {
        let count = usize::try_from(r.varint()?).ok().filter(|&c| c <= n);
        let bases = decode_parts(r, count.ok_or(BAD_TOKENS)?)?;
        let rest = r.rest().len();
        Ok(Uncopied { bases, rest })
    }
}

const BAD_TOKENS: Error = Error::Malformed("bad reference tokens");

/// Decode `n` bases written by [`encode`]. The caller has checked `n` against its
/// limit; no more than that is appended. `ahead` is what [`Uncopied::decode`] made of
/// the same stream, if it has been called.
pub(crate) fn decode(
    r: &mut ByteReader<'_>,
    mut target: Target<'_>,
    n: usize,
    ahead: Option<Uncopied>,
) -> Result<()> {
    const BAD: Error = BAD_TOKENS;
    let tokens = r.take_stream()?;
    let uncopied = match ahead {
        Some(u) => {
            let skip = r.rest().len().checked_sub(u.rest).ok_or(BAD)?;
            r.take(skip)?;
            u.bases
        }
        None => Uncopied::after_tokens(r, n)?.bases,
    };
    let mut d = Decoder::new(tokens);
    let start = target.out().len();
    let end = start + n;
    // The positions the encoder allowed for: its reference, trailing padding included.
    let limit = match &target {
        Target::Extend(_) => end + PAD,
        Target::Rewrite(_, old) => old.len(),
    };
    let mut m = Models::new(limit);
    let mut used = 0usize; // of `uncopied`
    let literal = |target: &mut Target<'_>, used: &mut usize, k: usize| -> Result<()> {
        if k > uncopied.len() - *used || k > end - target.out().len() {
            return Err(BAD);
        }
        target.out().extend_from(&uncopied, *used, k);
        *used += k;
        Ok(())
    };
    while target.out().len() < end {
        let tokens = d.raw(32);
        let own = d.raw(32) as usize;
        let own_end = used.checked_add(own).ok_or(BAD)?;
        let before = target.out().len();
        let mut last: Option<Copy> = None;
        for _ in 0..tokens {
            let c = match m.token(&mut d, &Token::Resume(0)) {
                Token::Resume(n) => {
                    let c = last.ok_or(BAD)?;
                    literal(&mut target, &mut used, 1)?;
                    let at = c.resume().ok_or(BAD)?;
                    Copy { at, n, rc: c.rc }
                }
                Token::Fresh(u, c) => {
                    literal(&mut target, &mut used, u)?;
                    c
                }
            };
            // An empty copy would let a short stream loop without output.
            if c.n == 0 || c.n > end - target.out().len() || d.overrun() {
                return Err(BAD);
            }
            target.copy(c)?;
            last = Some(c);
        }
        let rest = own_end.checked_sub(used).ok_or(BAD)?;
        literal(&mut target, &mut used, rest)?;
        if target.out().len() == before || d.overrun() {
            return Err(BAD);
        }
    }
    if used != uncopied.len() || !d.finished() {
        return Err(BAD);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{Rng, mutate, random_bases};
    use fqxv_dna::revcomp;
    use proptest::prelude::*;

    /// Sequence built from copies of itself and of `old`, some reversed, some edited.
    fn related(old: &[u8], seed: u64, pieces: usize) -> Vec<u8> {
        let mut r = Rng(seed);
        let mut new: Vec<u8> = Vec::new();
        for _ in 0..pieces {
            let from = if r.below(2) == 0 || new.len() < 50 {
                old
            } else {
                &new
            };
            let n = r.below(3000).min(from.len());
            let at = r.below(from.len() - n + 1);
            let mut s = from[at..at + n].to_vec();
            if n > 100 {
                s = mutate(&s, n / 100, r.next());
            }
            if r.below(2) == 0 {
                s = revcomp(&s);
            }
            new.extend(s);
            let n = r.below(60);
            new.extend(random_bases(n, r.next()));
            if r.below(5) == 0 {
                new.extend(b"ACGTTGA".repeat(r.below(50)));
            }
        }
        new
    }

    fn extend(old: &[u8], new: &[u8]) -> (Vec<u8>, Reference) {
        let mut rf = Reference::from_bases(old).unwrap();
        let from = rf.end();
        rf.open();
        rf.seq.extend_bases(new);
        rf.close();
        let ix = Index::build(&rf, 1);
        let mut out = Vec::new();
        encode(
            &rf.seq,
            (from, rf.end()),
            Source::Before(&rf),
            &ix,
            &mut out,
        )
        .unwrap();
        (out, rf)
    }

    fn unextend(src: &[u8], old: &[u8], n: usize) -> Result<Reference> {
        let mut rf = Reference::from_bases(old).unwrap();
        rf.open();
        decode(
            &mut ByteReader::new(src),
            Target::Extend(&mut rf.seq),
            n,
            None,
        )?;
        rf.close();
        Ok(rf)
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn extension_round_trips(seed: u64, pieces in 0usize..12, n in 0usize..5000) {
            let old = random_bases(n, seed);
            let new = related(&old, seed, pieces);
            let (bytes, rf) = extend(&old, &new);
            prop_assert_eq!(unextend(&bytes, &old, new.len()).unwrap(), rf);
        }

        #[test]
        fn rewrite_round_trips(seed: u64, pieces in 0usize..12, n in 1usize..5000) {
            let old = Reference::from_bases(&random_bases(n, seed)).unwrap();
            let mut ascii = Vec::new();
            old.seq.unpack_into(PAD, n, &mut ascii);
            let new = PackedSeq::from_bases(&related(&ascii, seed, pieces));
            let ix = Index::build(&old, 1);
            let mut bytes = Vec::new();
            encode(&new, (0, new.len()), Source::Other(&old), &ix, &mut bytes).unwrap();
            let mut back = PackedSeq::new();
            let mut r = ByteReader::new(&bytes);
            decode(&mut r, Target::Rewrite(&mut back, &old), new.len(), None).unwrap();
            prop_assert!(r.rest().is_empty());
            prop_assert_eq!(back, new);
        }

        #[test]
        fn damage_never_panics(seed: u64, hits in proptest::collection::vec((any::<usize>(), any::<u8>()), 1..6)) {
            let old = random_bases(3000, seed);
            let new = related(&old, seed, 5);
            let (mut bytes, _) = extend(&old, &new);
            for (i, b) in hits {
                let n = bytes.len();
                bytes[i % n] = b;
            }
            if let Ok(rf) = unextend(&bytes, &old, new.len()) {
                prop_assert_eq!(rf.end(), PAD + old.len() + new.len());
            }
        }
    }

    #[test]
    fn copies_are_found() {
        let old = random_bases(200_000, 5);
        let new = mutate(&revcomp(&old), 200, 6);
        let (bytes, _) = extend(&old, &new);
        assert!(bytes.len() < 1000, "{} bytes", bytes.len());
    }
}
