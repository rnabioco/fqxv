//! Match-model sequence coder for long reads: predicts each base from an earlier
//! copy of the same locus and codes only whether the prediction held.
//!
//! At ordinary coverage, low-error long reads (PacBio HiFi) overlap each other over
//! kilobases, interrupted every few hundred bases by an error. An LZ coder pays for
//! a distance and a length at every interruption and cannot copy from the opposite
//! strand, where half of all overlaps are. This coder instead:
//!
//! - finds copies through a table of canonical k-mers that the decoder rebuilds as
//!   it goes, so one lookup finds forward **and** reverse-complement copies and
//!   neither distances nor lengths are stored;
//! - codes one adaptive hit/miss flag per base, conditioned on how long the copy has
//!   held, its recent misses, and whether a second copy agrees;
//! - after a miss, looks ahead (encoder only) and signals how the copy continues:
//!   substitution, inserted base, 1-3 deleted bases, or dropped;
//! - follows a second, *alternate* copy as a second opinion and an instant failover
//!   when the primary copy's source read ends;
//! - codes bases with no copy, and the base after a miss with the refuted symbols
//!   excluded, from a small order-k model.
//!
//! Reads never copy across a read boundary, and all state is confined to one call,
//! so blocks stay independent.
//!
//! # Stream
//!
//! ```text
//! [1] version (1)
//! [1] k           seed length in bases, 8..=32
//! [1] sample      k-mers are indexed when the low `sample` bits of their hash are 0
//! [1] table_bits  log2 of the seed table's entries
//! [1] order       order of the background model, 1..=12
//! [ ] read lengths (`fqxv_bytes::write_lens`)
//! [ ] exceptions  [varint n] then n runs of [varint gap][varint run][1 byte]
//! [ ] range-coded payload
//! ```
//!
//! Non-ACGT bytes are coded as `A` and restored from the exception runs. Encode and
//! decode run the same model loop ([`Model::run`]) over a [`Coder`] that either
//! writes or reads the range coder, so the two cannot drift apart.
//!
//! Memory, both directions, is one byte per base plus the seed table, which the
//! encoder sizes at up to one more (the decoder accepts two).
//!
//! ```
//! let lens = [8u32, 9];
//! let seq = b"ACGTACGTTTGNNNACG";
//! let coded = fqxv_seq::matchcm::encode(&lens, seq).unwrap();
//! let (l, s) = fqxv_seq::matchcm::decode(&coded).unwrap();
//! assert_eq!((&l[..], &s[..]), (&lens[..], &seq[..]));
//! ```

use fqxv_bytes::{write_lens, write_varint};
use fqxv_dna::{BASE_LUT, SYM2BASE};
use fqxv_range::lens;
use fqxv_range::{Decoder, Encoder, OVERRUN_CHECK};

use crate::{ByteReader, Error, OVERRUN, Result, log2_floor};

const VERSION: u8 = 1;

/// Most bases one stream can hold: a table entry packs a position and a strand bit
/// into a `u32`, with 0 reserved for "empty".
pub const MAX_BASES: usize = (1 << 31) - 1;

/// Upper bound on bases per payload byte, the decompression-bomb guard. A hit flag
/// is capped at probability `1 - P_MIN / P_TOT`, so a base costs at least 0.0007
/// bits (11.4k bases per byte).
const MAX_BASES_PER_BYTE: usize = 1 << 14;

/// Scale of the adaptive binary probabilities.
const P_BITS: u32 = 15;
const P_TOT: u32 = 1 << P_BITS;
/// Least probability either outcome of a flag can reach.
const P_MIN: u32 = 16;
/// Adaptation shift of every flag except [`Flags::alt_hit`].
const RATE: u32 = 5;

/// Bases of verified context at which a longer match stops counting.
const VERIFY_MAX: usize = 32;

/// History bytes hold a 2-bit base plus this flag on the first base of each read.
const START: u8 = 4;

/// Model parameters, stored in the stream header.
#[derive(Debug, Clone, Copy)]
struct Params {
    k: usize,
    sample: u32,
    table_bits: u32,
    order: usize,
}

const MIN_TABLE_BITS: u32 = 12;

/// Largest seed table allowed for a block: two bytes per base. The decoder enforces
/// it too, so a small stream cannot demand a large table.
fn max_table_bits(bases: usize) -> u32 {
    log2_floor(bases).saturating_sub(1).max(MIN_TABLE_BITS)
}

impl Params {
    /// Chosen on a 256 Mbase Revio WGS block. The bases the match model leaves
    /// over are mostly sequence seen for the first time, which a short context
    /// learns fastest: order 6 beats order 11 with a hashed order-18 tier by 7.6%
    /// of the stream.
    fn for_block(bases: usize) -> Self {
        Params {
            k: 20,
            sample: 2,
            table_bits: (max_table_bits(bases) - 1).max(MIN_TABLE_BITS),
            order: 6,
        }
    }

    fn write(self, out: &mut Vec<u8>) {
        out.extend_from_slice(&[
            VERSION,
            self.k as u8,
            self.sample as u8,
            self.table_bits as u8,
            self.order as u8,
        ]);
    }

    fn read(r: &mut ByteReader<'_>) -> Result<Self> {
        if r.u8()? != VERSION {
            return Err(Error::Malformed("matchcm: unsupported version"));
        }
        let p = Params {
            k: usize::from(r.u8()?),
            sample: u32::from(r.u8()?),
            table_bits: u32::from(r.u8()?),
            order: usize::from(r.u8()?),
        };
        if !(8..=32).contains(&p.k)
            || p.sample > 16
            || !(MIN_TABLE_BITS..=31).contains(&p.table_bits)
            || !(1..=12).contains(&p.order)
        {
            return Err(Error::Malformed("matchcm: parameters out of range"));
        }
        Ok(p)
    }
}

// --- range-coder direction ------------------------------------------------------

/// One side of the coder. The encoder writes the `known` symbol; the decoder
/// ignores it and returns what it reads.
trait Coder {
    const ENCODES: bool;
    /// Code a binary event whose probability of `true` is `p / P_TOT`.
    fn flag(&mut self, p: u32, known: bool) -> bool;
    /// Code a base under frequencies `f`, of which at least one is nonzero.
    fn base(&mut self, f: [u32; 4], known: usize) -> usize;
    /// Whether the stream ended before what has been read from it.
    fn overrun(&self) -> bool {
        false
    }
}

impl Coder for Encoder {
    const ENCODES: bool = true;
    #[inline]
    fn flag(&mut self, p: u32, known: bool) -> bool {
        if known {
            self.encode(0, p, P_TOT);
        } else {
            self.encode(p, P_TOT - p, P_TOT);
        }
        known
    }
    #[inline]
    fn base(&mut self, f: [u32; 4], known: usize) -> usize {
        let cum = f[..known].iter().sum();
        self.encode(cum, f[known], f.iter().sum());
        known
    }
}

impl Coder for Decoder<'_> {
    const ENCODES: bool = false;
    #[inline]
    fn flag(&mut self, p: u32, _known: bool) -> bool {
        self.decode_bit(p, P_BITS) == 1
    }
    #[inline]
    fn base(&mut self, f: [u32; 4], _known: usize) -> usize {
        let c = [f[0], f[0] + f[1], f[0] + f[1] + f[2]];
        let (unit, offset) = self.scale(c[2] + f[3]);
        let mut s = c.iter().filter(|&&c| offset >= c * unit).count();
        // Only a corrupt stream points past the total; never consume an interval of
        // zero width, which would stall the range coder.
        while f[s] == 0 {
            s = (s + 3) % 4;
        }
        self.decode(if s == 0 { 0 } else { c[s - 1] }, f[s]);
        s
    }
    #[inline]
    fn overrun(&self) -> bool {
        Decoder::overrun(self)
    }
}

/// An adaptive binary probability of `true`.
#[derive(Clone, Copy)]
struct Flag(u16);

impl Flag {
    const EVEN: Flag = Flag((P_TOT / 2) as u16);

    #[inline]
    fn code<C: Coder>(&mut self, io: &mut C, known: bool, rate: u32) -> bool {
        let p = u32::from(self.0);
        let bit = io.flag(p, known);
        self.0 = if bit {
            (p + ((P_TOT - p) >> rate)).min(P_TOT - P_MIN)
        } else {
            (p - (p >> rate)).max(P_MIN)
        } as u16;
        bit
    }
}

// --- background model -------------------------------------------------------------

/// Adaptive frequencies of the four bases.
#[derive(Clone, Copy)]
struct Freqs([u16; 4]);

impl Freqs {
    const MAX_TOT: u32 = 1 << 13;
    const STEP: u16 = 16;
    /// Total after four observations; colder contexts defer to the lower order.
    const WARM: u32 = 4 + 4 * Self::STEP as u32;

    #[inline]
    fn tot(self) -> u32 {
        self.0.iter().map(|&x| u32::from(x)).sum()
    }
    #[inline]
    fn update(&mut self, s: usize) {
        self.0[s] += Self::STEP;
        if self.tot() > Self::MAX_TOT {
            for x in &mut self.0 {
                *x = (*x + 1) >> 1;
            }
        }
    }
}

/// Order-k model with an order-k/2 fallback, for the bases no copy predicts. It
/// learns only from those.
struct Background {
    lo: Vec<Freqs>,
    hi: Vec<Freqs>,
}

impl Background {
    fn new(order: usize) -> Self {
        let table = |k: usize| vec![Freqs([1; 4]); 1 << (2 * k)];
        Background {
            lo: table((order / 2).max(1)),
            hi: table(order),
        }
    }

    /// Code one base after context `ctx`, given that it is none of `excluded`.
    #[inline]
    fn code<C: Coder>(
        &mut self,
        io: &mut C,
        ctx: u64,
        excluded: [Option<usize>; 2],
        known: usize,
    ) -> usize {
        let li = ctx as usize & (self.lo.len() - 1);
        let hi = ctx as usize & (self.hi.len() - 1);
        let m = if self.hi[hi].tot() >= Freqs::WARM {
            self.hi[hi]
        } else {
            self.lo[li]
        };
        let mut f = m.0.map(u32::from);
        for e in excluded.into_iter().flatten() {
            f[e] = 0;
        }
        let s = io.base(f, known);
        self.lo[li].update(s);
        self.hi[hi].update(s);
        s
    }
}

// --- copies -----------------------------------------------------------------------

/// A copy being followed: `at` is the history position whose base (complemented on
/// the reverse strand) is predicted next. A reverse copy walks backwards.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Copy {
    at: usize,
    fwd: bool,
}

/// The bases coded so far, `buf[..n]`. When encoding, `buf[n..]` already holds the
/// bases to come; only [`History::lookahead`] may read those.
struct History {
    buf: Vec<u8>,
    n: usize,
}

impl History {
    #[inline]
    fn known(&self, i: usize) -> Option<u8> {
        if i < self.n { Some(self.buf[i]) } else { None }
    }

    /// The base `c` predicts, or `None` once it has left the read it copies from.
    #[inline]
    fn predict(&self, c: Copy) -> Option<usize> {
        let b = self.known(c.at)?;
        if c.fwd {
            (b & START == 0).then_some(usize::from(b & 3))
        } else {
            Some(3 - usize::from(b & 3))
        }
    }

    /// `c` moved past the base it predicts, or `None` if that was the last one.
    #[inline]
    fn advance(&self, c: Copy) -> Option<Copy> {
        let b = self.known(c.at)?;
        if c.fwd {
            Some(Copy { at: c.at + 1, ..c })
        } else if b & START != 0 {
            None
        } else {
            Some(Copy {
                at: c.at.checked_sub(1)?,
                ..c
            })
        }
    }

    /// Encoder only: `(matches, steps)` of `c` against the next `window` bases of
    /// the read, which ends at `end`, following it without realignment.
    fn lookahead(&self, c: Option<Copy>, end: usize, window: usize) -> (u32, u32) {
        let (mut c, mut matches, mut steps) = (c, 0, 0);
        for &b in &self.buf[self.n..end.min(self.n + window)] {
            let Some(cur) = c else { break };
            let Some(p) = self.predict(cur) else { break };
            steps += 1;
            matches += u32::from(p == usize::from(b & 3));
            c = self.advance(cur);
        }
        (matches, steps)
    }

    /// How far (up to [`VERIFY_MAX`]) the bases ending at the newest one repeat the
    /// k-mer indexed at `j`, on its strand or the other. Below `k` the k-mer itself
    /// differs: a hash collision.
    #[inline]
    fn verify(&self, j: usize, k: usize, same_strand: bool) -> usize {
        let recent = self.buf[..self.n].iter().rev().take(VERIFY_MAX);
        if same_strand {
            recent
                .zip(self.buf[..=j].iter().rev())
                .take_while(|(a, b)| (*a ^ *b) & 3 == 0)
                .count()
        } else {
            recent
                .zip(&self.buf[j + 1 - k..self.n])
                .take_while(|(a, b)| (*a ^ *b) & 3 == 3)
                .count()
        }
    }
}

/// How a copy continues after a mispredicted base. `DELETED + n - 1` is an n-base
/// deletion.
const SUBSTITUTED: usize = 0;
const INSERTED: usize = 1;
const DELETED: usize = 2;
const DROPPED: usize = 5;

/// Encoder thresholds. They only shape what is signalled, so they can change
/// without a format change; the size is flat around these values.
///
/// Matches wanted in the 16 bases after a miss for the copy to be kept.
const KEEP_MATCHES: u32 = 8;
/// Percentage of the next 32 bases a new copy has to predict to be taken.
const TAKE_PERCENT: u32 = 50;

/// Bucket of a copy's current error-free run.
#[inline]
fn run_bucket(run: u32) -> usize {
    match run {
        0..=3 => run as usize,
        4..=5 => 4,
        6..=7 => 5,
        8..=11 => 6,
        12..=15 => 7,
        16..=23 => 8,
        24..=31 => 9,
        32..=63 => 10,
        64..=127 => 11,
        128..=255 => 12,
        256..=511 => 13,
        _ => 14,
    }
}
const RUN_BUCKETS: usize = 15;

/// Every adaptive flag of the match model.
struct Flags {
    /// The primary copy predicts the base: `[run][recent misses][alternate: none,
    /// agrees, disagrees]`.
    hit: [[[Flag; 3]; 4]; RUN_BUCKETS],
    /// The alternate is right, given that it disagreed with a primary that missed.
    alt_hit: [Flag; RUN_BUCKETS],
    /// What follows a miss: substituted, dropped, inserted, more than one deleted,
    /// more than two deleted.
    event: [[Flag; 5]; 4],
    /// A new copy is taken: `[verified length][a primary exists]`.
    take: [[Flag; 2]; VERIFY_MAX + 1],
}

/// What the model knows about a copy besides its position.
#[derive(Clone, Copy)]
struct Tracked {
    copy: Copy,
    /// Bases predicted correctly since the last miss.
    run: u32,
}

struct Model {
    p: Params,
    hist: History,
    /// Two entries per bucket, most recent first: `position << 1 | strand`, plus 1.
    table: Vec<u32>,
    flags: Flags,
    bg: Background,
}

/// A zero-filled vector that errors instead of aborting when it cannot be
/// allocated. The pages are untouched until used, so a stream that lies about its
/// size costs address space rather than memory.
pub(crate) fn zeroed<T: Zeroable>(n: usize) -> Result<Vec<T>> {
    let too_large = Error::Malformed("matchcm: stream too large to allocate");
    let Ok(layout) = std::alloc::Layout::array::<T>(n) else {
        return Err(too_large);
    };
    if layout.size() == 0 {
        return Ok(Vec::new());
    }
    // SAFETY: `layout` has nonzero size.
    let ptr = unsafe { std::alloc::alloc_zeroed(layout) };
    if ptr.is_null() {
        return Err(too_large);
    }
    // SAFETY: `ptr` came from the global allocator with the layout of `[T; n]`, and
    // all-zero bytes are a valid `T`.
    Ok(unsafe { Vec::from_raw_parts(ptr.cast::<T>(), n, n) })
}

/// Integers and arrays of them, for which all-zero bytes are a valid value.
pub(crate) trait Zeroable {}
impl Zeroable for u8 {}
impl Zeroable for u32 {}
impl Zeroable for [u16; 4] {}

#[inline]
pub(crate) fn mix64(x: u64) -> u64 {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 29;
    z = z.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z ^ (z >> 32)
}

impl Model {
    /// `buf` is the whole block when encoding and zeros when decoding.
    fn new(p: Params, buf: Vec<u8>) -> Result<Self> {
        Ok(Model {
            p,
            hist: History { buf, n: 0 },
            table: zeroed(1 << p.table_bits)?,
            flags: Flags {
                hit: [[[Flag((P_TOT * 15 / 16) as u16); 3]; 4]; RUN_BUCKETS],
                alt_hit: [Flag::EVEN; RUN_BUCKETS],
                event: [[Flag::EVEN; 5]; 4],
                take: [[Flag((P_TOT * 3 / 4) as u16); 2]; VERIFY_MAX + 1],
            },
            bg: Background::new(p.order),
        })
    }

    /// Code every base. Afterwards the history holds the block's bases, unless the stream
    /// has ended before them.
    fn run<C: Coder>(&mut self, io: &mut C, lens: &[u32]) {
        let k = self.p.k;
        let kmask = u64::MAX >> (64 - 2 * k);
        let sample_mask = (1u64 << self.p.sample) - 1;
        let bucket_shift = 65 - self.p.table_bits;

        // The last 32 bases, newest lowest, and the reverse complement of the last k.
        let (mut ctx, mut rc) = (0u64, 0u64);
        let mut end = 0;
        for &len in lens {
            end += len as usize;
            let start = self.hist.n;
            // Copies and k-mers never carry over from the previous read.
            let mut primary: Option<Tracked> = None;
            let mut alt: Option<Tracked> = None;
            // One bit per base, set on a miss of the primary, newest lowest.
            let mut misses = 0u32;

            while self.hist.n < end {
                let i = self.hist.n;
                if (i - start).is_multiple_of(OVERRUN_CHECK) && io.overrun() {
                    return;
                }
                let known = usize::from(self.hist.buf[i] & 3);

                // 1. Predict and code.
                let mut guess = primary.and_then(|t| self.hist.predict(t.copy));
                let mut alt_guess = alt.and_then(|t| self.hist.predict(t.copy));
                if alt_guess.is_none() {
                    alt = None;
                }
                if guess.is_none() {
                    // The primary's source read ran out: fail over.
                    primary = alt.take();
                    guess = alt_guess.take();
                    if primary.is_some() {
                        misses = 0;
                    }
                }
                let (sym, missed) = match (primary, guess) {
                    (Some(t), Some(g)) => {
                        let (s, hit) =
                            self.code_with_copy(io, ctx, t.run, misses, g, alt, alt_guess, known);
                        (s, !hit)
                    }
                    _ => (self.bg.code(io, ctx, [None, None], known), false),
                };
                let alt_right = alt_guess == Some(sym);

                // 2. Extend the history.
                let prev = (ctx & 3) as usize;
                self.hist.buf[i] = sym as u8 | if i == start { START } else { 0 };
                self.hist.n += 1;
                ctx = (ctx << 2) | sym as u64;
                rc = (rc >> 2) | ((3 - sym as u64) << (2 * (k - 1)));

                // 3. Advance the copies.
                if let Some(t) = primary {
                    let step = |t: Tracked| {
                        self.hist.advance(t.copy).map(|copy| Tracked {
                            copy,
                            run: t.run.saturating_add(1),
                        })
                    };
                    let alt_next = alt.filter(|_| alt_right).and_then(step);
                    if missed && alt_right {
                        // Follow the copy that was right. The table supplies a new
                        // alternate, often the old primary past its error.
                        primary = alt_next;
                        alt = None;
                        misses = 0;
                    } else {
                        alt = alt_next;
                        misses = misses << 1 | u32::from(missed);
                        primary = if missed {
                            self.code_event(io, t.copy, sym, prev, end)
                                .map(|copy| Tracked { copy, run: 0 })
                        } else {
                            step(t)
                        };
                    }
                }

                // 4. Index this k-mer and look for copies.
                let fw = ctx & kmask;
                if self.hist.n - start < k || fw == rc {
                    continue;
                }
                let canonical_fwd = fw < rc;
                let h = mix64(fw.min(rc));
                if h & sample_mask != 0 {
                    continue;
                }
                let slot = (h >> bucket_shift) as usize * 2;
                let earlier = [self.table[slot], self.table[slot + 1]];
                self.table[slot + 1] = earlier[0];
                self.table[slot] = ((i as u32) << 1 | u32::from(canonical_fwd)) + 1;

                let weak = primary.is_none() || misses.count_ones() >= 2;
                if !weak && alt.is_some() {
                    continue;
                }
                let [best, second] = self.candidates(earlier, canonical_fwd, primary);
                let Some(best) = best else { continue };
                if weak {
                    let take = C::ENCODES && self.should_take(best.copy, primary, end);
                    let f = &mut self.flags.take[best.run as usize][usize::from(primary.is_some())];
                    if f.code(io, take, RATE) {
                        primary = Some(best);
                        misses = 0;
                        alt = second;
                    }
                } else {
                    alt = Some(best);
                }
            }
        }
    }

    /// Code a base for which the primary copy guesses `guess`. Returns the base and
    /// whether the guess was right.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn code_with_copy<C: Coder>(
        &mut self,
        io: &mut C,
        ctx: u64,
        run: u32,
        misses: u32,
        guess: usize,
        alt: Option<Tracked>,
        alt_guess: Option<usize>,
        known: usize,
    ) -> (usize, bool) {
        let recent = (misses & 0xFFFF).count_ones().min(3) as usize;
        let second = match alt_guess {
            None => 0,
            Some(a) if a == guess => 1,
            Some(_) => 2,
        };
        let f = &mut self.flags.hit[run_bucket(run)][recent][second];
        if f.code(io, known == guess, RATE) {
            return (guess, true);
        }
        let dissent = alt.zip(alt_guess).filter(|&(_, a)| a != guess);
        if let Some((alt, a)) = dissent {
            let f = &mut self.flags.alt_hit[run_bucket(alt.run)];
            if f.code(io, known == a, 4) {
                return (a, false);
            }
        }
        let excluded = [Some(guess), dissent.map(|(_, a)| a)];
        (self.bg.code(io, ctx, excluded, known), false)
    }

    /// After `copy` mispredicted the base just coded (`sym`, following `prev`), code
    /// how it continues. Returns the realigned copy, or `None` if it is dropped.
    fn code_event<C: Coder>(
        &mut self,
        io: &mut C,
        copy: Copy,
        sym: usize,
        prev: usize,
        end: usize,
    ) -> Option<Copy> {
        let h = &self.hist;
        let next = |c: Option<Copy>| c.and_then(|c| h.advance(c));
        let predicts_sym = |c: Option<Copy>| c.and_then(|c| h.predict(c)) == Some(sym);
        let sub = next(Some(copy));
        let del1 = next(sub);
        let del2 = next(del1);
        let after = [sub, Some(copy), del1, del2, next(del2)];

        let mut choice = DROPPED;
        if C::ENCODES {
            let mut best = 0;
            for (e, &c) in after.iter().enumerate() {
                // A deletion has to explain the base just coded.
                if e >= DELETED && !predicts_sym(if e == DELETED { sub } else { after[e - 1] }) {
                    continue;
                }
                let (matches, steps) = h.lookahead(c, end, 16);
                if steps > 0 && matches >= KEEP_MATCHES.min(steps) && matches > best {
                    best = matches;
                    choice = e;
                }
            }
        }

        let cx = usize::from(prev == sym) * 2 + usize::from(predicts_sym(sub));
        let [is_sub, is_drop, is_ins, del_2, del_3] = &mut self.flags.event[cx];
        let event = if is_sub.code(io, choice == SUBSTITUTED, RATE) {
            SUBSTITUTED
        } else if is_drop.code(io, choice == DROPPED, RATE) {
            return None;
        } else if is_ins.code(io, choice == INSERTED, RATE) {
            INSERTED
        } else if !del_2.code(io, choice > DELETED, RATE) {
            DELETED
        } else {
            DELETED + 1 + usize::from(del_3.code(io, choice > DELETED + 1, RATE))
        };
        after[event]
    }

    /// The copies the table entries `earlier` stand for, longest verified context
    /// first and the more recent one on ties, leaving out the current primary.
    #[inline]
    fn candidates(
        &self,
        earlier: [u32; 2],
        canonical_fwd: bool,
        primary: Option<Tracked>,
    ) -> [Option<Tracked>; 2] {
        let k = self.p.k;
        let found = earlier.map(|e| {
            let e = e.checked_sub(1)?;
            let j = (e >> 1) as usize;
            let fwd = (e & 1 == 1) == canonical_fwd;
            let at = if fwd {
                j + 1
            } else if self.hist.buf[j + 1 - k] & START == 0 {
                j - k
            } else {
                return None; // the k-mer opens its read; nothing precedes it
            };
            let copy = Copy { at, fwd };
            if primary.is_some_and(|t| t.copy == copy) {
                return None;
            }
            let run = self.hist.verify(j, k, fwd);
            (run >= k && self.hist.predict(copy).is_some()).then_some(Tracked {
                copy,
                run: run as u32,
            })
        });
        match found {
            [None, b] => [b, None],
            [Some(a), Some(b)] if b.run > a.run => [Some(b), Some(a)],
            ordered => ordered,
        }
    }

    /// Encoder only: whether `new` predicts the bases to come well enough, and
    /// clearly better than the current primary, to switch to it.
    fn should_take(&self, new: Copy, primary: Option<Tracked>, end: usize) -> bool {
        let (matches, steps) = self.hist.lookahead(Some(new), end, 32);
        steps > 0
            && matches * 100 >= steps * TAKE_PERCENT
            && primary.is_none_or(|t| matches > self.hist.lookahead(Some(t.copy), end, 32).0 + 2)
    }
}

// --- framing ----------------------------------------------------------------------

/// Encode per-read sequences.
///
/// # Errors
/// [`Error::LengthMismatch`] if `lens` does not sum to `seq.len()`, and
/// [`Error::Malformed`] above [`MAX_BASES`].
pub fn encode(lens: &[u32], seq: &[u8]) -> Result<Vec<u8>> {
    let total: usize = lens.iter().map(|&l| l as usize).sum();
    if total != seq.len() {
        return Err(Error::LengthMismatch {
            lens: total,
            seq: seq.len(),
        });
    }
    if total > MAX_BASES {
        return Err(Error::Malformed("matchcm: too many bases"));
    }
    let p = Params::for_block(total);
    let mut out = Vec::new();
    p.write(&mut out);
    write_lens(&mut out, lens);
    write_exceptions(&mut out, seq);

    let syms = seq
        .iter()
        .map(|&b| match BASE_LUT[usize::from(b)] {
            s @ 0..=3 => s,
            _ => 0,
        })
        .collect();
    let mut enc = Encoder::new();
    Model::new(p, syms)?.run(&mut enc, lens);
    out.extend_from_slice(&enc.finish());
    Ok(out)
}

/// A stream from [`encode`] of reads of `lens`, with those lengths in `form`, as
/// [`recode_lens`](crate::recode_lens).
#[must_use]
pub fn recode_lens(stream: Vec<u8>, lens: &[u32], form: lens::Form) -> Vec<u8> {
    let total = lens.iter().map(|&l| l as usize).sum();
    let mut params = Vec::new();
    Params::for_block(total).write(&mut params);
    lens::replace(stream, params.len(), lens, form)
}

/// Inverse of [`encode`].
///
/// # Errors
/// [`Error::Malformed`] on a truncated or inconsistent stream.
pub fn decode(src: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
    let mut r = ByteReader::new(src);
    let p = Params::read(&mut r)?;
    let lens = lens::read(&mut r, usize::MAX, None)?;
    let total = lens
        .iter()
        .try_fold(0usize, |acc, &l| acc.checked_add(l as usize))
        .filter(|&t| t <= MAX_BASES)
        .ok_or(Error::Malformed("matchcm: declared length too large"))?;
    // Every bound is checked before anything is allocated from it.
    if total > (r.rest().len().saturating_add(4)).saturating_mul(MAX_BASES_PER_BYTE) {
        return Err(Error::Malformed(
            "matchcm: declared length exceeds payload capacity",
        ));
    }
    if p.table_bits > max_table_bits(total) {
        return Err(Error::Malformed("matchcm: table exceeds declared length"));
    }
    let exceptions = read_exceptions(&mut r, total)?;

    let mut model = Model::new(p, zeroed(total)?)?;
    let mut dec = Decoder::new(r.rest());
    model.run(&mut dec, &lens);
    if dec.overrun() {
        return Err(OVERRUN);
    }
    let mut seq = model.hist.buf;
    for b in &mut seq {
        *b = SYM2BASE[usize::from(*b & 3)];
    }
    for (at, run, byte) in exceptions {
        seq[at..at + run].fill(byte);
    }
    Ok((lens, seq))
}

/// Runs of equal non-ACGT bytes, each as its gap from the end of the previous run,
/// its length and the byte.
pub(crate) fn write_exceptions(out: &mut Vec<u8>, seq: &[u8]) {
    let mut runs: Vec<(usize, usize, u8)> = Vec::new();
    for (i, &b) in seq.iter().enumerate() {
        if BASE_LUT[usize::from(b)] <= 3 {
            continue;
        }
        match runs.last_mut() {
            Some((at, run, byte)) if *byte == b && *at + *run == i => *run += 1,
            _ => runs.push((i, 1, b)),
        }
    }
    write_varint(out, runs.len() as u64);
    let mut prev = 0;
    for (at, run, byte) in runs {
        write_varint(out, (at - prev) as u64);
        write_varint(out, run as u64);
        out.push(byte);
        prev = at + run;
    }
}

/// `(position, length, byte)` runs, all inside `total` bases.
pub(crate) fn read_exceptions(
    r: &mut ByteReader<'_>,
    total: usize,
) -> Result<Vec<(usize, usize, u8)>> {
    let n = r.varint()?;
    let mut runs = Vec::new();
    let mut end = 0usize;
    // Every run consumes input, so the loop ends with it whatever `n` claims.
    for _ in 0..n {
        let at = usize::try_from(r.varint()?)
            .ok()
            .and_then(|gap| end.checked_add(gap));
        let run = usize::try_from(r.varint()?).ok();
        let byte = r.u8()?;
        let (at, run) = at
            .zip(run)
            .filter(|&(at, run)| at.checked_add(run).is_some_and(|e| e <= total))
            .ok_or(Error::Malformed("matchcm: exception out of range"))?;
        end = at + run;
        runs.push((at, run, byte));
    }
    Ok(runs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    struct Rng(u64);
    impl Rng {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 % n as u64) as usize
        }
        fn genome(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
        }
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        fqxv_dna::revcomp(s)
    }

    /// `n` reads of `len` bases from a `genome`-base genome, `edits` errors each, on
    /// strand(s) `strands`.
    fn reads(
        seed: u64,
        genome: usize,
        n: usize,
        len: usize,
        edits: usize,
        strands: usize,
    ) -> (Vec<u32>, Vec<u8>) {
        let mut rng = Rng(seed);
        let g = rng.genome(genome);
        let (mut lens, mut seq) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let a = rng.below(genome - len);
            let mut r = g[a..a + len].to_vec();
            for _ in 0..edits {
                let q = rng.below(r.len() - 4);
                match rng.below(5) {
                    0 => r[q] = b"ACGT"[rng.below(4)],
                    1 => r.insert(q, r[q]),
                    2 => r.insert(q, b"ACGT"[rng.below(4)]),
                    3 => drop(r.drain(q..q + 1 + rng.below(3))),
                    _ => r[q] = b"Nnacgt"[rng.below(6)],
                }
            }
            if rng.below(strands) == 1 {
                r = revcomp(&r);
            }
            lens.push(r.len() as u32);
            seq.extend_from_slice(&r);
        }
        (lens, seq)
    }

    fn roundtrip(lens: &[u32], seq: &[u8]) -> usize {
        let coded = encode(lens, seq).unwrap();
        let (l, s) = decode(&coded).unwrap();
        assert_eq!(l, lens);
        assert!(s == seq, "sequence differs");
        coded.len()
    }

    #[test]
    fn overlapping_reads_with_errors_on_both_strands() {
        let (lens, seq) = reads(0x1234_5678_9ABC_DEF1, 40_000, 300, 3_000, 6, 2);
        let coded = roundtrip(&lens, &seq);
        // 22x coverage of 40 kb, so far below the 0.25 bytes a base costs alone.
        assert!(
            coded * 20 < seq.len(),
            "{coded} bytes for {} bases",
            seq.len()
        );
    }

    /// The table holds canonical k-mers, so the other strand must cost no more.
    #[test]
    fn reverse_complement_copies_are_found() {
        let one = reads(77, 40_000, 200, 3_000, 0, 1);
        let both = reads(77, 40_000, 200, 3_000, 0, 2);
        let (a, b) = (roundtrip(&one.0, &one.1), roundtrip(&both.0, &both.1));
        assert!(b * 10 < a * 11, "both strands {b} B, one strand {a} B");
    }

    #[test]
    fn edge_cases() {
        roundtrip(&[], b"");
        roundtrip(&[0], b"");
        roundtrip(&[0, 3, 0], b"ACN");
        roundtrip(&[5], b"nnnnn");
        roundtrip(&[1; 40], &[b'G'; 40]);
        // Its own reverse complement throughout, so no strand is canonical.
        roundtrip(&[4_000], &b"ACGT".repeat(1_000));
        roundtrip(&[70_000], &vec![b'A'; 70_000]);
        roundtrip(&[70_000], &vec![b'N'; 70_000]);
        let every_byte: Vec<u8> = (0..=255).collect();
        roundtrip(&[100, 156], &every_byte);
        assert!(matches!(
            encode(&[3], b"AC"),
            Err(Error::LengthMismatch { lens: 3, seq: 2 })
        ));
    }

    #[test]
    fn exception_runs_are_cheap() {
        let mut seq = Rng(5).genome(20_000);
        let plain = roundtrip(&[20_000], &seq);
        seq[5_000..9_000].fill(b'N');
        assert!(roundtrip(&[20_000], &seq) < plain);
    }

    /// Headers that ask for more than the stream can hold are refused before
    /// anything is allocated.
    /// A payload may hold far fewer bases than the bound on bases per byte allows.
    #[test]
    fn a_payload_that_ends_early_is_refused() {
        let mut coded = vec![VERSION, 20, 2, 12, 6];
        write_lens(&mut coded, &[1000, 3_000_000, 1000]);
        write_varint(&mut coded, 0);
        coded.extend_from_slice(&[0x5a; 400]);
        let e = decode(&coded).unwrap_err();
        assert!(
            matches!(e, Error::Malformed(m) if m.contains("payload ends")),
            "{e}"
        );

        let (lens, seq) = reads(5, 4_000, 20, 1_000, 2, 2);
        let coded = encode(&lens, &seq).unwrap();
        assert!(decode(&coded).is_ok());
        assert!(decode(&coded[..coded.len() - 1]).is_err());
    }

    #[test]
    fn oversized_claims_are_refused() {
        let header = |p: [u8; 5], lens: &[u32]| {
            let mut s = p.to_vec();
            write_lens(&mut s, lens);
            write_varint(&mut s, 0);
            s.extend_from_slice(&[0; 8]);
            s
        };
        let good = [VERSION, 20, 2, 12, 6];
        assert!(decode(&header(good, &[100])).is_ok());
        assert!(decode(&header(good, &[u32::MAX])).is_err());
        assert!(decode(&header(good, &[1 << 30; 4])).is_err());
        for bad in [
            [2, 20, 2, 12, 6],
            [VERSION, 7, 2, 12, 6],
            [VERSION, 33, 2, 12, 6],
            [VERSION, 20, 17, 12, 6],
            [VERSION, 20, 2, 1, 6],
            [VERSION, 20, 2, 13, 6],
            [VERSION, 20, 2, 12, 0],
            [VERSION, 20, 2, 12, 13],
        ] {
            assert!(decode(&header(bad, &[100])).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn exceptions_out_of_range_are_refused() {
        for runs in [
            &[(4u64, 1u64)][..],
            &[(0, 5)],
            &[(0, 2), (1, 2)],
            &[(u64::MAX, 1)],
            &[(1, u64::MAX)],
        ] {
            let mut s = vec![VERSION, 20, 2, 12, 6];
            write_lens(&mut s, &[4]);
            write_varint(&mut s, runs.len() as u64);
            for &(gap, run) in runs {
                write_varint(&mut s, gap);
                write_varint(&mut s, run);
                s.push(b'N');
            }
            s.extend_from_slice(&[0; 8]);
            assert!(decode(&s).is_err(), "{runs:?}");
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn roundtrip_reads(
            seed in 1u64..,
            genome in 200usize..5_000,
            n in 1usize..60,
            edits in 0usize..20,
        ) {
            let (lens, seq) = reads(seed, genome, n, genome / 3, edits, 2);
            roundtrip(&lens, &seq);
        }

        #[test]
        fn roundtrip_arbitrary_bytes(
            parts in proptest::collection::vec(proptest::collection::vec(any::<u8>(), 0..200), 0..30),
        ) {
            let lens: Vec<u32> = parts.iter().map(|p| p.len() as u32).collect();
            roundtrip(&lens, &parts.concat());
        }

        /// Low-complexity input: palindromic k-mers, copies overlapping their
        /// source, and every event path.
        #[test]
        fn roundtrip_low_complexity(
            unit in proptest::collection::vec(0usize..4, 1..6),
            noise in proptest::collection::vec((0usize..4_000, 0usize..4), 0..40),
            split in 1usize..3_999,
        ) {
            let mut seq: Vec<u8> = unit.iter().cycle().take(4_000).map(|&s| b"ACGT"[s]).collect();
            for (at, s) in noise {
                seq[at] = b"ACGT"[s];
            }
            roundtrip(&[split as u32, (4_000 - split) as u32], &seq);
        }

        #[test]
        fn decode_never_panics(
            bytes in proptest::collection::vec(any::<u8>(), 0..300),
            flips in proptest::collection::vec((any::<prop::sample::Index>(), any::<u8>()), 1..6),
        ) {
            let _ = decode(&bytes);
            let (lens, seq) = reads(9, 2_000, 12, 500, 4, 2);
            let mut coded = encode(&lens, &seq).unwrap();
            for (at, b) in flips {
                let at = at.index(coded.len());
                coded[at] ^= b;
            }
            let _ = decode(&coded);
            let _ = decode(&coded[..coded.len() / 2]);
        }
    }
}
