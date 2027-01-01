//! Nucleotide sequence coding via an order-k adaptive context model.
//!
//! Each base is one of A/C/G/T (2 bits) plus a fifth symbol for `N`; the model
//! conditions on the previous `k` ACGT bases and is range-coded ([`fqxv_range`]).
//! `N` — overwhelmingly the most common non-ACGT byte, and clustered in runs at
//! read ends — is coded directly by the model, so an `N` run costs almost
//! nothing and needs no side data. Rarer non-ACGT bytes (IUPAC codes, lowercase)
//! are coded as the same fifth symbol and their true byte is restored from a
//! small exception list, so the codec stays byte-exact. Non-ACGT symbols do
//! *not* advance the context: they neither pollute the model with a spurious
//! base nor cost one. Context carries across reads within a block (blocks stay
//! independent for parallelism).
//!
//! While an order-`k` context is still cold (few observations), the coder
//! escapes to a warm order-`k/2` model instead — most high-order contexts are
//! seen only a handful of times, so this cuts the cold-start tax. Both models
//! observe every symbol, so the decoder replays the same escape decisions.
//!
//! This is the sequence path for reads that are *not* reordered; the reordered
//! path lives in `fqxv-reorder`. Because the model is adaptive it uses the range
//! coder, not rANS (whose reverse encode can't carry adaptive state).
//!
//! ```
//! use fqxv_seq::{encode, decode};
//! let lens = [4u32, 5];
//! let seq = b"ACGTACGTN"; // note the trailing N
//! let enc = encode(&lens, seq, 6).unwrap();
//! let (out_lens, out_seq) = decode(&enc).unwrap();
//! assert_eq!(out_lens, lens);
//! assert_eq!(out_seq, seq);
//! ```

use fqxv_bytes::{ReaderError, write_lens, write_varint};
use fqxv_dna::{BASE_LUT, SYM2BASE};
use fqxv_range::lens;
use fqxv_range::{Decoder, Encoder, OVERRUN_CHECK, prefetch};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use thiserror::Error;

/// Errors returned by the sequence codec.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// The compressed stream was malformed or truncated.
    #[error("malformed sequence stream: {0}")]
    Malformed(&'static str),
    /// The provided lengths do not sum to the sequence-buffer size.
    #[error("read lengths ({lens}) do not match sequence bytes ({seq})")]
    LengthMismatch {
        /// Sum of the provided read lengths.
        lens: usize,
        /// Number of sequence bytes provided.
        seq: usize,
    },
}

/// The result type for this crate.
pub type Result<T> = std::result::Result<T, Error>;

/// Clean-room LZMA-class byte coder: large-window LZ77 with LZMA-style entropy
/// coding, a companion to the order-k context model for the *long-range*
/// redundancy the context model cannot copy. The framed [`lzma::encode`] /
/// [`lzma::decode`] code a whole `(lens, seq)` (the container's raw-LZMA sequence
/// method); the raw byte core [`lzma::encode_raw`] / [`lzma::decode_raw`] is used
/// by `fqxv-reorder`'s reference packer.
pub mod graphcm;
pub mod lzma;
pub mod matchcm;

const FORMAT_VERSION: u8 = 1;

/// Upper bound on bases per payload byte, the decompression-bomb guard. A model's total
/// is at most `1 << 13`, of which the other four symbols keep one each, so a base costs
/// at least 0.0007 bits (11.4k bases per byte).
const MAX_BASES_PER_BYTE: usize = 1 << 14;
/// What a decoder reports when a stream ends before the symbols it declares.
const OVERRUN: Error = Error::Malformed("payload ends before the declared bases");
/// Largest context order (4^11 contexts ≈ 4.2M models).
const MAX_ORDER: usize = 11;
/// Largest hashed high-order tier order. `2 * MAX_HASH_ORDER` bits must fit the
/// `u64` rolling context used to index the hash table.
const MAX_HASH_ORDER: usize = 24;
/// Largest hashed-tier table size (`1 << MAX_HASH_BITS` slots). Caps a hostile
/// header from requesting an enormous allocation before any decode happens.
const MAX_HASH_BITS: u32 = 26;
/// Odd multipliers for the hashed tier's index and collision-check (Fibonacci
/// hashing; the check uses an independent constant so index and check don't
/// correlate). See [`HashSlot`].
const HASH_MUL: u64 = 0x9E37_79B9_7F4A_7C15;
const CHECK_MUL: u64 = 0xD6E8_FEB8_6659_FD93;
/// Escape threshold: use the order-k model once its context total reaches this,
/// else fall back to the warm low-order model. A `NucModel` starts at `tot == 5`
/// and gains `STEP == 16` per observation, so this fires after ~4 observations —
/// below that the high-order context is too cold and the low-order model
/// predicts better. 69 was the sweep optimum across MiSeq/GAIIx/NovaSeq heads
/// (helps RNA-seq's many cold high-order contexts without over-escaping on
/// ultra-deep data). Tunable ratio knob.
const SEQ_ESCAPE_TOT: u32 = 69;

/// Order of the low-order fallback model, derived from the primary order so the
/// decoder reconstructs it from the stored `k` (no extra header byte).
#[inline]
fn lo_order(k: usize) -> usize {
    (k / 2).max(1)
}

/// `floor(log2(n))` for `n >= 1` (0 for `n == 0`), via the leading-zero count.
#[inline]
fn log2_floor(n: usize) -> u32 {
    (usize::BITS - 1).saturating_sub(n.leading_zeros())
}

/// Cap a requested context order to what the block's data can actually populate.
/// The dense model is a `4^k`-entry table allocated **and zeroed per block**; a
/// block of `bases` symbols visits at most `bases` distinct contexts, so a table
/// far larger than that is not just wasted memory but a per-block denial-of-service
/// lever — at 1 read/block the old fixed `4^11` (~4.2M-entry) table was memset once
/// per read, turning a trivial file into minutes of work. Returns `k` in
/// `1..=order` with `4^k <= max(bases, 4)`. Depends only on `bases`, so the archive
/// stays byte-identical no matter how blocks were split across threads, and normal
/// full-size blocks (millions of bases) keep the full requested order unchanged.
#[inline]
fn fit_order(order: usize, bases: usize) -> usize {
    // 4^k = 2^(2k) <= bases  <=>  k <= floor(log2(bases)) / 2.
    ((log2_floor(bases) / 2) as usize).clamp(1, order.clamp(1, MAX_ORDER))
}

/// Cap the hashed-tier table bits so `1 << hb` can't exceed the block's data —
/// same per-block-allocation reasoning as [`fit_order`]. A block too small to hold
/// even a one-slot table returns 0, which disables the tier.
#[inline]
fn fit_bits(bits: u32, bases: usize) -> u32 {
    bits.min(log2_floor(bases))
}

/// How many bases ahead the encoder prefetches. The context there is known
/// exactly; anything past ~8 covers a memory access, and 8..32 measure the same.
const PREFETCH_AHEAD: usize = 16;

/// The fifth model symbol: `N` (or any non-ACGT byte, restored via exceptions).
/// [`BASE_LUT`] returns `fqxv_dna::NON_ACGT` (255) for these bytes; the model
/// remaps that sentinel to `NSYM`.
const NSYM: usize = 4;

/// Compact adaptive 5-symbol frequency model driving the range coder.
///
/// The alphabet is A/C/G/T plus a fifth "N/other" symbol ([`NSYM`]). Same
/// increment and halving cap as `fqxv_range::SimpleModel::<5>`, so it emits the
/// same `(cum, freq, tot)` intervals and the stream stays byte-exact — but it
/// stores *only* the five frequencies (10 bytes) instead of also caching the
/// total. The order-k context index walks this array with a near-random access
/// pattern over up to 4^11 ≈ 4.2M entries, which the profile shows dominates
/// both encode and decode; a small entry keeps the memory traffic down. The
/// total is a 5-add recompute — far cheaper than the miss it rides alongside.
#[derive(Clone)]
struct NucModel {
    freq: [u16; 5],
}

impl NucModel {
    /// Total frequency cap; matches `SimpleModel::MAX_TOT`.
    const MAX_TOT: u32 = 1 << 13;
    /// Frequency increment applied to the observed symbol.
    const STEP: u16 = 16;

    #[inline]
    fn new() -> Self {
        NucModel { freq: [1; 5] }
    }

    #[inline]
    fn tot(&self) -> u32 {
        let f = &self.freq;
        u32::from(f[0]) + u32::from(f[1]) + u32::from(f[2]) + u32::from(f[3]) + u32::from(f[4])
    }

    /// The interval start of each symbol, and the total. Computed whole rather
    /// than scanned for: bases are near-random, so a scan's exit mispredicts.
    #[inline]
    fn cums(&self) -> ([u32; 5], u32) {
        let f = &self.freq;
        let c1 = u32::from(f[0]);
        let c2 = c1 + u32::from(f[1]);
        let c3 = c2 + u32::from(f[2]);
        let c4 = c3 + u32::from(f[3]);
        ([0, c1, c2, c3, c4], c4 + u32::from(f[4]))
    }

    #[inline]
    fn encode(&mut self, enc: &mut Encoder, sym: usize) {
        let (cum, tot) = self.cums();
        enc.encode(cum[sym], u32::from(self.freq[sym]), tot);
        self.adapt(sym, tot);
    }

    #[inline]
    fn decode(&mut self, dec: &mut Decoder<'_>) -> usize {
        let (cum, tot) = self.cums();
        // `offset >= c * unit` is `target >= c` without the second division (see
        // `Decoder::scale`). A corrupt offset past `tot` lands on symbol 4.
        let (unit, offset) = dec.scale(tot);
        let sym = usize::from(offset >= cum[1] * unit)
            + usize::from(offset >= cum[2] * unit)
            + usize::from(offset >= cum[3] * unit)
            + usize::from(offset >= cum[4] * unit);
        dec.decode(cum[sym], u32::from(self.freq[sym]));
        self.adapt(sym, tot);
        sym
    }

    #[inline]
    fn update(&mut self, sym: usize) {
        self.adapt(sym, self.tot());
    }

    /// Adapt to `sym`, given the current total.
    #[inline]
    fn adapt(&mut self, sym: usize, tot: u32) {
        self.freq[sym] += Self::STEP;
        if tot + u32::from(Self::STEP) > Self::MAX_TOT {
            for x in &mut self.freq {
                *x = (*x + 1) >> 1; // halve, keep >= 1
            }
        }
    }
}

/// Prefetch a run of adjacent models (10 bytes each, so they straddle lines).
#[inline(always)]
fn prefetch_models(first: *const NucModel, n: usize) {
    let p = first.cast::<u8>();
    let bytes = n * size_of::<NucModel>();
    for off in (0..bytes).step_by(64) {
        prefetch(p.wrapping_add(off));
    }
    prefetch(p.wrapping_add(bytes - 1));
}

/// One slot of the hashed high-order tier: a [`NucModel`] plus a `check` tag of
/// the context that owns it. On access, a slot whose `check` disagrees with the
/// current context is evicted (reset) — so a hash collision just costs recall (the
/// coder escapes to the dense order-k model), never correctness: encoder and
/// decoder derive `check` identically and evict in lock-step, so the stream stays
/// byte-exact. `check == 0` marks an empty slot ([`hash_check`] never returns 0).
#[derive(Clone)]
struct HashSlot {
    check: u32,
    m: NucModel,
}

impl HashSlot {
    #[inline]
    fn empty() -> Self {
        HashSlot {
            check: 0,
            m: NucModel::new(),
        }
    }
}

/// Table slot index for `ctx` (Fibonacci hash, top `bits` of the product).
#[inline]
fn hash_index(ctx: u64, bits: u32) -> usize {
    (ctx.wrapping_mul(HASH_MUL) >> (64 - bits)) as usize
}

/// Nonzero collision-check tag for `ctx`, independent of [`hash_index`].
#[inline]
fn hash_check(ctx: u64) -> u32 {
    (ctx.wrapping_mul(CHECK_MUL) as u32) | 1
}

/// Encode per-read sequences with an order-`order` context model.
pub fn encode(lens: &[u32], seq: &[u8], order: usize) -> Result<Vec<u8>> {
    encode_hashed(lens, seq, order, 0, 0)
}

/// Encode with an extra **hashed** high-order tier above the dense order-`order`
/// model: an order-`hash_order` context indexed into a `1 << hash_bits`-slot
/// table (see [`HashSlot`]). Per base the warmest of `hashed → order-k → order-k/2`
/// codes the symbol; collisions in the table cost only recall (escape to the dense
/// tier), never correctness. `hash_order <= order` or `hash_bits == 0` disables it,
/// making this identical to [`encode`]. Byte-exactly reversible by [`decode`]
/// (the tier params are self-describing in the header).
pub fn encode_hashed(
    lens: &[u32],
    seq: &[u8],
    order: usize,
    hash_order: usize,
    hash_bits: u32,
) -> Result<Vec<u8>> {
    let coded = encode_within(lens, seq, order, hash_order, hash_bits, usize::MAX)?;
    Ok(coded.expect("no stream is longer than usize::MAX"))
}

/// [`encode_hashed`], or `None` if the stream would be longer than `limit` bytes.
///
/// For a caller that already has a `limit`-byte alternative: coding stops at the end of
/// the read that takes the output past the limit, so a stream that loses badly costs
/// only its share of the time. Whatever is returned is what [`encode_hashed`] returns.
pub fn encode_within(
    lens: &[u32],
    seq: &[u8],
    order: usize,
    hash_order: usize,
    hash_bits: u32,
    limit: usize,
) -> Result<Option<Vec<u8>>> {
    let limit = AtomicUsize::new(limit);
    encode_until(lens, seq, order, hash_order, hash_bits, &limit)
}

/// [`encode_within`] for a limit that another thread may lower on the way. `None` says
/// that the stream would be longer than the limit is by then.
pub fn encode_until(
    lens: &[u32],
    seq: &[u8],
    order: usize,
    hash_order: usize,
    hash_bits: u32,
    limit: &AtomicUsize,
) -> Result<Option<Vec<u8>>> {
    let total: usize = lens.iter().map(|&l| l as usize).sum();
    if total != seq.len() {
        return Err(Error::LengthMismatch {
            lens: total,
            seq: seq.len(),
        });
    }
    // Requested dense order, then the effective order capped to the block's data so
    // a tiny block can't allocate (and zero) a table far larger than it can fill —
    // see [`fit_order`]. `k` is what gets stored and what the decoder rebuilds from.
    let k_req = order.clamp(1, MAX_ORDER);
    let k = fit_order(k_req, total);
    let klo = lo_order(k);
    let ctx_mask = (1usize << (2 * k)) - 1;
    let lo_mask = (1usize << (2 * klo)) - 1;
    // Optional hashed high-order tier. Whether it is *requested* is gated on the
    // requested order (so the "hash_order <= order disables it" contract is stable
    // regardless of the block-size cap); its table is then fitted to the block's
    // data, and a block too small to hold any table disables the tier outright.
    let h = hash_order.min(MAX_HASH_ORDER);
    let hb = if h > k_req && hash_bits > 0 {
        fit_bits(hash_bits.min(MAX_HASH_BITS), total)
    } else {
        0
    };
    let use_hash = hb > 0;
    let h_mask: u64 = if use_hash { (1u64 << (2 * h)) - 1 } else { 0 };
    // The rolling context must retain the WIDEST tier's history (the hashed order
    // when enabled); each tier masks it down to its own order at lookup. Masking
    // it to `ctx_mask` here would strip the extra bases the hashed tier needs,
    // silently degrading that tier to an order-k copy.
    let top_mask: usize = if use_hash {
        (1usize << (2 * h)) - 1
    } else {
        ctx_mask
    };

    let mut hi = vec![NucModel::new(); ctx_mask + 1];
    let mut lo = vec![NucModel::new(); lo_mask + 1];
    let mut hh: Vec<HashSlot> = if use_hash {
        vec![HashSlot::empty(); 1usize << hb]
    } else {
        Vec::new()
    };
    let mut enc = Encoder::new();
    let mut exceptions: Vec<(usize, u8)> = Vec::new();
    let mut idx = 0usize;
    // Context carries across reads within this block (blocks stay independent).
    let mut ctx = 0usize;
    // Cursor over `seq` so the per-base read carries no bounds check; `idx` is
    // kept only to tag exception positions. `total == seq.len()` (checked
    // above), so every `split_at` is in range.
    let mut rest: &[u8] = seq;
    // The same rolling context, run `PREFETCH_AHEAD` bases in front of the coder
    // so each model is in cache by the time it is needed. Hints only: `ahead`
    // never influences the output.
    let (lead, ahead) = seq.split_at(PREFETCH_AHEAD.min(total));
    let mut ahead = ahead.iter();
    let advance = |ctx: usize, byte: u8| match BASE_LUT[byte as usize] {
        255 => ctx,
        code => ((ctx << 2) | code as usize) & top_mask,
    };
    let mut ahead_ctx = lead.iter().fold(0usize, |c, &b| advance(c, b));
    for &l in lens {
        let (read, tail) = rest.split_at(l as usize);
        rest = tail;
        for &byte in read {
            if let Some(&b) = ahead.next() {
                ahead_ctx = advance(ahead_ctx, b);
                prefetch_models(hi.as_ptr().wrapping_add(ahead_ctx & ctx_mask), 1);
                if use_hash {
                    let slot = hash_index((ahead_ctx as u64) & h_mask, hb);
                    prefetch(hh.as_ptr().wrapping_add(slot));
                }
            }
            let raw = BASE_LUT[byte as usize];
            let sym = if raw == 255 { NSYM } else { raw as usize };
            let lc = ctx & lo_mask;
            let hi_ctx = ctx & ctx_mask;
            debug_assert!(hi_ctx <= ctx_mask && lc <= lo_mask && ctx <= top_mask);
            // Hashed slot for this context, evicting a colliding occupant first so
            // its total reads cold. `hslot` indexes `hh` for the rest of the base.
            let hslot = if use_hash {
                let hc = (ctx as u64) & h_mask;
                let idxh = hash_index(hc, hb);
                let ck = hash_check(hc);
                debug_assert!(idxh < hh.len());
                // SAFETY: `idxh < 1 << hb == hh.len()`.
                let s = unsafe { hh.get_unchecked_mut(idxh) };
                if s.check != ck {
                    s.check = ck;
                    s.m = NucModel::new();
                }
                idxh
            } else {
                0
            };
            // Code with the warmest tier (hashed → hi → lo); every tier observes
            // the symbol so encoder and decoder stay in sync.
            // SAFETY: `ctx <= ctx_mask == hi.len()-1`, `lc <= lo_mask == lo.len()-1`,
            // and `hslot < hh.len()` (set above; unread when `!use_hash`).
            unsafe {
                let hashed_warm = use_hash && hh.get_unchecked(hslot).m.tot() >= SEQ_ESCAPE_TOT;
                if hashed_warm {
                    hh.get_unchecked_mut(hslot).m.encode(&mut enc, sym);
                    hi.get_unchecked_mut(hi_ctx).update(sym);
                    lo.get_unchecked_mut(lc).update(sym);
                } else if hi.get_unchecked(hi_ctx).tot() >= SEQ_ESCAPE_TOT {
                    hi.get_unchecked_mut(hi_ctx).encode(&mut enc, sym);
                    if use_hash {
                        hh.get_unchecked_mut(hslot).m.update(sym);
                    }
                    lo.get_unchecked_mut(lc).update(sym);
                } else {
                    lo.get_unchecked_mut(lc).encode(&mut enc, sym);
                    if use_hash {
                        hh.get_unchecked_mut(hslot).m.update(sym);
                    }
                    hi.get_unchecked_mut(hi_ctx).update(sym);
                }
            }
            if raw == 255 {
                // Non-ACGT: `N` needs no side data; rarer bytes are recorded for
                // verbatim restore. Context does not advance — N is transparent.
                if byte != b'N' {
                    exceptions.push((idx, byte));
                }
            } else {
                ctx = ((ctx << 2) | sym) & top_mask;
            }
            idx += 1;
        }
        if enc.written() > limit.load(Relaxed) {
            return Ok(None);
        }
    }
    let payload = enc.finish();

    let mut out = Vec::with_capacity(16 + lens.len() + exceptions.len() * 2 + payload.len());
    out.push(FORMAT_VERSION);
    out.push(k as u8);
    // Hashed-tier params (0 = none), self-describing so decode rebuilds the ladder.
    out.push(if use_hash { h as u8 } else { 0 });
    out.push(if use_hash { hb as u8 } else { 0 });
    write_lens(&mut out, lens);
    write_exceptions(&mut out, &exceptions);
    out.extend_from_slice(&payload);
    Ok((out.len() <= limit.load(Relaxed)).then_some(out))
}

/// A stream from [`encode`] of reads of `lens`, with those lengths in `form`, which
/// only a reader of the container's `CODED_LENS` feature takes. Use
/// [`lens::Form::Coded`]: a sequence stream is where the lengths are kept.
#[must_use]
pub fn recode_lens(stream: Vec<u8>, lens: &[u32], form: lens::Form) -> Vec<u8> {
    // Version, order and the two of the hashed tier come first.
    lens::replace(stream, 4, lens, form)
}

/// How many bases a stream of one read states it holds, without decoding them.
///
/// # Errors
/// If the stream is cut short, or holds any other number of reads.
pub fn stated_bases(src: &[u8]) -> Result<usize> {
    let mut r = ByteReader::new(src);
    for _ in 0..4 {
        r.u8()?; // version, order and the two of the hashed tier
    }
    if ByteReader::new(r.rest()).varint()? != 1 {
        return Err(Error::Malformed("not a stream of one read"));
    }
    let lens = lens::read(&mut r, usize::MAX, None)?;
    lens.first()
        .map(|&l| l as usize)
        .ok_or(Error::Malformed("not a stream of one read"))
}

/// Decode a stream produced by [`encode`], returning `(lengths, sequence)`.
pub fn decode(src: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
    decode_bounded(src, usize::MAX, usize::MAX)
}

/// [`decode`], refusing a stream that states more than `max_reads` reads or
/// `max_bases` bases before allocating for them. For callers that know what the
/// stream should hold.
pub fn decode_bounded(
    src: &[u8],
    max_reads: usize,
    max_bases: usize,
) -> Result<(Vec<u32>, Vec<u8>)> {
    let mut r = ByteReader::new(src);
    if r.u8()? != FORMAT_VERSION {
        return Err(Error::Malformed("unsupported version"));
    }
    let k = r.u8()? as usize;
    if !(1..=MAX_ORDER).contains(&k) {
        return Err(Error::Malformed("order out of range"));
    }
    // Hashed-tier params (0 = none). Validate before any shift/allocation, since
    // they come from an untrusted header.
    let h = r.u8()? as usize;
    let hb = u32::from(r.u8()?);
    let use_hash = h > k && hb > 0;
    if use_hash && (h > MAX_HASH_ORDER || hb > MAX_HASH_BITS) {
        return Err(Error::Malformed("hashed-tier params out of range"));
    }
    let klo = lo_order(k);
    let ctx_mask = (1usize << (2 * k)) - 1;
    let lo_mask = (1usize << (2 * klo)) - 1;
    let h_mask: u64 = if use_hash { (1u64 << (2 * h)) - 1 } else { 0 };
    let top_mask: usize = if use_hash {
        (1usize << (2 * h)) - 1
    } else {
        ctx_mask
    };
    let stated = ByteReader::new(r.rest()).varint()?;
    if stated > max_reads as u64 {
        return Err(Error::Malformed("more reads than expected"));
    }
    let lens = lens::read(&mut r, max_reads, None)?;
    let exceptions = read_exceptions(&mut r)?;

    let payload_len = r.rest().len();
    // Checked sum: a malformed stream can declare lengths whose total wraps
    // `usize`, which would under-allocate `seq` and then over-push.
    let total = lens
        .iter()
        .try_fold(0usize, |acc, &l| acc.checked_add(l as usize))
        .ok_or(Error::Malformed("total length overflows usize"))?;
    if total > max_bases {
        return Err(Error::Malformed("more bases than expected"));
    }
    // Decompression-bomb guard, see `MAX_BASES_PER_BYTE`. A header that declares more
    // output than the payload could possibly encode is malformed — reject before
    // allocating or looping so a tiny stream can't request a terabyte-scale decode.
    let max_plausible = payload_len
        .saturating_mul(MAX_BASES_PER_BYTE)
        .saturating_add(MAX_BASES_PER_BYTE);
    if total > max_plausible {
        return Err(Error::Malformed("declared length exceeds payload capacity"));
    }
    // Refit guard (#142). The model tables are sized by the header's `k`/`hb`, but
    // the encoder fits both to the block's base count — `fit_order` guarantees
    // `4^k <= max(total, 4)` and `fit_bits` guarantees `1<<hb <= total`. A stream
    // whose declared tables exceed what `total` can justify is malformed; reject
    // it here, BEFORE the allocations below, so a tiny header cannot force a
    // multi-hundred-MB memset (dense `4^k` ~42 MB at k=11, hashed `1<<hb` ~1 GB at
    // hb=26). Without this the tables were allocated straight from unvalidated
    // header bytes.
    if ctx_mask as u64 + 1 > (total as u64).max(4) {
        return Err(Error::Malformed("order-k table exceeds declared length"));
    }
    if use_hash && (1u64 << hb) > total as u64 {
        return Err(Error::Malformed(
            "hashed-tier table exceeds declared length",
        ));
    }

    let mut hi = vec![NucModel::new(); ctx_mask + 1];
    let mut lo = vec![NucModel::new(); lo_mask + 1];
    let mut hh: Vec<HashSlot> = Vec::new();
    if use_hash {
        // Fallible: the (bounded) table must error, not abort, if it won't allocate.
        hh.try_reserve_exact(1usize << hb)
            .map_err(|_| Error::Malformed("hashed-tier table too large to allocate"))?;
        hh.resize(1usize << hb, HashSlot::empty());
    }
    let mut dec = Decoder::new(r.rest());
    let mut seq = Vec::new();
    seq.try_reserve(total)
        .map_err(|_| Error::Malformed("declared total length too large to allocate"))?;
    let mut ctx = 0usize;
    for &l in &lens {
        for i in 0..l as usize {
            if i.is_multiple_of(OVERRUN_CHECK) && dec.overrun() {
                return Err(OVERRUN);
            }
            // The bases ahead are unknown, but the contexts they can lead to are
            // few: the 16 dense models two bases ahead are adjacent (three or
            // four cache lines), and the hashed tier has 4 slots one base ahead.
            // Going deeper costs more in wasted fetches than it hides.
            prefetch_models(hi.as_ptr().wrapping_add((ctx << 4) & ctx_mask), 16);
            if use_hash {
                for s in 0..4 {
                    let slot = hash_index((((ctx as u64) << 2) | s) & h_mask, hb);
                    prefetch(hh.as_ptr().wrapping_add(slot));
                }
            }
            let lc = ctx & lo_mask;
            let hi_ctx = ctx & ctx_mask;
            debug_assert!(hi_ctx <= ctx_mask && lc <= lo_mask && ctx <= top_mask);
            // Hashed slot, evicting a collision first (mirrors the encoder).
            let hslot = if use_hash {
                let hc = (ctx as u64) & h_mask;
                let idxh = hash_index(hc, hb);
                let ck = hash_check(hc);
                debug_assert!(idxh < hh.len());
                // SAFETY: `idxh < 1 << hb == hh.len()`.
                let s = unsafe { hh.get_unchecked_mut(idxh) };
                if s.check != ck {
                    s.check = ck;
                    s.m = NucModel::new();
                }
                idxh
            } else {
                0
            };
            // SAFETY: `ctx <= ctx_mask == hi.len()-1`, `lc <= lo_mask == lo.len()-1`,
            // `hslot < hh.len()` (unread when `!use_hash`). Mirror the encoder's
            // tier choice exactly.
            let sym = unsafe {
                let hashed_warm = use_hash && hh.get_unchecked(hslot).m.tot() >= SEQ_ESCAPE_TOT;
                if hashed_warm {
                    let s = hh.get_unchecked_mut(hslot).m.decode(&mut dec);
                    hi.get_unchecked_mut(hi_ctx).update(s);
                    lo.get_unchecked_mut(lc).update(s);
                    s
                } else if hi.get_unchecked(hi_ctx).tot() >= SEQ_ESCAPE_TOT {
                    let s = hi.get_unchecked_mut(hi_ctx).decode(&mut dec);
                    if use_hash {
                        hh.get_unchecked_mut(hslot).m.update(s);
                    }
                    lo.get_unchecked_mut(lc).update(s);
                    s
                } else {
                    let s = lo.get_unchecked_mut(lc).decode(&mut dec);
                    if use_hash {
                        hh.get_unchecked_mut(hslot).m.update(s);
                    }
                    hi.get_unchecked_mut(hi_ctx).update(s);
                    s
                }
            };
            if sym == NSYM {
                // Default the N/other symbol to 'N'; the exception pass below
                // overwrites the rarer bytes. Context does not advance.
                seq.push(b'N');
            } else {
                seq.push(SYM2BASE[sym]);
                ctx = ((ctx << 2) | sym) & top_mask;
            }
        }
    }
    if dec.overrun() {
        return Err(OVERRUN);
    }
    // Restore rarer non-ACGT bytes verbatim (N was already emitted).
    for (pos, byte) in exceptions {
        *seq.get_mut(pos)
            .ok_or(Error::Malformed("exception out of range"))? = byte;
    }
    Ok((lens, seq))
}

// --- length + exception side streams (LEB128 varints) ------------------------

fn write_exceptions(out: &mut Vec<u8>, exceptions: &[(usize, u8)]) {
    write_varint(out, exceptions.len() as u64);
    let mut prev = 0usize;
    for &(pos, byte) in exceptions {
        write_varint(out, (pos - prev) as u64);
        out.push(byte);
        prev = pos;
    }
}

fn read_exceptions(r: &mut ByteReader<'_>) -> Result<Vec<(usize, u8)>> {
    let n = r.varint()? as usize;
    let mut v = Vec::with_capacity(n.min(1 << 20));
    let mut pos = 0usize;
    for _ in 0..n {
        // Deltas are untrusted varints, so the running position overflows. Release
        // builds disable overflow checks, so this wrapped to a small index and the
        // downstream bounds check happened to catch it — right answer, wrong
        // reason. The fuzz build has debug assertions and panicked here.
        pos = pos
            .checked_add(r.varint()? as usize)
            .ok_or(Error::Malformed("exception position overflows"))?;
        let byte = r.u8()?;
        v.push((pos, byte));
    }
    Ok(v)
}

/// Shared byte cursor specialized to this crate's [`Error`].
type ByteReader<'a> = fqxv_bytes::Reader<'a, Error>;

impl ReaderError for Error {
    fn truncated() -> Self {
        Error::Malformed("truncated stream")
    }
    fn bad_varint() -> Self {
        Error::Malformed("varint too long")
    }
    fn oversized() -> Self {
        Error::Malformed("length count too large to allocate")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fit_order_caps_to_block_data_but_spares_full_blocks() {
        // A block can't populate more than `bases` contexts, so 4^k stays <= bases.
        assert_eq!(fit_order(11, 0), 1); // empty block -> minimum order
        assert_eq!(fit_order(11, 1), 1); // 1 base (the --block-reads 1 bomb) -> k=1, 4-entry table
        assert_eq!(fit_order(11, 16), 2); // 4^2 == 16
        assert_eq!(fit_order(11, 15), 1); // 4^2 > 15 -> stay at 1
        // A block with >= 4^11 bases keeps the full requested order (normal blocks).
        assert_eq!(fit_order(11, 1 << 22), 11);
        assert_eq!(fit_order(8, 1 << 22), 8); // never exceeds what was asked for
    }

    #[test]
    fn fit_order_never_shrinks_a_default_container_block() {
        // The smallest default block (level 1: 128Ki reads) at 1bp/read already has
        // far more than 4^11 bases, so real archives are unaffected by the cap.
        assert_eq!(fit_order(11, (128 << 10) * 50), 11);
    }

    #[test]
    fn fit_bits_caps_hash_table_to_block_data() {
        assert_eq!(fit_bits(20, 0), 0); // empty -> table disabled
        assert_eq!(fit_bits(20, 1), 0);
        assert_eq!(fit_bits(20, 1 << 15), 15);
        assert_eq!(fit_bits(12, 1 << 20), 12); // never grows past the request
    }

    #[test]
    fn tiny_block_encode_is_cheap_and_roundtrips() {
        // A 1-base "block" must not allocate a large model — it caps to order 1 —
        // and must still round-trip. This is the per-block DoS the cap closes.
        let enc = encode(&[1], b"A", 11).expect("encode");
        assert_eq!(enc[1], 1, "order must be capped to 1 for a 1-base block");
        let (lens, seq) = decode(&enc).expect("decode");
        assert_eq!((lens.as_slice(), seq.as_slice()), (&[1u32][..], &b"A"[..]));
    }

    fn roundtrip(lens: &[u32], seq: &[u8], order: usize) {
        let enc = encode(lens, seq, order).expect("encode");
        let (out_lens, out_seq) = decode(&enc).expect("decode");
        assert_eq!(out_lens, lens, "lengths mismatch");
        assert_eq!(out_seq, seq, "sequence mismatch (order {order})");
    }

    #[test]
    fn roundtrip_empty() {
        roundtrip(&[], b"", 4);
    }

    #[test]
    fn roundtrip_basic() {
        roundtrip(&[4, 5], b"ACGTACGTN", 6);
    }

    #[test]
    fn roundtrip_with_exceptions() {
        roundtrip(&[10], b"ACGTNNRYAC", 4);
    }

    #[test]
    fn roundtrip_orders() {
        let seq: Vec<u8> = (0..1000).map(|i| SYM2BASE[(i * 7 + i / 3) % 4]).collect();
        for order in [1usize, 2, 4, 8, 11] {
            roundtrip(&[100; 10], &seq, order);
        }
    }

    #[test]
    fn n_runs_are_cheap() {
        // N is coded by the model (not one exception per base) and is
        // transparent to the context, so a poly-N tail must compress hard —
        // the whole point of the fifth symbol. 100 reads of ACGT(50) + N(50).
        let mut seq = Vec::new();
        let mut lens = Vec::new();
        for i in 0..100u32 {
            for j in 0..50 {
                seq.push(SYM2BASE[((i + j) % 4) as usize]);
            }
            seq.extend(std::iter::repeat_n(b'N', 50));
            lens.push(100);
        }
        let enc = encode(&lens, &seq, 8).expect("encode");
        // 5000 N bases must not cost anywhere near a byte each.
        assert!(
            enc.len() < 2_000,
            "poly-N should be nearly free, got {} bytes for {} bases",
            enc.len(),
            seq.len()
        );
        let (_, out) = decode(&enc).expect("decode");
        assert_eq!(out, seq);
    }

    #[test]
    fn repetitive_compresses() {
        // A repeated motif should compress well at a modest order.
        let unit = b"ACGTACGGTA";
        let seq: Vec<u8> = unit.iter().cycle().take(50_000).copied().collect();
        let enc = encode(&[50_000], &seq, 8).expect("encode");
        assert!(
            enc.len() < seq.len() / 4,
            "expected strong compression on repeats, got {} -> {}",
            seq.len(),
            enc.len()
        );
    }

    proptest::proptest! {
        /// [`NucModel`] must stay interchangeable with the plain
        /// `SimpleModel::<5>` it specializes: same bytes out, and same symbols
        /// back from any input, corrupt or not.
        #[test]
        fn nuc_model_matches_reference(
            data in proptest::collection::vec(0usize..5, 0..3000),
            wire in proptest::collection::vec(
                proptest::prop_oneof![proptest::num::u8::ANY, proptest::strategy::Just(0xff)],
                0..256,
            ),
        ) {
            use fqxv_range::SimpleModel;
            let (mut ea, mut eb) = (Encoder::new(), Encoder::new());
            let (mut a, mut b) = (NucModel::new(), SimpleModel::<5>::new());
            for &s in &data {
                a.encode(&mut ea, s);
                b.encode(&mut eb, s);
            }
            let bytes = ea.finish();
            proptest::prop_assert_eq!(&bytes, &eb.finish());
            for (src, n) in [(&bytes, data.len()), (&wire, 2000)] {
                let (mut da, mut db) = (Decoder::new(src), Decoder::new(src));
                let (mut a, mut b) = (NucModel::new(), SimpleModel::<5>::new());
                for _ in 0..n {
                    proptest::prop_assert_eq!(a.decode(&mut da), b.decode(&mut db));
                }
            }
        }

        #[test]
        fn roundtrip_arbitrary(
            reads in proptest::collection::vec(
                proptest::collection::vec(
                    proptest::sample::select(b"ACGTNacgtRYKM".to_vec()), 0..60),
                0..40),
            order in 1usize..=11,
        ) {
            let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
            let seq: Vec<u8> = reads.concat();
            roundtrip(&lens, &seq, order);
        }

        // Same, with the hashed tier on and a deliberately tiny table (hb=6) so
        // collisions and evictions are frequent — the eviction path must stay
        // byte-exact for arbitrary inputs.
        #[test]
        fn hashed_roundtrip_arbitrary(
            reads in proptest::collection::vec(
                proptest::collection::vec(
                    proptest::sample::select(b"ACGTNacgtRYKM".to_vec()), 0..60),
                0..40),
        ) {
            let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
            let seq: Vec<u8> = reads.concat();
            let enc = encode_hashed(&lens, &seq, 11, 13, 6).expect("encode");
            let (out_lens, out_seq) = decode(&enc).expect("decode");
            proptest::prop_assert_eq!(out_lens, lens);
            proptest::prop_assert_eq!(out_seq, seq);
        }

        // Arbitrary bytes must never panic or abort the decoder — only Ok/Err.
        #[test]
        fn decode_never_aborts_on_garbage(bytes in proptest::collection::vec(0u8..=255, 0..256)) {
            let _ = decode(&bytes);
        }
    }

    fn roundtrip_hashed(lens: &[u32], seq: &[u8], order: usize, h: usize, hb: u32) {
        let enc = encode_hashed(lens, seq, order, h, hb).expect("encode");
        let (out_lens, out_seq) = decode(&enc).expect("decode");
        assert_eq!(out_lens, lens, "lengths mismatch (h={h} hb={hb})");
        assert_eq!(
            out_seq, seq,
            "sequence mismatch (order {order} h={h} hb={hb})"
        );
    }

    #[test]
    fn hashed_tier_roundtrips() {
        let seq: Vec<u8> = (0..5000u32)
            .map(|i| SYM2BASE[((i * 7 + i / 3) % 4) as usize])
            .collect();
        // Various table sizes, including tiny ones that force heavy collisions.
        for hb in [4u32, 8, 12, 16] {
            roundtrip_hashed(&[100; 50], &seq, 11, 13, hb);
        }
        // With N/exception bytes mixed in.
        roundtrip_hashed(&[20], b"ACGTNNRYACGTacgtACGT", 11, 13, 8);
    }

    #[test]
    fn hashed_disabled_matches_plain() {
        // hash_order <= order, or hash_bits == 0, must be byte-identical to plain
        // encode (the "levels 1-7 unchanged" guarantee).
        let seq: Vec<u8> = (0..3000u32)
            .map(|i| SYM2BASE[((i * 5 + 1) % 4) as usize])
            .collect();
        let lens = [150; 20];
        let plain = encode(&lens, &seq, 11).expect("plain");
        assert_eq!(encode_hashed(&lens, &seq, 11, 0, 0).expect("h0"), plain);
        assert_eq!(encode_hashed(&lens, &seq, 11, 13, 0).expect("hb0"), plain);
        assert_eq!(encode_hashed(&lens, &seq, 11, 11, 20).expect("h<=k"), plain);
    }

    #[test]
    fn encode_within_gives_the_same_stream_or_none() {
        let seq: Vec<u8> = (0..20_000u64)
            .map(|i| b"ACGT"[(i.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 61) as usize & 3])
            .collect();
        let lens = [500; 40];
        for (h, hb) in [(0, 0), (13, 12)] {
            let full = encode_hashed(&lens, &seq, 11, h, hb).unwrap();
            let within = |limit| encode_within(&lens, &seq, 11, h, hb, limit).unwrap();
            assert_eq!(within(full.len()).as_ref(), Some(&full));
            for limit in [0, 1, full.len() / 2, full.len() - 1] {
                assert_eq!(within(limit), None, "limit {limit} of {}", full.len());
            }
            // Lowered meanwhile, it either comes in time or changes nothing.
            let limit = AtomicUsize::new(usize::MAX);
            std::thread::scope(|s| {
                s.spawn(|| limit.store(0, Relaxed));
                let coded = encode_until(&lens, &seq, 11, h, hb, &limit).unwrap();
                assert!(coded.is_none_or(|c| c == full));
            });
        }
    }

    #[test]
    fn hashed_encode_is_deterministic() {
        let seq: Vec<u8> = (0..8000u32)
            .map(|i| SYM2BASE[((i * 11 + i / 7) % 4) as usize])
            .collect();
        let a = encode_hashed(&[200; 40], &seq, 11, 13, 14).expect("a");
        let b = encode_hashed(&[200; 40], &seq, 11, 13, 14).expect("b");
        assert_eq!(a, b, "hashed encode must be reproducible");
    }

    #[test]
    fn hashed_beats_order11_on_order13_dependency() {
        // The next base is determined by the bases 12-13 back (the shared "AA"/"CC"
        // prefix) but NOT by the last 11 (a fixed 11-mer), so order-11 must pay ~1
        // bit at each such base while the order-13 hashed tier resolves it. This is
        // exactly the win the context-masking bug silently lost, so the hashed
        // stream must be clearly smaller than plain order-11.
        let p11: &[u8] = b"ACGTAACCGGT"; // 11 bases
        let mut seq = Vec::new();
        let mut lens = Vec::new();
        for i in 0..3000u32 {
            let bit = (i.wrapping_mul(2_654_435_761) >> 20) & 1 == 1;
            let (pre, nxt) = if bit { (b'A', b'G') } else { (b'C', b'T') };
            let mut read = vec![pre, pre];
            read.extend_from_slice(p11);
            read.push(nxt);
            lens.push(read.len() as u32);
            seq.extend_from_slice(&read);
        }
        let plain = encode(&lens, &seq, 11).expect("plain").len();
        let hashed = encode_hashed(&lens, &seq, 11, 13, 16)
            .expect("hashed")
            .len();
        assert!(
            hashed < plain,
            "order-13 hashed tier should beat order-11 here: {hashed} vs {plain}"
        );
        // Still byte-exact.
        let enc = encode_hashed(&lens, &seq, 11, 13, 16).unwrap();
        assert_eq!(decode(&enc).unwrap().1, seq);
    }

    // A hostile length header must produce a clean `Err`, never abort the
    // process on an impossible allocation.
    #[test]
    fn rejects_huge_length_count() {
        let mut buf = vec![FORMAT_VERSION, 1, 0, 0]; // version, order k=1, no hash tier
        write_varint(&mut buf, u64::MAX >> 8); // n: absurd length count
        buf.push(1); // fixed = true -> resize(n, f) path
        write_varint(&mut buf, 100); // f
        assert!(matches!(decode(&buf), Err(Error::Malformed(_))));
    }

    #[test]
    fn rejects_huge_total_length() {
        let mut buf = vec![FORMAT_VERSION, 1, 0, 0];
        write_varint(&mut buf, 1000); // n reads
        buf.push(1); // fixed = true
        write_varint(&mut buf, u32::MAX as u64); // each read u32::MAX long
        assert!(matches!(decode(&buf), Err(Error::Malformed(_))));
    }

    #[test]
    fn decode_bounded_enforces_both_limits() {
        let buf = encode(&[8, 4], b"ACGTACGTACGT", 2).unwrap();
        assert!(decode_bounded(&buf, 2, 12).is_ok());
        assert!(decode_bounded(&buf, 1, 12).is_err());
        assert!(decode_bounded(&buf, 2, 11).is_err());
    }

    /// One damaged length can claim gigabases, which used to be made up from what a model
    /// predicts past the end of the payload.
    #[test]
    fn a_payload_that_ends_early_is_refused() {
        let seq: Vec<u8> = (0..5000u32)
            .map(|i| b"ACGT"[(i.wrapping_mul(0x9E37_79B9) >> 30) as usize])
            .collect();
        for buf in [
            encode(&[2000, 3000], &seq, 6).unwrap(),
            encode_hashed(&[2000, 3000], &seq, 4, 8, 10).unwrap(),
        ] {
            assert!(decode(&buf).is_ok());
            assert!(decode(&buf[..buf.len() - 1]).is_err());
            // The same stream with another second length.
            let mut lens = Vec::new();
            write_lens(&mut lens, &[2000, 3000]);
            let mut claims = buf[..4].to_vec();
            write_lens(&mut claims, &[2000, 1_000_000]);
            claims.extend_from_slice(&buf[4 + lens.len()..]);
            let e = decode(&claims).unwrap_err();
            assert!(
                matches!(e, Error::Malformed(m) if m.contains("payload ends")),
                "{e}"
            );
        }
    }

    /// The densest stream there is stays within the bound on bases per byte.
    #[test]
    fn the_most_repetitive_block_decodes() {
        let seq = vec![b'A'; 20_000_000];
        for buf in [
            encode(&[20_000_000], &seq, 11).unwrap(),
            encode_hashed(&[20_000_000], &seq, 11, 16, 22).unwrap(),
        ] {
            assert!(seq.len() / buf.len() > 5_000, "{} bytes", buf.len());
            assert!(decode(&buf).unwrap().1 == seq);
        }
    }

    // #142: the model tables must be refit to the declared length on decode. A
    // valid tiny stream with the hashed-tier bits (`hb`) or dense order (`k`)
    // inflated past what `total` justifies is malformed — it must be rejected
    // BEFORE allocating, not memset into a multi-hundred-MB table. These craft a
    // legit 8-base stream (so framing/CRC-free path is valid) and patch the one
    // header byte, exactly the reproducer the `seq` fuzz target now explores.
    #[test]
    fn rejects_oversized_hashed_table_for_tiny_block() {
        let mut buf = encode_hashed(&[8], b"ACGTACGT", 1, 2, 6).unwrap();
        buf[3] = MAX_HASH_BITS as u8; // hb -> 26: 1<<26 slots for 8 bases
        assert!(matches!(decode(&buf), Err(Error::Malformed(_))));
    }

    #[test]
    fn rejects_oversized_dense_table_for_tiny_block() {
        let mut buf = encode(&[8], b"ACGTACGT", 1).unwrap();
        buf[1] = MAX_ORDER as u8; // k -> 11: 4^11 contexts for 8 bases
        assert!(matches!(decode(&buf), Err(Error::Malformed(_))));
    }

    #[test]
    fn refit_bound_admits_every_legitimately_encoded_stream() {
        // The bound must reject only malformed tables, never a stream the encoder
        // actually produced: `fit_order`/`fit_bits` already keep the tables within
        // `total`, so a real round-trip at assorted sizes and orders must decode.
        for &n in &[1usize, 4, 64, 4096] {
            let seq: Vec<u8> = (0..n).map(|i| b"ACGT"[i % 4]).collect();
            for order in [1usize, 4, 8, 11] {
                let enc = encode(&[n as u32], &seq, order).unwrap();
                let (lens, out) = decode(&enc).expect("legit stream must decode");
                assert_eq!(lens, vec![n as u32]);
                assert_eq!(out, seq, "n={n} order={order}");
            }
            for hb in [4u32, 8, 12] {
                let enc = encode_hashed(&[n as u32], &seq, 4, 6, hb).unwrap();
                let (_, out) = decode(&enc).expect("legit hashed stream must decode");
                assert_eq!(out, seq, "n={n} hb={hb}");
            }
        }
    }
}
