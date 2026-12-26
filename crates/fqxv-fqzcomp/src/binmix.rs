//! Binary-decomposition logistic-mixing quality coder for long reads.
//!
//! Codes each long-read quality symbol as `d = ceil(log2(k))` binary decisions down
//! a bit-tree instead of one k-way distribution over the alphabet. Each bit is
//! predicted by several context tiers of increasing richness whose
//! bit-probabilities are mixed in the logit domain (stretch/squash) with weights
//! adapted per bit-position — the lpaq/zpaq design. This is ~an order of magnitude
//! less work per symbol than the softmax path while keeping the same sub-CoLoRd
//! ratio (simulated: 3.15 vs CoLoRd 3.19 on full-alphabet HiFi).
//!
//! Fixed-point/integer throughout (12-bit probabilities, integer stretch/squash
//! tables), so encode and decode are bit-identical across platforms.

use fqxv_range::{Decoder, Encoder, prefetch};

use crate::{Error, Result};

/// Probability precision: 12-bit, `PONE` = 1.0. Also the range-coder total (< 2^16).
const PBITS: u32 = 12;
const PONE: u32 = 1 << PBITS; // 4096
/// Number of context tiers mixed (coarse/mid/rich).
const NMODELS: usize = 3;
/// Rich context hashed into this many slots to bound the table.
const RICH_BITS: u32 = 20;
/// Mixer weight scale (Q16) and learning-rate shift. Weight update:
/// `w += (err·stretch) >> LR_SHIFT`. 11 is the joint HiFi/ONT optimum from a
/// real-byte sweep.
const W_ONE: i32 = 1 << 16;
const LR_SHIFT: u32 = 11;
/// Per-tier bit-probability adaptation rate: `p += ((bit<<12) - p) >> PRATE_SHIFT`
/// (1/32, the sim optimum).
const PRATE_SHIFT: u32 = 5;

/// Integer stretch/squash tables (lpaq): `squash(x)=4096/(1+e^(-x/256))` for
/// `x ∈ [-2047, 2047]`, and `stretch` its inverse mapping a 12-bit prob to `x`.
#[derive(Clone)]
struct Logistic {
    squash: Vec<u16>,  // index x+2048 -> p in [1, 4095]
    stretch: Vec<i16>, // index p (0..4096) -> x in [-2047, 2047]
}

impl Logistic {
    fn build() -> Self {
        let mut squash = vec![0u16; 4096];
        for (i, s) in squash.iter_mut().enumerate() {
            let x = i as f64 - 2048.0;
            let p = (f64::from(PONE) / (1.0 + (-x / 256.0).exp())).round();
            *s = p.clamp(1.0, (PONE - 1) as f64) as u16;
        }
        // stretch = inverse of squash: for each prob, the smallest x with squash(x) >= p.
        let mut stretch = vec![0i16; (PONE + 1) as usize];
        let mut pi = 0usize;
        for x in 0..4096usize {
            let p = squash[x] as usize;
            while pi <= p {
                stretch[pi] = (x as i32 - 2048) as i16;
                pi += 1;
            }
        }
        while pi <= PONE as usize {
            stretch[pi] = 2047;
            pi += 1;
        }
        Logistic { squash, stretch }
    }

    #[inline]
    fn stretch(&self, p: u16) -> i32 {
        // SAFETY: `p` is a 12-bit probability, so `p <= PONE < stretch.len() = PONE+1`.
        i32::from(unsafe { *self.stretch.get_unchecked(p as usize) })
    }
    #[inline]
    fn squash(&self, x: i32) -> u16 {
        let xi = (x.clamp(-2047, 2047) + 2048) as usize;
        // SAFETY: `xi ∈ [1, 4095] < squash.len() = 4096`.
        unsafe { *self.squash.get_unchecked(xi) }
    }
}

/// A tier's per-context bit-tree of 12-bit probabilities: `probs[ctx*nnodes + node]`.
#[derive(Clone)]
struct Tier {
    probs: Vec<u16>,
    nnodes: usize,
    mask: u32,
    hashed: bool,
}

impl Tier {
    fn new(bits: u32, nnodes: usize, hashed: bool) -> Self {
        let n_ctx = 1usize << bits;
        Tier {
            probs: vec![(PONE / 2) as u16; n_ctx * nnodes],
            nnodes,
            mask: (n_ctx as u32) - 1,
            hashed,
        }
    }
    #[inline]
    fn base(&self, key: u32) -> usize {
        let idx = if self.hashed {
            (key.wrapping_mul(2654435761) >> (32 - self.mask.count_ones())) & self.mask
        } else {
            key & self.mask
        };
        idx as usize * self.nnodes
    }
}

/// Binary-mixing coder state, shared by encode and decode.
///
/// `Clone` is deliberate: the full coder state is three `Vec<u16>` tiers plus the
/// mixer weights (structurally trivial to snapshot, if large — up to ~350 MiB at
/// the full-alphabet tree depth), which is what lets the chunked-decode
/// diagnostics measure warm-snapshot chunk variants without a bespoke
/// serializer.
#[derive(Clone)]
pub(crate) struct BinMixer {
    tiers: [Tier; NMODELS],
    logistic: Logistic,
    weights: Vec<[i32; NMODELS]>, // per bit-position gate
    d: u32,
}

/// Size of the tables of a [`BinMixer`] for `k` symbols.
pub(crate) fn model_bytes(k: usize) -> u64 {
    let contexts = (1u64 << 16) + (1 << 18) + (1 << RICH_BITS);
    contexts * k.max(2).next_power_of_two() as u64 * size_of::<u16>() as u64
}

impl BinMixer {
    pub(crate) fn new(k: usize) -> Self {
        let d = if k <= 1 {
            1
        } else {
            u32::BITS - (k as u32 - 1).leading_zeros()
        };
        let nnodes = 1usize << d;
        let tiers = [
            Tier::new(16, nnodes, false),
            Tier::new(18, nnodes, false),
            Tier::new(RICH_BITS, nnodes, true),
        ];
        BinMixer {
            tiers,
            logistic: Logistic::build(),
            weights: vec![[W_ONE / NMODELS as i32; NMODELS]; d as usize],
            d,
        }
    }

    /// Predict P(bit=1) as a 12-bit prob for tree `node` under `keys`, and the
    /// per-tier stretched inputs (needed for the weight update). Returns
    /// `(p, [stretch_t], gate)`.
    /// The three tier base offsets for a context (constant across a symbol's bits;
    /// only the tree `node` changes), computed once per symbol.
    #[inline]
    fn bases(&self, keys: &[u32; NMODELS]) -> [usize; NMODELS] {
        core::array::from_fn(|t| self.tiers[t].base(keys[t]))
    }

    #[inline]
    fn predict(
        &self,
        bases: &[usize; NMODELS],
        node: usize,
        bpos: u32,
    ) -> (u16, [i32; NMODELS], usize) {
        let gate = bpos as usize;
        let mut st = [0i32; NMODELS];
        let mut x = 0i64;
        // SAFETY: `gate = bpos < d = weights.len()`; and `bases[t] + node <
        // tiers[t].probs.len()` — `bases[t] ≤ (n_ctx-1)*nnodes` and the tree node
        // stays in `[1, nnodes-1]` (`node = 2*node + bit` from 1, ≤ 2*(nnodes/2-1)+1).
        let w = unsafe { self.weights.get_unchecked(gate) };
        for t in 0..NMODELS {
            let p = unsafe { *self.tiers[t].probs.get_unchecked(bases[t] + node) };
            let s = self.logistic.stretch(p);
            st[t] = s;
            x += i64::from(w[t]) * i64::from(s);
        }
        let p = self.logistic.squash((x >> 16) as i32);
        (p.clamp(1, (PONE - 1) as u16), st, gate)
    }

    /// Adapt the mixer weights and each tier's node probability after coding `bit`.
    #[inline]
    fn update(
        &mut self,
        bases: &[usize; NMODELS],
        node: usize,
        bit: u32,
        p: u16,
        st: &[i32; NMODELS],
        gate: usize,
    ) {
        let err = (bit << PBITS) as i32 - i32::from(p); // [-4095, 4095]
        let target = (bit << PBITS) as i32;
        // SAFETY: same index invariants as `predict` (gate < weights.len(),
        // bases[t] + node < probs.len()).
        let w = unsafe { self.weights.get_unchecked_mut(gate) };
        for t in 0..NMODELS {
            w[t] += (err * st[t]) >> LR_SHIFT;
        }
        for t in 0..NMODELS {
            let idx = bases[t] + node;
            let slot = unsafe { self.tiers[t].probs.get_unchecked_mut(idx) };
            let cur = i32::from(*slot);
            *slot = (cur + ((target - cur) >> PRATE_SHIFT)) as u16;
        }
    }

    /// Prefetch the whole bit-tree of each tier under `bases` (one to four cache
    /// lines). Fetching only the lines a symbol needs measures no better.
    #[inline(always)]
    fn prefetch_trees(&self, bases: &[usize; NMODELS]) {
        const NODES_PER_LINE: usize = 64 / size_of::<u16>();
        for (tier, &base) in self.tiers.iter().zip(bases) {
            let tree = tier.probs.as_ptr().wrapping_add(base);
            for node in (0..tier.nnodes).step_by(NODES_PER_LINE) {
                prefetch(tree.wrapping_add(node));
            }
        }
    }

    /// Code one symbol (`dv`, the dense index) as `d` bits, MSB first, under the
    /// tier offsets `bases` (see [`BinMixer::bases`]).
    ///
    /// `ADAPT = true` is the shipped path, byte-identical to the pre-refactor
    /// coder (the flag is const, so the branch monomorphizes away). With
    /// `ADAPT = false` the coder is read-only: bits are predicted and coded
    /// from the current tables, but neither the mixer weights nor the tier
    /// probabilities move — the frozen-snapshot variant the chunked-decode
    /// diagnostics measure.
    #[inline]
    fn encode_sym<const ADAPT: bool>(
        &mut self,
        enc: &mut Encoder,
        bases: &[usize; NMODELS],
        dv: usize,
    ) {
        let mut node = 1usize;
        for bpos in 0..self.d {
            let bit = (dv as u32 >> (self.d - 1 - bpos)) & 1;
            let (p, st, gate) = self.predict(bases, node, bpos);
            // bit==1 occupies [0, p); bit==0 occupies [p, PONE).
            if bit == 1 {
                enc.encode(0, u32::from(p), PONE);
            } else {
                enc.encode(u32::from(p), PONE - u32::from(p), PONE);
            }
            if ADAPT {
                self.update(bases, node, bit, p, &st, gate);
            }
            node = 2 * node + bit as usize;
        }
    }

    /// Decode one symbol, returning its dense index.
    #[inline]
    fn decode_sym(&mut self, dec: &mut Decoder<'_>, keys: &[u32; NMODELS]) -> usize {
        let bases = self.bases(keys);
        let mut node = 1usize;
        let mut dv = 0u32;
        self.prefetch_trees(&bases);
        for bpos in 0..self.d {
            let (p, st, gate) = self.predict(&bases, node, bpos);
            let bit = dec.decode_bit(u32::from(p), PBITS);
            self.update(&bases, node, bit, p, &st, gate);
            node = 2 * node + bit as usize;
            dv = (dv << 1) | bit;
        }
        dv as usize
    }

    /// Decode one symbol without adapting: bits are predicted and coded from the
    /// current tables but neither the mixer weights nor the tier probabilities
    /// move. Takes `&self`, so one warmed snapshot can be shared read-only by any
    /// number of concurrently-decoding chunks — the warm-frozen chunk variant's
    /// O(1)-memory property. The decode twin of `encode_sym::<false>`.
    #[inline]
    fn decode_sym_frozen(&self, dec: &mut Decoder<'_>, keys: &[u32; NMODELS]) -> usize {
        let bases = self.bases(keys);
        let mut node = 1usize;
        let mut dv = 0u32;
        for bpos in 0..self.d {
            let (p, _st, _gate) = self.predict(&bases, node, bpos);
            let bit = dec.decode_bit(u32::from(p), PBITS);
            node = 2 * node + bit as usize;
            dv = (dv << 1) | bit;
        }
        dv as usize
    }
}

/// One-symbol decode dispatch for the shared read loop in [`decode_into`]:
/// adapting (`&mut BinMixer`, the shipped path) or frozen (`&BinMixer`, the
/// shared-snapshot chunk variant). Static dispatch — each implementation
/// monomorphizes [`decode_into`] into the same code the pre-trait loop compiled
/// to, so the hot adaptive path is unchanged.
pub(crate) trait DecodeState {
    /// Decode one symbol under `keys`, returning its dense index.
    fn sym(&mut self, dec: &mut Decoder<'_>, keys: &[u32; NMODELS]) -> usize;
}

/// Adapting decode state: owns exclusive access to a mixer that keeps learning.
pub(crate) struct Adapting<'a>(pub &'a mut BinMixer);

impl DecodeState for Adapting<'_> {
    #[inline]
    fn sym(&mut self, dec: &mut Decoder<'_>, keys: &[u32; NMODELS]) -> usize {
        self.0.decode_sym(dec, keys)
    }
}

/// Frozen decode state: a shared read-only snapshot (no adaptation).
pub(crate) struct Frozen<'a>(pub &'a BinMixer);

impl DecodeState for Frozen<'_> {
    #[inline]
    fn sym(&mut self, dec: &mut Decoder<'_>, keys: &[u32; NMODELS]) -> usize {
        self.0.decode_sym_frozen(dec, keys)
    }
}

/// 2-bit base code, matching [`crate::base_code`].
#[inline]
fn bcode(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 0,
    }
}

/// Per-block quantizer for the three recent-quality context fields, indexed by the
/// quality value on the encoder's `cv = byte - qmin` scale.
///
/// The three fields feed the coarse/mid/rich tiers at their fixed bit widths
/// (`q1` 6 bits, `q2` 3 bits, `q3` 2 bits). [`QCtx::flat`] reproduces the original
/// fixed `>>1`/`>>3`/`>>4` shifts exactly (byte-identical `MODE_SEQ_BINMIX`); a
/// per-block quantizer table (built by the caller from the block's histogram)
/// instead spends full resolution where quality actually varies — the fqzcomp
/// `qtab` idea (`MODE_SEQ_BINMIX_Q`). Because encode trials both and keeps the
/// smaller, the table can only match or shrink a block.
pub(crate) struct QCtx {
    pub(crate) g1: [u8; 256],
    pub(crate) g2: [u8; 256],
    g3: [u8; 256],
}

impl QCtx {
    /// The original fixed shifts, as tables: `g1[cv]=cv>>1`, `g2[cv]=cv>>3`,
    /// `g3[cv]=cv>>4`. [`keys`] masks each field, so this is byte-identical to the
    /// pre-quantizer coder.
    pub(crate) fn flat() -> Self {
        let mut g1 = [0u8; 256];
        let mut g2 = [0u8; 256];
        let mut g3 = [0u8; 256];
        for cv in 0..256usize {
            g1[cv] = (cv >> 1) as u8;
            g2[cv] = (cv >> 3) as u8;
            g3[cv] = (cv >> 4) as u8;
        }
        QCtx { g1, g2, g3 }
    }

    /// Build a quantizer from explicit per-cv bucket tables (see
    /// `crate::build_quant_ctx`).
    pub(crate) fn from_tables(g1: [u8; 256], g2: [u8; 256], g3: [u8; 256]) -> Self {
        QCtx { g1, g2, g3 }
    }
}

/// Context keys (coarse 16b, mid 18b, rich 22b) from the base window and recent
/// qualities — base identity and homopolymer runs, where long-read quality lives.
/// The three recent-quality fields arrive already quantized (see [`QCtx`]); [`keys`]
/// only masks them to their tier bit widths.
#[inline]
#[allow(clippy::too_many_arguments)] // a context-key builder over one feature per arg
fn keys(
    qc1: u32,
    qc2: u32,
    qc3: u32,
    base: usize,
    next: usize,
    next2: usize,
    prevbase: usize,
    hp: usize,
) -> [u32; 3] {
    let f1 = qc1 & 0x3F;
    let q2c = qc2 & 0x7;
    let q3c = qc3 & 0x3;
    let (b, nx, n2, pb) = (
        base as u32 & 3,
        next as u32 & 3,
        next2 as u32 & 3,
        prevbase as u32 & 3,
    );
    let h = hp.min(7) as u32;
    let coarse = f1 | (q2c << 6) | (b << 9) | (nx << 11) | (h << 13);
    let mid = coarse | (pb << 16);
    let rich = mid | (n2 << 18) | (q3c << 20);
    [coarse, mid, rich]
}

/// Code the reads `lens`/`binned`/`seq` into `enc` under mixer `mx`.
///
/// All per-read context features (the three recent qualities, the previous
/// base, the homopolymer run) reset at every read boundary, so the only state
/// carried across reads is the mixer itself (tier tables + weights) and the
/// range coder. That is what makes whole-read chunking measurable: coding reads
/// `[a, b)` depends only on the bases of reads `[a, b)` plus the mixer state at
/// `a`. `ADAPT` selects whether the mixer keeps learning (the shipped path) or
/// stays frozen (see [`BinMixer::encode_sym`]).
#[allow(clippy::too_many_arguments)] // parallel of `encode`, one arg per coder input
fn encode_reads<const ADAPT: bool>(
    mx: &mut BinMixer,
    enc: &mut Encoder,
    lens: &[u32],
    binned: &[u8],
    seq: &[u8],
    dense: &[u8; 256],
    qmin: u8,
    qc: &QCtx,
) {
    let mut rest = binned;
    let mut srest = seq;
    for &l in lens {
        let (read, tail) = rest.split_at(l as usize);
        rest = tail;
        let (sread, stail) = srest.split_at(l as usize);
        srest = stail;
        // A symbol's context needs only the qualities before it, so the encoder
        // knows the next one early: compute it one symbol ahead and prefetch the
        // trees it will walk while the current symbol is coded.
        let base_at = |pos: usize| sread.get(pos).copied().unwrap_or(u8::MAX);
        let context = |pos: usize, q: [u8; 3], run: usize| {
            keys(
                qc.g1[q[0] as usize] as u32,
                qc.g2[q[1] as usize] as u32,
                qc.g3[q[2] as usize] as u32,
                bcode(base_at(pos)),
                bcode(base_at(pos + 1)),
                bcode(base_at(pos + 2)),
                bcode(if pos == 0 { u8::MAX } else { base_at(pos - 1) }),
                run,
            )
        };
        let mut q = [0u8; 3];
        let mut run = 1usize;
        let mut bases = mx.bases(&context(0, q, run));
        for (pos, &b) in read.iter().enumerate() {
            let cur = bases;
            q = [b - qmin, q[0], q[1]];
            if pos + 1 < read.len() {
                run = if sread[pos + 1] == sread[pos] {
                    run + 1
                } else {
                    1
                };
                bases = mx.bases(&context(pos + 1, q, run));
                mx.prefetch_trees(&bases);
            }
            mx.encode_sym::<ADAPT>(enc, &cur, dense[b as usize] as usize);
        }
    }
}

/// Encode per-read qualities with the binary-mixing coder under quantizer `qc`.
pub(crate) fn encode(
    lens: &[u32],
    binned: &[u8],
    seq: &[u8],
    dense: &[u8; 256],
    qmin: u8,
    k: usize,
    qc: &QCtx,
) -> Vec<u8> {
    let mut mx = BinMixer::new(k);
    let mut enc = Encoder::new();
    encode_reads::<true>(&mut mx, &mut enc, lens, binned, seq, dense, qmin, qc);
    enc.finish()
}

/// Train a fresh mixer by coding the leading reads (the warmup prefix) into a
/// fresh encoder. Returns the warmed mixer and the warmup segment's coded bytes
/// (flush included) — segment 0 of the chunked quality layout
/// (`MODE_SEQ_BINMIX_CHUNKED`), also charged by the `FQXV_DIAG_QCHUNK` probe.
#[allow(clippy::too_many_arguments)] // parallel of `encode`, one arg per coder input
pub(crate) fn warm_mixer(
    lens: &[u32],
    binned: &[u8],
    seq: &[u8],
    dense: &[u8; 256],
    qmin: u8,
    k: usize,
    qc: &QCtx,
) -> (BinMixer, Vec<u8>) {
    let mut mx = BinMixer::new(k);
    let mut enc = Encoder::new();
    encode_reads::<true>(&mut mx, &mut enc, lens, binned, seq, dense, qmin, qc);
    (mx, enc.finish())
}

/// Code one whole-read chunk from mixer state `mx` with a fresh range coder
/// (so the per-chunk flush overhead is included, exactly as the chunked stream
/// pays it), returning the chunk's coded bytes. `ADAPT = false` leaves `mx`
/// untouched (the shared frozen snapshot); `ADAPT = true` adapts `mx`, so hand
/// in a clone when the snapshot must survive (the warm-clone variant).
#[allow(clippy::too_many_arguments)] // parallel of `encode`, one arg per coder input
pub(crate) fn encode_chunk<const ADAPT: bool>(
    mx: &mut BinMixer,
    lens: &[u32],
    binned: &[u8],
    seq: &[u8],
    dense: &[u8; 256],
    qmin: u8,
    qc: &QCtx,
) -> Vec<u8> {
    let mut enc = Encoder::new();
    encode_reads::<ADAPT>(mx, &mut enc, lens, binned, seq, dense, qmin, qc);
    enc.finish()
}

/// Bytes to code one whole-read chunk from mixer state `mx` (see
/// [`encode_chunk`]) — the measurement-only entry the `FQXV_DIAG_QCHUNK`
/// sweep uses.
#[allow(clippy::too_many_arguments)] // parallel of `encode`, one arg per coder input
pub(crate) fn chunk_bytes<const ADAPT: bool>(
    mx: &mut BinMixer,
    lens: &[u32],
    binned: &[u8],
    seq: &[u8],
    dense: &[u8; 256],
    qmin: u8,
    qc: &QCtx,
) -> usize {
    encode_chunk::<ADAPT>(mx, lens, binned, seq, dense, qmin, qc).len()
}

/// Decode the reads `lens` from `payload` into `out` under decode state `st`
/// (adapting or frozen — see [`DecodeState`]) and quantizer `qc`.
///
/// `out` must be exactly `sum(lens)` bytes and `seq` the same reads' decoded
/// bases; the chunked layout hands each chunk a disjoint `out` range, so
/// chunks decode concurrently into one buffer without reordering.
#[allow(clippy::too_many_arguments)] // parallel of `encode`, one arg per coder input
pub(crate) fn decode_into<S: DecodeState>(
    st: &mut S,
    lens: &[u32],
    payload: &[u8],
    seq: &[u8],
    syms: &[u8],
    qmin: u8,
    qc: &QCtx,
    out: &mut [u8],
) -> Result<()> {
    let mut dec = Decoder::new(payload);
    let mut srest = seq;
    let mut opos = 0usize;
    for &l in lens {
        if srest.len() < l as usize {
            return Err(Error::Malformed("sequence shorter than quality lengths"));
        }
        let (sread, stail) = srest.split_at(l as usize);
        srest = stail;
        let (mut q1, mut q2, mut q3) = (0u8, 0u8, 0u8);
        let mut prev_base = u8::MAX;
        let mut run = 0usize;
        for pos in 0..l as usize {
            let base = sread[pos];
            let next = sread.get(pos + 1).copied().unwrap_or(u8::MAX);
            let next2 = sread.get(pos + 2).copied().unwrap_or(u8::MAX);
            run = if base == prev_base { run + 1 } else { 1 };
            let kk = keys(
                qc.g1[q1 as usize] as u32,
                qc.g2[q2 as usize] as u32,
                qc.g3[q3 as usize] as u32,
                bcode(base),
                bcode(next),
                bcode(next2),
                bcode(prev_base),
                run,
            );
            prev_base = base;
            let dv = st.sym(&mut dec, &kk);
            let b = *syms
                .get(dv)
                .ok_or(Error::Malformed("decoded symbol outside alphabet"))?;
            *out.get_mut(opos)
                .ok_or(Error::Malformed("quality output range too short"))? = b;
            opos += 1;
            let cv = b - qmin;
            q3 = q2;
            q2 = q1;
            q1 = cv;
        }
    }
    Ok(())
}

/// Decode a whole (unchunked) binary-mixing payload into `out` under quantizer
/// `qc` — the serial `MODE_SEQ_BINMIX`/`MODE_SEQ_BINMIX_Q` path, a fresh
/// adapting mixer over every read.
#[allow(clippy::too_many_arguments)] // parallel of `encode`, one arg per coder input
pub(crate) fn decode(
    lens: &[u32],
    payload: &[u8],
    seq: &[u8],
    syms: &[u8],
    qmin: u8,
    k: usize,
    qc: &QCtx,
    out: &mut [u8],
) -> Result<()> {
    let mut mx = BinMixer::new(k);
    decode_into(
        &mut Adapting(&mut mx),
        lens,
        payload,
        seq,
        syms,
        qmin,
        qc,
        out,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense_of(quals: &[u8]) -> (Vec<u8>, [u8; 256], u8, usize) {
        let mut present = [false; 256];
        for &b in quals {
            present[b as usize] = true;
        }
        let syms: Vec<u8> = (0..=255u8).filter(|&b| present[b as usize]).collect();
        let mut map = [0u8; 256];
        for (i, &b) in syms.iter().enumerate() {
            map[b as usize] = i as u8;
        }
        (syms.clone(), map, syms[0], syms.len())
    }

    /// Synthetic reads with a base-correlated quality pattern: `n_reads` reads of
    /// increasing length, returning `(lens, seq, quals)`.
    fn fixture(n_reads: u32, base_len: usize) -> (Vec<u32>, Vec<u8>, Vec<u8>) {
        let bases = b"ACGTACGTAAAACCCCGGGGTTTTACGTTTTTAAAACGCG";
        let (mut seq, mut quals, mut lens) = (Vec::new(), Vec::new(), Vec::new());
        for r in 0..n_reads {
            let l = base_len + r as usize;
            for i in 0..l {
                let bb = bases[(r as usize * 5 + i) % bases.len()];
                seq.push(bb);
                quals.push(33 + ((bcode(bb) * 9 + i * 2 + r as usize) % 42) as u8);
            }
            lens.push(l as u32);
        }
        (lens, seq, quals)
    }

    #[test]
    fn encode_reads_refactor_identity() {
        // The shipped `encode` is now a thin wrapper over `encode_reads::<true>`;
        // pin the equivalence explicitly so a future divergence between the two
        // entry points (or an accidental behavior change under `ADAPT = true`)
        // shows up as a byte diff here rather than as silently rewritten archives.
        let (lens, seq, quals) = fixture(40, 60);
        let (_, dense, qmin, k) = dense_of(&quals);
        let qc = QCtx::flat();
        let want = encode(&lens, &quals, &seq, &dense, qmin, k, &qc);
        let mut mx = BinMixer::new(k);
        let mut enc = Encoder::new();
        encode_reads::<true>(&mut mx, &mut enc, &lens, &quals, &seq, &dense, qmin, &qc);
        assert_eq!(
            enc.finish(),
            want,
            "encode_reads::<true> must equal encode()"
        );
    }

    #[test]
    fn frozen_chunks_leave_the_mixer_untouched() {
        let (lens, seq, quals) = fixture(40, 60);
        let (_, dense, qmin, k) = dense_of(&quals);
        let qc = QCtx::flat();
        // Warm on the first half of the reads, then code the second half.
        let half = lens.len() / 2;
        let cut: usize = lens[..half].iter().map(|&l| l as usize).sum();
        let (mut warm, warm_bytes) = warm_mixer(
            &lens[..half],
            &quals[..cut],
            &seq[..cut],
            &dense,
            qmin,
            k,
            &qc,
        );
        assert!(
            !warm_bytes.is_empty(),
            "warmup must produce a coded segment"
        );
        // Coding the tail twice with `ADAPT = false` from the SAME mixer must
        // give byte-identical streams (the frozen path never mutates state),
        // and a clone of the snapshot must code the same bytes as the original.
        let tail_frozen = |mx: &mut BinMixer| {
            let mut enc = Encoder::new();
            encode_reads::<false>(
                mx,
                &mut enc,
                &lens[half..],
                &quals[cut..],
                &seq[cut..],
                &dense,
                qmin,
                &qc,
            );
            enc.finish()
        };
        let mut warm_clone = warm.clone();
        let a = tail_frozen(&mut warm_clone);
        let b = tail_frozen(&mut warm);
        let c = tail_frozen(&mut warm);
        assert_eq!(a, b, "clone and original must code identically");
        assert_eq!(b, c, "a frozen pass must not change the mixer");
        assert_eq!(
            chunk_bytes::<false>(
                &mut warm,
                &lens[half..],
                &quals[cut..],
                &seq[cut..],
                &dense,
                qmin,
                &qc,
            ),
            b.len(),
            "chunk_bytes must report exactly the frozen stream's length"
        );
        // The adaptive path from the same snapshot must code no larger a chunk
        // than a cold mixer would — the warm start is the point of the variant.
        let cold = chunk_bytes::<true>(
            &mut BinMixer::new(k),
            &lens[half..],
            &quals[cut..],
            &seq[cut..],
            &dense,
            qmin,
            &qc,
        );
        let warm_adapt = chunk_bytes::<true>(
            &mut warm,
            &lens[half..],
            &quals[cut..],
            &seq[cut..],
            &dense,
            qmin,
            &qc,
        );
        assert!(
            warm_adapt <= cold,
            "warm-clone chunk ({warm_adapt}) must not exceed the cold chunk ({cold})"
        );
    }

    #[test]
    fn model_bytes_counts_the_tables() {
        for k in [1, 2, 7, 50] {
            let slots: usize = BinMixer::new(k).tiers.iter().map(|t| t.probs.len()).sum();
            assert_eq!(model_bytes(k), 2 * slots as u64, "k={k}");
        }
    }

    #[test]
    fn roundtrip_binmix() {
        let (lens, seq, quals) = fixture(6, 9);
        let (syms, dense, qmin, k) = dense_of(&quals);
        let qc = QCtx::flat();
        let payload = encode(&lens, &quals, &seq, &dense, qmin, k, &qc);
        let mut out = vec![0u8; quals.len()];
        decode(&lens, &payload, &seq, &syms, qmin, k, &qc, &mut out).unwrap();
        assert_eq!(out, quals, "binmix round-trip must be lossless");
    }

    #[test]
    fn frozen_decode_roundtrips_and_is_shareable() {
        // A frozen-encoded chunk must decode back through the frozen decode
        // state, from a `&BinMixer` shared reference (the concurrent-chunk
        // sharing model), and repeated decodes from the same snapshot must
        // agree — the snapshot really is read-only on both sides.
        let (lens, seq, quals) = fixture(40, 60);
        let (syms, dense, qmin, k) = dense_of(&quals);
        let qc = QCtx::flat();
        let half = lens.len() / 2;
        let cut: usize = lens[..half].iter().map(|&l| l as usize).sum();
        let (mut warm, _) = warm_mixer(
            &lens[..half],
            &quals[..cut],
            &seq[..cut],
            &dense,
            qmin,
            k,
            &qc,
        );
        let payload = encode_chunk::<false>(
            &mut warm,
            &lens[half..],
            &quals[cut..],
            &seq[cut..],
            &dense,
            qmin,
            &qc,
        );
        let shared: &BinMixer = &warm;
        for _ in 0..2 {
            let mut out = vec![0u8; quals.len() - cut];
            decode_into(
                &mut Frozen(shared),
                &lens[half..],
                &payload,
                &seq[cut..],
                &syms,
                qmin,
                &qc,
                &mut out,
            )
            .unwrap();
            assert_eq!(out, &quals[cut..], "frozen chunk round-trip");
        }
    }

    #[test]
    fn roundtrip_binmix_tabled_quantizer() {
        // A non-flat quantizer must round-trip identically to the flat one — the
        // g-tables only relabel the context, never the coded symbol.
        let bases = b"ACGTACGTAAAACCCCGGGGTTTTACGTTTTTAAAACGCG";
        let (mut seq, mut quals, mut lens) = (Vec::new(), Vec::new(), Vec::new());
        for r in 0..6u32 {
            let l = 9 + r as usize;
            for i in 0..l {
                let bb = bases[(r as usize * 5 + i) % bases.len()];
                seq.push(bb);
                quals.push(33 + ((bcode(bb) * 9 + i * 2 + r as usize) % 42) as u8);
            }
            lens.push(l as u32);
        }
        let (syms, dense, qmin, k) = dense_of(&quals);
        // A hand-built tabled quantizer (dense rank for q1, coarse for q2/q3).
        let mut g1 = [0u8; 256];
        let mut g2 = [0u8; 256];
        let mut g3 = [0u8; 256];
        for (i, &b) in syms.iter().enumerate() {
            let cv = (b - qmin) as usize;
            g1[cv] = i as u8;
            g2[cv] = (i as u8) >> 2;
            g3[cv] = (i as u8) >> 3;
        }
        let qc = QCtx::from_tables(g1, g2, g3);
        let payload = encode(&lens, &quals, &seq, &dense, qmin, k, &qc);
        let mut out = vec![0u8; quals.len()];
        decode(&lens, &payload, &seq, &syms, qmin, k, &qc, &mut out).unwrap();
        assert_eq!(out, quals, "tabled-quantizer round-trip must be lossless");
    }

    #[test]
    fn roundtrip_binmix_single_symbol() {
        let seq = vec![b'A'; 40];
        let quals = vec![b'~'; 40];
        let lens = vec![40u32];
        let (syms, dense, qmin, k) = dense_of(&quals);
        let qc = QCtx::flat();
        let payload = encode(&lens, &quals, &seq, &dense, qmin, k, &qc);
        let mut out = vec![0u8; quals.len()];
        decode(&lens, &payload, &seq, &syms, qmin, k, &qc, &mut out).unwrap();
        assert_eq!(out, quals);
    }
}
