//! Long-read quality coder with sequence-geometry contexts.
//!
//! The successor of [`crate::binmix`] and the same kind of coder: each quality is
//! a short series of binary decisions, each predicted by several context tables
//! whose probabilities are mixed in the logit domain. It differs in what the
//! contexts look at and in how the predictions are combined:
//!
//! - **Contexts** ([`Features`]). A coarse context (the one `binmix` used), then
//!   the homopolymer geometry on *both* sides of the base with the read's running
//!   mean quality, then two six-base windows (-2..+3 and -4..+1) with the previous
//!   quality. The decoder has the whole sequence before it starts, so looking ahead
//!   is free.
//! - **Counters**. 22-bit probabilities that start fast and slow down as evidence
//!   accumulates, so sparse contexts become useful after a few observations.
//! - **Mixing**. Three weight sets, selected by the previous quality, the running
//!   mean and the homopolymer geometry, are averaged; an adaptive probability map
//!   then corrects the result per decision.
//!
//! Everything is integer arithmetic on tables that are built identically on both
//! sides, so a stream decodes to the same bytes on any platform.

use fqxv_range::{Decoder, Encoder, prefetch};

use crate::binmix::QCtx;
use crate::{Error, Result};

/// Number of context tables.
const TIERS: usize = 4;
/// log2 contexts per table. The first is indexed directly, the others hashed.
const TIER_BITS: [u32; TIERS] = [16, 18, 19, 18];
/// Observations after which a table's adaptation rate stops falling (the rate is
/// `1 / (n + 1.5)`). The coarse table is dense and tracks drift; the sparse ones
/// keep averaging.
const TIER_LIMIT: [u32; TIERS] = [30, 1023, 1023, 1023];
/// Mixer inputs: the tables, a constant bias, and padding to a vector width.
const INPUTS: usize = 8;
/// Stretched value of the bias input.
const BIAS: i32 = 256;
/// Number of averaged weight sets.
const SETS: usize = 3;
/// Contexts selecting each weight set, per tree node.
const SET_CTX: [usize; SETS] = [64, 16, 64];
/// Weights are Q16 and held within +-8. Unbounded, they would drift upward at
/// decisions that always go the same way. The bound also keeps the mixer's dot
/// product inside `i32`: at most `3 * 2^16 * (4 * 2047 + 256)`.
const MAX_WEIGHT: i32 = 1 << 19;
/// Weight update shift: `w += (err * stretch) >> LR_SHIFT`.
const LR_SHIFT: u32 = 11;
/// Adaptation shift of the probability map.
const APM_SHIFT: u32 = 6;
/// Interpolation points of the probability map across the logit range.
const APM_POINTS: usize = 33;
/// Precision of the probability given to the range coder.
const PBITS: u32 = 12;
/// `u32` slots per cache line.
const LINE: usize = 16;
/// Multiplier of the context hash (2^64 / phi).
const HASH: u64 = 0x9E37_79B9_7F4A_7C15;

/// How a quality symbol is spelled as binary decisions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Tree {
    /// `ceil(log2 k)` decisions, most significant bit first.
    Balanced,
    /// "Is it the most frequent symbol?", "the second?", ... Symbols are ranks.
    /// Cheaper and better modelled for the small, skewed alphabets of binned
    /// qualities.
    Ranked,
}

/// Lookup tables of the logistic function and of the counter rates.
struct Tables {
    /// 16-bit probability of a logit in `[-2048, 2047]`.
    squash: Vec<u16>,
    /// Logit of a 12-bit probability.
    stretch: Vec<i16>,
    /// `65536 / (n + 1.5)`.
    rate: Vec<u32>,
}

impl Tables {
    fn get() -> &'static Tables {
        static TABLES: std::sync::OnceLock<Tables> = std::sync::OnceLock::new();
        TABLES.get_or_init(Tables::build)
    }

    fn build() -> Self {
        let logistic = |i: usize, one: f64| one / (1.0 + (-(i as f64 - 2048.0) / 256.0).exp());
        let squash = (0..4096)
            .map(|i| logistic(i, 65536.0).round().clamp(2.0, 65534.0) as u16)
            .collect();
        // The smallest logit whose 12-bit probability reaches `p`.
        let mut stretch = Vec::with_capacity(4097);
        for x in 0..4096usize {
            let p = logistic(x, 4096.0).round().clamp(1.0, 4095.0) as usize;
            while stretch.len() <= p {
                stretch.push((x as i32 - 2048) as i16);
            }
        }
        stretch.resize(4097, 2047);
        let rate = (0..1024u32)
            .map(|n| (131_072 / (2 * n + 3)).min(65_535))
            .collect();
        Tables {
            squash,
            stretch,
            rate,
        }
    }

    /// Logit of a 12-bit probability.
    #[inline(always)]
    fn stretch(&self, p: u32) -> i32 {
        debug_assert!(p <= 4096);
        // SAFETY: the callers pass a wider probability shifted down to 12 bits.
        i32::from(unsafe { *self.stretch.get_unchecked(p as usize) })
    }

    /// 16-bit probability of a logit.
    #[inline(always)]
    fn squash(&self, x: i32) -> u32 {
        // SAFETY: the clamp bounds the index to `1..=4095`.
        u32::from(unsafe {
            *self
                .squash
                .get_unchecked((x.clamp(-2047, 2047) + 2048) as usize)
        })
    }
}

/// One cache line of counters, read and written through [`Tier::at`].
#[derive(Clone, Copy)]
#[repr(align(64))]
struct Line(#[expect(dead_code, reason = "accessed by pointer")] [u32; LINE]);

/// Where the counters of a tree's nodes sit within a context's row.
///
/// The top four levels fill the first cache line; each deeper subtree is stored
/// contiguously, so coding a symbol touches at most two lines per table. Subtrees
/// that hold no symbol are not stored, which is why [`Layout::slot`] clamps.
#[derive(Clone, Copy)]
struct Layout {
    /// Decisions of a balanced symbol.
    depth: u32,
    /// Levels below the first line.
    low: u32,
    /// Index of the last stored subtree.
    last_subtree: usize,
    /// Row length in slots: a power of two below one line, else whole lines.
    row: usize,
    /// Exclusive bound of the tree's node numbers.
    nodes: usize,
}

impl Layout {
    fn new(k: usize, tree: Tree) -> Self {
        let (depth, nodes) = match tree {
            // Nodes `1..k`, one per rank but the last.
            Tree::Ranked => (0, k.max(2).next_power_of_two()),
            Tree::Balanced => {
                let nodes = k.max(2).next_power_of_two();
                (nodes.trailing_zeros(), nodes)
            }
        };
        if nodes <= LINE {
            return Layout {
                depth,
                low: 0,
                last_subtree: 0,
                row: nodes,
                nodes,
            };
        }
        let low = depth - 4;
        let last_subtree = (k - 1) >> low;
        Layout {
            depth,
            low,
            last_subtree,
            row: (LINE + ((last_subtree + 1) << low)).next_multiple_of(LINE),
            nodes,
        }
    }

    /// Slot of `node`, which sits at `level` (the root is node 1 at level 0).
    #[inline(always)]
    fn slot(&self, node: usize, level: u32) -> usize {
        if level < 4 {
            node
        } else {
            let below = level - 4;
            // A corrupt stream can walk to a subtree without symbols.
            let subtree = ((node >> below) - LINE).min(self.last_subtree);
            let local = (1 << below) | (node & ((1 << below) - 1));
            LINE + (subtree << self.low) + local
        }
    }
}

/// Context table: one row of counters per context. A counter is a 22-bit
/// probability above a 10-bit observation count.
#[derive(Clone)]
struct Tier {
    lines: Vec<Line>,
}

impl Tier {
    fn new(bits: u32, row: usize) -> Self {
        const HALF: u32 = 1 << 31;
        Tier {
            lines: vec![Line([HALF; LINE]); ((1usize << bits) * row).div_ceil(LINE)],
        }
    }

    #[inline(always)]
    fn at(&self, i: usize) -> *const u32 {
        debug_assert!(i < self.lines.len() * LINE);
        self.lines.as_ptr().cast::<u32>().wrapping_add(i)
    }
}

/// One coded context: the row of each table and the weight set of each mixer.
#[derive(Clone, Copy, Default)]
struct Context {
    rows: [usize; TIERS],
    sets: [usize; SETS],
}

/// Coder state shared by both directions.
#[derive(Clone)]
pub(crate) struct Model {
    tiers: [Tier; TIERS],
    weights: [Vec<[i32; INPUTS]>; SETS],
    apm: Vec<u16>,
    layout: Layout,
    k: usize,
    tree: Tree,
    tables: &'static Tables,
}

/// Size of the tables of a [`Model`] for `k` symbols, leaving out its small ones.
pub(crate) fn model_bytes(k: usize, tree: Tree) -> u64 {
    let rows: u64 = TIER_BITS.iter().map(|b| 1 << b).sum();
    rows * Layout::new(k, tree).row as u64 * size_of::<u32>() as u64
}

/// The coding direction: codes one decision whose probability of 1 is `p / 4096`.
trait BitCoder {
    /// Code `bit` (ignored when decoding) and return it.
    fn code(&mut self, p: u32, bit: u32) -> u32;
}

impl BitCoder for Encoder {
    #[inline(always)]
    fn code(&mut self, p: u32, bit: u32) -> u32 {
        const ONE: u32 = 1 << PBITS;
        if bit == 1 {
            self.encode(0, p, ONE);
        } else {
            self.encode(p, ONE - p, ONE);
        }
        bit
    }
}

impl BitCoder for Decoder<'_> {
    #[inline(always)]
    fn code(&mut self, p: u32, _bit: u32) -> u32 {
        self.decode_bit(p, PBITS)
    }
}

impl Model {
    pub(crate) fn new(k: usize, tree: Tree) -> Self {
        let layout = Layout::new(k, tree);
        let tables = Tables::get();
        let mut start = [0i32; INPUTS];
        start[..TIERS].fill(65536 / TIERS as i32);
        let map: Vec<u16> = (0..APM_POINTS as i32)
            .map(|i| tables.squash((i - 16) * 128) as u16)
            .collect();
        Model {
            tiers: core::array::from_fn(|t| Tier::new(TIER_BITS[t], layout.row)),
            weights: core::array::from_fn(|s| vec![start; SET_CTX[s] * layout.nodes]),
            apm: map.repeat(layout.nodes),
            layout,
            k,
            tree,
            tables,
        }
    }

    /// Fetch the lines a symbol will need: the first of each row, and the one that
    /// holds the last decisions when the symbol is already known.
    #[inline(always)]
    fn prefetch(&self, c: &Context, symbol: Option<usize>) {
        for (tier, &row) in self.tiers.iter().zip(&c.rows) {
            prefetch(tier.at(row));
            if let Some(sym) = symbol
                && self.layout.low > 0
            {
                let line = LINE + ((sym >> self.layout.low) << self.layout.low);
                prefetch(tier.at(row + line));
            }
        }
    }

    /// Code one decision at tree node `node` and learn from it.
    #[inline(always)]
    fn decision<C: BitCoder>(
        &mut self,
        io: &mut C,
        c: &Context,
        node: usize,
        level: u32,
        bit: u32,
    ) -> u32 {
        let t = self.tables;
        let slot = self.layout.slot(node, level);
        let mut counters = [0u32; TIERS];
        let mut inputs = [0i32; INPUTS];
        for i in 0..TIERS {
            // SAFETY: `rows[i]` is a context index below the table's context count
            // times the row length, and `slot` is below the row length.
            counters[i] = unsafe { *self.tiers[i].at(c.rows[i] + slot) };
            inputs[i] = t.stretch(counters[i] >> 20);
        }
        inputs[TIERS] = BIAS;

        // The sets share their inputs, so averaging their outputs is one dot product
        // with the summed weights.
        let mut sum = [0i32; INPUTS];
        for s in 0..SETS {
            // SAFETY: `sets[s] <= (SET_CTX[s] - 1) * nodes` and `node < nodes`.
            let w = unsafe { self.weights[s].get_unchecked(c.sets[s] + node) };
            for i in 0..INPUTS {
                sum[i] += w[i];
            }
        }
        let dot: i32 = (0..INPUTS).map(|i| (sum[i] >> 3) * inputs[i]).sum();
        let logit = ((dot >> 13) / SETS as i32).clamp(-2047, 2047);
        let mixed = t.squash(logit);

        // Refine: interpolate the node's map at the mixed logit.
        let x = (logit + 2048) as usize;
        let at = node * APM_POINTS + (x >> 7);
        let right = (x & 127) as u32;
        // SAFETY: `x <= 4095`, so `at + 1 <= node * APM_POINTS + 32`, inside the map
        // of `nodes * APM_POINTS`.
        let (a, b) = unsafe {
            (
                u32::from(*self.apm.get_unchecked(at)),
                u32::from(*self.apm.get_unchecked(at + 1)),
            )
        };
        let refined = (a * (128 - right) + b * right) >> 7;
        let p = (((mixed + refined) >> 1) >> (16 - PBITS)).clamp(1, (1 << PBITS) - 1);
        let bit = io.code(p, bit);

        // Learn.
        let one = (bit << 16) as i32;
        let err = (one - mixed as i32) >> 4;
        let step: [i32; INPUTS] = core::array::from_fn(|i| (err * inputs[i]) >> LR_SHIFT);
        for s in 0..SETS {
            // SAFETY: as above.
            let w = unsafe { self.weights[s].get_unchecked_mut(c.sets[s] + node) };
            for i in 0..INPUTS {
                w[i] = (w[i] + step[i]).clamp(-MAX_WEIGHT, MAX_WEIGHT);
            }
        }
        // SAFETY: as above.
        let m = unsafe { self.apm.get_unchecked_mut(at + (right >> 6) as usize) };
        let cur = i32::from(*m);
        *m = (cur + ((one - cur) >> APM_SHIFT)).clamp(1, 65535) as u16;
        let target = i64::from(bit) << 22;
        for i in 0..TIERS {
            let (p, n) = (i64::from(counters[i] >> 10), counters[i] & 1023);
            // SAFETY: `n < 1024 == rate.len()`.
            let rate = i64::from(unsafe { *t.rate.get_unchecked(n as usize) });
            let p = (p + (((target - p) * rate) >> 16)).clamp(0, (1 << 22) - 1);
            let n = (n + 1).min(TIER_LIMIT[i]);
            // SAFETY: as above; `lines` is uniquely borrowed through `&mut self`.
            unsafe {
                *self.tiers[i]
                    .lines
                    .as_mut_ptr()
                    .cast::<u32>()
                    .add(c.rows[i] + slot) = ((p as u32) << 10) | n;
            }
        }
        bit
    }

    /// Code one symbol (ignored when decoding) and return it. A corrupt stream can
    /// yield a balanced symbol of `k` or more.
    #[inline(always)]
    fn symbol<C: BitCoder>(&mut self, io: &mut C, c: &Context, sym: usize) -> usize {
        match self.tree {
            Tree::Balanced => {
                let mut node = 1usize;
                for level in 0..self.layout.depth {
                    let bit = (sym >> (self.layout.depth - 1 - level)) & 1;
                    node = 2 * node + self.decision(io, c, node, level, bit as u32) as usize;
                }
                node - self.layout.nodes
            }
            Tree::Ranked => {
                for rank in 0..self.k - 1 {
                    if self.decision(io, c, rank + 1, 0, u32::from(sym == rank)) == 1 {
                        return rank;
                    }
                }
                self.k - 1
            }
        }
    }
}

/// 2-bit base code; anything but ACGT folds to 0.
#[inline(always)]
fn base_code(b: u8) -> u32 {
    match b {
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 0,
    }
}

/// The alphabet of a stream and what both directions derive from it.
pub(crate) struct Alphabet<'a> {
    /// Quality byte of each coded symbol (of each rank under [`Tree::Ranked`]).
    pub(crate) symbols: &'a [u8],
    /// Smallest quality byte.
    pub(crate) qmin: u8,
    /// Largest quality byte.
    pub(crate) qmax: u8,
    pub(crate) tree: Tree,
    pub(crate) quant: &'a QCtx,
}

impl Alphabet<'_> {
    pub(crate) fn model(&self) -> Model {
        Model::new(self.symbols.len(), self.tree)
    }

    /// Running-mean bucket (0..16) of a mean quality above `qmin`.
    fn mean_buckets(&self) -> [u8; 256] {
        let span = usize::from(self.qmax - self.qmin) + 1;
        core::array::from_fn(|q| (q * 16 / span).min(15) as u8)
    }
}

/// Walks one read, producing the context of each position from the bases around
/// it and the qualities before it.
struct Features<'a> {
    seq: &'a [u8],
    quant: &'a QCtx,
    mean_bucket: &'a [u8; 256],
    row: usize,
    nodes: usize,
    pos: usize,
    /// Homopolymer run up to and including this base, and what is left after it.
    run: u32,
    left: u32,
    /// Bases at offsets -5..=6, two bits each, the current one at bit 10.
    window: u32,
    /// The two previous qualities above `qmin`.
    q1: usize,
    q2: usize,
    /// Running mean quality, 8 fractional bits.
    mean: u32,
}

impl<'a> Features<'a> {
    #[inline(always)]
    fn new(
        seq: &'a [u8],
        quant: &'a QCtx,
        mean_bucket: &'a [u8; 256],
        row: usize,
        nodes: usize,
    ) -> Self {
        let window = seq
            .iter()
            .take(7)
            .enumerate()
            .fold(0, |w, (i, &b)| w | (base_code(b) << (10 + 2 * i)));
        let mut f = Features {
            seq,
            quant,
            mean_bucket,
            row,
            nodes,
            pos: 0,
            run: 1,
            left: 0,
            window,
            q1: 0,
            q2: 0,
            mean: 0,
        };
        f.left = f.run_left();
        f
    }

    /// Bases after `pos` that repeat it. Scanned once per run.
    #[inline(always)]
    fn run_left(&self) -> u32 {
        let Some((&b, rest)) = self.seq.get(self.pos..).and_then(<[u8]>::split_first) else {
            return 0;
        };
        rest.iter().take_while(|&&n| n == b).count() as u32
    }

    /// Move past a position whose quality was `q` above `qmin`.
    #[inline(always)]
    fn advance(&mut self, q: u8) {
        let cv = u32::from(q);
        self.mean = if self.pos == 0 {
            cv << 8
        } else {
            self.mean + (cv << 4) - (self.mean >> 4)
        };
        self.q2 = self.q1;
        self.q1 = usize::from(q);
        self.pos += 1;
        let incoming = self.seq.get(self.pos + 6).map_or(0, |&b| base_code(b));
        self.window = (self.window >> 2) | (incoming << 22);
        if self.left > 0 {
            self.left -= 1;
            self.run += 1;
        } else {
            self.run = 1;
            self.left = self.run_left();
        }
    }

    #[inline(always)]
    fn context(&self) -> Context {
        let q1 = u32::from(self.quant.g1[self.q1]) & 0x3F;
        let q2 = u32::from(self.quant.g2[self.q2]) & 0x7;
        let mean = u32::from(self.mean_bucket[(self.mean >> 8) as usize & 0xFF]);
        let base = (self.window >> 10) & 3;
        let next = (self.window >> 12) & 3;
        let (run, left) = (self.run, self.left);
        let coarse = q1 | (q2 << 6) | (base << 9) | (next << 11) | (run.min(7) << 13);
        let geometry = q1
            | (base << 6)
            | (run.min(15) << 8)
            | (left.min(15) << 12)
            | (mean << 16)
            | (next << 20);
        let around = ((self.window >> 6) & 0xFFF) | ((self.q1 as u32) << 12);
        let behind = ((self.window >> 2) & 0xFFF) | (q1 << 12);
        let hash = |key: u32, t: usize| {
            (u64::from(key).wrapping_mul(HASH) >> (64 - TIER_BITS[t])) as usize * self.row
        };
        Context {
            rows: [
                coarse as usize * self.row,
                hash(geometry, 1),
                hash(around, 2),
                hash(behind, 3),
            ],
            sets: [
                q1 as usize * self.nodes,
                mean as usize * self.nodes,
                (left.min(7) | (run.min(7) << 3)) as usize * self.nodes,
            ],
        }
    }
}

/// Code whole reads with `model`, which keeps what it learned; the range coder is
/// flushed at the end. `sum(lens) == quals.len() == seq.len()`.
pub(crate) fn encode(
    model: &mut Model,
    alphabet: &Alphabet<'_>,
    lens: &[u32],
    quals: &[u8],
    seq: &[u8],
    between_reads: &dyn Fn(),
) -> Vec<u8> {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 was just detected.
        return unsafe { encode_avx2(model, alphabet, lens, quals, seq, between_reads) };
    }
    encode_reads(model, alphabet, lens, quals, seq, between_reads)
}

/// [`encode_reads`] compiled for AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn encode_avx2(
    model: &mut Model,
    alphabet: &Alphabet<'_>,
    lens: &[u32],
    quals: &[u8],
    seq: &[u8],
    between_reads: &dyn Fn(),
) -> Vec<u8> {
    encode_reads(model, alphabet, lens, quals, seq, between_reads)
}

#[inline(always)]
fn encode_reads(
    model: &mut Model,
    alphabet: &Alphabet<'_>,
    lens: &[u32],
    mut quals: &[u8],
    mut seq: &[u8],
    between_reads: &dyn Fn(),
) -> Vec<u8> {
    let mut dense = [0u8; 256];
    for (i, &s) in alphabet.symbols.iter().enumerate() {
        dense[usize::from(s)] = i as u8;
    }
    let buckets = alphabet.mean_buckets();
    let mut enc = Encoder::new();
    for &l in lens {
        between_reads();
        let (q, s);
        (q, quals) = quals.split_at(l as usize);
        (s, seq) = seq.split_at(l as usize);
        let Some(&first) = q.first() else { continue };
        let (row, nodes) = (model.layout.row, model.layout.nodes);
        let mut f = Features::new(s, alphabet.quant, &buckets, row, nodes);
        // The next symbol's context is known before this one is coded, so its
        // table lines can load meanwhile.
        let mut cur = f.context();
        let mut sym = usize::from(dense[usize::from(first)]);
        for (i, &b) in q.iter().enumerate() {
            let (c, dv) = (cur, sym);
            if let Some(&n) = q.get(i + 1) {
                f.advance(b - alphabet.qmin);
                cur = f.context();
                sym = usize::from(dense[usize::from(n)]);
                model.prefetch(&cur, Some(sym));
            }
            model.symbol(&mut enc, &c, dv);
        }
    }
    enc.finish()
}

/// Decode the reads `lens` from `payload` into `out`, the inverse of [`encode`].
/// `out` and `seq` must both hold `sum(lens)` bytes.
pub(crate) fn decode(
    model: &mut Model,
    alphabet: &Alphabet<'_>,
    lens: &[u32],
    payload: &[u8],
    seq: &[u8],
    out: &mut [u8],
    between_reads: &dyn Fn(),
) -> Result<()> {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 was just detected.
        return unsafe { decode_avx2(model, alphabet, lens, payload, seq, out, between_reads) };
    }
    decode_reads(model, alphabet, lens, payload, seq, out, between_reads)
}

/// [`decode_reads`] compiled for AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn decode_avx2(
    model: &mut Model,
    alphabet: &Alphabet<'_>,
    lens: &[u32],
    payload: &[u8],
    seq: &[u8],
    out: &mut [u8],
    between_reads: &dyn Fn(),
) -> Result<()> {
    decode_reads(model, alphabet, lens, payload, seq, out, between_reads)
}

#[inline(always)]
fn decode_reads(
    model: &mut Model,
    alphabet: &Alphabet<'_>,
    lens: &[u32],
    payload: &[u8],
    mut seq: &[u8],
    mut out: &mut [u8],
    between_reads: &dyn Fn(),
) -> Result<()> {
    let buckets = alphabet.mean_buckets();
    let mut dec = Decoder::new(payload);
    for &l in lens {
        between_reads();
        let l = l as usize;
        if seq.len() < l || out.len() < l {
            return Err(Error::Malformed("sequence shorter than quality lengths"));
        }
        let (s, o);
        (s, seq) = seq.split_at(l);
        (o, out) = out.split_at_mut(l);
        let (row, nodes) = (model.layout.row, model.layout.nodes);
        let mut f = Features::new(s, alphabet.quant, &buckets, row, nodes);
        for slot in o {
            let c = f.context();
            model.prefetch(&c, None);
            let sym = model.symbol(&mut dec, &c, 0);
            let b = *alphabet
                .symbols
                .get(sym)
                .ok_or(Error::Malformed("decoded symbol outside alphabet"))?;
            *slot = b;
            f.advance(b - alphabet.qmin);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn model_bytes_counts_the_tables() {
        for (k, tree) in [
            (1, Tree::Ranked),
            (7, Tree::Ranked),
            (9, Tree::Balanced),
            (50, Tree::Balanced),
        ] {
            let lines: usize = Model::new(k, tree)
                .tiers
                .iter()
                .map(|t| t.lines.len())
                .sum();
            assert_eq!(
                model_bytes(k, tree),
                (lines * size_of::<Line>()) as u64,
                "k={k}"
            );
        }
        // The largest alphabet there is.
        assert!(model_bytes(94, Tree::Balanced) <= 512 << 20);
    }

    #[test]
    fn layout_slots_are_distinct_and_in_row() {
        for k in 1..=94usize {
            let layout = Layout::new(k, Tree::Balanced);
            let mut seen = vec![false; layout.row];
            for level in 0..layout.depth {
                for node in 1usize << level..2 << level {
                    let slot = layout.slot(node, level);
                    assert!(slot < layout.row, "k={k} node={node}");
                    // Nodes above no symbol may share a slot; the others may not.
                    let first = (node << (layout.depth - level)) - layout.nodes;
                    if first < k {
                        assert!(!seen[slot], "k={k} node={node} shares slot {slot}");
                        seen[slot] = true;
                    }
                }
            }
            let ranked = Layout::new(k.min(LINE), Tree::Ranked);
            assert!(k.min(LINE) <= ranked.row && ranked.row <= LINE);
        }
    }

    /// The vectorized build of the coder must write and read the same bytes as the
    /// portable one.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn avx2_matches_scalar() {
        if !std::is_x86_feature_detected!("avx2") {
            return;
        }
        let mut x = 0x9E37_79B9u32;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            x
        };
        for (k, tree) in [(5usize, Tree::Ranked), (40, Tree::Balanced)] {
            let symbols: Vec<u8> = (0..k as u8).map(|i| 33 + i).collect();
            let quant = QCtx::flat();
            let alphabet = Alphabet {
                symbols: &symbols,
                qmin: 33,
                qmax: 32 + k as u8,
                tree,
                quant: &quant,
            };
            let lens = vec![700u32; 12];
            let n = 700 * 12;
            let seq: Vec<u8> = (0..n).map(|_| b"ACGT"[next() as usize % 4]).collect();
            let quals: Vec<u8> = (0..n)
                .map(|_| symbols[(next() % k as u32).min(next() % k as u32) as usize])
                .collect();
            let want = encode_reads(
                &mut alphabet.model(),
                &alphabet,
                &lens,
                &quals,
                &seq,
                &|| (),
            );
            // SAFETY: AVX2 was detected above.
            let got = unsafe {
                encode_avx2(
                    &mut alphabet.model(),
                    &alphabet,
                    &lens,
                    &quals,
                    &seq,
                    &|| (),
                )
            };
            assert!(got == want, "k={k}: encoders disagree");
            let (mut a, mut b) = (vec![0u8; n], vec![0u8; n]);
            decode_reads(
                &mut alphabet.model(),
                &alphabet,
                &lens,
                &want,
                &seq,
                &mut a,
                &|| (),
            )
            .expect("scalar decode");
            // SAFETY: AVX2 was detected above.
            unsafe {
                decode_avx2(
                    &mut alphabet.model(),
                    &alphabet,
                    &lens,
                    &want,
                    &seq,
                    &mut b,
                    &|| (),
                )
            }
            .expect("avx2 decode");
            assert!(a == quals && b == quals, "k={k}: decoders disagree");
        }
    }
}
