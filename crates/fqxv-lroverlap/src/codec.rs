//! The lossless container codec: `encode` reads → a self-contained byte block,
//! `decode` the block → the exact reads back, in the original order.
//!
//! [`encode`] runs the crate's pipeline (subsample → overlaps → layout →
//! consensus → place every read → banded edit script) and, unlike
//! `examples/encode.rs` (which only *measures* the stream sizes), serialises
//! every stream the decoder needs into one framed blob:
//!
//! - the per-contig **reference** consensi (stored raw, entropy-coded);
//! - a **manifest** — for each read, in encode order, its original id and
//!   whether it was coded as an edit script or as a standalone literal — which
//!   is what lets [`decode`] restore the *original* read order from the
//!   reference-grouped streams;
//! - the per-read **flip / placement / op / run / sub / indel** streams;
//! - **literals** for reads that landed on no reference;
//! - a **non-ACGT exception list** `(global base index, byte)`, applied last, so
//!   losslessness never depends on how the aligner coded an `N` or a lowercase
//!   base.
//!
//! Read lengths terminate each read's op run on decode (ops are consumed until
//! the produced length equals `lens[r]`), so the format self-describes lengths
//! the same way `fqxv-seq` does.
//!
//! ## Shared reference (whole-file)
//!
//! The reference above is by far the largest single stream, and at high coverage
//! the container splits a file into several blocks that each self-assemble and
//! **re-store the same reference**. [`build_reference`] + [`encode_against`] hoist
//! it out: assemble one [`Reference`] over the whole file, store it **once** (the
//! container writes it as a shared frame), and code every block's reads against
//! that frozen frame with [`encode_against`] (a distinct bitstream version), which
//! is byte-for-byte the standalone block *minus* the reference streams.
//! [`decode_against`] inverts it given the same reference. Placement is per-read
//! against a frozen frame, so a read codes identically regardless of which block
//! it lands in — no block-boundary penalty.

use std::ops::Range;

use rayon::prelude::*;

use fqxv_bytes::{read_varint, write_varint};
use fqxv_dna::{code_strict, revcomp_acgt};

use crate::anchorgap::{coding_script, gap_chainer};
use crate::edits::{EditReader, EditStreams, read_header, write_header};
use crate::{
    Alignment, Anchored, ChainOpts, ConsensusOpts, Error, Index, LayoutOpts, MAX_BASES_PER_BYTE,
    Op, Repeat, Sketch, align_banded, consensus, find_overlaps, layout, place_all, wfa_align_opt,
};

/// Above this drift-derived band the banded DP is the faster aligner; at or below
/// it the read is similar enough to its reference that score-proportional WFA
/// wins decisively (≈35× at HiFi's ~0.5% error, where a 13 kb read needs ~60
/// edits). The threshold is the measured WFA-vs-DP crossover (~5% divergence,
/// band ≈ 32); see `examples/wfa_bench.rs`. Above it — ONT-class reads — WFA's
/// O(s²) time and memory both lose, so the DP stays.
const WFA_CODING_MAX_BAND: usize = 32;

/// Align a read to its reference consensus for coding, picking the aligner by the
/// read's expected divergence (its chain-drift `band`): WFA for the low-drift
/// (HiFi-class) reads, the banded DP otherwise. WFA returns a different
/// equal-cost path, so a divergence-gated encoder is NOT byte-identical to the
/// pure-DP one — but both round-trip, and the decoder is agnostic to which
/// produced the edit script. On the rare read whose small band under-estimated
/// its true divergence, WFA caps out and we fall back to the DP for a real
/// alignment rather than take the bounded `[Del, Ins]` rewrite.
pub(crate) fn align_for_coding(refr: &[u8], query: &[u8], band: usize) -> Alignment {
    if band <= WFA_CODING_MAX_BAND {
        // A low-drift read's true edit distance is ~O(band); cap generously above
        // it so a genuinely similar read never caps, while a mis-estimated one
        // bails after O(cap²) work instead of exploring unbounded wavefronts.
        let cap = (band as u32 * 4).max(64);
        if let Some(a) = wfa_align_opt(refr, query, cap) {
            return a;
        }
    }
    align_banded(refr, query, band)
}

/// Format tag for a `fqxv-lroverlap` sequence block.
const MAGIC: [u8; 3] = *b"LRO";
/// Bitstream version for a self-contained block ([`encode`]/[`decode`]): the
/// reference consensi are stored inline. Bump on any layout change (nothing on
/// disk is stable yet).
const VERSION: u8 = 1;
/// Bitstream version for a block coded against a shared [`Reference`]
/// ([`encode_against`]/[`decode_against`]): identical to [`VERSION`] except the
/// reference consensi are NOT stored — the caller supplies them.
const VERSION_SHARED: u8 = 2;

/// Format tag for a standalone shared [`Reference`] frame (see
/// [`Reference::encode`]).
const REF_MAGIC: [u8; 3] = *b"LRR";
/// Bitstream version of a [`Reference`] frame.
const REF_VERSION: u8 = 1;

/// Coverage the layout is fed after subsampling. The layout is excellent at
/// ~40× and starves past it (see `layout.rs`); every read is then placed against
/// the consensus it produces, so the reference is amortised over the whole
/// block. Deriving the stride from this target keeps it out of the caller's API.
const TARGET_LAYOUT_COVERAGE: usize = 40;

/// Hard ceiling on the layout subsample, independent of the coverage estimate.
///
/// The subsample exists only to build reference consensi — a few tens of ×
/// coverage of each locus is ample and the layout starves past ~40× anyway, so
/// no locus needs more than this many reads. The estimate that sizes the stride
/// (`derive_stride`) can miss on high-redundancy input — an amplicon block is
/// one locus copied ~150k times, and if its reads are noisy enough that half of
/// their minimizers are unique, the stride is 1. Every read then enters the overlap→layout→consensus
/// pipeline: the search runs for minutes and the fragmented layout's placement
/// matrix OOM-kills the block (#139). This cap bounds the subsample regardless.
/// It sits far above what any normal block subsamples to (target coverage of a
/// real genome), so those blocks keep their exact stride and stay byte-identical.
const MAX_LAYOUT_SUBSAMPLE: usize = 32_768;

/// One extra reference base past a read's own length, so the banded aligner has
/// somewhere to place a trailing deletion.
/// Part of the format of a tile, whose decoder orients no more of the neighbour than this
/// past the tile's own length: it may grow only with [`crate::tile`]'s version.
pub(crate) const REF_TAIL: usize = 64;

/// Options for [`encode`]. None affect [`decode`] — the block self-describes.
#[derive(Debug, Clone)]
pub struct EncodeOpts {
    /// Minimizer sketch; pick [`Sketch::hifi`] for low-error long reads,
    /// [`Sketch::ont`] for noisy ones. Affects ratio and speed, not correctness.
    pub sketch: Sketch,
    /// Layout subsample stride. `None` derives it from estimated coverage so the
    /// layout sees ~40×; `Some(1)` disables subsampling.
    pub stride: Option<usize>,
    /// Slack added to each read's own chain drift when sizing its alignment band.
    pub band_margin: usize,
    /// Hard cap on the band, so one pathological chain cannot allocate a
    /// quadratic DP table.
    pub band_cap: usize,
    /// Alignment band half-width for the multi-reference tiler
    /// ([`tile_encode`](crate::tile_encode)). Each read is coded against *raw*
    /// earlier neighbour reads (not a voted consensus), so a tile sits at the
    /// sum of both reads' error (~13.5% on ONT) and needs a wider band than the
    /// consensus coder. 256 is the cheaper measured operating point (1.142
    /// b/base on ONT); 768 trades encode time for ~1.056. Affects ratio and
    /// speed only — the block self-describes, so decode is unaffected.
    pub tile_band: usize,
    /// How many candidate reference reads the tiler tries per tile before
    /// committing ([`tile_encode`](crate::tile_encode)). At high (ONT) coverage
    /// many earlier reads overlap the same span, each with an independent error
    /// pattern; aligning the furthest-reaching `tile_max_refs` of them and
    /// keeping the cheapest edit script picks a reference that happens to agree
    /// with the query at more positions, the way CoLoRd chooses its anchor. `1`
    /// is the plain greedy max-reach cover (one alignment per tile, the cheapest
    /// operating point); higher trades ~linearly more alignment time for ratio.
    /// Affects ratio and speed only — the block self-describes, so decode is
    /// unaffected.
    pub tile_max_refs: usize,
    /// **Measurement-only** knob for the multi-reference tiler
    /// ([`tile_encode`](crate::tile_encode)): `Some(n)` splits the block's reads
    /// into `n` contiguous chunks of ~equal cumulative bases and confines every
    /// tile's reference to reads of its *own* chunk (on top of the existing
    /// earlier-id constraint), so each chunk's reads reference nothing outside
    /// it — the layout a chunk-parallel `tile_decode` would need. The container's
    /// `FQXV_DIAG_TILECHUNK` sweep uses it to price that confinement in ratio;
    /// nothing ships it. `None` (the default) is byte-identical to the
    /// pre-knob tiler. Like every option here, decode is unaffected — the block
    /// self-describes.
    pub diag_confine_chunks: Option<usize>,
}

impl Default for EncodeOpts {
    fn default() -> Self {
        Self {
            sketch: Sketch::ont(),
            stride: None,
            band_margin: 32,
            band_cap: 2048,
            tile_band: 256,
            tile_max_refs: 1,
            diag_confine_chunks: None,
        }
    }
}

/// A frozen cross-read reference: the per-contig consensus sequences reads are
/// coded against. Built once by [`build_reference`] (over a block, or the whole
/// file) and shared immutably — it is `Send + Sync` — across [`encode_against`] /
/// [`decode_against`] calls. Storing it once and coding every block against it is
/// what removes the redundant per-block reference copies (issue #168).
#[derive(Debug, Clone, Default)]
pub struct Reference {
    /// Consensus contigs in index order (the order [`place_all`] assigns targets).
    consensi: Vec<Vec<u8>>,
}

impl Reference {
    /// The consensus contigs, in index order.
    #[must_use]
    pub fn consensi(&self) -> &[Vec<u8>] {
        &self.consensi
    }

    /// Number of consensus contigs.
    #[must_use]
    pub fn len(&self) -> usize {
        self.consensi.len()
    }

    /// Whether the reference has no contigs (assembly found no shared locus).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.consensi.is_empty()
    }

    /// Total consensus bases across all contigs.
    #[must_use]
    pub fn total_bases(&self) -> usize {
        self.consensi.iter().map(Vec::len).sum()
    }

    /// Serialise the reference to a self-contained, entropy-coded frame: contig
    /// count, per-contig lengths, and the concatenated consensus bases. The
    /// container stores this once per file (see issue #168); [`Reference::decode`]
    /// inverts it. This is byte-for-byte the reference portion a self-contained
    /// block stores inline, just lifted out with its own magic/version.
    pub fn encode(&self) -> Result<Vec<u8>, Error> {
        let mut out = Vec::new();
        out.extend_from_slice(&REF_MAGIC);
        out.push(REF_VERSION);
        put_contigs(&mut out, &self.consensi)?;
        Ok(out)
    }

    /// Decode a frame produced by [`Reference::encode`].
    pub fn decode(src: &[u8]) -> Result<Self, Error> {
        let mut pos = 0usize;
        if src.get(..REF_MAGIC.len()) != Some(&REF_MAGIC) {
            return Err(Error::Corrupt);
        }
        pos += REF_MAGIC.len();
        let version = *src.get(pos).ok_or(Error::Corrupt)?;
        pos += 1;
        if version != REF_VERSION {
            return Err(Error::Corrupt);
        }
        // No read counts here to bound by; the floor spares a small frame of very
        // repetitive contigs.
        let mut room = src.len().saturating_mul(MAX_BASES_PER_BYTE).max(1 << 26);
        let (bytes, contigs) = get_contigs(src, &mut pos, &mut room)?;
        if contigs.last().map_or(0, |c| c.end) != bytes.len() {
            return Err(Error::Corrupt);
        }
        let consensi = contigs.into_iter().map(|c| bytes[c].to_vec()).collect();
        Ok(Reference { consensi })
    }
}

/// Append a contig count, the contig lengths and their concatenated bases.
fn put_contigs(out: &mut Vec<u8>, contigs: &[Vec<u8>]) -> Result<(), Error> {
    write_varint(out, contigs.len() as u64);
    let mut lens_raw = Vec::new();
    for c in contigs {
        write_varint(&mut lens_raw, c.len() as u64);
    }
    put_stream(out, &lens_raw)?;
    put_stream(out, &contigs.concat())
}

/// Read what [`put_contigs`] wrote: the bases, and the range of each contig in them.
fn get_contigs(
    src: &[u8],
    pos: &mut usize,
    room: &mut usize,
) -> Result<(Vec<u8>, Vec<Range<usize>>), Error> {
    let n_contigs = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    let lens_raw = get_stream(src, pos, room)?;
    let bytes = get_stream(src, pos, room)?;
    // `n_contigs` is untrusted, so do NOT pre-reserve it (a crafted count is an
    // allocation bomb); each contig length costs at least one varint byte, so the loop
    // errors out of `lens_raw` long before an absurd count is reached.
    let mut contigs = Vec::new();
    let (mut at, mut start) = (0usize, 0usize);
    for _ in 0..n_contigs {
        let len = read_varint(&lens_raw, &mut at).ok_or(Error::Corrupt)? as usize;
        let end = start.checked_add(len).ok_or(Error::Corrupt)?;
        if end > bytes.len() {
            return Err(Error::Corrupt);
        }
        contigs.push(start..end);
        start = end;
    }
    Ok((bytes, contigs))
}

/// The most bytes that all streams of a block of `n` reads and `total_bases` bases can
/// hold together. Most bases cost a byte or less, in a match run or as a literal. The
/// worst, a tile or an indel of its own that is also an exception, stays below 16, and so
/// do a read's length and manifest.
pub(crate) fn stream_cap(n: usize, total_bases: usize) -> usize {
    n.saturating_add(total_bases)
        .saturating_mul(16)
        .saturating_add(1024)
}

/// Strict 2-bit base code: `A C G T` → `0 1 2 3`, everything else → `4` (a
/// placeholder the exception list overwrites on decode). Deliberately *not*
/// case-folding — a lowercase base is preserved verbatim through the exceptions.
#[inline]
pub(crate) fn base_code(b: u8) -> u8 {
    code_strict(b).min(4)
}

/// Entropy-code `raw` with the smaller of order-0 / order-1 rANS and frame it as
/// `[varint raw_len][varint enc_len][enc bytes]`. Empty streams store only a
/// zero length. The order tag lives inside the rANS header, so [`get_stream`]
/// needs no discriminator of its own.
pub(crate) fn put_stream(out: &mut Vec<u8>, raw: &[u8]) -> Result<(), Error> {
    write_varint(out, raw.len() as u64);
    if raw.is_empty() {
        return Ok(());
    }
    let e0 = fqxv_rans::encode(raw, fqxv_rans::Order::Zero).map_err(|_| Error::Corrupt)?;
    let e1 = fqxv_rans::encode(raw, fqxv_rans::Order::One).map_err(|_| Error::Corrupt)?;
    let enc = if e1.len() <= e0.len() { e1 } else { e0 };
    write_varint(out, enc.len() as u64);
    out.extend_from_slice(&enc);
    Ok(())
}

/// Read a stream framed by [`put_stream`], and take its length off `room`: what the
/// streams of the block may still hold.
pub(crate) fn get_stream(src: &[u8], pos: &mut usize, room: &mut usize) -> Result<Vec<u8>, Error> {
    let raw_len = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    // The declared length sizes the output, and a few coded bytes can declare any.
    *room = room.checked_sub(raw_len).ok_or(Error::Corrupt)?;
    if raw_len == 0 {
        return Ok(Vec::new());
    }
    let enc_len = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    let end = pos.checked_add(enc_len).ok_or(Error::Corrupt)?;
    let enc = src.get(*pos..end).ok_or(Error::Corrupt)?;
    *pos = end;
    let out = fqxv_rans::decode_bounded(enc, raw_len).map_err(|_| Error::Corrupt)?;
    if out.len() != raw_len {
        return Err(Error::Corrupt);
    }
    Ok(out)
}

/// One group's reads: their edit streams, plus the manifest and placements.
#[derive(Default)]
struct Streams {
    edits: EditStreams,
    placements: Vec<u8>,
    flips: Vec<u8>,
    /// Manifest, encode order: original read id of every read in this group.
    read_ids: Vec<u8>,
    /// Manifest, encode order: `0` = edit-script coded, `1` = literal.
    kinds: Vec<u8>,
}

impl Streams {
    fn merge(&mut self, o: &Streams) {
        self.edits.merge(&o.edits);
        self.placements.extend_from_slice(&o.placements);
        self.flips.extend_from_slice(&o.flips);
        self.read_ids.extend_from_slice(&o.read_ids);
        self.kinds.extend_from_slice(&o.kinds);
    }

    /// Add read `r` as literal bases.
    fn push_literal(&mut self, r: usize, bases: &[u8]) {
        write_varint(&mut self.read_ids, r as u64);
        self.kinds.push(1);
        self.edits.push_literal(bases);
    }
}

/// Everything [`serialize`] needs beyond the reference and read lengths: the
/// per-read edit streams grouped by contig (plus the trailing orphan group) and the
/// group counts. Produced by [`code_against`].
struct Coded {
    /// One count per contig (reads placed on it), then the orphan group count.
    counts: Vec<u64>,
    /// All edit streams, concatenated in group order.
    all: Streams,
}

/// The layout stride that thins `reads` to about [`TARGET_LAYOUT_COVERAGE`], from how
/// often their minimizers occur.
///
/// Half of all minimizer occurrences are of minimizers at least as frequent as the one
/// this measures, so that much of the input keeps its target coverage. The rest may be
/// thinned below it, and then codes less well against the reference.
/// Counting distinct minimizers instead, and calling that the genome, does not work at
/// depth: every sequencing error adds up to `w` minimizers seen once, which on a 300x
/// HiFi run outnumber the real ones many times over and hide most of the coverage.
///
/// Where half of the occurrences or more are unique (noisy reads, or low coverage)
/// this is 1, no thinning.
fn derive_stride(sketch: Sketch, reads: &[&[u8]]) -> usize {
    let mut seeds: Vec<u64> = reads
        .par_iter()
        .flat_map_iter(|r| sketch.seeds(r).into_iter().map(|m| m.hash))
        .collect();
    // Sorted, so the result does not depend on the number of threads.
    seeds.par_sort_unstable();
    let mut counts: Vec<usize> = seeds.chunk_by(|a, b| a == b).map(<[u64]>::len).collect();
    counts.par_sort_unstable();
    let mut seen = 0;
    let depth = counts.into_iter().find(|&c| {
        seen += c;
        2 * seen >= seeds.len()
    });
    (depth.unwrap_or(1) / TARGET_LAYOUT_COVERAGE).max(1)
}

/// Cumulative byte offsets into `seq` for reads of the given `lens`, validating
/// that the lengths sum to `seq.len()`.
pub(crate) fn compute_offs(lens: &[u32], seq_len: usize) -> Result<Vec<usize>, Error> {
    let mut offs = Vec::with_capacity(lens.len() + 1);
    let mut acc = 0usize;
    for &l in lens {
        offs.push(acc);
        acc += l as usize;
    }
    offs.push(acc);
    if acc != seq_len {
        return Err(Error::Corrupt);
    }
    Ok(offs)
}

/// Assemble a [`Reference`] from long reads: subsample the layout to a target
/// coverage, find overlaps, lay out contigs, and vote a consensus per multi-read
/// contig. This is the assembly half of [`encode`],
/// hoisted so the container can build one reference over the whole file and share
/// it across blocks (issue #168). Pure function of the input (and thread-count
/// invariant), so the shared reference is deterministic.
pub fn build_reference(lens: &[u32], seq: &[u8], opts: &EncodeOpts) -> Result<Reference, Error> {
    let sketch = opts.sketch;
    let n = lens.len();
    let offs = compute_offs(lens, seq.len())?;
    let read_at = |r: usize| &seq[offs[r]..offs[r + 1]];
    let all_refs: Vec<&[u8]> = (0..n).map(read_at).collect();

    // ---- subsample the layout ------------------------------------------
    let stride = match opts.stride {
        Some(s) => s.max(1),
        None => derive_stride(sketch, &all_refs),
    };
    // Raise the stride if needed so the subsample cannot exceed the ceiling; a
    // stride of `ceil(n / cap)` yields at most `cap` subsampled reads (#139).
    let stride = stride.max(n.div_ceil(MAX_LAYOUT_SUBSAMPLE.max(1)));
    let sub: Vec<u32> = (0..n as u32).step_by(stride).collect();
    let sub_lens: Vec<u32> = sub.iter().map(|&r| lens[r as usize]).collect();
    let mut sub_seq: Vec<u8> = Vec::new();
    for &r in &sub {
        sub_seq.extend_from_slice(read_at(r as usize));
    }
    let sub_offs = compute_offs(&sub_lens, sub_seq.len())?;
    let sub_read_at = |i: usize| &sub_seq[sub_offs[i]..sub_offs[i + 1]];

    // ---- overlaps → layout → consensus over the subsample --------------
    let idx = Index::build(&sub_lens, &sub_seq, sketch, Repeat::default())?;
    let ovs: Vec<Vec<_>> = (0..sub.len())
        .into_par_iter()
        .map(|r| find_overlaps(&idx, r as u32, sub_read_at(r), ChainOpts::default()))
        .collect();
    let contigs = layout(&sub_lens, &ovs, LayoutOpts::default());

    let consensi: Vec<Vec<u8>> = contigs
        .par_iter()
        .filter(|c| c.reads.len() > 1)
        .filter_map(|c| {
            let mut by_id: Vec<Vec<u8>> = vec![Vec::new(); sub.len()];
            for p in &c.reads {
                let r = sub_read_at(p.read as usize);
                by_id[p.read as usize] = if p.flip { revcomp_acgt(r) } else { r.to_vec() };
            }
            let cons = consensus(
                c,
                &by_id,
                ConsensusOpts {
                    sketch,
                    ..ConsensusOpts::default()
                },
            );
            if cons.is_empty() {
                None
            } else {
                Some(cons.seq)
            }
        })
        .collect();

    Ok(Reference { consensi })
}

/// Place every read on its best-scoring consensus and code it as an edit script
/// (or a literal orphan). This is the coding half of [`encode`], factored so both
/// the self-contained [`encode`] and the shared-reference [`encode_against`] share
/// it verbatim — the only difference between the two block versions is whether the
/// caller stores `consensi` in the block.
fn code_against(
    consensi: &[Vec<u8>],
    lens: &[u32],
    seq: &[u8],
    offs: &[usize],
    opts: &EncodeOpts,
) -> Result<Coded, Error> {
    let sketch = opts.sketch;
    let n = lens.len();
    let read_at = |r: usize| &seq[offs[r]..offs[r + 1]];
    let all_refs: Vec<&[u8]> = (0..n).map(read_at).collect();

    // Anchor-restricted coding (#226) is the default; `FQXV_LRO_NO_ANCHORGAP=1`
    // forces the whole-window banded DP everywhere for A/B (mirrors the tiler's
    // `FQXV_TILE_NO_ANCHORGAP`). Even on the anchor path, a read whose reference
    // shares too few exact k-mers to chain still falls back to the DP — the anchor
    // path never *loses* coverage, it only avoids re-deriving the exact matches a
    // recovered chain already proved. Read once here, not per read.
    let anchorgap = std::env::var_os("FQXV_LRO_NO_ANCHORGAP").is_none();

    // ---- place every read on its best-scoring reference ----------------
    // One combined index over all consensi, queried once per read, rather than
    // one `place_against` pass per consensus (`consensi × reads` overlap searches
    // — tens of millions on an amplicon block, the encode-time sink of #139).
    // `place_all` returns `(consensus index, placement)` per read; a read on no
    // reference stays `None` and codes standalone.
    let best: Vec<Option<(usize, Anchored)>> =
        place_all(consensi, &all_refs, sketch, ChainOpts::default());

    // Group placed reads by reference, ordered by (offset, read) so delta-coded
    // placements are small and the order is total.
    let mut by_ref: Vec<Vec<(u32, u32)>> = vec![Vec::new(); consensi.len()];
    for (r, b) in best.iter().enumerate() {
        if let Some((ci, a)) = b {
            by_ref[*ci].push((a.offset, r as u32));
        }
    }
    for v in &mut by_ref {
        v.sort_unstable();
    }

    // ---- code each read against its reference --------------------------
    let chainer = gap_chainer(sketch);
    let per_contig: Vec<Streams> = consensi
        .par_iter()
        .enumerate()
        .map(|(ci, cs)| {
            let aligned: Vec<Option<(usize, Vec<Op>)>> = by_ref[ci]
                .par_iter()
                .map(|&(_, r)| {
                    let a = best[r as usize].expect("assigned").1;
                    let raw = read_at(r as usize);
                    let read = if a.flip {
                        revcomp_acgt(raw)
                    } else {
                        raw.to_vec()
                    };
                    let start = a.offset as usize;
                    let end = (start + read.len() + REF_TAIL).min(cs.len());
                    if start >= end {
                        return None;
                    }
                    let band = (a.drift as usize + opts.band_margin).min(opts.band_cap);
                    let refwin = &cs[start..end];
                    let ops = coding_script(refwin, &read, band, sketch, &chainer, anchorgap);
                    Some((start, ops))
                })
                .collect();

            let mut s = Streams::default();
            let mut prev_start: i64 = 0;
            for (idx, slot) in aligned.into_iter().enumerate() {
                let r = by_ref[ci][idx].1 as usize;
                let Some((start, ops)) = slot else {
                    s.push_literal(r, read_at(r));
                    continue;
                };
                write_varint(&mut s.read_ids, r as u64);
                s.kinds.push(0);
                s.flips.push(u8::from(best[r].expect("assigned").1.flip));
                let d = start as i64 - prev_start;
                prev_start = start as i64;
                write_varint(&mut s.placements, fqxv_bytes::zigzag(d));
                s.edits.push_script(&cs[start..], &ops);
            }
            s
        })
        .collect();

    // Orphans — reads on no reference — as a final literal-only group.
    let mut orphans = Streams::default();
    let mut orphan_count = 0u64;
    for (r, b) in best.iter().enumerate() {
        if b.is_none() {
            orphans.push_literal(r, read_at(r));
            orphan_count += 1;
        }
    }

    // Group counts (encode order): one per contig, then the orphan group.
    let mut counts: Vec<u64> = by_ref.iter().map(|v| v.len() as u64).collect();
    counts.push(orphan_count);

    let mut all = Streams::default();
    for s in &per_contig {
        all.merge(s);
    }
    all.merge(&orphans);

    Ok(Coded { counts, all })
}

/// Serialise a coded block. `store_ref` is `Some(consensi)` for a self-contained
/// [`VERSION`] block (reference inline) and `None` for a shared-reference
/// [`VERSION_SHARED`] block (the caller holds the reference). Everything else is
/// identical, so the two block versions differ only by the reference streams.
fn serialize(
    version: u8,
    store_ref: Option<&[Vec<u8>]>,
    lens: &[u32],
    seq: &[u8],
    coded: &Coded,
) -> Result<Vec<u8>, Error> {
    let mut out = write_header(MAGIC, version, lens)?;
    if let Some(consensi) = store_ref {
        put_contigs(&mut out, consensi)?;
    }

    let mut counts_raw = Vec::new();
    for &c in &coded.counts {
        write_varint(&mut counts_raw, c);
    }
    put_stream(&mut out, &counts_raw)?;

    put_stream(&mut out, &coded.all.read_ids)?;
    put_stream(&mut out, &coded.all.kinds)?;
    put_stream(&mut out, &coded.all.flips)?;
    put_stream(&mut out, &coded.all.placements)?;
    coded.all.edits.write(&mut out, seq)?;
    Ok(out)
}

/// Compress a block of long reads. `lens[r]` is the length of read `r`; `seq` is
/// their bases concatenated in order. Returns a self-contained block that
/// [`decode`] inverts exactly — the reference consensi are stored inline. For the
/// shared-reference variant (reference stored once per file) see
/// [`build_reference`] + [`encode_against`].
pub fn encode(lens: &[u32], seq: &[u8], opts: &EncodeOpts) -> Result<Vec<u8>, Error> {
    let offs = compute_offs(lens, seq.len())?;
    let refr = build_reference(lens, seq, opts)?;
    let coded = code_against(&refr.consensi, lens, seq, &offs, opts)?;
    serialize(VERSION, Some(&refr.consensi), lens, seq, &coded)
}

/// Compress a block of long reads against a shared, externally-stored
/// [`Reference`]. The returned block omits the reference streams (so the reference
/// is not re-stored per block); [`decode_against`] inverts it given the same
/// reference. `opts` need not match the reference's build options — placement and
/// coding are pure functions of the reference the caller passes in — though the
/// sketch should match so overlaps are found the same way.
pub fn encode_against(
    reference: &Reference,
    lens: &[u32],
    seq: &[u8],
    opts: &EncodeOpts,
) -> Result<Vec<u8>, Error> {
    let offs = compute_offs(lens, seq.len())?;
    let coded = code_against(&reference.consensi, lens, seq, &offs, opts)?;
    serialize(VERSION_SHARED, None, lens, seq, &coded)
}

/// Reconstruct the reads from the edit streams, given the reference contigs
/// `refs`. Shared by [`decode`] (reference read from the block) and
/// [`decode_against`] (reference supplied by the caller). `pos` must point at the
/// group-counts stream, and `room` is what the streams from there on may hold.
fn reconstruct(
    src: &[u8],
    pos: &mut usize,
    refs: &[&[u8]],
    lens: &[u32],
    offs: &[usize],
    total_bases: usize,
    mut room: usize,
) -> Result<Vec<u8>, Error> {
    let n = lens.len();
    let n_contigs = refs.len();

    // Groups + manifest + streams.
    // Each contig has a count, however few the reads.
    room = room.saturating_add(stream_cap(n_contigs, 0));
    let room = &mut room;
    let counts_raw = get_stream(src, pos, room)?;
    let mut cp = 0usize;
    let mut counts = Vec::with_capacity(n_contigs + 1);
    for _ in 0..n_contigs + 1 {
        counts.push(read_varint(&counts_raw, &mut cp).ok_or(Error::Corrupt)? as usize);
    }

    let read_ids = get_stream(src, pos, room)?;
    let kinds = get_stream(src, pos, room)?;
    let flips = get_stream(src, pos, room)?;
    let placements = get_stream(src, pos, room)?;
    let mut edits = EditReader::new(src, pos, room)?;

    let mut seq = vec![0u8; total_bases];
    // Each read is coded once. Without this, a few bytes of manifest could have a long
    // read rebuilt millions of times.
    let mut seen = vec![false; n];
    // Cursors into each stream, advanced in the exact order `serialize` wrote them.
    let mut idp = 0usize; // read_ids
    let mut kp = 0usize; // kinds
    let mut fp = 0usize; // flips
    let mut pp = 0usize; // placements

    for (ci, &count) in counts.iter().enumerate() {
        let is_orphan_group = ci == n_contigs;
        let mut prev_start: i64 = 0;
        for _ in 0..count {
            let r = read_varint(&read_ids, &mut idp).ok_or(Error::Corrupt)? as usize;
            if r >= n || std::mem::replace(&mut seen[r], true) {
                return Err(Error::Corrupt);
            }
            let kind = *kinds.get(kp).ok_or(Error::Corrupt)?;
            kp += 1;
            if kind == 1 {
                // Corrected later by exceptions.
                let mut read = Vec::new();
                edits.literal(lens[r] as usize, &mut read)?;
                seq[offs[r]..offs[r + 1]].copy_from_slice(&read);
                continue;
            }
            if is_orphan_group {
                return Err(Error::Corrupt); // orphan group is literal-only
            }
            let flip = *flips.get(fp).ok_or(Error::Corrupt)? != 0;
            fp += 1;
            let d = fqxv_bytes::unzigzag(read_varint(&placements, &mut pp).ok_or(Error::Corrupt)?);
            let start = prev_start.wrapping_add(d) as usize;
            prev_start = prev_start.wrapping_add(d);
            let cs = *refs.get(ci).ok_or(Error::Corrupt)?;
            let cs = cs.get(start..).ok_or(Error::Corrupt)?;

            let mut read = Vec::with_capacity(lens[r] as usize);
            edits.replay(cs, lens[r] as usize, &mut read)?;
            if flip {
                read = revcomp_acgt(&read);
            }
            seq[offs[r]..offs[r + 1]].copy_from_slice(&read);
        }
    }
    edits.finish(&mut seq)?;
    Ok(seq)
}

/// Decompress a block produced by [`encode`], returning `(lens, seq)` in the
/// original read order.
pub fn decode(src: &[u8]) -> Result<(Vec<u32>, Vec<u8>), Error> {
    let mut pos = 0usize;
    let (total_bases, lens, offs, mut room) = read_header(src, &mut pos, MAGIC, VERSION)?;

    // References, stored inline in a `VERSION` block.
    let (bytes, contigs) = get_contigs(src, &mut pos, &mut room)?;
    let refs: Vec<&[u8]> = contigs.into_iter().map(|c| &bytes[c]).collect();

    let seq = reconstruct(src, &mut pos, &refs, &lens, &offs, total_bases, room)?;
    Ok((lens, seq))
}

/// Decompress a block produced by [`encode_against`], returning `(lens, seq)` in
/// the original read order. `reference` must be the exact same [`Reference`] the
/// block was coded against.
pub fn decode_against(reference: &Reference, src: &[u8]) -> Result<(Vec<u32>, Vec<u8>), Error> {
    let mut pos = 0usize;
    let (total_bases, lens, offs, room) = read_header(src, &mut pos, MAGIC, VERSION_SHARED)?;
    let refs: Vec<&[u8]> = reference.consensi.iter().map(Vec::as_slice).collect();
    let seq = reconstruct(src, &mut pos, &refs, &lens, &offs, total_bases, room)?;
    Ok((lens, seq))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random ACGT of `len` bases from `seed`.
    fn rand_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(1);
        (0..len)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACGT"[(s & 3) as usize]
            })
            .collect()
    }

    /// `n` reads of 2 kb spread evenly over a random genome, one base in `errors`
    /// substituted.
    fn reads_at_depth(genome: usize, depth: usize, errors: u64) -> Vec<Vec<u8>> {
        let g = rand_seq(genome, 5);
        let n = genome * depth / 2_000;
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        (0..n)
            .map(|i| {
                let at = i * (genome - 2_000) / n;
                let mut r = g[at..at + 2_000].to_vec();
                for b in &mut r {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    if x.is_multiple_of(errors) {
                        *b = if *b == b'A' { b'C' } else { b'A' };
                    }
                }
                r
            })
            .collect()
    }

    #[test]
    fn the_layout_stride_follows_the_depth_and_not_the_errors() {
        let stride = |reads: &[Vec<u8>]| {
            let refs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
            derive_stride(Sketch::hifi(), &refs)
        };
        // 200x: clean, and with HiFi errors, which make most distinct minimizers.
        for errors in [u64::MAX, 500] {
            let s = stride(&reads_at_depth(20_000, 200, errors));
            assert!((3..=5).contains(&s), "stride {s} at one error in {errors}");
        }
        // Nothing to thin at the target depth or below it, nor in noisy reads.
        assert_eq!(stride(&reads_at_depth(20_000, 40, 500)), 1);
        assert_eq!(stride(&reads_at_depth(20_000, 3, 500)), 1);
        assert_eq!(stride(&reads_at_depth(20_000, 200, 10)), 1);
        assert_eq!(stride(&[]), 1);
        // A shallow majority is not thinned for the sake of a deep repeat.
        let mut mixed = reads_at_depth(100_000, 30, 500);
        mixed.extend(reads_at_depth(4_000, 500, 500));
        assert_eq!(stride(&mixed), 1);
    }

    fn roundtrip(reads: &[Vec<u8>], opts: &EncodeOpts) {
        let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
        let seq: Vec<u8> = reads.iter().flat_map(|r| r.iter().copied()).collect();
        let enc = encode(&lens, &seq, opts).expect("encode");
        let (dl, ds) = decode(&enc).expect("decode");
        assert_eq!(dl, lens, "lengths");
        assert_eq!(ds, seq, "sequence must round-trip exactly");
    }

    /// Round-trip through the shared-reference path: build one reference over the
    /// reads, code them against it (no inline reference), and decode with the same
    /// reference. Must reconstruct the reads exactly.
    fn roundtrip_shared(reads: &[Vec<u8>], opts: &EncodeOpts) {
        let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
        let seq: Vec<u8> = reads.iter().flat_map(|r| r.iter().copied()).collect();
        let reference = build_reference(&lens, &seq, opts).expect("build_reference");
        // The reference frame round-trips independently.
        let frame = reference.encode().expect("reference encode");
        let reference2 = Reference::decode(&frame).expect("reference decode");
        assert_eq!(
            reference2.consensi(),
            reference.consensi(),
            "reference frame"
        );

        let enc = encode_against(&reference, &lens, &seq, opts).expect("encode_against");
        let (dl, ds) = decode_against(&reference2, &enc).expect("decode_against");
        assert_eq!(dl, lens, "lengths");
        assert_eq!(
            ds, seq,
            "sequence must round-trip exactly against a shared reference"
        );
    }

    fn owned(reads: &[&[u8]]) -> Vec<Vec<u8>> {
        reads.iter().map(|r| r.to_vec()).collect()
    }

    #[test]
    fn decode_rejects_oversized_header_counts_without_aborting() {
        // Decode-path allocation guards (#142 class): a hostile read count must not
        // drive a `Vec::with_capacity` bomb, and a hostile `total_bases` must be
        // rejected before it sizes the `vec![0u8; total_bases]` output zero-fill.
        // Each returns `Corrupt` rather than aborting on the allocation. `decode`
        // and `decode_against` share `read_header`, so the `total_bases` guard
        // covers both.

        // (a) Oversized read count `n`, empty lengths stream, zero total_bases:
        // reaches the (now unreserved) length loop and errors on the exhausted
        // stream instead of pre-reserving `n` elements.
        let mut src = Vec::new();
        src.extend_from_slice(&MAGIC);
        src.push(VERSION);
        write_varint(&mut src, 1u64 << 62);
        write_varint(&mut src, 0);
        put_stream(&mut src, &[]).unwrap();
        assert!(matches!(decode(&src), Err(Error::Corrupt)));

        // (b) `total_bases` far larger than the coded block could hold: rejected up
        // front by the MAX_BASES_PER_BYTE guard.
        let mut src = Vec::new();
        src.extend_from_slice(&MAGIC);
        src.push(VERSION);
        write_varint(&mut src, 1);
        write_varint(&mut src, 1u64 << 50);
        assert!(matches!(decode(&src), Err(Error::Corrupt)));

        // (c) Oversized inline contig count: the reference-collection loop is also
        // unreserved and errors on the empty contig-length stream.
        let mut src = Vec::new();
        src.extend_from_slice(&MAGIC);
        src.push(VERSION);
        write_varint(&mut src, 0); // n reads
        write_varint(&mut src, 0); // total_bases
        put_stream(&mut src, &[]).unwrap(); // lens_raw
        write_varint(&mut src, 1u64 << 62); // absurd n_contigs
        put_stream(&mut src, &[]).unwrap(); // ref_lens_raw
        put_stream(&mut src, &[]).unwrap(); // ref_bytes
        assert!(matches!(decode(&src), Err(Error::Corrupt)));
    }

    /// A read of two bases, coded as a deletion of `skip` reference bases and a match of
    /// two, over a reference of eight. As a self-contained block and as one coded against
    /// the reference, decoded.
    fn decode_match_after(skip: u32) -> [Result<Vec<u8>, Error>; 2] {
        let reference = Reference {
            consensi: vec![b"ACGTACGT".to_vec()],
        };
        let mut all = Streams {
            flips: vec![0],
            kinds: vec![0],
            ..Streams::default()
        };
        write_varint(&mut all.read_ids, 0);
        write_varint(&mut all.placements, 0);
        all.edits
            .push_script(b"ACGTACGT", &[Op::Del(skip), Op::Match(2)]);
        let coded = Coded {
            counts: vec![1, 0],
            all,
        };
        let own = serialize(VERSION, Some(&reference.consensi), &[2], b"GT", &coded).unwrap();
        let shared = serialize(VERSION_SHARED, None, &[2], b"GT", &coded).unwrap();
        [decode(&own), decode_against(&reference, &shared)].map(|r| r.map(|(_, seq)| seq))
    }

    #[test]
    fn a_match_past_the_end_of_the_reference_is_refused() {
        for r in decode_match_after(6) {
            assert_eq!(r.unwrap(), b"GT");
        }
        // Across the end, from the end, and from beyond it.
        for skip in [7, 8, 9, 1000, u32::MAX] {
            for r in decode_match_after(skip) {
                assert!(matches!(r, Err(Error::Corrupt)), "skip {skip}: {r:?}");
            }
        }
    }

    #[test]
    fn a_read_coded_twice_is_refused() {
        let coded = |times: usize| {
            let mut all = Streams::default();
            for _ in 0..times {
                write_varint(&mut all.read_ids, 0);
                write_varint(&mut all.placements, 0);
                all.flips.push(0);
                all.kinds.push(0);
                all.edits.push_script(b"ACGTACGT", &[Op::Match(2)]);
            }
            let counts = vec![times as u64, 0];
            let contigs = [b"ACGTACGT".to_vec()];
            serialize(VERSION, Some(&contigs), &[2], b"AC", &Coded { counts, all }).unwrap()
        };
        assert_eq!(decode(&coded(1)).unwrap().1, b"AC");
        assert!(matches!(decode(&coded(2)), Err(Error::Corrupt)));
    }

    #[test]
    fn empty_and_singletons() {
        let opts = EncodeOpts {
            stride: Some(1),
            ..EncodeOpts::default()
        };
        roundtrip(&[], &opts);
        roundtrip(&owned(&[b"ACGTACGTACGT"]), &opts);
        roundtrip(&owned(&[b"", b"A", b"ACGT"]), &opts);
        // The shared path must also degrade gracefully on trivial input (a
        // reference with no contigs → every read is an orphan literal).
        roundtrip_shared(&[], &opts);
        roundtrip_shared(&owned(&[b"ACGTACGTACGT"]), &opts);
        roundtrip_shared(&owned(&[b"", b"A", b"ACGT"]), &opts);
    }

    #[test]
    fn non_acgt_and_lowercase_survive() {
        let opts = EncodeOpts {
            stride: Some(1),
            ..EncodeOpts::default()
        };
        // These form no contig, so they exercise the literal + exception path.
        roundtrip(&owned(&[b"ACGTNNNNacgtACGTRYKM"]), &opts);
        roundtrip(&owned(&[b"NNNN", b"acgtacgt", b"ACGTNacgtN"]), &opts);
        roundtrip_shared(&owned(&[b"ACGTNNNNacgtACGTRYKM"]), &opts);
        roundtrip_shared(&owned(&[b"NNNN", b"acgtacgt", b"ACGTNacgtN"]), &opts);
    }

    /// Reads that tile a genome form a contig and are coded against its
    /// consensus — the edit-script/reference path, plus an unrelated orphan and
    /// embedded non-ACGT bases that must survive it.
    fn tiled_reads(seed: u64) -> Vec<Vec<u8>> {
        let genome = rand_seq(30_000, seed);
        let mut reads: Vec<Vec<u8>> = (0..10)
            .map(|i| {
                let mut s = genome[i * 2000..i * 2000 + 6000].to_vec();
                // ~0.7% substitutions: sequencing error the aligner must code.
                for (j, b) in s.iter_mut().enumerate() {
                    if (i * 7 + j) % 143 == 0 {
                        *b = b"ACGT"[((*b as usize) + 1) & 3];
                    }
                }
                // Every other read comes off the sequencer reverse-complemented.
                if i % 2 == 1 { revcomp_acgt(&s) } else { s }
            })
            .collect();
        // A non-ACGT base and a lowercase base inside a placed read.
        reads[0][100] = b'N';
        reads[2][250] = b'n';
        // An unrelated read: lands on no reference, coded as a literal orphan.
        reads.push(rand_seq(4000, seed ^ 0xdead));
        reads
    }

    #[test]
    fn tiled_contig_roundtrips_through_edit_scripts() {
        let opts = EncodeOpts {
            sketch: Sketch::ont(),
            stride: Some(1),
            ..EncodeOpts::default()
        };
        for seed in [1u64, 88, 12345] {
            roundtrip(&tiled_reads(seed), &opts);
        }
    }

    #[test]
    fn tiled_contig_roundtrips_against_shared_reference() {
        let opts = EncodeOpts {
            sketch: Sketch::ont(),
            stride: Some(1),
            ..EncodeOpts::default()
        };
        for seed in [1u64, 88, 12345] {
            roundtrip_shared(&tiled_reads(seed), &opts);
        }
    }

    /// A reference built over the WHOLE set codes every one of several disjoint
    /// blocks — the container's use case (issue #168): one shared reference,
    /// coded per block, each block decoded against the same reference.
    #[test]
    fn shared_reference_codes_disjoint_blocks() {
        let opts = EncodeOpts {
            sketch: Sketch::ont(),
            stride: Some(1),
            ..EncodeOpts::default()
        };
        let all = tiled_reads(88);
        let lens: Vec<u32> = all.iter().map(|r| r.len() as u32).collect();
        let seq: Vec<u8> = all.iter().flat_map(|r| r.iter().copied()).collect();
        let reference = build_reference(&lens, &seq, &opts).expect("build_reference");

        // Split the reads into three contiguous blocks; each is coded against the
        // whole-file reference and must decode to its own reads exactly.
        let bounds = [0usize, 4, 8, all.len()];
        for w in bounds.windows(2) {
            let (s, e) = (w[0], w[1]);
            let blk_lens: Vec<u32> = lens[s..e].to_vec();
            let blk_seq: Vec<u8> = all[s..e].iter().flat_map(|r| r.iter().copied()).collect();
            let enc =
                encode_against(&reference, &blk_lens, &blk_seq, &opts).expect("encode_against");
            let (dl, ds) = decode_against(&reference, &enc).expect("decode_against");
            assert_eq!(dl, blk_lens, "block [{s},{e}) lengths");
            assert_eq!(ds, blk_seq, "block [{s},{e}) sequence");
        }
    }

    proptest::proptest! {
        // A full assemble + encode + decode per case; cap the count so this
        // stays a fast regression net rather than a slow test.
        #![proptest_config(proptest::prelude::ProptestConfig::with_cases(64))]

        /// Any pile of arbitrary-byte reads round-trips exactly — the exception
        /// list makes losslessness independent of the alphabet, and short/empty
        /// reads exercise the boundaries. Both the self-contained and the
        /// shared-reference paths must reconstruct exactly.
        #[test]
        fn arbitrary_reads_round_trip(
            reads in proptest::collection::vec(
                proptest::collection::vec(proptest::prelude::any::<u8>(), 0..40),
                0..24,
            )
        ) {
            let opts = EncodeOpts { stride: Some(1), ..EncodeOpts::default() };
            let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
            let seq: Vec<u8> = reads.iter().flat_map(|r| r.iter().copied()).collect();

            let enc = encode(&lens, &seq, &opts).expect("encode");
            let (dl, ds) = decode(&enc).expect("decode");
            proptest::prop_assert_eq!(&dl, &lens);
            proptest::prop_assert_eq!(&ds, &seq);

            let reference = build_reference(&lens, &seq, &opts).expect("build_reference");
            let enc2 = encode_against(&reference, &lens, &seq, &opts).expect("encode_against");
            let (dl2, ds2) = decode_against(&reference, &enc2).expect("decode_against");
            proptest::prop_assert_eq!(dl2, lens);
            proptest::prop_assert_eq!(ds2, seq);
        }
    }

    #[test]
    fn output_is_thread_count_invariant() {
        let reads = tiled_reads(88);
        let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
        let seq: Vec<u8> = reads.iter().flat_map(|r| r.iter().copied()).collect();
        let opts = EncodeOpts {
            sketch: Sketch::ont(),
            stride: Some(1),
            ..EncodeOpts::default()
        };
        let run = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| encode(&lens, &seq, &opts).expect("encode"))
        };
        assert_eq!(
            run(1),
            run(8),
            "encode output must be byte-identical regardless of thread count"
        );
    }

    /// The shared-reference path is likewise thread-count invariant: both the
    /// reference assembly and the per-block coding must be pure functions.
    #[test]
    fn shared_reference_is_thread_count_invariant() {
        let reads = tiled_reads(88);
        let lens: Vec<u32> = reads.iter().map(|r| r.len() as u32).collect();
        let seq: Vec<u8> = reads.iter().flat_map(|r| r.iter().copied()).collect();
        let opts = EncodeOpts {
            sketch: Sketch::ont(),
            stride: Some(1),
            ..EncodeOpts::default()
        };
        let run = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let reference = build_reference(&lens, &seq, &opts).expect("build_reference");
                    let frame = reference.encode().expect("reference encode");
                    let block =
                        encode_against(&reference, &lens, &seq, &opts).expect("encode_against");
                    (frame, block)
                })
        };
        assert_eq!(
            run(1),
            run(8),
            "shared-reference output must be byte-identical regardless of thread count"
        );
    }
}
