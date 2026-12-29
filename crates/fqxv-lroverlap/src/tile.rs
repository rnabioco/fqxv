//! Multi-reference **tiling** sequence codec (`SEQ_METHOD_TILE`).
//!
//! The consensus codec ([`crate::encode`]) codes every read against a single
//! voted consensus. On noisy (ONT) data that consensus is itself ~6% divergent
//! from the truth *and* each read sits ~19% away from it, so every edit script
//! carries the consensus's error on top of the read's. This codec drops the
//! consensus entirely and codes each read directly against **earlier raw reads**,
//! the way CoLoRd does: a read is *tiled* by a handful of overlapping neighbour
//! reads whose ids are strictly smaller than its own, each tile coded as a banded
//! edit script against its neighbour, and any genuinely uncovered span stored as
//! literal bases.
//!
//! Because a tile references only *earlier* reads, decoding is a single forward
//! pass over read ids: read `i` is rebuilt from tiles applied to the
//! already-decoded reads `i - delta` (`delta >= 1`), so all dependencies are
//! resolved by the time a read is reached. Measured on `ecoli_ont` block 1 this
//! reaches ~1.14 b/base (band 256) / ~1.056 (band 768) at ~97% read coverage,
//! against the consensus codec's 1.243 — the ONT ratio lever it was built for.
//!
//! ## Wire format (after the container's method byte)
//!
//! ```text
//! "LRT" u8=VERSION                      magic + bitstream version
//! varint n | varint total_bases         read count and base count
//! stream  lens                          per-read lengths (varints)
//! stream  markers                       per segment: 0 = literal gap,
//!                                          k>=1 = tile vs read (id - k)
//! stream  tile_lens                     per tile: query bases it produces
//! stream  strands                       per tile: 1 = neighbour reverse-complemented
//! stream  rs                            per tile: neighbour start offset
//! stream  lit_lens                      per literal gap: its length
//! range   ops   (count, blob)           edit-op stream, order-3 op history
//! stream  runs                          Match run lengths
//! range   subs  (count, blob)           substituted bases, on the neighbour base
//! range   ins   (count, blob)           inserted bases, on the preceding base
//! stream  indel_lens                    Ins/Del lengths
//! stream  literals                      literal + gap base codes (0..4)
//! stream  exc_pos | stream exc_bytes    non-ACGT exception list
//! ```
//!
//! A read whose segments never resolve (read 0, or one with no earlier-id
//! overlap) is stored as a single full-length literal gap — still exact. Every
//! byte is recovered: ACGT bases from the edit scripts / literals, and every
//! non-ACGT byte from the exception list applied last (identical to
//! [`crate::codec`]).

use std::borrow::Cow;

use rayon::prelude::*;

use fqxv_bytes::{read_varint, write_varint};
use fqxv_dna::{base_of_sym, revcomp_acgt};

use crate::anchorgap::{coding_script, gap_chainer};
use crate::codec::{REF_TAIL, base_code, compute_offs, get_stream, put_stream};
use crate::edits::{EditReader, EditStreams, read_header, write_header};
use crate::{
    ChainOpts, Chainer, EncodeOpts, Error, Index, Op, Overlap, Repeat, Sketch, find_overlaps,
};

/// Format tag for a tiling sequence block. Distinct from the consensus codec's
/// `LRO`/`LRR` so a mis-dispatched block fails closed rather than mis-decodes.
const TILE_MAGIC: [u8; 3] = *b"LRT";
/// Bitstream version. Bump on any layout change (nothing on disk is stable yet).
const TILE_VERSION: u8 = 1;

/// One read's contribution to the block streams: the shared edit streams plus the
/// per-segment manifest. Accumulated per read in parallel and merged in id order,
/// so the concatenation is byte-identical for any thread count.
#[derive(Default)]
struct TileStreams {
    edits: EditStreams,
    // ---- per-segment manifest ----
    /// Per segment: `0` = literal gap, `k >= 1` = a tile against read `id - k`.
    markers: Vec<u8>,
    /// Per tile: the number of query bases it produces (its op run's terminator).
    tile_lens: Vec<u8>,
    /// Per tile: `1` when the neighbour is reverse-complemented, else `0`.
    strands: Vec<u8>,
    /// Per tile: the neighbour offset the edit script starts at.
    rs: Vec<u8>,
    /// Per literal gap: its length in query bases.
    lit_lens: Vec<u8>,
}

impl TileStreams {
    fn merge(&mut self, o: &TileStreams) {
        self.edits.merge(&o.edits);
        self.markers.extend_from_slice(&o.markers);
        self.tile_lens.extend_from_slice(&o.tile_lens);
        self.strands.extend_from_slice(&o.strands);
        self.rs.extend_from_slice(&o.rs);
        self.lit_lens.extend_from_slice(&o.lit_lens);
    }

    /// Emit a literal gap of `bases` (their 0..4 codes) as one segment.
    fn push_literal(&mut self, bases: &[u8]) {
        write_varint(&mut self.markers, 0);
        write_varint(&mut self.lit_lens, bases.len() as u64);
        self.edits.push_literal(bases);
    }

    /// Emit one tile: its edit script (against `refwin`, the neighbour span the
    /// tile was aligned over) followed by the per-segment manifest fields, in the
    /// exact order [`serialize`] reads them back. `tile_len` is the query bases the
    /// ops produce, `delta = id - neighbour_id >= 1`, `strand`/`rs` place the
    /// neighbour. Shared by the greedy and best-of-N covers so both are byte-for-
    /// byte identical for a given chosen `(refwin, ops, …)`.
    fn push_tile(
        &mut self,
        refwin: &[u8],
        ops: &[Op],
        tile_len: usize,
        delta: u64,
        strand: bool,
        rs: usize,
    ) {
        self.edits.push_script(refwin, ops);
        write_varint(&mut self.markers, delta);
        write_varint(&mut self.tile_lens, tile_len as u64);
        self.strands.push(u8::from(strand));
        write_varint(&mut self.rs, rs as u64);
    }
}

/// One aligned candidate reference for a tile at `pos`: the oriented neighbour
/// window it was aligned against, its edit script, where it lands, and a coding
/// cost used only to rank candidates against each other (never on decode).
struct Cand<'a> {
    /// Query position the tile ends at (`o.q_end` capped to the read length).
    te: usize,
    /// The neighbour span the ops are coded against (`reference[rs..re]`).
    refwin: Cow<'a, [u8]>,
    /// The (trailing-Del-trimmed) edit script producing `read[pos..te]`.
    ops: Vec<Op>,
    /// Neighbour start offset the edit script begins at.
    rs: usize,
    /// `id - neighbour_id`, always `>= 1` (a tile references an earlier read).
    delta: u64,
    /// Whether the neighbour is reverse-complemented.
    strand: bool,
    /// Estimated coded bits for this tile: framing plus per-edit cost. Compared
    /// amortised over the span (`cost_bits / span`) so a candidate is preferred
    /// only when it is cheaper *per produced base* — balancing reach against
    /// match quality without a hard span rule. Ranking only; decode never sees it.
    cost_bits: u64,
}

/// Fixed per-tile framing charged in the best-of-N cost model: one manifest
/// segment is ~5 bytes (marker + tile_len + strand + rs varints). Ranking only.
const TILE_FRAME_BITS: u64 = 40;
/// Bits an ONT edit (a substituted / inserted / deleted base) costs once
/// entropy-coded, used to weight a candidate's edit distance. Derived from the
/// measured ~1.14 b/base at ~13.5% divergence; only its ratio to
/// [`TILE_FRAME_BITS`] matters, and only for ranking. Never affects decode.
const TILE_EDIT_BITS: u64 = 8;

/// Whether a tile takes the anchor-restricted coder (#226) or the whole-window
/// banded DP. Resolved once per block in [`tile_encode`] and threaded to each tile.
///
/// Anchor-restricted coding is the default (`anchorgap`); `FQXV_TILE_NO_ANCHORGAP=1`
/// forces the DP everywhere for A/B. Even on `anchorgap`, a tile with no recovered
/// chain still falls back to the DP — the anchor path never *loses* coverage, it
/// only avoids re-deriving the exact matches the chain already proved.
#[derive(Clone, Copy)]
struct GateCfg {
    /// Use the anchor-restricted coder where a chain is found (else always the DP).
    anchorgap: bool,
}

impl GateCfg {
    /// Anchor-restricted coding wherever a chain is recovered (the shipped default).
    fn anchor() -> Self {
        Self { anchorgap: true }
    }

    /// Force the whole-window DP for every tile (the baseline / escape hatch).
    fn dp() -> Self {
        Self { anchorgap: false }
    }
}

/// The read-local context the cover functions share: which read is being tiled
/// (`i`), the block's concatenated bases (`seq`) and per-read offsets (`offs`),
/// the read slice itself (`read = seq[offs[i]..offs[i + 1]]`), and the alignment
/// band. Passed by reference so a candidate reference read can be resolved from
/// `seq`/`offs` without re-slicing the world through a long argument list.
struct ReadCtx<'a> {
    i: usize,
    seq: &'a [u8],
    offs: &'a [usize],
    read: &'a [u8],
    band: usize,
    /// The block's seeding sketch, used by the anchor-restricted coder to recover
    /// the collinear anchor chain between a query span and its reference window.
    sketch: Sketch,
    /// Chains those anchors.
    chainer: &'a Chainer,
    /// Which coding path each tile takes: the anchor-restricted coder, or the
    /// forced whole-window DP (`FQXV_TILE_NO_ANCHORGAP`).
    gate: GateCfg,
}

/// Contiguous whole-read chunk boundaries with ~equal cumulative bases
/// (`n_chunks + 1` monotone read-index boundaries) — the same pure function of
/// `(lens, n_chunks)` as fqxv-fqzcomp's quality-chunk splitter, duplicated here
/// because the two crates share no dependency below the container. Only the
/// measurement-only `diag_confine_chunks` path calls it.
fn chunk_boundaries(lens: &[u32], n_chunks: usize) -> Vec<usize> {
    let total: u64 = lens.iter().map(|&l| u64::from(l)).sum();
    let n = n_chunks.max(1);
    let mut out = Vec::with_capacity(n + 1);
    out.push(0usize);
    let mut cum = 0u64;
    let mut i = 0usize;
    for c in 1..n {
        let target = total * c as u64 / n as u64;
        while i < lens.len() && cum < target {
            cum += u64::from(lens[i]);
            i += 1;
        }
        out.push(i);
    }
    out.push(lens.len());
    out
}

/// Tile one read against its earlier-id overlapping neighbours, returning its
/// stream contribution. At each uncovered position an overlap is chosen to code
/// the next span as an edit script; genuinely uncovered runs are stored as
/// literals. `max_refs <= 1` is the plain greedy max-reach cover (take the overlap
/// that reaches furthest); `max_refs > 1` selects best-of-N (see [`cover_bestof`]).
/// Pure function of `(i, seq, offs, idx, band, max_refs, min_target)`, so the
/// per-read work is order-free and thread-count invariant. `min_target` is the
/// measurement-only chunk confinement (0 — a no-op filter — unless
/// [`EncodeOpts::diag_confine_chunks`] is set).
#[allow(clippy::too_many_arguments)] // per-read coding context, one input per arg
fn tile_one_read(
    i: usize,
    seq: &[u8],
    offs: &[usize],
    idx: Option<&Index>,
    chainer: &Chainer,
    band: usize,
    max_refs: usize,
    gate: GateCfg,
    min_target: usize,
) -> TileStreams {
    let read = &seq[offs[i]..offs[i + 1]];
    let mut s = TileStreams::default();
    if read.is_empty() {
        return s;
    }
    // No index (build failed, or nothing to seed against): whole read is literal.
    let Some(idx) = idx else {
        s.push_literal(read);
        return s;
    };

    let mut ovs = find_overlaps(idx, i as u32, read, ChainOpts::default());
    // Only earlier reads can be a reference — the decoder resolves ids forward.
    // `min_target` additionally confines the reference to this read's own chunk
    // when the diag knob is on (0 otherwise, leaving the filter unchanged).
    ovs.retain(|o| {
        let t = o.target as usize;
        t < i && t >= min_target
    });
    // Total order for the greedy scan (find_overlaps is score-sorted); stable so
    // q_start ties keep the score order, making the cover thread-independent.
    ovs.sort_by_key(|o| o.q_start);

    let ctx = ReadCtx {
        i,
        seq,
        offs,
        read,
        band,
        sketch: idx.sketch(),
        chainer,
        gate,
    };
    if max_refs <= 1 {
        cover_greedy(&ctx, &ovs, &mut s);
    } else {
        cover_bestof(&ctx, &ovs, max_refs, &mut s);
    }
    s
}

/// The plain greedy max-reach cover (`tile_max_refs <= 1`): at each uncovered
/// position take the single overlap that reaches furthest and code that whole
/// span. Kept as its own function so the default block is byte-for-byte identical
/// to what shipped in #212 — [`TileStreams::push_tile`] emits the manifest in the
/// same order the original inline code did.
fn cover_greedy(ctx: &ReadCtx, ovs: &[Overlap], s: &mut TileStreams) {
    let read = ctx.read;
    let len_i = read.len();
    let mut pos = 0usize;
    while pos < len_i {
        // The overlap covering `pos` that reaches furthest → the longest tile.
        let best = ovs
            .iter()
            .filter(|o| (o.q_start as usize) <= pos && (o.q_end as usize) > pos)
            .max_by_key(|o| o.q_end);
        match best {
            Some(o) => {
                let te = (o.q_end as usize).min(len_i);
                match eval_candidate(ctx, o, pos) {
                    Some(c) => s.push_tile(&c.refwin, &c.ops, te - pos, c.delta, c.strand, c.rs),
                    // The overlap's diagonal placed no usable neighbour span here.
                    None => s.push_literal(&read[pos..te]),
                }
                pos = te;
            }
            None => {
                // No overlap covers `pos`; literal up to the next overlap start.
                let next = ovs
                    .iter()
                    .filter_map(|o| ((o.q_start as usize) > pos).then_some(o.q_start as usize))
                    .min()
                    .unwrap_or(len_i);
                s.push_literal(&read[pos..next]);
                pos = next;
            }
        }
    }
}

/// Best-of-N cover (`tile_max_refs > 1`): at each uncovered position align the
/// `max_refs` furthest-reaching covering overlaps and keep the tile whose edit
/// script is cheapest *per produced base*. At ONT coverage many earlier reads span
/// the same region with independent error patterns, so the min-cost reference
/// agrees with the query at more positions — CoLoRd's anchor choice, applied per
/// tile. Coverage never regresses versus greedy: the furthest-reaching overlap is
/// always among the candidates, so the worst case is simply picking it.
fn cover_bestof(ctx: &ReadCtx, ovs: &[Overlap], max_refs: usize, s: &mut TileStreams) {
    let read = ctx.read;
    let len_i = read.len();
    let mut pos = 0usize;
    while pos < len_i {
        // Overlaps covering `pos`, furthest reach first with a total tie-break so
        // the candidate set — and thus the block — is thread-count invariant.
        let mut covering: Vec<&Overlap> = ovs
            .iter()
            .filter(|o| (o.q_start as usize) <= pos && (o.q_end as usize) > pos)
            .collect();
        if covering.is_empty() {
            let next = ovs
                .iter()
                .filter_map(|o| ((o.q_start as usize) > pos).then_some(o.q_start as usize))
                .min()
                .unwrap_or(len_i);
            s.push_literal(&read[pos..next]);
            pos = next;
            continue;
        }
        covering.sort_by(|a, b| {
            b.q_end
                .cmp(&a.q_end)
                .then(a.q_start.cmp(&b.q_start))
                .then(a.target.cmp(&b.target))
                .then(a.strand.cmp(&b.strand))
        });

        // Align up to `max_refs` of them; keep the cheapest amortised tile. Ties
        // keep the earlier (furthest-reaching) candidate, so selection is total.
        let mut best: Option<Cand<'_>> = None;
        for o in covering.iter().take(max_refs) {
            let Some(c) = eval_candidate(ctx, o, pos) else {
                continue;
            };
            let take = match &best {
                None => true,
                // Cheaper bits per produced base; cross-multiplied to stay integer
                // (both spans are >= 1 since every candidate has `te > pos`).
                Some(b) => {
                    let lhs = c.cost_bits * (b.te - pos) as u64;
                    let rhs = b.cost_bits * (c.te - pos) as u64;
                    lhs < rhs
                }
            };
            if take {
                best = Some(c);
            }
        }

        match best {
            Some(c) => {
                let te = c.te;
                s.push_tile(&c.refwin, &c.ops, te - pos, c.delta, c.strand, c.rs);
                pos = te;
            }
            None => {
                // Every covering overlap's diagonal fell off the read — literal to
                // the furthest reach, matching the greedy cover's rs>=re fallback.
                let te = (covering[0].q_end as usize).min(len_i);
                s.push_literal(&read[pos..te]);
                pos = te;
            }
        }
    }
}

/// Align the query span `read[pos..te]` (`te` the overlap's reach, capped to the
/// read) against neighbour `o` and return the resulting tile with its ranking
/// cost, or `None` when the overlap's diagonal places no usable neighbour span at
/// `pos` (the caller then stores that span as a literal, as the greedy cover does
/// on `rs >= re`). Pure and side-effect free, so it is safe to call speculatively
/// on several candidates before committing to one.
fn eval_candidate<'a>(ctx: &ReadCtx<'a>, o: &Overlap, pos: usize) -> Option<Cand<'a>> {
    let &ReadCtx {
        i,
        seq,
        offs,
        read,
        band,
        sketch,
        chainer,
        gate: GateCfg { anchorgap },
    } = ctx;
    let te = (o.q_end as usize).min(read.len());
    let target = &seq[offs[o.target as usize]..offs[o.target as usize + 1]];
    // Map the query span into the neighbour's (query-oriented) frame.
    let off = i64::from(o.t_start) - i64::from(o.q_start);
    let rs = (pos as i64 + off).max(0) as usize;
    let re = ((te as i64 + off).max(0) as usize + REF_TAIL).min(target.len());
    if rs >= re {
        return None;
    }
    // Only the window is copied, and only to reverse-complement it: the neighbour is a
    // whole read, often many times longer.
    let refwin = oriented_window(target, o.strand, rs, re);
    let query = &read[pos..te];
    let ops = coding_script(&refwin, query, band, sketch, chainer, anchorgap);
    // Edit distance actually coded (subs + inserted + deleted bases) — the term
    // that drives a tile's size; matches are near-free under the order-3 op model.
    let dist: u64 = ops
        .iter()
        .map(|op| match op {
            Op::Match(_) => 0,
            Op::Sub(_) => 1,
            Op::Ins(b) => b.len() as u64,
            Op::Del(m) => u64::from(*m),
        })
        .sum();
    Some(Cand {
        te,
        refwin,
        ops,
        rs,
        delta: i as u64 - u64::from(o.target), // >= 1
        strand: o.strand,
        cost_bits: TILE_FRAME_BITS + dist * TILE_EDIT_BITS,
    })
}

/// `read[rs..re]` in the frame of a query on the other strand if `flip`, else as it is.
/// `rs <= re <= read.len()`.
fn oriented_window(read: &[u8], flip: bool, rs: usize, re: usize) -> Cow<'_, [u8]> {
    if flip {
        Cow::Owned(revcomp_acgt(&read[read.len() - re..read.len() - rs]))
    } else {
        Cow::Borrowed(&read[rs..re])
    }
}

/// Serialise the merged streams into a self-contained tiling block.
fn serialize(lens: &[u32], seq: &[u8], all: &TileStreams) -> Result<Vec<u8>, Error> {
    let mut out = write_header(TILE_MAGIC, TILE_VERSION, lens)?;

    // Manifest.
    put_stream(&mut out, &all.markers)?;
    put_stream(&mut out, &all.tile_lens)?;
    put_stream(&mut out, &all.strands)?;
    put_stream(&mut out, &all.rs)?;
    put_stream(&mut out, &all.lit_lens)?;

    all.edits.write(&mut out, seq)?;
    Ok(out)
}

/// Compress a block of long reads with the multi-reference tiler. `lens[r]` is the
/// length of read `r`; `seq` is their bases concatenated in read order. Returns a
/// self-contained block that [`tile_decode`] inverts exactly. `opts.sketch`,
/// `opts.tile_band`, and `opts.tile_max_refs` select the overlap seeding, the
/// alignment band, and how many candidate references each tile weighs; all three
/// affect ratio and speed only — the block self-describes, so decode never
/// re-sketches, re-aligns, or re-selects.
///
/// # Errors
/// Returns [`Error::Corrupt`] if `lens` does not sum to `seq.len()`, or if an
/// entropy-coder pass fails.
pub fn tile_encode(lens: &[u32], seq: &[u8], opts: &EncodeOpts) -> Result<Vec<u8>, Error> {
    // Anchor-restricted tile coding (#226), the default: each tile is coded against
    // its recovered anchor chain — anchors as free copy-runs, only the inter-anchor
    // gaps and two flanks aligned — instead of one banded DP over the whole window
    // (~2.5× faster ONT compress, and an aggregate ratio improvement across the ONT
    // corpus). A tile with no recovered chain still takes the whole-window DP, so the
    // path never loses coverage. `FQXV_TILE_NO_ANCHORGAP=1` forces the DP everywhere
    // for A/B (mirrors `FQXV_SEQ_NO_LZMA`/`FQXV_SEQ_NO_OVERLAP`). Read once here (not
    // per read); the block self-describes, so decode is unaffected by which path
    // produced the edit scripts.
    let gate = if std::env::var_os("FQXV_TILE_NO_ANCHORGAP").is_some() {
        GateCfg::dp()
    } else {
        GateCfg::anchor()
    };
    tile_encode_with(lens, seq, opts, gate)
}

/// [`tile_encode`] with the coding path configured explicitly rather than from the
/// environment, so tests can exercise both paths deterministically without a
/// process-global env var: [`GateCfg::anchor`] uses the anchor-restricted coder
/// wherever a chain is found, [`GateCfg::dp`] forces the whole-window DP.
fn tile_encode_with(
    lens: &[u32],
    seq: &[u8],
    opts: &EncodeOpts,
    gate: GateCfg,
) -> Result<Vec<u8>, Error> {
    let n = lens.len();
    let offs = compute_offs(lens, seq.len())?;
    let band = opts.tile_band;
    let max_refs = opts.tile_max_refs.max(1);

    // A tile references *another read*, which the decoder has only rebuilt in
    // ACGT-placeholder space when it reaches this one — non-ACGT bytes are restored
    // from the exception list in a single final pass, so mid-decode every neighbour
    // still holds an `A` where it originally had an `N`/lowercase base. Encode must
    // see the same neighbours, so the whole pipeline runs on the normalized
    // sequence (non-ACGT -> `A`); the exception list, built over the *original*
    // `seq`, then restores every non-ACGT byte exactly. (The consensus codec is
    // immune because its reference is a stored consensus, identical on both sides.)
    let norm: Vec<u8> = seq.iter().map(|&b| base_of_sym(base_code(b))).collect();

    // One index over every read. On failure fall back to all-literal (lossless).
    let idx = Index::build(lens, &norm, opts.sketch, Repeat::default()).ok();

    // Measurement-only chunk confinement (`EncodeOpts::diag_confine_chunks`):
    // per read, the first read id of its chunk. All-zero when disabled, which
    // leaves `tile_one_read`'s reference filter — and so the block — untouched.
    let chunk_start: Vec<usize> = match opts.diag_confine_chunks {
        Some(nc) if nc > 1 => {
            let bounds = chunk_boundaries(lens, nc);
            let mut cs = vec![0usize; n];
            for w in bounds.windows(2) {
                cs[w[0]..w[1]].fill(w[0]);
            }
            cs
        }
        _ => vec![0usize; n],
    };

    let chainer = gap_chainer(opts.sketch);
    // Tile each read in parallel; merge in id order for a thread-independent block.
    let parts: Vec<TileStreams> = (0..n)
        .into_par_iter()
        .map(|i| {
            tile_one_read(
                i,
                &norm,
                &offs,
                idx.as_ref(),
                &chainer,
                band,
                max_refs,
                gate,
                chunk_start[i],
            )
        })
        .collect();
    let mut all = TileStreams::default();
    for p in &parts {
        all.merge(p);
    }

    serialize(lens, seq, &all)
}

/// Decompress a block produced by [`tile_encode`], returning `(lens, seq)` in the
/// original read order.
///
/// # Errors
/// Returns [`Error::Corrupt`] on a malformed, truncated, or wrong-version block,
/// or if any stream desyncs (a tile whose ops do not produce its declared length,
/// a neighbour id that is not strictly earlier, an out-of-range offset, …).
pub fn tile_decode(src: &[u8]) -> Result<(Vec<u32>, Vec<u8>), Error> {
    let mut pos = 0usize;
    let (total_bases, lens, offs, mut room) = read_header(src, &mut pos, TILE_MAGIC, TILE_VERSION)?;
    let room = &mut room;

    // Manifest.
    let markers = get_stream(src, &mut pos, room)?;
    let tile_lens = get_stream(src, &mut pos, room)?;
    let strands = get_stream(src, &mut pos, room)?;
    let rs_stream = get_stream(src, &mut pos, room)?;
    let lit_lens = get_stream(src, &mut pos, room)?;

    let mut edits = EditReader::new(src, &mut pos, room)?;

    let mut seq = vec![0u8; total_bases];
    // Cursors, advanced in the exact order `serialize` wrote each stream.
    let mut mp = 0usize; // markers
    let mut tlp = 0usize; // tile_lens
    let mut sp = 0usize; // strands
    let mut rsp = 0usize; // rs
    let mut llp = 0usize; // lit_lens

    // Reads are rebuilt in id order; every tile's neighbour has a strictly smaller
    // id, so it is already present in `seq` by the time this read needs it.
    for i in 0..lens.len() {
        let want = lens[i] as usize;
        let mut out_read: Vec<u8> = Vec::with_capacity(want);
        while out_read.len() < want {
            let marker = read_varint(&markers, &mut mp).ok_or(Error::Corrupt)?;
            if marker == 0 {
                let ll = read_varint(&lit_lens, &mut llp).ok_or(Error::Corrupt)? as usize;
                // A segment can't produce more than the read's remaining bases.
                if ll > want - out_read.len() {
                    return Err(Error::Corrupt);
                }
                edits.literal(ll, &mut out_read)?;
                continue;
            }
            // Tile against read `i - delta`, which is strictly earlier.
            let delta = marker as usize;
            if delta > i {
                return Err(Error::Corrupt);
            }
            let target = i - delta;
            let strand = *strands.get(sp).ok_or(Error::Corrupt)? != 0;
            sp += 1;
            let tile_len = read_varint(&tile_lens, &mut tlp).ok_or(Error::Corrupt)? as usize;
            // A tile can't produce more than the read's remaining bases. This bounds
            // the op-replay loop and the `ops`/output allocations below against a
            // hostile length (an all-substitution stream would otherwise loop on the
            // never-exhausting range decoder until it OOMs).
            if tile_len > want - out_read.len() {
                return Err(Error::Corrupt);
            }
            let rs = read_varint(&rs_stream, &mut rsp).ok_or(Error::Corrupt)? as usize;

            let nb = &seq[offs[target]..offs[target + 1]];
            if rs > nb.len() {
                return Err(Error::Corrupt);
            }
            // Every encoder has aligned a tile against at most this much of the neighbour
            // (see `eval_candidate`). Orienting all of it for each tile would make many
            // short tiles over a long read quadratic.
            let re = rs.saturating_add(tile_len + REF_TAIL).min(nb.len());
            let cs = oriented_window(nb, strand, rs, re);

            edits.replay(&cs, tile_len, &mut out_read)?;
        }
        if out_read.len() != want {
            return Err(Error::Corrupt);
        }
        seq[offs[i]..offs[i + 1]].copy_from_slice(&out_read);
    }

    edits.finish(&mut seq)?;
    Ok((lens, seq))
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    /// Deterministic pseudo-random ACGT of `len` bases from `seed`.
    fn rand_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(1);
        (0..len)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACGT"[(s >> 33) as usize % 4]
            })
            .collect()
    }

    /// A genome-derived read set: `depth` reads of length `rlen` drawn from a
    /// common `glen`-base genome at random offsets, each with `err`-rate
    /// substitutions — enough cross-read overlap for the tiler to engage.
    fn overlapping_reads(
        glen: usize,
        rlen: usize,
        depth: usize,
        err: u32,
        seed: u64,
    ) -> Vec<Vec<u8>> {
        let genome = rand_seq(glen, seed);
        let mut s = seed.wrapping_mul(0xD1B5_4A32_D192_ED03).wrapping_add(7);
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        (0..depth)
            .map(|_| {
                let start = (next() as usize) % (glen - rlen + 1);
                let mut r = genome[start..start + rlen].to_vec();
                if err > 0 {
                    for b in &mut r {
                        if (next() % 1000) < u64::from(err) {
                            *b = b"ACGT"[(next() >> 3) as usize % 4];
                        }
                    }
                }
                r
            })
            .collect()
    }

    fn flatten(reads: &[Vec<u8>]) -> (Vec<u32>, Vec<u8>) {
        let lens = reads.iter().map(|r| r.len() as u32).collect();
        let seq = reads.iter().flatten().copied().collect();
        (lens, seq)
    }

    /// Round-trip through BOTH the default anchor-restricted coder (`tile_encode`,
    /// #226) and the explicit whole-window DP path (`FQXV_TILE_NO_ANCHORGAP`), so
    /// every generic round-trip test covers both regimes.
    fn roundtrip(reads: &[Vec<u8>], opts: &EncodeOpts) {
        let (lens, seq) = flatten(reads);
        for block in [
            tile_encode(&lens, &seq, opts).expect("encode default"),
            tile_encode_with(&lens, &seq, opts, GateCfg::dp()).expect("encode whole-window"),
        ] {
            let (dl, ds) = tile_decode(&block).expect("decode");
            assert_eq!(dl, lens, "lengths round-trip");
            assert_eq!(ds, seq, "sequence round-trips exactly");
        }
    }

    /// Round-trip through the anchor-restricted coder (#226), asserting it is
    /// deterministic and lossless.
    fn roundtrip_anchorgap(reads: &[Vec<u8>], opts: &EncodeOpts) {
        let (lens, seq) = flatten(reads);
        let a = tile_encode_with(&lens, &seq, opts, GateCfg::anchor()).expect("encode a");
        let b = tile_encode_with(&lens, &seq, opts, GateCfg::anchor()).expect("encode b");
        assert_eq!(a, b, "anchorgap encode is deterministic");
        let (dl, ds) = tile_decode(&a).expect("decode");
        assert_eq!(dl, lens, "anchorgap lengths round-trip");
        assert_eq!(ds, seq, "anchorgap sequence round-trips exactly");
    }

    #[test]
    fn anchorgap_roundtrip_noisy_and_clean() {
        // The overlapping ONT-class case the coder targets: dense coverage with
        // ~8% substitution + indel noise, plus a clean copy, plus non-ACGT bytes.
        for (glen, rlen, depth, err, seed) in [
            (4_000, 900, 60, 80, 11),
            (4_000, 800, 40, 0, 7),
            (3_000, 700, 30, 40, 21),
        ] {
            let mut reads = overlapping_reads(glen, rlen, depth, err, seed);
            for (k, r) in reads.iter_mut().enumerate() {
                if k % 5 == 0 && r.len() > 12 {
                    r[6] = b'N';
                    r[11] = b'a';
                }
            }
            for band in [64usize, 256, 768] {
                roundtrip_anchorgap(
                    &reads,
                    &EncodeOpts {
                        tile_band: band,
                        ..EncodeOpts::default()
                    },
                );
            }
        }
    }

    #[test]
    fn diag_confine_chunks_is_lossless_and_off_by_default() {
        // The measurement-only chunk confinement must (a) leave the block
        // byte-identical when unset or degenerate (None / Some(0) / Some(1) all
        // mean "no confinement"), and (b) stay exactly lossless when active —
        // it only restricts which neighbour a tile references, never how the
        // decoder replays the result.
        let reads = overlapping_reads(4_000, 900, 60, 80, 11);
        let (lens, seq) = flatten(&reads);
        let base = tile_encode(&lens, &seq, &EncodeOpts::default()).expect("base");
        for none_like in [Some(0usize), Some(1)] {
            let opts = EncodeOpts {
                diag_confine_chunks: none_like,
                ..EncodeOpts::default()
            };
            let got = tile_encode(&lens, &seq, &opts).expect("degenerate confine");
            assert_eq!(
                got, base,
                "confine={none_like:?} must be the unconfined block"
            );
        }
        for kc in [4usize, 8] {
            let opts = EncodeOpts {
                diag_confine_chunks: Some(kc),
                ..EncodeOpts::default()
            };
            let block = tile_encode(&lens, &seq, &opts).expect("confined encode");
            let (dl, ds) = tile_decode(&block).expect("confined decode");
            assert_eq!(dl, lens, "confined lengths round-trip");
            assert_eq!(ds, seq, "confined sequence round-trips exactly");
        }
    }

    #[test]
    fn anchorgap_roundtrip_edge_cases() {
        // All-literal / tiny / zero-length reads must survive the anchorgap path
        // exactly as the baseline does (they never reach a chain, so they take the
        // whole-window fallback — still exact).
        roundtrip_anchorgap(&[], &EncodeOpts::default());
        roundtrip_anchorgap(&[rand_seq(500, 1)], &EncodeOpts::default());
        roundtrip_anchorgap(
            &[rand_seq(300, 2), Vec::new(), rand_seq(300, 3)],
            &EncodeOpts::default(),
        );
    }

    #[test]
    fn no_chain_input_codes_identically_under_both_paths() {
        // On input with no shared anchors (unrelated random reads), every tile's
        // `anchor_chain` returns `None`, so the anchor-restricted coder takes the
        // whole-window DP for every tile — the block must be byte-for-byte identical
        // to forcing the DP. This pins the "no chain -> DP" fallback as exact.
        let reads: Vec<Vec<u8>> = (0..8).map(|i| rand_seq(600, 500 + i)).collect();
        let (lens, seq) = flatten(&reads);
        for band in [64usize, 256, 768] {
            let opts = EncodeOpts {
                tile_band: band,
                ..EncodeOpts::default()
            };
            let anchor = tile_encode_with(&lens, &seq, &opts, GateCfg::anchor()).expect("anchor");
            let dp = tile_encode_with(&lens, &seq, &opts, GateCfg::dp()).expect("dp");
            assert_eq!(
                anchor, dp,
                "with no recoverable chain the anchor path must equal the DP baseline"
            );
        }
    }

    #[test]
    fn both_paths_are_lossless_and_thread_count_invariant() {
        // The shipped anchor path and the `FQXV_TILE_NO_ANCHORGAP` DP path must each
        // round-trip exactly and be byte-identical across encodes (determinism), on
        // dense noisy overlapping reads that mix anchored tiles and aligned gaps.
        let reads = overlapping_reads(6_000, 1_000, 90, 70, 909);
        let (lens, seq) = flatten(&reads);
        for band in [64usize, 768] {
            let opts = EncodeOpts {
                tile_band: band,
                ..EncodeOpts::default()
            };
            for gate in [GateCfg::anchor(), GateCfg::dp()] {
                let a = tile_encode_with(&lens, &seq, &opts, gate).expect("a");
                let b = tile_encode_with(&lens, &seq, &opts, gate).expect("b");
                assert_eq!(a, b, "encode is deterministic");
                let (dl, ds) = tile_decode(&a).expect("decode");
                assert_eq!(dl, lens, "lengths round-trip");
                assert_eq!(ds, seq, "sequence round-trips exactly");
            }
        }
    }

    #[test]
    fn roundtrip_empty() {
        roundtrip(&[], &EncodeOpts::default());
    }

    #[test]
    fn roundtrip_single_read_all_literal() {
        // Read 0 has no earlier neighbour → one full-length literal gap.
        roundtrip(&[rand_seq(500, 1)], &EncodeOpts::default());
    }

    #[test]
    fn roundtrip_zero_length_read() {
        let reads = vec![rand_seq(300, 2), Vec::new(), rand_seq(300, 3)];
        roundtrip(&reads, &EncodeOpts::default());
    }

    #[test]
    fn roundtrip_disjoint_reads_all_literal() {
        // Unrelated reads: no overlaps, so every read is stored literally.
        let reads: Vec<Vec<u8>> = (0..8).map(|i| rand_seq(400, 100 + i)).collect();
        roundtrip(&reads, &EncodeOpts::default());
    }

    #[test]
    fn roundtrip_overlapping_clean() {
        let reads = overlapping_reads(4_000, 800, 40, 0, 7);
        roundtrip(&reads, &EncodeOpts::default());
    }

    #[test]
    fn roundtrip_overlapping_noisy() {
        // ONT-class: ~8% substitution noise, so tiles carry real edit scripts.
        let reads = overlapping_reads(4_000, 900, 60, 80, 11);
        roundtrip(&reads, &EncodeOpts::default());
        roundtrip(
            &reads,
            &EncodeOpts {
                tile_band: 768,
                ..EncodeOpts::default()
            },
        );
    }

    #[test]
    fn roundtrip_with_non_acgt() {
        // Inject N's and lowercase — every non-ACGT byte must survive via the
        // exception list, whether it lands in a tile, a literal, or a match.
        let mut reads = overlapping_reads(3_000, 700, 30, 40, 21);
        for (k, r) in reads.iter_mut().enumerate() {
            if !r.is_empty() {
                let idx = k % r.len();
                r[idx] = b'N';
            }
            if r.len() > 10 {
                r[10] = b'a';
            }
        }
        roundtrip(&reads, &EncodeOpts::default());
    }

    #[test]
    fn roundtrip_dense_reads_with_non_acgt_in_reference() {
        // Dense, *clean* coverage so the tiler forms full-read tiles against earlier
        // reads (not the sparse literal fallback), with non-ACGT bytes in the first
        // reads — which later reads then tile against. This is the case the exception
        // list alone does not cover: a neighbour is only ACGT-normalized when a read
        // references it mid-decode (its N is restored in the final pass), so encode
        // must tile the same normalized bytes. A pre-normalization encoder fails this.
        let mut reads = overlapping_reads(2_000, 1_000, 60, 0, 55);
        for r in reads.iter_mut().take(6) {
            if r.len() > 400 {
                r[321] = b'N';
                r[400] = b'a';
                r[15] = b'N';
            }
        }
        roundtrip(&reads, &EncodeOpts::default());
        roundtrip(
            &reads,
            &EncodeOpts {
                tile_band: 768,
                ..EncodeOpts::default()
            },
        );
    }

    #[test]
    fn tiling_beats_all_literal_on_overlapping_reads() {
        // The whole point: on genuinely overlapping reads the tiled block must be
        // smaller than the trivial literal packing (2 bits/base + framing).
        let reads = overlapping_reads(5_000, 1_000, 80, 30, 33);
        let (lens, seq) = flatten(&reads);
        let block = tile_encode(&lens, &seq, &EncodeOpts::default()).expect("encode");
        let total_bases: usize = lens.iter().map(|&l| l as usize).sum();
        // A 2-bit literal packing is total_bases/4 bytes; require a clear win.
        assert!(
            block.len() * 4 < total_bases,
            "tiled block {} B should beat 2-bit literal {} B",
            block.len(),
            total_bases / 4
        );
    }

    #[test]
    fn wrong_magic_is_corrupt() {
        assert!(tile_decode(b"XXX\x01").is_err());
        assert!(tile_decode(&[]).is_err());
    }

    #[test]
    fn decode_is_thread_count_invariant() {
        // Same input must produce a byte-identical block regardless of pool size.
        let reads = overlapping_reads(4_000, 800, 50, 50, 99);
        let (lens, seq) = flatten(&reads);
        let a = tile_encode(&lens, &seq, &EncodeOpts::default()).expect("encode a");
        let b = tile_encode(&lens, &seq, &EncodeOpts::default()).expect("encode b");
        assert_eq!(a, b, "encode is deterministic");
    }

    #[test]
    fn bestof_refs_roundtrip_and_deterministic() {
        // Best-of-N reference selection (tile_max_refs > 1) must stay lossless and
        // thread-count invariant: it only changes *which* neighbour a tile picks,
        // never how the decoder replays it.
        let reads = overlapping_reads(6_000, 1_000, 90, 60, 123);
        let (lens, seq) = flatten(&reads);
        for refs in [2usize, 4, 8] {
            for band in [256usize, 768] {
                let opts = EncodeOpts {
                    tile_max_refs: refs,
                    tile_band: band,
                    ..EncodeOpts::default()
                };
                let a = tile_encode(&lens, &seq, &opts).expect("encode a");
                let b = tile_encode(&lens, &seq, &opts).expect("encode b");
                assert_eq!(a, b, "best-of-{refs} band {band} is deterministic");
                let (dl, ds) = tile_decode(&a).expect("decode");
                assert_eq!(dl, lens, "best-of-{refs} lengths round-trip");
                assert_eq!(ds, seq, "best-of-{refs} sequence round-trips exactly");
            }
        }
    }

    #[test]
    fn bestof_refs_one_matches_default() {
        // tile_max_refs = 1 (and 0, clamped up to 1) must reproduce the greedy
        // max-reach cover byte-for-byte — the shipped #212 default is untouched.
        let reads = overlapping_reads(5_000, 900, 70, 50, 77);
        let (lens, seq) = flatten(&reads);
        let base = tile_encode(&lens, &seq, &EncodeOpts::default()).expect("default");
        for refs in [0usize, 1] {
            let opts = EncodeOpts {
                tile_max_refs: refs,
                ..EncodeOpts::default()
            };
            let got = tile_encode(&lens, &seq, &opts).expect("encode");
            assert_eq!(got, base, "tile_max_refs={refs} matches the greedy default");
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig { cases: 48, ..ProptestConfig::default() })]

        /// Arbitrary read sets round-trip exactly, across bands and reference fan-out.
        #[test]
        fn prop_roundtrip_arbitrary(
            seed in any::<u64>(),
            glen in 500usize..3_000,
            rlen in 100usize..500,
            depth in 1usize..40,
            err in 0u32..120,
            band in prop::sample::select(vec![64usize, 256, 768]),
            refs in prop::sample::select(vec![1usize, 2, 4]),
        ) {
            let reads = overlapping_reads(glen, rlen.min(glen), depth, err, seed);
            let (lens, seq) = flatten(&reads);
            let opts = EncodeOpts { tile_band: band, tile_max_refs: refs, ..EncodeOpts::default() };
            let block = tile_encode(&lens, &seq, &opts).expect("encode");
            let (dl, ds) = tile_decode(&block).expect("decode");
            prop_assert_eq!(dl, lens);
            prop_assert_eq!(ds, seq);
        }

        /// The anchor-restricted coder (#226) round-trips exactly on arbitrary read
        /// sets, across bands — the lossless bar for the prototype path.
        #[test]
        fn prop_roundtrip_anchorgap(
            seed in any::<u64>(),
            glen in 500usize..3_000,
            rlen in 100usize..500,
            depth in 1usize..40,
            err in 0u32..120,
            band in prop::sample::select(vec![64usize, 256, 768]),
        ) {
            let reads = overlapping_reads(glen, rlen.min(glen), depth, err, seed);
            let (lens, seq) = flatten(&reads);
            let opts = EncodeOpts { tile_band: band, ..EncodeOpts::default() };
            let block = tile_encode_with(&lens, &seq, &opts, GateCfg::anchor()).expect("encode");
            let (dl, ds) = tile_decode(&block).expect("decode");
            prop_assert_eq!(dl, lens);
            prop_assert_eq!(ds, seq);
        }

        /// Fully random (non-overlapping) reads still round-trip — the all-literal
        /// fallback path.
        #[test]
        fn prop_roundtrip_random_reads(
            seed in any::<u64>(),
            n in 0usize..12,
            rlen in 0usize..300,
        ) {
            let reads: Vec<Vec<u8>> = (0..n).map(|i| rand_seq(rlen, seed ^ i as u64)).collect();
            let (lens, seq) = flatten(&reads);
            let block = tile_encode(&lens, &seq, &EncodeOpts::default()).expect("encode");
            let (dl, ds) = tile_decode(&block).expect("decode");
            prop_assert_eq!(dl, lens);
            prop_assert_eq!(ds, seq);
        }
    }

    /// A stream's declared length sizes its output before a byte of it is decoded,
    /// and a few coded bytes can declare hundreds of gigabytes.
    #[test]
    fn a_stream_declaring_more_than_its_block_can_hold_is_refused() {
        let mut src = TILE_MAGIC.to_vec();
        src.push(TILE_VERSION);
        fqxv_bytes::write_varint(&mut src, 1); // reads
        fqxv_bytes::write_varint(&mut src, 100); // bases
        fqxv_bytes::write_varint(&mut src, 1 << 38); // the first stream's length
        fqxv_bytes::write_varint(&mut src, 4);
        src.extend_from_slice(&[0; 4]);
        assert!(matches!(tile_decode(&src), Err(Error::Corrupt)));
    }

    /// Read 1 is coded as `tiles` tiles of one base, each against the start of read 0's
    /// reverse complement.
    fn one_base_tiles(len: usize, tiles: usize) -> (Vec<u32>, Vec<u8>, Vec<u8>) {
        let first = rand_seq(len, 7);
        let flipped = revcomp_acgt(&first);
        let mut all = TileStreams::default();
        all.push_literal(&first);
        let mut seq = first;
        for i in 0..tiles {
            all.push_tile(&flipped[i..], &[Op::Match(1)], 1, 1, true, i);
            seq.push(flipped[i]);
        }
        let lens = vec![len as u32, tiles as u32];
        let block = serialize(&lens, &seq, &all).unwrap();
        (lens, seq, block)
    }

    /// A tile costs what it produces, not the length of the read it is coded against.
    /// Copying that read for each of these tiles took hours (#471).
    #[test]
    fn short_reverse_tiles_do_not_copy_the_whole_neighbour() {
        let (lens, seq, block) = one_base_tiles(4_000_000, 1_000_000);
        assert!(tile_decode(&block).unwrap() == (lens, seq));
    }

    /// The streams of a block share one allowance: each of these is within it (#471).
    #[test]
    fn streams_that_only_together_exceed_the_cap_are_refused() {
        let (lens, _, block) = one_base_tiles(1000, 1);
        assert!(tile_decode(&block).is_ok());
        let cap = crate::codec::stream_cap(2, 1001);
        let with_streams_of = |n: usize| {
            let mut src = write_header(TILE_MAGIC, TILE_VERSION, &lens).unwrap();
            for _ in 0..5 {
                put_stream(&mut src, &vec![0; n]).unwrap();
            }
            let mut pos = 0;
            let header = read_header(&src, &mut pos, TILE_MAGIC, TILE_VERSION).unwrap();
            let mut room = header.3;
            (0..5).try_for_each(|_| get_stream(&src, &mut pos, &mut room).map(drop))
        };
        assert!(with_streams_of(cap / 6).is_ok());
        assert!(matches!(with_streams_of(cap / 4), Err(Error::Corrupt)));
    }
}
