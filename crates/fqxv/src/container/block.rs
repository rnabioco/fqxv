//! Per-block coding: `RawBlock`, block compress/decode, and stream framing.

use super::*;
use std::collections::VecDeque;
use std::sync::atomic::AtomicUsize;
use std::sync::{Condvar, Mutex, mpsc};
use tracing::{debug, trace, warn};

/// One block of parsed FASTQ records. Header text is packed into a single arena
/// (`header_buf` + cumulative `header_ends`) rather than a `Vec` per record — the
/// parse loop is single-threaded and feeds the parallel compressors, so avoiding
/// a per-read allocation keeps that feed from starving the pool.
#[derive(Default)]
pub(crate) struct RawBlock {
    pub(crate) header_buf: Vec<u8>,
    pub(crate) header_ends: Vec<u32>,
    pub(crate) lens: Vec<u32>,
    pub(crate) seq: Vec<u8>,
    pub(crate) qual: Vec<u8>,
}

impl RawBlock {
    /// Append a record whose header text is already in its final (normalized)
    /// form — see [`normalize_header`]. Used by the parallel parser, which builds
    /// the name/description join itself and hands over the finished header bytes.
    pub(crate) fn push_raw(&mut self, header: &[u8], seq: &[u8], qual: &[u8]) {
        self.header_buf.extend_from_slice(header);
        self.header_ends.push(self.header_buf.len() as u32);
        self.lens.push(seq.len() as u32);
        self.seq.extend_from_slice(seq);
        self.qual.extend_from_slice(qual);
    }

    /// Append another block's records.
    pub(crate) fn append(&mut self, other: RawBlock) {
        let at = self.header_buf.len() as u32;
        let ends = other.header_ends.iter().map(|&e| at.wrapping_add(e));
        self.header_ends.extend(ends);
        self.header_buf.extend_from_slice(&other.header_buf);
        self.lens.extend_from_slice(&other.lens);
        self.seq.extend_from_slice(&other.seq);
        self.qual.extend_from_slice(&other.qual);
    }

    /// Number of records in the block.
    pub(crate) fn n_reads(&self) -> usize {
        self.header_ends.len()
    }

    /// The `i`th record's header bytes.
    pub(crate) fn header(&self, i: usize) -> &[u8] {
        let start = if i == 0 {
            0
        } else {
            self.header_ends[i - 1] as usize
        };
        &self.header_buf[start..self.header_ends[i] as usize]
    }

    /// Borrowed slices for every header, in record order.
    pub(crate) fn header_refs(&self) -> Vec<&[u8]> {
        let mut refs = Vec::with_capacity(self.header_ends.len());
        let mut start = 0usize;
        for &end in &self.header_ends {
            refs.push(&self.header_buf[start..end as usize]);
            start = end as usize;
        }
        refs
    }
}

/// Assemble one output block from the globally-ordered record range `[gs, ge)`,
/// copying each record's header (from its chunk's arena) and sequence/quality
/// (from `buf`) into a fresh [`RawBlock`]. `gstart[c]` is the global index of
/// chunk `c`'s first record.
pub(crate) fn build_block(
    buf: &[u8],
    chunks: &[ChunkParse],
    gstart: &[usize],
    gs: usize,
    ge: usize,
) -> RawBlock {
    let mut blk = RawBlock::default();
    let mut gi = gs;
    // Chunk holding the first record: the last c with gstart[c] <= gi.
    let mut c = gstart.partition_point(|&x| x <= gi) - 1;
    while gi < ge {
        let chunk = &chunks[c];
        let base = gstart[c];
        let local_start = gi - base;
        let take = (ge.min(gstart[c + 1]) - gi) + local_start;
        for local in local_start..take {
            let rec = chunk.recs[local];
            let hdr_start = if local == 0 {
                0
            } else {
                chunk.recs[local - 1].hdr_end as usize
            };
            let header = &chunk.hdr[hdr_start..rec.hdr_end as usize];
            let seq = &buf[rec.seq_off..rec.seq_off + rec.seq_len as usize];
            let qual = &buf[rec.qual_off..rec.qual_off + rec.qual_len as usize];
            blk.push_raw(header, seq, qual);
        }
        gi = ge.min(gstart[c + 1]);
        c += 1;
    }
    blk
}

/// Where [`write_plain_layout`] materializes its blocks from: parsed FASTQ text,
/// reads already buffered as a [`RawBlock`] (the reorder path), which avoids
/// re-serializing the whole input to text just to parse it again, or a spooled input,
/// which stays where it is rather than being read back whole.
pub(crate) enum BlockSource<'a> {
    /// A FASTQ text buffer plus its parse (see [`parse_chunks`]).
    Parsed {
        buf: &'a [u8],
        chunks: &'a [ChunkParse],
        gstart: &'a [usize],
    },
    /// Buffered reads with `offs[i]..offs[i + 1]` the `i`th read's span in
    /// `seq`/`qual` (`offs.len() == n_reads + 1`).
    Buffered {
        all: &'a RawBlock,
        offs: &'a [usize],
    },
    /// Records waiting in a spool.
    Spooled(&'a SpooledInput),
}

impl BlockSource<'_> {
    /// Whether any of the blocks `ranges`, which follow on from record 0, will have
    /// its quality coded in mode 7.
    pub(crate) fn any_takes_ctxmix(&self, ranges: &[(usize, usize)]) -> bool {
        match self {
            BlockSource::Parsed { chunks, .. } => {
                let mut lens = chunks.iter().flat_map(|c| c.recs.iter().map(|r| r.seq_len));
                ranges
                    .iter()
                    .any(|&(gs, ge)| takes_ctxmix(lens.by_ref().take(ge - gs)))
            }
            BlockSource::Buffered { all, .. } => ranges
                .iter()
                .any(|&(gs, ge)| takes_ctxmix(all.lens[gs..ge].iter().copied())),
            BlockSource::Spooled(input) => ranges
                .iter()
                .any(|&(gs, ge)| takes_ctxmix(input.seq_lens(gs, ge))),
        }
    }

    /// Assemble the block holding global records `[gs, ge)`.
    pub(crate) fn build(&self, gs: usize, ge: usize) -> Result<RawBlock> {
        Ok(match self {
            BlockSource::Parsed {
                buf,
                chunks,
                gstart,
            } => build_block(buf, chunks, gstart, gs, ge),
            BlockSource::Buffered { all, offs } => {
                let h0 = if gs == 0 {
                    0
                } else {
                    all.header_ends[gs - 1] as usize
                };
                let h1 = if ge == 0 {
                    0
                } else {
                    all.header_ends[ge - 1] as usize
                };
                RawBlock {
                    header_buf: all.header_buf[h0..h1].to_vec(),
                    header_ends: all.header_ends[gs..ge]
                        .iter()
                        .map(|&e| e - h0 as u32)
                        .collect(),
                    lens: all.lens[gs..ge].to_vec(),
                    seq: all.seq[offs[gs]..offs[ge]].to_vec(),
                    qual: all.qual[offs[gs]..offs[ge]].to_vec(),
                }
            }
            BlockSource::Spooled(input) => {
                input.block(&(gs as u32..ge as u32).collect::<Vec<_>>())?
            }
        })
    }
}

/// Write one block of `n_reads` reads, updating `stats` and recording the row group in
/// `index` for the footer.
///
/// `cipher` is `Some` for an encrypted archive: each block's plaintext payload is
/// sealed with [`fqxv_crypt::ArchiveCipher::seal_block`] before framing, keyed by
/// its 0-based footer ordinal (`index.entries.len()` at the time it is pushed —
/// the same value a decoder recovers by counting blocks read in order). The
/// footer's per-stream index then records the whole ciphertext three times (see
/// [`whole_block_stream_locs`]) rather than real sub-block offsets, since a
/// stream cannot be fetched or decrypted independently of its block.
pub(crate) fn write_block<W: Write>(
    w: &mut W,
    n_reads: usize,
    payload: Vec<u8>,
    stats: &mut Stats,
    index: &mut FooterIndex,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<()> {
    let block_index = index.entries.len() as u64;
    let on_disk = match cipher {
        Some(c) => c.seal_block(block_index, &payload),
        None => payload,
    };
    // No reader takes more, so say so now. It would take a block of the largest size
    // whose qualities do not compress at all.
    if on_disk.len() as u64 > MAX_BLOCK_PAYLOAD {
        return Err(Error::Malformed("block payload length exceeds the maximum"));
    }
    index.entries.push((index.offset, n_reads as u32));
    // Record each coded stream's absolute (offset, len, crc) for the footer's
    // column-projection index, before `index.offset` advances past this block.
    let locs = match cipher {
        Some(_) => whole_block_stream_locs(&on_disk, index.offset)?,
        None => payload_stream_locs(&on_disk, index.offset)?,
    };
    index.streams.push(locs);
    // Frame: [4 BLOCK_MAGIC][8 payload_len][4 crc32c(payload)][payload].
    w.write_all(&BLOCK_MAGIC)?;
    w.write_all(&(on_disk.len() as u64).to_le_bytes())?;
    w.write_all(&crc32c(&on_disk).to_le_bytes())?;
    w.write_all(&on_disk)?;
    let framed = (FRAME_HEAD_LEN + on_disk.len()) as u64;
    index.offset += framed;
    trace!(reads = n_reads, payload = on_disk.len(), "block written");
    stats.reads += n_reads as u64;
    stats.blocks += 1;
    stats.out_bytes += framed;
    if mostly_overhead(stats) {
        warn!(
            "{} blocks written, of {} bytes on average; about 5 kB of each is a fixed cost, \
             so more reads per block (--block-reads) would make a much smaller archive",
            stats.blocks,
            stats.out_bytes / stats.blocks
        );
    }
    Ok(())
}

/// Whether to warn now that blocks are too small. True at most once in a run.
///
/// Every block pays 4 to 6 kB whatever it holds, nearly all of it in the names (#133):
/// the tokenizer codes eight streams or so with rANS, and each carries a table of 512
/// bytes and 32 states of 4. That is about a fifth of the average block or more here,
/// and some 50 MB in all.
fn mostly_overhead(stats: &Stats) -> bool {
    stats.blocks == 10_000 && stats.out_bytes / stats.blocks < 26_500
}

/// The footer's per-stream index for an encrypted block: all three [`StreamLoc`]
/// entries point at the *whole* ciphertext (identical offset/len/crc), since a
/// single stream cannot be fetched or authenticated independently of its block
/// once the payload is sealed. `random_access::Index` refuses encrypted archives
/// outright rather than exposing this as a misleading "projection."
fn whole_block_stream_locs(on_disk: &[u8], block_offset: u64) -> Result<[StreamLoc; 3]> {
    let len = u32::try_from(on_disk.len())
        .map_err(|_| Error::Malformed("encrypted block payload exceeds u32 length"))?;
    let loc = StreamLoc {
        offset: block_offset + FRAME_HEAD_LEN as u64,
        len,
        crc: crc32c(on_disk),
    };
    Ok([loc, loc, loc])
}

/// Decrypt one block's raw on-disk payload if `cipher` is set, else return it
/// unchanged. `block_index` is the block's 0-based position in read order — see
/// [`fqxv_crypt::ArchiveCipher`]'s nonce/AAD construction, which binds it.
pub(crate) fn open_block_payload<'a>(
    raw: &'a [u8],
    cipher: Option<(&fqxv_crypt::ArchiveCipher, u64)>,
) -> Result<Cow<'a, [u8]>> {
    match cipher {
        Some((c, idx)) => Ok(Cow::Owned(c.open_block(idx, raw)?)),
        None => Ok(Cow::Borrowed(raw)),
    }
}

/// One xxh3-64 digest per decoded stream (names, sequence, quality) of a block's
/// *decoded canonical form* — the exact bytes `decompress` reconstructs.
#[derive(Default)]
pub(crate) struct StreamDigests {
    pub(crate) names: u64,
    pub(crate) seq: u64,
    pub(crate) qual: u64,
}

/// Digest each of a block's three decoded streams independently, so a mismatch
/// localizes *which* stream a codec round-tripped into wrong-but-in-bounds output
/// (corruption the per-payload CRC cannot catch, because the stored bytes were
/// never altered). Computed identically on the encode side (from the post-
/// `QualityBinning` quality — the values actually stored) and the decode side (from
/// the reconstructed streams).
///
/// The digests are over the *stored* (post-binning) form, not the original input,
/// so a lossy archive verifies against what it emits, not against data it never
/// promised to reproduce. Each digest folds in `n_reads` and its stream's per-read
/// lengths (name lengths for names; `lens` for both sequence and quality, which
/// share it) so no byte can silently cross a read — or stream — boundary.
pub(crate) fn stream_digests<'a>(
    n_reads: usize,
    names: impl Iterator<Item = &'a [u8]>,
    lens: &[u32],
    seq: &[u8],
    qual: &[u8],
) -> StreamDigests {
    StreamDigests {
        names: names_digest(n_reads, names),
        seq: bases_digest(lens, seq),
        qual: bases_digest(lens, qual),
    }
}

/// [`StreamDigests::names`].
pub(crate) fn names_digest<'a>(n_reads: usize, names: impl Iterator<Item = &'a [u8]>) -> u64 {
    let mut h = Xxh3::new();
    h.update(&(n_reads as u64).to_le_bytes());
    for name in names {
        h.update(&(name.len() as u32).to_le_bytes());
        h.update(name);
    }
    h.digest()
}

/// [`StreamDigests::seq`] and [`StreamDigests::qual`]. Each pins its per-read boundaries with
/// the shared `lens`, so a byte sliding between reads changes the digest even at constant
/// total length.
pub(crate) fn bases_digest(lens: &[u32], bytes: &[u8]) -> u64 {
    let mut h = Xxh3::new();
    h.update(&(lens.len() as u64).to_le_bytes());
    for &l in lens {
        h.update(&l.to_le_bytes());
    }
    h.update(bytes);
    h.digest()
}

/// Sequence-stream codec, recorded as a leading method byte (v4). Short reads use
/// the order-k context model; long reads the cross-read overlap-assembly codec.
pub(crate) const SEQ_METHOD_ORDERK: u8 = 0;
/// See [`SEQ_METHOD_ORDERK`].
pub(crate) const SEQ_METHOD_OVERLAP: u8 = 1;
/// Long-read overlap codec coded against a **shared, whole-file reference**
/// (`fqxv_lroverlap::encode_against`): the block stores only its edit streams; the
/// consensus reference lives once in the archive's `FLAG_GLOBAL_REFERENCE` frame
/// (issue #168). Decoding requires that frame — [`decode_sequence_stream`] fails
/// closed if it is absent.
pub(crate) const SEQ_METHOD_OVERLAP_REF: u8 = 2;
/// Raw-sequence LZMA (`fqxv_seq::lzma::encode`): a clean-room LZMA over the
/// block's ASCII bases with an ~89 MB match window. At ordinary long-read coverage
/// (a real genome, not 300x of one organism) overlapping reads share long *exact*
/// substrings that neither the within-read order-k model nor the consensus-edit
/// overlap codec captures, but a large-window LZ finds directly — 0.6 vs 1.4
/// b/base on Revio WGS (#197). Self-contained; kept only when it beats the other
/// candidates via [`keep_smaller`].
pub(crate) const SEQ_METHOD_LZMA: u8 = 3;
/// Multi-reference **tiling** overlap codec (`fqxv_lroverlap::tile_encode`): each
/// read is coded against *earlier raw reads* rather than a voted consensus —
/// tiled by a handful of overlapping neighbours, each tile a banded edit script,
/// uncovered spans stored literally. On noisy Nanopore data this codes reads at
/// their true read-to-read divergence (~13.5%) instead of read-to-consensus
/// (~19% plus the consensus's own error), the CoLoRd approach. It is the ONT
/// ratio lever (block-1 sequence 1.243 → 1.147 b/base, measured on `ecoli_ont`);
/// self-contained and kept only when it beats the other candidates via
/// [`keep_smaller`], and coded only on Nanopore (see [`tile_wanted`]).
pub(crate) const SEQ_METHOD_TILE: u8 = 4;
/// Match-model coder (`fqxv_seq::matchcm`): each base is predicted from an earlier
/// copy of its locus on either strand and only the outcome is coded, so an overlap
/// interrupted by scattered errors costs neither the distances an LZ coder pays nor
/// the literals a consensus leaves. Self-contained, offered on every long-read
/// platform, and kept only when it beats the other candidates.
pub(crate) const SEQ_METHOD_MATCH: u8 = 5;
/// Short reads placed on the shared reference that the archive builds up between its
/// blocks ([`crate::feature::SHARED_REFERENCE`]). It takes a reader that follows
/// that reference: [`decode_shared`], [`recover_shared`] or [`SequenceReader`].
pub(crate) const SEQ_METHOD_SHARED: u8 = 6;
/// K-mer graph coder (`fqxv_seq::graphcm`): each base is predicted from what followed the
/// same place of the genome in all earlier reads of the block, and the coder keeps its
/// place through errors. A tile or a copy pays for the errors of two reads, this mostly
/// for those of one, which on Nanopore data is the larger part of the stream.
/// Self-contained, coded where [`graph_wanted`], and kept only when it is the smallest.
pub(crate) const SEQ_METHOD_GRAPH: u8 = 7;

/// Which index a sketch is being built for.
///
/// Seeding-scheme quality is **coverage-dependent**, and the long-read encoder
/// builds two indexes over very different amounts of data, so they do not want
/// the same scheme. See [`sketch_for`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SeedContext {
    /// The shared whole-file reference: every read in the file contributes, so
    /// this index sees the input's full coverage.
    WholeFile,
    /// One block's own overlap index, which sees only that block's share of the
    /// coverage — on a file split into `n` blocks, roughly `1/n` of it.
    PerBlock,
}

/// Minimizer sketch for the long-read overlap codec, chosen by the detected
/// platform **and** by how much coverage the index will see.
///
/// PacBio's <1% error rate leaves nearly every k-mer intact, so its sparse
/// `map-hifi` sketch suffices at either coverage; everything else falls back to
/// the dense `map-ont` sketch, the conservative default that also works on HiFi
/// (it only costs index size) whereas HiFi's sparse sketch misses ONT overlaps.
///
/// **Why ONT splits on context.** Closed syncmers conserve anchors better than
/// window minimizers at ~10% error, but only pay off once coverage is deep
/// enough for the extra surviving anchors to find partners; below that their
/// weaker per-window specificity costs more than the conservation gains. The two
/// indexes land on opposite sides of that crossover, measured on `ecoli_ont`
/// (block 1, 268 Mbase):
///
/// | index | syncmer | minimizer |
/// |---|---:|---:|
/// | whole-file reference | **1.280 b/base** | 1.416 |
/// | per-block overlap | 1.517 | **1.243 b/base** |
///
/// A single scheme across both therefore gives up ~18% on one index or ~10% on
/// the other. Using one scheme everywhere (syncmers, issue #177) is what put the
/// ONT archive 2.79 MB behind; splitting recovers it. Both schemes share `w` and
/// `k`, so anchor density (`2/(w + 1)`) and specificity are unchanged — only
/// *which* positions are selected differs.
///
/// The sketch affects ratio and speed only. Nothing about it is on the wire —
/// seeding is an encode-side choice, and the decoder replays the stored edit
/// scripts rather than re-sketching, so it never needs `(w, k)` back. (An earlier
/// version of this comment claimed the block self-describes them; it does not, and
/// the distinction matters: it is the decoder's indifference that makes the sketch
/// free to change, not a field that would have to be honored.) The
/// keep-the-smaller rule in [`encode_sequence_stream`] means a mis-detected
/// platform can never regress a block below order-k.
pub(crate) fn sketch_for(platform: Platform, ctx: SeedContext) -> fqxv_lroverlap::Sketch {
    match (platform, ctx) {
        (Platform::PacBio, _) => fqxv_lroverlap::Sketch::hifi(),
        (_, SeedContext::WholeFile) => fqxv_lroverlap::Sketch::ont(),
        (_, SeedContext::PerBlock) => fqxv_lroverlap::Sketch {
            scheme: fqxv_lroverlap::SeedScheme::Minimizer,
            ..fqxv_lroverlap::Sketch::ont()
        },
    }
}

fn tag_orderk(coded: Vec<u8>) -> Vec<u8> {
    let mut out = Vec::with_capacity(coded.len() + 1);
    out.push(SEQ_METHOD_ORDERK);
    out.extend_from_slice(&coded);
    out
}

/// Raw-sequence LZMA candidate (see [`SEQ_METHOD_LZMA`]): a method-tagged stream
/// coding the block's ASCII bases with a large-window LZ. It wins where reads
/// carry cross-read redundancy at ordinary coverage; the caller keeps it only when
/// it is smaller than the other candidates.
fn lzma_stream(lens: &[u32], seq: &[u8]) -> Result<Vec<u8>> {
    let coded = fqxv_seq::lzma::encode(lens, seq)?;
    let mut out = Vec::with_capacity(coded.len() + 1);
    out.push(SEQ_METHOD_LZMA);
    out.extend_from_slice(&coded);
    Ok(out)
}

/// Whether to code the raw-LZMA sequence candidate (#197). `FQXV_SEQ_NO_LZMA`
/// disables it — for A/B measurement of the LZMA lever, and for tests that must
/// exercise a layout LZMA would otherwise win. Off by default (LZMA on), zero-cost
/// when unset.
fn lzma_candidate_enabled() -> bool {
    std::env::var_os("FQXV_SEQ_NO_LZMA").is_none()
}

/// Whether the raw-LZMA sequence candidate is worth coding for `platform`.
///
/// LZMA wins only where reads share long *exact* substrings — ordinary-coverage
/// low-error long reads (PacBio HiFi, where it measured 0.60 vs the overlap
/// codec's 1.39 b/base). On high-error Nanopore a base error every ~10 bases
/// chops those matches short, so LZMA reliably *loses* to the overlap/order-k
/// codecs (2.2 vs 1.79 b/base measured on ONT) while costing the most encode time
/// of any candidate — coding it there is pure waste (the #197 encode-time
/// regression). Skip it for Nanopore; code it for every other platform, including
/// unknown, so the never-worse ratio guarantee holds wherever the loss cannot be
/// ruled out up front.
fn lzma_wanted(platform: Platform) -> bool {
    !matches!(platform, Platform::Nanopore)
}

/// The optional LZMA candidate: `None` (skipping the encode entirely) when the
/// caller's `want` flag is false or `FQXV_SEQ_NO_LZMA` is set, else the coded
/// stream. `want` is [`lzma_wanted`] of the block's platform — the LZMA encode is
/// the slowest candidate, so on platforms where it cannot win we skip it rather
/// than code-and-discard.
fn lzma_candidate(lens: &[u32], seq: &[u8], want: bool) -> Result<Option<Vec<u8>>> {
    if want && lzma_candidate_enabled() {
        Ok(Some(lzma_stream(lens, seq)?))
    } else {
        Ok(None)
    }
}

/// Largest block to code with LZMA when the match model has coded it too. LZMA takes
/// most of a full block's time, minutes where the reads are repetitive, and came out
/// 1.2 to 2.1 times the match model's size on every such block measured (#339). It can
/// still win by a few hundred bytes where a block is too small for that model to adapt.
const LZMA_MAX_BASES: usize = 4 << 20;

/// Whether to code the multi-reference tiling candidate (see [`SEQ_METHOD_TILE`]).
///
/// Tiling codes each read against earlier *raw* reads. On Nanopore (~10% error)
/// the voted consensus is itself divergent, so a read sits closer to another
/// single read — the measured ONT ratio lever. On PacBio HiFi at ordinary
/// coverage (#301) the reads do not collapse onto a consensus either, and the
/// tiler codes a neighbour span as copy runs across the ~1/200-base mismatches
/// that make raw LZMA restart its match. At high HiFi coverage the consensus
/// codecs win instead and keep-the-smaller drops the tiler. Platforms without
/// long reads, and undetected ones, do not pay for the extra overlap search.
pub(crate) fn tile_wanted(platform: Platform) -> bool {
    matches!(platform, Platform::Nanopore | Platform::PacBio)
}

/// Whether the tiling candidate is enabled at all. `FQXV_SEQ_NO_TILE` disables it
/// — for A/B measurement of the tiling lever against the pre-tiling layout, and for
/// tests that must exercise a layout the tiler would otherwise win. Off by default
/// (tiling on for Nanopore and PacBio), zero-cost when unset.
fn tile_candidate_enabled() -> bool {
    std::env::var_os("FQXV_SEQ_NO_TILE").is_none()
}

/// A positive `usize` env override for tiler tuning, or `default` when unset or
/// unparseable. `FQXV_TILE_BAND` (alignment band) and `FQXV_TILE_REFS` (best-of-N
/// reference fan-out) let a run A/B the tiler's ratio/speed knobs against the
/// shipped defaults without a rebuild — both feed [`fqxv_lroverlap::tile_encode`],
/// which self-describes, so decode is unaffected. Zero-cost when unset.
fn tile_env(var: &str, default: usize) -> usize {
    std::env::var(var)
        .ok()
        .and_then(|v| v.parse().ok())
        .filter(|&x| x >= 1)
        .unwrap_or(default)
}

/// The tiler's encode options for `platform` under `params`, shared by the real
/// candidate and the `FQXV_DIAG_TILECHUNK` measurement below so the two can
/// never drift apart. Band and best-of-N fan-out come from the effort level the
/// caller resolved (`--fast-level`/`--max`); the env vars override for rebuild-free
/// A/B measurement.
fn tile_opts(platform: Platform, params: &Params) -> fqxv_lroverlap::EncodeOpts {
    let mut opts = fqxv_lroverlap::EncodeOpts {
        sketch: sketch_for(platform, SeedContext::PerBlock),
        ..Default::default()
    };
    opts.tile_band = tile_env("FQXV_TILE_BAND", params.tile_band);
    opts.tile_max_refs = tile_env("FQXV_TILE_REFS", params.tile_max_refs);
    opts
}

/// The optional tiling candidate: `None` (skipping the encode entirely) when the
/// caller's `want` flag is false or `FQXV_SEQ_NO_TILE` is set, else the
/// method-tagged stream. The tiler builds a per-block overlap index, so it takes
/// the same per-block seeding scheme as the plain overlap candidate.
fn tile_candidate(
    lens: &[u32],
    seq: &[u8],
    platform: Platform,
    want: bool,
    params: &Params,
) -> Result<Option<Vec<u8>>> {
    if !(want && tile_candidate_enabled()) {
        return Ok(None);
    }
    let opts = tile_opts(platform, params);
    let coded = fqxv_lroverlap::tile_encode(lens, seq, &opts)?;
    let mut out = Vec::with_capacity(coded.len() + 1);
    out.push(SEQ_METHOD_TILE);
    out.extend_from_slice(&coded);
    Ok(Some(out))
}

/// The match-model candidate (see [`SEQ_METHOD_MATCH`]), or `None` for a block with
/// more bases than one of its streams can hold. `FQXV_SEQ_NO_MATCH` disables it, for
/// A/B measurement and for tests that need a layout it would otherwise win.
fn match_candidate_plain(lens: &[u32], seq: &[u8]) -> Result<Option<Vec<u8>>> {
    if seq.len() > fqxv_seq::matchcm::MAX_BASES || std::env::var_os("FQXV_SEQ_NO_MATCH").is_some() {
        return Ok(None);
    }
    let mut out = vec![SEQ_METHOD_MATCH];
    out.extend_from_slice(&fqxv_seq::matchcm::encode(lens, seq)?);
    Ok(Some(out))
}

/// [`match_candidate`] with the lengths as `params` have them.
fn match_candidate(lens: &[u32], seq: &[u8], params: &Params) -> Result<Option<Vec<u8>>> {
    Ok(match_candidate_plain(lens, seq)?.map(|s| {
        recode_tagged(s, |s| {
            fqxv_seq::matchcm::recode_lens(s, lens, params.sequence_lens())
        })
    }))
}

/// `stream` past its method byte put through `recode`.
fn recode_tagged(mut stream: Vec<u8>, recode: impl FnOnce(Vec<u8>) -> Vec<u8>) -> Vec<u8> {
    let coded = stream.split_off(1);
    stream.extend_from_slice(&recode(coded));
    stream
}

/// Whether to code the k-mer graph candidate (see [`SEQ_METHOD_GRAPH`]).
/// Not on PacBio: there it is larger than the match model on both Revio sets measured, and
/// at 300x Sequel II, where it is smaller, it saves 0.4% of the archive for nearly twice
/// the time both ways.
pub(crate) fn graph_wanted(platform: Platform, params: &Params) -> bool {
    params.sequence_graph && matches!(platform, Platform::Nanopore)
}

/// The k-mer graph candidate, or `None` where it is not wanted or the block has more
/// bases than one of its streams can hold. `FQXV_SEQ_NO_GRAPH` disables it, for A/B
/// measurement and for tests that need a layout it would otherwise win.
fn graph_candidate(
    lens: &[u32],
    seq: &[u8],
    platform: Platform,
    params: &Params,
) -> Result<Option<Vec<u8>>> {
    if !graph_wanted(platform, params)
        || seq.len() > fqxv_seq::graphcm::MAX_BASES
        || std::env::var_os("FQXV_SEQ_NO_GRAPH").is_some()
    {
        return Ok(None);
    }
    // Lanes only where the first reads said they cost little ([`graph_alone`]).
    let encode = if params.sequence_graph_alone {
        fqxv_seq::graphcm::encode
    } else {
        fqxv_seq::graphcm::encode_in_one_lane
    };
    let mut out = vec![SEQ_METHOD_GRAPH];
    let coded = encode(lens, seq)?;
    let form = params.sequence_lens();
    out.extend_from_slice(&fqxv_seq::graphcm::recode_lens(coded, lens, form));
    Ok(Some(out))
}

/// Whether to code the per-block overlap-**consensus** candidate
/// ([`SEQ_METHOD_OVERLAP`]).
///
/// The overlap codec assembles a *voted consensus* from the block's own reads and
/// codes each read against it. On low-error platforms that consensus is clean, so
/// the candidate is competitive and is coded (and kept when it wins). On Nanopore
/// (~10% error) the consensus is itself divergent, so the tiler — which codes each
/// read against its raw neighbour reads rather than a vote — reliably beats it
/// (1.207 vs 1.970 b/base measured, #221) and order-k floors the block regardless.
/// The overlap candidate is then only ever coded and discarded there, at the cost
/// of a full overlap search plus a consensus assembly — ~20-30% of ONT compress at
/// the default level (#221). Skip it.
fn overlap_wanted(platform: Platform) -> bool {
    !matches!(platform, Platform::Nanopore)
}

/// Whether the overlap-consensus candidate is enabled at all.
/// `FQXV_SEQ_NO_OVERLAP` disables it — for A/B measurement of the overlap lever, and
/// for tests that must exercise a layout the overlap codec would otherwise win. Off
/// by default (overlap on for non-Nanopore), zero-cost when unset.
fn overlap_candidate_enabled() -> bool {
    std::env::var_os("FQXV_SEQ_NO_OVERLAP").is_none()
}

/// The optional overlap-consensus candidate: `None` (skipping the encode entirely)
/// when the caller's `want` flag is false or `FQXV_SEQ_NO_OVERLAP` is set, else the
/// method-tagged [`SEQ_METHOD_OVERLAP`] stream. `want` is [`overlap_wanted`] of the
/// block's platform — the overlap encode assembles a per-block consensus (a full
/// overlap search plus voting), so on Nanopore where it cannot win we skip it rather
/// than code-and-discard.
fn overlap_candidate(
    lens: &[u32],
    seq: &[u8],
    platform: Platform,
    want: bool,
) -> Result<Option<Vec<u8>>> {
    if !(want && overlap_candidate_enabled()) {
        return Ok(None);
    }
    let opts = fqxv_lroverlap::EncodeOpts {
        sketch: sketch_for(platform, SeedContext::PerBlock),
        ..Default::default()
    };
    let coded = fqxv_lroverlap::encode(lens, seq, &opts)?;
    let mut out = Vec::with_capacity(coded.len() + 1);
    out.push(SEQ_METHOD_OVERLAP);
    out.extend_from_slice(&coded);
    Ok(Some(out))
}

/// The order-k stream of a block, with no other candidate to beat.
pub(crate) fn order_k_stream(lens: &[u32], seq: &[u8], params: &Params) -> Result<Vec<u8>> {
    let coded = OrderK::encode(lens, seq, params, usize::MAX)?;
    coded.stream.ok_or(Error::Malformed("no sequence stream"))
}

/// A block's order-k stream and what each way of coding it came to.
pub(crate) struct OrderK {
    /// The smaller of the two below, method-tagged. `None` if both outgrew the limit.
    pub(crate) stream: Option<Vec<u8>>,
    /// Size with the dense model alone.
    pub(crate) plain: Option<usize>,
    /// Size with the hashed tier above it, when `params` asks for one.
    pub(crate) hashed: Option<usize>,
}

impl OrderK {
    /// Code the block with and without the hashed tier, dropping either as soon as it
    /// is longer than `limit`.
    ///
    /// The hashed high-order tier (levels 8+, `seq_hash_order > seq_order`) adds an
    /// escape tier above order-k. It captures deep context on repetitive data but is
    /// not free: on a low-redundancy library its escapes cost more than they save,
    /// which made `-l9`/`--max` produce a *larger* archive than the default (#196).
    /// It is auto-detected from the stream on decode, so the tier-on and tier-off
    /// encodings decode identically: code both and keep the smaller.
    ///
    /// `limit` is the size of the candidate this one has to beat. Dropping a stream
    /// that has outgrown it cannot change which candidate is kept, and saves most of
    /// the work on long reads, where these streams are often several times the
    /// winner's size (#305).
    pub(crate) fn encode(lens: &[u32], seq: &[u8], params: &Params, limit: usize) -> Result<Self> {
        Self::encode_until(lens, seq, params, &AtomicUsize::new(limit))
    }

    /// [`OrderK::encode`], for a limit that another thread may lower meanwhile. A stream
    /// within the limit as it is at the end is the one [`OrderK::encode`] gives.
    pub(crate) fn encode_until(
        lens: &[u32],
        seq: &[u8],
        params: &Params,
        limit: &AtomicUsize,
    ) -> Result<Self> {
        let code = |hashed| Self::one_way(lens, seq, params, hashed, limit);
        Self::smaller(code(false)?, code(true)?)
    }

    /// [`OrderK::encode_until`], with the two ways side by side.
    pub(crate) fn encode_at_once(
        lens: &[u32],
        seq: &[u8],
        params: &Params,
        limit: &AtomicUsize,
    ) -> Result<Self> {
        let code = |hashed| Self::one_way(lens, seq, params, hashed, limit);
        let (plain, hashed) = rayon::join(|| code(false), || code(true));
        Self::smaller(plain?, hashed?)
    }

    /// Code with or without the hashed tier. `None` past the limit, or if `params` asks
    /// for no such tier.
    fn one_way(
        lens: &[u32],
        seq: &[u8],
        params: &Params,
        hashed: bool,
        limit: &AtomicUsize,
    ) -> Result<Option<Vec<u8>>> {
        let (mut order, mut bits) = (0, 0);
        if hashed {
            (order, bits) = (params.seq_hash_order, params.seq_hash_bits);
            if bits == 0 || order <= params.seq_order {
                return Ok(None);
            }
        }
        let (k, order) = (usize::from(params.seq_order), usize::from(order));
        let bits = u32::from(bits);
        let form = params.sequence_lens();
        if form == LensForm::Plain {
            return Ok(fqxv_seq::encode_until(lens, seq, k, order, bits, limit)?);
        }
        // The limit is for the stream as it is kept, which has the shorter lengths: no
        // longer than this past it before they are put in.
        let spare = lens.len().saturating_mul(5);
        let loose = AtomicUsize::new(
            limit
                .load(std::sync::atomic::Ordering::Relaxed)
                .saturating_add(spare),
        );
        let coded = fqxv_seq::encode_until(lens, seq, k, order, bits, &loose)?;
        Ok(coded
            .map(|c| fqxv_seq::recode_lens(c, lens, form))
            .filter(|c| c.len() <= limit.load(std::sync::atomic::Ordering::Relaxed)))
    }

    fn smaller(plain: Option<Vec<u8>>, hashed: Option<Vec<u8>>) -> Result<Self> {
        let (plain_len, hashed_len) = (plain.as_ref().map(Vec::len), hashed.as_ref().map(Vec::len));
        let stream = match (hashed, plain) {
            (Some(hashed), Some(plain)) => Some(keep_smaller(hashed, plain)),
            (hashed, plain) => plain.or(hashed),
        };
        Ok(OrderK {
            stream: stream.map(tag_orderk),
            plain: plain_len,
            hashed: hashed_len,
        })
    }
}

/// Which of the expensive long-read codecs are still coded for a file's blocks. The
/// others (order-k, the match model, LZMA) always are, where the platform allows.
///
/// Narrowed once per file from block 0 (see [`Contenders::after`]) and passed down to
/// every later block, so the choice is a pure function of the input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Contenders {
    /// The shared whole-file reference.
    pub(crate) reference: bool,
    /// The per-block overlap consensus, where [`overlap_wanted`].
    pub(crate) overlap: bool,
    /// The multi-reference tiler, where [`tile_wanted`].
    pub(crate) tile: bool,
}

/// How much larger than block 0's smallest candidate, in percent of it, a stream must
/// be for its codec to be dropped for the rest of the file.
///
/// Later blocks stay within about a tenth of block 0's ratio (#339): on an amplicon
/// run the shared reference is 1.32x the match model on block 0 and 1.28x to 1.33x
/// after it, and on a human run the two consensus codecs are 1.4x and 1.2x. Coding
/// them there takes longer than everything else together.
const HOPELESS_PERCENT: usize = 115;

/// Whether a stream of `len` bytes is too far behind one of `best` for its codec to win
/// another part of the same file.
pub(crate) fn hopeless(len: usize, best: usize) -> bool {
    len.saturating_mul(100) >= best.saturating_mul(HOPELESS_PERCENT)
}

impl Contenders {
    pub(crate) const ALL: Self = Self {
        reference: true,
        overlap: true,
        tile: true,
    };

    /// Those of `self` still worth coding after a block on which they took the given
    /// sizes and the smallest self-contained candidate took `best`. `against` is the
    /// shared-reference stream without the reference frame, which is paid for once,
    /// however many blocks follow. A codec that was not coded has no size and stays.
    ///
    /// The per-block overlap codec and the tiler each stand for themselves. The shared
    /// reference is dropped only if the overlap codec is hopeless too. It draws on reads
    /// from the whole file, so neither predicts the other: on SRR26131795 the per-block
    /// stream is 4x the best candidate and the shared one 0.6x.
    pub(crate) fn after(
        self,
        against: Option<usize>,
        overlap: Option<usize>,
        tile: Option<usize>,
        best: usize,
    ) -> Self {
        let lost = |len: Option<usize>| len.is_some_and(|len| hopeless(len, best));
        Self {
            reference: self.reference && !(lost(against) && (overlap.is_none() || lost(overlap))),
            overlap: self.overlap && !lost(overlap),
            tile: self.tile && !lost(tile),
        }
    }
}

/// Blocks with more bases than this try the overlap codec and the tiler on a part of
/// their reads first, if they are deep (see [`narrow_by_sample`]).
const SAMPLE_MIN_BASES: usize = 64 << 20;

/// Code the first quarter of a block's reads with the match model and with the overlap
/// codec and the tiler where `contenders` has them, and drop the ones that are
/// [`hopeless`] there.
///
/// Those two compare every read with all that overlap it, so their cost grows with the
/// square of the depth and a quarter of the reads takes about a sixteenth of the time.
pub(crate) fn narrow_by_sample(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
    contenders: Contenders,
) -> Result<Contenders> {
    if lens.len() < 4 {
        return Ok(contenders);
    }
    let lens = &lens[..lens.len() / 4];
    let seq = &seq[..lens.iter().map(|&l| l as usize).sum()];
    let size = |c: Option<Vec<u8>>| c.map(|c| c.len());
    let matched = size(match_candidate(lens, seq, params)?);
    let overlap = size(overlap_candidate(lens, seq, platform, contenders.overlap)?);
    let tile = size(tile_candidate(
        lens,
        seq,
        platform,
        contenders.tile,
        params,
    )?);
    let best = [matched, overlap, tile].into_iter().flatten().min();
    Ok(best.map_or(contenders, |b| contenders.after(None, overlap, tile, b)))
}

/// The self-contained candidates for one long-read block, coded but not yet
/// reduced to a winner.
pub(crate) struct PlainCandidates {
    /// The per-block overlap-consensus stream, when it was coded.
    pub(crate) overlap: Option<Vec<u8>>,
    /// Order-k, the floor: coded last, and absent only if it outgrew every stream it
    /// could replace. The shared-reference layout falls back to it too, so it is kept
    /// apart from the others.
    pub(crate) order_k: OrderK,
    lzma: Option<Vec<u8>>,
    pub(crate) tile: Option<Vec<u8>>,
    pub(crate) matched: Option<Vec<u8>>,
    graph: Option<Vec<u8>>,
    /// What the block was coded with. A codec dropped by [`narrow_by_sample`] is gone
    /// from here as well as having no stream.
    contenders: Contenders,
}

impl PlainCandidates {
    /// Code every candidate `platform` and `contenders` allow for a long-read block.
    ///
    /// Sequential, not a `rayon::join` fan, so the overlap assembly's working set,
    /// the LZMA `prev` array and the tiler's index are never resident at once. Each
    /// candidate parallelizes internally.
    ///
    /// `against` is the size of the block's shared-reference stream, if it has one:
    /// order-k has to be coded as far as that one too.
    pub(crate) fn encode(
        lens: &[u32],
        seq: &[u8],
        params: &Params,
        platform: Platform,
        contenders: Contenders,
        against: Option<usize>,
    ) -> Result<Self> {
        if params.sequence_graph_alone
            && let Some(graph) = graph_candidate(lens, seq, platform, params)?
        {
            // Order-k stays as the floor: it stops where it is past the graph coder.
            let limit = graph.len().max(against.unwrap_or(0));
            return Ok(Self {
                overlap: None,
                order_k: OrderK::encode(lens, seq, params, limit)?,
                lzma: None,
                tile: None,
                matched: None,
                graph: Some(graph),
                contenders,
            });
        }
        let matched = match_candidate(lens, seq, params)?;
        Self::encode_with(lens, seq, params, platform, contenders, against, matched)
    }

    /// [`Self::encode`] for a block whose match-model candidate is already coded.
    fn encode_with(
        lens: &[u32],
        seq: &[u8],
        params: &Params,
        platform: Platform,
        contenders: Contenders,
        against: Option<usize>,
        matched: Option<Vec<u8>>,
    ) -> Result<Self> {
        let mut contenders = Contenders {
            overlap: contenders.overlap && overlap_wanted(platform),
            tile: contenders.tile && tile_wanted(platform),
            ..contenders
        };
        // Under 0.1 bits per base, the match model says that the block is deep.
        let deep = matched.as_ref().is_some_and(|m| m.len() < seq.len() / 80);
        if deep && seq.len() > SAMPLE_MIN_BASES && (contenders.overlap || contenders.tile) {
            contenders = narrow_by_sample(lens, seq, params, platform, contenders)?;
        }
        let want_lzma = lzma_wanted(platform) && (matched.is_none() || seq.len() <= LZMA_MAX_BASES);
        // The graph coder runs on one thread and takes the longest where it is coded at
        // all, so the others go beside it.
        let (graph, others) = rayon::join(
            || graph_candidate(lens, seq, platform, params),
            || -> Result<_> {
                let overlap = overlap_candidate(lens, seq, platform, contenders.overlap)?;
                let lzma = lzma_candidate(lens, seq, want_lzma)?;
                let tile = tile_candidate(lens, seq, platform, contenders.tile, params)?;
                Ok((overlap, lzma, tile))
            },
        );
        let (graph, (overlap, lzma, tile)) = (graph?, others?);
        let diag = std::env::var_os("FQXV_DIAG_SEQ").is_some();
        let limit = [&overlap, &lzma, &tile, &matched, &graph]
            .into_iter()
            .flatten()
            .map(Vec::len)
            .min()
            // The report wants the size of a stream that loses, too.
            .filter(|_| !diag)
            .map_or(usize::MAX, |best| best.max(against.unwrap_or(0)));
        let c = Self {
            overlap,
            order_k: OrderK::encode(lens, seq, params, limit)?,
            lzma,
            tile,
            matched,
            graph,
            contenders,
        };
        if diag {
            c.report(lens);
        }
        Ok(c)
    }

    /// `FQXV_DIAG_SEQ`: the per-block contest (bytes and bits/base), so
    /// seeding/consensus changes can be judged against the real keep-the-smaller
    /// outcome, not a proxy. A candidate that was not coded reports `-`.
    fn report(&self, lens: &[u32]) {
        let bases: u64 = lens.iter().map(|&l| u64::from(l)).sum::<u64>().max(1);
        let show = |c: Option<usize>| {
            c.map_or_else(
                || "-".to_owned(),
                |n| format!("{n} B ({:.3} b/base)", n as f64 * 8.0 / bases as f64),
            )
        };
        let len = |c: &Option<Vec<u8>>| c.as_ref().map(Vec::len);
        eprintln!(
            "[diag seq] {} reads, {} bases | overlap {} | order-k {} | hashed {} | lzma {} | tile {} | match {} | graph {}",
            lens.len(),
            bases,
            show(len(&self.overlap)),
            show(self.order_k.plain),
            show(self.order_k.hashed),
            show(len(&self.lzma)),
            show(len(&self.tile)),
            show(len(&self.matched)),
            show(len(&self.graph)),
        );
    }

    /// The smallest candidate, the first of them on a tie. A full set is never empty:
    /// order-k is dropped only for a smaller one.
    pub(crate) fn into_smallest(self) -> Result<Vec<u8>> {
        [
            self.order_k.stream,
            self.overlap,
            self.lzma,
            self.tile,
            self.matched,
            self.graph,
        ]
        .into_iter()
        .flatten()
        .reduce(|best, c| keep_smaller(c, best))
        .ok_or(Error::Malformed("no sequence stream"))
    }

    /// The smallest candidate, and which codecs it leaves in contention for the rest of
    /// the file. `against` is the size of the block's shared-reference stream, if any.
    fn into_smallest_and_rest(self, against: Option<usize>) -> Result<(Vec<u8>, Contenders)> {
        let len = |c: &Option<Vec<u8>>| c.as_ref().map(Vec::len);
        let (contenders, overlap, tile) = (self.contenders, len(&self.overlap), len(&self.tile));
        let best = self.into_smallest()?;
        let left = contenders.after(against, overlap, tile, best.len());
        Ok((best, left))
    }
}

/// The most that eight lanes may add to the sample's graph stream, in thousandths, for
/// the file to be coded in lanes.
const LANES_PERMILLE: usize = 10;

/// Bases of a grouped file's first reads that [`graph_alone`] codes.
pub(crate) const GRAPH_ALONE_SAMPLE: usize = 16 << 20;

/// Whether the k-mer graph coder is so far ahead on the first `sample` bases of `lens` that the
/// file can do without the other long-read codecs ([`Params::sequence_graph_alone`]):
/// every other candidate is [`hopeless`] beside it there, and lanes cost it little.
///
/// Blocks of 1 GiB are worth having only in lanes, so the two go together. On reads of
/// whole genomes eight lanes add 0.3 to 0.7% to the sample. On amplicons, where all
/// lanes code reads of the same place at once, they add several percent, and a whole
/// file in 32 lanes was 7 to 15% larger than its 64 MiB blocks in one lane each.
///
/// The reads should be ones that overlap, as the first block of a grouped archive is:
/// the first reads of a large genome say nothing about what a block of it will hold.
pub(crate) fn graph_alone(
    lens: &[u32],
    seq: &[u8],
    sample: usize,
    params: &Params,
    platform: Platform,
) -> Result<bool> {
    if !graph_wanted(platform, params) || !is_long_read(lens) {
        return Ok(false);
    }
    let mut bases = 0;
    let reads = lens
        .iter()
        .take_while(|&&l| {
            bases += l as usize;
            bases - l as usize <= sample
        })
        .count();
    let lens = &lens[..reads];
    let seq = &seq[..lens.iter().map(|&l| l as usize).sum()];
    // The contest codes the sample in one lane, as `params` does not have the verdict yet.
    let (c, lanes) = rayon::join(
        || PlainCandidates::encode(lens, seq, params, platform, Contenders::ALL, None),
        || fqxv_seq::graphcm::len_in_sample_lanes(lens, seq),
    );
    let c = c?;
    let Some(graph) = c.graph.as_ref().map(Vec::len) else {
        return Ok(false);
    };
    let lanes = lanes?;
    let others = [&c.overlap, &c.order_k.stream, &c.lzma, &c.tile, &c.matched];
    debug!(
        graph,
        others = ?others.map(|o| o.as_ref().map(Vec::len)),
        "the graph coder against overlap, order-k, lzma, tile and match"
    );
    debug!(graph, lanes, "the graph coder in one lane and in eight");
    let ahead = others
        .into_iter()
        .flatten()
        .all(|other| hopeless(other.len(), graph));
    Ok(ahead && lanes.saturating_mul(1000) <= graph.saturating_mul(1000 + LANES_PERMILLE))
}

/// Code a file's first block with every candidate, and say which codecs came close enough
/// to try on the others.
pub(crate) fn encode_sequence_stream_probe(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
) -> Result<(Vec<u8>, Contenders)> {
    let all = Contenders::ALL;
    if !is_long_read(lens) {
        let s = encode_sequence_stream(lens, seq, params, platform, all)?;
        return Ok((s, all));
    }
    PlainCandidates::encode(lens, seq, params, platform, all, None)?.into_smallest_and_rest(None)
}

/// Encode the sequence stream, choosing the codec by a leading method byte.
///
/// Short reads always use the order-k context model. Long reads (mean length over
/// [`REORDER_MAX_MEAN_LEN`]) carry cross-read redundancy the within-read model
/// cannot see, so the overlap-assembly codec is tried — but its advantage
/// depends on within-block coverage, which the per-block budget bounds, so both
/// are coded and the **smaller** kept. The overlap codec then never regresses a
/// block against order-k (low coverage, a large genome, or few reads all fall
/// back automatically), the same "keep the smaller" rule the reference coder and
/// the per-stream entropy coder already use. The choice is per block, so a file
/// of mixed lengths codes each block with whichever fits.
///
/// `platform` selects the overlap codec's minimizer sketch (see [`sketch_for`]);
/// short-read blocks never reach the overlap codec, so it is unused there.
pub(crate) fn encode_sequence_stream(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
    contenders: Contenders,
) -> Result<Vec<u8>> {
    if !super::reorder::is_long_read(lens) {
        return order_k_stream(lens, seq, params);
    }
    let candidates = PlainCandidates::encode(lens, seq, params, platform, contenders, None)?;
    // `FQXV_DIAG_TILECHUNK` prices the tiler's chunk-confined reference
    // selection — the encoder-side change a chunk-parallel `tile_decode` would
    // need (see `EncodeOpts::diag_confine_chunks`): re-encode the tiling
    // candidate with references confined to K equal-base chunks and report its
    // size next to the unconfined candidate. Measurement only: the confined
    // encodes are discarded, so the archive is byte-identical with the flag set
    // or unset. Costs two extra tile encodes per block when set; off by
    // default, zero-cost when unset.
    if std::env::var_os("FQXV_DIAG_TILECHUNK").is_some()
        && let Some(t) = &candidates.tile
    {
        use std::sync::atomic::{AtomicU64, Ordering};
        // Arrival-order line id (blocks code in parallel), not a stable
        // block index — it only groups the K-cells of one call.
        static TILECHUNK_BLK: AtomicU64 = AtomicU64::new(0);
        let blk = TILECHUNK_BLK.fetch_add(1, Ordering::Relaxed);
        let bases: u64 = lens.iter().map(|&l| u64::from(l)).sum();
        for kc in [4usize, 8] {
            let mut opts = tile_opts(platform, params);
            opts.diag_confine_chunks = Some(kc);
            match fqxv_lroverlap::tile_encode(lens, seq, &opts) {
                Ok(coded) => {
                    // +1: the method byte the candidate carries, so the two
                    // totals compare like for like.
                    let confined = coded.len() + 1;
                    eprintln!(
                        "[diag tilechunk] blk={} reads={} bases={} baseline={} K={} confined={} delta_pct={:.4}",
                        blk,
                        lens.len(),
                        bases,
                        t.len(),
                        kc,
                        confined,
                        (confined as f64 - t.len() as f64) * 100.0 / t.len() as f64,
                    );
                }
                Err(e) => eprintln!("[diag tilechunk] blk={blk} K={kc} error={e}"),
            }
        }
    }
    candidates.into_smallest()
}

/// Code a block against the shared whole-file reference, method-tagged
/// ([`SEQ_METHOD_OVERLAP_REF`]). Valid only in an archive that carries the frame.
fn shared_ref_stream(
    lens: &[u32],
    seq: &[u8],
    platform: Platform,
    reference: &fqxv_lroverlap::Reference,
) -> Result<Vec<u8>> {
    // Placement uses the same whole-file sketch the reference was built with.
    let opts = fqxv_lroverlap::EncodeOpts {
        sketch: sketch_for(platform, SeedContext::WholeFile),
        ..Default::default()
    };
    let coded = fqxv_lroverlap::encode_against(reference, lens, seq, &opts)?;
    let mut out = Vec::with_capacity(coded.len() + 1);
    out.push(SEQ_METHOD_OVERLAP_REF);
    out.extend_from_slice(&coded);
    Ok(out)
}

/// Code **only** the shared-reference candidate: the smaller of the
/// reference-coded [`SEQ_METHOD_OVERLAP_REF`] stream and order-k.
///
/// The caller has already committed to the reference layout (see the block-0
/// probe in `compress_longread_shared_ref`), so the other candidates would be coded
/// and then thrown away.
///
/// Order-k is still coded, as far as it stays smaller, so a block whose reads do not
/// place on the reference cannot regress below the context model.
pub(crate) fn encode_sequence_stream_shared_only(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
    reference: &fqxv_lroverlap::Reference,
) -> Result<Vec<u8>> {
    // Sequential: the reference assembly's working set is freed before order-k
    // allocates.
    let against = shared_ref_stream(lens, seq, platform, reference)?;
    or_order_k(against, lens, seq, params)
}

/// The smaller of a block's shared-reference stream and order-k; order-k on a tie.
fn or_order_k(against: Vec<u8>, lens: &[u32], seq: &[u8], params: &Params) -> Result<Vec<u8>> {
    let order_k = OrderK::encode(lens, seq, params, against.len())?.stream;
    Ok(match order_k {
        Some(order_k) => keep_smaller(against, order_k),
        None => against,
    })
}

/// A long-read block coded against the shared reference and with the match model: enough
/// to see that the reference wins by far (see [`shortcut_to_shared_layout`]), and the
/// first two streams of the full contest where it does not.
pub(crate) struct SharedProbe {
    pub(crate) against: Vec<u8>,
    pub(crate) matched: Option<Vec<u8>>,
}

impl SharedProbe {
    pub(crate) fn encode(
        lens: &[u32],
        seq: &[u8],
        platform: Platform,
        reference: &fqxv_lroverlap::Reference,
        params: &Params,
    ) -> Result<Self> {
        let against = shared_ref_stream(lens, seq, platform, reference)?;
        if std::env::var_os("FQXV_DIAG_SEQ").is_some() {
            let bases: u64 = lens.iter().map(|&l| u64::from(l)).sum::<u64>().max(1);
            eprintln!(
                "[diag seq/shared] {} reads, {} bases | shared-ref {} B ({:.3} b/base)",
                lens.len(),
                bases,
                against.len(),
                against.len() as f64 * 8.0 / bases as f64,
            );
        }
        let matched = match_candidate(lens, seq, params)?;
        Ok(Self { against, matched })
    }

    /// The block's stream once the reference layout is settled, as
    /// [`encode_sequence_stream_shared_only`] codes it.
    pub(crate) fn into_shared(self, lens: &[u32], seq: &[u8], params: &Params) -> Result<Vec<u8>> {
        or_order_k(self.against, lens, seq, params)
    }

    /// Code the block's other candidates and return the two streams the whole-file
    /// layout gate chooses between (issue #184):
    ///
    /// - `.0`: the **shared-reference** candidate, the smaller of the reference-coded
    ///   stream and order-k. Valid only in an archive that carries the reference frame.
    /// - `.1`: the **plain** candidate, what [`encode_sequence_stream`] would produce for
    ///   this block. Self-contained.
    /// - `.2`: the [`Contenders`] left, which the caller acts on when the block is the
    ///   file's first.
    ///
    /// Both are needed because the gate must compare the shared-reference layout
    /// against *the layout it would otherwise use*. Gating on order-k alone measures
    /// against a weaker bar, so a reference that loses to the per-block overlap
    /// codec still clears it: the ONT regression in issue #184, where the frame cost
    /// 4.37 MB to save 1.58 MB and was adopted anyway.
    ///
    /// Returning the plain candidate rather than just its length lets the caller write
    /// the fallback layout without re-coding.
    ///
    /// Coded sequentially: the long-read assemblies never hold their working sets
    /// at once.
    pub(crate) fn into_both(
        self,
        lens: &[u32],
        seq: &[u8],
        params: &Params,
        platform: Platform,
        contenders: Contenders,
    ) -> Result<(Vec<u8>, Vec<u8>, Contenders)> {
        let Self { against, matched } = self;
        let against_len = Some(against.len());
        let candidates = PlainCandidates::encode_with(
            lens,
            seq,
            params,
            platform,
            contenders,
            against_len,
            matched,
        )?;
        // Order-k feeds both sides, so it is cloned once.
        let shared = match candidates.order_k.stream.clone() {
            Some(order_k) => keep_smaller(against, order_k),
            None => against,
        };
        let (plain, contenders) = candidates.into_smallest_and_rest(against_len)?;
        Ok((shared, plain, contenders))
    }
}

/// Code a long-read block both ways: [`SharedProbe::into_both`] from nothing.
pub(crate) fn encode_sequence_stream_shared(
    lens: &[u32],
    seq: &[u8],
    params: &Params,
    platform: Platform,
    reference: &fqxv_lroverlap::Reference,
    contenders: Contenders,
) -> Result<(Vec<u8>, Vec<u8>, Contenders)> {
    SharedProbe::encode(lens, seq, platform, reference, params)?
        .into_both(lens, seq, params, platform, contenders)
}

/// Decode a method-tagged sequence stream back to `(per-read lengths, bases)`.
///
/// `shared_ref` is the archive's whole-file reference frame (present only when the
/// header's `FLAG_GLOBAL_REFERENCE` bit is set). A [`SEQ_METHOD_OVERLAP_REF`] block
/// is coded against it and cannot be decoded without it, so this **fails closed**
/// (`Error::Malformed`) when the method needs the reference but none was supplied.
pub(crate) fn decode_sequence_stream(
    coded: &[u8],
    shared_ref: Option<&fqxv_lroverlap::Reference>,
) -> Result<(Vec<u32>, Vec<u8>)> {
    let (&method, rest) = coded
        .split_first()
        .ok_or(Error::Malformed("empty sequence stream"))?;
    match method {
        // Quality is as long as sequence, so what bounds one bounds the other.
        SEQ_METHOD_ORDERK => Ok(fqxv_seq::decode_bounded(rest, usize::MAX, MAX_BLOCK_QUALS)?),
        SEQ_METHOD_LZMA => Ok(fqxv_seq::lzma::decode(rest)?),
        SEQ_METHOD_OVERLAP => Ok(fqxv_lroverlap::decode(rest)?),
        SEQ_METHOD_TILE => Ok(fqxv_lroverlap::tile_decode(rest)?),
        SEQ_METHOD_MATCH => Ok(fqxv_seq::matchcm::decode(rest)?),
        SEQ_METHOD_GRAPH => Ok(fqxv_seq::graphcm::decode(rest)?),
        SEQ_METHOD_OVERLAP_REF => {
            let reference = shared_ref.ok_or(Error::Malformed(
                "shared-reference sequence block but no reference frame in the archive",
            ))?;
            Ok(fqxv_lroverlap::decode_against(reference, rest)?)
        }
        SEQ_METHOD_SHARED => Err(Error::Malformed(
            "this block's sequence needs the archive's shared reference; use SequenceReader or decode \
             the whole archive",
        )),
        method => Err(Error::UnsupportedMethod {
            stream: "sequence",
            method,
        }),
    }
}

/// Code one non-reorder block: names (tokenizer), sequence (method-tagged), and
/// quality (fqzcomp), each length-prefixed, behind three leading per-stream
/// [`stream_digests`]. Reorder uses the whole-file path instead.
pub(crate) fn compress_block(
    b: &RawBlock,
    params: &Params,
    platform: Platform,
    contenders: Contenders,
    quality: QualityPlan<'_>,
) -> Result<Vec<u8>> {
    let header_refs = b.header_refs();
    // The three streams are independent; code them concurrently so a block's
    // wall time is its slowest stream, not their sum. Nested inside the
    // per-block `par_iter`, these joins simply fill cores left idle when there
    // are fewer blocks than threads (and are near-free when every worker is
    // already busy).
    let (names_c, (seq_c, qual_c)) = rayon::join(
        || params.code_names(&header_refs),
        || {
            rayon::join(
                || encode_sequence_stream(&b.lens, &b.seq, params, platform, contenders),
                // Hand the bases to the quality coder: on long reads it conditions
                // quality on sequence (base + next + homopolymer run); on short
                // reads it ignores them and codes the position context as before.
                // Long-read platforms also request chunked quality coding
                // (`resolve_quality_chunking`), which parallelizes this — the
                // block's dominant — stream on both sides of the codec.
                || {
                    quality.code(b, params.quality_binning, || {
                        fqz_quality(b, params, platform, quality.ctxmix)
                    })
                },
            )
        },
    );
    let (names_c, seq_c, qual_c) = (names_c?, seq_c?, qual_c?);
    assemble_block_payload(b, &names_c, &seq_c, &qual_c, params)
}

/// Code one non-reorder block reusing an already-coded sequence stream: names
/// (tokenizer) and quality (fqzcomp) are coded here, and `precoded_seq` (a
/// method-tagged stream from [`encode_sequence_stream_shared`]) is bundled in
/// as-is. The shared-reference compress path (issue #168) codes the expensive
/// reference-aligned sequence in a first pass and reuses it here, so the sequence
/// is never coded twice.
pub(crate) fn compress_block_with_seq(
    b: &RawBlock,
    params: &Params,
    platform: Platform,
    precoded_seq: &[u8],
    quality: QualityPlan<'_>,
) -> Result<Vec<u8>> {
    let header_refs = b.header_refs();
    let (names_c, qual_c) = rayon::join(
        || params.code_names(&header_refs),
        // The platform resolves the quality-chunking request exactly as in
        // [`compress_block`].
        || {
            quality.code(b, params.quality_binning, || {
                fqz_quality_with_seq(b, params, platform, quality.ctxmix)
            })
        },
    );
    let (names_c, qual_c) = (names_c?, qual_c?);
    assemble_block_payload(b, &names_c, precoded_seq, &qual_c, params)
}

/// Code one non-reorder block reusing already-coded names AND sequence streams:
/// only quality (fqzcomp) is coded here, and the supplied `names_c`/`seq_c` are
/// bundled in as-is. Used by the single-end reorder never-worse gate, which codes
/// each candidate's names+sequence to decide the winner on non-quality size, then
/// codes quality exactly once — for the layout it keeps ([`assemble_block_payload`]
/// makes the result byte-identical to a plain [`compress_block`] pass, since the
/// names/seq bytes and the freshly coded quality are the same).
pub(crate) fn compress_block_with_names_seq(
    b: &RawBlock,
    params: &Params,
    names_c: &[u8],
    seq_c: &[u8],
    quality: QualityPlan<'_>,
) -> Result<Vec<u8>> {
    let qual_c = quality.code(b, params.quality_binning, || {
        fqz_quality_with_names_seq(b, params, quality.ctxmix)
    })?;
    assemble_block_payload(b, names_c, seq_c, &qual_c, params)
}

/// Today's quality stream of a block, as [`compress_block`] codes it. `ctxmix` is
/// whether the header announces mode 7 ([`encode_quality`]).
pub(crate) fn fqz_quality(
    b: &RawBlock,
    params: &Params,
    platform: Platform,
    ctxmix: bool,
) -> fqxv_fqzcomp::Result<Vec<u8>> {
    encode_quality(
        b,
        params,
        !matches!(platform, Platform::Nanopore),
        super::compress::quality_chunking_for(params, platform, b.qual.len()),
        ctxmix,
    )
}

/// Today's quality stream of a block, as [`compress_block_with_seq`] codes it.
pub(crate) fn fqz_quality_with_seq(
    b: &RawBlock,
    params: &Params,
    platform: Platform,
    ctxmix: bool,
) -> fqxv_fqzcomp::Result<Vec<u8>> {
    let chunking = super::compress::quality_chunking_for(params, platform, b.qual.len());
    encode_quality(b, params, true, chunking, ctxmix)
}

/// Today's quality stream of a block, as [`compress_block_with_names_seq`] codes it.
pub(crate) fn fqz_quality_with_names_seq(
    b: &RawBlock,
    params: &Params,
    ctxmix: bool,
) -> fqxv_fqzcomp::Result<Vec<u8>> {
    // Reorder never-worse gate ⇒ short reads (reorder auto-disables above the
    // long-read length threshold), which take `MODE_POS` and never reach the trial.
    encode_quality(b, params, true, None, ctxmix)
}

/// Code a block's quality stream, by sequence where the reads are long.
/// `quality_ctxmix` is whether the header announces mode 7
/// ([`crate::feature::QUALITY_CTXMIX`]); without it, long reads get the older modes.
fn encode_quality(
    b: &RawBlock,
    params: &Params,
    try_quantizer: bool,
    chunking: Option<fqxv_fqzcomp::QualityChunking>,
    quality_ctxmix: bool,
) -> fqxv_fqzcomp::Result<Vec<u8>> {
    let encode = if quality_ctxmix {
        fqxv_fqzcomp::encode_seq_chunked
    } else {
        fqxv_fqzcomp::encode_seq_chunked_binmix
    };
    let coded = encode(
        &b.lens,
        &b.qual,
        &b.seq,
        params.quality_binning,
        try_quantizer,
        chunking,
    )?;
    Ok(lens_left_out(coded, &b.lens, params.coded_lens))
}

/// A quality stream of a block whose sequence stream has its reads in the same order:
/// without their lengths, if `coded_lens` ([`Params::coded_lens`]) says so.
pub(crate) fn lens_left_out(coded: Vec<u8>, lens: &[u32], coded_lens: Option<u8>) -> Vec<u8> {
    match coded_lens {
        Some(1..) => fqxv_fqzcomp::recode_lens(coded, lens, LensForm::Elsewhere),
        _ => coded,
    }
}

/// Whether a block of these reads will have its quality coded in mode 7.
pub(crate) fn takes_ctxmix(lens: impl IntoIterator<Item = u32>) -> bool {
    let (reads, bases) = lens
        .into_iter()
        .fold((0, 0), |(n, sum), l| (n + 1, sum + l as usize));
    fqxv_fqzcomp::selects_sequence_model(reads, bases)
}

/// Assemble a block payload from its three already-coded streams: prepend the
/// per-stream decoded-content digests and `n_reads`, then each length-prefixed
/// stream. Shared by the plain ([`compress_block`]) and shared-reference
/// ([`compress_block_shared`]) block builders, which differ only in how they code
/// the sequence stream.
pub(crate) fn assemble_block_payload(
    b: &RawBlock,
    names_c: &[u8],
    seq_c: &[u8],
    qual_c: &[u8],
    params: &Params,
) -> Result<Vec<u8>> {
    let digests = content_digests(b, params);
    join_block_payload(&digests, b.n_reads(), names_c, seq_c, qual_c)
}

/// The digests of what `b` will decode to.
pub(crate) fn content_digests(b: &RawBlock, params: &Params) -> StreamDigests {
    // End-to-end round-trip check: digest the block's decoded content (post-binning
    // quality, so lossy archives verify against what they emit) and store it at the
    // head of the payload. Lossless is the common case and borrows without a copy.
    let binned: Cow<[u8]> = match params.quality_binning {
        QualityBinning::Lossless => Cow::Borrowed(&b.qual),
        binning => Cow::Owned(b.qual.iter().map(|&q| binning.apply(q)).collect()),
    };
    stream_digests(
        b.n_reads(),
        b.header_refs().into_iter(),
        &b.lens,
        &b.seq,
        &binned,
    )
}

/// Lay out a block payload.
pub(crate) fn join_block_payload(
    digests: &StreamDigests,
    n_reads: usize,
    names_c: &[u8],
    seq_c: &[u8],
    qual_c: &[u8],
) -> Result<Vec<u8>> {
    let mut out =
        Vec::with_capacity(STREAM_DIGESTS_LEN + 16 + names_c.len() + seq_c.len() + qual_c.len());
    out.extend_from_slice(&digests.names.to_le_bytes());
    out.extend_from_slice(&digests.seq.to_le_bytes());
    out.extend_from_slice(&digests.qual.to_le_bytes());
    out.extend_from_slice(&(n_reads as u32).to_le_bytes());
    for stream in [names_c, seq_c, qual_c] {
        // Stream lengths are stored as u32. The MAX_BLOCK_SEQ_BYTES row-group
        // budget keeps every compressed stream well under this, but guard the
        // cast so a future budget change can never silently truncate a length
        // and misframe the block on decode.
        let len = u32::try_from(stream.len())
            .map_err(|_| Error::Malformed("compressed stream exceeds u32 length"))?;
        out.extend_from_slice(&len.to_le_bytes());
        out.extend_from_slice(stream);
    }
    Ok(out)
}

/// A block as [`decode_ordered`] hands it on: still sealed, unless its cost had to be
/// estimated before it could be dispatched.
pub(crate) struct Fetched<'c> {
    bytes: Vec<u8>,
    /// The key and the ordinal to open `bytes` with, while they are sealed.
    seal: Option<(&'c fqxv_crypt::ArchiveCipher, u64)>,
}

impl Fetched<'_> {
    /// The block's payload.
    pub(crate) fn open(self) -> Result<Vec<u8>> {
        match self.seal {
            Some((c, index)) => Ok(c.open_block(index, &self.bytes)?),
            None => Ok(self.bytes),
        }
    }
}

/// Streaming ordered decode pipeline shared by every plain-layout decoder.
///
/// Mirrors the compress side's `drive`: blocks are read serially from `r` on the
/// calling thread, handed to `pool` for decoding, and their results are handed
/// to `sink` strictly in block order on the calling thread. At most one block a
/// thread is in flight (read, decoding, or decoded and waiting for the sink), and
/// fewer if the largest long-read block so far says that `budget` holds fewer. So
/// resident decoded text is bounded by that rather than a whole batch, and the sink's writes overlap the decoding of the following blocks
/// instead of idling every worker.
///
/// `prep(index, block)` runs serially on the calling thread, in block order (the
/// place for anything order-dependent, e.g. record-index bases); `decode` runs on
/// the pool and is where per-block work belongs, including [`Fetched::open`], which
/// decrypts under `cipher`. `index` is the 0-based ordinal [`write_block`] sealed the
/// block under.
///
/// The estimate of what a block takes reads its streams. So while `budget` could still
/// lower the blocks in flight, a sealed block is opened on the calling thread instead.
///
/// A read error is reported only after every block read before it has been
/// decoded and delivered to `sink`. A decode or sink error returns immediately;
/// blocks already in flight finish and are dropped.
pub(crate) fn decode_ordered<'c, R, P, T, Pr, D, S>(
    r: &mut R,
    pool: &rayon::ThreadPool,
    budget: Budget,
    cipher: Option<&'c fqxv_crypt::ArchiveCipher>,
    mut prep: Pr,
    decode: D,
    sink: S,
) -> Result<()>
where
    R: Read,
    P: Send,
    T: Send,
    Pr: FnMut(u64, Fetched<'c>) -> Result<P>,
    D: Fn(P) -> Result<T> + Sync,
    S: FnMut(T) -> Result<()>,
{
    let mut index = 0u64;
    let threads = pool.current_num_threads().max(1);
    let cap = std::cell::Cell::new(threads);
    let next = || {
        let Some(raw) = read_block(r, index)? else {
            return Ok(None);
        };
        let mut block = Fetched {
            bytes: raw,
            seal: cipher.map(|c| (c, index)),
        };
        // One block in flight is the least there is, so there is nothing left to learn.
        if budget.is_limited() && cap.get() > 1 {
            block = Fetched {
                bytes: block.open()?,
                seal: None,
            };
            cap.set(budget.blocks_to_decode(&block.bytes, cap.get(), threads));
        }
        let p = prep(index, block)?;
        index += 1;
        Ok(Some(p))
    };
    map_ordered(pool, || cap.get(), next, decode, sink)
}

/// Pull items from `next` until it returns `None`, run `work` on them on `pool`, and
/// hand the results to `sink` in order. `next` and `sink` run on the calling thread,
/// and at most `cap()` items are in flight, which is asked again for each. This is the pipeline behind
/// [`decode_ordered`], which documents how errors are ordered.
pub(crate) fn map_ordered<P, T, N, W, S>(
    pool: &rayon::ThreadPool,
    cap: impl Fn() -> usize,
    mut next: N,
    work: W,
    sink: S,
) -> Result<()>
where
    P: Send,
    T: Send,
    N: FnMut() -> Result<Option<P>>,
    W: Fn(P) -> Result<T> + Sync,
    S: FnMut(T) -> Result<()>,
{
    let work = &work;
    in_order(
        pool,
        cap,
        |scope| {
            let Some(p) = next()? else {
                return Ok(None);
            };
            let (tx, rx) = mpsc::sync_channel(1);
            scope.spawn(move |_| {
                let _ = tx.send(work(p));
            });
            Ok(Some(rx))
        },
        sink,
    )
}

/// Have the threads of `pool` do what is in `queue`, beside what else the pool is given,
/// until `lead` returns. That runs on the calling thread. What is in the queue then is
/// dropped.
///
/// As a job of the pool, an item would end up on top of others: a worker waiting for the
/// other half of a step takes up any job it finds, and the step then waits for all of an
/// item, with all that waits for the step. So the items are not jobs of the pool. Each
/// of its workers takes them from the queue, and only when it is in the middle of nothing.
/// It sees to the pool's jobs first, and while the queue has nothing for it.
///
/// The pool must be idle when this is called.
pub(crate) fn work_beside<P: Send, R>(
    pool: &rayon::ThreadPool,
    queue: &WorkQueue<P>,
    work: impl Fn(P) + Sync,
    lead: impl FnOnce() -> R,
) -> Result<R> {
    // Its thread only ever sleeps, waiting for items on behalf of the workers. A worker
    // waiting for another pool goes on with the jobs of its own.
    let waiting = build_pool(1)?;
    let started = std::sync::Barrier::new(pool.current_num_threads() + 1);
    Ok(pool.in_place_scope(|scope| {
        scope.spawn_broadcast(|_, _| {
            started.wait();
            loop {
                while let Some(rayon::Yield::Executed) = rayon::yield_now() {}
                if let Some((item, _busy)) = queue.pop() {
                    work(item);
                } else if !waiting.install(|| queue.wait()) {
                    break;
                }
            }
        });
        // A worker that met its broadcast inside some later job would never leave that.
        started.wait();
        let _close = CloseOnDrop(queue);
        lead()
    }))
}

/// Items waiting for a thread to take them, by rank. Those of a lower rank go first, and
/// within a rank those that came first.
pub(crate) struct WorkQueue<P> {
    state: Mutex<Queued<P>>,
    changed: Condvar,
    /// Items of each rank that threads may be busy with at once.
    most: Vec<usize>,
}

struct Queued<P> {
    ranks: Vec<VecDeque<P>>,
    /// Items of each rank being worked on.
    busy: Vec<usize>,
    /// Whether no more will come.
    closed: bool,
}

impl<P> Queued<P> {
    /// The rank of the item to take next, if there is one.
    fn next(&self, most: &[usize]) -> Option<usize> {
        (0..most.len()).find(|&r| !self.ranks[r].is_empty() && self.busy[r] < most[r])
    }
}

/// Counts an item as being worked on.
struct Busy<'a, P>(&'a WorkQueue<P>, usize);

impl<P> Drop for Busy<'_, P> {
    fn drop(&mut self) {
        self.0.lock().busy[self.1] -= 1;
        self.0.changed.notify_all();
    }
}

impl<P> WorkQueue<P> {
    /// With a rank for each of `most`.
    pub(crate) fn new(most: Vec<usize>) -> Self {
        WorkQueue {
            state: Mutex::new(Queued {
                ranks: most.iter().map(|_| VecDeque::new()).collect(),
                busy: vec![0; most.len()],
                closed: false,
            }),
            changed: Condvar::new(),
            most,
        }
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, Queued<P>> {
        self.state.lock().expect("no panic while held")
    }

    /// Add an item, which is dropped if the queue has closed.
    pub(crate) fn push(&self, rank: usize, item: P) {
        let mut state = self.lock();
        if !state.closed {
            state.ranks[rank].push_back(item);
            drop(state);
            self.changed.notify_all();
        }
    }

    fn pop(&self) -> Option<(P, Busy<'_, P>)> {
        let mut state = self.lock();
        let rank = state.next(&self.most)?;
        let item = state.ranks[rank].pop_front()?;
        state.busy[rank] += 1;
        Some((item, Busy(self, rank)))
    }

    /// Wait until there is an item, which someone else may take first. `false` if there
    /// will be none.
    fn wait(&self) -> bool {
        let idle = |s: &mut Queued<P>| s.next(&self.most).is_none() && !s.closed;
        let state = self.changed.wait_while(self.lock(), idle);
        !state.expect("no panic while held").closed
    }

    /// Wait until every item has been worked on.
    pub(crate) fn wait_empty(&self) {
        let left = |s: &mut Queued<P>| {
            s.ranks.iter().any(|r| !r.is_empty()) || s.busy.iter().any(|&n| n > 0)
        };
        drop(self.changed.wait_while(self.lock(), left));
    }
}

/// Ends the queue, dropping what is left in it.
struct CloseOnDrop<'a, P>(&'a WorkQueue<P>);

impl<P> Drop for CloseOnDrop<'_, P> {
    fn drop(&mut self) {
        let mut state = self.0.lock();
        state.closed = true;
        let left = std::mem::take(&mut state.ranks);
        state.ranks = left.iter().map(|_| VecDeque::new()).collect();
        // The items may have something to say to other threads as they go.
        drop(state);
        drop(left);
        self.0.changed.notify_all();
    }
}

/// The ordering half of [`map_ordered`]: `start` begins the next item and returns where
/// its result will arrive, or `None` after the last.
pub(crate) fn in_order<'s, T, N, S>(
    pool: &rayon::ThreadPool,
    cap: impl Fn() -> usize,
    mut start: N,
    mut sink: S,
) -> Result<()>
where
    N: FnMut(&rayon::Scope<'s>) -> Result<Option<mpsc::Receiver<Result<T>>>>,
    S: FnMut(T) -> Result<()>,
{
    pool.in_place_scope(|scope| {
        let mut inflight: VecDeque<mpsc::Receiver<Result<T>>> = VecDeque::new();
        let mut next_err: Option<Error> = None;
        let mut done = false;
        loop {
            while !done && inflight.len() < cap().max(1) {
                match start(scope) {
                    Ok(Some(rx)) => inflight.push_back(rx),
                    Ok(None) => done = true,
                    Err(e) => {
                        next_err = Some(e);
                        done = true;
                    }
                }
            }
            let Some(rx) = inflight.pop_front() else {
                break;
            };
            let out = rx
                .recv()
                .map_err(|_| Error::Malformed("block worker terminated"))??;
            sink(out)?;
        }
        next_err.map_or(Ok(()), Err)
    })
}

/// Locate a block's three coded streams (names, sequence, quality) as absolute
/// `(offset, len, crc32c)` triples, given the payload bytes and the block frame's
/// absolute offset. Used to build the footer's per-stream projection index.
///
/// The payload is `[24 digests][4 n_reads] ([4 len][bytes])×3`, so each stream's
/// coded bytes start right after its length prefix; the returned offset is
/// absolute (past the frame head), and the CRC is over exactly those `len` bytes —
/// the same slice a remote client fetches, so it can verify a projected stream the
/// decoded-content digests can't cover.
pub(crate) fn payload_stream_locs(payload: &[u8], block_offset: u64) -> Result<[StreamLoc; 3]> {
    let base = block_offset + FRAME_HEAD_LEN as u64;
    let mut c = Cursor::new(payload);
    for _ in 0..3 {
        c.u64()?; // per-stream content digests (names, sequence, quality)
    }
    c.u32()?; // n_reads
    let mut locs = [StreamLoc::default(); 3];
    for loc in &mut locs {
        let len = c.u32()?;
        let off_in_payload = c.pos();
        let bytes = c.take(len as usize)?;
        *loc = StreamLoc {
            offset: base + off_in_payload as u64,
            len,
            crc: crc32c(bytes),
        };
    }
    Ok(locs)
}

/// The most quality a stream in a block may declare. Writers close a block at
/// [`GRAPH_BLOCK_SEQ_BYTES`](super::compress::GRAPH_BLOCK_SEQ_BYTES) of sequence at
/// most, and may run past it by the spot that crosses the line; twice the budget leaves
/// that room.
const MAX_BLOCK_QUALS: usize = 2 * super::compress::GRAPH_BLOCK_SEQ_BYTES;
const _: () = assert!(MAX_BLOCK_QUALS > super::compress::GRAPH_BLOCK_MOST_SEQ_BYTES);

/// Decode a block's quality stream, given its bases if the stream is conditioned
/// on them (`&[]` otherwise), and the read lengths of the sequence stream if the
/// quality stream stores none (`None` otherwise: [`fqxv_fqzcomp::lens_elsewhere`]).
pub(crate) fn decode_block_quality(
    qual: &[u8],
    seq: &[u8],
    lens: Option<&[u32]>,
) -> fqxv_fqzcomp::Result<(Vec<u32>, Vec<u8>)> {
    fqxv_fqzcomp::decode_with_lens(qual, seq, lens, MAX_BLOCK_QUALS)
}

/// Decoded block streams: (n_reads, names, per-read lengths, sequence, quality).
pub(crate) type BlockParts = (usize, Vec<Vec<u8>>, Vec<u32>, Vec<u8>, Vec<u8>);

/// What an archive keeps outside its blocks for them to be decoded against. Read
/// once, after the header, and handed to every block's decode.
#[derive(Clone, Copy, Default)]
pub(crate) struct Shared<'a> {
    /// The whole-file reference frame, for [`SEQ_METHOD_OVERLAP_REF`] blocks (issue
    /// #168); `None` for archives without one, which never contain such blocks.
    pub(crate) reference: Option<&'a fqxv_lroverlap::Reference>,
    /// The quality table, for quality streams coded from it
    /// ([`crate::feature::STATIC_QUALITY`]); `None` for archives without one.
    pub(crate) quality: Option<&'a QualityTable>,
}

impl<'a> Shared<'a> {
    /// What the frames just read hold.
    pub(crate) fn new(
        reference: Option<&'a fqxv_lroverlap::Reference>,
        quality: Option<&'a QualityTable>,
    ) -> Self {
        Shared { reference, quality }
    }
}

/// Decode a block's streams and slice out each read's (name, seq, qual).
///
/// `shared` is what the archive keeps outside its blocks: the whole-file reference
/// frame, threaded through to the sequence decoder, and the quality table.
pub(crate) fn decode_block_parts(buf: &[u8], shared: Shared<'_>) -> Result<BlockParts> {
    decode_block_parts_select(buf, shared, StreamSelection::ALL)
}

/// Selection-aware core of [`decode_block_parts`]: decode only the streams
/// `sel` asks for, *skipping* — never entropy-decoding — the rest. The per-stream
/// length prefixes let a deselected stream be sliced past for free; the range
/// coders are ~all of decode compute, so skipping a stream saves its full
/// decode cost (see the `stream_select` module docs for measured numbers).
///
/// The one cross-stream dependency: a sequence-conditioned quality stream (long
/// reads, [`fqxv_fqzcomp::needs_sequence`]) cannot decode without the bases, and
/// neither can one coded from the archive's quality table ([`is_static`]), which
/// needs the read lengths as well. Selecting quality there also decodes the
/// sequence stream internally (the minimum extra work; it is still returned empty
/// unless selected).
///
/// Integrity: each *decoded* stream is verified against its stored content
/// digest exactly as in a full decode; a skipped stream's digest cannot be
/// checked (its content is never reconstructed), though its stored bytes remain
/// covered by the block frame's CRC, which the caller has already verified.
///
/// In the returned [`BlockParts`], deselected fields are empty; `lens` is the
/// per-read lengths whenever sequence or quality was decoded (they share it),
/// and empty otherwise.
pub(crate) fn decode_block_parts_select(
    buf: &[u8],
    shared: Shared<'_>,
    sel: StreamSelection,
) -> Result<BlockParts> {
    let shared_ref = shared.reference;
    // Slice out the three compressed streams (cheap, sequential), then decode
    // them concurrently — same rationale as the encode side.
    let view = BlockView::parse(buf)?;
    let (names_s, seq_s, qual_s) = (view.names, view.seq, view.qual);
    // A sequence-conditioned quality stream (long reads) must see the decoded
    // bases, so decode the sequence first and feed it in. Short-read quality is
    // sequence-blind, so keep decoding the two streams in parallel — the common
    // case pays nothing for this. Peek the quality header to tell them apart.
    // A stream coded from the quality table takes the lengths from the sequence
    // stream too: it stores none of its own.
    let from_table = is_static(qual_s);
    let seq_first = from_table || fqxv_fqzcomp::needs_sequence(qual_s);
    let want_qual = sel.quality;
    let want_seq = sel.sequence || (want_qual && seq_first);
    let decode_seq = || {
        if want_seq {
            decode_sequence_stream(seq_s, shared_ref)
        } else {
            Ok((Vec::new(), Vec::new()))
        }
    };
    let decode_names = || {
        if sel.names {
            fqxv_tokenizer::decode(names_s)
        } else {
            Ok(Vec::new())
        }
    };
    // The thread that has the block decodes its longest stream, sequence, itself and
    // leaves the others to be stolen. If it did the names instead, it would be done at
    // once and, waiting for the rest, take up another whole block on top of this one,
    // which would hold this one's output back until that was decoded too.
    let ((seq_r, qual_r), names) = if want_qual && seq_first {
        rayon::join(
            || {
                let seq_r = decode_seq();
                let qual_r = match &seq_r {
                    Ok((lens, seq)) if from_table => {
                        decode_static(qual_s, shared.quality, lens, seq).map(|q| (lens.clone(), q))
                    }
                    Ok((lens, seq)) => {
                        decode_block_quality(qual_s, seq, Some(lens)).map_err(Error::from)
                    }
                    // Sequence decode failed; the block errors on `seq_r?` below,
                    // before this is looked at.
                    Err(_) => Ok((Vec::new(), Vec::new())),
                };
                (seq_r, qual_r)
            },
            decode_names,
        )
    } else {
        let (seq_r, (qual_r, names)) = rayon::join(decode_seq, || {
            rayon::join(
                || {
                    if want_qual {
                        decode_block_quality(qual_s, &[], None).map_err(Error::from)
                    } else {
                        Ok((Vec::new(), Vec::new()))
                    }
                },
                decode_names,
            )
        });
        ((seq_r, qual_r), names)
    };
    view.finish(sel, want_seq, names?, seq_r?, qual_r?)
}

/// A block payload's fields, its streams still coded.
pub(crate) struct BlockView<'a> {
    expected: StreamDigests,
    pub(crate) n_reads: usize,
    pub(crate) names: &'a [u8],
    pub(crate) seq: &'a [u8],
    pub(crate) qual: &'a [u8],
}

impl<'a> BlockView<'a> {
    pub(crate) fn parse(buf: &'a [u8]) -> Result<Self> {
        let mut c = Cursor::new(buf);
        let view = BlockView {
            expected: StreamDigests {
                names: c.u64()?,
                seq: c.u64()?,
                qual: c.u64()?,
            },
            n_reads: c.u32()? as usize,
            names: c.slice_u32()?,
            seq: c.slice_u32()?,
            qual: c.slice_u32()?,
        };
        // The stream count is a constant here, not a field on disk, so a payload
        // carrying a fourth stream would decode its first three and drop the rest
        // without a word — the content digests cover only the streams we did
        // read, so they would confirm a correct-looking decode of an archive we had
        // silently thrown data out of. Refuse instead: within format major 1 the
        // payload is exactly three streams, and any writer adding a fourth must set a
        // `required_features` bit so an older reader stops at the header.
        if !c.rest().is_empty() {
            return Err(Error::Malformed(
                "block payload has trailing bytes after the three streams",
            ));
        }
        Ok(view)
    }

    /// Check the decoded streams against the digests and hand over what `sel` asked
    /// for. `want_seq` says whether the sequence was decoded, which quality may need
    /// even if `sel` does not; a stream that was not decoded is empty.
    pub(crate) fn finish(
        &self,
        sel: StreamSelection,
        want_seq: bool,
        names: Vec<Vec<u8>>,
        (seq_lens, seq): (Vec<u32>, Vec<u8>),
        (qual_lens, qual): (Vec<u32>, Vec<u8>),
    ) -> Result<BlockParts> {
        let (expected, n_reads, want_qual) = (&self.expected, self.n_reads, sel.quality);
        // Per-read lengths: the sequence stream's when it was decoded, else the
        // quality stream's (identical by construction — both are the read lengths);
        // empty when neither stream was decoded.
        let lens = if want_seq { seq_lens } else { qual_lens };
        if (sel.names && names.len() != n_reads)
            || ((want_seq || want_qual) && lens.len() != n_reads)
        {
            return Err(Error::Malformed("block stream length disagreement"));
        }
        // With no stream decoded nothing above has checked the count, and the caller
        // makes that many records. The names stream has a token count for each read.
        if !(sel.names || want_seq || want_qual)
            && (n_reads > fqxv_bytes::MAX_LENS || fqxv_tokenizer::count(self.names)? != n_reads)
        {
            return Err(Error::Malformed(
                "block read count disagrees with its names",
            ));
        }
        // End-to-end check: each reconstructed stream must digest to the value the
        // encoder stored. A mismatch here (with the frame CRC intact) means a codec
        // decoded valid bytes into wrong output — the failure mode CRC cannot see —
        // and the per-stream digests name which stream regressed. Only decoded
        // streams can be checked; a skipped stream's digest inputs don't exist.
        let got = stream_digests(n_reads, names.iter().map(Vec::as_slice), &lens, &seq, &qual);
        for (decoded, ok, what) in [
            (sel.names, got.names == expected.names, "block names digest"),
            (want_seq, got.seq == expected.seq, "block sequence digest"),
            (want_qual, got.qual == expected.qual, "block quality digest"),
        ] {
            if decoded && !ok {
                return Err(Error::Corrupt {
                    what: what.to_string(),
                });
            }
        }
        // A sequence decoded only as the quality conditioner is not part of the
        // caller's selection: return it empty, as promised.
        let seq = if sel.sequence { seq } else { Vec::new() };
        Ok((n_reads, names, lens, seq, qual))
    }
}

pub(crate) fn write_record(out: &mut Vec<u8>, name: &[u8], seq: &[u8], qual: &[u8]) {
    out.push(b'@');
    out.extend_from_slice(name);
    out.push(b'\n');
    out.extend_from_slice(seq);
    out.extend_from_slice(b"\n+\n");
    out.extend_from_slice(qual);
    out.push(b'\n');
}

pub(crate) fn decode_block(buf: &[u8], shared: Shared<'_>) -> Result<(u64, Vec<u8>)> {
    fastq_of(decode_block_parts(buf, shared)?, Vec::new())
}

/// Buffers of text that has been written, for the text of later blocks. A block's text
/// takes hundreds of megabytes; giving that back and asking for it again costs the
/// thread that writes, which everything waits for in the end, as well as the pool.
#[derive(Default)]
pub(crate) struct UsedText(std::sync::Mutex<Vec<Vec<u8>>>);

impl UsedText {
    /// Most buffers kept.
    const MAX: usize = 4;

    pub(crate) fn take(&self) -> Vec<u8> {
        self.0
            .lock()
            .map_or(None, |mut b| b.pop())
            .unwrap_or_default()
    }

    pub(crate) fn give(&self, mut buf: Vec<u8>) {
        buf.clear();
        if let Ok(mut all) = self.0.lock()
            && all.len() < Self::MAX
        {
            all.push(buf);
        }
    }
}

/// A decoded block as FASTQ text, in the memory of `out`, and its read count.
pub(crate) fn fastq_of(
    (n_reads, names, lens, seq, qual): BlockParts,
    mut out: Vec<u8>,
) -> Result<(u64, Vec<u8>)> {
    out.reserve(seq.len() * 2 + qual.len());
    let reads = read_slices(n_reads, &lens, &seq, &qual, StreamSelection::ALL);
    for (name, read) in names.iter().zip(reads) {
        let (s, q) = read?;
        write_record(&mut out, name, s, q);
    }
    Ok((n_reads as u64, out))
}

/// The `(sequence, quality)` of each read of a decoded block, empty for a stream that
/// `sel` leaves out. Lengths that overrun a stream are an error, not a panic.
pub(crate) fn read_slices<'a>(
    n_reads: usize,
    lens: &'a [u32],
    seq: &'a [u8],
    qual: &'a [u8],
    sel: StreamSelection,
) -> impl Iterator<Item = Result<(&'a [u8], &'a [u8])>> {
    let mut off = 0usize;
    (0..n_reads).map(move |i| {
        // Without sequence and quality there are no lengths either.
        let len = lens.get(i).map_or(0, |&l| l as usize);
        let end = off
            .checked_add(len)
            .ok_or(Error::Malformed("read length overflow"))?;
        let s = match sel.sequence {
            true => seq.get(off..end).ok_or(Error::Malformed(
                "sequence shorter than declared read lengths",
            ))?,
            false => &[],
        };
        let q = match sel.quality {
            true => qual.get(off..end).ok_or(Error::Malformed(
                "quality shorter than declared read lengths",
            ))?,
            false => &[],
        };
        off = end;
        Ok((s, q))
    })
}

/// Split a decoded grouped block into `g` FASTQ buffers, from `text`, by local read index
/// mod `g`.
///
/// De-interleaving is a block-local `i % g`, which is correct only because every
/// block holds whole spots and starts on member 0 (enforced at encode by
/// [`block_ranges`] and the streaming loop). That invariant is not otherwise
/// recorded on disk, so a block whose read count is not a multiple of `g` — a
/// regression in the block splitter, or a crafted archive — would silently
/// misroute the trailing partial spot and shift every following block's members.
/// Reject it here so the failure is loud and localized rather than wrong output.
pub(crate) fn split_fastq_of(
    (n_reads, names, lens, seq, qual): BlockParts,
    g: usize,
    text: impl Fn() -> Vec<u8>,
) -> Result<(u64, Vec<Vec<u8>>)> {
    if !n_reads.is_multiple_of(g) {
        return Err(Error::Malformed(
            "grouped block read count is not a multiple of the group size",
        ));
    }
    let mut outs: Vec<Vec<u8>> = (0..g).map(|_| text()).collect();
    let reads = read_slices(n_reads, &lens, &seq, &qual, StreamSelection::ALL);
    for (i, (name, read)) in names.iter().zip(reads).enumerate() {
        let (s, q) = read?;
        write_record(&mut outs[i % g], name, s, q);
    }
    Ok((n_reads as u64, outs))
}

/// Read one framed, CRC-checked block, or `None` at the terminator.
/// `index` names the block in any corruption error.
///
/// The frame is `[4 BLOCK_MAGIC][8 payload_len][4 crc32c(payload)][payload]`. A
/// zero-length block (magic + `len == 0`) is the terminator that separates the
/// block region from the footer, so a streaming (non-seekable) decoder stops here
/// without reading into the footer; [`check_end`] reads that once all blocks are
/// decoded. Input that ends before the terminator is [`Error::Truncated`]. The CRC is verified before the payload is handed to the entropy
/// decoders so corruption surfaces as a clean [`Error::Corrupt`] rather than
/// garbage output.
pub(crate) fn read_block<R: Read>(r: &mut R, index: u64) -> Result<Option<Vec<u8>>> {
    let mut magic = [0u8; BLOCK_MAGIC.len()];
    match r.read_exact(&mut magic) {
        Ok(()) => {}
        // The terminator never came.
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Err(Error::Truncated),
        Err(e) => return Err(e.into()),
    }
    if magic != BLOCK_MAGIC {
        return Err(Error::Corrupt {
            what: format!("block {index} (bad sync marker)"),
        });
    }
    read_block_body(r, index)
}

/// [`read_block`] past the sync marker.
pub(crate) fn read_block_body<R: Read>(r: &mut R, index: u64) -> Result<Option<Vec<u8>>> {
    let mut len = [0u8; 8];
    r.read_exact(&mut len).map_err(|_| Error::Truncated)?;
    let len = u64::from_le_bytes(len);
    if len == 0 {
        return Ok(None);
    }
    if len > MAX_BLOCK_PAYLOAD {
        return Err(Error::Malformed("block payload length exceeds the maximum"));
    }
    let mut crc = [0u8; CRC_LEN];
    r.read_exact(&mut crc).map_err(|_| Error::Truncated)?;
    let expected = u32::from_le_bytes(crc);
    // Read incrementally rather than `resize(len, 0)` + `read_exact`: `len` is
    // capped above, but a truncated stream claiming the full cap would still
    // zero-fill 2 GB up front before the short read is discovered (#142). `take`
    // bounds the read to the claim, so only the bytes actually present are
    // allocated; a short read surfaces as `Truncated`.
    let mut buf = Vec::new();
    let got = r
        .by_ref()
        .take(len)
        .read_to_end(&mut buf)
        .map_err(|_| Error::Truncated)?;
    if got as u64 != len {
        return Err(Error::Truncated);
    }
    if !crc_holds(crc32c(&buf), expected) {
        return Err(Error::Corrupt {
            what: format!("block {index}"),
        });
    }
    Ok(Some(buf))
}
