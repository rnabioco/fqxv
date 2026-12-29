//! Globally-clustered (SPRING-style) reorder layout: encode and decode.

use super::decompress::write_fastq;
use super::*;
use rayon::prelude::*;
use tracing::info;

/// Mean read length (bp) above which globally-clustered reorder is skipped. On
/// long-read data (nanopore/PacBio, ~10-14 kb reads) reorder yields no ratio
/// gain — the non-reorder deep-context path is actually *smaller* — for roughly
/// 10x the compress time and 6x the peak memory. Illumina reads are <= ~300 bp,
/// so this threshold cleanly separates the two regimes. See [`is_long_read`].
pub(crate) const REORDER_MAX_MEAN_LEN: u64 = 500;
/// Minimizer length for clustering in reorder mode.
pub(crate) const REORDER_K: usize = 15;
/// Reads per block in whole-file (global-cluster) reorder mode. Moderate, so the
/// sequence and name/quality blocks fan out across cores. Clustering is global,
/// so block size no longer trades against ratio — only parallelism and the
/// per-block model reset (cheap, since clustered duplicates collapse to MATCH).
pub(crate) const REORDER_BLOCK_READS: usize = 1 << 18;
/// Windows the global assembly is split into for parallel building. Fixed (never
/// derived from the thread count) so the reference is byte-identical regardless of
/// `--threads`. Enough to saturate a many-core node; cross-window dedup lost to
/// the split is recovered by the overlap-merge that follows.
pub(crate) const ASSEMBLY_WINDOWS: usize = 8;

/// Buffer every record of a single (possibly interleaved) FASTQ stream into one
/// [`RawBlock`], preserving input order. Used by the reorder path, which needs the
/// whole file resident before it can cluster globally.
pub(crate) fn buffer_records(buf: &[u8]) -> Result<RawBlock> {
    let mut all = RawBlock::default();
    let mut r: &[u8] = buf;
    let (mut def, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    while read_raw_record(&mut r, &mut def, &mut seq, &mut qual)? {
        all.push_raw(&def, &seq, &qual);
    }
    Ok(all)
}

/// Mean of a read-length sample (the first `sample` reads is plenty to tell
/// ~14 kb long reads from ~150 bp short reads). Zero for an empty block.
pub(crate) fn mean_read_len(lens: &[u32]) -> u64 {
    if lens.is_empty() {
        return 0;
    }
    let sample = lens.len().min(256);
    let sum: u64 = lens[..sample].iter().map(|&l| u64::from(l)).sum();
    sum / sample as u64
}

/// True when the data is long-read (mean length over [`REORDER_MAX_MEAN_LEN`]),
/// for which the globally-clustered reorder layout is skipped in favour of the
/// non-reorder deep-context path.
pub(crate) fn is_long_read(lens: &[u32]) -> bool {
    mean_read_len(lens) > REORDER_MAX_MEAN_LEN
}

/// Serialize a buffered block back to interleaved FASTQ, so a reorder-path block
/// can be handed to the non-reorder encoder ([`compress_buffered`]) unchanged.
/// Record order (hence any mate interleaving) is preserved.
pub(crate) fn serialize_block(all: &RawBlock) -> Vec<u8> {
    let mut buf = Vec::with_capacity(
        all.seq.len() + all.qual.len() + all.header_buf.len() + all.n_reads() * 4,
    );
    let mut off = 0usize;
    for i in 0..all.n_reads() {
        let l = all.lens[i] as usize;
        write_record(
            &mut buf,
            all.header(i),
            &all.seq[off..off + l],
            &all.qual[off..off + l],
        );
        off += l;
    }
    buf
}

/// Buffer a single reader and hand off to `encode_reordered` (single-end when
/// `group_size == 1`, or an already-interleaved stream for `group_size > 1`).
pub(crate) fn compress_reordered_whole<R: Read + Send, W: Write>(
    reader: R,
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    // Buffer every read; input order is preserved, so an interleaved stream stays
    // interleaved and the permutation can restore that spot order on decode.
    let mut all = RawBlock::default();
    let mut br = BufReader::new(reader);
    let (mut def, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    while read_raw_record(&mut br, &mut def, &mut seq, &mut qual)? {
        all.push_raw(&def, &seq, &qual);
    }
    encode_reordered(all, writer, params, group_size)
}

/// Force the clustered reorder layout, bypassing the never-worse gate in
/// [`encode_reordered`]. For tests that exercise the clustered layout's own
/// machinery (its header CRC, output digest, quick-verify fallback, paired split):
/// on the small exact-duplicate fixtures those tests use, the gate legitimately
/// picks the plain layout, so a gated `compress` no longer guarantees a clustered
/// archive. This does, without loosening the production gate.
#[cfg(test)]
pub(crate) fn compress_clustered_forced<R: Read + Send, W: Write>(
    reader: R,
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    let mut all = RawBlock::default();
    let mut br = BufReader::new(reader);
    let (mut def, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    while read_raw_record(&mut br, &mut def, &mut seq, &mut qual)? {
        all.push_raw(&def, &seq, &qual);
    }
    encode_reordered_clustered(all, writer, params, group_size)
}

/// Why encryption and [`Params::reorder`] are refused together.
pub(crate) const NO_ENCRYPTED_REORDER: &str = "encryption is not supported with read reordering (--order any/shuffle) \
     in this release; use --order preserve (the default)";

/// Whole-file reorder entry point. Adapts to the input: long reads skip reorder
/// (the deep-context path wins for far less cost), and short reads are coded both
/// clustered and plain with the smaller kept, so `--order any`/`--max` is never a
/// regression against the default (#196). The clustering codec itself is
/// [`encode_reordered_clustered`].
pub(crate) fn encode_reordered<W: Write>(
    all: RawBlock,
    writer: W,
    params: Params,
    group_size: u8,
) -> Result<Stats> {
    // Encryption is not supported on this layout in this release: its footer-less,
    // many-small-frames shape (flip bitmap, permutation, name template, per-block
    // sequence/names/quality frames, trailing output digest) needs its own
    // nonce/AAD and tail-truncation design, distinct from the plain layout's
    // per-block scheme (see `docs/design/encryption.md`'s out-of-scope list).
    // Checked here — the one choke point every reorder entry point passes
    // through — rather than at each call site, so it can't be forgotten at a new
    // one.
    if params.encrypt.is_some() {
        return Err(Error::Malformed(NO_ENCRYPTED_REORDER));
    }
    // Whole spots only, same rule the plain layout enforces in `parse_chunks`. The
    // check belongs here rather than at the call sites: this is the one choke point
    // every reorder entry point passes through, and having it at only some of them
    // is what let `--order any` accept a trailing partial spot that the default
    // layout rejects. Grouped `compress_multi` reads in lockstep so it satisfies
    // this by construction; the buffered single-stream paths do not.
    let g = group_size.max(1) as usize;
    if g > 1 && !all.n_reads().is_multiple_of(g) {
        return Err(Error::Malformed(
            "interleaved stream ended mid-spot (record count not a multiple of group size)",
        ));
    }

    // Long-read data: reorder buys nothing (the non-reorder deep-context path is
    // smaller on nanopore/PacBio) for ~10x the time and ~6x the memory. Fall back
    // to the non-reorder layout, keeping the requested effort level — its hashed
    // high-order sequence context is exactly what wins on long reads. This makes
    // reorder adaptive: `--order any` / `--max` still do the right thing on a
    // long-read input instead of paying a large cost for no benefit.
    if is_long_read(&all.lens) {
        info!(
            mean_len = mean_read_len(&all.lens),
            "long-read data: skipping reorder (no ratio benefit, high cost) — using non-reorder layout"
        );
        let mut p = params;
        p.reorder = false;
        return compress_buffered(&serialize_block(&all), writer, p, group_size);
    }

    let mut params = params;
    params.settle_names_of(&all)?;

    // Never-worse gate (#196). Reorder wins big on redundant short-read libraries
    // (Illumina RNA-seq, miRNA) but *loses* on low-redundancy ones — on a
    // BGISEQ-500 library `--order any`/`--max` produced a larger archive than the
    // default, because clustering scrambles the per-position adjacency the context
    // models rely on and spends bytes on the permutation stream while finding too
    // little cross-read redundancy to pay for it. The gain is adjacency-driven and
    // scale-dependent, so there is no reliable cheap predictor; code both layouts
    // and keep the smaller, the same rule the long-read shared reference (#192)
    // and the overlap-vs-order-k choice already use. Both are valid archives, so
    // `--order any` becomes "reorder if it helps", never a regression.
    //
    // Single-end only. Grouped input (paired mates, 10x) forces `keep_order` so the
    // permutation reconstructs the spot interleaving — the permutation is paid
    // regardless of clustering, so the tradeoff differs and #196's inversion (which
    // is a single-end BGISEQ result) does not apply. Grouped reorder keeps its
    // existing unconditional layout.
    if group_size.max(1) != 1 {
        return encode_reordered_clustered(all, writer, params, group_size);
    }

    // The decision is really "did clustering + the stored permutation beat plain
    // order-k **on the sequence**". Quality is the largest stream and fqzcomp is a
    // per-read context model, so clustered vs original order barely moves its coded
    // size; names are tiny. So both candidates code their sequence + names +
    // permutation now, the gate compares on THAT (quality excluded), and only the
    // winner codes quality — once, in the order it emits. This drops the whole-file
    // quality re-encode the loser used to pay: the bulk of the gate's cost, since
    // it coded every stream of both layouts and threw one away.
    //
    // The two need nothing of each other, so they are coded side by side, on one pool.
    // Long stretches of the reorder candidate keep only a thread or two busy.
    let pool = &build_pool_within(params.threads, params.memory)?;
    check_lens(&all)?;
    let all = &all;
    let offs = &offsets(&all.lens);

    // Plain candidate: order-k sequence + names per block, quality deferred. This
    // reproduces exactly what `compress_buffered(&serialized, plain_params, ..)`
    // would code for names/sequence (short-read → `compress_buffered_plain`), so
    // the layout written below is byte-identical to that plain pass.
    let mut plain_params = params.clone();
    plain_params.reorder = false;
    let g = group_size.max(1) as usize;
    let block_reads = (plain_params.block_reads.max(1) / g).max(1) * g;
    // Blocks are cut straight from the buffered reads (`all`, indexed by `offs`) rather than re-serializing the whole input to FASTQ text
    // only to parse it back: same reads, same lengths, same ranges.
    let source = BlockSource::Buffered { all, offs };
    let plain_platform = resolve_platform_block(plain_params.platform, all);
    let ranges = block_ranges_from_lens(
        all.lens.iter().copied(),
        block_reads,
        MAX_BLOCK_SEQ_BYTES,
        g,
    );
    let code_plain = || -> Result<Vec<(Vec<u8>, Vec<u8>)>> {
        ranges
            .par_iter()
            .map(|&(gs, ge)| -> Result<(Vec<u8>, Vec<u8>)> {
                let blk = source.build(gs, ge);
                let names_c = plain_params.code_names(&blk.header_refs())?;
                let seq_c = encode_sequence_stream(
                    &blk.lens,
                    &blk.seq,
                    &plain_params,
                    plain_platform,
                    Contenders::ALL,
                )?;
                Ok((names_c, seq_c))
            })
            .collect()
    };
    let (prepared, plain_ns) = std::thread::scope(|threads| {
        let plain = threads.spawn(|| pool.install(code_plain));
        // Reorder candidate: cluster + code sequence/names/permutation, quality deferred.
        let prepared = prepare_reordered_clustered(all, offs, params, group_size, pool);
        let plain = plain
            .join()
            .unwrap_or(Err(Error::Malformed("block worker terminated")));
        Ok::<_, Error>((prepared?, plain?))
    })?;
    let plain_bytes: usize = plain_ns.iter().map(|(nm, sq)| nm.len() + sq.len()).sum();

    // Decide on the non-quality (sequence + names + permutation) size. The reorder
    // candidate's `gate_bytes` already carries the fixed costs it alone pays — the
    // permutation, flip bitmap, name template and shared reference — so keep the
    // plain layout unless reorder is *strictly* smaller. `adopt_over(plain, 0,
    // reorder)` gives ties to the reorder challenger, matching the previous
    // full-archive gate's `adopt_over(plain, 0, reordered)` (#203).
    if adopt_over(plain_bytes, 0, prepared.gate_bytes) {
        info!(
            reordered = prepared.gate_bytes,
            plain = plain_bytes,
            "reorder does not pay off (sequence+names); using the preserve layout"
        );
        return write_plain_layout(
            writer,
            &source,
            &ranges,
            &plain_params,
            group_size,
            plain_platform,
            pool,
            PlainStreams::NamesSequence(&plain_ns),
        );
    }
    info!(
        reordered = prepared.gate_bytes,
        plain = plain_bytes,
        "reorder pays off (sequence+names); using the clustered layout"
    );
    // Free the plain candidate's streams before quality is coded for the winner.
    drop(plain_ns);
    finish_reordered_clustered(prepared, writer)
}

/// Globally cluster the buffered reads (SPRING-style) and write the whole-file
/// reorder archive: cluster once, then code the clustered sequence in independent
/// moderate blocks that fan out across cores (clustering is global, so block size
/// trades only against parallelism, not ratio). Two modes:
///
/// - `keep_order`: names+quality are coded in ORIGINAL order and a global
///   permutation (byte-plane rANS) restores it, so reads come back byte-exact in
///   input order.
/// - without `keep_order`: names+quality are coded in CLUSTERED order and NO
///   permutation is written, so decode emits reads in clustered order (records
///   preserved as a set) — smaller, but order is not restorable.
///
/// `group_size` is the mate interleaving (1 = single-end). When `group_size > 1`
/// the original spot order *is* the mate interleaving, so the permutation is
/// required to reconstruct it: `keep_order` is forced on regardless of
/// `params.keep_order`, making grouped reorder order-preserving.
///
/// Wrapped by [`encode_reordered`], which keeps this only when it beats the plain
/// layout.
///
/// Split into [`prepare_reordered_clustered`] (cluster + code sequence, names and
/// permutation) and [`finish_reordered_clustered`] (code quality, write) so the
/// never-worse gate can decide on the non-quality size and only the winner codes
/// quality. This wrapper runs both back to back for the callers that always keep
/// the clustered layout (grouped input, the forced-clustered test path).
fn encode_reordered_clustered<W: Write>(
    all: RawBlock,
    writer: W,
    mut params: Params,
    group_size: u8,
) -> Result<Stats> {
    params.settle_names_of(&all)?;
    check_lens(&all)?;
    let pool = build_pool_within(params.threads, params.memory)?;
    let offs = offsets(&all.lens);
    let prepared = prepare_reordered_clustered(&all, &offs, params, group_size, &pool)?;
    finish_reordered_clustered(prepared, writer)
}

/// Where each read starts in the concatenated sequence and quality, and the end.
fn offsets(lens: &[u32]) -> Vec<usize> {
    let mut offs = Vec::with_capacity(lens.len() + 1);
    let mut acc = 0usize;
    for &l in lens {
        offs.push(acc);
        acc += l as usize;
    }
    offs.push(acc);
    offs
}

/// Fail unless the read lengths of `all` add up to its bases and to its qualities.
///
/// Everything after this slices both by offsets derived from the lengths alone, so if
/// they disagree every one of those slices is out of bounds and the process ABORTS (the
/// release profile is `panic = "abort"`). A truncated FASTQ does exactly that: it is the
/// most ordinary corruption there is, and `--order any` core-dumped on it while `--order
/// preserve` rejected it cleanly, because preserve hands the whole buffer to a codec that
/// checks. Check here, once, before the first slice.
///
/// Raised as the codecs' own errors rather than a new one, so both `--order` modes fail
/// with the identical message for the identical input — the two modes disagreeing about
/// whether a file is valid is the actual bug.
fn check_lens(all: &RawBlock) -> Result<()> {
    let lens = all.lens.iter().map(|&l| l as usize).sum();
    if lens != all.seq.len() {
        let seq = all.seq.len();
        return Err(fqxv_seq::Error::LengthMismatch { lens, seq }.into());
    }
    if lens != all.qual.len() {
        let quals = all.qual.len();
        return Err(fqxv_fqzcomp::Error::LengthMismatch { lens, quals }.into());
    }
    Ok(())
}

/// The clustered reorder state after everything except quality has been coded:
/// enough to write the archive once quality is coded in the chosen order. Produced
/// by [`prepare_reordered_clustered`] and consumed by [`finish_reordered_clustered`].
/// `gate_bytes` is the total coded non-quality content (sequence blocks, name
/// blocks, permutation, flip bitmap, name template, shared reference) — the size
/// the never-worse gate compares against the plain candidate's names+sequence.
struct ReorderPrepared<'a> {
    all: &'a RawBlock,
    offs: &'a [usize],
    plan: fqxv_reorder::Plan,
    ranges: Vec<(usize, usize)>,
    keep_order: bool,
    name_blocks: Vec<Vec<u8>>,
    perm_c: Vec<u8>,
    template: Option<fqxv_tokenizer::NameTemplate>,
    flip_bits: Vec<u8>,
    use_reference: bool,
    seq_blocks: Vec<Vec<u8>>,
    ref_payload: Vec<u8>,
    n: usize,
    g: u8,
    platform: Platform,
    params: Params,
    pool: &'a rayon::ThreadPool,
    gate_bytes: usize,
    /// Digest of what the archive decodes to, if that is settled already.
    output_digest: Option<u64>,
}

/// Cluster the buffered reads and code every stream except quality — the sequence
/// blocks (with the optional shared reference), the names (in the chosen order),
/// and the permutation. Returns the state [`finish_reordered_clustered`] needs to
/// write the archive, plus `gate_bytes` for the never-worse gate. See
/// [`encode_reordered_clustered`] for the mode/`keep_order` semantics.
///
/// `offs` are the [`offsets`] of `all`, whose lengths have passed [`check_lens`].
fn prepare_reordered_clustered<'a>(
    all: &'a RawBlock,
    offs: &'a [usize],
    params: Params,
    group_size: u8,
    pool: &'a rayon::ThreadPool,
) -> Result<ReorderPrepared<'a>> {
    let g = group_size.max(1);
    let n = all.n_reads();

    // 2. One global clustering pass over every read.
    let plan = pool.install(|| fqxv_reorder::plan(&all.lens, &all.seq, REORDER_K));

    // 3. Clustered, oriented sequences (parallel copy/revcomp) + flip bitmap.
    //
    // A flat arena plus offsets, not a `Vec<Vec<u8>>`. The old shape cost one heap
    // allocation per read — 256Ki of them per block, `malloc`/`free` measuring
    // ~6.9% of the reorder encode — and it held each read behind its own pointer
    // when `RawBlock` already hands us exactly this layout for the input side.
    // Every consumer only ever wanted a `&[u8]`.
    let mut cl_offs = Vec::with_capacity(n + 1);
    let mut cl_acc = 0usize;
    for &oi in &plan.order {
        cl_offs.push(cl_acc);
        cl_acc += all.lens[oi as usize] as usize;
    }
    cl_offs.push(cl_acc);
    debug_assert_eq!(
        cl_acc,
        all.seq.len(),
        "clustering is a permutation: same total bases"
    );

    let mut cl_seq = vec![0u8; cl_acc];
    {
        // Hand each read its own disjoint destination up front. Splitting serially
        // is a few pointer moves and keeps the parallel fill safe — no `unsafe`,
        // no per-read allocation, and each worker writes only its own slice.
        let mut dsts: Vec<&mut [u8]> = Vec::with_capacity(n);
        let mut rest: &mut [u8] = &mut cl_seq;
        for j in 0..n {
            let (head, tail) = rest.split_at_mut(cl_offs[j + 1] - cl_offs[j]);
            dsts.push(head);
            rest = tail;
        }
        pool.install(|| {
            dsts.par_iter_mut().enumerate().for_each(|(j, dst)| {
                let oi = plan.order[j] as usize;
                let s = &all.seq[offs[oi]..offs[oi + 1]];
                if plan.flip[oi] {
                    fqxv_reorder::revcomp_into(s, dst);
                } else {
                    dst.copy_from_slice(s);
                }
            });
        });
    }
    let cl_read = |j: usize| -> &[u8] { &cl_seq[cl_offs[j]..cl_offs[j + 1]] };
    let mut flip_bits = vec![0u8; n.div_ceil(8)];
    for (j, &oi) in plan.order.iter().enumerate() {
        if plan.flip[oi as usize] {
            flip_bits[j / 8] |= 1 << (j % 8);
        }
    }

    // Minimizer anchors in clustered order (for shifted-overlap alignment).
    let cl_anchors: Vec<u32> = plan
        .order
        .iter()
        .map(|&oi| plan.anchor[oi as usize])
        .collect();

    // 4. Moderate blocks (same count for both partitions).
    let bsz = REORDER_BLOCK_READS.max(1);
    let ranges: Vec<(usize, usize)> = if n == 0 {
        vec![(0, 0)]
    } else {
        (0..n).step_by(bsz).map(|s| (s, (s + bsz).min(n))).collect()
    };

    // 5a. Sequence — clustered order, differential-coded per block, in parallel.
    //
    // Three coexisting codecs, arranged to be NEVER WORSE than the block-local
    // baseline:
    //   * v2 single-contig and v3 literal-rescue are BLOCK-LOCAL (each block is
    //     self-contained); the container keeps the smaller per block, as before.
    //   * v4 codes reads as positions on ONE frozen global reference assembled
    //     over every clustered read (SPRING-style), so the cross-block overlaps v3
    //     strands as literals collapse to a cheap (contig, offset, mismatches)
    //     back-reference — at the cost of a whole-file reference frame stored once.
    // Pass 1 builds the reference; pass 2 codes every block against it in parallel;
    // then ONE whole-file choice keeps the reference layout only when it pays:
    //   reference_frame + Σ min(block-local, v4)  <  Σ block-local,
    // where `block-local` is the ONE of v2/v3 this run codes (v3 on the rescue
    // path, v2 under `--no-rescue`) — not the smaller of both; see the note below.
    // Otherwise no reference frame is written and the archive is byte-for-byte the
    // v2/v3 layout it was before — so v4 can only ever shrink the output. Blocks
    // may mix versions freely (decode dispatches on the leading version byte).
    // `--no-rescue` (`rescue = false`) forces the fast v2-only path and skips the
    // global assembly entirely. Ties keep the lower version for determinism.
    let order = params.seq_order as usize;

    // Pass 1: assemble every clustered read into a frozen reference plus per-read
    // placements. The greedy fold is serial, so it runs over a fixed set of
    // windows IN PARALLEL (`assemble_global_windowed`) and the overlap-merge below
    // reclaims the cross-window deduplication — a near-ratio-neutral speedup of
    // what used to be the compress-time floor. Only run when v4 is a candidate
    // (the adaptive `rescue` path).
    let global = if params.rescue && n > 0 {
        let refs_all: Vec<&[u8]> = (0..n).map(cl_read).collect();
        let (reference, places) = pool.install(|| {
            fqxv_reorder::assemble_global_windowed(&refs_all, &cl_anchors, ASSEMBLY_WINDOWS)
        });
        // Overlap-merge the greedy reference: chain contigs whose suffix overlaps
        // another's prefix into fewer, longer super-contigs, store the shared
        // sequence once, and remap placements. Format-transparent (encode_global_block
        // re-derives mismatches against whatever reference it is handed), so the
        // decoder and on-disk layout are unchanged. A single default pass captures
        // ~all the gain (iterating or loosening thresholds adds <=0.1-0.2%); it is
        // strongly scale-dependent — measured -8.4% vs v3 on 4M NovaSeq (the
        // reference shrinks 26.8 -> 23.8 MB), where the plain assembly alone was
        // only -3.1%. The whole-file decision below still gates the reference
        // layout, so this can only ever shrink the archive.
        let (reference, places) =
            pool.install(|| fqxv_reorder::merge_reference(&refs_all, &reference, &places));
        // Code the reference once with our clean-room order-k model, split into
        // fixed blocks compressed in parallel (`encode_reference_frame`). This is
        // fast — it replaces the single-threaded xz pass that used to dominate
        // compress time — and adds no external-compressor dependency.
        Some((reference, places))
    } else {
        None
    };

    // Discard-order (opt-in, single-end): if the names are purely positional (a
    // counter), regenerate them from a tiny template instead of coding them — no
    // name stream, no permutation. Reorder-lossy (reads are renumbered), gated on
    // `params.regenerate_names`. When the names ARE a regenerable counter we
    // reproduce them exactly; otherwise (Illumina tile/x/y, spliced counters that
    // reset, …) we still renumber — with a fresh synthetic 1..n counter — rather
    // than falling back to storing a full permutation. This is SPRING's behavior:
    // discarding read identity is exactly what the caller opted into, and it drops
    // the ~read-count-sized permutation that otherwise dominates a reordered
    // archive. Only whole-file order-preserving inputs (`keep_order`, grouped)
    // keep the permutation.
    let template = if params.regenerate_names && !(params.keep_order || g > 1) {
        let orig_names: Vec<&[u8]> = (0..n).map(|i| all.header(i)).collect();
        Some(
            fqxv_tokenizer::detect_template(&orig_names)
                .unwrap_or_else(fqxv_tokenizer::NameTemplate::renumber),
        )
    } else {
        None
    };

    // Pass 2: per block, the block-local best (v2/v3) and — when a reference
    // exists — the reference-inclusive best (v2/v3/v4). Both are kept until the
    // whole-file decision below picks one layout for the archive.
    struct BlockChoice {
        block_local: Vec<u8>,
        with_ref: Vec<u8>,
    }
    #[allow(clippy::type_complexity)]
    let (choices, keep_order, name_blocks, perm_c, ref_payload_bg, output_digest) =
        std::thread::scope(|sc| -> Result<_> {
            // The reference frame's winning coding is a single-window LZMA: one thread, ~5 s on a 3 GB
            // input. Nothing below needs its bytes until the whole-file decision, so code it in the
            // background while the blocks and names are coded. Output is unchanged.
            let ref_job = global.as_ref().map(|(reference, _)| {
                sc.spawn(move || pool.install(|| encode_reference_frame(reference, order)))
            });
            // So is the digest of the output, if its order and names are settled: one thread
            // again, reading all over the input.
            let digest_job = template.as_ref().map(|t| {
                let (plan, binning) = (&plan, params.quality_binning);
                sc.spawn(move || {
                    pool.install(|| digest_output(all, offs, plan, Some(t), false, binning))
                })
            });
            let choices: Vec<BlockChoice> = pool.install(|| {
                ranges
                    .par_iter()
                    .map(|&(s, e)| -> Result<BlockChoice> {
                        let refs: Vec<&[u8]> = (s..e).map(cl_read).collect();
                        let anch = &cl_anchors[s..e];
                        // v3 (literal-rescue) generalizes v2 (single-contig): it attaches
                        // reads v2 would strand as literals and otherwise degenerates to the
                        // same coding, so on the adaptive `rescue` path it is the block-local
                        // floor on its own — coding v2 too is near-redundant. `--no-rescue`
                        // still uses v2 (the fast single-contig path is the whole point of
                        // that flag).
                        let block_local = if params.rescue {
                            fqxv_reorder::encode_clustered_rescue(&refs, anch, order)?
                        } else {
                            fqxv_reorder::encode_clustered(&refs, anch, order)?
                        };
                        let with_ref = match &global {
                            Some((reference, places)) => {
                                let v4 = fqxv_reorder::encode_global_block(
                                    &refs,
                                    &places[s..e],
                                    reference,
                                )?;
                                if v4.len() < block_local.len() {
                                    v4
                                } else {
                                    block_local.clone()
                                }
                            }
                            None => Vec::new(), // unused when there is no reference
                        };
                        Ok(BlockChoice {
                            block_local,
                            with_ref,
                        })
                    })
                    .collect::<Result<_>>()
            })?;

            // 5b. Names, then the keep_order decision, then quality.
            //
            // Reorder has two layouts: keep_order codes names/quality in ORIGINAL order
            // and stores a permutation; otherwise they're coded in CLUSTERED order and no
            // permutation is stored (reads emerge clustered). For single-end input we
            // pick ADAPTIVELY: counter-style names (e.g. SRA `.N N`) delta-code to almost
            // nothing in original order, so a permutation is cheaper than a scrambled
            // name stream; random names are the reverse. Grouped input (the permutation
            // reconstructs spots) and an explicit `params.keep_order` force keep_order.

            // Names coded in ORIGINAL order, per block.
            let names_original = || -> Result<Vec<Vec<u8>>> {
                pool.install(|| {
                    ranges
                        .par_iter()
                        .map(|&(s, e)| {
                            let headers: Vec<&[u8]> = (s..e).map(|i| all.header(i)).collect();
                            Ok(params.code_names(&headers)?)
                        })
                        .collect()
                })
            };
            // Names coded in CLUSTERED order, per block.
            let names_clustered = || -> Result<Vec<Vec<u8>>> {
                pool.install(|| {
                    ranges
                        .par_iter()
                        .map(|&(s, e)| {
                            let headers: Vec<&[u8]> = plan.order[s..e]
                                .iter()
                                .map(|&oi| all.header(oi as usize))
                                .collect();
                            Ok(params.code_names(&headers)?)
                        })
                        .collect()
                })
            };
            // Global permutation (byte-plane split → rANS), coded with whichever order is
            // smaller (decode auto-detects). The two regimes differ: on huge inputs
            // order-1 wins (real byte-to-byte correlation, its per-context header
            // amortized); on small-to-medium inputs order-1's ~130 KB header dominates
            // and order-0 wins — picking the smaller keeps keep_order efficient at every
            // size. Perm encode is a small fraction of total, so trying both is cheap.
            let encode_perm = || -> Result<Vec<u8>> {
                let mut planes = vec![0u8; n * 4];
                for (i, &x) in plan.order.iter().enumerate() {
                    planes[i] = x as u8;
                    planes[n + i] = (x >> 8) as u8;
                    planes[2 * n + i] = (x >> 16) as u8;
                    planes[3 * n + i] = (x >> 24) as u8;
                }
                let o0 = fqxv_rans::encode(&planes, fqxv_rans::Order::Zero)?;
                let o1 = fqxv_rans::encode(&planes, fqxv_rans::Order::One)?;
                Ok(if o0.len() <= o1.len() { o0 } else { o1 })
            };

            let (keep_order, name_blocks, perm_c) = if template.is_some() {
                // Clustered layout, no permutation, empty (regenerated) name blocks.
                (false, vec![Vec::new(); ranges.len()], Vec::new())
            } else if params.keep_order || g > 1 {
                (true, names_original()?, encode_perm()?)
            } else {
                // Adaptive: keep_order iff original-order names + permutation beat the
                // clustered-order name stream. (Quality's order dependence is second-order
                // and ignored here.) Deterministic — sizes don't depend on thread count.
                let orig = names_original()?;
                let clustered = names_clustered()?;
                let perm = encode_perm()?;
                let keep_bytes = orig.iter().map(Vec::len).sum::<usize>() + perm.len();
                let cluster_bytes = clustered.iter().map(Vec::len).sum::<usize>();
                if keep_bytes < cluster_bytes {
                    (true, orig, perm)
                } else {
                    (false, clustered, Vec::new())
                }
            };

            let ref_payload_bg = match ref_job {
                Some(h) => Some(h.join().expect("reference-frame thread panicked")?),
                None => None,
            };
            let output_digest = digest_job.map(|h| h.join().expect("digest thread panicked"));
            Ok((
                choices,
                keep_order,
                name_blocks,
                perm_c,
                ref_payload_bg,
                output_digest,
            ))
        })?;
    // Whole-file decision: adopt the reference layout only if it is strictly
    // smaller than the block-local layout (reference frame included).
    drop(global);
    let (use_reference, seq_blocks, ref_payload): (bool, Vec<Vec<u8>>, Vec<u8>) =
        match ref_payload_bg {
            Some(ref_payload) => {
                let with_ref_total =
                    ref_payload.len() + choices.iter().map(|c| c.with_ref.len()).sum::<usize>();
                let block_local_total = choices.iter().map(|c| c.block_local.len()).sum::<usize>();
                if with_ref_total < block_local_total {
                    let blocks = choices.into_iter().map(|c| c.with_ref).collect();
                    (true, blocks, ref_payload)
                } else {
                    let blocks = choices.into_iter().map(|c| c.block_local).collect();
                    (false, blocks, Vec::new())
                }
            }
            None => {
                let blocks = choices.into_iter().map(|c| c.block_local).collect();
                (false, blocks, Vec::new())
            }
        };

    // Everything except quality is now coded. Total the coded non-quality content
    // (sequence + names + the fixed costs reorder alone pays) for the never-worse
    // gate, and hand the state to `finish_reordered_clustered`.
    let platform = resolve_platform_block(params.platform, all);
    let tmpl_len = template
        .as_ref()
        .map(|t| t.to_bytes().len())
        .unwrap_or_default();
    let gate_bytes = perm_c.len()
        + flip_bits.len()
        + tmpl_len
        + if use_reference { ref_payload.len() } else { 0 }
        + seq_blocks.iter().map(Vec::len).sum::<usize>()
        + name_blocks.iter().map(Vec::len).sum::<usize>();
    Ok(ReorderPrepared {
        all,
        offs,
        plan,
        ranges,
        keep_order,
        name_blocks,
        perm_c,
        template,
        flip_bits,
        use_reference,
        seq_blocks,
        ref_payload,
        n,
        g,
        platform,
        params,
        pool,
        gate_bytes,
        output_digest,
    })
}

/// Code quality in the chosen order and write the clustered reorder archive from
/// the [`ReorderPrepared`] state. This is the second half of
/// [`encode_reordered_clustered`]; the never-worse gate calls it only for the
/// candidate it keeps, so quality is coded exactly once.
fn finish_reordered_clustered<W: Write>(prepared: ReorderPrepared<'_>, writer: W) -> Result<Stats> {
    let ReorderPrepared {
        all,
        offs,
        plan,
        ranges,
        keep_order,
        name_blocks,
        perm_c,
        template,
        flip_bits,
        use_reference,
        seq_blocks,
        ref_payload,
        n,
        g,
        platform,
        params,
        pool,
        gate_bytes: _,
        output_digest,
    } = prepared;

    // Quality in the chosen order: original for keep_order; otherwise clustered,
    // reversed for flipped reads so bytes line up with the reverse-complemented
    // sequence.
    //
    // With `static_quality` each block is also coded from a table fitted to an even
    // sample of the reads, always in the reads' own orientation and with their own
    // bases, and the smaller stream is kept. Everything is in hand here, so the
    // table is written only if the blocks together save more than it costs.
    let group = usize::from(g.max(1));
    let table = if static_wanted(&params, group) {
        pool.install(|| fit_all(all, offs, group, params.quality_binning))?
    } else {
        None
    };
    let table_ref = table.as_ref();
    let digest = || {
        output_digest.unwrap_or_else(|| {
            let names = template.as_ref();
            digest_output(all, offs, &plan, names, keep_order, params.quality_binning)
        })
    };
    /// Quality as today's coder has it, and from the table where that is smaller.
    type Coded = (Vec<u8>, Option<Vec<u8>>);
    let code = || -> Result<Vec<Coded>> {
        ranges
            .par_iter()
            .map(|&(s, e)| -> Result<Coded> {
                let from_table = match table_ref {
                    Some(t) if keep_order => t.encode(
                        &all.lens[s..e],
                        &all.seq[offs[s]..offs[e]],
                        &apply_binning(&all.qual[offs[s]..offs[e]], params.quality_binning),
                        group,
                    )?,
                    Some(t) => {
                        let mut b = RawBlock::default();
                        for &oi in &plan.order[s..e] {
                            let oi = oi as usize;
                            b.lens.push(all.lens[oi]);
                            b.seq.extend_from_slice(&all.seq[offs[oi]..offs[oi + 1]]);
                            b.qual.extend_from_slice(&all.qual[offs[oi]..offs[oi + 1]]);
                        }
                        let quals = apply_binning(&b.qual, params.quality_binning);
                        t.encode(&b.lens, &b.seq, &quals, group)?
                    }
                    None => None,
                };
                let fqz = if keep_order {
                    fqxv_fqzcomp::encode(
                        &all.lens[s..e],
                        &all.qual[offs[s]..offs[e]],
                        params.quality_binning,
                    )?
                } else {
                    let mut cl_lens: Vec<u32> = Vec::with_capacity(e - s);
                    let mut cl_qual: Vec<u8> = Vec::new();
                    for &oi in &plan.order[s..e] {
                        let oi = oi as usize;
                        cl_lens.push(all.lens[oi]);
                        let q = &all.qual[offs[oi]..offs[oi + 1]];
                        if plan.flip[oi] {
                            cl_qual.extend(q.iter().rev());
                        } else {
                            cl_qual.extend_from_slice(q);
                        }
                    }
                    fqxv_fqzcomp::encode(&cl_lens, &cl_qual, params.quality_binning)?
                };
                let from_table = from_table.filter(|t| t.len() < fqz.len());
                Ok((fqz, from_table))
            })
            .collect()
    };
    let (coded, output_digest) = pool.install(|| rayon::join(code, digest));
    let coded = coded?;
    let saved: usize = coded
        .iter()
        .map(|(fqz, t)| t.as_ref().map_or(0, |t| fqz.len() - t.len()))
        .sum();
    let table = table.filter(|t| saved > t.overhead_clustered());
    let qual_blocks: Vec<Vec<u8>> = coded
        .into_iter()
        .map(|(fqz, t)| t.filter(|_| table.is_some()).unwrap_or(fqz))
        .collect();

    let nq_blocks: Vec<(Vec<u8>, Vec<u8>)> = name_blocks.into_iter().zip(qual_blocks).collect();

    // 7. Write: header, then n / flip / perm / seq blocks / name+qual blocks.
    let mut w = BufWriter::new(writer);
    let mut flags = FLAG_PLUS_NORMALIZED | FLAG_REORDERED | FLAG_GLOBAL_REORDER;
    if keep_order {
        flags |= FLAG_KEEP_ORDER;
    }
    if template.is_some() {
        flags |= FLAG_REGEN_NAMES;
    }
    if use_reference {
        flags |= FLAG_GLOBAL_REFERENCE;
    }
    // A global reference frame is a whole-file capability a reader must have to
    // reconstruct the referenced blocks, and it's known here before any block is
    // written — so advertise it in the coarse feature word too (the flag bit stays
    // for in-layout dispatch; the feature word is what an older reader checks).
    let mut required_features = if use_reference {
        crate::feature::GLOBAL_REFERENCE
    } else {
        0
    };
    // Every block's names are at hand here, so the bit says what they are.
    for (names, _) in &nq_blocks {
        if fqxv_tokenizer::is_compact(names) {
            required_features |= crate::feature::COMPACT_NAMES;
        }
        if fqxv_tokenizer::has_units(names) {
            required_features |= crate::feature::NAME_UNITS;
        }
    }
    let mut ext = params.descriptive_ext(g);
    if let Some(t) = &table {
        required_features |= crate::feature::STATIC_QUALITY;
        ext.extend_from_slice(&encode_quality_table_ext(t));
    }
    let mut header_len = write_header_prefix(
        &mut w,
        &HeaderPrefix {
            seq_order: params.seq_order,
            binning: binning_tag(params.quality_binning),
            flags,
            group_size: g,
            platform,
            required_features,
        },
        &ext,
    )?;
    // The table's frames follow the header in this layout as in the plain one.
    if let Some(t) = &table {
        t.write_frames(&mut w)?;
        header_len += t.frames_len() as u64;
    }
    w.write_all(&(n as u64).to_le_bytes())?;
    write_framed(&mut w, &flip_bits)?;
    write_framed(&mut w, &perm_c)?;
    // Name-template frame (empty unless regenerating names).
    let tmpl_bytes = template.as_ref().map(|t| t.to_bytes()).unwrap_or_default();
    write_framed(&mut w, &tmpl_bytes)?;
    // Shared global reference frame (only when the v4 layout was chosen); the
    // FLAG_GLOBAL_REFERENCE bit tells the decoder whether to expect it here.
    if use_reference {
        write_framed(&mut w, &ref_payload)?;
    }
    w.write_all(&(ranges.len() as u32).to_le_bytes())?;
    for payload in &seq_blocks {
        write_framed(&mut w, payload)?;
    }
    for (names, qual) in &nq_blocks {
        write_framed(&mut w, names)?;
        write_framed(&mut w, qual)?;
    }

    write_framed(&mut w, &output_digest.to_le_bytes())?;
    let metadata = metadata_section(params.metadata.as_ref(), None)?;
    w.write_all(&metadata)?;
    w.flush()?;

    // Each framed slice is [4 len][4 crc][bytes]; n_blocks is a bare [4].
    let frame = |len: usize| 4 + CRC_LEN + len;
    let ref_frame = if use_reference {
        frame(ref_payload.len())
    } else {
        0
    };
    let out_bytes = header_len
        + (8usize
            + frame(flip_bits.len())
            + frame(perm_c.len())
            + frame(tmpl_bytes.len())
            + ref_frame
            + 4
            + seq_blocks.iter().map(|p| frame(p.len())).sum::<usize>()
            + nq_blocks
                .iter()
                .map(|(nm, q)| frame(nm.len()) + frame(q.len()))
                .sum::<usize>()
            + frame(DIGEST_LEN)
            + metadata.len()) as u64;
    Ok(Stats {
        reads: n as u64,
        blocks: ranges.len() as u64,
        out_bytes,
        group_size: g,
    })
}

/// The decoded whole-file reorder streams, before any un-permutation. `cl_reads`
/// is in clustered order; `names`/`lens`/`quals` are in clustered order without
/// `keep_order` and in original order with it (see `encode_reordered`).
pub(crate) struct ReorderStreams {
    n: usize,
    n_blocks: usize,
    flip: Vec<u8>,
    perm_c: Vec<u8>,
    cl_reads: Vec<Vec<u8>>,
    names: Vec<Vec<u8>>,
    lens: Vec<u32>,
    quals: Vec<u8>,
    /// When set (discard-order archives), `names` is empty and each output name
    /// is regenerated from this template at its output position.
    template: Option<fqxv_tokenizer::NameTemplate>,
    /// Whole-output content digest (see [`OutputDigest`]); the decode paths fold
    /// the reads they emit and compare against this.
    output_digest: u64,
}

/// Reference-frame coding method (first byte of the `FLAG_GLOBAL_REFERENCE`
/// frame). The reference is coded once per file with our own clean-room order-k
/// [`fqxv_seq`] model; the default splits it into fixed blocks coded in parallel.
const REF_METHOD_SEQ: u8 = 0; // whole-reference order-k `fqxv_seq` (single pass)
const REF_METHOD_SEQPAR: u8 = 1; // block-parallel order-k `fqxv_seq`
const REF_METHOD_PACK: u8 = 4; // SPRING-style 2-bit-pack + clean-room LZMA on packed
// Method tags 2 (LZ77) and 3 (BWT) were prototypes that lost to the order-k model
// on the raw bases and have been removed (see `refpack`'s module docs / issue #52).

/// Fixed number of contig blocks the reference is split into for parallel coding.
/// Fixed (never derived from the thread count) so the coded bytes are identical
/// regardless of `--threads`. Enough blocks to keep many cores busy; the
/// per-block context reset is a small ratio cost amortized over ~1M+ bases each
/// on real references.
const REF_SEQ_BLOCKS: usize = 64;

/// The whole-output content digest that ends the archive: the reads folded exactly as
/// decode will emit them (see [`OutputDigest`]). `keep_order` emits original
/// order/content; otherwise clustered order, original orientation, and names from
/// `template` if there is one. Quality is folded *post-binning* — the values actually
/// stored and reconstructed — so a lossy-quality archive doesn't trip its own check.
fn digest_output(
    all: &RawBlock,
    offs: &[usize],
    plan: &fqxv_reorder::Plan,
    template: Option<&fqxv_tokenizer::NameTemplate>,
    keep_order: bool,
    binning: QualityBinning,
) -> u64 {
    let n = all.n_reads();
    let mut od = OutputDigest::new();
    let read_slice = |a: usize| {
        (
            &all.seq[offs[a]..offs[a + 1]],
            &all.qual[offs[a]..offs[a + 1]],
        )
    };
    if keep_order {
        for i in 0..n {
            let (seq, qual) = read_slice(i);
            od.push(all.header(i), seq, &apply_binning(qual, binning));
        }
    } else {
        for j in 0..n {
            let oi = plan.order[j] as usize;
            let (seq, qual) = read_slice(oi);
            let regen;
            let name: &[u8] = if let Some(t) = template {
                regen = t.regenerate(j);
                &regen
            } else {
                all.header(oi)
            };
            od.push(name, seq, &apply_binning(qual, binning));
        }
    }
    od.finish()
}

/// Encode the global reference frame, tagged with a leading method byte, picking
/// the smaller of two clean-room codings (never-worse):
///
/// * `REF_METHOD_PACK` — **SPRING's approach**: 2-bit-pack the ACGT consensus (a
///   hard 2 bits/base floor) and LZMA the packed bytes (plus the contig lengths),
///   which captures the long-range near-duplicate-contig repeats the order-k model
///   cannot see. This is the usual winner on real references. Measured −5.9% vs
///   the order-k model on 4M NovaSeq (20.71 vs 22.01 MB), close to SPRING's own
///   2-bit+BSC (~20.4 MB) and fast (~8s on the 22 MB packed stream, 4× smaller
///   than the raw bases).
/// * `REF_METHOD_SEQPAR` — the block-parallel order-k `fqxv_seq` fallback, which
///   wins only on references with little cross-contig repeat (e.g. tiny inputs).
///
/// Both are internally parallel and thread-count-independent, so the chosen bytes
/// are identical regardless of `--threads`. Fully clean-room — no external
/// compressor. (Earlier LZ77/BWT prototypes and a raw-base LZMA lost to the
/// order-k model — feeding byte-domain coders the raw 4-symbol bases underperforms;
/// the 2-bit packing is what makes the LZMA path win. They were removed.)
fn encode_reference_frame(
    reference: &fqxv_reorder::GlobalReference,
    order: usize,
) -> Result<Vec<u8>> {
    // The two codings are independent; overlap them so the never-worse gate costs
    // wall-clock ~max(pack, seqpar), not their sum.
    let (pack, seqpar) = rayon::join(
        || reference.encode_packed(),
        || reference.encode_blocked(order, REF_SEQ_BLOCKS),
    );
    let (method, payload) = match (pack?, seqpar?) {
        (pack, seqpar) if pack.len() <= seqpar.len() => (REF_METHOD_PACK, pack),
        (_, seqpar) => (REF_METHOD_SEQPAR, seqpar),
    };
    let mut out = Vec::with_capacity(1 + payload.len());
    out.push(method);
    out.extend_from_slice(&payload);
    Ok(out)
}

/// Decode a reference frame written by [`encode_reference_frame`].
pub(crate) fn decode_reference_frame(bytes: &[u8]) -> Result<fqxv_reorder::GlobalReference> {
    match bytes.split_first() {
        Some((&REF_METHOD_SEQ, rest)) => Ok(fqxv_reorder::GlobalReference::decode(rest)?),
        Some((&REF_METHOD_SEQPAR, rest)) => {
            Ok(fqxv_reorder::GlobalReference::decode_blocked(rest)?)
        }
        Some((&REF_METHOD_PACK, rest)) => Ok(fqxv_reorder::GlobalReference::decode_packed(rest)?),
        _ => Err(Error::Malformed("reorder reference: bad method tag")),
    }
}

/// Reserve a `Vec` of `cap` capacity, returning an error instead of aborting the
/// process when a corrupt `cap` — e.g. the out-of-range read count read straight
/// from a damaged stream — would demand an absurd allocation. `cap` is only a
/// sizing hint (the vectors grow via `extend` regardless), so this never changes
/// a valid decode; it just fails a bad archive gracefully, mirroring the
/// `try_reserve_exact` guard in [`read_framed`].
pub(crate) fn reserve_checked<T>(cap: usize) -> Result<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(cap)
        .map_err(|_| Error::Malformed("reorder read count too large to allocate"))?;
    Ok(v)
}

/// Read the name-template frame of the whole-file reorder layout; empty means none.
///
/// Names are regenerated only where the order was discarded, so no writer stores a
/// template in a `keep_order` archive. A crafted one that has it would have no names
/// to emit, and is refused here for every decoder.
pub(crate) fn read_name_template<R: Read>(
    r: &mut R,
    keep_order: bool,
) -> Result<Option<fqxv_tokenizer::NameTemplate>> {
    let bytes = read_framed(r, "reorder name template")?;
    if bytes.is_empty() {
        return Ok(None);
    }
    if keep_order {
        return Err(Error::Malformed("name template in a keep-order archive"));
    }
    Ok(Some(fqxv_tokenizer::NameTemplate::from_bytes(&bytes)?))
}

/// Read and entropy-decode the whole-file reorder layout. `r` is positioned just
/// past the header. Shared by [`decode_reordered_whole`] and
/// [`decode_reordered_split`]. `has_reference` (the `FLAG_GLOBAL_REFERENCE` bit)
/// says whether a shared global reference frame precedes the block count; when
/// set, version-4 sequence blocks are decoded as positions on it.
pub(crate) fn read_reordered_streams<R: Read>(
    mut r: R,
    pool: &rayon::ThreadPool,
    has_reference: bool,
    keep_order: bool,
    qtable: Option<&QualityTable>,
) -> Result<ReorderStreams> {
    let mut n_buf = [0u8; 8];
    r.read_exact(&mut n_buf)?;
    let n = u64::from_le_bytes(n_buf) as usize;
    let flip = read_framed(&mut r, "reorder flip bitmap")?;
    let perm_c = read_framed(&mut r, "reorder permutation")?;
    let template = read_name_template(&mut r, keep_order)?;
    let regen = template.is_some();
    // Shared global reference frame (present iff FLAG_GLOBAL_REFERENCE) — decoded
    // once, then every version-4 block indexes into it.
    let reference = if has_reference {
        let ref_bytes = read_framed(&mut r, "reorder global reference")?;
        Some(decode_reference_frame(&ref_bytes)?)
    } else {
        None
    };
    let mut nb = [0u8; 4];
    r.read_exact(&mut nb)?;
    let n_blocks = u32::from_le_bytes(nb) as usize;

    let mut seq_payloads: Vec<Vec<u8>> = Vec::with_capacity(n_blocks.min(1 << 20));
    for i in 0..n_blocks {
        seq_payloads.push(read_framed(&mut r, &format!("reorder sequence block {i}"))?);
    }
    let mut nq_payloads: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(n_blocks.min(1 << 20));
    for i in 0..n_blocks {
        let names = read_framed(&mut r, &format!("reorder name block {i}"))?;
        let qual = read_framed(&mut r, &format!("reorder quality block {i}"))?;
        nq_payloads.push((names, qual));
    }
    // Trailing whole-output content digest frame.
    let digest_bytes = read_framed(&mut r, "reorder output digest")?;
    let output_digest = u64::from_le_bytes(
        digest_bytes
            .as_slice()
            .try_into()
            .map_err(|_| Error::Malformed("reorder output digest length"))?,
    );

    // Decode both partitions in parallel. Version-4 blocks index the shared
    // reference; version-2/3 blocks ignore it (decode dispatches on the version
    // byte), so an archive may freely mix them.
    let reference_ref = reference.as_ref();
    let seq_dec: Vec<Vec<Vec<u8>>> = pool.install(|| {
        seq_payloads
            .par_iter()
            .map(|p| -> Result<Vec<Vec<u8>>> {
                Ok(fqxv_reorder::decode_clustered_any(p, reference_ref)?)
            })
            .collect::<Result<_>>()
    })?;
    let (name_payloads, qual_payloads): (Vec<Vec<u8>>, Vec<Vec<u8>>) =
        nq_payloads.into_iter().unzip();
    let name_dec: Vec<Vec<Vec<u8>>> = pool.install(|| {
        name_payloads
            .par_iter()
            .map(|nm| -> Result<_> {
                // Discard-order archives carry empty name blocks; names are
                // regenerated from the template, so skip name decoding.
                if regen {
                    Ok(Vec::new())
                } else {
                    Ok(fqxv_tokenizer::decode(nm)?)
                }
            })
            .collect::<Result<_>>()
    })?;

    // Flatten the per-block vectors into whole-file streams. `n` is untrusted
    // (read straight from the stream), so size these hints fallibly — a corrupt
    // count must error, not abort the process on a multi-terabyte allocation.
    let block_reads: Vec<usize> = seq_dec.iter().map(Vec::len).collect();
    let mut cl_reads: Vec<Vec<u8>> = reserve_checked(n)?;
    for blk in seq_dec {
        cl_reads.extend(blk);
    }
    // Per quality block: (per-read lengths, quality bytes). A block coded from the
    // quality table takes both from the sequence just decoded.
    let qual_dec = decode_clustered_quality(
        pool,
        &qual_payloads,
        qtable,
        &cl_reads,
        &block_reads,
        &flip,
        &perm_c,
        keep_order,
    )?;
    let mut names: Vec<Vec<u8>> = reserve_checked(if regen { 0 } else { n })?;
    let mut lens: Vec<u32> = reserve_checked(n)?;
    let mut quals: Vec<u8> = Vec::new();
    for (nm, (ls, qs)) in name_dec.into_iter().zip(qual_dec) {
        names.extend(nm);
        lens.extend(ls);
        quals.extend(qs);
    }
    let names_ok = if regen {
        names.is_empty()
    } else {
        names.len() == n
    };
    if cl_reads.len() != n || !names_ok || lens.len() != n {
        return Err(Error::Malformed("reordered stream length disagreement"));
    }
    Ok(ReorderStreams {
        n,
        n_blocks,
        flip,
        perm_c,
        cl_reads,
        names,
        lens,
        quals,
        template,
        output_digest,
    })
}

/// Decode the stored global permutation (four rANS-coded byte planes of `n`
/// u32s) back to the per-clustered-position original indices.
pub(crate) fn decode_permutation(perm_c: &[u8], n: usize) -> Result<Vec<u32>> {
    // The permutation is four byte-planes of `n` u32s, so `n * 4` is not an
    // estimate — it is the only length this can be, and it was already being
    // checked one line down. Checking it BEFORE the decode is what makes it a
    // bound: the length in the stream header is untrusted, and unbounded
    // `decode` allocates whatever it claims. The container CRCs each payload
    // first, but a CRC detects accidents, not a crafted archive.
    let pb = fqxv_rans::decode_bounded(perm_c, n.saturating_mul(4))
        .map_err(|_| Error::Malformed("bad permutation"))?;
    if pb.len() != n * 4 {
        return Err(Error::Malformed("permutation length mismatch"));
    }
    Ok((0..n)
        .map(|i| u32::from_le_bytes([pb[i], pb[n + i], pb[2 * n + i], pb[3 * n + i]]))
        .collect())
}

/// Whether clustered read `j` was stored reverse-complemented, per the decoded
/// flip bitmap.
pub(crate) fn flip_bit(flip: &[u8], j: usize) -> bool {
    flip.get(j / 8).copied().unwrap_or(0) >> (j % 8) & 1 == 1
}

/// Place each clustered read (un-flipped) at its original position via the
/// stored permutation, yielding the reads in original order. The core of
/// [`unpermute_sequences`], shared with the stream-selective decode path.
pub(crate) fn unpermute_reads(
    cl_reads: Vec<Vec<u8>>,
    flip: &[u8],
    perm_c: &[u8],
    n: usize,
) -> Result<Vec<Vec<u8>>> {
    let perm = decode_permutation(perm_c, n)?;
    let mut seq_orig: Vec<Vec<u8>> = vec![Vec::new(); n];
    for (j, mut seq) in cl_reads.into_iter().enumerate() {
        if flip_bit(flip, j) {
            seq = fqxv_reorder::revcomp(&seq);
        }
        let dest = perm
            .get(j)
            .copied()
            .ok_or(Error::Malformed("permutation out of range"))? as usize;
        *seq_orig
            .get_mut(dest)
            .ok_or(Error::Malformed("permutation out of range"))? = seq;
    }
    Ok(seq_orig)
}

/// Un-permute a `keep_order` reorder archive: place each clustered sequence
/// (un-flipped) at its original position via the stored permutation, yielding the
/// sequences in original order. Consumes `s.cl_reads`.
pub(crate) fn unpermute_sequences(s: &mut ReorderStreams) -> Result<Vec<Vec<u8>>> {
    unpermute_reads(std::mem::take(&mut s.cl_reads), &s.flip, &s.perm_c, s.n)
}

/// Decode a whole-file globally-clustered reorder archive to interleaved FASTQ on
/// a single writer (see [`compress_reordered_whole`]). `r` is positioned just past
/// the header. `keep_order` (from `FLAG_KEEP_ORDER`) selects the mode: un-permute
/// into original order, or emit in clustered order. `group_size` is recorded in
/// the returned [`Stats`]; grouped archives are always `keep_order`, so their
/// records emerge in original spot-interleaved order. `has_reference` (the
/// `FLAG_GLOBAL_REFERENCE` bit) says whether a shared reference frame is present.
pub(crate) fn decode_reordered_whole<R: Read, W: Write>(
    r: R,
    writer: W,
    threads: usize,
    keep_order: bool,
    group_size: u8,
    has_reference: bool,
    qtable: Option<&QualityTable>,
) -> Result<Stats> {
    let pool = build_pool(threads)?;
    let mut w = BufWriter::new(writer);
    let mut out_bytes = 0;
    let decoded = decode_reordered_each(
        r,
        &pool,
        keep_order,
        group_size,
        has_reference,
        qtable,
        |name, seq, qual| {
            out_bytes += write_fastq(&mut w, name, seq, qual)?;
            Ok(())
        },
    );
    w.flush()?;
    Ok(Stats {
        out_bytes,
        ..decoded?
    })
}

/// [`decode_reordered_whole`], handing each record's `(name, seq, qual)` to `emit`
/// instead of writing it. The whole-output digest is checked after the last record.
/// [`Stats::out_bytes`] is left at 0 for the caller, who knows what it writes.
pub(crate) fn decode_reordered_each<R: Read>(
    r: R,
    pool: &rayon::ThreadPool,
    keep_order: bool,
    group_size: u8,
    has_reference: bool,
    qtable: Option<&QualityTable>,
    mut emit: impl FnMut(&[u8], &[u8], &[u8]) -> Result<()>,
) -> Result<Stats> {
    let mut s = read_reordered_streams(r, pool, has_reference, keep_order, qtable)?;
    let n = s.n;
    let n_blocks = s.n_blocks;
    let expected_digest = s.output_digest;
    let mut od = OutputDigest::new();
    if keep_order {
        // Un-permute, then emit in original order against the original-order
        // names/quality.
        let seq_orig = unpermute_sequences(&mut s)?;
        let mut qoff = 0usize;
        for i in 0..n {
            let l = s.lens[i] as usize;
            let qual = s
                .quals
                .get(qoff..qoff + l)
                .ok_or(Error::Malformed("quality underrun"))?;
            qoff += l;
            if seq_orig[i].len() != l {
                return Err(Error::Malformed("reordered sequence length mismatch"));
            }
            od.push(&s.names[i], &seq_orig[i], qual);
            emit(&s.names[i], &seq_orig[i], qual)?;
        }
    } else {
        // Reads emerge in clustered order; names/quality were coded clustered too.
        // Un-flip the reverse-complemented reads (sequence and quality) to restore
        // each record's original content, then emit in clustered order.
        let template = s.template.take();
        let cl_reads = std::mem::take(&mut s.cl_reads);
        let mut qoff = 0usize;
        for (j, mut seq) in cl_reads.into_iter().enumerate() {
            let l = s.lens[j] as usize;
            let mut qual = s
                .quals
                .get(qoff..qoff + l)
                .ok_or(Error::Malformed("quality underrun"))?
                .to_vec();
            qoff += l;
            if seq.len() != l {
                return Err(Error::Malformed("reordered sequence length mismatch"));
            }
            if s.flip.get(j / 8).copied().unwrap_or(0) >> (j % 8) & 1 == 1 {
                seq = fqxv_reorder::revcomp(&seq);
                qual.reverse();
            }
            // Discard-order archives regenerate the name from the template at the
            // output position; otherwise use the clustered-order decoded name.
            let regen_name;
            let name: &[u8] = if let Some(t) = &template {
                regen_name = t.regenerate(j);
                &regen_name
            } else {
                &s.names[j]
            };
            od.push(name, &seq, &qual);
            emit(name, &seq, &qual)?;
        }
    }
    if od.finish() != expected_digest {
        return Err(Error::Corrupt {
            what: "reorder output digest".to_string(),
        });
    }
    Ok(Stats {
        reads: n as u64,
        blocks: n_blocks as u64,
        out_bytes: 0,
        group_size: group_size.max(1),
    })
}

/// Decode a grouped whole-file reorder archive, splitting the reads back into `g`
/// writers by their per-spot member. Only valid for `keep_order` archives (the
/// permutation reconstructs the mate interleaving); the caller guarantees this.
/// Record `i` in restored original order belongs to member `i % g`.
/// `has_reference` (the `FLAG_GLOBAL_REFERENCE` bit) says whether a shared
/// reference frame is present.
pub(crate) fn decode_reordered_split<R: Read, W: Write>(
    r: R,
    writers: &mut [W],
    threads: usize,
    g: usize,
    has_reference: bool,
    qtable: Option<&QualityTable>,
) -> Result<Stats> {
    let pool = build_pool(threads)?;
    let mut s = read_reordered_streams(r, &pool, has_reference, true, qtable)?;
    let n = s.n;
    let n_blocks = s.n_blocks;
    let expected_digest = s.output_digest;
    let seq_orig = unpermute_sequences(&mut s)?;
    let mut bufs: Vec<BufWriter<&mut W>> = writers.iter_mut().map(BufWriter::new).collect();
    let mut stats = Stats {
        reads: n as u64,
        blocks: n_blocks as u64,
        group_size: g as u8,
        ..Stats::default()
    };
    let mut od = OutputDigest::new();
    let mut qoff = 0usize;
    for i in 0..n {
        let l = s.lens[i] as usize;
        let qual = s
            .quals
            .get(qoff..qoff + l)
            .ok_or(Error::Malformed("quality underrun"))?;
        qoff += l;
        if seq_orig[i].len() != l {
            return Err(Error::Malformed("reordered sequence length mismatch"));
        }
        od.push(&s.names[i], &seq_orig[i], qual);
        let mut rec = Vec::with_capacity(l * 2 + s.names[i].len() + 8);
        write_record(&mut rec, &s.names[i], &seq_orig[i], qual);
        bufs[i % g].write_all(&rec)?;
        stats.out_bytes += rec.len() as u64;
    }
    for b in &mut bufs {
        b.flush()?;
    }
    // Split emits reads in original (i) order across the g writers, matching the
    // keep-order digest folded above.
    if od.finish() != expected_digest {
        return Err(Error::Corrupt {
            what: "reorder output digest".to_string(),
        });
    }
    Ok(stats)
}

/// Whole-file reorder records fully decoded into **output order** — the order
/// [`decompress`](super::decompress) emits them: original input order for
/// keep-order archives, clustered order otherwise. Sequences are in original
/// orientation (flips undone), quality bytes are un-reversed to match, and names
/// are template-regenerated where the archive carries one. Produced by
/// [`decode_reordered_records`] (full decode) and
/// [`decode_reordered_records_select`] (stream-selective) for the parallel
/// record visitor, which needs random access to every record at once rather
/// than a serial emission loop.
///
/// Under a partial [`StreamSelection`] a deselected stream's vectors are
/// **empty** (`names`/`seqs` length 0, `quals`+`qoffs` length 0) rather than
/// per-record-empty — record count comes from `n`, never from a stream length.
pub(crate) struct ReorderedRecords {
    /// Record count. Every populated stream below has exactly this many records.
    pub(crate) n: usize,
    /// Per-record name, output order; empty when names were deselected.
    pub(crate) names: Vec<Vec<u8>>,
    /// Per-record sequence (original orientation), output order; empty when
    /// sequence was deselected.
    pub(crate) seqs: Vec<Vec<u8>>,
    /// Flat quality bytes in output order/orientation; record `i` is
    /// `quals[qoffs[i]..qoffs[i + 1]]`. Empty when quality was deselected.
    pub(crate) quals: Vec<u8>,
    /// Cumulative per-record quality offsets (`n + 1` entries; empty when
    /// quality was deselected).
    pub(crate) qoffs: Vec<usize>,
    /// Number of coded blocks in the archive (for `Stats::blocks`).
    pub(crate) n_blocks: usize,
}

/// Decode a whole-file reorder archive into visit-ready [`ReorderedRecords`].
///
/// The entropy decode is block-parallel ([`read_reordered_streams`]); the
/// per-record normalization here (un-permuting, un-flipping sequence and
/// quality, template name regeneration) fans out on `pool` as well. The
/// archive's trailing output digest is verified — a serial but hash-only pass —
/// **before** returning, so a caller hands records to a visitor only after the
/// same end-to-end check the serial decode paths enforce. `r` is positioned
/// just past the header; `keep_order`/`has_reference` are the header's
/// `FLAG_KEEP_ORDER`/`FLAG_GLOBAL_REFERENCE` bits.
pub(crate) fn decode_reordered_records<R: Read>(
    r: R,
    pool: &rayon::ThreadPool,
    keep_order: bool,
    has_reference: bool,
    qtable: Option<&QualityTable>,
) -> Result<ReorderedRecords> {
    let mut s = read_reordered_streams(r, pool, has_reference, keep_order, qtable)?;
    let n = s.n;
    let n_blocks = s.n_blocks;
    let expected_digest = s.output_digest;

    let (names, seqs, quals) = if keep_order {
        // Un-permute into original order; names/lens/quals were coded in
        // original order already.
        let seqs = unpermute_sequences(&mut s)?;
        for i in 0..n {
            if seqs[i].len() != s.lens[i] as usize {
                return Err(Error::Malformed("reordered sequence length mismatch"));
            }
        }
        (
            std::mem::take(&mut s.names),
            seqs,
            std::mem::take(&mut s.quals),
        )
    } else {
        // Clustered order throughout: un-flip the reverse-complemented reads
        // (sequence and quality) to restore each record's original content.
        let template = s.template.take();
        let flip = std::mem::take(&mut s.flip);
        let mut seqs = std::mem::take(&mut s.cl_reads);
        let mut quals = std::mem::take(&mut s.quals);
        for j in 0..n {
            if seqs[j].len() != s.lens[j] as usize {
                return Err(Error::Malformed("reordered sequence length mismatch"));
            }
        }
        let total: usize = s.lens.iter().map(|&l| l as usize).sum();
        if total > quals.len() {
            return Err(Error::Malformed("quality underrun"));
        }
        pool.install(|| {
            seqs.par_iter_mut().enumerate().for_each(|(j, sq)| {
                if flip_bit(&flip, j) {
                    *sq = fqxv_reorder::revcomp(sq);
                }
            });
        });
        {
            // Disjoint per-read destinations split off the flat buffer up front
            // (a few pointer moves), so the parallel un-reversal needs no
            // `unsafe` and each worker touches only its own slice — the same
            // pattern the clustered-sequence fill uses on the encode side.
            let mut dsts: Vec<&mut [u8]> = Vec::with_capacity(n);
            let mut rest: &mut [u8] = &mut quals;
            for j in 0..n {
                let (head, tail) = rest.split_at_mut(s.lens[j] as usize);
                dsts.push(head);
                rest = tail;
            }
            pool.install(|| {
                dsts.par_iter_mut().enumerate().for_each(|(j, q)| {
                    if flip_bit(&flip, j) {
                        q.reverse();
                    }
                });
            });
        }
        // Discard-order archives with a template carry no name stream; each
        // output name is regenerated at its position. Pure, so it fans out.
        let names = match &template {
            Some(t) => pool.install(|| (0..n).into_par_iter().map(|j| t.regenerate(j)).collect()),
            None => std::mem::take(&mut s.names),
        };
        (names, seqs, quals)
    };

    // Everything below indexes these by record.
    if names.len() != n || seqs.len() != n {
        return Err(Error::Malformed("reordered stream length disagreement"));
    }

    // Cumulative quality offsets; every slice below is in range once the total
    // fits (the serial paths tolerate trailing extra bytes, so only underrun is
    // an error — mirrored here).
    let mut qoffs = Vec::with_capacity(n + 1);
    let mut acc = 0usize;
    for sq in &seqs {
        qoffs.push(acc);
        acc += sq.len();
    }
    qoffs.push(acc);
    if acc > quals.len() {
        return Err(Error::Malformed("quality underrun"));
    }

    // Whole-output content digest, folded in output order exactly as the serial
    // decode paths do. The fold itself is inherently serial (a rolling xxh3),
    // but it is hash-only — all per-record materialization already happened in
    // parallel above.
    let mut od = OutputDigest::new();
    for i in 0..n {
        od.push(&names[i], &seqs[i], &quals[qoffs[i]..qoffs[i + 1]]);
    }
    if od.finish() != expected_digest {
        return Err(Error::Corrupt {
            what: "reorder output digest".to_string(),
        });
    }

    Ok(ReorderedRecords {
        n,
        names,
        seqs,
        quals,
        qoffs,
        n_blocks,
    })
}

/// Selection-aware [`decode_reordered_records`]: materialize only the streams
/// `sel` asks for, *skipping* — never entropy-decoding — the rest (via
/// [`read_reordered_streams_select`]), for the parallel record visitor.
/// Deselected streams come back as empty vectors in the returned
/// [`ReorderedRecords`].
///
/// A full selection delegates to [`decode_reordered_records`], keeping the
/// whole-output digest check bit-for-bit. Any *partial* selection skips that
/// digest fold: it spans all three streams jointly, so it cannot be recomputed
/// unless everything was decoded — the same contract as the serial
/// [`decompress_records_select`](super::decompress_records_select) path (each
/// stream that *is* decoded still went through its frame CRC).
pub(crate) fn decode_reordered_records_select<R: Read>(
    r: R,
    pool: &rayon::ThreadPool,
    keep_order: bool,
    has_reference: bool,
    qtable: Option<&QualityTable>,
    sel: StreamSelection,
) -> Result<ReorderedRecords> {
    if sel == StreamSelection::ALL {
        return decode_reordered_records(r, pool, keep_order, has_reference, qtable);
    }
    let mut s = read_reordered_streams_select(r, pool, keep_order, has_reference, qtable, sel)?;
    let n = s.n;
    let n_blocks = s.n_blocks;
    let regen = s.template.is_some();

    // Sequences into output order: un-permute (keep-order) or un-flip in place
    // (discard-order), exactly as the full decode does — in parallel.
    let seqs: Vec<Vec<u8>> = if sel.sequence {
        if keep_order {
            unpermute_reads(std::mem::take(&mut s.cl_reads), &s.flip, &s.perm_c, n)?
        } else {
            let mut seqs = std::mem::take(&mut s.cl_reads);
            let flip = &s.flip;
            pool.install(|| {
                seqs.par_iter_mut().enumerate().for_each(|(j, sq)| {
                    if flip_bit(flip, j) {
                        *sq = fqxv_reorder::revcomp(sq);
                    }
                });
            });
            seqs
        }
    } else {
        Vec::new()
    };

    // Quality into output order/orientation with cumulative offsets. Keep-order
    // quality is stored in original order already; discard-order un-reverses
    // flipped reads over disjoint slices split off up front (no `unsafe`), the
    // same pattern as the full decode.
    let (quals, qoffs) = if sel.quality {
        let mut quals = std::mem::take(&mut s.quals);
        let mut qoffs = Vec::with_capacity(n + 1);
        let mut acc = 0usize;
        for &l in &s.lens {
            qoffs.push(acc);
            acc = acc
                .checked_add(l as usize)
                .ok_or(Error::Malformed("read length overflow"))?;
        }
        qoffs.push(acc);
        if acc > quals.len() {
            return Err(Error::Malformed("quality underrun"));
        }
        if !keep_order {
            let mut dsts: Vec<&mut [u8]> = Vec::with_capacity(n);
            let mut rest: &mut [u8] = &mut quals;
            for j in 0..n {
                let (head, tail) = rest.split_at_mut(s.lens[j] as usize);
                dsts.push(head);
                rest = tail;
            }
            let flip = &s.flip;
            pool.install(|| {
                dsts.par_iter_mut().enumerate().for_each(|(j, q)| {
                    if flip_bit(flip, j) {
                        q.reverse();
                    }
                });
            });
        }
        (quals, qoffs)
    } else {
        (Vec::new(), Vec::new())
    };

    // When both sequence and quality were decoded their per-read lengths must
    // agree — the same cross-check the serial selective path applies.
    if sel.sequence && sel.quality {
        for i in 0..n {
            if seqs[i].len() != s.lens[i] as usize {
                return Err(Error::Malformed("reordered sequence length mismatch"));
            }
        }
    }

    // Names into output order. A keep-order archive has no name template
    // (`read_name_template` refuses one).
    let names: Vec<Vec<u8>> = if sel.names && !regen {
        std::mem::take(&mut s.names)
    } else if sel.names && !keep_order {
        match &s.template {
            Some(t) => pool.install(|| (0..n).into_par_iter().map(|j| t.regenerate(j)).collect()),
            None => Vec::new(),
        }
    } else {
        Vec::new()
    };

    Ok(ReorderedRecords {
        n,
        names,
        seqs,
        quals,
        qoffs,
        n_blocks,
    })
}

/// Rolling xxh3-64 over reads in output order — the whole-file reorder layout's
/// analog of the plain layout's per-block, per-stream [`stream_digests`] (that
/// layout splits reads across seq/name/quality partitions, so there is no single
/// block to digest). Encode
/// folds the reads it *will* emit (original order for keep-order; clustered order,
/// original orientation, with template-regenerated names otherwise); decode folds
/// the reads it *actually* emits and compares. A mismatch means the reorder codec
/// stack (clustering, contig assembly, permutation, flips) round-tripped into
/// wrong output. Per-read name/seq lengths are folded to pin boundaries; the read
/// count is folded last so a short/long read set can't collide. `qual.len()`
/// equals `seq.len()` per read.
pub(crate) struct OutputDigest {
    h: Xxh3,
    n: u64,
}

impl OutputDigest {
    fn new() -> Self {
        OutputDigest {
            h: Xxh3::new(),
            n: 0,
        }
    }
    fn push(&mut self, name: &[u8], seq: &[u8], qual: &[u8]) {
        self.h.update(&(name.len() as u32).to_le_bytes());
        self.h.update(name);
        self.h.update(&(seq.len() as u32).to_le_bytes());
        self.h.update(seq);
        self.h.update(qual);
        self.n += 1;
    }
    fn finish(mut self) -> u64 {
        self.h.update(&self.n.to_le_bytes());
        self.h.digest()
    }
}

/// Fold quality through the active binning table so a content digest covers the
/// *stored* (post-binning) bytes that decode reconstructs — not the original
/// input. Borrows unchanged when lossless. Mirrors the per-block digest's rule.
pub(crate) fn apply_binning(qual: &[u8], binning: QualityBinning) -> Cow<'_, [u8]> {
    match binning {
        QualityBinning::Lossless => Cow::Borrowed(qual),
        b => Cow::Owned(qual.iter().map(|&q| b.apply(q)).collect()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fqxv_reorder::GlobalReference;

    fn sample_reference() -> GlobalReference {
        // Three ACGT contigs; from_lens_seq validates the lengths sum to seq.len().
        let seq = b"ACGTACGTACGTTTTTGGGGCCCCAAAATTTTACACACACGTGTGTGT".to_vec();
        GlobalReference::from_lens_seq(&[16, 16, 16], seq).unwrap()
    }

    #[test]
    fn reference_frame_roundtrips_both_methods() {
        let r = sample_reference();

        // Default frame round-trips; the never-worse gate picks PACK or SEQPAR.
        let frame = encode_reference_frame(&r, 8).unwrap();
        assert!(matches!(frame[0], REF_METHOD_PACK | REF_METHOD_SEQPAR));
        let back = decode_reference_frame(&frame).unwrap();
        assert_eq!(back.raw_bases(), r.raw_bases());
        assert_eq!(back.contig_lens(), r.contig_lens());

        // The PACK method decodes when forced directly.
        let mut pack_frame = vec![REF_METHOD_PACK];
        pack_frame.extend_from_slice(&r.encode_packed().unwrap());
        let pack_back = decode_reference_frame(&pack_frame).unwrap();
        assert_eq!(pack_back.raw_bases(), r.raw_bases());
        assert_eq!(pack_back.contig_lens(), r.contig_lens());

        // The whole-reference (single-pass) method still decodes.
        let mut seq_frame = vec![REF_METHOD_SEQ];
        seq_frame.extend_from_slice(&r.encode(8, 0, 0).unwrap());
        let seq_back = decode_reference_frame(&seq_frame).unwrap();
        assert_eq!(seq_back.raw_bases(), r.raw_bases());
        assert_eq!(seq_back.contig_lens(), r.contig_lens());

        // Block-parallel output is identical regardless of the block count
        // (fixed contig-index boundaries) — spot-check a couple of block counts
        // decode to the same reference.
        for nb in [1usize, 3, 7] {
            let payload = r.encode_blocked(8, nb).unwrap();
            let rt = GlobalReference::decode_blocked(&payload).unwrap();
            assert_eq!(rt.raw_bases(), r.raw_bases());
            assert_eq!(rt.contig_lens(), r.contig_lens());
        }
    }

    #[test]
    fn reference_frame_rejects_bad_method() {
        assert!(decode_reference_frame(&[]).is_err());
        assert!(decode_reference_frame(&[0xff, 1, 2, 3]).is_err());
    }
}
