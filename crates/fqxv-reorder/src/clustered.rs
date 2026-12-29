//! Clustered contig-assembly sequence codec (the `encode_clustered` path).

use super::*;

/// Assemble reads that are already in clustered, left-to-right order (via
/// [`plan`]) into contigs and code them against a growing consensus reference.
///
/// A read is one of: `MATCH` (identical to the previous read); `CONTIG` (it
/// overlaps the current contig at the shift implied by the shared minimizer
/// [`Plan::anchor`] — store the overlap's mismatches and the novel tail, which
/// extends the reference); or `LITERAL` (seeds a new contig, coded with the
/// [`fqxv_seq`] model). This captures the shifted overlaps of deep coverage —
/// a read matches the consensus of all reads before it on the contig, not just
/// its immediate predecessor. Byte-exact.
pub fn encode_clustered(reads: &[&[u8]], anchors: &[u32], seq_order: usize) -> Result<Vec<u8>> {
    let mut block = BlockWriter::default();
    let (mut novel, mut lit_seq, mut lit_lens): (Vec<u8>, Vec<u8>, Vec<u32>) =
        (Vec::new(), Vec::new(), Vec::new());

    // The current contig: a growing plurality-consensus reference (one voting
    // `Column` per position). `ref_anchor` is the shared minimizer's position in
    // it (the seed read's anchor); `prev_off` delta-codes offsets.
    let mut contig: Vec<Column> = Vec::new();
    let mut ref_anchor: u32 = 0;
    let mut prev_off: usize = 0;
    // Reused across reads so per-read placement is malloc-free (see `place_on_contig`).
    let mut mism: Vec<usize> = Vec::new();

    for (i, &cur) in reads.iter().enumerate() {
        if i > 0 && cur == reads[i - 1] {
            block.ops.push(OP_MATCH);
            continue;
        }
        // Place `cur` on the contig (shared-minimizer anchor, small indel-rescue
        // window). See `place_on_contig`; mismatch positions land in `mism`.
        let placed = place_on_contig(&contig, cur, anchors[i], ref_anchor, &mut mism);
        match placed {
            Some((off, overlap)) => {
                block.placed(off as i64 - prev_off as i64, cur, &mism);
                novel.extend_from_slice(&cur[overlap..]);
                // Fold this read into the consensus for the reads that follow.
                fold_read(&mut contig, cur, off, overlap);
                prev_off = off;
            }
            None => {
                block.ops.push(OP_LITERAL);
                lit_seq.extend_from_slice(cur);
                lit_lens.push(cur.len() as u32);
                contig = seed_contig(cur);
                ref_anchor = anchors[i];
                prev_off = 0;
            }
        }
    }

    let rest = [
        fqxv_seq::encode(&[novel.len() as u32], &novel, seq_order)?,
        fqxv_seq::encode(&lit_lens, &lit_seq, seq_order)?,
    ];
    block.finish(V2, reads.len(), &rest)
}

/// Op-mix tally from the clustered contig-assembly codec — a diagnostic that
/// replays [`encode_clustered`]'s classification and consensus updates exactly
/// (via the shared `place_on_contig`) but skips entropy coding, so the counts
/// reflect what the real encoder does. A high `literals` / `literal_bases` share
/// is the signal that clustering is leaving cross-read redundancy uncaptured.
///
/// Call it per block on the same clustered, oriented slices the container feeds
/// [`encode_clustered`]; the contig resets at each call, matching the per-block
/// encoding. Fields are additive across blocks (see [`OpStats::merge`]).
#[derive(Debug, Default, Clone)]
pub struct OpStats {
    /// Reads seen.
    pub reads: usize,
    /// Reads coded as `MATCH` (byte-identical to the previous read).
    pub matches: usize,
    /// Reads placed on a contig (`CONTIG`).
    pub contigs: usize,
    /// Reads that seeded a fresh contig (`LITERAL`) — context-coded from scratch.
    pub literals: usize,
    /// Total substitution mismatches across all `CONTIG` reads.
    pub contig_mismatches: u64,
    /// Total overlap bases coded differentially (as offset + mismatches).
    pub contig_overlap_bases: u64,
    /// Total novel-tail bases (the `CONTIG` overhang past the contig) — these go
    /// to the `fqxv_seq` context model, so they cost like literal bases.
    pub novel_tail_bases: u64,
    /// Total bases in `LITERAL` reads — context-coded from scratch.
    pub literal_bases: u64,
    /// Total bases in `MATCH` reads — coded for free (one op symbol).
    pub match_bases: u64,
    /// All bases seen (overlap + novel tail + literal + match).
    pub total_bases: u64,
}

impl OpStats {
    /// Add another block's tally into this one.
    pub fn merge(&mut self, o: &OpStats) {
        self.reads += o.reads;
        self.matches += o.matches;
        self.contigs += o.contigs;
        self.literals += o.literals;
        self.contig_mismatches += o.contig_mismatches;
        self.contig_overlap_bases += o.contig_overlap_bases;
        self.novel_tail_bases += o.novel_tail_bases;
        self.literal_bases += o.literal_bases;
        self.match_bases += o.match_bases;
        self.total_bases += o.total_bases;
    }
}

/// Classify a clustered, oriented block of reads exactly as [`encode_clustered`]
/// would and return the [`OpStats`] tally — no entropy coding, no output. `reads`
/// and `anchors` are the same slices the container passes to `encode_clustered`.
pub fn op_stats(reads: &[&[u8]], anchors: &[u32]) -> OpStats {
    let mut st = OpStats::default();
    let mut contig: Vec<Column> = Vec::new();
    let mut ref_anchor: u32 = 0;
    let mut mism: Vec<usize> = Vec::new();
    for (i, &cur) in reads.iter().enumerate() {
        st.reads += 1;
        st.total_bases += cur.len() as u64;
        if i > 0 && cur == reads[i - 1] {
            st.matches += 1;
            st.match_bases += cur.len() as u64;
            continue;
        }
        match place_on_contig(&contig, cur, anchors[i], ref_anchor, &mut mism) {
            Some((off, overlap)) => {
                st.contigs += 1;
                st.contig_mismatches += mism.len() as u64;
                st.contig_overlap_bases += overlap as u64;
                st.novel_tail_bases += (cur.len() - overlap) as u64;
                fold_read(&mut contig, cur, off, overlap);
            }
            None => {
                st.literals += 1;
                st.literal_bases += cur.len() as u64;
                contig = seed_contig(cur);
                ref_anchor = anchors[i];
            }
        }
    }
    st
}

/// Decode a stream produced by [`encode_clustered`], returning the reads in the
/// same (clustered) order.
pub fn decode_clustered(src: &[u8]) -> Result<Vec<Vec<u8>>> {
    let (mut block, [s_novel, s_lit]) = BlockReader::new(src, V2)?;
    let mut novel = Bases::new(fqxv_seq::decode(s_novel)?.1, "novel underrun");
    let mut literals = Literals::decode(s_lit)?;

    // The current contig, voted identically to the encoder.
    let mut contig: Vec<Column> = Vec::new();
    let mut prev_off: usize = 0;

    for i in 0..block.n {
        match block.op(i)? {
            OP_MATCH => block.repeat()?,
            OP_LITERAL => {
                let read = literals.next()?;
                contig = seed_contig(&read);
                prev_off = 0;
                block.push(read)?;
            }
            OP_CONTIG => {
                let off = block.offset(prev_off)?;
                let (read, overlap) = block.placed(&contig, |c| c.base, off, &mut novel)?;
                // Fold this read into the consensus, exactly as the encoder did.
                fold_read(&mut contig, &read, off, overlap);
                prev_off = off;
                block.push(read)?;
            }
            _ => return Err(Error::Malformed("unknown op")),
        }
    }
    Ok(block.reads)
}

// --- literal-rescue contig-assembly codec (prototype, version 3) -------------
//
// The version-2 codec above keeps a SINGLE active contig: a read that fails to
// place on it seeds a fresh contig and the old one is discarded. On deep data
// that strands ~15% of reads as LITERALs (context-coded from scratch) even
// though they overlap reads on an *earlier* contig — the redundancy SPRING's
// assembly captures. This codec keeps every contig alive and, before a read
// becomes a literal, looks it up against a k-mer index of all contigs so it can
// attach to whichever one it overlaps. The index is ENCODER-ONLY: each CONTIG
// read stores the contig it landed on (a small back-reference) plus its offset,
// so the decoder never searches — it just replays votes into the same contigs.
