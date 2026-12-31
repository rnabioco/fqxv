#![allow(clippy::print_stderr)]
//! Building the reference while coding reads against it, a chunk at a time.

use std::collections::HashSet;
use std::ops::Range;
use std::sync::atomic::{AtomicU16, AtomicUsize, Ordering::Relaxed};

use fqxv_bytes::write_varint;
use rayon::prelude::*;

use crate::align::{Alignment, MAX_PLACED, Placement, mates, template_length};
use crate::assemble::{Member, assemble, assemble_owned, scaffold};
use crate::bases;
use crate::copies::{self, Source};
use crate::external::{self, External, Mode};
use crate::histogram::Histogram;
use crate::index::Index;
use crate::kmer::K;
use crate::map::{FREE, LITERAL, MISMATCH, map_reads, remap};
use crate::patch::{self, Patch};
use crate::quality::ERROR_UNIT;
use crate::reads::Reads;
use crate::reference::{MAX_REFERENCE, Marks, PAD, Reference};
use crate::slice::{Matches, SLICE_SPOTS, encode_slice_matched, literal_bases, sort_position};
use crate::{Error, MAX_GROUP, Result};

/// Spots the first chunk should hold. It is large because small chunks assemble a
/// large genome into many short pieces.
pub const FIRST_CHUNK_SPOTS: usize = 24 << 20;
/// Spots every later chunk should hold.
pub const CHUNK_SPOTS: usize = 2 << 20;

/// Merging contigs samples 1 in 8 of their k-mers.
const CONTIG_SAMPLE_BITS: u32 = 3;
/// Working memory of assembly, in bytes per novel base. Human reads took about 2.4.
const BYTES_PER_NOVEL_BASE: usize = 3;
/// Most mate links kept for the next rewrite.
const MAX_LINKS: usize = 40_000_000;
/// Most bases of split reads kept for the next rewrite.
const MAX_BRIDGE_BASES: usize = 2 << 30;
/// A split read joins two contigs only if it covers at least this much of each.
const MIN_BRIDGE: usize = 34;

/// Settings of an [`Encoder`]. They change the output, but the decoder needs none of
/// them.
#[derive(Debug, Clone)]
pub struct Params {
    /// log2 of the k-mer sampling rate of the index.
    pub index_sample_bits: u32,
    /// log2 of the k-mer sampling rate when assembling reads. A read with no sampled
    /// k-mer is never joined to another, so very short reads need a low value.
    pub assembly_sample_bits: u32,
    /// Longest the reference may grow, padding included. At most
    /// [`MAX_REFERENCE`].
    pub max_reference: usize,
    /// Stop adding single reads to the reference after this many spots.
    pub single_read_spots: u64,
    /// Rewrite the reference after this many spots, in increasing order. It is also
    /// rewritten when 90% full.
    pub rewrite_after: Vec<u64>,
    /// Working memory, in bytes, that assembling one chunk's novel reads may take.
    /// Above it they are assembled in parts, which gives a larger reference. This
    /// does not count the reads themselves, the reference or its index.
    ///
    /// It is a setting, and never derived from the memory a machine has free, so that
    /// the same command gives the same bytes anywhere.
    pub assembly_memory: usize,
    /// Code the spots of each chunk in order of position instead of the order they came
    /// in. Smaller, but the order is lost: [`PendingChunk::order`] says where each went.
    pub sort_spots: bool,
    /// Keep note of where the reads match the reference, for [`PendingChunk::matches`].
    /// Unlike the rest this changes nothing that is stored.
    pub note_matches: bool,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            index_sample_bits: 4,
            assembly_sample_bits: 4,
            max_reference: MAX_REFERENCE,
            single_read_spots: 80 << 20,
            rewrite_after: vec![48 << 20, 112 << 20],
            assembly_memory: 24 << 30,
            sort_spots: false,
            note_matches: false,
        }
    }
}

/// One chunk, coded.
#[derive(Debug, Default)]
pub struct EncodedChunk {
    /// What the chunk adds to the reference, and its coverage histogram. Everything
    /// else in the chunk, and in later ones, needs it.
    pub extend: Vec<u8>,
    /// The bases of the chunk's literal reads, not coded yet.
    pub literals: ChunkBases,
    /// The slices of each block, in order.
    pub blocks: Vec<Vec<Vec<u8>>>,
    /// As [`PendingChunk::order`].
    pub order: Option<Vec<u32>>,
}

/// A chunk the encoder has taken in and is done with, but whose sequence additions
/// are not coded yet. [`PendingChunk::finish`] needs nothing from the [`Encoder`], so
/// it can run while the next chunk is encoded.
#[derive(Debug)]
pub struct PendingChunk {
    /// The head of [`EncodedChunk::extend`].
    extend: Vec<u8>,
    copies: copies::Parsed,
    /// The tail of [`EncodedChunk::extend`].
    histogram: Vec<u8>,
    literals: ChunkBases,
    blocks: Vec<Vec<Vec<u8>>>,
    order: Option<Vec<u32>>,
    /// For each block, if they are noted.
    matches: Option<Vec<Matches>>,
}

impl PendingChunk {
    /// The spots of the chunk, by the place they came in, in the order they are coded.
    /// `None` if that is the order they came in.
    #[must_use]
    pub fn order(&self) -> Option<&[u32]> {
        self.order.as_deref()
    }

    /// The slices of block `i`.
    ///
    /// # Panics
    /// If there is no such block.
    #[must_use]
    pub fn slices(&self, i: usize) -> &[Vec<u8>] {
        &self.blocks[i]
    }

    /// Literal bases in block `i`.
    ///
    /// # Panics
    /// If there is no such block.
    #[must_use]
    pub fn literals(&self, i: usize) -> usize {
        self.literals.of_block(i)
    }

    /// Take out where the reads of each block match the reference, as a decoder of the
    /// block's slices will see it. `None` without [`Params::note_matches`].
    #[must_use]
    pub fn matches(&mut self) -> Option<Vec<Matches>> {
        self.matches.take()
    }

    /// Roughly how many bytes the chunk will take, rather more than less.
    #[must_use]
    pub fn size_hint(&self) -> usize {
        let slices: usize = self.blocks.iter().flatten().map(Vec::len).sum();
        slices + self.copies.size_hint() + self.histogram.len() + self.literals.seq.len() / 4
    }

    /// Take out the literal bases, which need nothing else to be coded, and the
    /// [order](Self::order). What [`PendingChunk::finish`] gives is without them then,
    /// and can be made at the same time.
    #[must_use]
    pub fn detach(&mut self) -> (ChunkBases, Option<Vec<u32>>) {
        (std::mem::take(&mut self.literals), self.order.take())
    }

    /// Code what is left.
    ///
    /// # Errors
    /// If the sequence additions could not be coded.
    pub fn finish(self) -> Result<EncodedChunk> {
        let mut extend = self.extend;
        self.copies.encode(&mut extend)?;
        extend.extend_from_slice(&self.histogram);
        Ok(EncodedChunk {
            extend,
            literals: self.literals,
            blocks: self.blocks,
            order: self.order,
        })
    }
}

/// The bases of a chunk's literal reads, which its slices do not contain.
#[derive(Debug, Default)]
pub struct ChunkBases {
    seq: Vec<u8>,
    /// Bases of each slice of each block.
    counts: Vec<Vec<usize>>,
}

impl ChunkBases {
    /// Bases belonging to block `i`.
    ///
    /// # Panics
    /// If there is no such block.
    #[must_use]
    pub fn of_block(&self, i: usize) -> usize {
        self.counts[i].iter().sum()
    }

    /// Code them, for [`ChunkLiterals::decode`](crate::ChunkLiterals::decode).
    /// `omit(i)` says that block `i` will be stored some other way: its slices keep
    /// their places but get no bases.
    ///
    /// # Errors
    /// If the bases could not be coded.
    pub fn encode(mut self, omit: impl Fn(usize) -> bool) -> Result<Vec<u8>> {
        let (mut from, mut to) = (0, 0);
        for (i, block) in self.counts.iter_mut().enumerate() {
            let n = block.iter().sum::<usize>();
            if omit(i) {
                block.fill(0);
            } else {
                self.seq.copy_within(from..from + n, to);
                to += n;
            }
            from += n;
        }
        self.seq.truncate(to);
        let mut out = Vec::new();
        write_varint(
            &mut out,
            self.counts.iter().map(Vec::len).sum::<usize>() as u64,
        );
        for &n in self.counts.iter().flatten() {
            write_varint(&mut out, n as u64);
        }
        bases::encode_parts(&self.seq, self.seq.len(), &mut out)?;
        Ok(out)
    }
}

/// Which novel reads may enter the reference.
#[derive(Clone, Copy)]
struct Novelty {
    /// Cost above which a read is novel, besides what a perfect one costs, in
    /// hundredths of its length.
    percent: u32,
    /// Predicted errors above which a read stays out.
    max_errors: u32,
    /// Fewest reads in a contig worth keeping.
    min_reads: u32,
}

/// Reads that overlap another novel read.
const SHARED: Novelty = Novelty {
    percent: 30,
    max_errors: 2 * ERROR_UNIT,
    min_reads: 2,
};
/// Reads nothing overlaps yet, in the hope that a later one will.
const SINGLE: Novelty = Novelty {
    percent: 80,
    max_errors: ERROR_UNIT,
    min_reads: 1,
};

impl Novelty {
    fn applies(self, a: &Alignment, len: usize) -> bool {
        // A longer read is a literal whatever the reference holds.
        let limit = FREE + 2 * MISMATCH + len as u32 * self.percent / 100;
        (K..=MAX_PLACED).contains(&len) && u32::from(a.cost) > limit.min(LITERAL)
    }
}

/// What earlier chunks learned about how contigs connect, for the next rewrite.
#[derive(Debug, Default)]
struct Joins {
    /// Mates placed too far apart to be a pair, each as `position << 1 | reversed`.
    links: Vec<[u64; 2]>,
    /// Contig pairs that already have a split read.
    seen: HashSet<(u32, u32)>,
    /// One split read for each such pair, end to end.
    bridges: Vec<u8>,
    bridge_ends: Vec<usize>,
}

/// Where sequence of the external reference ends in the current one. For the meter.
pub(crate) static EXT_END: AtomicUsize = AtomicUsize::new(0);

/// log2 of the bases that share a count of depth.
const DEPTH_SHIFT: usize = 4;

/// PROTOTYPE: what the encoder keeps for an external reference.
#[derive(Debug)]
struct Outside {
    ext: &'static External,
    /// End of its sequence within the reference.
    end: usize,
    /// Bases of the learned reads that differ from it: `position << 2 | base`.
    votes: Vec<u64>,
    /// Learned reads over the middle of each stretch.
    depth: Vec<AtomicU16>,
    /// Sites with two bases, and the one that is not in the reference.
    mixed: Vec<Patch>,
    /// The reference without what was added, its index, and for each added contig the bits
    /// it saves, while that is found out.
    weighed: Option<(Reference, Index, Vec<f64>)>,
    /// The frame that opens the archive.
    frame: Option<Vec<u8>>,
}

/// Builds a shared reference from reads and codes them against it.
///
/// Feed it chunks in file order with [`encode_chunk`](Encoder::encode_chunk), and
/// after each one call [`rewrite`](Encoder::rewrite). The decoder must see the
/// results in the same order. The output depends on the reads, the chunk sizes and
/// the [`Params`], and never on the number of threads.
///
/// Coded like that, early chunks meet an incomplete reference, and its rewrites are
/// stored on top of it. Where reads can be held back, build the reference first: give
/// them to [`learn`](Encoder::learn), then call
/// [`end_learning`](Encoder::end_learning), then encode them all. The first chunk
/// stores the finished reference. The decoder sees no difference.
///
/// The first chunk should hold [`FIRST_CHUNK_SPOTS`] spots and the rest
/// [`CHUNK_SPOTS`], both cut at a block boundary.
#[derive(Debug)]
pub struct Encoder {
    params: Params,
    rf: Reference,
    index: Index,
    /// Where each contig starts.
    starts: Vec<u32>,
    joins: Joins,
    spots: u64,
    /// Rewrites done or given up on, of `params.rewrite_after`.
    rewrites: usize,
    /// Reference length after the last rewrite.
    rewritten_len: usize,
    /// Where the sequence that chunks coded so far have not stored starts.
    unstored: usize,
    /// Between [`learn`](Encoder::learn) and [`end_learning`](Encoder::end_learning).
    learning: bool,
    /// Spots the reference was built from that are still to be coded.
    known_spots: u64,
    outside: Option<Outside>,
}

impl Encoder {
    /// An encoder with an empty reference.
    ///
    /// # Errors
    /// If the parameters are out of range.
    pub fn new(params: Params) -> Result<Self> {
        if params.index_sample_bits.max(params.assembly_sample_bits) > 8
            || !(2 * PAD..=MAX_REFERENCE).contains(&params.max_reference)
        {
            return Err(Error::Input("encoder parameters out of range"));
        }
        let outside = external::get().map(|ext| Outside {
            ext,
            end: if ext.mode == Mode::Source {
                PAD
            } else {
                ext.seed().end()
            },
            votes: Vec::new(),
            depth: Vec::new(),
            mixed: Vec::new(),
            weighed: None,
            frame: None,
        });
        let seeded = outside.as_ref().filter(|o| o.ext.mode != Mode::Source);
        if let Some(o) = seeded {
            let rf = o.ext.seed().clone();
            let index = Index::build(&rf, params.index_sample_bits);
            let mut depth = Vec::new();
            depth.resize_with((rf.len() >> DEPTH_SHIFT) + 1, || AtomicU16::new(0));
            EXT_END.store(o.end, Relaxed);
            return Ok(Encoder {
                starts: Vec::new(),
                joins: Joins::default(),
                spots: 0,
                rewrites: 0,
                rewritten_len: rf.len(),
                unstored: rf.end(),
                learning: false,
                known_spots: 0,
                params,
                rf,
                index,
                outside: outside.map(|o| Outside { depth, ..o }),
            });
        }
        Ok(Encoder {
            outside,
            rf: Reference::new(),
            index: Index::new(params.index_sample_bits),
            starts: Vec::new(),
            joins: Joins::default(),
            spots: 0,
            rewrites: 0,
            rewritten_len: 0,
            unstored: PAD,
            learning: false,
            known_spots: 0,
            params,
        })
    }

    /// The reference as it stands.
    #[must_use]
    pub fn reference(&self) -> &Reference {
        &self.rf
    }

    /// Code a chunk of reads. `errors` is [`expected_errors`](crate::expected_errors)
    /// of each read, or empty if there are no qualities; it decides which reads may
    /// enter the reference, and decoding does not need it. `blocks` is the number of
    /// spots in each block.
    ///
    /// # Errors
    /// If the arguments do not agree on the number of reads.
    pub fn encode_chunk(
        &mut self,
        reads: &Reads,
        errors: &[u32],
        blocks: &[usize],
    ) -> Result<EncodedChunk> {
        self.begin_chunk(reads, errors, blocks)?.finish()
    }

    /// The part of [`Encoder::encode_chunk`] that changes the encoder. The chunk is
    /// coded once the result is finished; chunks may be finished in any order.
    /// For reads that were [learned](Encoder::learn) from, `errors` is not used.
    ///
    /// # Errors
    /// As [`Encoder::encode_chunk`].
    pub fn begin_chunk(
        &mut self,
        reads: &Reads,
        errors: &[u32],
        blocks: &[usize],
    ) -> Result<PendingChunk> {
        if blocks.iter().sum::<usize>() != reads.spots() {
            return Err(Error::Input("chunk pieces do not match the reads"));
        }
        if self.learning {
            return Err(Error::Input("still learning the reference"));
        }
        let old_end = self.unstored;
        let (alignments, mut patches) = if self.known_spots > 0 {
            let spots = reads.spots() as u64;
            self.known_spots = self
                .known_spots
                .checked_sub(spots)
                .ok_or(Error::Input("a chunk holds learned reads and others"))?;
            let alignments = map_reads(&self.rf, &self.index, reads)?;
            let patches = self.patch(reads, &alignments);
            (alignments, patches)
        } else {
            self.take_in(reads, errors)?
        };
        self.unstored = self.rf.end();
        // Patches to sequence this chunk stores are in it already.
        patches.retain(|p| (p.0 as usize) < old_end);

        let mut extend = Vec::new();
        let patches = patch::encode(&patches);
        write_varint(&mut extend, patches.len() as u64);
        extend.extend_from_slice(&patches);
        let new = (old_end, self.rf.end());
        write_varint(&mut extend, (new.1 - new.0) as u64);
        let source = Source::Before(&self.rf);
        let copies = copies::parse_all(&self.rf.seq, new, source, &self.index);
        let order = self
            .params
            .sort_spots
            .then(|| sorted_spots(&alignments, reads.group()));
        let hist = match order {
            Some(_) => Histogram::of_sorted(&self.rf, reads, &alignments),
            None => Histogram::of(&self.rf, reads, &alignments),
        };

        let slices = slices_of(blocks);
        let literals = literals_of(reads, &alignments, &slices, order.as_deref());
        let noted = self.params.note_matches;
        let coded: Vec<Vec<(Vec<u8>, Matches)>> = slices
            .into_par_iter()
            .map(|block| {
                block
                    .into_par_iter()
                    .map(|s| match &order {
                        Some(order) => {
                            let (reads, alignments) = gather(reads, &alignments, &order[s])?;
                            let spots = 0..reads.spots();
                            encode_slice_matched(&self.rf, &hist, &reads, &alignments, spots, noted)
                        }
                        None => encode_slice_matched(&self.rf, &hist, reads, &alignments, s, noted),
                    })
                    .collect()
            })
            .collect::<Result<_>>()?;
        let mut blocks = Vec::with_capacity(coded.len());
        let mut matches = Vec::with_capacity(coded.len());
        for block in coded {
            let mut whole = Matches::default();
            let mut own = Vec::with_capacity(block.len());
            for (slice, m) in block {
                whole.append(&m);
                own.push(slice);
            }
            blocks.push(own);
            matches.push(whole);
        }
        if external::metering() {
            external::print_tally();
        }
        Ok(PendingChunk {
            extend,
            copies,
            histogram: hist.encode(),
            literals,
            blocks,
            order,
            matches: noted.then_some(matches),
        })
    }

    /// Extend and correct the reference by a chunk of reads, and place them on it.
    /// Returns the corrections too.
    fn take_in(&mut self, reads: &Reads, errors: &[u32]) -> Result<(Vec<Alignment>, Vec<Patch>)> {
        if !(errors.is_empty() || errors.len() == reads.len()) {
            return Err(Error::Input("chunk pieces do not match the reads"));
        }
        let mut alignments = map_reads(&self.rf, &self.index, reads)?;
        self.grow(reads, errors, &mut alignments);
        self.spots += reads.spots() as u64;
        self.note_joins(reads, &alignments);
        self.note_votes(reads, &alignments);
        let patches = self.patch(reads, &alignments);
        Ok((alignments, patches))
    }

    /// Correct the reference where these reads outvote it.
    fn patch(&mut self, reads: &Reads, alignments: &[Alignment]) -> Vec<Patch> {
        let patches = patch::find(&self.rf, reads, alignments);
        for &(p, b) in &patches {
            self.rf.seq.set_code(p as usize, b);
        }
        patches
    }

    /// Build the reference from a chunk of reads without coding them. `errors` is as
    /// for [`encode_chunk`](Encoder::encode_chunk).
    ///
    /// After [`end_learning`](Encoder::end_learning), every read seen so far must be
    /// encoded, in order. That includes chunks encoded before the first call: what
    /// was coded for them is void, and must not be stored.
    ///
    /// # Errors
    /// If the arguments do not agree on the number of reads, or reads learned earlier
    /// are still to be encoded.
    pub fn learn(&mut self, reads: &Reads, errors: &[u32]) -> Result<()> {
        if self.known_spots > 0 {
            return Err(Error::Input("learned reads are still to be encoded"));
        }
        self.learning = true;
        if self.rewrite_due() {
            self.merge();
        }
        self.take_in(reads, errors)?;
        Ok(())
    }

    /// Note where reads differ from the external reference, and how many lie on it.
    fn note_votes(&mut self, reads: &Reads, alignments: &[Alignment]) {
        let Some(o) = self.outside.as_mut().filter(|o| !o.depth.is_empty()) else {
            return;
        };
        let (end, depth) = (o.end, &o.depth);
        let mut votes =
            patch::differences(&self.rf, reads, alignments, |p| (PAD..end).contains(&p));
        o.votes.append(&mut votes);
        let half = 1 << (DEPTH_SHIFT - 1);
        (0..reads.len())
            .into_par_iter()
            .with_min_len(4096)
            .for_each(|i| {
                let len = reads.read(i).len();
                for (from, to, at) in alignments[i].parts(len) {
                    let (lo, hi) = if at.rc {
                        (len - to, len - from)
                    } else {
                        (from, to)
                    };
                    let (lo, hi) = (at.pos as usize + lo, at.pos as usize + hi);
                    // Whatever is touched counts as used, by the lowest bit's worth at least.
                    for b in lo >> DEPTH_SHIFT..=(hi.max(lo + 1) - 1) >> DEPTH_SHIFT {
                        let mid = (b << DEPTH_SHIFT) + half;
                        let n = if (lo..hi).contains(&mid) { 2 } else { 1 };
                        // Sequence past the external reference is not counted.
                        let Some(d) = depth.get(b) else { break };
                        d.update(Relaxed, Relaxed, |x| x.saturating_add(n));
                    }
                }
            });
    }

    /// Correct the external sequence where the learned reads outvote it.
    fn settle_votes(&mut self) {
        let Some(o) = &mut self.outside else { return };
        let mut votes = std::mem::take(&mut o.votes);
        if external::number("FQXV_EXT_VOTE", 1) == 0 {
            return;
        }
        votes.par_sort_unstable();
        let (mut changed, mut mixed) = (0u64, 0u64);
        let least = external::number("FQXV_EXT_HET", 3).max(2) as u32;
        for at in votes.chunk_by(|a, b| a >> 2 == b >> 2) {
            let p = (at[0] >> 2) as usize;
            let now = self.rf.seq.code(p);
            let mut n = [0u32; 4];
            for v in at {
                n[(v & 3) as usize] += 1;
            }
            let others: u32 = (0..4)
                .filter(|&b| b != now)
                .map(|b| n[usize::from(b)])
                .sum();
            // Edges add at most one to twice the depth.
            let depth = u32::from(o.depth[p >> DEPTH_SHIFT].load(Relaxed)) / 2;
            let agree = depth.saturating_sub(others);
            let best = (0..4)
                .filter(|&b| b != now)
                .max_by_key(|&b| n[usize::from(b)]);
            let Some(best) = best else { continue };
            let m = n[usize::from(best)];
            if m >= agree + 2 {
                self.rf.seq.set_code(p, best);
                changed += 1;
            } else if m >= least && m * 5 >= depth {
                mixed += 1;
                o.mixed.push((p as u32, best));
            }
        }
        eprintln!(
            "EXT votes={} changed={changed} mixed_sites={mixed}",
            votes.len()
        );
    }

    /// Drop the external sequence no learned read lies on.
    fn keep_used(&mut self) {
        let Some(o) = &mut self.outside else { return };
        let gap = external::number("FQXV_EXT_GAP", 256);
        let mut kept: Vec<(usize, usize)> = Vec::new();
        for (b, d) in o.depth.iter().enumerate() {
            if d.load(Relaxed) == 0 {
                continue;
            }
            let (a, e) = (b << DEPTH_SHIFT, (b + 1) << DEPTH_SHIFT);
            let (a, e) = (a.max(PAD), e.min(o.end));
            match kept.last_mut() {
                Some(k) if a <= k.1 + gap => k.1 = e,
                _ if a < e => kept.push((a, e)),
                _ => {}
            }
        }
        let mut new = Reference::new();
        new.open();
        for &(a, e) in &kept {
            new.seq.extend_from(&self.rf.seq, a, e - a);
        }
        let mut pieces = kept.iter();
        let (mut piece, mut start) = (pieces.next(), PAD);
        for (p, _) in &mut o.mixed {
            while let Some(&(a, e)) = piece {
                if (*p as usize) < e {
                    *p = (*p as usize - a + start) as u32;
                    break;
                }
                start += e - a;
                piece = pieces.next();
            }
        }
        let end = new.seq.len();
        let (from, to) = (o.end, self.rf.end());
        new.seq.extend_from(&self.rf.seq, from, to - from);
        new.close();
        for s in &mut self.starts {
            *s = (*s as usize - from + end) as u32;
        }
        eprintln!(
            "EXT kept_pieces={} kept_bases={} novel_bases={}",
            kept.len(),
            end - PAD,
            to - from
        );
        o.end = end;
        EXT_END.store(end, Relaxed);
        self.rf = new;
        self.index = Index::new(self.params.index_sample_bits);
        self.index = Index::build(&self.rf, self.params.index_sample_bits);
    }

    /// PROTOTYPE: start finding out which added contigs are worth keeping. Every learned
    /// read has to be given to [`weigh`](Encoder::weigh) then. Returns whether to.
    pub fn begin_weighing(&mut self) -> bool {
        let Some(o) = self.outside.as_ref().filter(|o| o.ext.mode != Mode::Source) else {
            return false;
        };
        if external::number("FQXV_EXT_PRUNE", 0) == 0 {
            return false;
        }
        let mut bare = self.rf.clone();
        bare.seq.truncate(o.end);
        bare.close();
        self.rewrite_due();
        self.merge();
        let index = Index::build(&bare, self.params.index_sample_bits);
        let n = self.starts.len();
        if let Some(o) = &mut self.outside {
            o.weighed = Some((bare, index, vec![0.0; n]));
        }
        true
    }

    /// PROTOTYPE: note what the added contigs save these reads.
    ///
    /// # Errors
    /// If there are too many reads.
    #[allow(clippy::float_arithmetic)]
    pub fn weigh(&mut self, reads: &Reads) -> Result<()> {
        let Some((bare, index, mut saved)) = self.outside.as_mut().and_then(|o| o.weighed.take())
        else {
            return Ok(());
        };
        let with = map_reads(&self.rf, &self.index, reads)?;
        let without = map_reads(&bare, &index, reads)?;
        let g = reads.group();
        // Mismatches in a row cost about half of what the mapper takes them for, and no
        // read costs more than its bases.
        let bits = |a: &Alignment, len: usize| {
            let c = f64::from(a.cost);
            let c = if c > 67.0 { 67.0 + (c - 67.0) * 0.5 } else { c };
            c.min(2.0 * len as f64)
        };
        let gains: Vec<(u32, f64)> = (0..reads.spots())
            .into_par_iter()
            .with_min_len(4096)
            .flat_map_iter(|i| {
                let mut on = Vec::new();
                let mut gain = 0.0;
                for j in i * g..(i + 1) * g {
                    let len = reads.read(j).len();
                    gain += bits(&without[j], len) - bits(&with[j], len);
                    let places = [with[j].main(), with[j].first().map(|f| f.1)];
                    for p in places.into_iter().flatten() {
                        on.extend(self.contig_at(p.pos as usize + len / 2));
                    }
                }
                on.sort_unstable();
                on.dedup();
                let share = gain / on.len().max(1) as f64;
                on.into_iter().map(move |c| (c, share))
            })
            .collect();
        for (c, gain) in gains {
            saved[c as usize] += gain;
        }
        if let Some(o) = &mut self.outside {
            o.weighed = Some((bare, index, saved));
        }
        Ok(())
    }

    /// Drop the added contigs that save less than they cost.
    #[allow(clippy::float_arithmetic)]
    fn drop_light(&mut self) {
        let Some((_, _, saved)) = self.outside.as_mut().and_then(|o| o.weighed.take()) else {
            return;
        };
        let Some(ext) = self.outside.as_ref().map(|o| o.ext) else {
            return;
        };
        let index = Index::build(&ext.rf, self.params.index_sample_bits);
        let end = self.rf.end();
        let kept: Vec<Option<Vec<u8>>> = (0..self.starts.len())
            .into_par_iter()
            .map(|i| {
                let a = self.starts[i] as usize;
                let b = self.starts.get(i + 1).map_or(end, |&b| b as usize);
                let cost = copies::bits(&self.rf.seq, (a, b), Source::Other(&ext.rf), &index);
                (saved[i] > cost as f64).then(|| {
                    let mut v = Vec::new();
                    self.rf.seq.unpack_into(a, b - a, &mut v);
                    v
                })
            })
            .collect();
        let n = kept.len();
        let kept: Vec<Vec<u8>> = kept.into_iter().flatten().collect();
        let ext_end = self.outside.as_ref().map_or(PAD, |o| o.end);
        eprintln!(
            "EXT weighed contigs={n} bases={} kept={} bases={}",
            end - ext_end,
            kept.len(),
            kept.iter().map(Vec::len).sum::<usize>()
        );
        self.rf.seq.truncate(ext_end);
        self.rf.close();
        self.starts.clear();
        push_contigs(&mut self.rf, &mut self.starts, &kept, usize::MAX);
        self.index = Index::build(&self.rf, self.params.index_sample_bits);
        self.rewritten_len = self.rf.len();
    }

    /// Settle the reference and code it as copies of the external one.
    fn end_outside(&mut self) {
        let Some(ext) = self.outside.as_ref().map(|o| o.ext) else {
            return;
        };
        external::reset_tally();
        if ext.mode != Mode::Source {
            self.settle_votes();
            if ext.mode == Mode::Used {
                self.keep_used();
            }
            if let Some(o) = &mut self.outside {
                o.depth = Vec::new();
            }
        }
        let index = Index::build(&ext.rf, self.params.index_sample_bits);
        let mut out = Vec::new();
        write_varint(&mut out, (self.rf.end() - PAD) as u64);
        let new = (PAD, self.rf.end());
        copies::encode(&self.rf.seq, new, Source::Other(&ext.rf), &index, &mut out)
            .expect("prototype");
        let mixed = self.outside.as_mut().map(|o| std::mem::take(&mut o.mixed));
        if let Some(mixed) = mixed.filter(|m| !m.is_empty())
            && external::number("FQXV_EXT_HET", 0) > 0
        {
            let list = patch::encode(&mixed);
            eprintln!("EXT site_list={} sites={}", list.len(), mixed.len());
            out.extend_from_slice(&list);
            self.rf.marks = Some(Marks::new(mixed, self.rf.len()).into());
        }
        self.unstored = self.rf.end();
        eprintln!(
            "EXT reference_bases={} contigs={} frame={}",
            self.rf.end() - PAD,
            self.starts.len(),
            out.len()
        );
        if let Some(o) = &mut self.outside {
            o.frame = Some(out);
        }
    }

    /// Complete the reference that [`learn`](Encoder::learn) built.
    pub fn end_learning(&mut self) {
        self.learning |= self.outside.is_some();
        if self.learning {
            if self.outside.as_ref().is_some_and(|o| o.weighed.is_some()) {
                self.drop_light();
            } else {
                // This is the rewrite, if one is due.
                self.rewrite_due();
                self.merge();
            }
            self.learning = false;
            self.known_spots = self.spots;
            self.unstored = PAD;
            external::reset_tally();
            self.end_outside();
        }
    }

    /// Add novel reads to the reference and place them again.
    fn grow(&mut self, reads: &Reads, errors: &[u32], alignments: &mut [Alignment]) {
        let error = |i: usize| errors.get(i).copied().unwrap_or(0);
        let part = (self.params.assembly_memory / BYTES_PER_NOVEL_BASE).max(1);
        let splits = external::number("FQXV_EXT_SPLIT", 0) != 0;
        let (mut shared, single) = (SHARED, SINGLE);
        if self.outside.is_some() {
            shared.min_reads = external::number("FQXV_EXT_MINREADS", 2) as u32;
        }
        for kind in [shared, single] {
            if self.outside.is_some()
                && kind.min_reads == 1
                && external::number("FQXV_EXT_SINGLE", 1) == 0
            {
                break;
            }
            if kind.min_reads == 1 && self.spots >= self.params.single_read_spots {
                break;
            }
            // Take novel reads in file order, up to the memory budget at a time. What
            // one part adds may place reads the next would have held.
            let mut from = 0;
            while from < reads.len() && self.rf.len() < self.params.max_reference {
                let mut novel: Vec<usize> = (from..reads.len())
                    .into_par_iter()
                    .filter(|&i| {
                        !reads.is_tag(i)
                            && (kind.applies(&alignments[i], reads.read(i).len())
                                || splits && kind.min_reads > 1 && far_split(&alignments[i]))
                            && error(i) < kind.max_errors
                    })
                    .collect();
                let mut bases = 0;
                let fit = novel
                    .iter()
                    .take_while(|&&i| {
                        let before = bases;
                        bases += reads.read(i).len();
                        before < part
                    })
                    .count();
                from = novel.get(fit).copied().unwrap_or(reads.len());
                novel.truncate(fit);
                let old_end = self.rf.end();
                let bits = self.params.assembly_sample_bits;
                self.append(contigs_of(reads, &novel, kind.min_reads, bits));
                if self.rf.end() == old_end {
                    continue;
                }
                self.index.add(&self.rf, old_end);
                let g = reads.group();
                remap(&self.rf, &self.index, reads, alignments, |spot, al| {
                    al.iter().enumerate().any(|(j, a)| {
                        !reads.is_tag(j)
                            && (kind.applies(a, reads.read(spot * g + j).len())
                                || splits && kind.min_reads > 1 && far_split(a))
                    })
                });
            }
        }
    }

    /// Append contigs, or the longest of them if not all fit.
    fn append(&mut self, contigs: Vec<Vec<u8>>) {
        let room = self.params.max_reference.saturating_sub(self.rf.len());
        push_contigs(&mut self.rf, &mut self.starts, &contigs, room);
    }

    /// Whether another rewrite may come, so that it is worth remembering joins.
    fn may_rewrite(&self) -> bool {
        self.learning
            || self.rewrites < self.params.rewrite_after.len()
            || self.rf.len() > self.params.max_reference / 2
    }

    /// Remember what this chunk says about how contigs connect.
    fn note_joins(&mut self, reads: &Reads, alignments: &[Alignment]) {
        if !self.may_rewrite() {
            return;
        }
        let g = reads.group();
        let room = MAX_LINKS.saturating_sub(self.joins.links.len());
        let mut links: Vec<[u64; 2]> = (0..reads.spots())
            .into_par_iter()
            .with_min_len(4096)
            .filter_map(|i| {
                let (a, b) = pair_of(reads, i)?;
                let (x, y) = (alignments[i * g + a], alignments[i * g + b]);
                if x.placements() != 1 || y.placements() != 1 {
                    return None;
                }
                let (p, q) = (x.main()?, y.main()?);
                let (lp, lq) = (reads.read(i * g + a).len(), reads.read(i * g + b).len());
                if template_length(p, lp, q, lq).is_some() {
                    return None;
                }
                if self.outside.is_some()
                    && (self.contig_at(p.pos as usize).is_none()
                        || self.contig_at(q.pos as usize).is_none())
                {
                    return None;
                }
                Some([p, q].map(|p| u64::from(p.pos) << 1 | u64::from(p.rc)))
            })
            .collect();
        links.truncate(room);
        self.joins.links.append(&mut links);

        let bridges: Vec<((u32, u32), usize)> = (0..reads.len())
            .into_par_iter()
            .with_min_len(4096)
            .filter_map(|i| {
                let (at, first) = alignments[i].first()?;
                let main = alignments[i].main()?;
                let len = reads.read(i).len();
                if at < MIN_BRIDGE || at + MIN_BRIDGE > len {
                    return None;
                }
                // The contigs under the middle of each part.
                let contig = |p: Placement, i: usize| {
                    let at = p.pos as usize + if p.rc { len - 1 - i } else { i };
                    self.contig_at(at)
                };
                let (a, b) = (contig(first, at / 2)?, contig(main, (at + len) / 2)?);
                (a != b).then_some(((a.min(b), a.max(b)), i))
            })
            .collect();
        let j = &mut self.joins;
        for (contigs, i) in bridges {
            if j.bridges.len() < MAX_BRIDGE_BASES && j.seen.insert(contigs) {
                j.bridges.extend_from_slice(reads.read(i));
                j.bridge_ends.push(j.bridges.len());
            }
        }
    }

    /// The contig holding a reference position.
    fn contig_at(&self, pos: usize) -> Option<u32> {
        let after = self.starts.partition_point(|&s| s as usize <= pos);
        after.checked_sub(1).map(|c| c as u32)
    }

    /// Merge the contigs of the reference if it is time to, returning the new
    /// reference as copies of the old one. Drop the last chunk's reads first: this
    /// needs the memory.
    ///
    /// # Errors
    /// If the new reference could not be coded.
    pub fn rewrite(&mut self) -> Result<Option<Vec<u8>>> {
        if let Some(frame) = self.outside.as_mut().and_then(|o| o.frame.take()) {
            return Ok(Some(frame));
        }
        // A reference just learned is new, and not stored yet.
        if self.learning || self.known_spots > 0 || !self.rewrite_due() {
            return Ok(None);
        }
        let Some(old) = self.merge() else {
            return Ok(None);
        };
        let mut index = Index::new(self.params.index_sample_bits);
        index.add(&old, PAD);
        let mut out = Vec::new();
        write_varint(&mut out, (self.rf.end() - PAD) as u64);
        let new = (PAD, self.rf.end());
        copies::encode(&self.rf.seq, new, Source::Other(&old), &index, &mut out)?;
        self.unstored = self.rf.end();
        Ok(Some(out))
    }

    /// Whether it is time to merge contigs. Each of the times set counts once.
    fn rewrite_due(&mut self) -> bool {
        let due = self.params.rewrite_after[self.rewrites..]
            .iter()
            .take_while(|&&s| self.spots >= s)
            .count();
        self.rewrites += due;
        // Near the limit, rewrite again only once enough was added to be worth it.
        let full = self.rf.len() >= self.params.max_reference / 10 * 9
            && self.rf.len() - self.rewritten_len >= self.params.max_reference / 20;
        due > 0 || full
    }

    /// Merge the contigs of the reference, if that makes it better, and return the
    /// old one.
    fn merge(&mut self) -> Option<Reference> {
        if self.starts.is_empty() {
            return None;
        }
        self.index = Index::new(self.params.index_sample_bits);
        let contigs = self.merged();
        let mut new = Reference::new();
        if let Some(o) = self.outside.as_ref().filter(|o| o.end > PAD) {
            new = self.rf.clone();
            new.seq.truncate(o.end);
            new.close();
        }
        let mut starts = Vec::with_capacity(contigs.len());
        let room = self.params.max_reference - new.len();
        push_contigs(&mut new, &mut starts, &contigs, room);
        drop(contigs);
        // Split reads add some sequence of their own. That is worth it if they joined
        // enough contigs, and otherwise the old reference is as good.
        let better = new.len() < self.rf.len() || starts.len() * 10 <= self.starts.len() * 9;
        let old = better.then(|| {
            self.starts = starts;
            std::mem::replace(&mut self.rf, new)
        });
        self.rewritten_len = self.rf.len();
        self.index = Index::build(&self.rf, self.params.index_sample_bits);
        old
    }

    /// The contigs of the reference, merged where split reads join them and ordered by
    /// mate links. Forgets both.
    fn merged(&mut self) -> Vec<Vec<u8>> {
        let joins = std::mem::take(&mut self.joins);
        let end = self.rf.end();
        let old: Vec<Vec<u8>> = (0..self.starts.len())
            .into_par_iter()
            .map(|i| {
                let a = self.starts[i] as usize;
                let b = self.starts.get(i + 1).map_or(end, |&b| b as usize);
                let mut v = Vec::new();
                self.rf.seq.unpack_into(a, b - a, &mut v);
                v
            })
            .collect();
        let n = old.len();
        drop(joins.seen);
        let (bridges, ends) = (joins.bridges, joins.bridge_ends);
        let mut merged = assemble_owned(old, bridges, &ends, CONTIG_SAMPLE_BITS);
        // A split read that ended up alone adds nothing.
        merged.members.truncate(n);
        let sizes = merged.sizes();
        merged.retain(|c| sizes[c] > 0);
        let links: Vec<(Member, Member)> = joins
            .links
            .par_iter()
            .map(|l| {
                let [a, b] = l.map(|x| {
                    let c = self.contig_at((x >> 1) as usize).unwrap_or(0);
                    let (c, rc) = merged.members[c as usize]?;
                    Some((c, rc != (x & 1 == 1)))
                });
                (a, b)
            })
            .collect();
        scaffold(merged.contigs, &links)
    }
}

/// Whether a read is split with its parts apart, as across a splice junction.
fn far_split(a: &Alignment) -> bool {
    match (a.main(), a.first()) {
        (Some(m), Some((_, f))) => m.rc != f.rc || m.pos.abs_diff(f.pos) >= 64,
        _ => false,
    }
}

/// Append `contigs` to `rf`, noting where each starts. If they are longer than `room`
/// together, only the longest that fit are kept.
fn push_contigs(rf: &mut Reference, starts: &mut Vec<u32>, contigs: &[Vec<u8>], mut room: usize) {
    let mut shortest = 0;
    if contigs.iter().map(Vec::len).sum::<usize>() > room {
        let mut lens: Vec<usize> = contigs.iter().map(Vec::len).collect();
        lens.par_sort_unstable_by(|a, b| b.cmp(a));
        let mut sum = 0;
        shortest = lens
            .into_iter()
            .find(|l| {
                sum += l;
                sum > room
            })
            .unwrap_or(0);
    }
    rf.open();
    let mut at = rf.seq.len();
    let mut kept: Vec<&[u8]> = Vec::with_capacity(contigs.len());
    for c in contigs {
        if c.len() >= shortest && c.len() <= room && !c.is_empty() {
            room -= c.len();
            starts.push(at as u32);
            at += c.len();
            kept.push(c);
        }
    }
    rf.seq.extend_all(&kept);
    rf.close();
}

/// The two mates of spot `i`, as positions within it.
fn pair_of(reads: &Reads, i: usize) -> Option<(usize, usize)> {
    let g = reads.group();
    let mut lens = [0; MAX_GROUP];
    for (j, l) in lens[..g].iter_mut().enumerate() {
        *l = reads.read(i * g + j).len();
    }
    mates(&lens[..g])
}

/// Assemble the reads numbered `novel`, which is in order, into contigs of at least
/// `min_reads`.
fn contigs_of(reads: &Reads, novel: &[usize], min_reads: u32, sample_bits: u32) -> Vec<Vec<u8>> {
    let mut layout = {
        let seqs: Vec<&[u8]> = novel.iter().map(|&i| reads.read(i)).collect();
        assemble(&seqs, sample_bits)
    };
    if min_reads > 1 {
        let sizes = layout.sizes();
        layout.retain(|c| sizes[c] >= min_reads);
    }
    // Novel reads whose mate is novel too tell how contigs lie.
    let g = reads.group();
    let links: Vec<(Member, Member)> = novel
        .par_iter()
        .enumerate()
        .filter_map(|(k, &i)| {
            let (a, b) = pair_of(reads, i / g)?;
            if i % g != a {
                return None;
            }
            let ahead = novel[k + 1..]
                .iter()
                .take(g)
                .position(|&x| x == i - a + b)?;
            Some((layout.members[k], layout.members[k + 1 + ahead]))
        })
        .collect();
    scaffold(layout.contigs, &links)
}

/// The spots of every slice of every block.
fn slices_of(blocks: &[usize]) -> Vec<Vec<Range<usize>>> {
    let mut start = 0;
    blocks
        .iter()
        .map(|&n| {
            let end = start + n;
            let block = (start..end)
                .step_by(SLICE_SPOTS)
                .map(|a| a..(a + SLICE_SPOTS).min(end))
                .collect();
            start = end;
            block
        })
        .collect()
}

/// Every spot, in order of position. Spots placed alike are next to each other, and the
/// rest of the ties are in the order they came in.
fn sorted_spots(alignments: &[Alignment], group: usize) -> Vec<u32> {
    let spot = |i: u32| &alignments[i as usize * group..(i as usize + 1) * group];
    // The keys are held, so that most comparisons need nothing else.
    let mut keys: Vec<(u32, u32)> = (0..(alignments.len() / group) as u32)
        .into_par_iter()
        .map(|i| (sort_position(spot(i)), i))
        .collect();
    keys.par_sort_unstable_by(|a, b| {
        let places = |i: u32| spot(i).iter().map(|a| a.sort_key());
        (a.0.cmp(&b.0))
            .then_with(|| places(a.1).cmp(places(b.1)))
            .then(a.1.cmp(&b.1))
    });
    keys.into_par_iter().map(|k| k.1).collect()
}

/// The given spots and their alignments, as a batch of their own.
fn gather(
    reads: &Reads,
    alignments: &[Alignment],
    spots: &[u32],
) -> Result<(Reads, Vec<Alignment>)> {
    let g = reads.group();
    let mut al = Vec::with_capacity(spots.len() * g);
    for &i in spots {
        al.extend_from_slice(&alignments[i as usize * g..(i as usize + 1) * g]);
    }
    let (seq, lens) = reads.gather(spots);
    Ok((Reads::new(seq, &lens, g)?, al))
}

/// The bases of the literal reads, and how many each slice has. The slices hold the
/// spots `order` names, if there is one.
fn literals_of(
    reads: &Reads,
    alignments: &[Alignment],
    slices: &[Vec<Range<usize>>],
    order: Option<&[u32]>,
) -> ChunkBases {
    let mut seq = Vec::new();
    let counts = slices
        .iter()
        .map(|block| {
            block
                .iter()
                .map(|s| {
                    let before = seq.len();
                    match order {
                        Some(order) => {
                            for &i in &order[s.clone()] {
                                let i = i as usize;
                                literal_bases(reads, alignments, i..i + 1, &mut seq);
                            }
                        }
                        None => literal_bases(reads, alignments, s.clone(), &mut seq),
                    }
                    seq.len() - before
                })
                .collect()
        })
        .collect();
    ChunkBases { seq, counts }
}
