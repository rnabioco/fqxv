//! Building the reference while coding reads against it, a chunk at a time.

use std::collections::HashSet;
use std::ops::Range;
use std::sync::Arc;

use fqxv_bytes::write_varint;
use rayon::prelude::*;

use crate::align::{Alignment, MAX_PLACED, Placement, mates, template_length};
use crate::assemble::{Member, assemble, assemble_owned, scaffold};
use crate::bases;
use crate::copies::{self, Source};
use crate::histogram::Histogram;
use crate::index::Index;
use crate::kmer::K;
use crate::map::{FREE, LITERAL, MISMATCH, map_reads, remap};
use crate::patch::{self, Patch};
use crate::quality::ERROR_UNIT;
use crate::reads::Reads;
use crate::reference::{MAX_REFERENCE, PAD, Reference};
use crate::meter;
use crate::tail::{self, Tails, Templates};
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
    /// What follows inserts. `None` inside if nothing does, or nobody asks.
    templates: Option<Option<Arc<Templates>>>,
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
        Ok(Encoder {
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
            templates: None,
            params,
        })
    }

    /// How many bases to set aside at the start of each member's reads: as `ask` says, one
    /// number for each member, or found out from the reads.
    fn leads(&self, reads: &Reads, ask: &str) -> [u8; MAX_GROUP] {
        let mut out = [0u8; MAX_GROUP];
        if ask != "auto" {
            for (o, v) in out.iter_mut().zip(ask.split(',')) {
                *o = v.parse().unwrap_or(0);
            }
            return out;
        }
        // Constant bases show by themselves.
        out = tail::constant_leads(reads);
        // Random ones only once reads are placed: they match nothing.
        let n = reads.spots().min(1 << 21);
        let spots: Vec<u32> = (0..n as u32).collect();
        let (seq, lens) = reads.gather(&spots);
        let Ok(mut some) = Reads::new(seq, &lens, reads.group()) else {
            return out;
        };
        some.leads = out;
        let params = Params {
            note_matches: false,
            rewrite_after: Vec::new(),
            ..self.params.clone()
        };
        if let Ok(mut trial) = Encoder::new(params)
            && let Ok((al, _)) = trial.take_in(&some, &[])
        {
            tail::random_leads(&trial.rf, &some, &al, &mut out);
        }
        out
    }

    /// Find where the inserts of a batch end. Research prototype: `FQXV_TAILS=1` codes by
    /// it, `FQXV_OVERLAP=1` codes mates beside each other where they overlap, and
    /// `FQXV_MARK=1` only takes note for the meter.
    pub fn find_tails(&mut self, reads: &mut Reads) {
        let on = |k: &str| std::env::var_os(k).is_some();
        let (tails, overlap, mark) = (on("FQXV_TAILS"), on("FQXV_OVERLAP"), on("FQXV_MARK"));
        let lead = std::env::var("FQXV_LEAD").ok();
        if !(tails || overlap || mark || lead.is_some()) {
            return;
        }
        if self.templates.is_none() {
            let leads = lead.map_or([0; MAX_GROUP], |v| self.leads(reads, &v));
            reads.leads = leads;
            let found = if tails || mark { tail::learn(reads) } else { None };
            let any = overlap || leads != [0; MAX_GROUP];
            let t = found.or(any.then(Templates::default));
            self.templates = Some(t.map(|t| Arc::new(Templates { overlap, leads, ..t })));
        }
        let Some(Some(t)) = &self.templates else {
            return;
        };
        reads.leads = t.leads;
        let start = std::time::Instant::now();
        let cuts = tail::find(reads, t);
        if meter::on() {
            tail::report(reads, &cuts, start.elapsed());
        }
        tail::dump(&cuts);
        if mark && !tails {
            reads.marks = cuts;
        } else {
            reads.tails = Some(Tails {
                templates: Arc::clone(t),
                cuts,
            });
        }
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
        if meter::on() {
            tail::beside_placement(reads, &alignments);
        }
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
        if meter::on() {
            let mut lens: Vec<usize> = self.starts.windows(2).map(|w| (w[1] - w[0]) as usize).collect();
            lens.sort_unstable_by(|a, b| b.cmp(a));
            let (total, mut sum) = (lens.iter().sum::<usize>(), 0);
            let n50 = lens.iter().find(|&&l| {
                sum += l;
                sum * 2 >= total
            });
            let free = alignments.iter().filter(|a| a.placements() == 0).count();
            #[allow(clippy::print_stderr)]
            {
                eprintln!("METER chunk spots={} ref={} contigs={} n50={n50:?} literal_reads={free} literal_bases={} head={}",
                    reads.spots(), self.rf.len(), self.starts.len(), literals.seq.len(), extend.len());
            }
            meter::report(&format!("known={}", self.known_spots));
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

    /// Complete the reference that [`learn`](Encoder::learn) built.
    pub fn end_learning(&mut self) {
        if self.learning {
            // This is the rewrite, if one is due.
            self.rewrite_due();
            self.merge();
            self.learning = false;
            self.known_spots = self.spots;
            self.unstored = PAD;
        }
    }

    /// Add novel reads to the reference and place them again.
    fn grow(&mut self, reads: &Reads, errors: &[u32], alignments: &mut [Alignment]) {
        let error = |i: usize| errors.get(i).copied().unwrap_or(0);
        let part = (self.params.assembly_memory / BYTES_PER_NOVEL_BASE).max(1);
        for kind in [SHARED, SINGLE] {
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
                            && !mate_enters(reads, errors, i)
                            && kind.applies(&alignments[i], reads.read(i).len())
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
                        !reads.is_tag(j) && kind.applies(a, reads.read(spot * g + j).len())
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

/// Whether read `i` is left out of the reference because its mate, of the same short
/// insert, is as good or better.
fn mate_enters(reads: &Reads, errors: &[u32], i: usize) -> bool {
    let g = reads.group();
    if g != 2 || reads.same_cut(i - i % 2, i - i % 2 + 1).is_none() {
        return false;
    }
    let error = |i: usize| errors.get(i).copied().unwrap_or(0);
    (error(i ^ 1), i ^ 1) < (error(i), i)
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
    let mut out = Reads::new(seq, &lens, g)?;
    if let Some(t) = &reads.tails {
        let cuts = spots.iter().flat_map(|&i| &t.cuts[i as usize * g..(i as usize + 1) * g]);
        out.tails = Some(Tails {
            templates: Arc::clone(&t.templates),
            cuts: cuts.copied().collect(),
        });
        out.leads = reads.leads;
    }
    Ok((out, al))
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
