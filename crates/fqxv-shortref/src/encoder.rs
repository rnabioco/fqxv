//! Building the reference while coding reads against it, a chunk at a time.

use std::collections::HashSet;
use std::ops::Range;

use fqxv_bytes::write_varint;
use rayon::prelude::*;

use crate::align::{Alignment, MAX_PLACED, Placement, mates, template_length};
use crate::assemble::{Member, assemble, scaffold};
use crate::bases;
use crate::copies::{self, Source};
use crate::histogram::Histogram;
use crate::index::Index;
use crate::kmer::K;
use crate::map::{FREE, LITERAL, MISMATCH, map_reads, remap};
use crate::patch;
use crate::quality::ERROR_UNIT;
use crate::reads::Reads;
use crate::reference::{MAX_REFERENCE, PAD, Reference};
use crate::slice::{SLICE_SPOTS, encode_slice, literal_bases};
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
}

impl PendingChunk {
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
        bases::encode_parts(&self.seq, &mut out)?;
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
    ///
    /// # Errors
    /// As [`Encoder::encode_chunk`].
    pub fn begin_chunk(
        &mut self,
        reads: &Reads,
        errors: &[u32],
        blocks: &[usize],
    ) -> Result<PendingChunk> {
        if !(errors.is_empty() || errors.len() == reads.len())
            || blocks.iter().sum::<usize>() != reads.spots()
        {
            return Err(Error::Input("chunk pieces do not match the reads"));
        }
        let old_end = self.rf.end();
        let mut alignments = map_reads(&self.rf, &self.index, reads)?;
        self.grow(reads, errors, &mut alignments);
        self.spots += reads.spots() as u64;
        self.note_joins(reads, &alignments);

        // Patches to sequence this chunk added go into it before it is coded.
        let mut patches = patch::find(&self.rf, reads, &alignments);
        for &(p, b) in &patches {
            self.rf.seq.set_code(p as usize, b);
        }
        patches.retain(|p| (p.0 as usize) < old_end);

        let mut extend = Vec::new();
        let patches = patch::encode(&patches);
        write_varint(&mut extend, patches.len() as u64);
        extend.extend_from_slice(&patches);
        let new = (old_end, self.rf.end());
        write_varint(&mut extend, (new.1 - new.0) as u64);
        let source = Source::Before(&self.rf);
        let copies = copies::parse_all(&self.rf.seq, new, source, &self.index);
        let hist = Histogram::of(&self.rf, reads, &alignments);

        let slices = slices_of(blocks);
        let literals = literals_of(reads, &alignments, &slices);
        let blocks = slices
            .into_par_iter()
            .map(|block| {
                block
                    .into_par_iter()
                    .map(|s| encode_slice(&self.rf, &hist, reads, &alignments, s))
                    .collect()
            })
            .collect::<Result<_>>()?;
        Ok(PendingChunk {
            extend,
            copies,
            histogram: hist.encode(),
            literals,
            blocks,
        })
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
                        kind.applies(&alignments[i], reads.read(i).len())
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
                    al.iter()
                        .enumerate()
                        .any(|(j, a)| kind.applies(a, reads.read(spot * g + j).len()))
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
        self.rewrites < self.params.rewrite_after.len()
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
        let due = self.params.rewrite_after[self.rewrites..]
            .iter()
            .take_while(|&&s| self.spots >= s)
            .count();
        self.rewrites += due;
        // Near the limit, rewrite again only once enough was added to be worth it.
        let full = self.rf.len() >= self.params.max_reference / 10 * 9
            && self.rf.len() - self.rewritten_len >= self.params.max_reference / 20;
        if (due == 0 && !full) || self.starts.is_empty() {
            return Ok(None);
        }
        self.index = Index::new(self.params.index_sample_bits);
        let contigs = self.merged();
        let mut new = Reference::new();
        let mut starts = Vec::with_capacity(contigs.len());
        let room = self.params.max_reference - new.len();
        push_contigs(&mut new, &mut starts, &contigs, room);
        drop(contigs);
        self.index.add(&self.rf, PAD);
        self.rewritten_len = self.rf.len();
        // Split reads add some sequence of their own. That is worth it if they joined
        // enough contigs, and otherwise the old reference is as good.
        if new.len() >= self.rf.len() && starts.len() * 10 > self.starts.len() * 9 {
            return Ok(None);
        }
        let mut out = Vec::new();
        write_varint(&mut out, (new.end() - PAD) as u64);
        let source = Source::Other(&self.rf);
        copies::encode(&new.seq, (PAD, new.end()), source, &self.index, &mut out)?;
        self.rewritten_len = new.len();
        self.rf = new;
        self.starts = starts;
        self.index = Index::build(&self.rf, self.params.index_sample_bits);
        Ok(Some(out))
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
        let mut merged = {
            let mut seqs: Vec<&[u8]> = old.iter().map(Vec::as_slice).collect();
            let mut from = 0;
            for &e in &joins.bridge_ends {
                seqs.push(&joins.bridges[from..e]);
                from = e;
            }
            assemble(&seqs, CONTIG_SAMPLE_BITS)
        };
        let n = old.len();
        drop((old, joins.bridges, joins.bridge_ends, joins.seen));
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

/// The bases of the literal reads, and how many each slice has.
fn literals_of(
    reads: &Reads,
    alignments: &[Alignment],
    slices: &[Vec<Range<usize>>],
) -> ChunkBases {
    let mut seq = Vec::new();
    let counts = slices
        .iter()
        .map(|block| {
            block
                .iter()
                .map(|s| {
                    let before = seq.len();
                    literal_bases(reads, alignments, s.clone(), &mut seq);
                    seq.len() - before
                })
                .collect()
        })
        .collect();
    ChunkBases { seq, counts }
}
