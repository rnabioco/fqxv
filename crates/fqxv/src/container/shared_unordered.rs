//! Writing the shared-reference layout without the order of the spots
//! ([`crate::feature::UNORDERED`]).
//!
//! Each chunk's spots are sorted by position, so that a position costs only its distance
//! from the one before. Names go with the order: they would cost more to keep than the
//! order does, so the spots are numbered instead. A spot stays whole, its reads in order.
//!
//! What a block holds is known only once its chunk is placed on the reference. So unlike
//! [`compress_shared`], which codes names and quality as blocks arrive, this holds a
//! chunk's qualities, packed, until then. As there, the reference is built before anything
//! is coded if there is more than one chunk, from more of them.

use super::*;
use fqxv_shortref::Encoder;
use fqxv_tokenizer::{NameTemplate, detect_template};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, OnceLock};
use tracing::info;

/// Blocks of the first chunk coded without the reference too, to see which is smaller.
const TRIALS: usize = 4;

/// With this many threads, a trial runs beside the encoder, and qualities are coded before
/// it is known that the reference pays.
const THREADS_TO_SPARE: usize = 8;

/// Most blocks of a chunk unpacked at once, each about half a gigabyte.
const MAX_UNPACKED: usize = 16;

/// Most blocks being read once the first chunk is in. They wait, packed, for the encoder.
const MAX_READING: usize = 8;

/// Reads of a block taken in by one task, whose names are coded together.
const READS_AT_ONCE: usize = 1 << 16;

/// Spots of a block put together by one task.
const SPOTS_AT_ONCE: usize = 1 << 13;

/// Whether `params` asks for the order of the spots to be dropped.
pub(crate) fn drops_order(params: &Params) -> bool {
    params.reorder && params.regenerate_names && !params.keep_order
}

/// How the spots of an archive are named.
///
/// Names that only count keep their form, one template for each read of a spot. All
/// others become the number of the spot, counted from 1, with `/1`, `/2`, … where a
/// spot has more than one read. The number follows the SRA run accession that every
/// name starts with, if they share one. A prefix that was asked for
/// ([`Params::name_prefix`]) takes the place of all of that but the numbers.
#[derive(Clone, Default)]
struct Naming {
    templates: Option<Vec<NameTemplate>>,
    origin: Option<Vec<u8>>,
}

impl Naming {
    /// What the names of a block, whole spots of `group` reads, look like.
    fn of(b: &RawBlock, group: usize, prefix: Option<&str>) -> Self {
        if let Some(prefix) = prefix {
            return Naming {
                templates: None,
                origin: Some(prefix.as_bytes().to_vec()),
            };
        }
        let headers = b.header_refs();
        let of_member = |j: usize| {
            let own: Vec<&[u8]> = headers.iter().skip(j).step_by(group).copied().collect();
            detect_template(&own)
        };
        let origin = headers.first().and_then(|h| accession_of(h));
        let origin = origin.filter(|&o| headers.iter().all(|h| accession_of(h) == Some(o)));
        Naming {
            templates: (0..group).map(of_member).collect(),
            origin: origin.map(<[u8]>::to_vec),
        }
    }

    /// Keep only what a block, `spots` spots from number `from` on, has too.
    fn meet(&mut self, block: &Naming, from: usize, spots: usize) {
        // Two templates that agree on the first and the last name agree on all.
        let agree = |a: &NameTemplate, b: &NameTemplate| {
            [0, spots - 1]
                .iter()
                .all(|&i| a.regenerate(from + i) == b.regenerate(i))
        };
        let same = match (&self.templates, &block.templates) {
            (Some(a), Some(b)) => a.iter().zip(b).all(|(a, b)| agree(a, b)),
            _ => false,
        };
        if !same {
            self.templates = None;
        }
        if self.origin != block.origin {
            self.origin = None;
        }
    }

    /// The name of read `member` of a spot of `group` reads, given the spot's number
    /// from 0.
    fn name(&self, spot: usize, member: usize, group: usize) -> Vec<u8> {
        if let Some(t) = &self.templates {
            return t[member].regenerate(spot);
        }
        let mut name = Vec::new();
        if let Some(origin) = &self.origin {
            name.extend_from_slice(origin);
            name.push(b'.');
        }
        name.extend_from_slice((spot + 1).to_string().as_bytes());
        if group > 1 {
            name.extend_from_slice(format!("/{}", member + 1).as_bytes());
        }
        name
    }
}

#[cfg(test)]
mod naming_tests {
    use super::{Naming, accession_of, valid_name_prefix};

    #[test]
    fn the_accession_is_read_from_a_name() {
        let cases: [(&str, Option<&str>); 6] = [
            ("SRR2584863.1 HWI-ST957:244 length=150", Some("SRR2584863")),
            ("ERR1.7/2", Some("ERR1")),
            ("SRRX.1", None),
            ("SRR12", None),
            ("A00123:45:HXXXX:1:1101:2:3 1:N:0:ACGT", None),
            ("read1", None),
        ];
        for (header, run) in cases {
            let want = run.map(str::as_bytes);
            assert_eq!(accession_of(header.as_bytes()), want, "{header}");
        }
    }

    #[test]
    fn a_name_is_the_prefix_the_spot_and_the_read() {
        let mut naming = Naming {
            templates: None,
            origin: Some(b"SRR1".to_vec()),
        };
        assert_eq!(naming.name(4, 1, 2), b"SRR1.5/2");
        assert_eq!(naming.name(4, 0, 1), b"SRR1.5");
        // Reads of two runs have no accession in common.
        naming.meet(&Naming::default(), 0, 1);
        assert_eq!(naming.name(4, 1, 2), b"5/2");
    }

    #[test]
    fn a_prefix_is_one_word() {
        assert!(valid_name_prefix("GSM123_rep-1:a"));
        for bad in ["", "a b", "a\nb", &"x".repeat(129)] {
            assert!(!valid_name_prefix(bad), "{bad:?}");
        }
    }
}

/// A block as it was read, packed, and what was learned from it on the way in.
struct Taken {
    /// The names, coded [`READS_AT_ONCE`] at a time, and nothing once those are known to be replaced.
    names: Vec<Vec<u8>>,
    lens: Vec<u32>,
    /// Shared with the block's trial, while one runs.
    seq: Arc<PackedBases>,
    qual: HeldQuality,
    errors: Vec<u32>,
    naming: Naming,
}

impl Taken {
    /// What a trial needs, without a copy.
    fn shared(&self) -> (Vec<u32>, Arc<PackedBases>) {
        (self.lens.clone(), Arc::clone(&self.seq))
    }

    fn piece(&self) -> Piece<'_> {
        Piece {
            lens: &self.lens,
            errors: &self.errors,
            seq: &self.seq,
        }
    }

    /// Drop what is of no use once the encoder has learned from the block, and it is known
    /// not to be stored as it was.
    fn forget(&mut self) {
        self.names = Vec::new();
        self.errors = Vec::new();
    }

    /// About how many bytes the block takes after that. The same block gives the same
    /// number anywhere.
    fn size(&self) -> usize {
        self.seq.size() + self.qual.size() + self.lens.len() * size_of::<u32>()
    }
}

/// Blocks to be sorted and coded together.
struct Taking {
    blocks: Vec<Taken>,
    naming: Naming,
    /// Spots in the chunks before.
    from: usize,
    /// Whether the input is known to end here.
    last: bool,
}

/// Blocks on the way to be a chunk.
#[derive(Default)]
struct Filling {
    blocks: Vec<Taken>,
    spots: usize,
    bases: u64,
}

impl Filling {
    /// Add a block. Gives the blocks so far, and how many spots they hold, once those are
    /// `target` or another block of the usual size might not fit.
    fn add(&mut self, b: Taken, group: usize, target: usize) -> Option<(Vec<Taken>, usize)> {
        self.spots += b.lens.len() / group;
        self.bases += b.seq.len() as u64;
        self.blocks.push(b);
        let full = self.spots >= target || self.bases + MAX_SHARED_BLOCK_BASES > MAX_CHUNK_BASES;
        full.then(|| self.take())
    }

    fn take(&mut self) -> (Vec<Taken>, usize) {
        let full = std::mem::take(self);
        (full.blocks, full.spots)
    }
}

/// A block some of whose spots go to every block of its chunk.
struct Source {
    /// Lengths of its reads, `group` to a spot.
    lens: Vec<u32>,
    /// Where each spot starts, and where the last one ends.
    starts: Vec<usize>,
    seq: Arc<PackedBases>,
    qual: PackedQuality,
    /// The names, as [`Taken::names`].
    names: Vec<Vec<u8>>,
}

impl Source {
    fn new(b: Taken, group: usize) -> Result<Self> {
        let mut end = 0;
        let ends = b.lens.chunks(group).map(|spot| {
            end += spot.iter().map(|&l| l as usize).sum::<usize>();
            end
        });
        Ok(Source {
            starts: std::iter::once(0).chain(ends).collect(),
            lens: b.lens,
            seq: b.seq,
            qual: b.qual.open()?,
            names: b.names,
        })
    }

    /// The block as it was.
    fn into_raw(self) -> Result<RawBlock> {
        let mut raw = RawBlock {
            seq: self.seq.to_vec(),
            qual: self.qual.to_vec(),
            lens: self.lens,
            ..RawBlock::default()
        };
        for names in &self.names {
            for name in fqxv_tokenizer::decode(names)? {
                raw.header_buf.extend_from_slice(&name);
                raw.header_ends.push(raw.header_buf.len() as u32);
            }
        }
        Ok(raw)
    }
}

/// Blocks to be coded without the reference, to see how large that gets.
struct Trials<'a> {
    blocks: Vec<(&'a [u32], &'a PackedBases)>,
    /// Bases in these blocks, and in the chunk they stand for.
    bases: u64,
    of: u64,
}

/// What a trial found of the size of the blocks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Size {
    Exactly(u64),
    AtLeast(u64),
}

impl<'a> Trials<'a> {
    /// Of `blocks`, the first of a chunk of `of` bases.
    fn new(blocks: &'a [(Vec<u32>, Arc<PackedBases>)], of: u64) -> Self {
        let blocks: Vec<_> = blocks.iter().map(|b| (&b.0[..], &*b.1)).collect();
        let bases = blocks.iter().map(|b| b.1.len() as u64).sum();
        Trials { blocks, bases, of }
    }

    /// Whether a chunk of `with` bytes with the reference is smaller than one without it,
    /// if the blocks take `size` bytes.
    fn beaten_by(&self, with: u64, size: u64) -> bool {
        u128::from(with) < u128::from(size) * u128::from(self.of) / u128::from(self.bases.max(1))
    }

    /// The least size of the blocks that is [beaten](Self::beaten_by) by `with`.
    fn enough(&self, with: u64) -> u64 {
        let enough = (u128::from(with) + 1) * u128::from(self.bases);
        u64::try_from(enough.div_ceil(u128::from(self.of.max(1)))).unwrap_or(u64::MAX)
    }

    /// Code the blocks, on the current pool, until they are sure to take `enough` bytes.
    /// `first` is what is known of the first of them.
    fn run(
        &self,
        enough: u64,
        first: Option<Size>,
        params: &Params,
        platform: Platform,
    ) -> Result<Size> {
        // The first by itself, which mostly settles it. More at once would take as much
        // memory as all else.
        let Some((&(lens, seq), rest)) = self.blocks.split_first() else {
            return Ok(Size::Exactly(0));
        };
        let first = match first {
            Some(Size::AtLeast(n)) if n < enough => None,
            known => known,
        };
        let code = |lens, seq, enough| trial(lens, seq, &limit_of(enough), params, platform);
        let mut size = match first.map_or_else(|| code(lens, seq, enough), Ok)? {
            Size::Exactly(n) => n,
            more => return Ok(more),
        };
        let (left, bases) = (enough.saturating_sub(size), self.bases - seq.len() as u64);
        let sizes = rest.par_iter().map(|&(lens, seq)| {
            // Each block its share.
            let share = u128::from(left) * seq.len() as u128;
            code(lens, seq, share.div_ceil(u128::from(bases.max(1))) as u64)
        });
        let mut exact = true;
        for s in sizes.collect::<Result<Vec<_>>>()? {
            let (Size::Exactly(n) | Size::AtLeast(n)) = s;
            exact &= s == Size::Exactly(n);
            size += n;
        }
        Ok(match exact {
            true => Size::Exactly(size),
            false => Size::AtLeast(size),
        })
    }

    /// Whether the chunk is smaller with the reference, `with` bytes. `first` is what is
    /// known of the first block. The answer is the one that coding the blocks to the end
    /// gives, which is what happens if it is close.
    fn decide(
        &self,
        with: u64,
        first: Option<Size>,
        params: &Params,
        platform: Platform,
    ) -> Result<bool> {
        for enough in [self.enough(with), u64::MAX] {
            match self.run(enough, first, params, platform)? {
                Size::Exactly(n) => return Ok(self.beaten_by(with, n)),
                Size::AtLeast(n) if self.beaten_by(with, n) => return Ok(true),
                Size::AtLeast(_) => {}
            }
        }
        Err(Error::Malformed("no size without the reference"))
    }
}

/// The first block's trial, under way while the chunk is placed on the reference.
struct Ahead {
    limit: Arc<AtomicUsize>,
    result: Receiver<Result<Size>>,
}

impl Ahead {
    fn start(pool: &rayon::ThreadPool, b: &Taken, params: &Params, platform: Platform) -> Self {
        let (tx, result) = sync_channel(1);
        let limit = Arc::new(limit_of(u64::MAX));
        let (lens, seq) = (b.lens.clone(), Arc::clone(&b.seq));
        let (params, own) = (params.clone(), Arc::clone(&limit));
        pool.spawn(move || {
            // Nothing waits for it if compression has stopped.
            let _ = tx.send(trial(&lens, &seq, &own, &params, platform));
        });
        Ahead { limit, result }
    }

    /// Stop once the block takes `enough` bytes.
    fn stop_at(&self, enough: u64) {
        let limit = limit_of(enough).into_inner();
        self.limit.store(limit, Ordering::Relaxed);
    }

    /// Wait for the end.
    fn finish(self) -> Result<Size> {
        let stopped = |_| Error::Malformed("block worker terminated");
        self.result.recv().map_err(stopped)?
    }
}

impl Drop for Ahead {
    fn drop(&mut self) {
        self.stop_at(0);
    }
}

fn limit_of(bytes: u64) -> AtomicUsize {
    AtomicUsize::new(usize::try_from(bytes).unwrap_or(usize::MAX))
}

/// Code a block without the reference until it takes more than `limit` bytes.
fn trial(
    lens: &[u32],
    seq: &PackedBases,
    limit: &AtomicUsize,
    params: &Params,
    platform: Platform,
) -> Result<Size> {
    let seq = seq.to_vec();
    if is_long_read(lens) {
        let coded = alone(lens, &seq, params, platform)?;
        return Ok(Size::Exactly(coded.len() as u64));
    }
    let coded = OrderK::encode_at_once(lens, &seq, params, limit)?;
    Ok(match coded.stream {
        Some(coded) => Size::Exactly(coded.len() as u64),
        None => Size::AtLeast(limit.load(Ordering::Relaxed) as u64),
    })
}

/// Joins the chunks that come to larger ones.
struct Joining {
    chunks: Receiver<Taking>,
    /// Blocks not yet given out, and how they are named.
    waiting: VecDeque<Taken>,
    naming: Naming,
    from: usize,
    group: usize,
    /// Spots a chunk should have.
    target: usize,
}

impl Joining {
    fn next(&mut self) -> Option<Taking> {
        let mut filling = Filling::default();
        let (blocks, spots) = loop {
            if let Some(b) = self.waiting.pop_front() {
                if let Some(full) = filling.add(b, self.group, self.target) {
                    break full;
                }
            } else if let Ok(chunk) = self.chunks.recv() {
                self.naming = chunk.naming;
                self.waiting = chunk.blocks.into();
            } else {
                break filling.take();
            }
        };
        self.from += spots;
        (spots > 0).then(|| Taking {
            blocks,
            naming: self.naming.clone(),
            from: self.from - spots,
            last: false,
        })
    }
}

/// A chunk whose spots have a new order.
struct Sorted {
    /// Which spot is at each place.
    order: Vec<u32>,
    /// The places each block has.
    blocks: Vec<Range<usize>>,
    /// The blocks as they came, and the places each had before.
    sources: Vec<Source>,
    came: Vec<Range<usize>>,
    group: usize,
    naming: Naming,
    from: usize,
}

impl Sorted {
    /// Place the reads of `chunk` on the reference, on `pool`, from a thread outside. Its
    /// blocks stay there, until [`Sorted::take`]. The sorted spots are cut into blocks of
    /// the same sizes, or into `least` equal ones if that is more.
    fn new(
        pool: &rayon::ThreadPool,
        encoder: &mut Encoder,
        chunk: &Taking,
        group: usize,
        least: usize,
    ) -> Result<(Pending, Self)> {
        let pieces = chunk.blocks.iter().map(Taken::piece);
        let mut at = 0;
        let came: Vec<Range<usize>> = pieces
            .clone()
            .map(|p| {
                let n = p.lens.len() / group;
                at += n;
                at - n..at
            })
            .collect();
        let blocks = if least > came.len() {
            (0..least)
                .map(|i| at * i / least..at * (i + 1) / least)
                .collect()
        } else {
            came.clone()
        };
        let spots = blocks.iter().map(Range::len).collect();
        let pending = Pending::begin_as(pool, encoder, pieces, spots, group)?;
        let sorted = Sorted {
            order: pending.coded.order().unwrap_or_default().to_vec(),
            blocks,
            sources: Vec::new(),
            came,
            group,
            naming: chunk.naming.clone(),
            from: chunk.from,
        };
        Ok((pending, sorted))
    }

    fn take(&mut self, pool: &rayon::ThreadPool, blocks: Vec<Taken>) -> Result<()> {
        let open = |b| Source::new(b, self.group);
        self.sources = pool.install(|| blocks.into_par_iter().map(open).collect::<Result<_>>())?;
        Ok(())
    }

    /// The spots at places `at` of the new order, put together by many threads.
    fn block(&self, at: Range<usize>) -> RawBlock {
        let starts = at.clone().step_by(SPOTS_AT_ONCE);
        let pieces: Vec<_> = starts.map(|a| a..(a + SPOTS_AT_ONCE).min(at.end)).collect();
        let bases = |at: &Range<usize>| -> usize {
            let bases = self.order[at.clone()].iter().map(|&spot| {
                let (source, spot) = self.source_of(spot);
                source.starts[spot + 1] - source.starts[spot]
            });
            bases.sum()
        };
        let sizes: Vec<usize> = pieces.par_iter().map(bases).collect();
        let n = sizes.iter().sum();
        let mut b = RawBlock {
            seq: vec![0; n],
            qual: vec![0; n],
            ..RawBlock::default()
        };
        let (mut seq, mut qual) = (&mut b.seq[..], &mut b.qual[..]);
        let mut to = Vec::with_capacity(pieces.len());
        for (piece, n) in pieces.into_iter().zip(sizes) {
            let (s, q);
            (s, seq) = seq.split_at_mut(n);
            (q, qual) = qual.split_at_mut(n);
            to.push((piece, s, q));
        }
        let fill = |(at, seq, qual): (Range<usize>, &mut [u8], &mut [u8])| {
            let mut piece = self.piece(at);
            seq.copy_from_slice(&std::mem::take(&mut piece.seq));
            qual.copy_from_slice(&std::mem::take(&mut piece.qual));
            piece
        };
        let rest: Vec<RawBlock> = to.into_par_iter().map(fill).collect();
        for r in rest {
            b.lens.extend_from_slice(&r.lens);
            let from = b.header_buf.len() as u32;
            b.header_buf.extend_from_slice(&r.header_buf);
            b.header_ends.extend(r.header_ends.iter().map(|e| from + e));
        }
        b
    }

    /// The block a spot came in, and its number there.
    fn source_of(&self, spot: u32) -> (&Source, usize) {
        let spot = spot as usize;
        let i = self.came.partition_point(|b| b.end <= spot);
        (&self.sources[i], spot - self.came[i].start)
    }

    /// As [`Sorted::block`], on this thread.
    fn piece(&self, at: Range<usize>) -> RawBlock {
        let g = self.group;
        let mut b = RawBlock::default();
        for (&spot, place) in self.order[at.clone()].iter().zip(at) {
            let (source, spot) = self.source_of(spot);
            let bases = source.starts[spot]..source.starts[spot + 1];
            b.lens.extend_from_slice(&source.lens[spot * g..][..g]);
            source.seq.extend_into(bases.clone(), &mut b.seq);
            source.qual.extend_into(bases, &mut b.qual);
            for j in 0..g {
                b.header_buf
                    .extend_from_slice(&self.naming.name(self.from + place, j, g));
                b.header_ends.push(b.header_buf.len() as u32);
            }
        }
        b
    }
}

/// What coding a chunk needs to know of the archive.
#[derive(Clone, Copy)]
struct Setup<'a> {
    params: &'a Params,
    platform: Platform,
    group: usize,
    /// The quality table, or that there is none. Set by the first chunk.
    table: &'a OnceLock<Option<QualityTable>>,
}

impl Setup<'_> {
    /// Code a chunk's sequence. The first, which might not be stored this way, is the only
    /// one for which this is called by itself.
    fn sequence(
        self,
        pool: &rayon::ThreadPool,
        pending: Pending,
        sorted: &Sorted,
    ) -> Result<Chunk> {
        let alone = |lens: &[u32], seq: &[u8], _| {
            alone(lens, seq, self.params, self.platform).map(Some) // no limit is set
        };
        let lens = |at: &Range<usize>| pending.reads.lens_of(&sorted.order[at.clone()]);
        let blocks = sorted.blocks.iter();
        let part = |at| Part::of_lens(Arc::new(lens(at)));
        let mut parts: Vec<Part> = blocks.map(part).collect();
        pending.finish(pool, &mut parts, self.group, false, alone)
    }

    /// Code a chunk on `pool`, from a thread outside.
    fn both(
        self,
        pool: &rayon::ThreadPool,
        pending: Pending,
        sorted: &Sorted,
    ) -> Result<(Chunk, Vec<Part>)> {
        let (tx, rx) = sync_channel(1);
        pool.in_place_scope(|scope| {
            scope.spawn(move |_| {
                // Received unless the rest failed.
                let _ = tx.send(self.sequence(pool, pending, sorted));
            });
            let parts = self.rest(pool, sorted)?;
            let coded = rx
                .recv()
                .map_err(|_| Error::Malformed("block worker terminated"))?;
            Ok((coded?, parts))
        })
    }

    /// Code everything but a chunk's sequence, on `pool`, from a thread outside. The first
    /// chunk also decides whether there is a quality table, which is fitted to its first
    /// block.
    fn rest(self, pool: &rayon::ThreadPool, sorted: &Sorted) -> Result<Vec<Part>> {
        let (params, group) = (self.params, self.group);
        let decided = self.table.get();
        let fitted = match decided {
            Some(t) => t.clone(),
            None if static_wanted(params, group) => pool.install(|| {
                let first = sorted.block(sorted.blocks[0].clone());
                fit_block(&first, group, params.quality_binning)
            })?,
            None => None,
        };
        let mut gate = decided
            .is_none()
            .then(|| TableGate::new(fitted.as_ref(), params.encrypt.is_some()));
        let quality = EitherWay {
            table: fitted.as_ref(),
            group,
            coded_lens: params.coded_lens,
            at_once: sorted.blocks.len() * 2 <= pool.current_num_threads(),
        };
        let mut parts = Vec::with_capacity(sorted.blocks.len());
        let mut blocks = sorted.blocks.iter();
        map_ordered(
            pool,
            || pool.current_num_threads().min(MAX_UNPACKED),
            // Put together here, from outside the pool: a worker that waited for its block
            // would take up another, and code all of that before it came back to its own.
            || Ok((blocks.next()).map(|at| pool.install(|| sorted.block(at.clone())))),
            |block: RawBlock| {
                let rest = Rest::code(&block, params, &quality)?;
                Ok(Part {
                    rest,
                    ..Part::of_lens(Arc::new(block.lens))
                })
            },
            |mut p| {
                if let Some(gate) = &mut gate {
                    gate.pass(&mut p.rest.qual);
                }
                parts.push(p);
                Ok(())
            },
        )?;
        if let Some(mut gate) = gate {
            let kept = gate.close();
            parts.iter_mut().for_each(|p| gate.settle(&mut p.rest.qual));
            let _ = self.table.set(fitted.clone().filter(|_| kept));
        }
        Ok(parts)
    }
}

/// The expected errors of each read, by many threads.
fn errors_of(b: &RawBlock) -> Vec<u32> {
    let mut rest = &b.qual[..];
    let reads = b.lens.chunks(READS_AT_ONCE).map(|lens| {
        let (own, r) = rest.split_at(lens.iter().map(|&l| l as usize).sum());
        rest = r;
        (lens, own)
    });
    let reads: Vec<(&[u32], &[u8])> = reads.collect();
    let errors = reads.into_par_iter().flat_map_iter(|(lens, mut rest)| {
        lens.iter().map(move |&l| {
            let (q, r) = rest.split_at(l as usize);
            rest = r;
            fqxv_shortref::expected_errors(q)
        })
    });
    errors.collect()
}

/// Compress short reads against a reference built from them, dropping the order of the
/// spots and their names. If that does not make the archive smaller, single reads take
/// the clustered layout, or whatever that falls back to, and spots of several reads
/// the plain one with their order and names. `next` is as for [`drive`].
pub(crate) fn compress_unordered<W, F>(
    writer: W,
    params: Params,
    settings: &SharedReference,
    group_size: u8,
    platform: Platform,
    mut next: F,
) -> Result<Stats>
where
    W: Write,
    F: FnMut() -> Result<Option<TextBlock>> + Send,
{
    let pool = &build_pool_within(params.threads, params.memory)?;
    let as_asked = params.clone();
    // The rest of the pipeline is that of blocks which stay in order.
    let params = &Params {
        reorder: false,
        // Names only count here, for which the newer forms do nothing.
        compact_names: Some(false),
        name_units: Some(false),
        ..params
    };
    let group = usize::from(group_size.max(1));
    let stopped = || Error::Malformed("compression stopped");
    // Set once the names are sure to be replaced.
    let renamed = &AtomicBool::new(false);
    std::thread::scope(|threads| {
        let (raw_tx, raw_rx) = sync_channel::<TextBlock>(2);
        let (chunk_tx, chunk_rx) = sync_channel::<Taking>(1);
        let reader = threads.spawn(move || -> Result<()> {
            while let Some(b) = next()? {
                if raw_tx.send(b).is_err() {
                    break;
                }
            }
            Ok(())
        });
        let mut target = settings.first_chunk_spots;
        let later = settings.chunk_spots;
        let taker = threads.spawn(move || -> Result<()> {
            let mut filling = Filling::default();
            let mut from = 0usize;
            let mut naming: Option<Naming> = None;
            map_ordered(
                pool,
                || match renamed.load(Ordering::Relaxed) {
                    true => pool.current_num_threads().min(MAX_READING),
                    false => pool.current_num_threads(),
                },
                || Ok(raw_rx.recv().ok()),
                |text| {
                    let raw = text.parse();
                    let names = || match renamed.load(Ordering::Relaxed) {
                        true => Ok(Vec::new()),
                        false => {
                            let headers = raw.header_refs();
                            let some = headers.par_chunks(READS_AT_ONCE);
                            some.map(fqxv_tokenizer::encode).collect()
                        }
                    };
                    let (naming, (names, errors, qual)) = rayon::join(
                        || Naming::of(&raw, group, params.name_prefix.as_deref()),
                        || (names(), errors_of(&raw), HeldQuality::new(&raw.qual)),
                    );
                    Ok(Taken {
                        naming,
                        names: names?,
                        errors,
                        qual: qual?,
                        seq: Arc::new(PackedBases::new_parallel(raw.seq)),
                        lens: raw.lens,
                    })
                },
                |b| {
                    let n = b.lens.len() / group;
                    let naming = naming.get_or_insert_with(|| b.naming.clone());
                    naming.meet(&b.naming, from + filling.spots, n);
                    if let Some((blocks, spots)) = filling.add(b, group, target) {
                        let chunk = Taking {
                            blocks,
                            naming: naming.clone(),
                            from,
                            last: false,
                        };
                        from += spots;
                        target = later;
                        chunk_tx.send(chunk).map_err(|_| stopped())?;
                    }
                    Ok(())
                },
            )?;
            let (blocks, _) = filling.take();
            if !blocks.is_empty() {
                let naming = naming.unwrap_or_default();
                let chunk = Taking {
                    blocks,
                    naming,
                    from,
                    last: true,
                };
                chunk_tx.send(chunk).map_err(|_| stopped())?;
            }
            Ok(())
        });
        let written = write_unordered(
            writer, &as_asked, params, settings, group_size, platform, pool, renamed, chunk_rx,
        );
        let taken = taker.join().unwrap_or_else(|_| Err(stopped()));
        let read = reader.join().unwrap_or_else(|_| Err(stopped()));
        // The cause comes before what it led to.
        read?;
        let stats = written?;
        taken?;
        Ok(stats)
    })
}

#[allow(clippy::too_many_arguments)]
fn write_unordered<W: Write>(
    writer: W,
    as_asked: &Params,
    params: &Params,
    settings: &SharedReference,
    group_size: u8,
    platform: Platform,
    pool: &rayon::ThreadPool,
    renamed: &AtomicBool,
    // By value: dropped on the way out, which lets the other threads stop.
    chunks: Receiver<Taking>,
) -> Result<Stats> {
    let group = usize::from(group_size.max(1));
    let Ok(first) = chunks.recv() else {
        return Err(Error::Malformed("compression stopped"));
    };
    let (reads, bases) = first.blocks.iter().fold((0u64, 0u64), |(n, b), t| {
        (n + t.lens.len() as u64, b + t.seq.len() as u64)
    });
    let mut encoder = Encoder::new(fqxv_shortref::Params {
        sort_spots: true,
        ..settings.codec(bases / reads.max(1))
    })?;
    let table = &OnceLock::new();
    let setup = Setup {
        params,
        platform,
        group,
        table,
    };
    // If this is all there is, its few blocks are all that a reader can share out among
    // its threads. With more to come there are enough.
    let room = usize::try_from(bases / settings.split_bases.max(1)).unwrap_or(usize::MAX);
    let least = settings.min_blocks.min(room);
    let ahead = (first.blocks.first())
        .filter(|_| pool.current_num_threads() >= THREADS_TO_SPARE)
        .map(|b| Ahead::start(pool, b, params, platform));
    let (pending, mut sorted) = Sorted::new(pool, &mut encoder, &first, group, least)?;
    // Without the reference, going by the first few blocks.
    let tried: Vec<_> = first
        .blocks
        .iter()
        .take(TRIALS)
        .map(Taken::shared)
        .collect();
    let trials = Trials::new(&tried, bases);
    if let Some(ahead) = &ahead {
        // Most of the size is known by now, and the rest nearly.
        let guess = pending.coded.size_hint() as u64;
        ahead.stop_at(trials.enough(guess + guess / 8));
    }
    // The chunk's qualities too, if it is all there is. They are for nothing if the
    // reference does not pay, but it nearly always does.
    let mut blocks = first.blocks;
    let (mut coded, early) = if first.last && ahead.is_some() {
        sorted.take(pool, std::mem::take(&mut blocks))?;
        let (coded, parts) = setup.both(pool, pending, &sorted)?;
        (coded, Some(parts))
    } else {
        (setup.sequence(pool, pending, &sorted)?, None)
    };
    let with = coded.size();
    let ahead = ahead.map(Ahead::finish).transpose()?;
    let shared = pool.install(|| trials.decide(with, ahead, params, platform))?;
    drop(tried);
    info!(with, shared, "tried a shared reference");
    if !shared {
        drop((encoder, coded, early));
        let sources = std::mem::take(&mut sorted.sources).into_iter().map(Ok);
        let blocks = blocks.into_iter().map(|b| Source::new(b, group));
        let raw = sources.chain(blocks).map(|s| s?.into_raw());
        return without_reference(writer, as_asked, group_size, platform, raw, chunks);
    }
    let first = Taking { blocks, ..first };
    renamed.store(true, Ordering::Relaxed);
    let next = match settings.build_first_spots {
        0 => None,
        _ => chunks.recv().ok(),
    };
    // Chunks to be coded once the reference is built.
    let mut held = VecDeque::new();
    let mut later = Joining {
        waiting: VecDeque::new(),
        naming: Naming::default(),
        from: sorted.order.len(),
        group,
        target: settings.chunk_spots,
        chunks,
    };
    let parts = if let Some(next) = next {
        drop((coded, sorted));
        held = build_first(
            pool,
            &mut encoder,
            settings,
            group,
            first,
            next,
            &later.chunks,
        )?;
        let spots = |c: &Taking| c.blocks.iter().map(|b| b.lens.len() / group).sum::<usize>();
        later.from = held.iter().map(spots).sum();
        // They take about as long to code as small ones, block beside block.
        later.target = small_target(settings);
        let Some(first) = held.pop_front() else {
            return Err(Error::Malformed("compression stopped"));
        };
        let pending;
        (pending, sorted) = Sorted::new(pool, &mut encoder, &first, group, 1)?;
        sorted.take(pool, first.blocks)?;
        let parts;
        (coded, parts) = setup.both(pool, pending, &sorted)?;
        parts
    } else if let Some(parts) = early {
        parts
    } else {
        if sorted.sources.is_empty() {
            sorted.take(pool, first.blocks)?;
        }
        setup.rest(pool, &sorted)?
    };
    drop(sorted);
    let features =
        crate::feature::SHARED_REFERENCE | crate::feature::UNORDERED | tails_feature(&encoder);
    let table = table.get().and_then(Option::as_ref);
    let mut ar = Archive::new(writer, params, group_size, platform, features, None, table)?;
    coded.write(&mut ar, &parts)?;
    drop((coded, parts));
    // As in `compress_shared`: each chunk is finished and written while the next is
    // placed, and at most one is being finished.
    std::thread::scope(|threads| {
        let (tx, rx) = sync_channel::<(Option<Vec<u8>>, Pending, Sorted)>(0);
        let placing = threads.spawn(move || -> Result<()> {
            while let Some(chunk) = held.pop_front().or_else(|| later.next()) {
                let rewrite = pool.install(|| encoder.rewrite())?;
                let (pending, mut sorted) = Sorted::new(pool, &mut encoder, &chunk, group, 1)?;
                sorted.take(pool, chunk.blocks)?;
                if tx.send((rewrite, pending, sorted)).is_err() {
                    break; // writing failed
                }
            }
            Ok(())
        });
        // `rx` moves in, and is gone if writing fails.
        let written = (|| -> Result<()> {
            for (rewrite, pending, sorted) in rx {
                if let Some(body) = rewrite {
                    ar.reference_frame(FrameKind::Rewrite, &body)?;
                }
                let (coded, parts) = setup.both(pool, pending, &sorted)?;
                drop(sorted);
                coded.write(&mut ar, &parts)?;
            }
            Ok(())
        })();
        let placed = placing
            .join()
            .unwrap_or(Err(Error::Malformed("compression stopped")));
        written?;
        placed
    })?;
    log_quality_coders();
    ar.finish()
}

/// Spots a chunk has where the first chunk's number would take too much memory.
fn small_target(settings: &SharedReference) -> usize {
    (settings.first_chunk_spots / 4).max(settings.chunk_spots)
}

/// Build the reference from `first`, which `encoder` has seen, `next`, and as many of
/// `chunks` as `settings` allow, before any of them is coded. Gives them back in chunks as
/// large as memory allows: the more spots are sorted together, the smaller they get.
fn build_first(
    pool: &rayon::ThreadPool,
    encoder: &mut Encoder,
    settings: &SharedReference,
    group: usize,
    first: Taking,
    next: Taking,
    chunks: &Receiver<Taking>,
) -> Result<VecDeque<Taking>> {
    let mut held = Vec::new();
    let (mut spots, mut size) = (0, 0);
    let mut hold = |chunk: Taking| {
        for mut b in chunk.blocks {
            b.forget();
            spots += (b.lens.len() / group) as u64;
            size += b.size();
            held.push(b);
        }
        spots < settings.build_first_spots && size < settings.build_first_memory
    };
    hold(first);
    let mut next = Some(next);
    // Names that count do so in all of these, or the last would say otherwise.
    let mut naming = Naming::default();
    while let Some(chunk) = next.take() {
        let pieces = chunk.blocks.iter().map(Taken::piece);
        let (mut reads, errors) = gather(pool, pieces, group)?;
        pool.install(|| {
            encoder.find_tails(&mut reads);
            encoder.learn(&reads, &errors)
        })?;
        drop(reads);
        naming = chunk.naming.clone();
        if hold(chunk) {
            next = chunks.recv().ok();
        }
    }
    pool.install(|| encoder.end_learning());
    let bases = encoder.reference().len();
    info!(spots, size, bases, "built the reference");
    // A chunk is unpacked to be coded. Where little is held, all chunks can be as large as
    // the first. Where much is, a quarter of that has to do.
    let target = if size > settings.build_first_memory / 2 {
        small_target(settings)
    } else {
        settings.first_chunk_spots
    };
    let mut filling = Filling::default();
    let mut full = Vec::new();
    for b in held {
        full.extend(filling.add(b, group, target));
    }
    if !filling.blocks.is_empty() {
        full.push(filling.take());
    }
    let mut from = 0;
    let chunks = full.into_iter().map(|(blocks, n)| {
        from += n;
        Taking {
            blocks,
            naming: naming.clone(),
            from: from - n,
            last: false,
        }
    });
    Ok(chunks.collect())
}

/// Compress the input some other way, given what was read of it: the blocks of the first
/// chunk as they came, and the chunks after.
fn without_reference<W: Write>(
    writer: W,
    params: &Params,
    group_size: u8,
    platform: Platform,
    mut first: impl Iterator<Item = Result<RawBlock>> + Send,
    chunks: Receiver<Taking>,
) -> Result<Stats> {
    let group = usize::from(group_size.max(1));
    let mut blocks: VecDeque<Taken> = VecDeque::new();
    let mut next = move || loop {
        if let Some(b) = first.next() {
            return b.map(Some);
        }
        if let Some(b) = blocks.pop_front() {
            return Source::new(b, group)?.into_raw().map(Some);
        }
        match chunks.recv() {
            Ok(chunk) => blocks = chunk.blocks.into(),
            Err(_) => return Ok(None),
        }
    };
    if group_size > 1 {
        let params = Params {
            reorder: false,
            ..params.clone()
        };
        return drive(writer, params, group_size, platform, next);
    }
    let mut all = RawBlock::default();
    while let Some(b) = next()? {
        all.append(b);
    }
    encode_reordered(all, writer, params.clone(), group_size)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_trial_cut_short_decides_as_a_whole_one_does() {
        let mut x = 7u64;
        let mut block = |reads: usize, period: usize| {
            let mut seq: Vec<u8> = (0..period)
                .map(|_| {
                    x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                    b"ACGT"[(x >> 62) as usize]
                })
                .collect();
            seq = seq.repeat(reads * 100 / period + 1);
            seq.truncate(reads * 100);
            (vec![100; reads], Arc::new(PackedBases::new(seq)))
        };
        // The later blocks take less than their share, and more.
        let easy_later = [block(400, 40_000), block(400, 500), block(200, 20_000)];
        let hard_later = [block(400, 500), block(400, 40_000)];
        let params = Params {
            seq_hash_order: 13,
            seq_hash_bits: 12,
            ..Params::default()
        };
        let platform = Platform::Unknown;
        for blocks in [&easy_later[..], &hard_later, &easy_later[..1]] {
            let bases: usize = blocks.iter().map(|b| b.1.len()).sum();
            for of in [bases as u64, 3 * bases as u64 + 1] {
                let trials = Trials::new(blocks, of);
                let whole = trials.run(u64::MAX, None, &params, platform).unwrap();
                let Size::Exactly(size) = whole else {
                    panic!("coded to the end")
                };
                let first = Trials::new(&blocks[..1], of);
                let first = first.run(u64::MAX, None, &params, platform).unwrap();
                let even = size * of / bases as u64;
                for with in [0, 1, even / 2, even - 1, even, even + 1, even * 2] {
                    let answer = trials.beaten_by(with, size);
                    let enough = trials.enough(with);
                    assert!(trials.beaten_by(with, enough));
                    assert!(enough == 0 || !trials.beaten_by(with, enough - 1));
                    for known in [None, Some(first), Some(Size::AtLeast(1))] {
                        let decided = trials.decide(with, known, &params, platform).unwrap();
                        assert_eq!(decided, answer, "{with} of {even}, {known:?}");
                    }
                }
            }
        }
    }
}
