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
use std::sync::OnceLock;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, sync_channel};
use tracing::info;

/// Blocks of the first chunk coded without the reference too, to see which is smaller.
const TRIALS: usize = 4;

/// Most blocks of a chunk unpacked at once, each about half a gigabyte.
const MAX_UNPACKED: usize = 16;

/// Most blocks being read once the first chunk is in. They wait, packed, for the encoder.
const MAX_READING: usize = 8;

/// Whether `params` asks for the order of the spots to be dropped.
pub(crate) fn drops_order(params: &Params) -> bool {
    params.reorder && params.regenerate_names && !params.keep_order
}

/// How the spots of an archive are named.
///
/// Names that only count keep their form, one template for each read of a spot. All
/// others become the number of the spot, counted from 1.
#[derive(Clone, Default)]
struct Naming(Option<Vec<NameTemplate>>);

impl Naming {
    /// What the names of a block, whole spots of `group` reads, look like.
    fn of(b: &RawBlock, group: usize) -> Self {
        let headers = b.header_refs();
        let of_member = |j: usize| {
            let own: Vec<&[u8]> = headers.iter().skip(j).step_by(group).copied().collect();
            detect_template(&own)
        };
        Naming((0..group).map(of_member).collect())
    }

    /// Keep the form only if a block, `spots` spots from number `from` on, has it too.
    fn meet(&mut self, block: &Naming, from: usize, spots: usize) {
        // Two templates that agree on the first and the last name agree on all.
        let agree = |a: &NameTemplate, b: &NameTemplate| {
            [0, spots - 1]
                .iter()
                .all(|&i| a.regenerate(from + i) == b.regenerate(i))
        };
        let same = match (&self.0, &block.0) {
            (Some(a), Some(b)) => a.iter().zip(b).all(|(a, b)| agree(a, b)),
            _ => false,
        };
        if !same {
            self.0 = None;
        }
    }

    /// The name of read `member` of a spot, given the spot's number from 0.
    fn name(&self, spot: usize, member: usize) -> Vec<u8> {
        match &self.0 {
            Some(t) => t[member].regenerate(spot),
            None => (spot + 1).to_string().into_bytes(),
        }
    }
}

/// A block as it was read, packed, and what was learned from it on the way in.
struct Taken {
    /// The names, coded, and nothing once those are known to be replaced.
    names: Vec<u8>,
    lens: Vec<u32>,
    seq: PackedBases,
    qual: HeldQuality,
    errors: Vec<u32>,
    naming: Naming,
    /// Size of the sequence coded without the reference, if that was tried.
    alone: Option<u64>,
}

impl Taken {
    fn piece(&self) -> Piece<'_> {
        Piece {
            lens: &self.lens,
            errors: &self.errors,
            seq: &self.seq,
        }
    }

    /// The block as it was.
    fn into_raw(self) -> Result<RawBlock> {
        let mut raw = RawBlock {
            lens: self.lens,
            seq: self.seq.to_vec(),
            qual: self.qual.into_vec()?,
            ..RawBlock::default()
        };
        for name in fqxv_tokenizer::decode(&self.names)? {
            raw.header_buf.extend_from_slice(&name);
            raw.header_ends.push(raw.header_buf.len() as u32);
        }
        Ok(raw)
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
    seq: PackedBases,
    qual: PackedQuality,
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
        })
    }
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

    /// The spots at places `at` of the new order.
    fn block(&self, at: Range<usize>) -> RawBlock {
        let g = self.group;
        let mut b = RawBlock::default();
        for (&spot, place) in self.order[at.clone()].iter().zip(at) {
            let spot = spot as usize;
            // The block it came in, and its number there.
            let i = self.came.partition_point(|b| b.end <= spot);
            let source = &self.sources[i];
            let spot = spot - self.came[i].start;
            let bases = source.starts[spot]..source.starts[spot + 1];
            b.lens.extend_from_slice(&source.lens[spot * g..][..g]);
            source.seq.extend_into(bases.clone(), &mut b.seq);
            source.qual.extend_into(bases, &mut b.qual);
            for j in 0..g {
                b.header_buf
                    .extend_from_slice(&self.naming.name(self.from + place, j));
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
    fn sequence(self, pending: Pending, sorted: &Sorted) -> Result<Chunk> {
        let alone = |lens: &[u32], seq: &[u8]| alone(lens, seq, self.params, self.platform);
        let lens = |at: &Range<usize>| pending.reads.lens_of(&sorted.order[at.clone()]);
        let blocks = sorted.blocks.iter();
        let mut parts: Vec<Part> = blocks.map(|at| Part::of_lens(lens(at))).collect();
        pending.finish(&mut parts, self.group, false, alone)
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
                let _ = tx.send(self.sequence(pending, sorted));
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
        let mut parts = Vec::with_capacity(sorted.blocks.len());
        let mut blocks = sorted.blocks.iter();
        map_ordered(
            pool,
            || pool.current_num_threads().min(MAX_UNPACKED),
            || Ok(blocks.next()),
            |at| {
                let from = (fitted.as_ref(), group);
                let block = sorted.block(at.clone());
                let mut p = Part::code(block, params, self.platform, false, from)?;
                // Coded elsewhere.
                p.forget_reads();
                Ok(p)
            },
            |mut p| {
                if let Some(gate) = &mut gate {
                    gate.pass(&mut p.qual);
                }
                parts.push(p);
                Ok(())
            },
        )?;
        if let Some(mut gate) = gate {
            let kept = gate.close();
            parts.iter_mut().for_each(|p| gate.settle(&mut p.qual));
            let _ = self.table.set(fitted.clone().filter(|_| kept));
        }
        Ok(parts)
    }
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
    let pool = &build_pool(params.threads)?;
    let as_asked = params.clone();
    // The rest of the pipeline is that of blocks which stay in order.
    let params = &Params {
        reorder: false,
        // Names only count here, for which the compact form does nothing.
        compact_names: Some(false),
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
            let (mut from, mut taken) = (0usize, 0usize);
            let mut naming: Option<Naming> = None;
            map_ordered(
                pool,
                || match renamed.load(Ordering::Relaxed) {
                    true => pool.current_num_threads().min(MAX_READING),
                    false => pool.current_num_threads(),
                },
                || {
                    taken += 1;
                    Ok(raw_rx.recv().ok().map(|b| (taken <= TRIALS, b)))
                },
                |(trial, text)| {
                    let raw = text.parse();
                    let mut rest = &raw.qual[..];
                    let errors = raw.lens.iter().map(|&l| {
                        let (q, r) = rest.split_at(l as usize);
                        rest = r;
                        fqxv_shortref::expected_errors(q)
                    });
                    let errors = errors.collect();
                    let coded = trial.then(|| alone(&raw.lens, &raw.seq, params, platform));
                    let naming = Naming::of(&raw, group);
                    let names = match renamed.load(Ordering::Relaxed) {
                        true => Vec::new(),
                        false => fqxv_tokenizer::encode(&raw.header_refs())?,
                    };
                    Ok(Taken {
                        naming,
                        names,
                        errors,
                        alone: coded.transpose()?.map(|c| c.len() as u64),
                        qual: HeldQuality::new(&raw.qual)?,
                        seq: PackedBases::new(raw.seq),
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
    // Without the reference, going by the blocks tried.
    let tried = first.blocks.iter().filter_map(|t| {
        let bases = t.seq.len() as u64;
        t.alone.map(|a| (a, bases))
    });
    let (size, of) = tried.fold((0, 0), |a: (u64, u64), b| (a.0 + b.0, a.1 + b.1));
    let without = u128::from(size) * u128::from(bases) / u128::from(of.max(1));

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
    let (pending, mut sorted) = Sorted::new(pool, &mut encoder, &first, group, least)?;
    let mut coded = pool.install(|| setup.sequence(pending, &sorted))?;
    let with = coded.size();
    let shared = u128::from(with) < without;
    info!(with, without, shared, "tried a shared reference");
    if !shared {
        drop((encoder, coded, sorted));
        return without_reference(writer, as_asked, group_size, platform, first, chunks);
    }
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
        from: first.blocks.iter().map(|b| b.lens.len() / group).sum(),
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
    } else {
        sorted.take(pool, first.blocks)?;
        setup.rest(pool, &sorted)?
    };
    drop(sorted);
    let features = crate::feature::SHARED_REFERENCE | crate::feature::UNORDERED;
    let table = table.get().cloned().flatten();
    let mut ar = Archive::new(writer, params, group_size, platform, Some(features), table)?;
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
                    ar.frame(FrameKind::Rewrite, &body)?;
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
        let (reads, errors) = gather(pool, chunk.blocks.iter().map(Taken::piece), group)?;
        pool.install(|| encoder.learn(&reads, &errors))?;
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
        }
    });
    Ok(chunks.collect())
}

/// Compress the input some other way, given what was read of it.
fn without_reference<W: Write>(
    writer: W,
    params: &Params,
    group_size: u8,
    platform: Platform,
    first: Taking,
    chunks: Receiver<Taking>,
) -> Result<Stats> {
    let mut blocks: VecDeque<Taken> = first.blocks.into();
    let mut next = move || loop {
        if let Some(b) = blocks.pop_front() {
            return b.into_raw().map(Some);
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
