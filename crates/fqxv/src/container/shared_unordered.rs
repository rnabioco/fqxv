//! Writing the shared-reference layout without the order of the spots
//! ([`crate::feature::UNORDERED`]).
//!
//! Each chunk's spots are sorted by position, so that a position costs only its distance
//! from the one before. Names go with the order: they would cost more to keep than the
//! order does, so the spots are numbered instead. A spot stays whole, its reads in order.
//!
//! What a block holds is known only once its chunk is placed on the reference. So unlike
//! [`compress_shared`], which codes names and quality as blocks arrive, this holds a
//! chunk's qualities as they are until then.

use super::*;
use fqxv_shortref::{Encoder, Reads};
use fqxv_tokenizer::{NameTemplate, detect_template};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, OnceLock};
use tracing::info;

/// Blocks of the first chunk coded without the reference too, to see which is smaller.
const TRIALS: usize = 4;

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

/// A block as it was read, and what was learned from it on the way in.
struct Taken {
    raw: RawBlock,
    errors: Vec<u32>,
    naming: Naming,
    /// Size of the sequence coded without the reference, if that was tried.
    alone: Option<u64>,
}

/// Blocks to be sorted and coded together.
struct Taking {
    blocks: Vec<Taken>,
    naming: Naming,
    /// Spots in the chunks before.
    from: usize,
}

/// A chunk whose spots have a new order.
struct Sorted {
    reads: Arc<Reads>,
    /// Which spot is at each place.
    order: Vec<u32>,
    /// The places each block has.
    blocks: Vec<Range<usize>>,
    /// Qualities of `reads`.
    qual: Vec<u8>,
    naming: Naming,
    from: usize,
}

impl Sorted {
    /// Take the sequence out of `chunk` and place it on the reference. The qualities
    /// and names stay there, until [`Sorted::take_quality`].
    fn new(encoder: &mut Encoder, chunk: &mut Taking, group: usize) -> Result<(Pending, Self)> {
        let blocks = &mut chunk.blocks;
        let mut seq = Vec::with_capacity(blocks.iter().map(|b| b.raw.seq.len()).sum());
        let mut lens = Vec::with_capacity(blocks.iter().map(|b| b.raw.lens.len()).sum());
        let mut errors = Vec::with_capacity(lens.capacity());
        for b in blocks.iter_mut() {
            seq.append(&mut std::mem::take(&mut b.raw.seq));
            lens.extend_from_slice(&b.raw.lens);
            errors.append(&mut b.errors);
        }
        let spots: Vec<usize> = blocks.iter().map(|b| b.raw.n_reads() / group).collect();
        let reads = Arc::new(Reads::new(seq, &lens, group)?);
        let coded = encoder.begin_chunk(&reads, &errors, &spots)?;
        let mut at = 0;
        let places = spots.iter().map(|n| {
            at += n;
            at - n..at
        });
        let sorted = Sorted {
            reads: Arc::clone(&reads),
            order: coded.order().unwrap_or_default().to_vec(),
            blocks: places.collect(),
            qual: Vec::new(),
            naming: chunk.naming.clone(),
            from: chunk.from,
        };
        let pending = Pending {
            reads,
            coded,
            spots,
        };
        Ok((pending, sorted))
    }

    fn take_quality(&mut self, blocks: Vec<Taken>) {
        self.qual.reserve_exact(self.reads.bases());
        for mut b in blocks {
            self.qual.append(&mut b.raw.qual);
        }
    }

    /// Give the blocks the sequence came from it back.
    fn restore(&self, blocks: &mut [Taken]) {
        for (b, spots) in blocks.iter_mut().zip(&self.blocks) {
            b.raw.seq = self.reads.original(spots.clone());
        }
    }

    /// The spots at places `at` of the new order.
    fn block(&self, at: Range<usize>) -> RawBlock {
        let reads = &self.reads;
        let spots = &self.order[at.clone()];
        let (seq, lens) = reads.gather(spots);
        let mut b = RawBlock {
            qual: Vec::with_capacity(seq.len()),
            seq,
            lens,
            ..RawBlock::default()
        };
        for (&spot, place) in spots.iter().zip(at) {
            let spot = spot as usize;
            b.qual
                .extend_from_slice(&self.qual[reads.span_of(spot..spot + 1)]);
            for j in 0..reads.group() {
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
    /// Code a chunk's sequence.
    fn sequence(self, pending: Pending, sorted: &Sorted) -> Result<Chunk> {
        let alone = |lens: &[u32], seq: &[u8]| alone(lens, seq, self.params, self.platform);
        let lens = |at: &Range<usize>| sorted.reads.lens_of(&sorted.order[at.clone()]);
        let blocks = sorted.blocks.iter();
        let mut parts: Vec<Part> = blocks.map(|at| Part::of_lens(lens(at))).collect();
        pending.finish(&mut parts, self.group, false, alone)
    }

    /// Code everything but a chunk's sequence. The first chunk also decides whether
    /// there is a quality table, which is fitted to its first block.
    fn rest(self, sorted: &Sorted) -> Result<Vec<Part>> {
        let (params, group) = (self.params, self.group);
        let decided = self.table.get();
        let fitted = match decided {
            Some(t) => t.clone(),
            None if static_wanted(params, group) => {
                let first = sorted.block(sorted.blocks[0].clone());
                fit_block(&first, group, params.quality_binning)?
            }
            None => None,
        };
        let code = |at: &Range<usize>| {
            let from = (fitted.as_ref(), group);
            let block = sorted.block(at.clone());
            let mut p = Part::code(block, params, self.platform, false, from)?;
            // Coded elsewhere.
            p.forget_reads();
            Ok(p)
        };
        let blocks = sorted.blocks.par_iter();
        let mut parts: Vec<Part> = blocks.map(code).collect::<Result<_>>()?;
        if decided.is_none() {
            let mut gate = TableGate::new(fitted.as_ref(), params.encrypt.is_some());
            parts.iter_mut().for_each(|p| gate.pass(&mut p.qual));
            let kept = gate.close();
            parts.iter_mut().for_each(|p| gate.settle(&mut p.qual));
            let _ = self.table.set(fitted.filter(|_| kept));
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
            let (mut blocks, mut spots, mut bases) = (Vec::new(), 0usize, 0u64);
            let (mut from, mut taken) = (0usize, 0usize);
            let mut naming: Option<Naming> = None;
            map_ordered(
                pool,
                || pool.current_num_threads(),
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
                    Ok(Taken {
                        naming: Naming::of(&raw, group),
                        errors,
                        alone: coded.transpose()?.map(|c| c.len() as u64),
                        raw,
                    })
                },
                |b| {
                    let n = b.raw.n_reads() / group;
                    let naming = naming.get_or_insert_with(|| b.naming.clone());
                    naming.meet(&b.naming, from + spots, n);
                    spots += n;
                    bases += b.raw.seq.len() as u64;
                    blocks.push(b);
                    if spots >= target || bases + MAX_SHARED_BLOCK_BASES > MAX_CHUNK_BASES {
                        let chunk = Taking {
                            blocks: std::mem::take(&mut blocks),
                            naming: naming.clone(),
                            from,
                        };
                        from += spots;
                        (spots, bases, target) = (0, 0, later);
                        chunk_tx.send(chunk).map_err(|_| stopped())?;
                    }
                    Ok(())
                },
            )?;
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
            writer, &as_asked, params, settings, group_size, platform, pool, chunk_rx,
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
    // By value: dropped on the way out, which lets the other threads stop.
    chunks: Receiver<Taking>,
) -> Result<Stats> {
    let group = usize::from(group_size.max(1));
    let Ok(mut first) = chunks.recv() else {
        return Err(Error::Malformed("compression stopped"));
    };
    let (reads, bases) = first.blocks.iter().fold((0u64, 0u64), |(n, b), t| {
        (n + t.raw.lens.len() as u64, b + t.raw.seq.len() as u64)
    });
    let mut encoder = Encoder::new(fqxv_shortref::Params {
        sort_spots: true,
        ..settings.codec(bases / reads.max(1))
    })?;
    // Without the reference, going by the blocks tried.
    let tried = first.blocks.iter().filter_map(|t| {
        let bases = t.raw.seq.len() as u64;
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
    let (coded, mut sorted) = pool.install(|| {
        let (pending, sorted) = Sorted::new(&mut encoder, &mut first, group)?;
        Ok::<_, Error>((setup.sequence(pending, &sorted)?, sorted))
    })?;
    let with = coded.size();
    let shared = u128::from(with) < without;
    info!(with, without, shared, "tried a shared reference");
    if !shared {
        drop(encoder);
        sorted.restore(&mut first.blocks);
        drop((coded, sorted));
        return without_reference(writer, as_asked, group_size, platform, first, chunks);
    }
    sorted.take_quality(first.blocks);
    let parts = pool.install(|| setup.rest(&sorted))?;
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
            while let Ok(mut chunk) = chunks.recv() {
                let rewrite = pool.install(|| encoder.rewrite())?;
                let (pending, mut sorted) =
                    pool.install(|| Sorted::new(&mut encoder, &mut chunk, group))?;
                sorted.take_quality(chunk.blocks);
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
                let (coded, parts) = pool.install(|| {
                    rayon::join(|| setup.sequence(pending, &sorted), || setup.rest(&sorted))
                });
                drop(sorted);
                coded?.write(&mut ar, &parts?)?;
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
            return Some(b.raw);
        }
        blocks = chunks.recv().ok()?.blocks.into();
    };
    if group_size > 1 {
        let params = Params {
            reorder: false,
            ..params.clone()
        };
        return drive(writer, params, group_size, platform, || Ok(next()));
    }
    let mut all = RawBlock::default();
    while let Some(b) = next() {
        all.append(b);
    }
    encode_reordered(all, writer, params.clone(), group_size)
}
