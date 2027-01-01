//! Quality coded beside where the reads match the shared reference
//! ([`crate::feature::QUALITY_MATCH`]).
//!
//! A base that is not the reference's is likely a sequencing error, and a read with many
//! such bases a poor one, so both say something of quality. A decoder knows them once it
//! has the block's sequence, which it needs for table-coded quality anyway.
//!
//! The writer knows them late. It codes the qualities of a block before the encoder has
//! placed its reads, and a table has to be fitted to what it is used on. So they are coded
//! again, from the streams there are, once the encoder is done with a chunk. That is quick
//! next to coding them the adaptive way, which is not repeated. The first chunk decides
//! whether the archive gets such a table in place of the one there was: if all of it takes
//! less. `docs/design/static-quality.md` has the measurements.
//!
//! A block takes seconds, longer than all the encoder does with a chunk. So the blocks are
//! not jobs of the pool, which a step of the encoder's would take up and then wait for, but
//! go in the [`WorkQueue`], and those of a few chunks are coded at once.

use super::shared_write::STOPPED;
use super::*;
use fqxv_shortref::Matches;
use rayon::prelude::*;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Mutex};
use tracing::info;

/// Recodes the qualities of one chunk after another.
pub(super) struct Recoder<'a> {
    params: &'a Params,
    group: usize,
    /// The table the qualities have been coded from.
    before: Option<Arc<QualityTable>>,
    /// The one that knows the matches, if the archive gets it. Unset until that is decided.
    after: Option<Option<Arc<QualityTable>>>,
}

/// A block whose qualities are to be coded again, by whichever thread takes it.
pub(super) struct RecodeJob {
    before: Arc<QualityTable>,
    after: Arc<QualityTable>,
    group: usize,
    binning: QualityBinning,
    coded_lens: Option<u8>,
    /// Without its names.
    part: Part,
    matches: Matches,
    to: SyncSender<Result<EitherQuality>>,
}

impl RecodeJob {
    pub(super) fn run(self) {
        let RecodeJob {
            before,
            after,
            group,
            binning,
            coded_lens,
            mut part,
            matches,
            to,
        } = self;
        let coded = recode(&before, &after, &part, &matches, group).and_then(|new| {
            drop(matches);
            put(&before, &mut part, new, binning, coded_lens)?;
            Ok(part.rest.qual)
        });
        // Received unless writing failed.
        let _ = to.send(coded);
    }
}

/// The qualities of a chunk's blocks, on their way. None if they stay as they are.
pub(super) struct Recoding(Vec<Mutex<Receiver<Result<EitherQuality>>>>);

impl Recoding {
    /// Wait for them, and put them in `parts`.
    pub(super) fn finish(self, parts: &mut [Part]) -> Result<()> {
        for (p, from) in parts.iter_mut().zip(self.0) {
            let coded = from.into_inner().map(|from| from.recv());
            let Ok(Ok(coded)) = coded else {
                return Err(STOPPED);
            };
            p.rest.qual = coded?;
        }
        Ok(())
    }
}

/// A block's qualities coded again.
enum Recoded {
    /// Left as they are: not coded from a table, and better so or impossible otherwise.
    Kept,
    /// From the new table.
    Matched(Vec<u8>),
    /// The new table does not suit the block.
    Adaptive,
}

impl<'a> Recoder<'a> {
    pub(super) fn new(
        params: &'a Params,
        group: usize,
        before: Option<&QualityTable>,
        wanted: bool,
    ) -> Self {
        Recoder {
            params,
            group,
            before: before.cloned().map(Arc::new),
            after: (!wanted).then_some(None),
        }
    }

    /// Recode a chunk whose names and qualities are all there. `matches` are its blocks',
    /// [`Matches::none`] for one whose sequence is stored without the reference. The bases
    /// of `parts` are gone afterwards. The first chunk is done on `pool` before this
    /// returns, and later ones by way of `queue`.
    pub(super) fn chunk(
        &mut self,
        pool: &rayon::ThreadPool,
        queue: &WorkQueue<Job>,
        parts: &mut [Part],
        matches: Vec<Matches>,
    ) -> Result<Recoding> {
        let mut coming = Vec::new();
        if let Some(before) = &self.before {
            match &self.after {
                None => {
                    let after = pool.install(|| self.first(before, parts, &matches))?;
                    self.after = Some(after.map(Arc::new));
                }
                Some(None) => {}
                Some(Some(after)) => {
                    for (p, matches) in parts.iter_mut().zip(matches) {
                        let (to, from) = sync_channel(1);
                        coming.push(Mutex::new(from));
                        let mut part = Part::of_lens(Arc::clone(&p.lens));
                        part.seq = std::mem::take(&mut p.seq);
                        part.rest.qual = std::mem::take(&mut p.rest.qual);
                        let job = RecodeJob {
                            before: Arc::clone(before),
                            after: Arc::clone(after),
                            group: self.group,
                            binning: self.params.quality_binning,
                            coded_lens: self.params.coded_lens,
                            part,
                            matches,
                            to,
                        };
                        queue.push(RECODE, Job::Recode(Box::new(job)));
                    }
                }
            }
        }
        for p in parts {
            p.seq = Arc::default();
        }
        Ok(Recoding(coming))
    }

    /// The archive's quality table, after the first chunk.
    pub(super) fn table(&self) -> Option<&QualityTable> {
        let after = self.after.as_ref().and_then(Option::as_ref);
        after.or(self.before.as_ref()).map(|t| &**t)
    }

    /// Fit a table to the first chunk, and use it if that makes the chunk smaller.
    fn first(
        &self,
        before: &QualityTable,
        parts: &mut [Part],
        matches: &[Matches],
    ) -> Result<Option<QualityTable>> {
        // A block that is all but off the reference says nothing about the others.
        let on = |m: &Matches| m.classes.iter().filter(|&&c| c != Matches::LITERAL).count();
        let usable =
            |(p, m): &(&Part, &Matches)| from_table(p).is_some() && 2 * on(m) > p.lens.len();
        let Some((p, m)) = parts.iter().zip(matches).find(usable) else {
            return Ok(None);
        };
        let Some((quals, bases)) = opened(before, p, m)? else {
            return Ok(None);
        };
        let Some(after) = fit_matched(&p.lens, &bases, &quals, self.group, &m.classes)? else {
            return Ok(None);
        };
        drop((quals, bases));
        let blocks = parts.par_iter().zip(matches);
        let coded = blocks.map(|(p, m)| recode(before, &after, p, m, self.group));
        let coded: Vec<Recoded> = coded.collect::<Result<_>>()?;
        let mut sizes = [before.overhead(), after.overhead()];
        for (p, new) in parts.iter().zip(&coded) {
            let q = &p.rest.qual;
            sizes[0] += q.coded.len();
            sizes[1] += match new {
                Recoded::Kept => q.coded.len(),
                Recoded::Matched(c) => c.len(),
                Recoded::Adaptive => q.adaptive_len,
            };
        }
        let [without, with] = sizes;
        info!(with, without, "tried quality beside matches");
        if with >= without {
            return Ok(None);
        }
        let binning = self.params.quality_binning;
        let blocks = parts.par_iter_mut().zip(coded);
        let coded_lens = self.params.coded_lens;
        blocks.try_for_each(|(p, new)| put(before, p, new, binning, coded_lens))?;
        Ok(Some(after))
    }
}

/// Code the qualities of a block again.
fn recode(
    before: &QualityTable,
    after: &QualityTable,
    p: &Part,
    m: &Matches,
    group: usize,
) -> Result<Recoded> {
    let q = &p.rest.qual;
    let Some((quals, bases)) = opened(before, p, m)? else {
        return Ok(Recoded::Kept);
    };
    let coded = after.encode_matched(&p.lens, &bases, &quals, group, &m.classes)?;
    Ok(match coded.filter(|c| c.len() < q.adaptive_len) {
        Some(c) => Recoded::Matched(c),
        None if !is_static(&q.coded) => Recoded::Kept,
        None => Recoded::Adaptive,
    })
}

/// Replace the qualities of a block.
fn put(
    before: &QualityTable,
    p: &mut Part,
    new: Recoded,
    binning: QualityBinning,
    coded_lens: Option<u8>,
) -> Result<()> {
    let to = match new {
        Recoded::Kept => return Ok(()),
        Recoded::Matched(c) => c,
        Recoded::Adaptive => {
            // Binned already, which binning again does not change.
            let quals = decode_static(&p.rest.qual.coded, Some(before), &p.lens, &p.seq.to_vec())?;
            code_adaptive(&p.lens, &quals, binning, coded_lens)?
        }
    };
    p.rest.qual.coded = to;
    p.rest.qual.passed_over = None;
    Ok(())
}

/// The qualities of a block as the table coded them, whether or not that was used.
fn from_table(p: &Part) -> Option<&[u8]> {
    let q = &p.rest.qual;
    if is_static(&q.coded) {
        Some(&q.coded)
    } else {
        q.passed_over.as_deref()
    }
}

/// The qualities of a block that `table` could code, and its bases with the mismatches
/// masked.
fn opened(table: &QualityTable, p: &Part, m: &Matches) -> Result<Option<(Vec<u8>, Vec<u8>)>> {
    let Some(coded) = from_table(p) else {
        return Ok(None);
    };
    let mut bases = p.seq.to_vec();
    let quals = decode_static(coded, Some(table), &p.lens, &bases)?;
    mask(&mut bases, m);
    Ok(Some((quals, bases)))
}
