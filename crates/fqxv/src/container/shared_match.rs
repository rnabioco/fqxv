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

use super::*;
use fqxv_shortref::Matches;
use rayon::prelude::*;
use std::sync::Arc;
use tracing::info;

/// Recodes the qualities of one chunk after another.
pub(super) struct Recoder<'a> {
    params: &'a Params,
    group: usize,
    /// The table the qualities have been coded from.
    before: Option<&'a QualityTable>,
    /// The one that knows the matches, if the archive gets it. Unset until that is decided.
    after: Option<Option<QualityTable>>,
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
        before: Option<&'a QualityTable>,
        wanted: bool,
    ) -> Self {
        Recoder {
            params,
            group,
            before,
            after: (!wanted).then_some(None),
        }
    }

    /// Recode a chunk whose names and qualities are all there. `matches` are its blocks',
    /// [`Matches::none`] for one whose sequence is stored without the reference. The bases
    /// of `parts` are gone afterwards.
    pub(super) fn chunk(
        &mut self,
        pool: &rayon::ThreadPool,
        parts: &mut [Part],
        matches: &[Matches],
    ) -> Result<()> {
        if let Some(before) = self.before {
            pool.install(|| match &self.after {
                None => {
                    let after = self.first(before, parts, matches)?;
                    self.after = Some(after);
                    Ok(())
                }
                Some(None) => Ok(()),
                Some(Some(after)) => {
                    let coded = self.recode(before, after, parts, matches)?;
                    self.put(before, parts, coded)
                }
            })?;
        }
        for p in parts {
            p.seq = Arc::default();
        }
        Ok(())
    }

    /// The archive's quality table, after the first chunk.
    pub(super) fn table(&self) -> Option<&QualityTable> {
        self.after.as_ref().and_then(Option::as_ref).or(self.before)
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
        let coded = self.recode(before, &after, parts, matches)?;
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
        self.put(before, parts, coded)?;
        Ok(Some(after))
    }

    fn recode(
        &self,
        before: &QualityTable,
        after: &QualityTable,
        parts: &[Part],
        matches: &[Matches],
    ) -> Result<Vec<Recoded>> {
        let blocks = parts.par_iter().zip(matches);
        blocks
            .map(|(p, m)| {
                let q = &p.rest.qual;
                let Some((quals, bases)) = opened(before, p, m)? else {
                    return Ok(Recoded::Kept);
                };
                let coded =
                    after.encode_matched(&p.lens, &bases, &quals, self.group, &m.classes)?;
                Ok(match coded.filter(|c| c.len() < q.adaptive_len) {
                    Some(c) => Recoded::Matched(c),
                    None if !is_static(&q.coded) => Recoded::Kept,
                    None => Recoded::Adaptive,
                })
            })
            .collect()
    }

    /// Replace the qualities of `parts`.
    fn put(&self, before: &QualityTable, parts: &mut [Part], coded: Vec<Recoded>) -> Result<()> {
        let blocks = parts.par_iter_mut().zip(coded);
        blocks.try_for_each(|(p, new)| {
            let to = match new {
                Recoded::Kept => return Ok(()),
                Recoded::Matched(c) => c,
                Recoded::Adaptive => {
                    // Binned already, which binning again does not change.
                    let quals =
                        decode_static(&p.rest.qual.coded, Some(before), &p.lens, &p.seq.to_vec())?;
                    code_adaptive(&p.lens, &quals, self.params.quality_binning)?
                }
            };
            p.rest.qual.coded = to;
            p.rest.qual.passed_over = None;
            Ok(())
        })
    }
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
