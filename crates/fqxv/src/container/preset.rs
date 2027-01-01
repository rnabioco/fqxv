//! What `fqxv compress` does when no flag says otherwise. The CLI, its `--estimate` and
//! the Python `estimate` all start here, so that they agree on the settings.

use std::path::{Path, PathBuf};

use super::{Params, SharedReference};

/// Most reads per spot that the shared reference takes.
pub const MAX_SHARED_SPOT: usize = 4;

impl Params {
    /// The parameters of `fqxv compress` for reads in spots of `spot` (the number of
    /// inputs, or of reads a spot that an interleaved input was said to hold): with
    /// `--fast-level`, or with none, the default. A caller changes only what its own options
    /// name.
    ///
    /// The default finds redundancy across reads: the shared reference for short reads
    /// and grouping for long ones, each kept only where it is smaller. Spots wider than
    /// the reference takes are reordered instead, and their order restored.
    pub fn preset(level: Option<u8>, spot: usize) -> Params {
        let Some(level) = level else {
            let shares = spot <= MAX_SHARED_SPOT;
            return Params {
                // Long reads are cut for parallel decoding, which `--fast-level 9` is not.
                block_seq_bytes: 0,
                quality_chunks: 0,
                group_reads: true,
                shared_reference: shares.then(SharedReference::default),
                static_quality: shares,
                reorder: !shares,
                ..Params::for_level(9)
            };
        };
        Params::for_level(level)
    }
}

/// Extract the per-slot label from an input file name — the `R1`/`I2`/`2` token a
/// FASTQ file carries just before its extension (`sample_R1.fastq.gz` -> `R1`,
/// `SRR000001_2.fastq` -> `2`). Returns `None` when the name has no such token, so
/// the caller can decline to record labels rather than invent them.
fn slot_label_of(path: &Path) -> Option<String> {
    let name = path.file_name()?.to_str()?;
    // Strip the extensions the archive's own naming uses, longest first.
    let stem = name
        .strip_suffix(".fastq.gz")
        .or_else(|| name.strip_suffix(".fq.gz"))
        .or_else(|| name.strip_suffix(".fastq"))
        .or_else(|| name.strip_suffix(".fq"))
        .unwrap_or(name);
    let tok = stem.rsplit('_').next()?;
    if tok.is_empty() || tok.len() > 15 || tok == stem {
        return None;
    }
    // `R1`/`I2`-style or a bare slot number; anything else is part of the sample
    // name, not a slot, and must not be mistaken for one.
    let (head, digits) =
        tok.split_at(tok.len() - tok.chars().rev().take_while(|c| c.is_ascii_digit()).count());
    if digits.is_empty() || !matches!(head, "" | "R" | "I" | "r" | "i") {
        return None;
    }
    Some(tok.to_string())
}

/// Per-slot labels for a grouped compress, or empty when they can't all be
/// derived. All-or-nothing on purpose: a half-labeled archive would name some
/// members from the input and others positionally, which is more confusing than
/// naming them all positionally. Duplicates are rejected for the same reason —
/// two members sharing a label would collide on `--split`.
pub fn member_labels(inputs: &[PathBuf]) -> Vec<String> {
    if inputs.len() < 2 {
        return Vec::new();
    }
    let labels: Vec<String> = inputs.iter().filter_map(|p| slot_label_of(p)).collect();
    if labels.len() != inputs.len() {
        return Vec::new();
    }
    let mut seen: Vec<&str> = labels.iter().map(String::as_str).collect();
    seen.sort_unstable();
    seen.dedup();
    if seen.len() != labels.len() {
        return Vec::new();
    }
    labels
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_level_9_gives_up_parallel_long_read_decoding() {
        let layout = |level, best: bool| {
            let p = Params::preset((!best).then_some(level), 1);
            (p.block_seq_bytes, p.quality_chunks)
        };
        assert_eq!(layout(9, true), (0, 0));
        assert_eq!(layout(5, false), (0, 0));
        assert_eq!(layout(9, false), (usize::MAX, 1));
    }

    #[test]
    fn derives_slot_labels_from_file_names() {
        for (name, want) in [
            ("sample_R1.fastq.gz", Some("R1")),
            ("sample_R2.fq", Some("R2")),
            ("SRR000001_2.fastq", Some("2")),
            ("SRR000001_4.fastq.gz", Some("4")),
            ("x_I1.fq.gz", Some("I1")),
            // No separator, so no slot token — the whole stem is the sample name.
            ("reads.fastq", None),
            // A trailing word is part of the name, not a slot.
            ("sample_trimmed.fastq", None),
            // A bare stem with nothing after the separator.
            ("sample_.fastq", None),
        ] {
            assert_eq!(
                slot_label_of(Path::new(name)).as_deref(),
                want,
                "name={name}"
            );
        }
    }

    /// All-or-nothing: one unlabelable input means no labels at all, and duplicate
    /// labels are refused because two members would collide on `--split`.
    #[test]
    fn member_labels_are_all_or_nothing() {
        let p = |s: &str| PathBuf::from(s);
        assert_eq!(
            member_labels(&[p("a_R1.fastq"), p("a_R2.fastq")]),
            vec!["R1".to_string(), "R2".to_string()]
        );
        assert!(member_labels(&[p("a_R1.fastq"), p("plain.fastq")]).is_empty());
        assert!(member_labels(&[p("a_R1.fastq"), p("b_R1.fastq")]).is_empty());
        // Single-end records nothing — there is no slot ambiguity to preserve.
        assert!(member_labels(&[p("a_R1.fastq")]).is_empty());
    }
}
