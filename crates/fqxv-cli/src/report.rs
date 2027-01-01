//! Human-facing run summaries and the formatting/styling they rely on.
//!
//! These are printed to **stderr** (stdout is reserved for piped FASTQ) directly
//! via `eprintln!`, gated only on `--quiet` — deliberately decoupled from the
//! `tracing` log level so `-v` adds diagnostics without reshaping the summary and
//! `--quiet` is the single switch that hides it. Color is applied only when
//! [`set_color`] was told stderr is an interactive terminal with color allowed.

use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use fqxv::{Info, Stats};

/// Whether summary output should be colorized. Set once at startup by
/// [`set_color`]; read by the `style::*` helpers.
static COLOR: AtomicBool = AtomicBool::new(false);

/// Enable or disable ANSI color in summaries. Call once at startup with the
/// result of "not quiet, stderr is a TTY, and `NO_COLOR` is unset".
pub(crate) fn set_color(on: bool) {
    COLOR.store(on, Ordering::Relaxed);
}

fn colored() -> bool {
    COLOR.load(Ordering::Relaxed)
}

/// Semantic styling for summary text — mirrors the palette used by the sibling
/// `sracha` tooling so the rnabioco CLIs read as one family.
mod style {
    use super::colored;
    use owo_colors::OwoColorize;
    use std::fmt::Display;

    /// Section headers and file names: bold.
    pub(crate) fn header<T: Display>(s: T) -> String {
        if colored() {
            format!("{}", s.bold())
        } else {
            format!("{s}")
        }
    }

    /// Important counts (reads, blocks): green.
    pub(crate) fn count<T: Display>(n: T) -> String {
        if colored() {
            format!("{}", n.green())
        } else {
            format!("{n}")
        }
    }

    /// Values in key/value context (sizes, ratios, rates): cyan.
    pub(crate) fn value<T: Display>(s: T) -> String {
        if colored() {
            format!("{}", s.cyan())
        } else {
            format!("{s}")
        }
    }

    /// File paths: cyan.
    pub(crate) fn path<T: Display>(s: T) -> String {
        value(s)
    }
}

/// Format a byte count as a human-readable string using decimal SI units
/// (e.g. `276.15 MB`), matching how disk/file sizes are conventionally reported
/// to users. `KB`/`MB`/`GB`/`TB` are powers of 1000. Every size `fqxv` prints for people
/// goes through here.
pub(crate) fn format_size(bytes: u64) -> String {
    const KB: u64 = 1_000;
    const MB: u64 = 1_000_000;
    const GB: u64 = 1_000_000_000;
    const TB: u64 = 1_000_000_000_000;
    if bytes >= TB {
        format!("{:.2} TB", bytes as f64 / TB as f64)
    } else if bytes >= GB {
        format!("{:.2} GB", bytes as f64 / GB as f64)
    } else if bytes >= MB {
        format!("{:.2} MB", bytes as f64 / MB as f64)
    } else if bytes >= KB {
        format!("{:.2} KB", bytes as f64 / KB as f64)
    } else {
        format!("{bytes} B")
    }
}

/// Insert thousands separators into an integer (e.g. `1234567` -> `1,234,567`).
pub(crate) fn thousands(n: u64) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, b) in bytes.iter().enumerate() {
        if i > 0 && (bytes.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(*b as char);
    }
    out
}

/// Throughput in MB/s (decimal) over `bytes` processed in `secs`, or `None` when
/// there is nothing to report (no bytes, or an immeasurably short run).
fn mb_per_s(bytes: u64, secs: f64) -> Option<f64> {
    if bytes == 0 || secs <= 0.0 {
        return None;
    }
    Some(bytes as f64 / 1_000_000.0 / secs)
}

/// Human label for a `group_size` interleaving.
fn layout_label(group_size: u8) -> String {
    match group_size {
        0 | 1 => "single-end".to_string(),
        2 => "paired".to_string(),
        g => format!("grouped x{g}"),
    }
}

/// `n` things, in the singular for one.
fn counted(n: u64, thing: &str) -> String {
    let s = if n == 1 { "" } else { "s" };
    format!("{} {thing}{s}", style::count(thousands(n)))
}

/// How many levels lossy quality was rounded to, from the tag in an archive's header.
/// `None` for lossless quality, `Some(None)` for a table this build does not know.
fn lossy_levels(tag: u8) -> Option<Option<u8>> {
    match tag {
        0 => None,
        1 => Some(Some(8)),
        2 | 4 => Some(Some(4)),
        3 => Some(Some(2)),
        5 => Some(Some(5)),
        _ => Some(None),
    }
}

/// What a finished compress run is reported from.
pub(crate) struct CompressRun<'a> {
    pub(crate) inputs: &'a [String],
    pub(crate) output: &'a Path,
    /// Bytes read from the inputs, as they are on disk or in the pipe.
    pub(crate) in_size: u64,
    pub(crate) stats: &'a Stats,
    pub(crate) secs: f64,
    /// What the archive says of itself. `None` if it could not be read back.
    pub(crate) info: Option<&'a Info>,
    /// Whether the platform was given and not detected.
    pub(crate) platform_set: bool,
    /// The number of threads used, to add a line on how the reads were coded.
    pub(crate) details: Option<usize>,
}

/// What the archive holds, and where it departs from the input.
fn contents(info: &Info, platform_set: bool) -> Vec<String> {
    let platform = match info.platform {
        fqxv::Platform::Unknown => "unknown platform".to_string(),
        p if platform_set => format!("{} (set)", p.label()),
        p => p.label().to_string(),
    };
    let discarded = info.regenerated_names;
    let quality = match lossy_levels(info.quality_binning) {
        None if discarded => "lossless sequence and quality".to_string(),
        None => "lossless".to_string(),
        Some(None) => style::header("LOSSY quality"),
        Some(Some(n)) => style::header(format!("LOSSY quality ({n} levels)")),
    };
    let mut parts = vec![platform, quality];
    if discarded {
        parts.push("order and names discarded".to_string());
    } else if !info.keep_order {
        parts.push("read order not kept".to_string());
    }
    if info.encrypted {
        parts.push("encrypted".to_string());
    }
    parts
}

/// How the reads were coded, for `-v`.
fn coding(info: &Info, threads: usize) -> Vec<String> {
    let mut parts = vec![counted(info.blocks, "block")];
    if info.shared_reference {
        let size = format_size(info.reference_bytes);
        parts.push(format!("shared reference ({size})"));
    }
    if info.grouped {
        parts.push("overlapping reads grouped".to_string());
    }
    if info.reordered && !info.shared_reference {
        parts.push("reads clustered".to_string());
    }
    if info.static_quality {
        parts.push(match info.encrypted {
            true => "quality table".to_string(),
            false => format!(
                "quality table ({} of {} blocks)",
                thousands(info.static_quality_blocks),
                thousands(info.blocks)
            ),
        });
    }
    parts.push(counted(threads as u64, "thread"));
    parts
}

/// Build the multi-line compress summary.
pub(crate) fn compress_summary(run: &CompressRun<'_>) -> String {
    let stats = run.stats;
    let src = run.inputs.join(&style::header(" + "));
    let mut out = format!(
        "{} {src} {} {}",
        style::header("compressed"),
        style::header("->"),
        style::path(run.output.display()),
    );
    // Size line: before -> after (ratio, % saved). This is the headline result, so it
    // comes before the detail. An empty input has no ratio.
    if run.in_size > 0 && stats.out_bytes > 0 {
        let ratio = run.in_size as f64 / stats.out_bytes as f64;
        let change = 100.0 * (stats.out_bytes as f64 / run.in_size as f64 - 1.0);
        // Headers and checksums make the archive of a few reads larger than they are.
        let word = if change > 0.0 { "larger" } else { "saved" };
        out.push_str(&format!(
            "\n  {} {} {}  ({}, {} {word})",
            style::value(format_size(run.in_size)),
            style::header("->"),
            style::value(format_size(stats.out_bytes)),
            style::value(format!("{ratio:.2}x")),
            style::value(format!("{:.1}%", change.abs())),
        ));
    } else {
        out.push_str(&format!(
            "\n  archive {}",
            style::value(format_size(stats.out_bytes))
        ));
    }
    let mut parts = vec![layout_label(stats.group_size), counted(stats.reads, "read")];
    if let Some(info) = run.info {
        parts.extend(contents(info, run.platform_set));
    }
    out.push_str(&format!("\n  {}", parts.join(" · ")));
    if let (Some(info), Some(threads)) = (run.info, run.details) {
        out.push_str(&format!("\n  {}", coding(info, threads).join(" · ")));
    }
    out.push_str(&format!(
        "\n  {}",
        style::value(format!("{:.1}s", run.secs))
    ));
    if let Some(rate) = mb_per_s(run.in_size, run.secs) {
        out.push_str(&format!(" · {}", style::value(format!("{rate:.1} MB/s"))));
    }
    out
}

/// Build the multi-line decompress summary. `dest` describes where the FASTQ went
/// (a path, a `--split` prefix, or `stdout`).
pub(crate) fn decompress_summary(input: &Path, dest: &str, stats: &Stats, secs: f64) -> String {
    let mut out = format!(
        "{} {} {} {}",
        style::header("decompressed"),
        style::path(input.display()),
        style::header("->"),
        style::path(dest),
    );
    let mut line = format!(
        "\n  {} · {} in {}",
        counted(stats.reads, "read"),
        counted(stats.blocks, "block"),
        style::value(format!("{secs:.1}s")),
    );
    if stats.out_bytes > 0 {
        line.push_str(&format!(
            "  ·  {}",
            style::value(format_size(stats.out_bytes))
        ));
        if let Some(rate) = mb_per_s(stats.out_bytes, secs) {
            line.push_str(&format!(" ({})", style::value(format!("{rate:.1} MB/s"))));
        }
    }
    out.push_str(&line);
    out
}

/// Say how decompressed reads differ from the ones that were compressed, or `None` if they
/// do not. `quality` is whether quality was written, `stored_order` whether `--stored-order`
/// was given.
pub(crate) fn departure_note(info: &Info, quality: bool, stored_order: bool) -> Option<String> {
    let mut parts = Vec::new();
    match lossy_levels(info.quality_binning).filter(|_| quality) {
        None => {}
        Some(None) => parts.push("quality scores were rounded".to_string()),
        Some(Some(n)) => parts.push(format!("quality scores were rounded to {n} levels")),
    }
    if info.regenerated_names {
        parts.push("read order and names were discarded".to_string());
    } else if !info.keep_order {
        parts.push("read order was not kept".to_string());
    } else if info.grouped && stored_order {
        parts.push("reads are in stored order (--stored-order)".to_string());
    }
    (!parts.is_empty()).then(|| format!("note: differs from the original: {}", parts.join("; ")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_size_scales() {
        assert_eq!(format_size(0), "0 B");
        assert_eq!(format_size(999), "999 B");
        assert_eq!(format_size(1_000), "1.00 KB");
        assert_eq!(format_size(1_000_000), "1.00 MB");
        assert_eq!(format_size(1_000_000_000), "1.00 GB");
        assert_eq!(format_size(1_000_000_000_000), "1.00 TB");
    }

    #[test]
    fn thousands_basics() {
        assert_eq!(thousands(0), "0");
        assert_eq!(thousands(1_000), "1,000");
        assert_eq!(thousands(1_234_567), "1,234,567");
    }

    #[test]
    fn mb_per_s_guards_zero() {
        assert!(mb_per_s(0, 1.0).is_none());
        assert!(mb_per_s(1_000_000, 0.0).is_none());
        assert!(mb_per_s(1_000_000, 1.0).is_some());
    }

    /// The lines of a summary of 40,000 paired reads, 1000 bytes in and 250 out.
    fn summary(info: &Info, platform_set: bool, details: Option<usize>) -> Vec<String> {
        let stats = Stats {
            reads: 40_000,
            blocks: 2,
            out_bytes: 250_000,
            group_size: 2,
        };
        let text = compress_summary(&CompressRun {
            inputs: &["-".to_string()],
            output: Path::new("out.fqxv"),
            in_size: 1_000_000,
            stats: &stats,
            secs: 0.5,
            info: Some(info),
            platform_set,
            details,
        });
        text.lines().map(str::to_string).collect()
    }

    fn plain() -> Info {
        Info {
            platform: fqxv::Platform::Illumina,
            keep_order: true,
            blocks: 2,
            ..Info::default()
        }
    }

    #[test]
    fn compress_summary_of_the_default() {
        assert_eq!(
            summary(&plain(), false, None),
            [
                "compressed - -> out.fqxv",
                "  1.00 MB -> 250.00 KB  (4.00x, 75.0% saved)",
                "  paired · 40,000 reads · Illumina · lossless",
                "  0.5s · 2.0 MB/s",
            ]
        );
    }

    #[test]
    fn a_tiny_input_grows() {
        let stats = Stats {
            reads: 1,
            blocks: 1,
            out_bytes: 300,
            group_size: 1,
        };
        let said = compress_summary(&CompressRun {
            inputs: &["a.fq".to_string()],
            output: Path::new("a.fqxv"),
            in_size: 100,
            stats: &stats,
            secs: 0.0,
            info: None,
            platform_set: false,
            details: None,
        });
        assert!(said.contains("(0.33x, 200.0% larger)"), "{said}");
        assert!(said.contains("single-end · 1 read\n"), "{said}");
    }

    #[test]
    fn compress_summary_names_departures() {
        let of = |info: &Info, set| summary(info, set, None)[2].clone();
        let unknown = Info {
            platform: fqxv::Platform::Unknown,
            encrypted: true,
            ..plain()
        };
        assert!(of(&unknown, false).ends_with("· unknown platform · lossless · encrypted"));
        let set = Info {
            platform: fqxv::Platform::Nanopore,
            quality_binning: 3,
            ..plain()
        };
        assert!(of(&set, true).ends_with("· Oxford Nanopore (set) · LOSSY quality (2 levels)"));
        let shuffled = Info {
            keep_order: false,
            regenerated_names: true,
            ..plain()
        };
        assert!(
            of(&shuffled, false)
                .ends_with("· lossless sequence and quality · order and names discarded")
        );
        let any = Info {
            keep_order: false,
            ..plain()
        };
        assert!(of(&any, false).ends_with("· lossless · read order not kept"));
    }

    #[test]
    fn compress_summary_details() {
        let info = Info {
            shared_reference: true,
            reference_bytes: 1_200_000,
            static_quality: true,
            static_quality_blocks: 1,
            ..plain()
        };
        assert_eq!(
            summary(&info, false, Some(1))[3],
            "  2 blocks · shared reference (1.20 MB) · quality table (1 of 2 blocks) · 1 thread"
        );
    }

    #[test]
    fn departures_are_noted_on_decompress() {
        assert_eq!(departure_note(&plain(), true, true), None);
        let info = Info {
            quality_binning: 3,
            keep_order: false,
            regenerated_names: true,
            ..plain()
        };
        let said = departure_note(&info, true, false).unwrap();
        assert!(said.contains("rounded to 2 levels; read order and names were discarded"));
        // FASTA has no quality to differ.
        assert!(
            !departure_note(&info, false, false)
                .unwrap()
                .contains("quality")
        );
        let grouped = Info {
            grouped: true,
            ..plain()
        };
        assert_eq!(departure_note(&grouped, true, false), None);
        assert!(departure_note(&grouped, true, true).is_some());
    }
}
