//! `fqxv` command-line interface — a thin front-end over the [`fqxv`] library.

mod errors;
mod origin;
mod output;
mod password;
mod progress;
mod q93;
mod report;
mod sources;

use std::fs::File;
use std::io::{self, BufRead, IsTerminal, Read, Seek, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, sync_channel};
use std::time::Instant;

use anyhow::Context;
use clap::builder::styling::{AnsiColor, Effects, Styles};
use clap::{Parser, Subcommand, ValueEnum};
use flate2::read::MultiGzDecoder;
use serde::Serialize;
use tabled::builder::Builder as TableBuilder;
use tabled::settings::object::Columns;
use tabled::settings::{Alignment, Modify, Style};
use tracing::warn;
use tracing_subscriber::{EnvFilter, fmt};

use report::format_size;

/// Terminal color scheme for `--help` (shared with the rnabioco tooling look):
/// yellow-bold headings, green-bold literals, cyan value placeholders.
const STYLES: Styles = Styles::styled()
    .header(AnsiColor::Yellow.on_default().effects(Effects::BOLD))
    .usage(AnsiColor::Yellow.on_default().effects(Effects::BOLD))
    .literal(AnsiColor::Green.on_default().effects(Effects::BOLD))
    .placeholder(AnsiColor::Cyan.on_default());

/// Worked examples, appended under the top-level `--help`.
const EXAMPLES: &str = "\
Examples:
  # Compress a single-end FASTQ (gzip auto-detected; -o defaults to reads.fqxv)
  fqxv compress reads.fastq.gz

  # Paired-end: mates are interleaved per spot into one archive
  fqxv compress sample_R1.fastq.gz sample_R2.fastq.gz

  # Compress quickly and in less memory, for a larger archive
  fqxv compress reads.fastq.gz --fast

  # Stream to stdout (-Z, always raw) and pipe straight into an aligner
  fqxv decompress sample.fqxv -Z | bwa mem -p ref.fa -

  # Restore the separate mate files -> sample_R1.fastq.gz, sample_R2.fastq.gz
  fqxv decompress sample.fqxv --split sample
  # ...or plain, numbered: sample_1.fastq, sample_2.fastq
  fqxv decompress sample.fqxv --split sample --no-gzip --mate-style num

  # Inspect an archive without decompressing it (add --json or --tsv for scripts)
  fqxv info sample.fqxv
  # ...with content stats (read-length spread, GC%, quality dist); decodes fully
  fqxv info sample.fqxv --stats

  # Download from SRA with sracha (rnabioco/sracha-rs) and archive in one pass,
  # nothing hitting disk: -Z streams interleaved FASTQ to stdout, '-' reads it,
  # and the spot layout (paired, or single-cell up to R1/R2/I1/I2) is detected
  # from the read names (override with --interleaved N)
  sracha get -Z --split interleaved SRR2584863 | fqxv compress - -o SRR2584863.fqxv
";

/// Version reported by `--version`: the crate version alone for a clean
/// release-tag build, or with the git description appended for anything else
/// (`0.3.0 (v0.3.0-7-gab12cd34-dirty)`). Assembled in `build.rs`, which also
/// explains the release/development distinction.
const VERSION: &str = env!("FQXV_VERSION");

/// Most reads per spot the shared reference takes, so that the default can use it.
const MAX_SHARED_SPOT: usize = 4;

/// Reference-free FASTQ archiver for short-read data.
#[derive(Debug, Parser)]
#[command(name = "fqxv", version = VERSION, about, long_about = None, styles = STYLES, after_help = EXAMPLES, max_term_width = 100)]
struct Cli {
    #[command(subcommand)]
    command: Command,

    /// Number of worker threads (0 = all cores).
    ///
    /// Capped at the cores this process may use, so an explicit value never
    /// oversubscribes. More threads take more memory. Governs both compression and
    /// the parallel BGZF decode path.
    #[arg(
        long,
        global = true,
        default_value_t = 0,
        value_name = "N",
        help_heading = "Global options"
    )]
    threads: usize,

    /// Increase log verbosity (repeatable: -v, -vv, -vvv).
    ///
    /// -v adds info, -vv adds debug, -vvv adds trace with targets, thread ids,
    /// and span timing. All logs go to stderr, so piped FASTQ stays clean.
    /// Overridden by RUST_LOG if set.
    #[arg(short, long, global = true, action = clap::ArgAction::Count, help_heading = "Global options")]
    verbose: u8,

    /// Silence all output except errors.
    ///
    /// Suppresses the progress indicator, the end-of-run summary and warnings,
    /// including those about discarded data.
    #[arg(
        short,
        long,
        global = true,
        conflicts_with = "verbose",
        help_heading = "Global options"
    )]
    quiet: bool,
}

/// Writes a log event as `warning: what happened`, the form of every other message.
struct PlainEvents;

impl<S, N> fmt::FormatEvent<S, N> for PlainEvents
where
    S: tracing::Subscriber + for<'a> tracing_subscriber::registry::LookupSpan<'a>,
    N: for<'a> fmt::FormatFields<'a> + 'static,
{
    fn format_event(
        &self,
        ctx: &fmt::FmtContext<'_, S, N>,
        mut writer: fmt::format::Writer<'_>,
        event: &tracing::Event<'_>,
    ) -> std::fmt::Result {
        let (label, color) = match *event.metadata().level() {
            tracing::Level::ERROR => ("error", 31),
            tracing::Level::WARN => ("warning", 33),
            tracing::Level::INFO => ("info", 32),
            tracing::Level::DEBUG => ("debug", 34),
            tracing::Level::TRACE => ("trace", 35),
        };
        if writer.has_ansi_escapes() {
            write!(writer, "\x1b[{color}m{label}:\x1b[0m ")?;
        } else {
            write!(writer, "{label}: ")?;
        }
        ctx.field_format().format_fields(writer.by_ref(), event)?;
        writeln!(writer)
    }
}

/// Whether to use color on stderr: only on a terminal, and not if `NO_COLOR` is set.
fn color_stderr() -> bool {
    io::stderr().is_terminal() && std::env::var_os("NO_COLOR").is_none()
}

/// Install the `tracing` subscriber. Verbosity comes from `-v/-vv/-vvv` and
/// `--quiet`; a set `RUST_LOG` overrides the computed level entirely. All output
/// goes to **stderr** so decompressed FASTQ on stdout stays uncontaminated.
///
/// The default (no `-v`) is `warn`: the user-facing surface is the progress
/// indicator plus the end-of-run summary, so routine `info` diagnostics — which
/// otherwise interleave with and smear the live spinner/bar — are held back to
/// `-v`. `-vv` adds `debug`, `-vvv` adds `trace` with targets and timing.
fn init_tracing(verbose: u8, quiet: bool) {
    let level = if quiet {
        "error"
    } else {
        match verbose {
            0 => "warn",
            1 => "info",
            2 => "debug",
            _ => "trace",
        }
    };
    // Scope to our own crates so dependency noise (rayon, noodles) stays out even
    // at trace; RUST_LOG, when set, takes over completely.
    let filter = EnvFilter::try_from_default_env()
        .unwrap_or_else(|_| EnvFilter::new(format!("fqxv={level},fqxv_cli={level}")));
    let builder = fmt()
        .with_writer(io::stderr)
        .with_env_filter(filter)
        .with_ansi(color_stderr())
        .with_level(true);
    // -vvv adds the noisy-but-useful detail; lower levels stay terse.
    if verbose >= 3 {
        builder
            .with_target(true)
            .with_thread_ids(true)
            .with_span_events(fmt::format::FmtSpan::CLOSE)
            .init();
    } else {
        builder.event_format(PlainEvents).init();
    }
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Compress FASTQ to `.fqxv`.
    ///
    /// Give multiple inputs to interleave per-spot files (paired mates, or
    /// single-cell R1/R2/I1/I2) into one archive.
    Compress {
        /// Input FASTQ file(s), or `-` for stdin.
        ///
        /// Plain or gzipped; `-` reads one stream from stdin. One file =
        /// single-end, 2 = paired, 3-4 = single-cell; multiple files are
        /// interleaved per spot. Order is preserved for `--split`.
        #[arg(num_args = 1.., required = true)]
        inputs: Vec<PathBuf>,
        /// Output `.fqxv` path or directory (default: the current directory).
        ///
        /// Defaults to the first input's name with the FASTQ/gzip extension
        /// replaced by `.fqxv` (`reads.fastq.gz` -> `reads.fqxv`), written
        /// to the current directory, or into `-o` if that is a directory; mate files lose the part that tells them apart
        /// (`s_1.fastq s_2.fastq` -> `s.fqxv`). Required when the input is stdin (`-`).
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Overwrite the output archive if it already exists.
        ///
        /// Without this, an existing output path is left untouched and the
        /// command errors, so a stray `compress` can't silently clobber an
        /// archive.
        #[arg(short = 'f', long)]
        force: bool,
        /// Compress quickly and in less memory, for a larger archive.
        ///
        /// Skips the search for redundancy across short reads and grouping of long
        /// reads that the default does. On deeply sequenced short reads the archive
        /// is often two to three times the size. Nanopore archives decompress two to
        /// three times as fast as the default's. Still lossless. The same as
        /// `--level 5`.
        #[arg(long)]
        fast: bool,
        /// Smallest archive, at the cost of quality detail (lossy).
        ///
        /// Changes the data. Compresses as the default does, and rounds quality
        /// scores to the coarsest table for the platform: 2 levels for short reads,
        /// 4 for Nanopore, 5 for PacBio. The original scores cannot be recovered.
        /// Sequence, names and read order are kept exactly. `--quality-bin` picks a
        /// gentler table.
        #[arg(long, conflicts_with_all = ["fast", "level", "quality_bin", "max"])]
        max_lossy: bool,
        /// Deprecated: maximum lossless compression is now the default.
        ///
        /// Accepted so that existing scripts keep working, and lossless as before.
        /// Overrides `--level` and `--order`, as it always did.
        #[arg(long, hide = true, conflicts_with = "fast")]
        max: bool,
        /// Re-decode the archive after writing to confirm it round-trips.
        ///
        /// Recommended before deleting the source FASTQ (or see `--rm-source`). Catches a codec or
        /// memory error that produced a CRC-valid-but-wrong archive. Adds a full
        /// decode pass. On failure the archive is kept under a temporary name
        /// beside the output, and the command exits non-zero.
        #[arg(long, conflicts_with = "estimate")]
        verify: bool,
        /// Delete the input files once the archive is known to hold them; implies
        /// `--verify`.
        ///
        /// Goes further than `--verify`: decodes the archive and compares it with the
        /// inputs, read again, byte for byte, except for what archives do not keep:
        /// text after the `+` of a separator line (some SRA tools repeat the read
        /// name there) and whether an input ends in a newline. Only then, with the
        /// archive flushed to disk, are they deleted. After any error or interruption they are all still
        /// there. Refused for stdin, symbolic links, an input that is also the output,
        /// and options that do not keep everything (`--max-lossy`, `--quality-bin`,
        /// `--order shuffle`, and `--order any` without `--keep-order`).
        #[arg(long, conflicts_with_all = ["estimate", "max_lossy"])]
        rm_source: bool,
        /// Estimate the ratio and archive size from a sample, then exit.
        ///
        /// Writes nothing, and does not code the data: it measures the empirical
        /// entropy of a bounded leading sample (names are the exception — those
        /// are coded with the real tokenizer) and projects the whole-file archive
        /// from it, at a fraction of a real run's cost. Redundancy across reads is
        /// not modeled, so the estimate is close with `--fast` or `--level`, and an
        /// upper limit otherwise: the real archive comes out this size or smaller,
        /// often much smaller. Pass `tsv` for a two-line machine-readable table (`file`,
        /// `input_bytes`, `est_fqxv_bytes`, `ratio`) instead of the human report.
        #[arg(long, value_enum, num_args = 0..=1, default_missing_value = "human", value_name = "FORMAT")]
        estimate: Option<EstimateFormat>,
        /// Effort for `--fast` compression (1-9); implies `--fast`.
        ///
        /// Higher levels raise the sequence context order (up to level 5) and the
        /// block size, and from level 8 add a hashed high-order model, for a better
        /// ratio at more time and memory. No level looks for redundancy across short
        /// reads, so even 9 is usually larger than the default without `--level`.
        #[arg(
            short,
            long,
            value_name = "N",
            help_heading = "Advanced",
            value_parser = clap::value_parser!(u8).range(1..=9)
        )]
        level: Option<u8>,
        /// Opt-in lossy quality binning.
        ///
        /// Changes the data. Quantizes quality scores to a fixed set of levels
        /// (Illumina 8/4/2-bin, or the Nanopore/HiFi CoLoRd cutpoints) for a
        /// smaller quality stream at the cost of exact fidelity.
        #[arg(long, value_enum, default_value_t = QualityBin::Lossless, value_name = "TABLE", help_heading = "Advanced")]
        quality_bin: QualityBin,
        /// Read-order guarantee.
        ///
        /// `preserve` restores the original order on decompress. `any` lets
        /// single-end reads come back in a different order where that makes the
        /// archive smaller. Names cost more out of order than the order itself, so
        /// for short reads that is rare, and the archive is mostly the same as with
        /// `preserve`. `shuffle` discards the original order and all original names, and
        /// numbers the reads instead, which makes short-read archives much smaller.
        /// Sequence and quality are kept exactly, and mates (or the reads of a
        /// single-cell spot) stay together and in their order. Paired/grouped input
        /// keeps its order and names with `any`, and with `shuffle` only if it has more
        /// than four reads per spot, `--no-rescue` is given, or reads hardly overlap.
        #[arg(long, value_enum, default_value_t = ReadOrder::Preserve, help_heading = "Advanced")]
        order: ReadOrder,
        /// With `--order any`, force original read order to be restored.
        ///
        /// Stores a permutation and codes names/quality in original order. By
        /// default single-end reorder picks this automatically when it makes the
        /// archive smaller — counter-style names (e.g. an incrementing `.N N`)
        /// delta-code to almost nothing in original order, so the permutation
        /// beats a scrambled-name stream. Pass this to force it on.
        #[arg(long, help_heading = "Advanced")]
        keep_order: bool,
        /// With `--order any`, disable the adaptive assembly codecs.
        ///
        /// Clusters the reads, with the faster single-contig sequence codec only, and
        /// holds the whole input in memory: at least twice the size of the uncompressed
        /// FASTQ. Without this, short reads are coded against a reference built from
        /// them instead, as they are by default. Where that does not pay, reorder
        /// codes each block with every codec and keeps the smaller — plus, when
        /// a shared global reference nets a whole-file win, stores it once and
        /// codes reads as positions on it (never worse than block-local) —
        /// recovering reads the single-contig codec would strand as literals at
        /// a higher encode cost. No effect unless reads are reordered.
        #[arg(long = "no-rescue", help_heading = "Advanced")]
        no_rescue: bool,
        /// Reads per row group (block); overrides the level's block size.
        ///
        /// Decouples random-access granularity from effort: smaller groups give
        /// finer random access and more parallelism at some ratio cost (the
        /// order-k sequence model trains on fewer reads), larger groups the
        /// reverse. Useful when archiving to object storage where you want to
        /// fetch small ranges. On long-read input, where a raw-sequence byte
        /// budget normally sets the block size, an explicit N makes the read
        /// count alone govern the cut — e.g. `--block-reads 2000` on ~14 kb
        /// nanopore reads yields ~28 MB blocks for more decode parallelism.
        /// Every block costs about 5 kB whatever it holds, so blocks of a few hundred
        /// short reads or fewer make a much larger archive.
        /// Ignored where reads are reordered (`--order any`), which clusters globally,
        /// and where grouping long reads makes the archive smaller.
        #[arg(long, value_name = "N", help_heading = "Advanced")]
        block_reads: Option<usize>,
        /// Compress files given together even if their first reads are named
        /// differently.
        ///
        /// Without this they are refused, since they are then usually not mates:
        /// for instance two samples matched by one glob.
        #[arg(long, help_heading = "Advanced")]
        allow_mismatched_names: bool,
        /// Force single-input interleaving, in members per spot.
        ///
        /// Auto-detected from read names by default, for 2 (paired, as from
        /// `sracha get -Z`) through 4 (single-cell R1/R2/I1/I2); pass to force a
        /// value, including 1 for single-end, or for spots wider than 4. Ignored
        /// with multiple inputs. A group size of 0 is meaningless and rejected.
        #[arg(
            long,
            value_name = "N",
            help_heading = "Advanced",
            value_parser = clap::value_parser!(u8).range(1..)
        )]
        interleaved: Option<u8>,
        /// Sequencing platform to record (default: auto-detect).
        ///
        /// Auto-detected from the read names by default; pass to force it (e.g.
        /// for unusual name conventions the detector doesn't recognize).
        #[arg(long, value_enum, help_heading = "Advanced")]
        platform: Option<Platform>,
        /// Name the reads that `--order shuffle` renumbers after this identifier.
        ///
        /// A run accession or sample name: reads become `<ID>.1`, `<ID>.2`, …, with
        /// `/1`, `/2` for the reads of a pair or spot. Without it, an SRA accession
        /// that every name starts with is used.
        #[arg(long, value_name = "ID", value_parser = name_prefix, help_heading = "Advanced")]
        name_prefix: Option<String>,
        /// Keep your own metadata, a JSON file, in the archive.
        ///
        /// Any valid JSON, such as sample details, stored compressed and just as it is
        /// written. `fqxv info` shows it. Encrypted together with the reads by
        /// `--encrypt`.
        #[arg(long, value_name = "FILE", conflicts_with = "estimate")]
        metadata: Option<PathBuf>,
        /// What to record about the input files.
        ///
        /// `all` keeps each file's name (without its folder), the size and XXH3 hash of
        /// its FASTQ, and, if it is gzipped, the size and MD5 of the file itself.
        /// `checksums` leaves out the names. `fqxv info` shows what was recorded, and
        /// `fqxv verify --source` checks the archive against it.
        #[arg(long, value_enum, default_value_t = SourceInfo::All, value_name = "WHAT", help_heading = "Advanced")]
        source_info: SourceInfo,
        /// Directory for temporary files (default: `$TMPDIR`, or the system's).
        ///
        /// Used only on long reads, only above 2 GiB of FASTQ, and not with `--fast`
        /// or `--level`. Needs about as much space as the uncompressed FASTQ.
        #[arg(long, value_name = "DIR", help_heading = "Advanced")]
        temp_dir: Option<PathBuf>,
        /// Encrypt the archive with a passphrase (ChaCha20-Poly1305, per-block AEAD).
        ///
        /// The passphrase is read from --password-file, the FQXV_PASSWORD
        /// environment variable, or (interactively, with confirmation) a hidden
        /// terminal prompt — in that order. There is no recovery without it:
        /// losing the passphrase means losing the archive. Not supported together
        /// with --order any/shuffle. Spots of more than four reads are then not
        /// reordered, so those archives are larger. Reads that wait in a temporary
        /// file are encrypted there too.
        #[arg(long, help_heading = "Encryption")]
        encrypt: bool,
        /// Read the passphrase from a file's contents (requires --encrypt).
        ///
        /// A single trailing newline is stripped; every other byte is the
        /// passphrase verbatim, no encoding assumed. Keep this file
        /// access-controlled — fqxv does not manage its permissions or lifecycle.
        #[arg(
            long,
            requires = "encrypt",
            value_name = "PATH",
            help_heading = "Encryption"
        )]
        password_file: Option<PathBuf>,
        /// Experimental: code short reads against a reference built from them.
        ///
        /// Read order is preserved, and the reference is dropped if it does not make the
        /// archive smaller. Needs a release that reads this layout to decompress.
        #[arg(long, hide = true, conflicts_with = "order")]
        shared_reference: bool,
        /// Experimental: code four-value qualities from a table fitted to the file.
        ///
        /// The default does so already for files that keep their read order. This asks
        /// for it with `--fast`, `--level` or `--order` too. Each block keeps whichever
        /// quality stream is smaller, so the archive is never larger than without this.
        /// Needs a release that reads such archives to decompress.
        #[arg(long, hide = true)]
        static_quality: bool,
    },
    /// Decompress a `.fqxv` file to FASTQ.
    ///
    /// Writes interleaved FASTQ by default; `--split` restores separate
    /// per-spot mate files and `-Z` streams to stdout.
    ///
    /// The input may be `-` for stdin: the archive is streamed and decoded on the
    /// fly, so a remote archive is read by piping a transfer tool in — e.g.
    /// `aws s3 cp s3://bkt/reads.fqxv - | fqxv decompress - -Z | bwa mem ref.fa -`
    /// (or `curl`/`gsutil cat`) aligns reads as they arrive without staging the file
    /// to disk, and the transfer tool handles all the auth, retries, and resume.
    /// (`--recover` and `--split` still need a seekable file — a stream can't be
    /// rewound.)
    Decompress {
        /// Input `.fqxv` file, or `-` to stream from stdin.
        input: PathBuf,
        /// Interleaved FASTQ output file (`.gz` => BGZF).
        ///
        /// A `.gz` extension writes block-gzip (BGZF); any other extension
        /// writes plain FASTQ. Use `-Z/--stdout` (or `-o -`) to stream to stdout
        /// instead.
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Stream interleaved FASTQ (always raw) to stdout.
        ///
        /// E.g. to pipe into an aligner:
        /// `fqxv decompress x.fqxv -Z | bwa mem -p ref -`. Required to write to
        /// stdout: with no `-o`/`--split`/`-Z`, files are written to the current
        /// directory, named for the archive.
        #[arg(short = 'Z', long, conflicts_with_all = ["output", "split"])]
        stdout: bool,
        /// Restore separate per-spot mate files under `<prefix>`, or into it if it
        /// is a directory.
        ///
        /// Writes `<prefix>_R1.fastq.gz … _R<G>.fastq.gz` (block-gzip by default;
        /// see `--mate-style`/`--no-gzip`).
        #[arg(long, conflicts_with = "output", value_name = "PREFIX")]
        split: Option<PathBuf>,
        /// Overwrite output FASTQ file(s) if they already exist.
        ///
        /// Without this, an existing output (`-o FILE` or any `--split` mate
        /// file) is left untouched and the command errors before decoding.
        /// Ignored when writing to stdout (`-Z`/`-o -`).
        #[arg(short = 'f', long)]
        force: bool,
        /// Labeling for `--split` outputs: `r` (`_R1`) or `num` (`_1`).
        ///
        /// `auto` (default) restores the slot labels the archive recorded, falling
        /// back to `_R1`,`_R2`,…; `r` forces `_R1`,`_R2`,… and `num` forces
        /// `_1`,`_2`,… regardless of what was recorded.
        #[arg(long, value_enum, default_value_t = MateStyle::Auto, conflicts_with_all = ["output", "stdout"], value_name = "STYLE", help_heading = "Advanced")]
        mate_style: MateStyle,
        /// Write plain `.fastq` for `--split` and the default outputs (default is
        /// `.fastq.gz`).
        ///
        /// For `-o FILE`, compression follows the file extension instead.
        #[arg(long, conflicts_with_all = ["output", "stdout"], help_heading = "Advanced")]
        no_gzip: bool,
        /// Best-effort recovery of a corrupted archive.
        ///
        /// Skip blocks that fail their CRC and decode the rest, reporting what
        /// was lost. Interleaved output only (plain, non-reordered archives).
        #[arg(long, conflicts_with = "split", help_heading = "Advanced")]
        recover: bool,
        /// Write FASTA instead of FASTQ — the quality stream is skipped, not
        /// decoded (~12x faster on long-read archives, where quality dominates
        /// decode; ~1.3-1.6x single-threaded on short-read Illumina).
        ///
        /// For sequence-only consumers (k-mer counters, classifiers, aligners
        /// that ignore base qualities). Emits single-line `>name` + sequence
        /// records, interleaved for grouped archives, in the same order a full
        /// decompress would emit them.
        #[arg(long, conflicts_with_all = ["split", "recover"])]
        fasta: bool,
        /// Let reads come out in the order they are stored.
        ///
        /// Only matters for long-read archives written without `--fast`, which may keep
        /// overlapping reads together. Restoring the original order of those means
        /// decoding everything before the first read can be written; with this flag
        /// output starts at once and needs no temporary space.
        #[arg(long, help_heading = "Advanced")]
        any_order: bool,
        /// Directory for temporary files (default: `$TMPDIR`, or the system's).
        ///
        /// Used only while restoring the read order of a grouped long-read archive
        /// that decodes to more than 2 GiB. Needs about as much space as the FASTQ.
        #[arg(long, value_name = "DIR", help_heading = "Advanced")]
        temp_dir: Option<PathBuf>,
        /// Passphrase for an encrypted archive (see FQXV_PASSWORD / --password-file
        /// on `compress`).
        ///
        /// Only needed against an encrypted archive; ignored (no error) against a
        /// plain one. For a seekable file input, a missing passphrase on an
        /// encrypted archive falls back to an interactive hidden prompt; stdin
        /// input cannot pause mid-stream to prompt and errors instead.
        #[arg(long, value_name = "PATH", help_heading = "Encryption")]
        password_file: Option<PathBuf>,
    },
    /// Print `.fqxv` container metadata and per-stream sizes.
    ///
    /// Give several files or a directory (scanned recursively for `*.fqxv`) to
    /// report a batch — one TSV/JSON entry per archive, keyed by filename.
    Info {
        /// Input `.fqxv` file(s), or a directory scanned for `*.fqxv`.
        #[arg(num_args = 1.., required = true)]
        inputs: Vec<PathBuf>,
        /// Also report content statistics (decodes the whole archive).
        ///
        /// Read-length spread, base composition, GC%, and the quality
        /// distribution. Unlike the default metadata-only report (which just
        /// reads the header and footer index), this costs a full decompress.
        #[arg(long, short = 's')]
        stats: bool,
        /// Emit machine-readable TSV instead of the human report.
        ///
        /// A single file keeps the stable one-row columns (benchmark harness /
        /// scripts); a batch prepends a `file` column and prints one row per
        /// archive.
        #[arg(long, conflicts_with = "json")]
        tsv: bool,
        /// Emit a JSON object instead of the human report.
        #[arg(long)]
        json: bool,
        /// Passphrase for the encrypted parts of an archive: what it records about its
        /// source files, and the reads for `--stats`.
        ///
        /// Everything else is shown without it. Never prompts; pass this or set
        /// FQXV_PASSWORD.
        #[arg(long, value_name = "PATH", help_heading = "Encryption")]
        password_file: Option<PathBuf>,
    },
    /// Verify archive integrity (CRC checks) without writing output.
    ///
    /// Prints a table of per-check results; exits non-zero if any archive is
    /// corrupt or could not be checked. Give several files or a directory (scanned
    /// recursively for `*.fqxv`) to verify a batch.
    Verify {
        /// Input `.fqxv` file(s), or a directory scanned for `*.fqxv`.
        #[arg(num_args = 1.., required = true)]
        inputs: Vec<PathBuf>,
        /// Faster, weaker check: per-block CRC via the footer index.
        ///
        /// Verifies each block's stored CRC through the footer index (parallel
        /// positioned reads) instead of the whole-file digest. Skips the header,
        /// footer, and inter-block framing bytes.
        #[arg(long)]
        quick: bool,
        /// Also check that the archive decodes to the FASTQ it was made from.
        ///
        /// Decodes the whole archive and compares it with the hash of each file's FASTQ,
        /// recorded when it was compressed. Skipped, and reported so, if the archive
        /// has no such record, or if the FASTQ held something archives do not keep:
        /// text after the `+`, Windows line endings, or whatever a lossy option drops.
        #[arg(long)]
        source: bool,
        /// Emit tab-separated per-check rows instead of the human table.
        ///
        /// A batch prepends a `file` column so rows from different archives stay
        /// distinct.
        #[arg(long, conflicts_with = "json")]
        tsv: bool,
        /// Emit a JSON object instead of the human table.
        #[arg(long)]
        json: bool,
        /// Passphrase for an encrypted archive's footer-authentication check.
        ///
        /// Optional even for an encrypted archive: without it, every check that
        /// needs no key still runs (header, footer, block/whole-file CRCs); with
        /// it, an additional "footer auth tag" check proves the passphrase is
        /// correct and that no block was dropped from the archive's tail. Never
        /// prompts interactively — pass this or set FQXV_PASSWORD explicitly, so
        /// a routine batch `fqxv verify *.fqxv` never blocks on a TTY prompt.
        #[arg(long, value_name = "PATH", help_heading = "Encryption")]
        password_file: Option<PathBuf>,
    },
}

/// What `--source-info` records about the input files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum SourceInfo {
    /// Names, sizes and checksums (default).
    All,
    /// Sizes and checksums only.
    Checksums,
    /// Nothing.
    None,
}

/// Read-order guarantee exposed on the CLI. Reordering (`Any`) is a compression
/// technique, not a user-facing knob — the user picks the property they care
/// about (does my order survive?), and the library chooses the mechanism.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum ReadOrder {
    /// Original read order is restored on decompress (default).
    Preserve,
    /// Allow reordering for a better ratio; single-end order may change.
    Any,
    /// Discard the original read order AND names entirely for the smallest
    /// archive: renumber the reads and regenerate the names, dropping both the
    /// order permutation and the name stream. Names that only count (e.g. SRA
    /// `@RUN.N N`) keep their form but land on other reads; any other names are
    /// replaced with a fresh 1..n counter. **Reorder-lossy — original names and
    /// order are not recoverable** (sequence and quality preserved exactly, and
    /// the reads of a spot stay together and in their order).
    Shuffle,
}

/// Output format for `compress --estimate`. Bare `--estimate` selects `Human`
/// (via `default_missing_value`); `--estimate tsv` selects the scriptable table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, ValueEnum)]
enum EstimateFormat {
    /// Human-readable projection report (default).
    #[default]
    Human,
    /// Two lines — a header then one data row: `file`, `input_bytes`,
    /// `est_fqxv_bytes`, `ratio` (current on-disk size / estimated archive size).
    Tsv,
}

/// Labeling for the per-mate files produced by `decompress --split`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum MateStyle {
    /// Reuse the slot labels the archive recorded, else `_R1`, `_R2`, … (default).
    Auto,
    /// `_R1`, `_R2`, … — the Illumina convention.
    R,
    /// `_1`, `_2`, … — bare member numbers.
    Num,
}

/// Lossy quality quantization choices exposed on the CLI.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum QualityBin {
    /// Fully lossless (default).
    Lossless,
    /// Illumina standard 8-level binning (lossy).
    Bin8,
    /// Illumina documented 4-level binning (NovaSeq X / RTA4; lossy).
    Bin4,
    /// Custom 2-level binning (lossy).
    Bin2,
    /// Oxford Nanopore 4-level binning (lossy; CoLoRd ONT cutpoints).
    Ont,
    /// PacBio HiFi 5-level binning (lossy; CoLoRd HiFi cutpoints, Q93 kept).
    Hifi,
}

/// Sequencing platform override for `compress --platform` (absent = auto-detect).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Platform {
    /// Illumina (colon-delimited instrument names).
    Illumina,
    /// Oxford Nanopore (UUID read names).
    Nanopore,
    /// PacBio (movie/zmw read names).
    Pacbio,
    /// MGI / BGI (V/E/DP-prefixed read names).
    Mgi,
}

impl From<Platform> for fqxv::Platform {
    fn from(p: Platform) -> Self {
        match p {
            Platform::Illumina => fqxv::Platform::Illumina,
            Platform::Nanopore => fqxv::Platform::Nanopore,
            Platform::Pacbio => fqxv::Platform::PacBio,
            Platform::Mgi => fqxv::Platform::MgiBgi,
        }
    }
}

impl From<QualityBin> for fqxv::QualityBinning {
    fn from(b: QualityBin) -> Self {
        match b {
            QualityBin::Lossless => fqxv::QualityBinning::Lossless,
            QualityBin::Bin8 => fqxv::QualityBinning::Bin8,
            QualityBin::Bin4 => fqxv::QualityBinning::Bin4,
            QualityBin::Bin2 => fqxv::QualityBinning::Bin2,
            QualityBin::Ont => fqxv::QualityBinning::BinOnt,
            QualityBin::Hifi => fqxv::QualityBinning::BinHifi,
        }
    }
}

/// `--temp-dir` with the library's default memory limit.
fn spool_options(dir: Option<PathBuf>) -> fqxv::SpoolOptions {
    fqxv::SpoolOptions {
        dir,
        ..Default::default()
    }
}

/// The library's settings for `level`, or for the default if `best`.
///
/// The default is level 9, but cuts long reads for parallel decoding as the lower levels
/// do. Level 9 itself gives that up for the last percent or two (#273).
fn level_params(level: u8, best: bool) -> fqxv::Params {
    let mut params = fqxv::Params::for_level(level);
    if best {
        params.block_seq_bytes = 0;
        params.quality_chunks = 0;
    }
    params
}

/// Resolve the `--threads` budget to a concrete worker count: 0 means all
/// available cores, and any explicit request is clamped to what physically
/// exists so we never oversubscribe. Mirrors the library's compression pool
/// sizing so decode and compress use the same budget.
fn resolve_threads(threads: usize) -> usize {
    let available = std::thread::available_parallelism().map_or(1, |n| n.get());
    if threads == 0 {
        available
    } else {
        threads.min(available)
    }
}

/// Size rayon's global thread pool to the `--threads` budget. The parallel BGZF
/// decoder ([`noodles_bgzf::io::MultithreadedReader`]) runs on this global pool,
/// so this makes `--threads` govern decode as well as compress. Must run before
/// any rayon use; a re-init error would only occur if the pool were already
/// built, which never happens this early.
fn configure_global_pool(threads: usize) -> Result<(), rayon::ThreadPoolBuildError> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(resolve_threads(threads))
        .build_global()
}

/// The exit code of a program that SIGPIPE ends, as a shell reports it.
const EXIT_BROKEN_PIPE: i32 = 141;

/// Whether `e` comes from writing to a pipe whose reader is gone, as in `| head`.
fn is_broken_pipe(e: &anyhow::Error) -> bool {
    e.chain().any(|cause| {
        let io = match cause.downcast_ref() {
            Some(fqxv::Error::Io(e)) => Some(e),
            _ => cause.downcast_ref::<io::Error>(),
        };
        io.is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe)
    })
}

fn main() -> anyhow::Result<()> {
    let done = run();
    if let Err(e) = &done
        && is_broken_pipe(e)
    {
        // The reader has what it wanted. Not 0, since not all was written.
        std::process::exit(EXIT_BROKEN_PIPE);
    }
    // On one line, causes and all: returning the error would list them under it.
    if let Err(e) = done {
        eprintln!("Error: {e:#}");
        std::process::exit(1);
    }
    Ok(())
}

fn run() -> anyhow::Result<()> {
    let cli = Cli::parse();
    let subject = match &cli.command {
        Command::Compress { inputs, .. } => errors::Subject::Fastq(inputs.clone()),
        Command::Decompress { input, recover, .. } => errors::Subject::Archive {
            path: input.clone(),
            recover: *recover,
        },
        Command::Info { .. } | Command::Verify { .. } => errors::Subject::Batch,
    };
    run_command(cli).map_err(|e| subject.explain(e))
}

fn run_command(cli: Cli) -> anyhow::Result<()> {
    init_tracing(cli.verbose, cli.quiet);
    // Color the user-facing summaries only on an interactive stderr with color
    // permitted; honor the `NO_COLOR` convention. Quiet mode prints no summary,
    // so color is moot there.
    report::set_color(!cli.quiet && color_stderr());
    progress::set_quiet(cli.quiet);
    configure_global_pool(cli.threads).context("configuring the global thread pool")?;
    // Clean up an in-progress temp archive if we are interrupted mid-compress, so
    // an interrupted stream never orphans a partial file (the atomic rename
    // already guarantees no corrupt archive lands at the destination path).
    output::install_interrupt_handler();
    match cli.command {
        Command::Compress {
            inputs,
            output,
            force,
            level,
            block_reads,
            fast,
            max_lossy,
            max,
            interleaved,
            allow_mismatched_names,
            order,
            no_rescue,
            keep_order,
            quality_bin,
            platform,
            name_prefix,
            temp_dir,
            metadata,
            source_info,
            estimate,
            verify,
            rm_source,
            encrypt,
            password_file,
            shared_reference,
            static_quality,
        } => {
            if output.as_deref().is_some_and(is_stdin) {
                anyhow::bail!("compress cannot write to stdout; pass -o FILE");
            }
            if max {
                warn!(
                    "--max is deprecated: maximum lossless compression is now the default \
                     (for the smallest lossy archive, see --max-lossy)"
                );
            }
            // By default, use whatever finds redundancy across reads. The library
            // picks by the input — a shared reference for short reads, grouping for
            // long ones — and keeps it only if it is smaller. `--fast` and `--level`
            // turn that off.
            let best = max || !(fast || level.is_some());
            let level = if best { 9 } else { level.unwrap_or(5) };
            let order = if max { ReadOrder::Preserve } else { order };
            let asked = order;
            let interleaved = interleaved.filter(|_| inputs.len() == 1);
            // The shared reference keeps read order. Spots wider than it takes reorder
            // instead and restore the order, which cannot be encrypted.
            let spot = interleaved.map_or(inputs.len(), usize::from);
            let keeps = best && order == ReadOrder::Preserve;
            // It serves for the other orders too, unless clustering is asked for.
            let shares =
                (keeps || order != ReadOrder::Preserve && !no_rescue) && spot <= MAX_SHARED_SPOT;
            let order = if keeps && !shares && !encrypt {
                ReadOrder::Any
            } else {
                order
            };
            // `--order any`/`shuffle` turn on reordering; the library forces the
            // permutation (keep_order) back on for grouped input, so paired
            // archives still round-trip in order. `shuffle` additionally opts into
            // name regeneration (reorder-lossy), and gives up the order of pairs too
            // where they are coded against the shared reference.
            let reorders = order != ReadOrder::Preserve;
            if encrypt && reorders {
                anyhow::bail!("--encrypt does not support --order any/shuffle");
            }
            if name_prefix.is_some() && asked != ReadOrder::Shuffle {
                anyhow::bail!(
                    "--name-prefix names the reads that --order shuffle renumbers; \
                     add --order shuffle, or leave it out to keep the original names"
                );
            }
            if name_prefix.is_some() && keep_order {
                anyhow::bail!("--name-prefix cannot be used with --keep-order, which keeps names");
            }
            if inputs.len() > 1 && !allow_mismatched_names {
                refuse_unrelated_inputs(&inputs)?;
            }
            // Before the output is named, or an archive caught by a glob such as
            // `sample_*` is reported as a clash with the output name instead.
            refuse_unfit_inputs(&inputs)?;
            let output = match output {
                Some(dir) if dir.is_dir() => Some(dir.join(default_archive_name(&inputs)?)),
                Some(p) => Some(p),
                // Nothing is written, so stdin needs no name.
                None if estimate.is_some() => None,
                None => Some(default_archive_name(&inputs)?),
            };
            // Before the inputs are first read, so that a later change is noticed.
            let sources = match &output {
                Some(output) if rm_source => {
                    if quality_bin != QualityBin::Lossless {
                        anyhow::bail!("--rm-source cannot be combined with lossy --quality-bin");
                    }
                    if asked == ReadOrder::Shuffle || asked == ReadOrder::Any && !keep_order {
                        anyhow::bail!(
                            "--rm-source needs read order and names kept: \
                             use --order preserve (the default) or --order any --keep-order"
                        );
                    }
                    let sources = sources::Sources::check(&inputs, output)?;
                    for path in &inputs {
                        sources::refuse_crlf(open_input(path)?, path)?;
                    }
                    Some(sources)
                }
                _ => None,
            };
            let verify = verify || rm_source;
            // Whether all reads are clustered, for which they are held in memory.
            let clusters = reorders && !shares;
            warn_ineffective(
                asked,
                reorders,
                clusters,
                keep_order,
                no_rescue,
                block_reads,
            );
            let recorder = match source_info {
                SourceInfo::None => None,
                _ => Some(origin::Recorder::new(source_info == SourceInfo::All)),
            }
            .filter(|_| estimate.is_none());
            // With `--max-lossy`, picked from the first reads. Those of stdin cannot be
            // read twice, so they are kept to be put back in front of the rest.
            let mut head = None;
            let quality_binning = if max_lossy {
                let from_stdin = inputs.iter().any(|p| is_stdin(p));
                if from_stdin && (estimate.is_some() || inputs.len() > 1) {
                    anyhow::bail!(
                        "--max-lossy cannot read `-` with --estimate or several inputs; \
                         name a table with --quality-bin instead"
                    );
                }
                let counter = Arc::new(AtomicU64::new(0));
                // Only stdin is not opened again to be compressed.
                let recorder = recorder.as_ref().filter(|_| from_stdin);
                let mut reader = open_input_recorded(&inputs[0], Arc::clone(&counter), recorder)?;
                let first = first_reads(&mut *reader)?;
                let binning = coarsest_binning(&first, platform.map(Into::into))
                    .map_err(|e| errors::Subject::Fastq(inputs.clone()).explain(e))
                    .context("reading the first reads, to pick the quality table")?;
                if from_stdin {
                    head = Some((first, reader, counter));
                }
                if !cli.quiet {
                    eprintln!(
                        "lossy: rounding quality scores to {} levels",
                        binning_levels(binning).1
                    );
                }
                binning
            } else {
                quality_bin.into()
            };
            // Resolved before any output file is created, so a passphrase typo or
            // a cancelled prompt never leaves a partial archive behind.
            let encrypt_spec = if encrypt {
                Some(fqxv::EncryptSpec {
                    passphrase: password::resolve_passphrase_for_compress(password_file.as_deref())
                        .context("resolving --encrypt passphrase")?,
                    kdf: fqxv::KdfParams::DEFAULT,
                })
            } else {
                None
            };
            // Captured before `encrypt_spec` moves into `params`, so `--verify`'s
            // round-trip decode below can reuse the same passphrase with no
            // second prompt.
            let verify_password = encrypt_spec.as_ref().map(|s| s.passphrase.clone());
            let user_metadata = metadata.as_deref().map(origin::read_user_metadata);
            let user_metadata = user_metadata.transpose()?;
            let block_reads = block_reads.filter(|&n| n > 0);
            let base = level_params(level, best);
            let params = fqxv::Params {
                // An explicit --block-reads overrides the level's block size,
                // decoupling random-access granularity from effort. A zero is
                // meaningless; treat it as "unset" and fall back to the level. Tiny
                // blocks no longer bomb: the sequence codec caps its per-block model
                // to the block's own base count (see `fqxv_seq::encode`).
                block_reads: block_reads.unwrap_or(base.block_reads),
                // An explicit --block-reads keeps its historical semantics: the
                // read count alone sets the block size (byte budget pinned to the
                // hard cap).
                block_seq_bytes: match block_reads {
                    Some(_) => usize::MAX,
                    None => base.block_seq_bytes,
                },
                quality_binning,
                reorder: reorders,
                keep_order: keep_order && reorders,
                rescue: !no_rescue && reorders,
                regenerate_names: order == ReadOrder::Shuffle,
                name_prefix,
                // The library compares the result with the ungrouped archive and
                // keeps the smaller, at more than twice the time.
                group_reads: best,
                spool: spool_options(temp_dir.clone()),
                threads: cli.threads,
                platform: platform.map(Into::into),
                // Record which slot each input came from, so `--split` can restore
                // the original per-slot names instead of renumbering positionally.
                // Empty unless every input yields a distinct slot token.
                member_labels: member_labels_for(&inputs),
                encrypt: encrypt_spec,
                shared_reference: (shared_reference || shares).then(|| {
                    let mut s = fqxv::SharedReference::default();
                    if block_reads.is_some() {
                        s.min_blocks = 1; // the size asked for, however few blocks that makes
                    }
                    s
                }),
                // The library uses it where it applies and pays.
                static_quality: static_quality || shares,
                compact_names: None,
                name_units: None,
                memory: None,
                metadata: origin::metadata_source(recorder.clone(), user_metadata),
                ..base
            };
            warn_redundant_binning(&inputs, params.quality_binning);
            // Set while compressing, if the table folds away Q93 that the input holds.
            let q93_lost = Arc::new(AtomicBool::new(false));
            let watched = !matches!(
                params.quality_binning,
                fqxv::QualityBinning::Lossless | fqxv::QualityBinning::BinHifi
            );
            let watch_q93 = |reader: Box<dyn Read + Send>| -> Box<dyn Read + Send> {
                if watched {
                    Box::new(q93::Q93Watch::new(reader, Arc::clone(&q93_lost)))
                } else {
                    reader
                }
            };
            // `--estimate` samples the input and reports a projected ratio/size
            // without writing an archive, so it short-circuits the whole compress
            // path (no output file is resolved or created).
            if let Some(fmt) = estimate {
                return run_estimate(&inputs, params, best || reorders || shared_reference, fmt);
            }
            if asked == ReadOrder::Shuffle && !keep_order {
                // Clustering spots of several reads keeps their order.
                warn_shuffle(clusters && spot > 1);
            }
            if clusters {
                warn_held_in_memory(&inputs);
            }
            let output = output.expect("named unless estimating");
            // Write to a sibling temp file and rename into place only once the
            // whole archive is on disk. An interrupted or failed run then never
            // leaves a footer-less, corrupt `.fqxv` at the destination path.
            let (archive, out) = output::AtomicOutput::create(&output, force)?;
            // Kept to flush the archive through, once written.
            let written = match &sources {
                Some(_) => Some(out.try_clone().context("opening the output")?),
                None => None,
            };

            // The reorder path reads the whole input up front before its
            // single-threaded compute begins, so input-byte progress would stall
            // at 100% mid-run — give it an indeterminate readout and name it after
            // the slow work. The streaming path tracks input consumption, so it
            // gets a live bar (a percentage when the input size is known, a
            // bytes + rate readout for a stdin stream of unknown length).
            // Named after the archive, or after the input where it goes to stdout.
            let named = match inputs.first() {
                Some(first) if output.as_os_str() == "-" => first,
                _ => &output,
            };
            let label = progress_label("compress", named);
            let spin_msg = if clusters {
                "compressing (reorder — this can take a while)…"
            } else {
                "compressing…"
            };

            let t0 = Instant::now();
            let (stats, in_size) = if inputs.len() == 1 {
                // Create the byte counter before opening the reader so the
                // gzip-sniffing read — which blocks on a not-yet-ready stdin — is
                // already counted and the indicator is live while we wait on the
                // upstream producer (a pause reads as `0 B`, not a hang).
                let total = single_input_len(&inputs[0], clusters);
                let (reader, counter): (Box<dyn Read + Send>, _) = match head {
                    Some((first, rest, counter)) => {
                        (Box::new(io::Cursor::new(first).chain(rest)), counter)
                    }
                    None => {
                        let counter = Arc::new(AtomicU64::new(0));
                        let recorder = recorder.as_ref();
                        let reader =
                            open_input_recorded(&inputs[0], Arc::clone(&counter), recorder)?;
                        (reader, counter)
                    }
                };
                let reader = watch_q93(warn_crlf(reader, &inputs[0])?);
                let bar =
                    progress::Bar::start(spin_msg, &label, cli.quiet, Arc::clone(&counter), total);
                let stats = match interleaved {
                    None => fqxv::compress_auto(reader, out, params)?,
                    Some(g) if g > 1 => fqxv::compress_interleaved(reader, out, params, g)?,
                    Some(_) => fqxv::compress(reader, out, params)?,
                };
                bar.abandon();
                (stats, counter.load(Ordering::Relaxed))
            } else {
                // Interleaving reads every input in lockstep, so one shared counter
                // over all of them against their summed length is the same measure
                // the single-input bar uses — paired mates get a real percentage
                // rather than the bare spinner this path used to fall back to.
                let counter = Arc::new(AtomicU64::new(0));
                let total = multi_input_len(&inputs, clusters);
                let readers: Vec<Box<dyn Read + Send>> = inputs
                    .iter()
                    .map(|p| {
                        let reader =
                            open_input_recorded(p, Arc::clone(&counter), recorder.as_ref())?;
                        warn_crlf(reader, p).map(watch_q93)
                    })
                    .collect::<anyhow::Result<_>>()?;
                let bar =
                    progress::Bar::start(spin_msg, &label, cli.quiet, Arc::clone(&counter), total);
                let stats = fqxv::compress_multi(readers, out, params)?;
                bar.abandon();
                (stats, counter.load(Ordering::Relaxed))
            };
            let secs = t0.elapsed().as_secs_f64();

            // Optional read-after-write verification: fully decode the archive we
            // just wrote and confirm it round-trips *before* publishing it. We
            // verify the temp file and only commit (atomically rename into place)
            // on success, so `--verify` never leaves a bad archive at the
            // destination. On a mismatch or decode error the temp is kept off the
            // final path for inspection and we bail non-zero. On a `?` bail
            // elsewhere the spinner's Drop clears its line before the error prints.
            if verify {
                let sp = progress::Spinner::start("verifying…", cli.quiet);
                let verified = File::open(archive.temp_path())
                    .with_context(|| {
                        format!("reopening {} to verify", archive.temp_path().display())
                    })
                    .and_then(|f| {
                        let opts = fqxv::DecodeOptions {
                            threads: cli.threads,
                            password: verify_password.clone(),
                            spool: spool_options(temp_dir),
                            ..Default::default()
                        };
                        if sources.is_some() {
                            verify_against(f, &inputs, opts)
                        } else {
                            fqxv::verify_roundtrip(f, opts).context("verifying the archive")
                        }
                    });
                match verified {
                    Ok(decoded) if decoded == stats.reads => sp.abandon(),
                    Ok(decoded) => {
                        let kept = archive.keep_for_inspection();
                        anyhow::bail!(
                            "verification decoded {decoded} reads but {} were written; \
                             unverified output kept at {} (not published to {})",
                            stats.reads,
                            kept.display(),
                            output.display()
                        );
                    }
                    Err(e) => {
                        let kept = archive.keep_for_inspection();
                        return Err(e.context(format!(
                            "unverified output kept at {} (not published to {})",
                            kept.display(),
                            output.display()
                        )));
                    }
                }
            }
            // Publish: atomically move the finished, verified archive into place.
            match &written {
                Some(file) => archive
                    .commit_durably(file)
                    .context("--rm-source: no input was deleted")?,
                None => archive.commit()?,
            }
            if q93_lost.load(Ordering::Relaxed) {
                warn!(
                    "the {} quality table does not keep Q93 (`~`): the Q93 values in the input \
                     are lost in the archive; use --quality-bin hifi to keep them",
                    binning_levels(quality_binning).0
                );
            }

            // User-facing summary: printed to stderr, gated only on `--quiet` and
            // deliberately independent of the tracing log level. The structured
            // line below is diagnostics only (visible at `-v`).
            if !cli.quiet {
                let names: Vec<String> = inputs.iter().map(|p| p.display().to_string()).collect();
                // From the archive itself: what was asked for is not always what it uses.
                let info = File::open(&output).ok().and_then(|f| fqxv::inspect(f).ok());
                eprintln!(
                    "{}",
                    report::compress_summary(&report::CompressRun {
                        inputs: &names,
                        output: &output,
                        in_size,
                        stats: &stats,
                        secs,
                        info: info.as_ref(),
                        platform_set: platform.is_some(),
                        details: (cli.verbose > 0).then(|| resolve_threads(cli.threads)),
                    })
                );
                if verify {
                    let how = if sources.is_some() {
                        "archive decodes to the input"
                    } else {
                        "archive fully decodes"
                    };
                    eprintln!("verified: {how} ({} reads)", stats.reads);
                }
            }
            // Last, when nothing else can fail.
            if let Some(sources) = sources {
                let removed = sources.remove().with_context(|| {
                    format!("--rm-source: the archive {} is complete", output.display())
                })?;
                if !cli.quiet {
                    for path in removed {
                        eprintln!("deleted: {}", path.display());
                    }
                }
            }
            tracing::debug!(
                reads = stats.reads,
                inputs = inputs.len(),
                blocks = stats.blocks,
                out_bytes = stats.out_bytes,
                secs = format_args!("{secs:.1}"),
                "compressed"
            );
        }
        Command::Decompress {
            input,
            output,
            stdout,
            split,
            mate_style,
            no_gzip,
            recover,
            force,
            fasta,
            any_order,
            temp_dir,
            password_file,
        } => {
            // Input is a local path or stdin (`-`). stdin streams the archive body
            // straight into the decoder (`decompress` only needs `Read`) — the way
            // to read from S3/HTTP is to pipe a transfer tool in (see `is_stdin`).
            // A file is seekable, so `open_in` can reopen it (for the footer
            // pre-check and the `--split` header peek); stdin can only be consumed
            // once, so those paths are gated off below.
            let stdin_input = is_stdin(&input);
            if stdin_input && recover {
                // Recovery rescans for block-sync markers, which needs to seek —
                // stdin can't be rewound.
                anyhow::bail!(
                    "--recover needs a seekable file; stdin can't be rewound to rescan \
                     for block boundaries — write the stream to a file first"
                );
            }
            if stdin_input && split.is_some() {
                // The group size is needed to open the output files, and the header read
                // again after that.
                anyhow::bail!(
                    "--split can't read from stdin (it needs a second pass for the header); \
                     write the stream to a file first, or decode interleaved with -Z"
                );
            }
            // Said before stdin is read: there is no name to write to.
            if stdin_input && output.is_none() && !stdout && split.is_none() {
                anyhow::bail!(NO_OUTPUT);
            }
            // What the header says, known without a password. stdin gives it once, so
            // those bytes are put back in front of the rest.
            let mut piped: Option<Box<dyn Read + Send>> = None;
            let header = if stdin_input {
                let mut head = HeadCopy {
                    inner: io::stdin(),
                    copy: Vec::new(),
                };
                let header = fqxv::peek(&mut head)?;
                let HeadCopy { inner, copy } = head;
                piped = Some(Box::new(io::Cursor::new(copy).chain(inner)));
                header
            } else {
                fqxv::peek(
                    File::open(&input)
                        .with_context(|| format!("opening input {}", input.display()))?,
                )?
            };
            // With no destination named, write to the current directory under the
            // archive's name: mate files for grouped reads, one file otherwise.
            let (mut output, mut split) = (output, split);
            if output.is_none() && split.is_none() && !stdout {
                let stem = archive_stem(&input);
                if header.group_size > 1 && !fasta && !recover {
                    split = Some(PathBuf::from(stem));
                } else {
                    output = Some(default_fastq_name(&stem, fasta, !no_gzip));
                }
            }
            // A directory stands for the default name in it.
            if !stdin_input {
                let stem = archive_stem(&input);
                output = output.map(|p| match p.is_dir() {
                    true => p.join(default_fastq_name(&stem, fasta, true)),
                    false => p,
                });
                split = split.map(|p| if p.is_dir() { p.join(&stem) } else { p });
            }
            let note = report::departure_note(&header, !fasta, any_order).filter(|_| !cli.quiet);
            let mut open_in = || -> anyhow::Result<Box<dyn Read + Send>> {
                if stdin_input {
                    piped.take().context("stdin can only be read once")
                } else {
                    Ok(Box::new(File::open(&input).with_context(|| {
                        format!("opening input {}", input.display())
                    })?))
                }
            };
            // An archive on stdin leaves no terminal to prompt on: it relies on
            // --password-file/$FQXV_PASSWORD or the library's own clear
            // PasswordRequired error.
            let prompt_ok = header.encrypted && !stdin_input && io::stdin().is_terminal();
            let password =
                password::resolve_passphrase_for_decode(password_file.as_deref(), prompt_ok)
                    .context("resolving passphrase")?;
            let opts = fqxv::DecodeOptions {
                threads: cli.threads,
                password,
                stored_order: any_order,
                spool: spool_options(temp_dir),
                ..Default::default()
            };
            // Where the decoded FASTQ is headed, for the summary line. Computed
            // from borrows before `split`/`output` are consumed below.
            let dest = if let Some(prefix) = split.as_ref() {
                format!("{}_*", prefix.display())
            } else if stdout || output.as_deref().is_some_and(|p| p.as_os_str() == "-") {
                "stdout".to_string()
            } else if let Some(o) = output.as_ref() {
                o.display().to_string()
            } else {
                "stdout".to_string()
            };
            let to_stdout = split.is_none()
                && match output.as_deref() {
                    Some(path) => path.as_os_str() == "-",
                    None => stdout,
                };
            let no_progress = cli.quiet || (to_stdout && !progress::stdout_is_file());
            let t0 = Instant::now();
            if recover {
                // Recovery deliberately tolerates missing/corrupt blocks, so the
                // completeness check below does not apply here.
                let (pending, mut sink) = open_sink(output.as_deref(), stdout, force)?;
                let sp = progress::Spinner::start("recovering…", no_progress);
                let archive = File::open(&input)
                    .with_context(|| format!("opening input {}", input.display()))?;
                let rec = fqxv::decompress_recover(archive, &mut sink, opts)?;
                sink.finish()?;
                let secs = t0.elapsed().as_secs_f64();
                sp.abandon();
                if rec.frames_repaired > 0 {
                    eprintln!(
                        "warning: repaired {} damaged reference frame(s) — nothing is lost by \
                         that, but recompress the output to have an intact archive",
                        rec.frames_repaired
                    );
                }
                if rec.frames_lost > 0 {
                    eprintln!(
                        "warning: {} reference frame(s) could not be repaired — blocks that need \
                         them are skipped",
                        rec.frames_lost
                    );
                }
                // On stderr so these show even when decoded FASTQ is piped out.
                if rec.footer_lost {
                    let skipped = match rec.blocks_skipped {
                        0 => String::new(),
                        n => format!(", skipped {n} corrupt block(s)"),
                    };
                    eprintln!(
                        "warning: the archive is cut short or its end is damaged (no footer): \
                         recovered {} block(s), {} read(s){skipped}; how many reads are missing \
                         is unknown",
                        rec.blocks_recovered, rec.stats.reads
                    );
                } else if rec.blocks_skipped > 0 {
                    eprintln!(
                        "warning: recovered {} block(s), skipped {} corrupt block(s) — {} read(s) lost",
                        rec.blocks_recovered, rec.blocks_skipped, rec.reads_lost
                    );
                }
                if rec.order_lost {
                    eprintln!(
                        "warning: the original read order could not be restored — reads are in \
                         stored order"
                    );
                }
                // An archive of no reads has none to recover, and that is no failure.
                if rec.stats.reads == 0 && (rec.footer_lost || rec.blocks_skipped > 0) {
                    anyhow::bail!("no reads could be recovered from {}", input.display());
                }
                // Recovery's output is deliberately incomplete, but it is still a
                // *finished* artifact — publish it only once the salvage is done,
                // so an interrupt mid-recover doesn't masquerade as one.
                if let Some(pending) = pending {
                    pending.commit()?;
                }
                if !cli.quiet {
                    eprintln!(
                        "{}",
                        report::decompress_summary(&input, &dest, &rec.stats, secs)
                    );
                }
                if let Some(note) = note {
                    eprintln!("{note}");
                }
                tracing::debug!(
                    reads = rec.stats.reads,
                    blocks = rec.blocks_recovered,
                    skipped = rec.blocks_skipped,
                    reads_lost = rec.reads_lost,
                    secs = format_args!("{secs:.1}"),
                    "recovered"
                );
            } else {
                // Read the footer's authoritative read count first. For a truncated
                // archive (which also lost its footer) this errors before any output
                // is written; otherwise we compare it against what we actually
                // decode so a silently short file is caught rather than trusted.
                // stdin can't seek to the footer, so it skips this: the terminator
                // frame marks a clean end and per-block CRCs catch a truncated
                // stream (decode hits EOF before the terminator).
                let expected = if stdin_input {
                    None
                } else {
                    fqxv::expected_reads(
                        File::open(&input)
                            .with_context(|| format!("opening input {}", input.display()))?,
                    )?
                };
                // Reads written drive the readout, measured against the footer's
                // count. Archive bytes consumed would be the easier counter but a
                // misleading one: decode pulls blocks in batches of `--threads`, so
                // input consumption runs ahead of the work and pins at 100% while
                // the last batch is still decoding. Output records track what is
                // actually finished. A global-reorder archive has no footer count,
                // and degrades to a reads-so-far readout.
                // Before the progress bar, so that a destination that cannot be
                // written is reported without a decompression seeming to start.
                let split_mates = split.is_some();
                let (pending, mut sinks): (Vec<_>, Vec<FastqSink>) = if let Some(prefix) = split {
                    let g = header.group_size as usize;
                    let labels = &header.member_labels;
                    let (pending, sinks): (Vec<_>, Vec<FastqSink>) = (1..=g)
                        .map(|i| {
                            let stored = labels.get(i - 1).map(String::as_str);
                            open_fastq_file(
                                &split_path(&prefix, i, mate_style, stored, !no_gzip),
                                force,
                            )
                        })
                        .collect::<anyhow::Result<Vec<_>>>()?
                        .into_iter()
                        .unzip();
                    (pending, sinks)
                } else {
                    let (pending, sink) = open_sink(output.as_deref(), stdout, force)?;
                    (pending.into_iter().collect(), vec![sink])
                };
                let done = Arc::new(AtomicU64::new(0));
                let lines = Arc::new(AtomicU64::new(0));
                let bar = progress::Bar::start_with_unit(
                    "decompressing…",
                    progress_label("decompress", &input),
                    no_progress,
                    Arc::clone(&done),
                    expected,
                    progress::Unit::Reads,
                );
                // Commits are deferred until after the completeness check below, so
                // a truncated archive leaves nothing at the destination names.
                let stats = if split_mates {
                    let mut sinks: Vec<CountingSink> = sinks
                        .into_iter()
                        .map(|s| CountingSink::new(s, Arc::clone(&lines), Arc::clone(&done), 4))
                        .collect();
                    let stats = fqxv::decompress_split(open_in()?, &mut sinks, opts)?;
                    for sink in sinks {
                        sink.into_inner().finish()?;
                    }
                    stats
                } else {
                    let sink = sinks.pop().context("no output was opened")?;
                    // FASTA records are two lines, FASTQ four — the counting
                    // sink needs the right divisor for the progress readout.
                    let lines_per_record = if fasta { 2 } else { 4 };
                    let mut sink = CountingSink::new(
                        sink,
                        Arc::clone(&lines),
                        Arc::clone(&done),
                        lines_per_record,
                    );
                    let stats = if fasta {
                        fqxv::decompress_fasta(open_in()?, &mut sink, opts)?
                    } else {
                        fqxv::decompress(open_in()?, &mut sink, opts)?
                    };
                    sink.into_inner().finish()?;
                    stats
                };
                if let Some(expected) = expected
                    && stats.reads != expected
                {
                    anyhow::bail!(
                        "archive is truncated: footer declares {expected} reads but only \
                             {} were decoded — the output is incomplete",
                        stats.reads
                    );
                }
                for out in pending {
                    out.commit()?;
                }
                let secs = t0.elapsed().as_secs_f64();
                bar.abandon();
                if !cli.quiet {
                    eprintln!(
                        "{}",
                        report::decompress_summary(&input, &dest, &stats, secs)
                    );
                }
                if let Some(note) = note {
                    eprintln!("{note}");
                }
                tracing::debug!(
                    reads = stats.reads,
                    blocks = stats.blocks,
                    secs = format_args!("{secs:.1}"),
                    "decompressed"
                );
            }
        }
        Command::Info {
            inputs,
            tsv,
            json,
            stats,
            password_file,
        } => {
            // Never prompts, like `verify`.
            let password = password::resolve_passphrase_for_decode(password_file.as_deref(), false)
                .context("resolving passphrase")?;
            let opts = fqxv::DecodeOptions {
                threads: cli.threads,
                password,
                ..Default::default()
            };
            print_info(&inputs, tsv, json, stats, &opts)?
        }
        Command::Verify {
            inputs,
            quick,
            source,
            tsv,
            json,
            password_file,
        } => {
            // Never prompts (see the flag's own help text) — resolves only from
            // --password-file/$FQXV_PASSWORD.
            let password = password::resolve_passphrase_for_decode(password_file.as_deref(), false)
                .context("resolving passphrase")?;
            print_verify(&inputs, quick, source, tsv, json, cli.threads, password)?
        }
    }
    Ok(())
}

/// A per-stream size row in the machine-readable [`InfoReport`].
#[derive(Debug, Serialize)]
struct StreamJson {
    bytes: u64,
    /// Share of the three compressed streams, in percent (0 when empty).
    pct: f64,
    /// This stream's compressed bytes divided by read count (null when there are
    /// no reads).
    #[serde(skip_serializing_if = "Option::is_none")]
    per_read: Option<f64>,
}

/// `info --json`'s `quality_table`: an archive whose qualities may be coded from a
/// table fitted to the file.
#[derive(Debug, Serialize)]
struct InfoQualityTable {
    /// Bytes the table takes, both copies; counted in the quality stream's size, or in
    /// `encrypted_bytes`.
    bytes: u64,
    /// Blocks whose quality is coded from the table. Absent for an encrypted archive,
    /// whose blocks do not show it.
    #[serde(skip_serializing_if = "Option::is_none")]
    blocks: Option<u64>,
}

/// JSON shape emitted by `fqxv info --json`. Mirrors the human report and adds
/// derived fields (labels, percentages, bytes/read) so consumers don't have to
/// recompute them. Unlike the TSV line this is free to grow.
#[derive(Debug, Serialize)]
struct InfoReport {
    file: String,
    file_size: u64,
    /// Human-readable file size (e.g. `"1.06 MB"`).
    file_size_human: String,
    platform: String,
    /// False if the end of the archive is missing or damaged: `reads`, `blocks` and the
    /// sizes are then only of what was found.
    complete: bool,
    reads: u64,
    /// Present only for grouped/paired archives (`group_size > 1`).
    #[serde(skip_serializing_if = "Option::is_none")]
    spots: Option<u64>,
    blocks: u64,
    layout: String,
    group_size: u8,
    sequence_order: u8,
    quality: String,
    quality_binning: u8,
    reordered: bool,
    read_order_preserved: bool,
    /// Whether blocks hold overlapping reads instead of consecutive ones.
    grouped: bool,
    /// The archive's quality table; present only when it has one.
    #[serde(skip_serializing_if = "Option::is_none")]
    quality_table: Option<InfoQualityTable>,
    plus_normalized: bool,
    /// Per-stream compressed sizes. Absent for an encrypted archive: whole-block
    /// encryption means the per-stream split can't be known without decrypting
    /// every block — see `encrypted_bytes` instead.
    #[serde(skip_serializing_if = "Option::is_none")]
    streams: Option<InfoStreams>,
    /// Compressed stream bytes divided by read count (null when there are none,
    /// or the archive is encrypted).
    #[serde(skip_serializing_if = "Option::is_none")]
    bytes_per_read: Option<f64>,
    /// On-disk container format version.
    format_version: u16,
    /// Stored whole-file CRC-32C as lowercase hex (absent for the footer-less
    /// whole-file-reorder layout and truncated archives). The value `verify`
    /// recomputes.
    #[serde(skip_serializing_if = "Option::is_none")]
    whole_file_crc: Option<String>,
    /// Whether the archive is encrypted (readable without a passphrase).
    encrypted: bool,
    /// Total on-disk ciphertext bytes across all blocks. Present only when
    /// `encrypted` is true.
    #[serde(skip_serializing_if = "Option::is_none")]
    encrypted_bytes: Option<u64>,
    /// The files the archive was made from; present only when it records them.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    sources: Vec<origin::SourceJson>,
    /// The JSON given with `compress --metadata`, as it was written.
    #[serde(skip_serializing_if = "Option::is_none")]
    metadata: Option<Box<serde_json::value::RawValue>>,
    /// Whether the archive has either of those two but does not show them, because it is
    /// encrypted and no passphrase was given, or because they are damaged.
    #[serde(skip_serializing_if = "Option::is_none")]
    metadata_error: Option<String>,
    /// Content statistics from a full decode; present only with `--stats`.
    #[serde(skip_serializing_if = "Option::is_none")]
    stats: Option<StatsJson>,
}

/// Content statistics nested in [`InfoReport`] under `--stats` — mirrors
/// [`fqxv::ContentStats`] with derived percentages precomputed.
#[derive(Debug, Serialize)]
struct StatsJson {
    reads: u64,
    bases: u64,
    min_length: u32,
    max_length: u32,
    /// Null when there are no reads.
    #[serde(skip_serializing_if = "Option::is_none")]
    mean_length: Option<f64>,
    /// True when every read shares one length.
    fixed_length: bool,
    /// `(G + C) / (A + C + G + T)`; null for an all-N or empty archive.
    #[serde(skip_serializing_if = "Option::is_none")]
    gc_fraction: Option<f64>,
    /// Mean Phred quality over every base; null when there are no bases.
    #[serde(skip_serializing_if = "Option::is_none")]
    mean_quality: Option<f64>,
    base_composition: BaseCompositionJson,
    /// Per-Phred quality counts, only for values that occur (ascending).
    quality_histogram: Vec<QualBucketJson>,
}

/// Absolute base counts nested in [`StatsJson`].
#[derive(Debug, Serialize)]
struct BaseCompositionJson {
    a: u64,
    c: u64,
    g: u64,
    t: u64,
    n: u64,
    other: u64,
}

/// One occupied Phred bucket in [`StatsJson::quality_histogram`].
#[derive(Debug, Serialize)]
struct QualBucketJson {
    phred: u8,
    count: u64,
}

/// The `streams` object nested in [`InfoReport`].
#[derive(Debug, Serialize)]
struct InfoStreams {
    names: StreamJson,
    sequence: StreamJson,
    quality: StreamJson,
    total: StreamJson,
}

/// An `info`/`verify` input, or what stands in the way of reading it.
struct Listed {
    path: PathBuf,
    found: anyhow::Result<()>,
}

/// Resolve `info`/`verify` inputs to a concrete `.fqxv` file list. A file path is
/// taken as-is; a directory is walked recursively for `*.fqxv` (sorted for a
/// deterministic order). Returns the file list and whether this is a *batch* — more
/// than one input path, or any directory — which selects the per-file
/// (filename-keyed) output. A single explicit file keeps the original
/// single-archive output, so scripts and the benchmark harness are unaffected.
///
/// What cannot be read is listed with the reason, so that it does not keep a batch from
/// the rest.
fn resolve_fqxv_inputs(inputs: &[PathBuf]) -> anyhow::Result<(Vec<Listed>, bool)> {
    let mut files = Vec::new();
    let mut batch = inputs.len() > 1;
    for input in inputs {
        match std::fs::metadata(input) {
            Ok(meta) if meta.is_dir() => {
                batch = true;
                let mut dir_files = Vec::new();
                collect_fqxv(input, &mut dir_files);
                // Sort within each directory subtree for a stable, reproducible order;
                // explicit file arguments keep the order the user gave them.
                dir_files.sort_by(|a, b| a.path.cmp(&b.path));
                files.extend(dir_files);
            }
            found => files.push(Listed {
                path: input.clone(),
                found: found
                    .map(drop)
                    .with_context(|| format!("reading {}", input.display())),
            }),
        }
    }
    if files.is_empty() {
        anyhow::bail!("no .fqxv files found in the given input(s)");
    }
    Ok((files, batch))
}

/// Recursively collect files with a `.fqxv` extension (case-insensitive) under
/// `dir` into `out`, and the directories that cannot be read.
fn collect_fqxv(dir: &Path, out: &mut Vec<Listed>) {
    let mut list = || -> io::Result<()> {
        for entry in std::fs::read_dir(dir)? {
            let path = entry?.path();
            if path.is_dir() {
                collect_fqxv(&path, out);
            } else if path
                .extension()
                .is_some_and(|e| e.eq_ignore_ascii_case("fqxv"))
            {
                out.push(Listed {
                    path,
                    found: Ok(()),
                });
            }
        }
        Ok(())
    };
    if let Err(e) = list() {
        out.push(Listed {
            path: dir.to_path_buf(),
            found: Err(e).with_context(|| format!("reading directory {}", dir.display())),
        });
    }
}

/// One archive's inspected metadata plus the optional `--stats` content decode,
/// gathered once by [`gather_info`] and shared across the TSV/JSON/human renderers.
struct FileInfo {
    path: PathBuf,
    file_size: u64,
    info: fqxv::Info,
    content: Option<fqxv::ContentStats>,
    /// What the archive records of its origin, or why that cannot be read.
    metadata: Result<fqxv::Metadata, String>,
    /// Whole-file CRC-32C as lowercase hex, or `None` for the footer-less layouts.
    crc_hex: Option<String>,
}

/// Inspect one archive's header/footer, and — with `stats` — decode it fully for
/// content statistics. Shared by every `info` output format.
fn gather_info(path: &Path, stats: bool, opts: &fqxv::DecodeOptions) -> anyhow::Result<FileInfo> {
    let file_size = std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    let info = fqxv::inspect(
        File::open(path).with_context(|| format!("opening input {}", path.display()))?,
    )
    .with_context(|| format!("reading {}", path.display()))?;
    // `--stats` requires a full decode (unlike the metadata above, which comes
    // from the header + footer index); do it once and share across formats.
    let content = if stats {
        let _spinner = progress::Spinner::live(format!("reading {}…", path.display()));
        Some(
            fqxv::content_stats(
                File::open(path).with_context(|| format!("opening input {}", path.display()))?,
                opts.clone(),
            )
            .with_context(|| format!("decoding {} for --stats", path.display()))?,
        )
    } else {
        None
    };
    let crc_hex = info.whole_file_crc.map(|c| format!("{c:08x}"));
    let file = File::open(path).with_context(|| format!("opening input {}", path.display()))?;
    let metadata = match fqxv::read_metadata(file, opts.clone()) {
        Ok(m) => Ok(m.unwrap_or_default()),
        Err(fqxv::Error::PasswordRequired) => Err("encrypted; needs the passphrase".to_string()),
        Err(e) => Err(e.to_string()),
    };
    Ok(FileInfo {
        path: path.to_path_buf(),
        file_size,
        info,
        content,
        metadata,
        crc_hex,
    })
}

/// Report on each input. In a batch, one that cannot be read is named on stderr and left
/// out, and the run fails once the others are done.
fn print_info(
    inputs: &[PathBuf],
    tsv: bool,
    json: bool,
    stats: bool,
    opts: &fqxv::DecodeOptions,
) -> anyhow::Result<()> {
    let (files, batch) = resolve_fqxv_inputs(inputs)?;
    let total = files.len();
    let mut failed = 0usize;
    let mut infos = files.into_iter().filter_map(|Listed { path, found }| {
        match found.and_then(|()| gather_info(&path, stats, opts)) {
            Err(e) if batch => {
                failed += 1;
                eprintln!("error: {e:#}");
                None
            }
            fi => Some(fi),
        }
    });
    let mut out = io::stdout().lock();

    if tsv {
        // Header printed once. A batch prepends a `file` column and one row per
        // archive; a single file keeps the stable columns the benchmark harness
        // parses by position (see the `Info` doc comment).
        let mut header = String::new();
        if batch {
            header.push_str("file\t");
        }
        header.push_str(&info_tsv_header(stats));
        writeln!(out, "{header}")?;
        for fi in &mut infos {
            let fi = fi?;
            if fi.info.incomplete {
                // The columns are fixed, so there is no other place to say it.
                warn!("{} is {INCOMPLETE}", fi.path.display());
            }
            if batch {
                writeln!(out, "{}\t{}", fi.path.display(), info_tsv_row(&fi))?;
            } else {
                writeln!(out, "{}", info_tsv_row(&fi))?;
            }
        }
    } else if json {
        // A batch emits a JSON array; a single file stays a bare object so
        // existing single-archive consumers keep parsing one object.
        let reports = (&mut infos)
            .map(|fi| fi.map(|fi| info_json_report(&fi)))
            .collect::<anyhow::Result<Vec<_>>>()?;
        let text = if batch {
            serde_json::to_string_pretty(&reports)?
        } else {
            serde_json::to_string_pretty(&reports[0])?
        };
        writeln!(out, "{text}")?;
    } else {
        for (i, fi) in (&mut infos).enumerate() {
            if i > 0 {
                writeln!(out)?;
            }
            print_info_human(&mut out, &fi?)?;
        }
    }
    drop(infos);
    if failed > 0 {
        anyhow::bail!("{failed} of {total} inputs could not be read");
    }
    Ok(())
}

/// The stable `info --tsv` header columns (no leading `file` column — a batch
/// prepends that). `--stats` appends its columns only when set.
fn info_tsv_header(stats: bool) -> String {
    let mut header = String::from(
        "file_size\treads\tblocks\tgroup_size\tseq_order\tquality_binning\treordered\tnames_bytes\tseq_bytes\tqual_bytes\tplatform\tformat_version\twhole_file_crc",
    );
    if stats {
        header.push_str("\tbases\tmin_len\tmax_len\tgc_fraction\tmean_quality");
    }
    // Appended after the optional --stats columns, not before, so an existing
    // --stats consumer's fixed column positions don't shift.
    header.push_str("\tencrypted\tencrypted_bytes");
    header
}

/// One archive's `info --tsv` data row (no leading `file` column). Keep field
/// order fixed and append new fields at the end so existing parsers don't break.
fn info_tsv_row(fi: &FileInfo) -> String {
    let info = &fi.info;
    let mut row = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        fi.file_size,
        info.reads,
        info.blocks,
        info.group_size,
        info.seq_order,
        info.quality_binning,
        info.reordered as u8,
        info.names_bytes,
        info.seq_bytes,
        info.qual_bytes,
        info.platform.token(),
        info.format_version,
        fi.crc_hex.as_deref().unwrap_or(""),
    );
    if let Some(cs) = &fi.content {
        row.push_str(&format!(
            "\t{}\t{}\t{}\t{}\t{}",
            cs.bases,
            cs.min_len,
            cs.max_len,
            cs.gc_fraction()
                .map(|x| format!("{x:.6}"))
                .unwrap_or_default(),
            cs.mean_quality()
                .map(|x| format!("{x:.4}"))
                .unwrap_or_default(),
        ));
    }
    row.push_str(&format!(
        "\t{}\t{}",
        info.encrypted as u8,
        if info.encrypted {
            info.encrypted_bytes.to_string()
        } else {
            String::new()
        },
    ));
    row
}

/// Build the [`InfoReport`] JSON shape for one archive.
fn info_json_report(fi: &FileInfo) -> InfoReport {
    let info = &fi.info;
    let content = &fi.content;
    let total = info.names_bytes + info.seq_bytes + info.qual_bytes;
    let pct = |x: u64| {
        if total > 0 {
            100.0 * x as f64 / total as f64
        } else {
            0.0
        }
    };
    let per_read = |x: u64| (info.reads > 0).then_some(x as f64 / info.reads as f64);
    let layout = match info.group_size {
        1 => "single-end".to_string(),
        2 => "paired".to_string(),
        g => format!("grouped x{g} (single-cell)"),
    };
    let quality = match info.quality_binning {
        0 => "lossless",
        1 => "lossy (Illumina 8-bin)",
        2 => "lossy (Illumina 4-bin, RTA4)",
        3 => "lossy (2-bin, custom)",
        4 => "lossy (Nanopore 4-bin)",
        5 => "lossy (PacBio HiFi 5-bin)",
        _ => "unknown",
    };
    let spots = (info.group_size > 1).then(|| info.reads / info.group_size.max(1) as u64);
    let bytes_per_read = (info.reads > 0).then_some(total as f64 / info.reads as f64);

    let stream = |bytes: u64| StreamJson {
        bytes,
        pct: pct(bytes),
        per_read: per_read(bytes),
    };
    InfoReport {
        file: fi.path.display().to_string(),
        file_size: fi.file_size,
        file_size_human: format_size(fi.file_size),
        platform: info.platform.token().to_string(),
        complete: !info.incomplete,
        reads: info.reads,
        spots,
        blocks: info.blocks,
        layout,
        group_size: info.group_size,
        sequence_order: info.seq_order,
        quality: quality.to_string(),
        quality_binning: info.quality_binning,
        reordered: info.reordered,
        read_order_preserved: info.keep_order,
        grouped: info.grouped,
        quality_table: info.static_quality.then_some(InfoQualityTable {
            bytes: info.quality_table_bytes,
            blocks: (!info.encrypted).then_some(info.static_quality_blocks),
        }),
        plus_normalized: info.plus_normalized,
        streams: (!info.encrypted).then(|| InfoStreams {
            names: stream(info.names_bytes),
            sequence: stream(info.seq_bytes),
            quality: stream(info.qual_bytes),
            total: stream(total),
        }),
        bytes_per_read: bytes_per_read.filter(|_| !info.encrypted),
        format_version: info.format_version,
        whole_file_crc: fi.crc_hex.clone(),
        encrypted: info.encrypted,
        encrypted_bytes: info.encrypted.then_some(info.encrypted_bytes),
        sources: match &fi.metadata {
            Ok(m) => origin::sources_json(info, m),
            Err(_) => Vec::new(),
        },
        metadata: fi
            .metadata
            .as_ref()
            .ok()
            .and_then(|m| m.user.as_deref())
            .and_then(|user| origin::user_json(user).ok()),
        metadata_error: fi.metadata.as_ref().err().cloned(),
        stats: content.as_ref().map(|cs| StatsJson {
            reads: cs.reads,
            bases: cs.bases,
            min_length: cs.min_len,
            max_length: cs.max_len,
            mean_length: cs.mean_len(),
            fixed_length: cs.fixed_length(),
            gc_fraction: cs.gc_fraction(),
            mean_quality: cs.mean_quality(),
            base_composition: BaseCompositionJson {
                a: cs.a,
                c: cs.c,
                g: cs.g,
                t: cs.t,
                n: cs.n,
                other: cs.other,
            },
            quality_histogram: cs
                .qual_hist
                .iter()
                .enumerate()
                .filter(|&(_, &count)| count > 0)
                .map(|(phred, &count)| QualBucketJson {
                    phred: phred as u8,
                    count,
                })
                .collect(),
        }),
    }
}

/// What `info` says of an archive whose end is missing.
const INCOMPLETE: &str = "cut short or damaged; counts and sizes are of what is left";

/// Print the human `info` report for one archive: a metadata table, a per-stream
/// size table, and — with `--stats` — content statistics and a quality histogram.
fn print_info_human(out: &mut impl Write, fi: &FileInfo) -> io::Result<()> {
    let info = &fi.info;
    let report = info_json_report(fi);

    // Human report: a metadata table, a per-stream size table, and — with
    // `--stats` — a content-statistics table plus a quality histogram.
    let read_order = if info.grouped {
        "preserved (overlapping reads grouped)"
    } else if info.keep_order {
        "preserved (permutation stored)"
    } else if info.regenerated_names {
        "discarded (reads renumbered, names regenerated)"
    } else {
        "clustered (not preserved)"
    };
    // First what the archive holds, then how it is coded, then where it came from.
    let mut meta = TableBuilder::default();
    let mut meta_row = |k: &str, v: String| meta.push_record([k.to_string(), v]);
    meta_row("property", "value".to_string());
    if info.incomplete {
        meta_row("INCOMPLETE", INCOMPLETE.to_string());
    }
    meta_row(
        "layout",
        format!("{} (group size {})", report.layout, info.group_size),
    );
    meta_row("reads", group_digits(info.reads));
    if let Some(spots) = report.spots {
        meta_row("spots", group_digits(spots));
    }
    meta_row("platform", info.platform.label().to_string());
    meta_row("quality", report.quality);
    meta_row("reordered", bool_word(info.reordered, "yes", "no"));
    if info.reordered || info.grouped {
        meta_row("read order", read_order.to_string());
    }
    meta_row(
        "file size",
        format!(
            "{} ({} bytes)",
            report.file_size_human,
            group_digits(fi.file_size)
        ),
    );
    meta_row(
        "encrypted",
        if info.encrypted {
            format!("yes ({} ciphertext)", format_size(info.encrypted_bytes))
        } else {
            "no".to_string()
        },
    );
    // Blocks, annotated with the average reads per block when both are known.
    let blocks = if info.blocks > 0 && info.reads > 0 {
        format!(
            "{} (avg {} reads)",
            group_digits(info.blocks),
            group_digits(info.reads / info.blocks)
        )
    } else {
        group_digits(info.blocks)
    };
    meta_row("blocks", blocks);
    meta_row("sequence order", info.seq_order.to_string());
    if info.shared_reference {
        let size = format_size(info.reference_bytes);
        let of = bool_word(info.encrypted, "encrypted data", "sequence");
        meta_row("shared reference", format!("{size}, part of the {of}"));
    }
    if info.static_quality {
        let size = format_size(info.quality_table_bytes);
        let used = if info.encrypted {
            "part of the encrypted data".to_string()
        } else {
            format!(
                "part of the quality; {} of {} blocks coded from it",
                group_digits(info.static_quality_blocks),
                group_digits(info.blocks)
            )
        };
        meta_row("quality table", format!("{size} in two copies, {used}"));
    }
    meta_row(
        "plus line",
        bool_word(info.plus_normalized, "normalized", "verbatim"),
    );
    meta_row(
        "format",
        format!(
            "v{}.{}",
            info.format_version >> 8,
            info.format_version & 0xff
        ),
    );
    meta_row(
        "whole-file crc",
        report.whole_file_crc.unwrap_or_else(|| "—".to_string()),
    );
    match &fi.metadata {
        Ok(m) => {
            for [k, v] in origin::source_rows(info, m) {
                meta_row(&k, v);
            }
        }
        Err(e) => meta_row("source metadata", e.clone()),
    }
    let mut meta = meta.build();
    meta.with(Style::rounded());

    writeln!(out, "{}", report.file)?;
    writeln!(out, "{meta}")?;
    // Per-stream sizes can't be known without decrypting every block, so an
    // encrypted archive skips this table rather than showing a fabricated split
    // (the meta table above already reports the real ciphertext total).
    if let Some(sizes) = report.streams {
        let mut streams = TableBuilder::default();
        streams.push_record([
            "stream".to_string(),
            "bytes".to_string(),
            "share".to_string(),
            "bytes/read".to_string(),
        ]);
        for (label, s) in [
            ("names", sizes.names),
            ("sequence", sizes.sequence),
            ("quality", sizes.quality),
            ("total", sizes.total),
        ] {
            streams.push_record([
                label.to_string(),
                group_digits(s.bytes),
                format!("{:.1}%", s.pct),
                s.per_read
                    .map_or_else(|| "—".to_string(), |x| format!("{x:.3}")),
            ]);
        }
        let mut streams = streams.build();
        streams
            .with(Style::rounded())
            .with(Modify::new(Columns::new(1..)).with(Alignment::right()));
        writeln!(out, "{streams}")?;
        if let Some(bpr) = report.bytes_per_read {
            writeln!(out, "{bpr:.2} bytes/read")?;
        }
    }
    if let Ok(Some(user)) = fi.metadata.as_ref().map(|m| m.user.as_deref()) {
        writeln!(out, "metadata\n{}", origin::user_text(user))?;
    }
    if let Some(cs) = &fi.content {
        write!(out, "{}", render_content_stats(cs))?;
    }
    Ok(())
}

/// Render the `--stats` content-statistics table and quality histogram as a
/// printable block (trailing newline included). Kept separate from
/// [`print_info`] so the metadata report stays readable.
fn render_content_stats(cs: &fqxv::ContentStats) -> String {
    use std::fmt::Write as _;

    let frac_of_bases = |x: u64| {
        if cs.bases > 0 {
            100.0 * x as f64 / cs.bases as f64
        } else {
            0.0
        }
    };
    let mut t = TableBuilder::default();
    t.push_record(["content".to_string(), "value".to_string()]);
    let mut row = |k: &str, v: String| t.push_record([k.to_string(), v]);
    row("reads", group_digits(cs.reads));
    row("bases", group_digits(cs.bases));
    let length = if cs.reads == 0 {
        "—".to_string()
    } else if cs.fixed_length() {
        format!("{} (fixed)", cs.min_len)
    } else {
        format!(
            "{}–{} (mean {:.1})",
            cs.min_len,
            cs.max_len,
            cs.mean_len().unwrap_or(0.0)
        )
    };
    row("read length", length);
    row(
        "GC content",
        cs.gc_fraction()
            .map_or_else(|| "—".to_string(), |g| format!("{:.1}%", 100.0 * g)),
    );
    row(
        "A / C / G / T",
        format!(
            "{:.1}% / {:.1}% / {:.1}% / {:.1}%",
            frac_of_bases(cs.a),
            frac_of_bases(cs.c),
            frac_of_bases(cs.g),
            frac_of_bases(cs.t),
        ),
    );
    row(
        "N bases",
        format!("{} ({:.2}%)", group_digits(cs.n), frac_of_bases(cs.n)),
    );
    if cs.other > 0 {
        row(
            "other bases",
            format!(
                "{} ({:.2}%)",
                group_digits(cs.other),
                frac_of_bases(cs.other)
            ),
        );
    }
    row(
        "mean quality",
        cs.mean_quality()
            .map_or_else(|| "—".to_string(), |q| format!("Q{q:.1}")),
    );
    let mut table = t.build();
    table.with(Style::rounded());

    let mut out = format!("{table}\n");
    // Quality distribution, bucketed into width-5 Phred ranges; only occupied
    // ranges are shown, each with a bar scaled to the busiest range.
    let mut buckets: Vec<(usize, u64)> = Vec::new();
    let mut lo = 0;
    while lo < fqxv::QUAL_MAX {
        let hi = (lo + 5).min(fqxv::QUAL_MAX);
        let count: u64 = cs.qual_hist[lo..hi].iter().sum();
        if count > 0 {
            buckets.push((lo, count));
        }
        lo = hi;
    }
    // Buckets are only pushed when non-empty, so `max` is > 0 whenever the loop
    // runs — no division guard needed.
    let max = buckets.iter().map(|&(_, c)| c).max().unwrap_or(0);
    if !buckets.is_empty() {
        out.push_str("quality distribution\n");
        for (lo, count) in buckets {
            let bar = (24 * count / max) as usize;
            let _ = writeln!(
                out,
                "  Q{:>2}–{:<2} {:<24} {:>5.1}%",
                lo,
                lo + 4,
                "█".repeat(bar),
                frac_of_bases(count),
            );
        }
    }
    out
}

/// One check row in the machine-readable [`VerifyJson`].
#[derive(Debug, Serialize)]
struct VerifyCheckJson {
    name: String,
    ok: bool,
    /// The check passed without comparing anything; `detail` says why.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    skipped: bool,
    detail: String,
}

/// JSON shape emitted by `fqxv verify --json`.
#[derive(Debug, Serialize)]
struct VerifyJson {
    file: String,
    passed: bool,
    /// `ok`, `corrupt`, or `not_checked`: nothing is known to be wrong with the archive,
    /// but it could not be read, or a check needed another passphrase.
    verdict: &'static str,
    checks: Vec<VerifyCheckJson>,
    /// Indices of blocks whose CRC failed (omitted when intact).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    failed_blocks: Vec<u64>,
}

/// Verify one or more archives and render each as a table (default), TSV, or
/// JSON. A single file keeps the original single-archive output; a batch (several
/// files or a directory) prepends a `file` column (TSV) or emits a JSON array,
/// and stays resilient — an unreadable archive becomes a failing entry instead of
/// aborting the run. Exits the process non-zero unless *every* archive passed so
/// scripts can branch on `$?` regardless of the chosen format.
fn print_verify(
    inputs: &[PathBuf],
    quick: bool,
    source: bool,
    tsv: bool,
    json: bool,
    threads: usize,
    password: Option<Vec<u8>>,
) -> anyhow::Result<()> {
    let (files, batch) = resolve_fqxv_inputs(inputs)?;

    // Verify each archive. In single-file mode a bad archive is a hard error (as
    // before); in a batch it becomes a failing entry so one corrupt file doesn't
    // abort the rest. The same passphrase (if any) applies to every archive in
    // the batch — it enables the extra footer-tag check only on the ones that
    // are actually encrypted; a plain archive ignores it.
    let mut results: Vec<Verified> = Vec::with_capacity(files.len());
    for Listed { path, found } in files {
        let _spinner = progress::Spinner::live(format!("verifying {}…", path.display()));
        let opts = fqxv::DecodeOptions {
            threads,
            password: password.clone(),
            ..Default::default()
        };
        let shown = path.display();
        let r = found
            .and_then(|()| File::open(&path).with_context(|| format!("opening input {shown}")))
            .map_err(|e| (fqxv::Verdict::NotChecked, format!("{e:#}")))
            .and_then(|mut f| {
                let mut report = fqxv::verify_report(&f, quick, opts.clone())
                    .map_err(|e| unreadable(&path, source, &e))?;
                // Damage has been reported by now, and would only be so again.
                if source && report.passed() {
                    let found = origin::check_sources(&mut f, opts);
                    report.checks.push(fqxv::VerifyCheck {
                        name: "source fastq".to_string(),
                        ok: found.is_ok(),
                        locked: found.as_ref().is_err_and(|e| {
                            matches!(e.downcast_ref(), Some(fqxv::Error::PasswordRequired))
                        }),
                        detail: found.unwrap_or_else(|e| format!("{e:#}")),
                    });
                }
                Ok(report)
            });
        if !batch {
            // Single file: surface the error with context, exactly as before.
            results.push((path, Ok(r.map_err(|(_, why)| anyhow::Error::msg(why))?)));
        } else {
            results.push((path, r));
        }
    }

    // A reader that is gone does not change the result.
    let written = write_verify(&mut io::stdout().lock(), &results, batch, tsv, json);
    if let Err(e) = &written
        && !is_broken_pipe(e)
    {
        return written;
    }
    if !results
        .iter()
        .all(|(_, r)| verdict_of(r) == fqxv::Verdict::Intact)
    {
        std::process::exit(1);
    }
    written
}

/// Why `path` gave no report. A file that does not claim to be an archive, such as a
/// FASTQ named by mistake, is not called corrupt.
fn unreadable(path: &Path, source: bool, error: &fqxv::Error) -> (fqxv::Verdict, String) {
    let shown = path.display();
    // A file too short to hold a header fails before its first bytes are looked at.
    if path.extension().is_some_and(|e| e == "fqxv") || errors::has_magic(path) {
        let why = format!("{shown} is not a readable fqxv archive: {error}");
        return (fqxv::Verdict::Corrupt, why);
    }
    let hint = if source {
        "; --source takes no file names, and compares with the hashes kept in the archive"
    } else {
        ""
    };
    let why = format!("{shown} is not an fqxv archive{hint}");
    (fqxv::Verdict::NotChecked, why)
}

/// Whether a check passed only for want of anything to do: its detail says why.
fn is_skipped(check: &fqxv::VerifyCheck) -> bool {
    check.ok && check.detail.starts_with("skipped")
}

/// How a check's result reads in the table and in TSV.
fn result_word(check: &fqxv::VerifyCheck) -> &'static str {
    match (check.ok, check.locked) {
        _ if is_skipped(check) => "skipped",
        (true, _) => "ok",
        (false, true) => "not checked",
        (false, false) => "FAIL",
    }
}

/// An archive and its report, or why there is none.
type Verified = (PathBuf, Result<fqxv::VerifyReport, (fqxv::Verdict, String)>);

fn verdict_of(r: &Result<fqxv::VerifyReport, (fqxv::Verdict, String)>) -> fqxv::Verdict {
    match r {
        Ok(rep) => rep.verdict(),
        Err((verdict, _)) => *verdict,
    }
}

/// How the human report puts a verdict.
fn verdict_word(verdict: fqxv::Verdict) -> &'static str {
    match verdict {
        fqxv::Verdict::Intact => "OK",
        fqxv::Verdict::NotChecked => "NOT CHECKED",
        fqxv::Verdict::Corrupt => "CORRUPT",
    }
}

/// Write the results of [`print_verify`] in the chosen format.
fn write_verify(
    out: &mut impl Write,
    results: &[Verified],
    batch: bool,
    tsv: bool,
    json: bool,
) -> anyhow::Result<()> {
    if json {
        let entries: Vec<VerifyJson> = results.iter().map(|(p, r)| verify_json_of(p, r)).collect();
        if batch {
            writeln!(out, "{}", serde_json::to_string_pretty(&entries)?)?;
        } else {
            writeln!(out, "{}", serde_json::to_string_pretty(&entries[0])?)?;
        }
    } else if tsv {
        let mut header = String::new();
        if batch {
            header.push_str("file\t");
        }
        header.push_str("check\tresult\tdetail");
        writeln!(out, "{header}")?;
        for (p, r) in results {
            let prefix = if batch {
                format!("{}\t", p.display())
            } else {
                String::new()
            };
            match r {
                Ok(rep) => {
                    for c in &rep.checks {
                        writeln!(
                            out,
                            "{prefix}{}\t{}\t{}",
                            c.name,
                            match result_word(c) {
                                "FAIL" | "not checked" => "fail",
                                word => word,
                            },
                            c.detail
                        )?;
                    }
                }
                Err((_, e)) => writeln!(out, "{prefix}readable\tfail\t{e}")?,
            }
        }
    } else {
        for (i, (p, r)) in results.iter().enumerate() {
            if i > 0 {
                writeln!(out)?;
            }
            match r {
                Ok(rep) => print_verify_human_one(out, p, rep)?,
                Err((verdict, e)) => {
                    writeln!(out, "{}: {} ({e})", p.display(), verdict_word(*verdict))?;
                }
            }
        }
    }
    Ok(())
}

/// Build the [`VerifyJson`] for one archive, mapping an unreadable archive to a
/// single failing `readable` check.
fn verify_json_of(
    path: &Path,
    r: &Result<fqxv::VerifyReport, (fqxv::Verdict, String)>,
) -> VerifyJson {
    let verdict = match verdict_of(r) {
        fqxv::Verdict::Intact => "ok",
        fqxv::Verdict::NotChecked => "not_checked",
        fqxv::Verdict::Corrupt => "corrupt",
    };
    match r {
        Ok(rep) => VerifyJson {
            file: path.display().to_string(),
            passed: rep.passed(),
            verdict,
            checks: rep
                .checks
                .iter()
                .map(|c| VerifyCheckJson {
                    name: c.name.clone(),
                    ok: c.ok,
                    skipped: is_skipped(c),
                    detail: c.detail.clone(),
                })
                .collect(),
            failed_blocks: rep.failed_blocks.clone(),
        },
        Err((_, e)) => VerifyJson {
            file: path.display().to_string(),
            passed: false,
            verdict,
            checks: vec![VerifyCheckJson {
                name: "readable".to_string(),
                ok: false,
                skipped: false,
                detail: e.clone(),
            }],
            failed_blocks: Vec::new(),
        },
    }
}

/// Print the human `verify` report for one archive: the per-check table and a
/// final `path: OK/NOT CHECKED/CORRUPT` line.
fn print_verify_human_one(
    out: &mut impl Write,
    path: &Path,
    report: &fqxv::VerifyReport,
) -> io::Result<()> {
    let mut table = TableBuilder::default();
    table.push_record([
        "check".to_string(),
        "result".to_string(),
        "detail".to_string(),
    ]);
    for c in &report.checks {
        table.push_record([c.name.clone(), result_word(c).to_string(), c.detail.clone()]);
    }
    let mut table = table.build();
    table.with(Style::rounded());
    writeln!(out, "{}", path.display())?;
    writeln!(out, "{table}")?;
    writeln!(
        out,
        "{}: {}",
        path.display(),
        verdict_word(report.verdict())
    )
}

/// Pick one of two words by a flag and own it (small helper so the metadata
/// table rows are all `String`).
fn bool_word(flag: bool, yes: &str, no: &str) -> String {
    if flag { yes } else { no }.to_string()
}

/// Format an integer with `,` thousands separators (e.g. `1234567` -> `1,234,567`)
/// so large byte and read counts stay legible in the human report.
fn group_digits(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::with_capacity(digits.len() + digits.len() / 3);
    let first = digits.len() % 3;
    for (i, ch) in digits.chars().enumerate() {
        if i != 0 && i >= first && (i - first).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// True if `hdr` begins with a BGZF block header: gzip magic (`1f 8b`), deflate
/// method, the `FEXTRA` flag, and the mandatory `BC` extra subfield (`SI1='B'`,
/// `SI2='C'`) that BGZF places first in the header. BGZF is the block-gzip
/// variant emitted by `bgzip`/`samtools`; unlike plain gzip its blocks are
/// independently inflatable, so decode can be parallelized. Matches htslib's
/// fixed-offset check (a spec-conformant BGZF header is at least 18 bytes).
fn is_bgzf(hdr: &[u8]) -> bool {
    hdr.len() >= 18
        && hdr[0] == 0x1f
        && hdr[1] == 0x8b
        && hdr[2] == 0x08 // CM = deflate
        && (hdr[3] & 0x04) != 0 // FLG.FEXTRA
        && hdr[12] == b'B'
        && hdr[13] == b'C'
}

/// The first reads of `reader`, as FASTQ: enough to tell the platform from.
fn first_reads(reader: &mut dyn Read) -> io::Result<Vec<u8>> {
    /// The reads the library looks at, times the lines of each.
    const LINES: usize = 4 * 16;
    let (mut buf, mut lines) = (Vec::new(), 0);
    let mut chunk = vec![0; 64 << 10];
    while lines < LINES {
        let n = match reader.read(&mut chunk) {
            Ok(0) => break,
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        lines += chunk[..n].iter().filter(|&&b| b == b'\n').count();
        buf.extend_from_slice(&chunk[..n]);
    }
    Ok(buf)
}

/// The coarsest quality table that suits reads like `first`, for `--max-lossy`.
///
/// Long reads of unknown origin get the HiFi table: it equals the Nanopore one below
/// Q93, and the Illumina tables would flatten HiFi quality.
fn coarsest_binning(
    first: &[u8],
    platform: Option<fqxv::Platform>,
) -> anyhow::Result<fqxv::QualityBinning> {
    /// Mean read length above which the library treats reads as long.
    const LONG: u64 = 500;
    let params = fqxv::Params {
        platform,
        ..Default::default()
    };
    let e = fqxv::estimate(first, params, 16)?;
    Ok(match e.platform {
        fqxv::Platform::Nanopore => fqxv::QualityBinning::BinOnt,
        fqxv::Platform::PacBio => fqxv::QualityBinning::BinHifi,
        fqxv::Platform::Unknown if e.sample_bases > LONG * e.sample_reads => {
            fqxv::QualityBinning::BinHifi
        }
        _ => fqxv::QualityBinning::Bin2,
    })
}

/// A quality table's name on the command line, and how many levels it keeps.
fn binning_levels(binning: fqxv::QualityBinning) -> (&'static str, usize) {
    match binning {
        fqxv::QualityBinning::Lossless => ("lossless", 256),
        fqxv::QualityBinning::Bin8 => ("bin8", 8),
        fqxv::QualityBinning::Bin4 => ("bin4", 4),
        fqxv::QualityBinning::Bin2 => ("bin2", 2),
        fqxv::QualityBinning::BinOnt => ("ont", 4),
        fqxv::QualityBinning::BinHifi => ("hifi", 5),
    }
}

/// Warn if `input` has Windows line endings. Gives back a reader of the same bytes.
fn warn_crlf(mut input: Box<dyn Read + Send>, path: &Path) -> anyhow::Result<Box<dyn Read + Send>> {
    let (head, crlf) = sources::first_line(&mut input)
        .with_context(|| format!("reading input {}", path.display()))?;
    if crlf {
        let shown = if is_stdin(path) {
            "the input".to_string()
        } else {
            path.display().to_string()
        };
        warn!(
            "{shown} has Windows line endings, which an archive does not keep: \
             decompressing gives the same reads with Unix line endings"
        );
    }
    Ok(Box::new(io::Cursor::new(head).chain(input)))
}

/// Open a FASTQ input, transparently decoding gzip (detected by magic bytes).
/// A path of `-` reads from stdin, so a downloader can pipe straight in.
///
/// BGZF (block-gzip) input is inflated in parallel: its blocks are independent,
/// so [`noodles_bgzf::io::MultithreadedReader`] decodes them across rayon's
/// global thread pool, sized to `--threads` by [`configure_global_pool`]. Plain
/// gzip is a single DEFLATE stream and stays serial. The decoded byte stream —
/// and therefore the archive — is identical regardless of how the input was
/// compressed or how many decode workers run.
/// Warn when the requested lossy quality binning can't actually shrink the
/// input, so it would only add distortion. Binning to N levels is pointless when
/// the quality stream already has no more than N distinct levels — it can't
/// reduce cardinality, and if its representatives don't line up with the native
/// ones it re-quantizes nearly every base off-grid for no size gain (the classic
/// case: `--quality-bin bin4` on already-4-level NovaSeq quality). Peeks the
/// first input's quality; silent on stdin (can't rewind) or when inconclusive.
fn warn_redundant_binning(inputs: &[PathBuf], binning: fqxv::QualityBinning) {
    if binning == fqxv::QualityBinning::Lossless {
        return;
    }
    let (name, target_levels) = binning_levels(binning);
    let Some(path) = inputs.first() else { return };
    if path.as_os_str() == "-" {
        return; // stdin: peeking would consume the stream the compressor needs.
    }
    let Ok(mut rdr) = open_input(path) else {
        return;
    };
    let mut buf = vec![0u8; 1 << 20];
    let mut filled = 0;
    while filled < buf.len() {
        match rdr.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(_) => return,
        }
    }
    buf.truncate(filled);
    // Quality is line 4 of each 4-line FASTQ record; a trailing partial line is
    // ignored. (fqxv targets single-line-per-field FASTQ.)
    let mut seen = [false; 256];
    let (mut distinct, mut sampled, mut changed) = (0usize, 0u64, 0u64);
    for (i, line) in buf.split(|&b| b == b'\n').enumerate() {
        if i % 4 != 3 || line.is_empty() {
            continue;
        }
        for &q in line {
            if !std::mem::replace(&mut seen[q as usize], true) {
                distinct += 1;
            }
            sampled += 1;
            changed += u64::from(binning.apply(q) != q);
        }
    }
    if sampled == 0 || distinct > target_levels {
        return;
    }
    let pct = 100.0 * changed as f64 / sampled as f64;
    let levels = if distinct == 1 { "level" } else { "levels" };
    let hint = if target_levels > 2 {
        " Use lossless, or a coarser bin (e.g. bin2) if you want a real size reduction."
    } else {
        " Use lossless instead."
    };
    warn!(
        "input quality already has only {distinct} distinct {levels}; --quality-bin {name} \
         targets {target_levels} and re-quantizes {pct:.0}% of sampled bases — this adds \
         distortion for little or no size gain.{hint}"
    );
}

/// Warn about options that do nothing in this run. `asked` is the order that was asked
/// for; `reorders` is whether reads are reordered, which wide spots are by default, and
/// `clusters` whether that is by clustering them all.
///
/// A warning and not an error: none of these leaves the archive short of what was asked,
/// and scripts pass them.
fn warn_ineffective(
    asked: ReadOrder,
    reorders: bool,
    clusters: bool,
    keep_order: bool,
    no_rescue: bool,
    block_reads: Option<usize>,
) {
    if keep_order {
        match asked {
            ReadOrder::Preserve => {
                warn!("--keep-order has no effect: read order is kept unless --order any is given");
            }
            ReadOrder::Any => {}
            ReadOrder::Shuffle => {
                warn!("--keep-order overrides --order shuffle: read order and names are kept");
            }
        }
    }
    if no_rescue && !reorders {
        warn!("--no-rescue has no effect: reads are not reordered without --order any");
    }
    if clusters && block_reads.is_some_and(|n| n > 0) {
        warn!(
            "--block-reads does not apply to reads that are reordered (--no-rescue, or more \
             than four reads per spot); it is used only if this input turns out \
             smaller without reordering"
        );
    }
}

/// Say what `--order shuffle` gives up. `kept` is whether that is nothing, because the
/// input is known to hold several reads per spot and they are clustered.
fn warn_shuffle(kept: bool) {
    if kept {
        warn!(
            "--order shuffle acts as --order any on several reads per spot with --no-rescue, \
             and on more than four: read order and names are kept"
        );
    } else {
        warn!(
            "--order shuffle discards the original read order and all original read names, \
             and numbers the reads instead; neither can be recovered (the reads of a pair \
             or spot stay together)"
        );
    }
}

/// Check an archive's structure, then decode it and compare it with the inputs it was
/// made of. Gives the number of reads.
fn verify_against(
    mut archive: File,
    inputs: &[PathBuf],
    opts: fqxv::DecodeOptions,
) -> anyhow::Result<u64> {
    fqxv::verify(&mut archive, opts.clone()).context("verifying the archive")?;
    archive.rewind()?;
    let readers = inputs
        .iter()
        .map(|p| open_input(p))
        .collect::<anyhow::Result<_>>()?;
    let mut compare = sources::Compare::new(readers);
    fqxv::decompress(archive, &mut compare, opts)
        .context("comparing the archive with the input")?;
    compare
        .finish()
        .context("comparing the archive with the input")
}

/// Uncompressed FASTQ below which holding the input in memory is not worth a warning.
const HELD_WARN_BYTES: u64 = 1 << 30;

/// Warn that reordering holds the whole input in memory.
///
/// The least it takes is known: the library holds the text and the records parsed from
/// it, or those of each file and of all of them interleaved, at the same time. Clustering
/// adds to that by an amount that depends on the reads.
fn warn_held_in_memory(inputs: &[PathBuf]) {
    // Bytes of plain FASTQ, or `None` if any input is a pipe or gzipped.
    let mut plain = Some(0u64);
    let mut large = false;
    for path in inputs {
        let meta = std::fs::metadata(path).ok().filter(|m| m.is_file());
        let Some(meta) = meta.filter(|_| !is_stdin(path)) else {
            (plain, large) = (None, true);
            continue;
        };
        let mut magic = [0u8; 2];
        let gzipped = File::open(path)
            .and_then(|mut f| f.read_exact(&mut magic))
            .is_ok_and(|()| magic == [0x1f, 0x8b]);
        if gzipped {
            plain = None;
            // FASTQ is rarely gzipped to less than a quarter.
            large |= meta.len() >= HELD_WARN_BYTES / 4;
        } else {
            plain = plain.map(|n| n + meta.len());
            large |= meta.len() >= HELD_WARN_BYTES;
        }
    }
    if !large && plain.is_none_or(|n| n < HELD_WARN_BYTES) {
        return;
    }
    let least = match plain {
        Some(n) => format!("at least {}", format_size(n.saturating_mul(2))),
        None => "at least twice the size of the uncompressed FASTQ".to_string(),
    };
    warn!("reordering reads holds the whole input in memory: {least}, and often much more");
}

/// Refuse a directory or an fqxv archive among the inputs of `compress`. Only
/// regular files are read, since a pipe can be read once; what cannot be read is
/// left for the compression itself to report.
fn refuse_unfit_inputs(inputs: &[PathBuf]) -> anyhow::Result<()> {
    for path in inputs {
        if is_stdin(path) {
            continue;
        }
        if path.is_dir() {
            anyhow::bail!(
                "{} is a directory, not a regular file; name the FASTQ files in it to compress",
                path.display()
            );
        }
        if !path.metadata().is_ok_and(|m| m.is_file()) {
            continue;
        }
        let mut start = [0u8; 4];
        let read = File::open(path).and_then(|mut f| f.read_exact(&mut start));
        if read.is_ok() && &start == b"FQXV" {
            errors::refuse_other_formats(path, &start)?;
        }
    }
    Ok(())
}

/// Refuse input files whose first reads do not share a name: they are not mates,
/// and would be interleaved as if they were. A glob that takes in two samples does
/// this. Only regular files are looked at, since a pipe can be read once; the
/// library warns about what gets past this.
fn refuse_unrelated_inputs(inputs: &[PathBuf]) -> anyhow::Result<()> {
    let mut first: Option<(&Path, Vec<u8>)> = None;
    for path in inputs {
        if is_stdin(path) || !path.metadata().is_ok_and(|m| m.is_file()) {
            continue;
        }
        let mut line = Vec::new();
        let read = open_input(path).and_then(|r| {
            io::BufReader::new(r.take(1 << 16))
                .read_until(b'\n', &mut line)
                .map_err(anyhow::Error::from)
        });
        let def = line.trim_ascii_end().strip_prefix(b"@");
        let (Ok(_), Some(def)) = (read, def) else {
            continue;
        };
        let name = fqxv::spot_name(def).to_vec();
        match &first {
            None => first = Some((path, name)),
            Some((other, expected)) if *expected != name => anyhow::bail!(
                "{} and {} are not mates: their first reads are named \"{}\" and \"{}\". \
                 Files given together are compressed as mates of one run, so give one sample \
                 at a time, or pass --allow-mismatched-names if these are mates",
                other.display(),
                path.display(),
                expected.escape_ascii(),
                name.escape_ascii(),
            ),
            Some(_) => {}
        }
    }
    Ok(())
}

fn open_input(path: &Path) -> anyhow::Result<Box<dyn Read + Send>> {
    decode_input(raw_input(path)?, path, None)
}

/// Whether the decompress input is stdin (`-`). A stream can only be read once and
/// can't seek, so the caller streams it straight through the decoder. Remote inputs
/// are handled by piping a transfer tool into stdin — e.g.
/// `aws s3 cp s3://bucket/reads.fqxv - | fqxv decompress - -Z | bwa mem ref.fa -` —
/// which keeps all the auth/retry/resume in the tool built for it and adds no HTTP
/// dependency here.
fn is_stdin(input: &Path) -> bool {
    input.as_os_str() == "-"
}

/// Most inflate workers for one BGZF input.
const BGZF_WORKERS: usize = 4;

/// Bytes [`ReadAhead`] hands over at a time, and how many such chunks it may be
/// ahead by.
const AHEAD_CHUNK: usize = 1 << 20;
const AHEAD_CHUNKS: usize = 8;

/// Runs a reader on its own thread, a few chunks ahead of whoever takes from it.
///
/// Inflating a plain gzip stream cannot be split, but it need not share a thread
/// with the parser, and the two files of a pair need not share one with each other.
struct ReadAhead {
    /// Chunks in order; an empty one marks the end of the input.
    chunks: Receiver<io::Result<Vec<u8>>>,
    chunk: Vec<u8>,
    at: usize,
    done: bool,
}

impl ReadAhead {
    fn new(mut inner: impl Read + Send + 'static) -> io::Result<Self> {
        let (tx, chunks) = sync_channel(AHEAD_CHUNKS);
        std::thread::Builder::new()
            .name("inflate".into())
            .spawn(move || {
                loop {
                    let mut chunk = vec![0u8; AHEAD_CHUNK];
                    let read = read_up_to(&mut inner, &mut chunk);
                    let chunk = read.map(|n| {
                        chunk.truncate(n);
                        chunk
                    });
                    let last = !matches!(&chunk, Ok(c) if !c.is_empty());
                    // A send fails when the reading side has gone.
                    if tx.send(chunk).is_err() || last {
                        return;
                    }
                }
            })?;
        Ok(ReadAhead {
            chunks,
            chunk: Vec::new(),
            at: 0,
            done: false,
        })
    }
}

impl Read for ReadAhead {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.at == self.chunk.len() {
            if self.done {
                return Ok(0);
            }
            // A thread that stopped without marking the end must not pass for one
            // that reached it: that would cut the input short in silence.
            let lost = || io::Error::other("the input thread stopped early");
            self.chunk = self.chunks.recv().map_err(|_| lost())??;
            self.at = 0;
            self.done = self.chunk.is_empty();
        }
        let n = out.len().min(self.chunk.len() - self.at);
        out[..n].copy_from_slice(&self.chunk[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

/// The raw (still-compressed) input source: stdin for `-`, else the file.
fn raw_input(path: &Path) -> anyhow::Result<Box<dyn Read + Send>> {
    if path.as_os_str() == "-" {
        Ok(Box::new(io::stdin()))
    } else {
        Ok(Box::new(File::open(path).with_context(|| {
            format!("opening input {}", path.display())
        })?))
    }
}

/// Wrap a raw source in the right decoder, sniffing gzip/BGZF from the leading
/// magic bytes (identical decoded stream either way — see the module note above).
/// Errors name `path`. `recorder` takes note of that file and of the FASTQ in it.
fn decode_input(
    mut src: Box<dyn Read + Send>,
    path: &Path,
    recorder: Option<&origin::Recorder>,
) -> anyhow::Result<Box<dyn Read + Send>> {
    // Peek enough to classify: 2 bytes for gzip magic, 18 for a full BGZF header.
    let mut magic = [0u8; 18];
    let n = read_up_to(&mut src, &mut magic)
        .with_context(|| format!("reading {}", errors::name_of(path)))?;
    let head = io::Cursor::new(magic[..n].to_vec());
    let mut chained: Box<dyn Read + Send> = Box::new(head.chain(src));
    let gzipped = n >= 2 && magic[..2] == [0x1f, 0x8b];
    errors::refuse_other_formats(path, &magic[..n])?;
    if let Some(recorder) = recorder {
        chained = recorder.file(path, chained, gzipped)?;
    }
    let text: Box<dyn Read + Send> = if is_bgzf(&magic[..n]) {
        // A few workers keep ahead of the one thread that parses.
        let workers = rayon::current_num_threads().clamp(1, BGZF_WORKERS);
        let workers = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);
        Box::new(noodles_bgzf::io::MultithreadedReader::with_worker_count(
            workers, chained,
        ))
    } else if gzipped {
        Box::new(ReadAhead::new(MultiGzDecoder::new(chained))?)
    } else {
        chained
    };
    let text = Box::new(errors::NamedReader {
        inner: text,
        name: errors::name_of(path),
        gzipped,
    });
    match recorder.filter(|_| gzipped) {
        Some(recorder) => Ok(recorder.text(text)?),
        None => Ok(text),
    }
}

/// Like [`open_input`], but tallies bytes pulled from the *raw* (pre-decode)
/// source into `count`. The compress progress bar drives a live readout from
/// this counter; passing the counter in (rather than getting it back) lets the
/// caller start the indicator *before* the reader's gzip-sniffing first read,
/// which blocks on a not-yet-ready stdin. For a gzip input the count is on-disk
/// (compressed) bytes, matching the file length the bar measures against.
fn open_input_with_counter(
    path: &Path,
    count: Arc<AtomicU64>,
) -> anyhow::Result<Box<dyn Read + Send>> {
    open_input_recorded(path, count, None)
}

/// [`open_input_with_counter`] for an input to be archived, which `recorder` takes note
/// of.
fn open_input_recorded(
    path: &Path,
    count: Arc<AtomicU64>,
    recorder: Option<&origin::Recorder>,
) -> anyhow::Result<Box<dyn Read + Send>> {
    let counted: Box<dyn Read + Send> = Box::new(CountingReader {
        inner: raw_input(path)?,
        count,
    });
    decode_input(counted, path, recorder)
}

/// [`open_input_with_counter`] with a fresh counter returned alongside. `--estimate`
/// uses this to learn how much on-disk input a sample consumed, so it can project
/// the whole-file archive size.
fn open_input_counted(path: &Path) -> anyhow::Result<(Box<dyn Read + Send>, Arc<AtomicU64>)> {
    let count = Arc::new(AtomicU64::new(0));
    let reader = open_input_with_counter(path, Arc::clone(&count))?;
    Ok((reader, count))
}

/// The on-disk byte length to drive a compress progress bar, or `None` for an
/// indeterminate readout. `None` when the input is stdin (`-`, no length) or
/// when `reorder` is set — the reorder codec reads the whole input up front, so
/// an input-byte bar would misleadingly stall at 100% during its compute.
fn single_input_len(path: &Path, reorder: bool) -> Option<u64> {
    if reorder || path.as_os_str() == "-" {
        return None;
    }
    std::fs::metadata(path).ok().map(|m| m.len())
}

/// [`single_input_len`] for an interleaved multi-input compress: the summed
/// on-disk length of every input, or `None` for an indeterminate readout. The
/// `reorder` and stdin carve-outs apply for the same reasons, and a single
/// unstattable input makes the whole total meaningless — a bar measuring
/// against a short total would run past 100%, so fall back rather than lie.
fn multi_input_len(paths: &[PathBuf], reorder: bool) -> Option<u64> {
    if reorder {
        return None;
    }
    paths
        .iter()
        .map(|p| single_input_len(p, false))
        .sum::<Option<u64>>()
}

/// A pass-through FASTQ/FASTA sink that counts the records passing through it,
/// so a decompress bar can report reads finished against the footer's read count.
///
/// Counts newlines and divides by the lines-per-record rather than parsing: fqxv
/// emits exactly four lines per FASTQ record (the `+` line is normalized to a
/// bare `+`) and two per FASTA record, so the division is exact for what we
/// write, and a byte scan costs far less than the decode it is measuring.
///
/// Both counters are shared across every sink of a `--split` decode — the bar
/// wants one total, not one per mate. The running value is approximate between
/// updates (two sinks can interleave a fetch_add and a store), which is all a
/// progress readout needs; the authoritative count is `Stats::reads`.
struct CountingSink {
    inner: FastqSink,
    /// Newlines seen, the raw quantity this can count incrementally.
    lines: Arc<AtomicU64>,
    /// Records finished — `lines / lines_per_record`, kept separately because
    /// the bar reads a counter directly and cannot divide.
    reads: Arc<AtomicU64>,
    /// Lines each record spans: 4 for FASTQ, 2 for FASTA.
    lines_per_record: u64,
}

impl CountingSink {
    fn new(
        inner: FastqSink,
        lines: Arc<AtomicU64>,
        reads: Arc<AtomicU64>,
        lines_per_record: u64,
    ) -> Self {
        Self {
            inner,
            lines,
            reads,
            lines_per_record,
        }
    }

    fn into_inner(self) -> FastqSink {
        self.inner
    }
}

impl Write for CountingSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(buf)?;
        let newlines = memchr::memchr_iter(b'\n', &buf[..n]).count() as u64;
        if newlines > 0 {
            let total = self.lines.fetch_add(newlines, Ordering::Relaxed) + newlines;
            self.reads
                .store(total / self.lines_per_record, Ordering::Relaxed);
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// A pass-through reader that keeps a copy of what it yields, for reading the start of a
/// stream twice.
struct HeadCopy<R> {
    inner: R,
    copy: Vec<u8>,
}

impl<R: Read> Read for HeadCopy<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.copy.extend_from_slice(&buf[..n]);
        Ok(n)
    }
}

/// A pass-through reader that adds every byte it yields to a shared counter.
struct CountingReader<R> {
    inner: R,
    count: Arc<AtomicU64>,
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// Requested read cap for `--estimate`, split across grouped inputs. `fqxv::estimate`
/// further caps the sample (by count for short reads, by one block of bases for long
/// reads), so this is an upper bound; a whole default-level block is `1 << 20` reads.
const ESTIMATE_SAMPLE_READS: usize = 1 << 20;

/// One input's estimate: the coded sample sizes, the on-disk bytes the sample
/// consumed (compressed, for a gzip input), and the input's total on-disk size
/// (`None` for stdin, which has no length).
struct InputEstimate {
    est: fqxv::Estimate,
    consumed: u64,
    disk: Option<u64>,
}

/// Run `--estimate`: sample each input, code it with the real codecs, and print a
/// projected ratio and archive size without writing an archive. `crosses` says
/// that the archive would use redundancy across reads. That is not modeled, so the report
/// notes that the archive may come out smaller.
fn run_estimate(
    inputs: &[PathBuf],
    params: fqxv::Params,
    crosses: bool,
    fmt: EstimateFormat,
) -> anyhow::Result<()> {
    let mut stdout = io::stdout();
    let g = inputs.len().max(1);
    // Keep the aggregate sample ~one block: split the cap across grouped inputs.
    let per_input = (ESTIMATE_SAMPLE_READS / g).max(1);

    // Sample every input, tracking whether a whole-file size projection is
    // possible (it is unless a non-exhausted stdin stream hides the total).
    let mut parts = Vec::with_capacity(inputs.len());
    for path in inputs {
        let (reader, counter) = open_input_counted(path)?;
        let est = fqxv::estimate(reader, params.clone(), per_input)
            .map_err(|e| errors::Subject::Fastq(vec![path.clone()]).explain(e.into()))?;
        let consumed = counter.load(Ordering::Relaxed);
        let disk = if path.as_os_str() == "-" {
            None
        } else {
            std::fs::metadata(path).ok().map(|m| m.len())
        };
        parts.push(InputEstimate {
            est,
            consumed,
            disk,
        });
    }

    // Grouped inputs interleave into one archive, so they must be the same platform
    // (a real `compress` detects one platform for the whole archive). Reject an
    // accidental cross-platform mix — e.g. an Illumina file paired with a Nanopore
    // one — rather than summing two differently-calibrated estimates. An input whose
    // platform is Unknown (SRA-renamed, no content signal) is compatible with any.
    if inputs.len() > 1 {
        let mut known = parts
            .iter()
            .map(|p| p.est.platform)
            .filter(|&pf| pf != fqxv::Platform::Unknown);
        if let Some(first) = known.next()
            && let Some(other) = known.find(|&pf| pf != first)
        {
            anyhow::bail!(
                "grouped inputs span multiple platforms ({} and {}); \
                 estimate a single archive's mates together, not different datasets",
                first.label(),
                other.label(),
            );
        }
    }

    // Aggregate the sample, and project each input's whole-file contribution by
    // the fraction of its bytes the sample consumed (an exhausted input needs no
    // projection — its sample *is* the whole file).
    let mut reads = 0u64;
    let mut bases = 0u64;
    let (mut names, mut seq, mut qual) = (0u64, 0u64, 0u64);
    let mut sample_raw = 0u64;
    let mut sample_archive = 0u64;
    let (mut proj_raw, mut proj_archive, mut disk_in) = (0f64, 0f64, 0u64);
    let mut projectable = true;
    for p in &parts {
        let e = &p.est;
        reads += e.sample_reads;
        bases += e.sample_bases;
        names += e.names_bytes;
        seq += e.seq_bytes;
        qual += e.qual_bytes;
        sample_raw += e.raw_bytes;
        sample_archive += e.archive_bytes;
        if e.exhausted {
            // Whole input coded: exact, and its on-disk size is what we consumed.
            proj_raw += e.raw_bytes as f64;
            proj_archive += e.archive_bytes as f64;
            disk_in += p.disk.unwrap_or(p.consumed);
        } else if let Some(d) = p.disk.filter(|&d| d > 0 && p.consumed > 0) {
            let frac = (p.consumed as f64 / d as f64).min(1.0);
            proj_raw += e.raw_bytes as f64 / frac;
            proj_archive += e.archive_bytes as f64 / frac;
            disk_in += d;
        } else {
            // A non-exhausted stream with no known length: report the sample only.
            projectable = false;
        }
    }

    // Empty input: no reads to sample. Report it cleanly (0 reads / 0 bytes)
    // rather than projecting a "0x" ratio or mislabeling a file as a streaming
    // input. Mirrors `compress`, which accepts empty input and writes an empty
    // archive.
    if reads == 0 {
        let file = inputs
            .iter()
            .map(|p| {
                if p.as_os_str() == "-" {
                    "stdin".to_string()
                } else {
                    p.display().to_string()
                }
            })
            .collect::<Vec<_>>()
            .join(",");
        match fmt {
            EstimateFormat::Tsv => {
                writeln!(stdout, "file\tinput_bytes\test_fqxv_bytes\tratio")?;
                writeln!(stdout, "{file}\t{disk_in}\t0\t0.0000")?;
            }
            EstimateFormat::Human => {
                writeln!(stdout, "{file}: input has no reads — nothing to estimate")?;
            }
        }
        return Ok(());
    }

    // Machine-readable table: the input file(s), current on-disk size, projected
    // archive size, and their ratio — a header line then one data row (a compress
    // estimate is one archive, even when several inputs interleave into it). When
    // the whole-file total is known (files, or a fully-consumed stream) it reports
    // the projection; a streaming input of unknown length falls back to the
    // sample's own figures.
    if fmt == EstimateFormat::Tsv {
        let (cur, est, ratio) = if projectable && proj_archive > 0.0 && disk_in > 0 {
            (disk_in, proj_archive as u64, disk_in as f64 / proj_archive)
        } else if sample_archive > 0 {
            (
                sample_raw,
                sample_archive,
                sample_raw as f64 / sample_archive as f64,
            )
        } else {
            (sample_raw, sample_archive, 0.0)
        };
        // Interleaved inputs all feed one archive, so join their names into the
        // single `file` field (`stdin` for a `-` stream).
        let file = inputs
            .iter()
            .map(|p| {
                if p.as_os_str() == "-" {
                    "stdin".to_string()
                } else {
                    p.display().to_string()
                }
            })
            .collect::<Vec<_>>()
            .join(",");
        writeln!(stdout, "file\tinput_bytes\test_fqxv_bytes\tratio")?;
        writeln!(stdout, "{file}\t{cur}\t{est}\t{ratio:.4}")?;
        return Ok(());
    }

    let streams = names + seq + qual;
    let name_of = |p: &Path| {
        if p.as_os_str() == "-" {
            "stdin".to_string()
        } else {
            p.file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| p.display().to_string())
        }
    };

    let mut out = String::new();
    use std::fmt::Write as _;

    // Lead with the punchline: input size(s) -> estimated fqxv size, % smaller.
    if projectable && proj_archive > 0.0 && disk_in > 0 {
        let ratio_disk = disk_in as f64 / proj_archive;
        let pct = (1.0 - proj_archive / disk_in as f64) * 100.0;
        let archive = format_size(proj_archive as u64);
        if inputs.len() == 1 {
            let _ = writeln!(
                out,
                "{} ({})  \u{2192}  estimated fqxv ~{}  ({}, ~{:.2}x)",
                name_of(&inputs[0]),
                format_size(disk_in),
                archive,
                size_change(pct),
                ratio_disk,
            );
        } else {
            let _ = writeln!(
                out,
                "{} FASTQ files ({} total)  \u{2192}  estimated fqxv ~{}  ({}, ~{:.2}x)",
                inputs.len(),
                format_size(disk_in),
                archive,
                size_change(pct),
                ratio_disk,
            );
            for (path, part) in inputs.iter().zip(&parts) {
                let d = part.disk.unwrap_or(part.consumed);
                let _ = writeln!(out, "    {:<28} {:>11}", name_of(path), format_size(d));
            }
        }
    } else {
        // Streaming input of unknown length: no on-disk total to reduce against,
        // so lead with the sample's own reduction (vs uncompressed FASTQ).
        let sample_ratio = if sample_archive == 0 {
            0.0
        } else {
            sample_raw as f64 / sample_archive as f64
        };
        let pct = if sample_raw > 0 {
            (1.0 - sample_archive as f64 / sample_raw as f64) * 100.0
        } else {
            0.0
        };
        let _ = writeln!(
            out,
            "sample: {} uncompressed FASTQ  \u{2192}  ~{} fqxv  ({}, ~{:.2}x)",
            format_size(sample_raw),
            format_size(sample_archive),
            size_change(pct),
            sample_ratio,
        );
        let _ = writeln!(
            out,
            "(streaming input has no on-disk size; give a file to project the whole-file total)"
        );
    }

    // Per-stream breakdown from the sample: compressed size, share of the coded
    // streams, and the natural rate for each (names amortize over reads; seq/qual
    // over bases).
    let share = |b: u64| {
        if streams == 0 {
            0.0
        } else {
            b as f64 / streams as f64 * 100.0
        }
    };
    let per_read = |b: u64| {
        if reads == 0 {
            0.0
        } else {
            b as f64 * 8.0 / reads as f64
        }
    };
    let per_base = |b: u64| {
        if bases == 0 {
            0.0
        } else {
            b as f64 * 8.0 / bases as f64
        }
    };
    let _ = writeln!(
        out,
        "\nEstimated from a {}-read sample ({} uncompressed FASTQ):",
        group_digits(reads),
        format_size(sample_raw),
    );
    let _ = writeln!(out, "  stream      compressed     share   rate");
    let _ = writeln!(
        out,
        "  names     {:>11}   {:>5.1}%   {:.2} bits/read",
        format_size(names),
        share(names),
        per_read(names),
    );
    let _ = writeln!(
        out,
        "  sequence  {:>11}   {:>5.1}%   {:.3} bits/base",
        format_size(seq),
        share(seq),
        per_base(seq),
    );
    let _ = writeln!(
        out,
        "  quality   {:>11}   {:>5.1}%   {:.3} bits/base",
        format_size(qual),
        share(qual),
        per_base(qual),
    );

    // Secondary figure: the vs-uncompressed-FASTQ ratio — the data-level
    // compression, distinct from the vs-on-disk reduction in the headline.
    if projectable && proj_archive > 0.0 {
        let _ = writeln!(
            out,
            "  vs uncompressed FASTQ (~{}):  ~{:.2}x",
            format_size(proj_raw as u64),
            proj_raw / proj_archive,
        );
    }

    if crosses {
        let _ = writeln!(
            out,
            "\nnote: this is what --fast would write. Redundancy across reads is\n\
             not modeled, so the real archive will be this size or smaller."
        );
    }

    stdout.write_all(out.as_bytes())?;
    Ok(())
}

/// A FASTQ output sink: raw bytes, or BGZF (block-gzip) compression.
///
/// BGZF is selected by a `.gz` filename ([`is_gzip_path`]); stdout is always raw so
/// a decode piped straight into an aligner isn't gzip-wrapped. The multithreaded
/// BGZF writer compresses blocks on workers of its own, one per `--threads`, so
/// gzipping the output doesn't serialize the otherwise-parallel decode. The bytes
/// written do not depend on the number of workers.
enum FastqSink {
    Raw(Box<dyn Write + Send>),
    Bgzf(noodles_bgzf::io::MultithreadedWriter<Box<dyn Write + Send>>),
}

impl Write for FastqSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            FastqSink::Raw(w) => w.write(buf),
            FastqSink::Bgzf(w) => w.write(buf),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            FastqSink::Raw(w) => w.flush(),
            FastqSink::Bgzf(w) => w.flush(),
        }
    }
}

impl FastqSink {
    /// Wrap `inner` in a BGZF encoder when `gzip`, else pass it through raw.
    fn new(inner: Box<dyn Write + Send>, gzip: bool) -> Self {
        if gzip {
            // `MultithreadedWriter::new` has a single worker, so ask for them. The
            // global pool's size is what `--threads` resolved to.
            let workers =
                NonZeroUsize::new(rayon::current_num_threads()).unwrap_or(NonZeroUsize::MIN);
            FastqSink::Bgzf(noodles_bgzf::io::MultithreadedWriter::with_worker_count(
                workers, inner,
            ))
        } else {
            FastqSink::Raw(inner)
        }
    }

    /// Flush and, for BGZF, append the mandatory EOF marker block. The library
    /// decode paths only flush their writers, so finalization lives here; a dropped
    /// `MultithreadedWriter` also writes the EOF block, but calling `finish`
    /// surfaces a write error (a full disk, say) instead of swallowing it in `Drop`.
    fn finish(self) -> io::Result<()> {
        match self {
            FastqSink::Raw(mut w) => w.flush(),
            FastqSink::Bgzf(w) => w.finish().and_then(|mut inner| inner.flush()),
        }
    }
}

/// True when `path` ends in a `.gz` extension (case-insensitive), i.e. the caller
/// asked for gzip-compressed output.
fn is_gzip_path(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
}

/// What a progress line calls a run: the command and the file name.
fn progress_label(verb: &str, path: &Path) -> String {
    let name = match path.file_name() {
        Some(name) if path.as_os_str() != "-" => name.to_string_lossy(),
        _ => "stdin".into(),
    };
    format!("{verb} {name}")
}

const NO_OUTPUT: &str = "no output specified: pass -o FILE (\".gz\" for BGZF), --split PREFIX for \
     separate mate files, or -Z/--stdout to stream interleaved FASTQ to stdout";

/// Resolve the interleaved-output sink from `-o`/`-Z`. An explicit path (or `-o -`)
/// wins; `-Z/--stdout` streams raw to stdout; with neither we refuse rather than
/// dump a whole FASTQ to the terminal. Stdout is always raw so a piped decode isn't
/// gzip-wrapped; a file's `.gz` extension selects BGZF.
/// Returns the sink together with a pending commit when the destination is a
/// file; stdout has no destination name to protect, so it commits to nothing.
fn open_sink(
    output: Option<&Path>,
    to_stdout: bool,
    force: bool,
) -> anyhow::Result<(Option<output::AtomicOutput>, FastqSink)> {
    match output {
        Some(p) if p.as_os_str() == "-" => Ok((None, FastqSink::Raw(Box::new(io::stdout())))),
        Some(p) => open_fastq_file(p, force).map(|(pending, sink)| (Some(pending), sink)),
        None if to_stdout => Ok((None, FastqSink::Raw(Box::new(io::stdout())))),
        None => anyhow::bail!(NO_OUTPUT),
    }
}

/// Create a FASTQ output file, choosing BGZF compression from its `.gz` extension.
///
/// The bytes go to a sibling temp that reaches `path` only when the returned
/// [`output::AtomicOutput`] is committed, so an interrupted decode leaves no
/// plausible-looking partial FASTQ at the destination name. The caller must
/// finish the sink (flushing BGZF's EOF block) *before* committing.
fn open_fastq_file(path: &Path, force: bool) -> anyhow::Result<(output::AtomicOutput, FastqSink)> {
    let (pending, file) = output::AtomicOutput::create(path, force)?;
    Ok((pending, FastqSink::new(Box::new(file), is_gzip_path(path))))
}

/// Build the path for member `i` (1-based) of a `--split` decode: `<prefix>` plus a
/// mate label and a `.fastq`/`.fastq.gz` extension.
///
/// `stored` is the archive's recorded label for this member, if it has one.
/// [`MateStyle::Auto`] prefers it so a compress/decompress round-trip returns the
/// slot names the input actually had — a run whose slots are empty over part of
/// the run produces files numbered by original slot with gaps (`_2` and `_4`, no
/// `_1`/`_3`), and positional naming would silently renumber them to `_1`/`_2`.
/// The explicit styles ignore it and number positionally.
fn split_path(
    prefix: &Path,
    i: usize,
    style: MateStyle,
    stored: Option<&str>,
    gzip: bool,
) -> PathBuf {
    let label = match style {
        MateStyle::Auto => match stored {
            Some(s) => s.to_string(),
            None => format!("R{i}"),
        },
        MateStyle::R => format!("R{i}"),
        MateStyle::Num => i.to_string(),
    };
    let ext = if gzip { "fastq.gz" } else { "fastq" };
    PathBuf::from(format!("{}_{}.{}", prefix.display(), label, ext))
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
fn member_labels_for(inputs: &[PathBuf]) -> Vec<String> {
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

/// Derive the default archive name from the inputs: the first one's name without
/// its gzip suffix and FASTQ extension, plus `.fqxv`, without its directory
/// (`path/to/reads.fastq.gz` -> `reads.fqxv`). Several inputs
/// whose names differ only in the mate token also lose that token
/// (`s_1.fastq.gz s_2.fastq.gz` -> `s.fqxv`). Errors on stdin (`-`), which has no
/// name to derive from.
/// An archive's file name without `.fqxv`.
fn archive_stem(archive: &Path) -> String {
    let name = archive
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    match name.strip_suffix(".fqxv") {
        Some(stem) if !stem.is_empty() => stem.to_string(),
        _ => name,
    }
}

/// The file `decompress` writes when it is not told where to.
fn default_fastq_name(stem: &str, fasta: bool, gzip: bool) -> PathBuf {
    let kind = if fasta { "fasta" } else { "fastq" };
    let gz = if gzip { ".gz" } else { "" };
    PathBuf::from(format!("{stem}.{kind}{gz}"))
}

/// How an estimate compares with the input, in words.
fn size_change(saved_pct: f64) -> String {
    let word = if saved_pct < 0.0 { "larger" } else { "smaller" };
    format!("{:.0}% {word}", saved_pct.abs())
}

/// Parse `--name-prefix`.
fn name_prefix(s: &str) -> Result<String, String> {
    if fqxv::valid_name_prefix(s) {
        Ok(s.to_string())
    } else {
        Err("use 1 to 128 printable ASCII characters, without blanks".to_string())
    }
}

fn default_archive_name(inputs: &[PathBuf]) -> anyhow::Result<PathBuf> {
    let first = &inputs[0];
    if first.as_os_str() == "-" {
        anyhow::bail!(
            "reading FASTQ from stdin (-) has no name to derive from; pass -o/--output with a file name"
        );
    }
    let stems: Vec<String> = inputs.iter().map(|p| fastq_stem(p)).collect();
    let shared = name_without_mate(&stems);
    let base = shared.as_deref().unwrap_or(&stems[0]);
    let base = if base.is_empty() { "out" } else { base };
    Ok(PathBuf::from(format!("{base}.fqxv")))
}

/// A file name without its gzip suffix and FASTQ extension.
fn fastq_stem(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let base = name.strip_suffix(".gz").unwrap_or(&name);
    base.strip_suffix(".fastq")
        .or_else(|| base.strip_suffix(".fq"))
        .unwrap_or(base)
        .to_string()
}

/// The name that mate files share: `stems` with the one `_` or `.` separated part
/// that differs between them taken out, if that part is a mate token (`1`, `R2`,
/// `I1`) and differs in every one. A `001` left at the end, as Illumina's tools
/// write it, goes too. `None` when the names are not such a set.
fn name_without_mate(stems: &[String]) -> Option<String> {
    fn is_separator(c: char) -> bool {
        c == '_' || c == '.'
    }
    fn is_mate(token: &str) -> bool {
        let digit = token.strip_prefix(['R', 'r', 'I', 'i']).unwrap_or(token);
        digit.len() == 1 && digit.as_bytes()[0].is_ascii_digit()
    }
    if stems.len() < 2 {
        return None;
    }
    // Each part keeps the separator that follows it.
    let parts: Vec<Vec<&str>> = stems
        .iter()
        .map(|s| s.split_inclusive(is_separator).collect())
        .collect();
    let first = &parts[0];
    if parts.iter().any(|p| p.len() != first.len()) {
        return None;
    }
    let mut differing = (0..first.len()).filter(|&i| parts.iter().any(|p| p[i] != first[i]));
    let at = differing.next()?;
    if differing.next().is_some() {
        return None;
    }
    let mut tokens: Vec<&str> = parts
        .iter()
        .map(|p| p[at].trim_end_matches(is_separator))
        .collect();
    if !tokens.iter().all(|t| is_mate(t)) {
        return None;
    }
    tokens.sort_unstable();
    tokens.dedup();
    if tokens.len() != stems.len() {
        return None;
    }
    let mut name = first[..at].concat();
    let after = first[at + 1..].concat();
    if after != "001" {
        name.push_str(&after);
    }
    let name = name.trim_end_matches(is_separator);
    (!name.is_empty()).then(|| name.to_string())
}

fn read_up_to<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_level_9_gives_up_parallel_long_read_decoding() {
        let layout = |level, best| {
            let p = level_params(level, best);
            (p.block_seq_bytes, p.quality_chunks)
        };
        assert_eq!(layout(9, true), (0, 0));
        assert_eq!(layout(5, false), (0, 0));
        assert_eq!(layout(9, false), (usize::MAX, 1));
    }

    /// A real 18-byte BGZF block header (from `bgzip`): gzip magic, deflate,
    /// FEXTRA, then the `BC` subfield carrying BSIZE.
    const BGZF_HEADER: [u8; 18] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02,
        0x00, 0x5f, 0x00,
    ];

    #[test]
    fn default_archive_name_drops_the_mate_token() {
        let name = |inputs: &[&str]| {
            let inputs: Vec<PathBuf> = inputs.iter().map(PathBuf::from).collect();
            default_archive_name(&inputs).unwrap()
        };
        let cases: &[(&[&str], &str)] = &[
            (&["d/s.fastq.gz"], "s.fqxv"),
            (&["s_1.fastq.gz"], "s_1.fqxv"),
            (&["d/s_1.fastq.gz", "d/s_2.fastq.gz"], "s.fqxv"),
            (&["s.R1.fq", "s.R2.fq"], "s.fqxv"),
            (
                &["s_S1_L001_R1_001.fastq.gz", "s_S1_L001_R2_001.fastq.gz"],
                "s_S1_L001.fqxv",
            ),
            (&["s_I1.fq", "s_R1.fq", "s_R2.fq"], "s.fqxv"),
            (&["s_R1_trimmed.fq", "s_R2_trimmed.fq"], "s_trimmed.fqxv"),
            // Not a set of mates: the first name stands.
            (&["a.fastq", "b.fastq"], "a.fqxv"),
            (&["a_1.fq", "b_2.fq"], "a_1.fqxv"),
            (&["s_1.fq", "s_1.fq"], "s_1.fqxv"),
            (&["s_L001.fq", "s_L002.fq"], "s_L001.fqxv"),
            (&["1.fq", "2.fq"], "1.fqxv"),
        ];
        for (inputs, expected) in cases {
            assert_eq!(name(inputs), PathBuf::from(expected), "{inputs:?}");
        }
    }

    #[test]
    fn detects_bgzf_header() {
        assert!(is_bgzf(&BGZF_HEADER));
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
            member_labels_for(&[p("a_R1.fastq"), p("a_R2.fastq")]),
            vec!["R1".to_string(), "R2".to_string()]
        );
        assert!(member_labels_for(&[p("a_R1.fastq"), p("plain.fastq")]).is_empty());
        assert!(member_labels_for(&[p("a_R1.fastq"), p("b_R1.fastq")]).is_empty());
        // Single-end records nothing — there is no slot ambiguity to preserve.
        assert!(member_labels_for(&[p("a_R1.fastq")]).is_empty());
    }

    #[test]
    fn split_path_prefers_stored_labels_only_in_auto() {
        let pre = Path::new("out");
        assert_eq!(
            split_path(pre, 1, MateStyle::Auto, Some("2"), false),
            PathBuf::from("out_2.fastq")
        );
        // No stored label: fall back to the positional Illumina convention.
        assert_eq!(
            split_path(pre, 1, MateStyle::Auto, None, false),
            PathBuf::from("out_R1.fastq")
        );
        // Explicit styles ignore what was stored.
        assert_eq!(
            split_path(pre, 1, MateStyle::R, Some("2"), false),
            PathBuf::from("out_R1.fastq")
        );
        assert_eq!(
            split_path(pre, 1, MateStyle::Num, Some("R7"), true),
            PathBuf::from("out_1.fastq.gz")
        );
    }

    #[test]
    fn plain_gzip_is_not_bgzf() {
        // gzip magic + deflate, FNAME flag (0x08) instead of FEXTRA — plain gzip.
        let hdr = [
            0x1f, 0x8b, 0x08, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00,
        ];
        assert!(!is_bgzf(&hdr));
    }

    #[test]
    fn non_gzip_and_short_inputs_are_not_bgzf() {
        assert!(!is_bgzf(b"@read\n")); // plain FASTQ
        assert!(!is_bgzf(&[0x1f, 0x8b])); // gzip magic but too short for a BGZF header
        assert!(!is_bgzf(&[])); // empty
        // FEXTRA present but the extra subfield is not `BC`.
        let mut hdr = BGZF_HEADER;
        hdr[12] = b'X';
        assert!(!is_bgzf(&hdr));
    }

    #[test]
    fn fastq_output_refuses_existing_unless_forced() {
        let dir = std::env::temp_dir().join(format!("fqxv-create-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("reads.fastq");

        // A fresh path is accepted regardless of `force`.
        let (pending, sink) = open_fastq_file(&path, false).unwrap();
        sink.finish().unwrap();
        pending.commit().unwrap();
        assert!(path.exists());
        std::fs::write(&path, b"existing contents").unwrap();

        // Without force, an existing path errors and is left untouched.
        // `unwrap_err` would need `Debug` on the sink, which wraps a `dyn Write`.
        let err = match open_fastq_file(&path, false) {
            Ok(_) => panic!("expected an error for an existing output"),
            Err(e) => e.to_string(),
        };
        assert!(err.contains("already exists"), "unexpected error: {err}");
        assert_eq!(std::fs::read(&path).unwrap(), b"existing contents");

        // With force, the destination keeps its old contents until the commit
        // swaps the finished output in — a decode that dies partway leaves the
        // previous file intact rather than a half-overwritten one.
        let (pending, mut sink) = open_fastq_file(&path, true).unwrap();
        sink.write_all(b"replacement").unwrap();
        sink.finish().unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"existing contents");
        pending.commit().unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"replacement");

        std::fs::remove_dir_all(&dir).ok();
    }

    /// The wart this guards: an interrupted `--split` decode used to leave
    /// mate files at their real names, and a truncated `.fastq.gz` is
    /// indistinguishable from a complete one. Dropping the pending output
    /// (what a `?` bail does; the signal handler does the same via the ACTIVE
    /// list) must leave *nothing* at the destination.
    #[test]
    fn abandoned_fastq_output_never_reaches_the_destination() {
        let dir = std::env::temp_dir().join(format!("fqxv-abandon-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("sample_R1.fastq.gz");

        let (pending, mut sink) = open_fastq_file(&path, false).unwrap();
        sink.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
        sink.flush().unwrap();
        // No `finish`/`commit` — models an interrupt mid-decode.
        drop(sink);
        drop(pending);

        assert!(
            !path.exists(),
            "a partial mate file must never appear at the destination name"
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Whatever `build.rs` resolves from git, the crate version must lead —
    /// scripts and humans key off that prefix, and a git description alone
    /// (or an empty string from a failed command) would break them.
    #[test]
    fn version_always_leads_with_the_crate_version() {
        let pkg = env!("CARGO_PKG_VERSION");
        assert!(
            VERSION.starts_with(pkg),
            "version {VERSION:?} must start with the crate version {pkg:?}"
        );
        // Either the bare version (a clean release tag) or it plus a
        // parenthesized git description — never anything else.
        let suffix = &VERSION[pkg.len()..];
        assert!(
            suffix.is_empty() || (suffix.starts_with(" (") && suffix.ends_with(')')),
            "unexpected version suffix {suffix:?}"
        );
    }

    #[test]
    fn resolve_threads_zero_is_all_cores_and_explicit_is_clamped() {
        let available = std::thread::available_parallelism().map_or(1, |n| n.get());
        assert_eq!(resolve_threads(0), available); // 0 = all cores
        assert_eq!(resolve_threads(1), 1);
        assert_eq!(resolve_threads(usize::MAX), available); // never oversubscribe
    }
}
