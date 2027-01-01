//! Terminal progress for the slow phases of compress/decompress.
//!
//! Two shapes, both on **stderr** (so decoded FASTQ on stdout stays clean):
//!
//! * [`Spinner`] — an indeterminate ticking line for phases with no measurable
//!   progress (verify, decompress, recover, or the reorder compress path, whose
//!   work isn't tracked by input consumption).
//! * [`Bar`] — a live readout of a compress driven by a bytes-read counter. When
//!   the input size is known (a file) it renders a bar; for a stream of unknown
//!   length (stdin) it shows the bytes and rate alone, so
//!   a pause waiting on an upstream producer reads as `0 B` rather than a hang.
//!
//! On a non-TTY (CI logs, redirects) both print the start message as a plain
//! line and do no live drawing, so logs stay free of control characters. Under
//! `--quiet` both are fully inert. If a handle is dropped without an explicit
//! `finish`/`abandon` — e.g. a `?` bails mid-run — [`Drop`] clears the live line
//! so the error message isn't tangled with a half-drawn indicator.

use std::io::IsTerminal;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Duration;

use console::Term;
use indicatif::{
    DecimalBytes, HumanCount, HumanDuration, ProgressBar, ProgressState, ProgressStyle,
};

/// Braille tick frames, matching the rnabioco tooling look.
const TICK_STRINGS: &[&str] = &["⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"];

/// How often the monitor thread samples the byte counter and redraws.
const REFRESH: Duration = Duration::from_millis(120);

/// Whether [`Spinner::live`] stays silent. Set once at startup.
static QUIET: AtomicBool = AtomicBool::new(false);

/// Say whether `--quiet` was given.
pub(crate) fn set_quiet(on: bool) {
    QUIET.store(on, Ordering::Relaxed);
}

/// Whether stdout was redirected to a regular file.
///
/// Where decoded reads go to stdout and it is anything else, they may reach the
/// terminal that progress is drawn on, directly or through a pipe (`| head`,
/// `| less`), so the caller should draw none.
pub(crate) fn stdout_is_file() -> bool {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        std::io::stdout()
            .as_fd()
            .try_clone_to_owned()
            .and_then(|fd| std::fs::File::from(fd).metadata())
            .is_ok_and(|m| m.is_file())
    }
    #[cfg(not(unix))]
    {
        !std::io::stdout().is_terminal()
    }
}

/// A single-line indeterminate status indicator (TTY-animated, non-TTY plain,
/// quiet-inert).
#[derive(Debug)]
pub(crate) struct Spinner {
    /// `Some` while a live indicatif bar is running; taken by
    /// finish/abandon/drop so exactly one of them acts.
    pb: Option<ProgressBar>,
}

impl Spinner {
    /// Start a spinner with `message`. `quiet` silences it entirely; otherwise it
    /// animates on an interactive stderr and degrades to a printed line on a
    /// non-TTY.
    pub(crate) fn start(message: impl Into<String>, quiet: bool) -> Self {
        if quiet {
            return Self { pb: None };
        }
        let message = message.into();
        if std::io::stderr().is_terminal() {
            let pb = ProgressBar::new_spinner();
            pb.set_style(
                ProgressStyle::with_template("{spinner:.cyan} {msg}")
                    .expect("valid spinner template")
                    .tick_strings(TICK_STRINGS),
            );
            pb.set_message(message);
            pb.enable_steady_tick(Duration::from_millis(100));
            Self { pb: Some(pb) }
        } else {
            eprintln!("{message}");
            Self { pb: None }
        }
    }

    /// A spinner for commands whose stderr is otherwise empty: nothing is printed where
    /// stderr is not a terminal. Cleared when dropped.
    pub(crate) fn live(message: impl Into<String>) -> Self {
        let silent = QUIET.load(Ordering::Relaxed) || !std::io::stderr().is_terminal();
        Self::start(message, silent)
    }

    /// Clear the indicator without printing a final line — the caller prints its
    /// own multi-line summary next, so the two don't collide.
    pub(crate) fn abandon(mut self) {
        if let Some(pb) = self.pb.take() {
            pb.finish_and_clear();
        }
    }
}

impl Drop for Spinner {
    fn drop(&mut self) {
        // Only fires on an early return before finish/abandon (they take `pb`).
        if let Some(pb) = self.pb.take() {
            pb.finish_and_clear();
        }
    }
}

/// What a [`Bar`]'s counter is measuring, which picks how the numbers are
/// formatted — `1.2 GB` for bytes, `4,500,000` for reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Unit {
    /// Bytes pulled from the input, for compress.
    Bytes,
    /// Reads written to the output, for decompress. Byte formatting would be
    /// actively wrong here: the counter is a record count, not a size.
    Reads,
}

/// A live readout driven by `counter`, laid out as `sracha` draws its own: a label,
/// the elapsed time, the bar, then the amounts, the rate and the time left. `total` is
/// the end value when known; `None` (a stdin stream, or an archive whose read count
/// isn't in the footer) leaves out the bar and counts up.
#[derive(Debug)]
pub(crate) struct Bar {
    pb: Option<ProgressBar>,
}

/// Columns the full layout needs: its longest line, with read counts in the hundreds of
/// millions.
const FULL_WIDTH: u16 = 136;

/// The templates for one terminal width. A line wider than the terminal wraps, and is
/// then redrawn over two rows.
struct Layout {
    bytes: &'static str,
    reads: &'static str,
    stream_bytes: &'static str,
    stream_reads: &'static str,
    finishing: &'static str,
}

/// `sracha`'s columns. A long label is cut so that the columns after it stay put.
macro_rules! full {
    ($rest:literal) => {
        concat!("  {prefix:<30!} {elapsed_precise} ", $rest)
    };
}

/// For narrow terminals: a shorter label, and a bar that takes what is left.
macro_rules! compact {
    ($rest:literal) => {
        concat!("  {prefix:<22!} {elapsed_precise} ", $rest)
    };
}

const FULL: Layout = Layout {
    // The time left earns its width: these runs are minutes long.
    bytes: full!(
        "[{bar:40.cyan}] {decimal_bytes}/{decimal_total_bytes}  {average_rate}  eta {time_left}"
    ),
    reads: full!("[{bar:40.cyan}] {human_pos}/{human_len} reads  {read_rate}/s  eta {time_left}"),
    stream_bytes: full!("{decimal_bytes}  {average_rate}"),
    stream_reads: full!("{human_pos} reads  {read_rate}/s"),
    finishing: full!("[{bar:40.cyan}] input read, finishing"),
};

const COMPACT: Layout = Layout {
    bytes: compact!("[{wide_bar:.cyan}] {percent}%  eta {time_left}"),
    reads: compact!("[{wide_bar:.cyan}] {percent}%  eta {time_left}"),
    stream_bytes: compact!("{decimal_bytes}  {average_rate}"),
    stream_reads: compact!("{human_pos} reads"),
    finishing: compact!("[{wide_bar:.cyan}] finishing"),
};

/// The average speed since the start, per second.
///
/// `indicatif` weighs recent speed, which falls tenfold in about 15 s without progress.
/// A compress stops reading for minutes while it codes what it has read, and that made
/// the time left read as years.
fn average_rate(done: u64, elapsed: Duration) -> f64 {
    let secs = elapsed.as_secs_f64();
    if secs > 0.0 { done as f64 / secs } else { 0.0 }
}

/// The time left at the average speed so far, if anything is done to go by.
fn time_left(done: u64, total: u64, elapsed: Duration) -> Option<Duration> {
    (done > 0).then(|| elapsed.mul_f64(total.saturating_sub(done) as f64 / done as f64))
}

/// The style every bar shares.
fn style(template: &str) -> ProgressStyle {
    // A lost number is not worth failing a run over, hence the ignored results.
    ProgressStyle::with_template(template)
        .expect("valid progress template")
        .progress_chars("━╸─")
        .with_key(
            "read_rate",
            |state: &ProgressState, out: &mut dyn std::fmt::Write| {
                let rate = average_rate(state.pos(), state.elapsed());
                let _ = write!(out, "{}", HumanCount(rate as u64));
            },
        )
        .with_key(
            "average_rate",
            |state: &ProgressState, out: &mut dyn std::fmt::Write| {
                let rate = average_rate(state.pos(), state.elapsed());
                let _ = write!(out, "{}/s", DecimalBytes(rate as u64));
            },
        )
        .with_key(
            "time_left",
            |state: &ProgressState, out: &mut dyn std::fmt::Write| {
                let total = state.len().unwrap_or(0);
                let _ = match time_left(state.pos(), total, state.elapsed()) {
                    // As `{eta}` writes it.
                    Some(left) => write!(out, "{:#}", HumanDuration(left)),
                    None => write!(out, "-"),
                };
            },
        )
}

impl Bar {
    /// A byte-counted bar — the compress input-consumption case.
    pub(crate) fn start(
        message: impl Into<String>,
        label: impl Into<String>,
        quiet: bool,
        counter: Arc<AtomicU64>,
        total: Option<u64>,
    ) -> Self {
        Self::start_with_unit(message, label, quiet, counter, total, Unit::Bytes)
    }

    /// `label` names the run on a terminal; `message` is the plain line printed instead
    /// where stderr is not one.
    pub(crate) fn start_with_unit(
        message: impl Into<String>,
        label: impl Into<String>,
        quiet: bool,
        counter: Arc<AtomicU64>,
        total: Option<u64>,
        unit: Unit,
    ) -> Self {
        if quiet {
            return Self { pb: None };
        }
        if !std::io::stderr().is_terminal() {
            eprintln!("{}", message.into());
            return Self { pb: None };
        }
        let (_, columns) = Term::stderr().size();
        let layout = if columns >= FULL_WIDTH {
            &FULL
        } else {
            &COMPACT
        };
        let template = match (total, unit) {
            (Some(_), Unit::Bytes) => layout.bytes,
            (Some(_), Unit::Reads) => layout.reads,
            (None, Unit::Bytes) => layout.stream_bytes,
            (None, Unit::Reads) => layout.stream_reads,
        };
        let pb = total.map_or_else(ProgressBar::new_spinner, ProgressBar::new);
        pb.set_style(style(template));
        pb.set_prefix(label.into());
        pb.enable_steady_tick(Duration::from_millis(100));
        // Feed the bar from the shared counter until it is finished. `is_finished`
        // flips on `finish_and_clear`, so the thread exits when the caller
        // abandons or drops the bar — no separate stop flag needed.
        let feeder = pb.clone();
        std::thread::spawn(move || {
            let mut reading = unit == Unit::Bytes;
            while !feeder.is_finished() {
                let at = counter.load(Ordering::Relaxed);
                feeder.set_position(at);
                // Coding goes on after the last byte is read, for minutes on a large input.
                // A full bar would look stuck.
                if reading && total.is_some_and(|total| at >= total) {
                    reading = false;
                    feeder.set_style(style(layout.finishing));
                }
                std::thread::sleep(REFRESH);
            }
        });
        Self { pb: Some(pb) }
    }

    /// Clear the indicator without printing a final line (the summary follows).
    pub(crate) fn abandon(mut self) {
        if let Some(pb) = self.pb.take() {
            pb.finish_and_clear();
        }
    }
}

impl Drop for Bar {
    fn drop(&mut self) {
        if let Some(pb) = self.pb.take() {
            pb.finish_and_clear();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pause_in_reading_does_not_send_the_time_left_to_years() {
        let total = 27_000_000_000;
        let done = total / 4;
        let at = |secs| time_left(done, total, Duration::from_secs(secs)).unwrap();
        assert_eq!(at(100), Duration::from_secs(300));
        // Four more minutes with nothing read.
        assert_eq!(at(340), Duration::from_secs(1020));
        assert_eq!(time_left(0, total, Duration::from_secs(5)), None);
        assert_eq!(
            time_left(total, total, Duration::from_secs(5)),
            Some(Duration::ZERO)
        );
        assert_eq!(average_rate(0, Duration::ZERO), 0.0);
    }
}
