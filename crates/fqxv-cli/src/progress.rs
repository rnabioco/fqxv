//! Terminal progress for the slow phases of compress/decompress.
//!
//! Two shapes, both on **stderr** (so decoded FASTQ on stdout stays clean):
//!
//! * [`Spinner`] — an indeterminate ticking line for phases with no measurable
//!   progress (verify, decompress, recover, or the reorder compress path, whose
//!   work isn't tracked by input consumption).
//! * [`Bar`] — a live readout of a compress driven by a bytes-read counter. When
//!   the input size is known (a file) it renders a real percentage bar; for a
//!   stream of unknown length (stdin) it degrades to a bytes + rate spinner, so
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

use indicatif::{ProgressBar, ProgressStyle};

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

/// A live readout driven by `counter`. `total` is the end value when known —
/// then a real percentage bar with an ETA is drawn; `None` (a stdin stream, or
/// an archive whose read count isn't in the footer) degrades to a rate spinner,
/// which still shows the run is moving.
#[derive(Debug)]
pub(crate) struct Bar {
    pb: Option<ProgressBar>,
}

impl Bar {
    /// A byte-counted bar — the compress input-consumption case.
    pub(crate) fn start(
        message: impl Into<String>,
        quiet: bool,
        counter: Arc<AtomicU64>,
        total: Option<u64>,
    ) -> Self {
        Self::start_with_unit(message, quiet, counter, total, Unit::Bytes)
    }

    pub(crate) fn start_with_unit(
        message: impl Into<String>,
        quiet: bool,
        counter: Arc<AtomicU64>,
        total: Option<u64>,
        unit: Unit,
    ) -> Self {
        if quiet {
            return Self { pb: None };
        }
        let message = message.into();
        if !std::io::stderr().is_terminal() {
            eprintln!("{message}");
            return Self { pb: None };
        }
        let pb = match total {
            Some(len) => {
                let pb = ProgressBar::new(len);
                // ETA earns its width here: these runs are minutes long, and
                // "how much longer" is the question a percentage alone leaves open.
                let template = match unit {
                    Unit::Bytes => {
                        "{spinner:.cyan} {msg} [{bar:24.cyan/blue}] {decimal_bytes}/{decimal_total_bytes} ({percent}%, {eta} left)"
                    }
                    Unit::Reads => {
                        "{spinner:.cyan} {msg} [{bar:24.cyan/blue}] {human_pos}/{human_len} reads ({percent}%, {eta} left)"
                    }
                };
                pb.set_style(
                    ProgressStyle::with_template(template)
                        .expect("valid bar template")
                        .tick_strings(TICK_STRINGS)
                        .progress_chars("=>-"),
                );
                pb
            }
            None => {
                let pb = ProgressBar::new_spinner();
                let template = match unit {
                    Unit::Bytes => {
                        "{spinner:.cyan} {msg} {decimal_bytes} in ({decimal_bytes_per_sec})"
                    }
                    Unit::Reads => "{spinner:.cyan} {msg} {human_pos} reads",
                };
                pb.set_style(
                    ProgressStyle::with_template(template)
                        .expect("valid stream template")
                        .tick_strings(TICK_STRINGS),
                );
                pb
            }
        };
        pb.set_message(message);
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
                    feeder.set_style(
                        ProgressStyle::with_template(
                            "{spinner:.cyan} {msg} input read, finishing ({elapsed} so far)",
                        )
                        .expect("valid template")
                        .tick_strings(TICK_STRINGS),
                    );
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
