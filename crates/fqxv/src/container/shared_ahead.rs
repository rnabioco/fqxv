//! Getting blocks ready for the shared-reference writer (see [`shared_write`]).
//!
//! The encoder needs a block's bases, its read lengths and how many errors to expect, all
//! of which are there once the block is parsed. Names and qualities take many times as
//! long to code, and nothing waits for them but the header and the writing of the blocks.
//! So blocks are parsed ahead of that work, and handed over without it. It follows, by
//! way of [`Part::wait`].
//!
//! [`shared_write`]: super::shared_write

use super::*;
use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, Sender, SyncSender, sync_channel};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

/// Most trials run at once. Each has a model of its own, hundreds of megabytes, and
/// more of them do not get through the blocks any sooner.
const MAX_TRIALS: usize = 4;

/// Text that may wait to be coded, for each thread, unless [`SharedReference::max_waiting`]
/// says otherwise.
const WAITING_PER_THREAD: usize = 256 << 20;

/// Chunks that may wait for the encoder.
const MAX_CHUNKS_WAITING: usize = 2;

/// The queue's ranks, the most urgent first.
pub(super) const RECODE: usize = 0;
const PARSE: usize = 1;
const TRIAL: usize = 2;
const TEXT: usize = 3;

/// The queue that [`feed`] fills and [`gather_chunks`] sees to.
pub(super) fn ahead_queue(threads: usize) -> WorkQueue<Job> {
    let trials = trials_at_once(threads);
    WorkQueue::new(vec![usize::MAX, usize::MAX, trials, usize::MAX])
}

/// How many threads may code the first chunk without the reference while the encoder works
/// on it. If none, that waits for the encoder.
fn trials_at_once(threads: usize) -> usize {
    (threads / 4).min(MAX_TRIALS)
}

/// The qualities of a block, and what it takes to code them.
pub(super) struct Qualities {
    lens: Arc<Vec<u32>>,
    seq: Arc<PackedBases>,
    qual: Vec<u8>,
}

/// Something to do for the block of that number.
pub(super) enum Job {
    Parse {
        i: usize,
        text: TextBlock,
        /// Whether to code it without the reference too.
        tried: bool,
    },
    Fit(Arc<Qualities>),
    /// Only the names are left in it.
    Names(usize, RawBlock),
    Adaptive(usize, Arc<Qualities>),
    FromTable(usize, Arc<Qualities>, Arc<QualityTable>),
    /// The sequence without the reference, which the archive does not have.
    Alone(usize, Arc<Qualities>),
    Trial(TrialJob),
    Recode(Box<RecodeJob>),
}

/// What became of a [`Job`].
pub(super) enum Event {
    Parsed(usize, Box<Parsed>),
    Fitted(Result<Option<QualityTable>>),
    /// Coded, with the digest of what was.
    Names(usize, Result<(Vec<u8>, u64)>),
    Adaptive(usize, Result<(Vec<u8>, u64)>),
    FromTable(usize, Result<Option<Vec<u8>>>),
    Alone(usize, Result<Vec<u8>>),
    /// The input held this many blocks.
    End(usize),
    /// A thread panicked.
    Lost,
}

pub(super) struct Parsed {
    part: Part,
    names: RawBlock,
    quals: Arc<Qualities>,
    seq_digest: u64,
    /// Bytes of text it was.
    text: usize,
    /// Whether the sequence is to be coded with the rest, without the reference.
    plain: bool,
}

/// A block's sequence being coded without the reference in the background.
///
/// Nearly always it takes more than with the reference, and is given up at a size past what
/// matters. What matters is not known before the encoder is done with the chunk, so it is
/// guessed. If the guess is too low the sequence has to be coded again. Where that is likely
/// (see [`Novelty`]) there is no guess, and the trial goes on until somebody knows better.
pub(super) struct Trial {
    state: Arc<TrialState>,
    /// `None` if it takes more than what matters.
    result: Mutex<Receiver<Result<Option<Vec<u8>>>>>,
}

struct TrialState {
    /// Bytes past which coding stops. Only lowered while that goes on, because one way of
    /// coding the block may have been given up already.
    limit: AtomicUsize,
    progress: Mutex<Progress>,
}

#[derive(Default)]
struct Progress {
    /// Whether a thread is at it, or was and has left the result.
    begun: bool,
    /// Bytes it is known to take more than.
    past: Option<usize>,
    /// Whether what matters is known.
    settled: bool,
    /// Whether the result is of no use.
    cancelled: bool,
}

impl TrialState {
    fn progress(&self) -> std::sync::MutexGuard<'_, Progress> {
        self.progress.lock().expect("no panic while held")
    }

    fn cancel(&self, progress: &mut Progress) {
        progress.cancelled = true;
        self.limit.store(0, Ordering::Relaxed);
    }
}

/// The background's side of a [`Trial`].
pub(super) struct TrialJob {
    state: Arc<TrialState>,
    lens: Arc<Vec<u32>>,
    seq: Arc<PackedBases>,
    to: SyncSender<Result<Option<Vec<u8>>>>,
}

impl TrialJob {
    /// Go on without a limit until it is known what matters.
    pub(super) fn forget_guess(&self) {
        let progress = self.state.progress();
        if !progress.begun && !progress.settled {
            self.state.limit.store(usize::MAX, Ordering::Relaxed);
        }
    }

    /// Code the block. Gives the job back if it stopped at the guess, to be done again
    /// without one, if that is worth it while nobody knows better.
    pub(super) fn run(self, params: &Params, platform: Platform) -> Option<Self> {
        let state = &self.state;
        {
            let mut progress = state.progress();
            if progress.begun || progress.cancelled {
                return None;
            }
            progress.begun = true;
        }
        let guess = state.limit.load(Ordering::Relaxed);
        let coded = alone_within(
            &self.lens,
            &self.seq.bases(),
            params,
            platform,
            &state.limit,
        );
        let mut progress = state.progress();
        if progress.cancelled {
            return None;
        }
        if matches!(coded, Ok(None)) && !progress.settled {
            progress.past = Some(guess);
            progress.begun = false;
            state.limit.store(usize::MAX, Ordering::Relaxed);
            drop(progress);
            return Some(self);
        }
        // Received unless compression has stopped.
        let _ = self.to.send(coded);
        None
    }
}

impl Trial {
    /// A trial of the block with these reads, to be given up at `guess` bytes at first.
    pub(super) fn new(
        lens: &Arc<Vec<u32>>,
        seq: &Arc<PackedBases>,
        guess: usize,
    ) -> (Self, TrialJob) {
        let (to, result) = sync_channel(1);
        let state = Arc::new(TrialState {
            limit: AtomicUsize::new(guess),
            progress: Mutex::default(),
        });
        let job = TrialJob {
            state: Arc::clone(&state),
            lens: Arc::clone(lens),
            seq: Arc::clone(seq),
            to,
        };
        let result = Mutex::new(result);
        (Trial { state, result }, job)
    }

    /// Have it given up past `limit` bytes, which is all that matters.
    pub(super) fn limit_to(&self, limit: usize) {
        let mut progress = self.state.progress();
        progress.settled = true;
        if progress.cancelled {
            return;
        }
        let known = progress.past.is_some_and(|past| limit <= past);
        if known || limit > self.state.limit.load(Ordering::Relaxed) {
            self.state.cancel(&mut progress);
        } else {
            self.state.limit.store(limit, Ordering::Relaxed);
        }
    }

    /// The sequence, or that it takes more than `limit` bytes. `None` if that is still to
    /// be found out: the trial was not begun, or was about to stop short of `limit`, or its
    /// result was lost, which takes a panic. To be called from outside the pool, as it may
    /// wait.
    pub(super) fn finish(self, limit: usize) -> Result<Option<Option<Vec<u8>>>> {
        self.limit_to(limit);
        let result = self.result.lock().expect("no panic while held");
        if let Ok(done) = result.try_recv() {
            return done.map(Some);
        }
        {
            let mut progress = self.state.progress();
            if progress.cancelled {
                let over = progress.past.is_some_and(|past| limit <= past);
                return Ok(over.then_some(None));
            }
            if !progress.begun {
                self.state.cancel(&mut progress);
                return Ok(None);
            }
        }
        result.recv().ok().transpose()
    }
}

impl Drop for Trial {
    /// Nothing needs it any more.
    fn drop(&mut self) {
        self.state.cancel(&mut self.state.progress());
    }
}

/// Bases of each block that [`Novelty`] looks at.
const LOOKED_AT: usize = 1 << 23;
/// Of the k-mers there, it takes 1 in 2 to the power of this.
const KMER_SAMPLE_BITS: u32 = 8;

/// Says beforehand whether the reads of the first chunk find each other on a reference, by
/// how many of their k-mers turn up a second time. This only decides when to do what.
#[derive(Default)]
pub(super) struct Novelty(Mutex<Seen>);

#[derive(Default)]
struct Seen {
    /// Whether each was there more than once.
    kmers: HashMap<u64, bool>,
    /// How many were.
    repeated: usize,
}

impl Novelty {
    fn look_at(&self, lens: &[u32], seq: &[u8]) {
        let mut kmers = Vec::new();
        let mut at = 0;
        for &l in lens {
            if at >= LOOKED_AT {
                break;
            }
            let read = &seq[at..at + l as usize];
            fqxv_shortref::sampled_kmers(read, KMER_SAMPLE_BITS, |_, k, _| kmers.push(k));
            at += read.len();
        }
        let mut seen = self.0.lock().expect("no panic while held");
        for k in kmers {
            match seen.kmers.insert(k, false) {
                None => continue,
                Some(false) => seen.repeated += 1,
                Some(true) => {}
            }
            seen.kmers.insert(k, true);
        }
    }

    /// Whether the sequence may well take more than the guess with the reference too, or
    /// the reference not pay at all. In deep runs of RNA three in five k-mers are there
    /// once, in a human ATAC run four in five, and in a ChIP run nine in ten. How often the
    /// others are there does not matter: a few sequences can make up most of the reads, and
    /// the rest still be new.
    fn is_high(&self) -> bool {
        let seen = self.0.lock().expect("no panic while held");
        seen.repeated * 4 < seen.kmers.len()
    }
}

/// How much is on its way, by which [`feed`] is held back. That is all it does: what is
/// written never depends on it.
pub(super) struct Room {
    state: Mutex<Waiting>,
    changed: Condvar,
    max_text: usize,
}

#[derive(Default)]
struct Waiting {
    /// Bytes of text not coded yet.
    text: usize,
    /// Chunks the encoder has not taken yet.
    chunks: usize,
    /// Whether no more is wanted.
    closed: bool,
}

impl Room {
    pub(super) fn new(settings: &SharedReference, threads: usize) -> Self {
        let each = WAITING_PER_THREAD.saturating_mul(threads);
        Room {
            state: Mutex::default(),
            changed: Condvar::new(),
            max_text: settings.max_waiting.unwrap_or(each),
        }
    }

    fn change(&self, how: impl FnOnce(&mut Waiting)) {
        how(&mut self.state.lock().expect("no panic while held"));
        self.changed.notify_all();
    }

    /// Wait until there is room for a block. `false` if it is not wanted.
    fn enter(&self, text: usize) -> bool {
        let full = |s: &mut Waiting| {
            let text = s.text > 0 && s.text.saturating_add(text) > self.max_text;
            !s.closed && (text || s.chunks >= MAX_CHUNKS_WAITING)
        };
        let state = self.state.lock().expect("no panic while held");
        let state = self.changed.wait_while(state, full);
        let mut state = state.expect("no panic while held");
        state.text += text;
        !state.closed
    }

    /// Wait until nothing more is wanted, as when writing is done.
    pub(super) fn wait_closed(&self) {
        let state = self.state.lock().expect("no panic while held");
        drop(self.changed.wait_while(state, |s| !s.closed));
    }

    fn is_closed(&self) -> bool {
        self.state.lock().expect("no panic while held").closed
    }
}

/// Closes the room in the end, which stops [`feed`] and [`gather_chunks`].
pub(super) struct CloseRoom<'a>(pub(super) &'a Room);

impl Drop for CloseRoom<'_> {
    fn drop(&mut self) {
        self.0.change(|s| s.closed = true);
    }
}

/// The chunks, in order.
pub(super) struct Chunks<'a> {
    pub(super) chunks: Receiver<Vec<Part>>,
    pub(super) room: &'a Room,
}

impl Chunks<'_> {
    /// The next one. `None` after the last, or if reading or coding failed.
    pub(super) fn next(&self) -> Option<Vec<Part>> {
        let chunk = self.chunks.recv().ok()?;
        self.room.change(|s| s.chunks -= 1);
        Some(chunk)
    }
}

/// Which blocks make up a chunk.
struct ChunkSize {
    spots: usize,
    bases: u64,
    /// Spots a chunk is to hold.
    target: usize,
}

impl ChunkSize {
    fn empty(target: usize) -> Self {
        ChunkSize {
            spots: 0,
            bases: 0,
            target,
        }
    }

    /// Count in the next block. Returns whether it completes the chunk.
    fn add(&mut self, spots: usize, bases: u64) -> bool {
        self.spots += spots;
        self.bases += bases;
        // Stop while another block of the usual size still fits.
        self.spots >= self.target || self.bases + MAX_SHARED_BLOCK_BASES > MAX_CHUNK_BASES
    }
}

/// Says how many blocks there were, whatever ends [`feed`].
struct End {
    blocks: usize,
    events: Sender<Event>,
}

impl Drop for End {
    fn drop(&mut self) {
        // Received unless the rest has stopped.
        let _ = self.events.send(Event::End(self.blocks));
    }
}

/// Put the blocks that `next` gives in the queue, as there is room.
pub(super) fn feed(
    mut next: impl FnMut() -> Result<Option<TextBlock>>,
    setup: Setup<'_>,
    events: Sender<Event>,
) -> Result<()> {
    let mut end = End { blocks: 0, events };
    // The first chunk, whose blocks are tried without the reference.
    let mut first = (trials_at_once(setup.threads) > 0)
        .then(|| ChunkSize::empty(setup.settings.first_chunk_spots));
    while let Some(text) = next()? {
        if !setup.room.enter(text.text_len()) {
            break;
        }
        let tried = first.is_some();
        let (spots, bases) = (text.reads() / setup.group, text.bases());
        if first.as_mut().is_some_and(|c| c.add(spots, bases)) {
            first = None;
        }
        let i = end.blocks;
        setup.queue.push(PARSE, Job::Parse { i, text, tried });
        end.blocks += 1;
    }
    Ok(())
}

/// What the threads that get blocks ready have in common.
#[derive(Clone, Copy)]
pub(super) struct Setup<'a> {
    pub(super) params: &'a Params,
    pub(super) settings: &'a SharedReference,
    pub(super) platform: Platform,
    /// Reads in a spot.
    pub(super) group: usize,
    pub(super) threads: usize,
    /// Set once the plain layout is chosen, to have the sequence coded with the rest. That
    /// only saves time: a block is the same bytes whichever thread codes its sequence.
    pub(super) plain: &'a AtomicBool,
    /// The quality table, or that there is none. Set when the first chunk is coded.
    pub(super) table: &'a OnceLock<Option<QualityTable>>,
    pub(super) queue: &'a WorkQueue<Job>,
    pub(super) room: &'a Room,
    pub(super) novelty: &'a Novelty,
}

impl Setup<'_> {
    /// Do a job, on a thread of the pool.
    pub(super) fn work(&self, job: Job, events: &Sender<Event>) {
        struct Watch<'a>(&'a Sender<Event>);
        impl Drop for Watch<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() {
                    let _ = self.0.send(Event::Lost);
                }
            }
        }
        let _watch = Watch(events);
        let binning = self.params.quality_binning;
        let event = match job {
            Job::Parse { i, text, tried } => Event::Parsed(i, Box::new(self.parse(text, tried))),
            Job::Fit(q) => {
                let seq = q.seq.bases();
                Event::Fitted(fit(&q.lens, &seq, &q.qual, self.group, binning))
            }
            Job::Names(i, b) => {
                let headers = b.header_refs();
                let digest = names_digest(headers.len(), headers.iter().copied());
                let coded = self.params.code_names(&headers);
                Event::Names(i, coded.map(|c| (c, digest)).map_err(Error::from))
            }
            Job::Adaptive(i, q) => {
                let coded = code_adaptive(&q.lens, &q.qual, binning, self.params.coded_lens);
                let digest = bases_digest(&q.lens, &apply_binning(&q.qual, binning));
                Event::Adaptive(i, coded.map(|c| (c, digest)))
            }
            Job::FromTable(i, q, table) => {
                let seq = q.seq.bases();
                let coded = code_from_table(&table, &q.lens, &seq, &q.qual, self.group, binning);
                Event::FromTable(i, coded)
            }
            Job::Alone(i, q) => {
                let coded = alone(&q.lens, &q.seq.bases(), self.params, self.platform);
                Event::Alone(i, coded)
            }
            Job::Trial(t) => {
                if self.novelty.is_high() {
                    t.forget_guess();
                }
                let stopped = t.run(self.params, self.platform);
                // By now more is known of the other blocks.
                if let Some(again) = stopped.filter(|_| self.novelty.is_high()) {
                    self.queue.push(TRIAL, Job::Trial(again));
                }
                return;
            }
            Job::Recode(r) => return r.run(),
        };
        // The same.
        let _ = events.send(event);
    }

    fn parse(&self, text: TextBlock, tried: bool) -> Parsed {
        let plain = self.plain.load(Ordering::Relaxed);
        let size = text.text_len();
        let mut names = text.parse();
        let lens = Arc::new(std::mem::take(&mut names.lens));
        let seq = std::mem::take(&mut names.seq);
        let qual = std::mem::take(&mut names.qual);
        let seq_digest = bases_digest(&lens, &seq);
        if tried {
            self.novelty.look_at(&lens, &seq);
        }
        let mut part = Part::of_lens(Arc::clone(&lens));
        let seq = Arc::new(match plain {
            true => PackedBases::Raw(seq),
            false => PackedBases::new(seq),
        });
        if !plain {
            let mut rest = &qual[..];
            let errors = lens.iter().map(|&l| {
                let (q, r) = rest.split_at(l as usize);
                rest = r;
                fqxv_shortref::expected_errors(q)
            });
            part.errors = errors.collect();
            part.seq = Arc::clone(&seq);
            if tried {
                let limit = seq.len() as u128 * u128::from(self.settings.trial_limit) / 800;
                let limit = usize::try_from(limit).unwrap_or(usize::MAX);
                let (trial, job) = Trial::new(&lens, &seq, limit);
                self.queue.push(TRIAL, Job::Trial(job));
                part.trial = Some(trial);
            }
        }
        Parsed {
            part,
            names,
            quals: Arc::new(Qualities { lens, seq, qual }),
            seq_digest,
            text: size,
            plain,
        }
    }
}

/// A block whose names and qualities are being coded. What it still lacks is `None`.
struct Coding {
    names: Option<(Vec<u8>, u64)>,
    adaptive: Option<(Vec<u8>, u64)>,
    /// `None` inside if the block has no such stream.
    from_table: Option<Option<Vec<u8>>>,
    /// The same.
    alone: Option<Option<Vec<u8>>>,
    seq_digest: u64,
    /// Bytes of it that wait.
    text: usize,
    to: SyncSender<Rest>,
}

impl Coding {
    fn is_done(&self) -> bool {
        self.names.is_some()
            && self.adaptive.is_some()
            && self.from_table.is_some()
            && self.alone.is_some()
    }

    /// What has been coded, unless something is missing.
    fn finish(self) -> Option<(Rest, SyncSender<Rest>)> {
        let ((names, names_digest), (adaptive, qual_digest)) = (self.names?, self.adaptive?);
        let rest = Rest {
            digests: StreamDigests {
                names: names_digest,
                seq: self.seq_digest,
                qual: qual_digest,
            },
            names,
            qual: EitherQuality::new(adaptive, self.from_table?),
            coded: self.alone?,
        };
        Some((rest, self.to))
    }
}

/// The quality table before the first chunk is complete.
enum Fitted {
    /// Being fitted, with the blocks that wait for it.
    Soon(Vec<(usize, Arc<Qualities>)>),
    Known(Option<Arc<QualityTable>>),
}

/// Puts blocks in order again, and into chunks.
struct Gathering<'a> {
    setup: Setup<'a>,
    /// `None` after the last.
    chunks: Option<Sender<Vec<Part>>>,
    /// Parsed before some earlier block was.
    early: BTreeMap<usize, Part>,
    /// Blocks that went into chunks.
    placed: usize,
    chunk: Vec<Part>,
    filling: ChunkSize,
    /// Blocks in the first chunk, once that is known.
    first: Option<usize>,
    fitted: Fitted,
    coding: BTreeMap<usize, Coding>,
    /// Blocks that went by the gate, in order.
    passed: usize,
    gate: TableGate,
    /// Those that went by before it closed.
    held: Vec<(Rest, SyncSender<Rest>)>,
}

/// Gather what comes of the queue into chunks, and see to it that names and qualities are
/// coded. The table is chosen on the first chunk.
pub(super) fn gather_chunks(
    setup: Setup<'_>,
    events: &Receiver<Event>,
    chunks: Sender<Vec<Part>>,
) -> Result<()> {
    let wanted = static_wanted(setup.params, setup.group);
    let mut g = Gathering {
        chunks: Some(chunks),
        early: BTreeMap::new(),
        placed: 0,
        chunk: Vec::new(),
        filling: ChunkSize::empty(setup.settings.first_chunk_spots),
        first: None,
        fitted: match wanted {
            true => Fitted::Soon(Vec::new()),
            false => Fitted::Known(None),
        },
        coding: BTreeMap::new(),
        passed: 0,
        gate: TableGate::new(None, false),
        held: Vec::new(),
        setup,
    };
    let mut blocks = usize::MAX;
    while g.passed < blocks {
        let event = events.recv();
        // Writing failed, then, and that is the error to report.
        if setup.room.is_closed() {
            return Ok(());
        }
        match event.unwrap_or(Event::Lost) {
            Event::Parsed(i, parsed) => g.parsed(i, *parsed),
            Event::Fitted(table) => g.fitted(table?),
            Event::Names(i, coded) => {
                let coded = coded?;
                g.coded(i, |c| c.names = Some(coded));
            }
            Event::Adaptive(i, coded) => {
                let coded = coded?;
                g.coded(i, |c| c.adaptive = Some(coded));
            }
            Event::FromTable(i, coded) => {
                let coded = coded?;
                g.coded(i, |c| c.from_table = Some(coded));
            }
            Event::Alone(i, coded) => {
                let coded = coded?;
                g.coded(i, |c| c.alone = Some(Some(coded)));
            }
            Event::End(n) => blocks = n,
            Event::Lost => return Err(Error::Malformed("block worker terminated")),
        }
        if g.placed == blocks {
            if !g.chunk.is_empty() {
                g.close_chunk();
            }
            g.chunks = None;
        }
        g.pass();
    }
    // Trials may be under way.
    setup.queue.wait_empty();
    Ok(())
}

impl Gathering<'_> {
    fn parsed(&mut self, i: usize, p: Parsed) {
        let queue = self.setup.queue;
        let (to, rest) = sync_channel(1);
        let mut part = p.part;
        part.coming = Some(Mutex::new(rest));
        if i == 0 && matches!(self.fitted, Fitted::Soon(_)) {
            queue.push(PARSE, Job::Fit(Arc::clone(&p.quals)));
        }
        let names = p.names.header_buf.len();
        queue.push(TEXT, Job::Adaptive(i, Arc::clone(&p.quals)));
        queue.push(TEXT, Job::Names(i, p.names));
        if p.plain {
            queue.push(TEXT, Job::Alone(i, Arc::clone(&p.quals)));
        }
        // Without its bases, and what else the text had.
        let text = p.text.min(p.quals.qual.len() + names);
        self.setup.room.change(|s| s.text -= p.text - text);
        let mut coding = Coding {
            names: None,
            adaptive: None,
            from_table: None,
            alone: (!p.plain).then_some(None),
            seq_digest: p.seq_digest,
            text,
            to,
        };
        match &mut self.fitted {
            Fitted::Soon(waiting) => waiting.push((i, p.quals)),
            Fitted::Known(Some(t)) => queue.push(TEXT, Job::FromTable(i, p.quals, Arc::clone(t))),
            Fitted::Known(None) => coding.from_table = Some(None),
        }
        self.coding.insert(i, coding);
        self.early.insert(i, part);
        while let Some(part) = self.early.remove(&self.placed) {
            self.placed += 1;
            let bases = part.lens.iter().map(|&l| u64::from(l)).sum();
            let full = self.filling.add(part.lens.len() / self.setup.group, bases);
            self.chunk.push(part);
            if full {
                self.close_chunk();
            }
        }
    }

    /// Hand over the blocks so far.
    fn close_chunk(&mut self) {
        self.first.get_or_insert(self.placed);
        self.filling = ChunkSize::empty(self.setup.settings.chunk_spots);
        self.setup.room.change(|s| s.chunks += 1);
        // Received unless writing failed, which closes the room.
        if let Some(chunks) = &self.chunks {
            let _ = chunks.send(std::mem::take(&mut self.chunk));
        }
    }

    fn fitted(&mut self, table: Option<QualityTable>) {
        self.gate = TableGate::new(table.as_ref(), self.setup.params.encrypt.is_some());
        let table = table.map(Arc::new);
        let known = Fitted::Known(table.clone());
        if let Fitted::Soon(waiting) = std::mem::replace(&mut self.fitted, known) {
            for (i, quals) in waiting {
                match &table {
                    Some(t) => {
                        let job = Job::FromTable(i, quals, Arc::clone(t));
                        self.setup.queue.push(TEXT, job);
                    }
                    None => self.coded(i, |c| c.from_table = Some(None)),
                }
            }
        }
    }

    /// Something of block `i` has been coded.
    fn coded(&mut self, i: usize, put: impl FnOnce(&mut Coding)) {
        if let Some(c) = self.coding.get_mut(&i) {
            put(c);
            if c.is_done() {
                let text = c.text;
                self.setup.room.change(|s| s.text -= text);
            }
        }
    }

    /// Let the blocks that are coded by the gate, in order.
    fn pass(&mut self) {
        loop {
            if self.first == Some(self.passed) && self.setup.table.get().is_none() {
                self.close_gate();
            }
            let next = self.coding.first_entry();
            let Some(next) = next.filter(|e| *e.key() == self.passed && e.get().is_done()) else {
                return;
            };
            if let Some((mut rest, to)) = next.remove().finish() {
                self.gate.pass(&mut rest.qual);
                if self.setup.table.get().is_some() {
                    // Received unless the chunk is not wanted.
                    let _ = to.send(rest);
                } else {
                    self.held.push((rest, to));
                }
            }
            self.passed += 1;
        }
    }

    /// The first chunk is coded: whether there is a table.
    fn close_gate(&mut self) {
        let kept = self.gate.close();
        let table = match &mut self.fitted {
            Fitted::Known(table) => {
                *table = table.take().filter(|_| kept);
                table.as_deref().cloned()
            }
            Fitted::Soon(_) => None,
        };
        let _ = self.setup.table.set(table);
        for (mut rest, to) in std::mem::take(&mut self.held) {
            self.gate.settle(&mut rest.qual);
            let _ = to.send(rest);
        }
    }
}
