//! Predicting the size of the archive that a set of [`Params`] would write, by writing
//! part of it: what `fqxv compress --estimate` reports.
//!
//! The first reads, up to [`SAMPLE_SPOTS`] spots or [`SAMPLE_BASES`] bases, are
//! compressed into memory with the parameters given, by the code that writes archives.
//! Names and quality cost about the same wherever they are in a file, so their streams
//! are scaled by the size of the whole over that of the sample. The size of the whole is
//! the sample's, times the input's size over what reading the sample took of it.
//!
//! The sequence stream is what does not scale: the more reads there are, the more each
//! repeats the others. Where reads are coded against each other, more reads are looked
//! at without coding them, and [`super::depth`] tells how much of what they hold is new,
//! and from that how much all of the file's reads are likely to.
//!
//! - **Short reads against a shared reference.** The reference stored with the sample
//!   grows as the new content does, from the sample to the file. Each read takes what it
//!   took in the sample, plus the bits that its position takes in a longer reference,
//!   plus [`HIT_BYTES`] for the share of reads that add to the reference in the sample
//!   and are found on it in the file.
//! - **Long reads, grouped and overlapped** ([`Params::group_reads`]). A base that
//!   repeats an earlier one takes what an overlap costs on the platform
//!   ([`overlap_bits`]), and any other what the sample's bases took.
//!
//! An input that fits in the sample is coded whole, and its estimate is exact.
//!
//! What is known to be off:
//!
//! - Where much of a deep file is stored as it is, because its reads are not found on
//!   the reference, the reference grows faster than the new content, and the estimate is
//!   low.
//! - Reads reordered all together (`--order any` or `shuffle` where there is no shared
//!   reference) save more the more there are. That is not modeled.
//! - The sample is the start of the file. Where the reads there are better or worse
//!   than the rest, so is the estimate.
//! - Inputs compressed unevenly put the projected number of reads off.

use super::depth::Sketch;
use super::*;
use std::io::Cursor;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

/// Spots coded at most, and bases. One block at the default level, so what a block's
/// models learn is what they learn in the whole file.
const SAMPLE_SPOTS: usize = 1 << 20;
const SAMPLE_BASES: usize = 160 << 20;
/// Long reads take longer to code.
const SAMPLE_BASES_LONG: usize = 96 << 20;
/// Reads and bases looked at, at most, to tell how deep a file is.
const SKETCH_READS: u64 = 8 << 20;
const SKETCH_BASES: u64 = 1200 << 20;
/// Reads sketched at a time.
const SKETCH_BATCH: usize = 1 << 17;
/// Bytes that a read found on the reference takes beyond one that adds to it.
const HIT_BYTES: f64 = 1.0;
/// Reads shorter than this on average hold few k-mers by which to find their place, and
/// a reference may well not pay for them.
const SHORTEST_TO_PLACE: u64 = 32;

/// An input of [`estimate_compressed`].
pub struct EstimateSource<'a> {
    /// The FASTQ, decompressed.
    pub reader: Box<dyn Read + Send + 'a>,
    /// Size of the whole input before decompression, or `None` if it is not known, as
    /// for a pipe.
    pub bytes: Option<u64>,
    /// How much of it `reader` has taken so far, on the scale of `bytes`.
    pub consumed: Arc<AtomicU64>,
}

impl std::fmt::Debug for EstimateSource<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EstimateSource")
            .field("bytes", &self.bytes)
            .finish_non_exhaustive()
    }
}

/// What [`estimate_compressed`] predicts. The stream sizes and `archive_bytes` are
/// projections unless `exact`.
#[derive(Debug, Clone, Copy, Default)]
pub struct Projection {
    /// Reads coded.
    pub sample_reads: u64,
    /// Bases in them.
    pub sample_bases: u64,
    /// Reads of the whole input, projected.
    pub reads: u64,
    /// Bases of the whole input, projected.
    pub bases: u64,
    /// Uncompressed, `+`-normalized FASTQ bytes of the whole input, projected.
    pub raw_bytes: u64,
    /// The names stream.
    pub names_bytes: u64,
    /// The sequence stream, with the shared reference.
    pub seq_bytes: u64,
    /// The quality stream, with its table.
    pub qual_bytes: u64,
    /// The archive.
    pub archive_bytes: u64,
    /// All of the input was coded: the sizes are those of the archive.
    pub exact: bool,
    /// The sizes are of the whole input. `false` if its size is not known and it did
    /// not fit in the sample: they are of the sample then.
    pub whole: bool,
    /// Platform that the archive would record.
    pub platform: Platform,
}

/// One input as it is read.
struct Input<'a> {
    fq: BufReader<Box<dyn Read + Send + 'a>>,
    bytes: Option<u64>,
    consumed: Arc<AtomicU64>,
    /// The reads to be coded, as text.
    sample: Vec<u8>,
    reads: u64,
    bases: u64,
    text: u64,
    done: bool,
}

/// Predict the size of the archive that compressing `sources` with `params` would
/// write. `interleaved` is the reads per spot of a single input, as for
/// [`compress_interleaved`]; `None` detects it.
///
/// See the module documentation for the method and its limits.
///
/// # Errors
/// If an input is not FASTQ, or compression of the sample fails.
pub fn estimate_compressed(
    sources: Vec<EstimateSource<'_>>,
    interleaved: Option<u8>,
    params: Params,
) -> Result<Projection> {
    estimate_within(sources, interleaved, params, Limits::default())
}

/// [`estimate_compressed`] with a sample of at most `spots` spots, rounded up to a
/// multiple of 12 for a single input. For the Python bindings, which let the caller ask
/// for less.
///
/// # Errors
/// As [`estimate_compressed`].
#[doc(hidden)]
pub fn estimate_compressed_sampled(
    sources: Vec<EstimateSource<'_>>,
    interleaved: Option<u8>,
    params: Params,
    spots: usize,
) -> Result<Projection> {
    let limits = Limits {
        sample_spots: spots.clamp(1, SAMPLE_SPOTS),
        ..Limits::default()
    };
    estimate_within(sources, interleaved, params, limits)
}

/// How much is read. Tests make it little.
#[derive(Debug, Clone, Copy)]
struct Limits {
    sample_spots: usize,
    sketch_reads: u64,
    batch: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            sample_spots: SAMPLE_SPOTS,
            sketch_reads: SKETCH_READS,
            batch: SKETCH_BATCH,
        }
    }
}

fn estimate_within(
    sources: Vec<EstimateSource<'_>>,
    interleaved: Option<u8>,
    mut params: Params,
    limits: Limits,
) -> Result<Projection> {
    if sources.is_empty() {
        return Err(Error::Malformed("no input readers"));
    }
    let mut inputs: Vec<Input<'_>> = sources
        .into_iter()
        .map(|s| Input {
            fq: BufReader::with_capacity(1 << 20, s.reader),
            bytes: s.bytes,
            consumed: s.consumed,
            sample: Vec::new(),
            reads: 0,
            bases: 0,
            text: 0,
            done: false,
        })
        .collect();
    let files = inputs.len();
    // Reads of one input are dealt to spots by `group`; only the cuts need it.
    let group = if files > 1 {
        1
    } else {
        usize::from(interleaved.unwrap_or(1).max(1))
    };
    // Sealing adds a few bytes a block, and hides the sizes of the streams.
    params.encrypt = None;
    let sketches = params.shared_reference.is_some();
    let params_group_reads = params.group_reads;

    let mut sketch = Sketch::default();
    let (mut lens, mut seqs) = (Vec::new(), Vec::new());
    let (mut header, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    let (mut spots, mut reads, mut bases) = (0usize, 0u64, 0u64);
    let mut coding = true;
    // The sketch's marks at the end of the sample.
    let mut sampled = 0;
    'spots: loop {
        for i in 0..files {
            for _ in 0..group {
                let input = &mut inputs[i];
                let got = read_raw_record(&mut input.fq, &mut header, &mut seq, &mut qual)
                    .map_err(|e| e.at_read(i, input.reads + 1))?;
                if !got {
                    input.done = true;
                    // The others have to end here too.
                    if i == 0 {
                        for other in &mut inputs[1..] {
                            let more =
                                read_raw_record(&mut other.fq, &mut header, &mut seq, &mut qual);
                            if more? {
                                return Err(Error::UnequalInputs { shortest: 0, reads });
                            }
                        }
                    }
                    break 'spots;
                }
                input.reads += 1;
                input.bases += seq.len() as u64;
                input.text += (header.len() + seq.len() + qual.len() + RECORD_FRAMING) as u64;
                reads += 1;
                bases += seq.len() as u64;
                if coding {
                    for part in [&b"@"[..], &header, b"\n", &seq, b"\n+\n", &qual, b"\n"] {
                        input.sample.extend_from_slice(part);
                    }
                }
                if sketches {
                    lens.push(seq.len() as u32);
                    seqs.extend_from_slice(&seq);
                }
            }
        }
        spots += 1;
        let long = bases / reads > REORDER_MAX_MEAN_LEN;
        let cap = if long {
            SAMPLE_BASES_LONG
        } else {
            SAMPLE_BASES
        };
        // A single input may hold spots of up to four reads, not yet detected, and the
        // sample has to hold whole ones.
        let cut = files > 1 || group > 1 || spots % 12 == 0;
        let full = coding && cut && (spots >= limits.sample_spots || bases >= cap as u64);
        if full || lens.len() >= limits.batch {
            sketch.add(&lens, &seqs);
            lens.clear();
            seqs.clear();
        }
        if full {
            coding = false;
            sampled = sketch.batches();
            if !sketches {
                break;
            }
        }
        if !coding && (reads >= limits.sketch_reads || bases >= SKETCH_BASES) {
            break;
        }
    }
    if !lens.is_empty() {
        sketch.add(&lens, &seqs);
    }
    if coding {
        sampled = sketch.batches();
    }

    sketch.finish();

    // The sample, coded as the whole would be.
    let sample_reads: u64 = inputs
        .iter()
        .map(|i| memchr::memchr_iter(b'\n', &i.sample).count() as u64 / 4)
        .sum();
    let exact = inputs.iter().any(|i| i.done) && sample_reads == reads;
    if !exact
        && bases / reads.max(1) >= SHORTEST_TO_PLACE
        && let Some(s) = &mut params.shared_reference
    {
        // A part of a file repeats itself less than all of it, so what pays for the
        // file may not pay for the sample.
        s.always = true;
    }
    let mut archive = Vec::new();
    {
        let mut readers: Vec<Box<dyn Read + Send + '_>> = inputs
            .iter()
            .map(|i| Box::new(&i.sample[..]) as Box<dyn Read + Send + '_>)
            .collect();
        match (files, interleaved) {
            (1, None) => compress_auto(readers.remove(0), &mut archive, params)?,
            (1, Some(g)) => compress_interleaved(readers.remove(0), &mut archive, params, g)?,
            _ => compress_multi(readers, &mut archive, params)?,
        };
    }
    let info = inspect(Cursor::new(&archive[..]))?;
    let sample_bases = inputs.iter().map(|i| sequence_bases(&i.sample)).sum();

    let mut out = Projection {
        sample_reads,
        sample_bases,
        reads,
        bases,
        raw_bytes: inputs.iter().map(|i| i.text).sum(),
        names_bytes: info.names_bytes,
        seq_bytes: info.seq_bytes,
        qual_bytes: info.qual_bytes,
        archive_bytes: archive.len() as u64,
        exact,
        whole: true,
        platform: info.platform,
    };
    // No reads, no archive to speak of.
    if reads == 0 {
        out.archive_bytes = 0;
    }
    if exact {
        return Ok(out);
    }

    // How many times what was read goes into the whole.
    let (mut all_reads, mut all_bases, mut all_text) = (0f64, 0f64, 0f64);
    for i in &inputs {
        // Less the share of it that is still waiting to be parsed.
        let parsed = i.text as f64 / (i.text + i.fq.buffer().len() as u64).max(1) as f64;
        let taken = i.consumed.load(Ordering::Relaxed) as f64 * parsed;
        let times = match i.bytes {
            // An input cut short by another is at its end as far as they go.
            _ if inputs.iter().any(|i| i.done) => 1.0,
            Some(bytes) if taken > 0.0 => (bytes as f64 / taken).max(1.0),
            _ => {
                out.whole = false;
                out.reads = sample_reads;
                out.bases = sample_bases;
                out.raw_bytes = inputs.iter().map(|i| i.sample.len() as u64).sum();
                return Ok(out);
            }
        };
        all_reads += i.reads as f64 * times;
        all_bases += i.bases as f64 * times;
        all_text += i.text as f64 * times;
    }
    out.reads = all_reads as u64;
    out.bases = all_bases as u64;
    out.raw_bytes = all_text as u64;
    let times = all_bases / sample_bases.max(1) as f64;

    let fixed =
        (archive.len() as u64).saturating_sub(info.names_bytes + info.seq_bytes + info.qual_bytes);
    let scale = |b: u64| (b as f64 * times) as u64;
    out.names_bytes = scale(info.names_bytes);
    // The quality table is stored once.
    out.qual_bytes = scale(info.qual_bytes - info.quality_table_bytes) + info.quality_table_bytes;
    out.seq_bytes = scale(info.seq_bytes);
    if info.shared_reference && sampled > 0 {
        // What is stored of the reference grows as the content of the reads does, and
        // what is stored of each read, by the bits that its position takes in a longer
        // reference.
        let then = sketch.mark(sampled - 1);
        let now = sketch.new_bases(all_bases);
        let growth = (now / (then.new.max(1) as f64)).max(1.0);
        let reference = info.reference_bytes as f64 * growth;
        // More of the reads are found on the reference in the whole file than in the
        // sample, and each of those takes a position and its differences.
        let share = |new: f64, of: u64| new / of.max(1) as f64;
        let found = (share(then.new as f64, then.bases) - share(now, out.bases)).max(0.0);
        let per_read = (info.seq_bytes - info.reference_bytes) as f64 / sample_reads as f64
            + growth.log2() / 8.0
            + HIT_BYTES * found;
        out.seq_bytes = (reference + per_read * all_reads) as u64;
    }
    let long = sample_bases / sample_reads.max(1) > REORDER_MAX_MEAN_LEN;
    if long && params_group_reads && sampled > 0 {
        // Overlapping long reads are coded against each other, so the share of bases
        // that repeat earlier ones counts here too. Those cost about what an overlap
        // does, and the rest what the sample's bases do.
        let then = sketch.mark(sampled - 1);
        let n_then = then.new as f64 / then.bases.max(1) as f64;
        let n_now = (sketch.new_bases(all_bases) / all_bases).min(n_then);
        let repeat = overlap_bits(info.platform) / 8.0;
        let per_base = info.seq_bytes as f64 / sample_bases.max(1) as f64;
        if per_base > repeat && n_then > 0.0 {
            let per_base = repeat + (per_base - repeat) * n_now / n_then;
            out.seq_bytes = (per_base * all_bases) as u64;
        }
    }
    out.archive_bytes = out.names_bytes + out.seq_bytes + out.qual_bytes + fixed;
    Ok(out)
}

/// Bases of the reads in FASTQ text of four lines a record.
fn sequence_bases(text: &[u8]) -> u64 {
    let lines = text.split(|&b| b == b'\n');
    lines.skip(1).step_by(4).map(|l| l.len() as u64).sum()
}

/// Bits that a base of a long read takes where it repeats an earlier read: what is left
/// of the edits and of placing them, which goes by the platform's error rate.
fn overlap_bits(platform: Platform) -> f64 {
    match platform {
        Platform::PacBio => 0.07,
        Platform::Nanopore => 0.28,
        _ => 0.20,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `n` reads of 100 bases from a genome of `genome` bases, one in eight with an
    /// error.
    fn reads(n: usize, genome: usize) -> Vec<u8> {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let bases: Vec<u8> = (0..genome)
            .map(|_| b"ACGT"[(next() >> 33) as usize & 3])
            .collect();
        let mut out = Vec::new();
        for i in 0..n {
            let at = next() as usize % (genome - 100);
            let mut seq = bases[at..at + 100].to_vec();
            if next() % 8 == 0 {
                seq[next() as usize % 100] = b'N';
            }
            let qual: Vec<u8> = (0..100).map(|_| b"FF:,"[next() as usize % 4]).collect();
            out.extend_from_slice(format!("@r.{i}\n").as_bytes());
            out.extend_from_slice(&seq);
            out.extend_from_slice(b"\n+\n");
            out.extend_from_slice(&qual);
            out.push(b'\n');
        }
        out
    }

    fn params() -> Params {
        Params {
            shared_reference: Some(SharedReference::default()),
            static_quality: true,
            ..Params::for_level(9)
        }
    }

    fn source(text: &[u8], sized: bool) -> EstimateSource<'_> {
        let consumed = Arc::new(AtomicU64::new(0));
        struct Count<'a>(&'a [u8], Arc<AtomicU64>);
        impl Read for Count<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let n = self.0.read(buf)?;
                self.1.fetch_add(n as u64, Ordering::Relaxed);
                Ok(n)
            }
        }
        EstimateSource {
            reader: Box::new(Count(text, Arc::clone(&consumed))),
            bytes: sized.then_some(text.len() as u64),
            consumed,
        }
    }

    fn written(text: &[u8], params: Params) -> u64 {
        let mut out = Vec::new();
        compress_auto(text, &mut out, params).unwrap();
        out.len() as u64
    }

    const FEW: Limits = Limits {
        sample_spots: 6000,
        sketch_reads: 24_000,
        batch: 1000,
    };

    #[test]
    fn whole_input_is_exact() {
        let text = reads(2000, 20_000);
        let est = estimate_compressed(vec![source(&text, true)], None, params()).unwrap();
        assert!(est.exact && est.whole);
        assert_eq!(est.reads, 2000);
        assert_eq!(est.archive_bytes, written(&text, params()));
    }

    #[test]
    fn part_of_an_input_is_projected() {
        let text = reads(60_000, 200_000);
        // Without a shared reference the sample has to be a block, as it is for
        // `--fast`.
        let plain = Params {
            block_reads: FEW.sample_spots,
            ..Params::for_level(5)
        };
        for params in [params(), plain] {
            let est =
                estimate_within(vec![source(&text, true)], None, params.clone(), FEW).unwrap();
            assert!(!est.exact && est.whole);
            assert!((55_000..65_000).contains(&est.reads), "{}", est.reads);
            let real = written(&text, params) as f64;
            let off = est.archive_bytes as f64 / real - 1.0;
            assert!(off.abs() < 0.2, "off by {off:.3}");
        }
    }

    #[test]
    fn unknown_length_gives_the_sample() {
        let text = reads(60_000, 200_000);
        let est = estimate_within(vec![source(&text, false)], None, params(), FEW).unwrap();
        assert!(!est.whole);
        assert_eq!(est.reads, est.sample_reads);
        assert!(est.raw_bytes < text.len() as u64 / 5);
    }

    #[test]
    fn unequal_mates_are_refused() {
        let (long, short) = (reads(200, 5000), reads(100, 5000));
        for pair in [[&long, &short], [&short, &long]] {
            let sources = pair.iter().map(|t| source(t, true)).collect();
            assert!(estimate_compressed(sources, None, params()).is_err());
        }
    }

    #[test]
    fn empty_input_has_no_reads() {
        let est = estimate_compressed(vec![source(b"", true)], None, params()).unwrap();
        assert_eq!((est.reads, est.archive_bytes), (0, 0));
    }

    #[test]
    fn the_same_on_any_number_of_threads() {
        let text = reads(60_000, 200_000);
        let run = |threads| {
            let params = Params {
                threads,
                ..params()
            };
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
            let est = pool
                .build()
                .unwrap()
                .install(|| estimate_within(vec![source(&text, true)], None, params, FEW).unwrap());
            (est.archive_bytes, est.seq_bytes, est.reads)
        };
        assert_eq!(run(1), run(4));
    }
}
