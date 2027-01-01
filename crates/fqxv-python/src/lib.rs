//! Read-only Python bindings for the `fqxv` FASTQ archiver.
//!
//! Exposes: a streaming record iterator ([`open`] → [`Reader`]), optionally
//! stream-selective (`streams=` — decode only names/sequence/quality subsets,
//! skipping the rest); whole-archive convenience ([`decompress_to_path`],
//! [`decompress_to_bytes`] — both take `fasta=True` for quality-skipping FASTA
//! output — [`inspect`], [`estimate`], [`verify`]); column projection / random
//! access over the footer
//! index ([`open_index`], [`read_names`], [`read_sequences`], [`read_qualities`],
//! [`read_block`]); and the IO-free primitives the `fqxv.remote` module drives
//! over HTTP range requests ([`parse_index_suffix`], `decode_*_bytes`,
//! [`PySequenceReader`]).
//!
//! Every entry point accepts a filesystem path (`str` / `os.PathLike`) or
//! in-memory `bytes`; the streaming ones additionally accept any file-like object
//! with `.read()`, since they never seek.
#![allow(missing_docs)] // PyO3 glue; the user-facing docs are docs/python/index.md.

use std::fs::File;
use std::io::{self, Cursor, Read, Seek, SeekFrom};
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::time::{Duration, Instant};

use flate2::read::MultiGzDecoder;
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyIOError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyList, PyTuple};

use fqxv_core::{
    Index, Params, Platform, QualityBinning, QualityTable, SequenceReader, Stream, StreamSelection,
    SuffixParse, decode_names, decode_quality, decode_quality_with_lens, decode_quality_with_seq,
    decode_quality_with_table, decode_read_order, decode_sequence, quality_needs_matches,
    quality_needs_sequence, quality_needs_table,
};

/// Map a stream name (`"names"`, `"sequence"`, `"quality"`, plus the obvious
/// abbreviations) onto a [`Stream`]. The Python remote client passes these strings
/// so the projection primitives read the same as `read_names` / `read_sequences`.
fn stream_of(name: &str) -> PyResult<Stream> {
    Ok(match name {
        "names" | "name" => Stream::Names,
        "sequence" | "seq" => Stream::Sequence,
        "quality" | "qual" => Stream::Quality,
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown stream {other:?}; expected 'names', 'sequence', or 'quality'"
            )));
        }
    })
}

/// Parse the `streams=` argument onto a [`StreamSelection`]: one stream name
/// (the same names [`stream_of`] accepts) or an iterable of them, selecting the
/// union. An empty iterable selects nothing — every record field comes back
/// empty, which counts reads without decoding any
/// stream. `str` is handled before iteration so a bare `"seq"` means one
/// stream, not the three characters `'s'`, `'e'`, `'q'`.
fn selection_of(obj: &Bound<'_, PyAny>) -> PyResult<StreamSelection> {
    let mut sel = StreamSelection::NONE;
    let mut select = |name: &str| -> PyResult<()> {
        match stream_of(name)? {
            Stream::Names => sel.names = true,
            Stream::Sequence => sel.sequence = true,
            Stream::Quality => sel.quality = true,
        }
        Ok(())
    };
    if let Ok(name) = obj.extract::<String>() {
        select(&name)?;
        return Ok(sel);
    }
    let iter = obj.try_iter().map_err(|_| {
        PyTypeError::new_err(
            "streams must be None, a stream name, or an iterable of stream names \
             ('names', 'sequence', 'quality')",
        )
    })?;
    for item in iter {
        let name: String = item?.extract().map_err(|_| {
            PyTypeError::new_err(
                "streams items must be str stream names ('names', 'sequence', 'quality')",
            )
        })?;
        select(&name)?;
    }
    Ok(sel)
}

create_exception!(
    fqxv,
    FqxvError,
    PyException,
    "Base error for fqxv archive failures."
);

/// Map an [`fqxv_core::Error`] onto a Python exception. I/O failures become
/// `OSError`; everything else becomes `fqxv.FqxvError`. The enum is
/// `#[non_exhaustive]`, hence the catch-all.
fn map_err(e: fqxv_core::Error) -> PyErr {
    match e {
        fqxv_core::Error::Io(io) => PyIOError::new_err(io.to_string()),
        other => FqxvError::new_err(other.to_string()),
    }
}

/// A concrete seekable reader over either an in-memory buffer or a file, so the
/// generic decode helpers monomorphize once instead of over a trait object.
enum SeekReader {
    Bytes(Cursor<Vec<u8>>),
    File(File),
}

impl Read for SeekReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            SeekReader::Bytes(c) => c.read(buf),
            SeekReader::File(f) => f.read(buf),
        }
    }
}

impl Seek for SeekReader {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        match self {
            SeekReader::Bytes(c) => c.seek(pos),
            SeekReader::File(f) => f.seek(pos),
        }
    }
}

/// Accept a Python `str` (UTF-8-encoded) or `bytes` (used as-is) as a passphrase
/// — the same source-dependent encoding rule the CLI uses (a `str` source is
/// UTF-8, raw bytes are used verbatim), so a passphrase typed as a Python `str`
/// derives the same key as the same text typed at a CLI prompt or set via
/// `FQXV_PASSWORD`.
fn password_bytes(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Option<Vec<u8>>> {
    let Some(obj) = obj else {
        return Ok(None);
    };
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(Some(b.as_bytes().to_vec()));
    }
    if let Ok(s) = obj.extract::<String>() {
        return Ok(Some(s.into_bytes()));
    }
    Err(PyTypeError::new_err("password must be str or bytes"))
}

/// Open a Python `source` (`bytes`, `str`, or `os.PathLike`) as a seekable reader.
fn open_source(obj: &Bound<'_, PyAny>) -> PyResult<SeekReader> {
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(SeekReader::Bytes(Cursor::new(b.as_bytes().to_vec())));
    }
    let path: PathBuf = obj
        .extract()
        .map_err(|_| PyTypeError::new_err("source must be bytes, a str path, or an os.PathLike"))?;
    let file =
        File::open(&path).map_err(|e| PyIOError::new_err(format!("{}: {e}", path.display())))?;
    Ok(SeekReader::File(file))
}

/// A `Read` over a Python file-like object (anything with `.read(n) -> bytes`), so
/// the streaming decoder can pull an archive straight from an HTTP response — an
/// `http.client`/`urllib` reader, or `fqxv.remote.stream` — without buffering the
/// whole file. The decode runs under `py.detach`, so each read re-acquires the GIL
/// via `Python::attach`.
struct PyReadable {
    obj: Py<PyAny>,
    /// Bytes a `read()` returned beyond the request; drained before the next call.
    /// Well-behaved objects never overfill, but this keeps the `Read` contract if
    /// one does.
    leftover: Vec<u8>,
}

impl Read for PyReadable {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if !self.leftover.is_empty() {
            let n = self.leftover.len().min(buf.len());
            buf[..n].copy_from_slice(&self.leftover[..n]);
            self.leftover.drain(..n);
            return Ok(n);
        }
        if buf.is_empty() {
            return Ok(0);
        }
        Python::attach(|py| {
            let res = self
                .obj
                .call_method1(py, "read", (buf.len(),))
                .map_err(|e| io::Error::other(e.to_string()))?;
            let bound = res.bind(py);
            let data: Vec<u8> = match bound.cast::<PyBytes>() {
                Ok(b) => b.as_bytes().to_vec(),
                Err(_) => bound
                    .extract::<Vec<u8>>()
                    .map_err(|_| io::Error::other("file-like .read() must return bytes"))?,
            };
            let n = data.len().min(buf.len());
            buf[..n].copy_from_slice(&data[..n]);
            if data.len() > n {
                self.leftover.extend_from_slice(&data[n..]);
            }
            Ok(n)
        })
    }
}

/// Open a Python `source` for a **streaming** (forward-only) decode: `bytes`, a
/// `str` / `os.PathLike` path, or a file-like object with `.read()` (e.g. an
/// `http.client.HTTPResponse`). Unlike [`open_source`] this yields no `Seek`, so
/// it suits only the streaming entry points (`open`, `decompress_*`); the
/// index/projection paths still need a seekable source.
fn open_read_source(obj: &Bound<'_, PyAny>) -> PyResult<Box<dyn Read + Send>> {
    if let Ok(b) = obj.cast::<PyBytes>() {
        return Ok(Box::new(Cursor::new(b.as_bytes().to_vec())));
    }
    if let Ok(path) = obj.extract::<PathBuf>() {
        let file = File::open(&path)
            .map_err(|e| PyIOError::new_err(format!("{}: {e}", path.display())))?;
        return Ok(Box::new(file));
    }
    if obj.hasattr("read")? {
        return Ok(Box::new(PyReadable {
            obj: obj.clone().unbind(),
            leftover: Vec::new(),
        }));
    }
    Err(PyTypeError::new_err(
        "source must be bytes, a str/os.PathLike path, or a file-like object with .read()",
    ))
}

/// One decoded FASTQ record. `name` excludes the leading `@`; `sequence` and
/// `quality` are raw bytes with no line endings.
#[pyclass(name = "Record", frozen)]
struct PyRecord {
    inner: fqxv_core::Record,
}

#[pymethods]
impl PyRecord {
    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.inner.name)
    }
    #[getter]
    fn sequence<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.inner.seq)
    }
    #[getter]
    fn quality<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.inner.qual)
    }
    fn __len__(&self) -> usize {
        self.inner.seq.len()
    }
    fn __repr__(&self) -> String {
        format!(
            "Record(name={:?}, len={})",
            String::from_utf8_lossy(&self.inner.name),
            self.inner.seq.len()
        )
    }
}

/// A streaming iterator over an archive's records, in original file order.
/// Handles every layout, including globally-reordered archives.
///
/// `unsendable`: the reader owns a channel `Receiver` (`!Sync`), so the object is
/// pinned to the thread that created it — the natural usage for an iterator.
#[pyclass(name = "Reader", unsendable)]
struct PyReader {
    inner: fqxv_core::RecordReader,
    /// The error that cut a batch short, raised by the call after it so that the
    /// records before it are not lost.
    failed: Option<fqxv_core::Error>,
}

#[pymethods]
impl PyReader {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(mut slf: PyRefMut<'_, Self>) -> PyResult<Option<PyRecord>> {
        let py = slf.py();
        if let Some(e) = slf.failed.take() {
            return Err(map_err(e));
        }
        // Release the GIL while blocking on the decode thread's channel. The
        // outstanding PyRefMut guard still blocks any concurrent borrow of this
        // Reader, so the &mut stays exclusive.
        let inner = &mut slf.inner;
        match py.detach(move || inner.next()) {
            None => Ok(None),
            Some(Ok(rec)) => Ok(Some(PyRecord { inner: rec })),
            Some(Err(e)) => Err(map_err(e)),
        }
    }

    /// The next `n` records as a list, shorter only at the end of the archive, where it
    /// is empty. The same records as `n` calls of `next()`, but the GIL is released
    /// once for all of them. If decoding fails partway, the records before the failure
    /// are returned and the next call raises.
    fn read_batch(&mut self, py: Python<'_>, n: usize) -> PyResult<Vec<PyRecord>> {
        if n == 0 {
            return Err(PyValueError::new_err("n must be at least 1"));
        }
        if let Some(e) = self.failed.take() {
            return Err(map_err(e));
        }
        let inner = &mut self.inner;
        let (batch, failed) = py.detach(move || {
            let mut batch = Vec::new();
            while batch.len() < n {
                match inner.next() {
                    None => break,
                    Some(Ok(rec)) => batch.push(PyRecord { inner: rec }),
                    Some(Err(e)) => return (batch, Some(e)),
                }
            }
            (batch, None)
        });
        match failed {
            Some(e) if batch.is_empty() => Err(map_err(e)),
            failed => {
                self.failed = failed;
                Ok(batch)
            }
        }
    }

    fn __enter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    #[pyo3(signature = (*_args))]
    fn __exit__(&self, _args: &Bound<'_, PyAny>) -> bool {
        false
    }
}

/// Metadata about an archive, from its header and footer index (no payload decode).
#[pyclass(name = "Info")]
struct PyInfo {
    inner: fqxv_core::Info,
}

#[pymethods]
impl PyInfo {
    #[getter]
    fn reads(&self) -> u64 {
        self.inner.reads
    }
    #[getter]
    fn blocks(&self) -> u64 {
        self.inner.blocks
    }
    #[getter]
    fn group_size(&self) -> u8 {
        self.inner.group_size
    }
    #[getter]
    fn reordered(&self) -> bool {
        self.inner.reordered
    }
    #[getter]
    fn keep_order(&self) -> bool {
        self.inner.keep_order
    }
    #[getter]
    fn regenerated_names(&self) -> bool {
        self.inner.regenerated_names
    }
    #[getter]
    fn plus_normalized(&self) -> bool {
        self.inner.plus_normalized
    }
    #[getter]
    fn format_version(&self) -> u16 {
        self.inner.format_version
    }
    #[getter]
    fn seq_order(&self) -> u8 {
        self.inner.seq_order
    }
    #[getter]
    fn quality_binning(&self) -> u8 {
        self.inner.quality_binning
    }
    #[getter]
    fn names_bytes(&self) -> u64 {
        self.inner.names_bytes
    }
    #[getter]
    fn sequence_bytes(&self) -> u64 {
        self.inner.seq_bytes
    }
    #[getter]
    fn quality_bytes(&self) -> u64 {
        self.inner.qual_bytes
    }
    #[getter]
    fn platform(&self) -> &'static str {
        self.inner.platform.label()
    }
    #[getter]
    fn whole_file_crc(&self) -> Option<u32> {
        self.inner.whole_file_crc
    }
    /// Original per-slot labels for the interleaved members (`["R1", "R2"]`,
    /// `["2", "4"]`, …), or empty when the archive recorded none. This is what
    /// `--mate-style auto` restores on split, so without it a Python caller has no
    /// way to see which slot each member came from.
    #[getter]
    fn member_labels(&self) -> Vec<String> {
        self.inner.member_labels.clone()
    }
    /// The header's `required_features` word — capability bits a reader must
    /// understand to decode the archive at all.
    #[getter]
    fn required_features(&self) -> u64 {
        self.inner.required_features
    }
    /// Whether row groups hold overlapping reads instead of consecutive ones (long
    /// reads, by the CLI's default). Decoding still restores the original order.
    #[getter]
    fn grouped(&self) -> bool {
        self.inner.grouped
    }
    /// Whether the archive is encrypted. Readable without a passphrase.
    #[getter]
    fn encrypted(&self) -> bool {
        self.inner.encrypted
    }
    /// Total on-disk ciphertext bytes across all blocks. `0` and meaningless for
    /// an unencrypted archive; `names_bytes`/`sequence_bytes`/`quality_bytes`
    /// stay `0` for an encrypted one (whole-block encryption means the
    /// per-stream split can't be known without decrypting every block).
    #[getter]
    fn encrypted_bytes(&self) -> u64 {
        self.inner.encrypted_bytes
    }
    /// Whether the archive has a quality table, which its quality streams may be
    /// coded from.
    #[getter]
    fn static_quality(&self) -> bool {
        self.inner.static_quality
    }
    /// Bytes the quality table takes, both copies. Counted in `quality_bytes`.
    #[getter]
    fn quality_table_bytes(&self) -> u64 {
        self.inner.quality_table_bytes
    }
    /// Row groups whose quality is coded from the table.
    #[getter]
    fn static_quality_blocks(&self) -> u64 {
        self.inner.static_quality_blocks
    }
    fn __repr__(&self) -> String {
        // `format_version` is packed `(major << 8) | minor`; show it as `major.minor`.
        let v = self.inner.format_version;
        format!(
            "Info(reads={}, blocks={}, format={}.{}, platform={:?})",
            self.inner.reads,
            self.inner.blocks,
            v >> 8,
            v & 0xff,
            self.inner.platform.label(),
        )
    }
}

/// On-disk location of one row group.
#[pyclass(name = "GroupLoc", frozen)]
struct PyGroupLoc {
    #[pyo3(get)]
    block_offset: u64,
    #[pyo3(get)]
    read_count: u32,
}

/// A parsed footer row-group index (plain layout only). Wraps the core
/// [`fqxv_core::Index`] so it can hand out per-stream byte ranges and CRCs — the
/// primitives a remote client uses to fetch and verify one column with `Range`
/// requests (see `fqxv.remote`).
#[pyclass(name = "Index")]
struct PyIndex {
    inner: Index,
}

#[pymethods]
impl PyIndex {
    #[getter]
    fn total_reads(&self) -> u64 {
        self.inner.total_reads()
    }
    #[getter]
    fn whole_file_crc(&self) -> u32 {
        self.inner.whole_file_crc()
    }
    #[getter]
    fn num_groups(&self) -> usize {
        self.inner.groups().len()
    }
    fn groups(&self, py: Python<'_>) -> PyResult<Vec<Py<PyGroupLoc>>> {
        self.inner
            .groups()
            .iter()
            .map(|g| {
                Py::new(
                    py,
                    PyGroupLoc {
                        block_offset: g.block_offset,
                        read_count: g.read_count,
                    },
                )
            })
            .collect()
    }

    /// The `[start, end)` byte range of `stream` in row group `group` — issue one
    /// `Range: bytes=start-(end-1)` GET for it, then [`PyIndex::verify_stream`] and
    /// the matching `decode_*_bytes`.
    fn stream_range(&self, group: usize, stream: &str) -> PyResult<(u64, u64)> {
        let s = stream_of(stream)?;
        let loc = self
            .inner
            .groups()
            .get(group)
            .ok_or_else(|| FqxvError::new_err("row-group index out of range"))?;
        let r = loc.stream_range(s);
        Ok((r.start, r.end))
    }

    /// The footer's CRC-32C for `stream` in `group` (a fetched column checks
    /// against this — the block content digests cover the *decoded* streams and so
    /// cannot verify a projected fetch of *coded* bytes).
    fn stream_crc(&self, group: usize, stream: &str) -> PyResult<u32> {
        let s = stream_of(stream)?;
        let loc = self
            .inner
            .groups()
            .get(group)
            .ok_or_else(|| FqxvError::new_err("row-group index out of range"))?;
        Ok(loc.stream_crc(s))
    }

    /// Verify a fetched coded stream against the index's CRC-32C, raising
    /// `fqxv.FqxvError` if it was corrupted in transit or storage.
    fn verify_stream(&self, group: usize, stream: &str, coded: &[u8]) -> PyResult<()> {
        let s = stream_of(stream)?;
        self.inner.verify_stream(group, s, coded).map_err(map_err)
    }

    /// `(start, end)` of the read-order frame, or `None` when reads are stored in
    /// their original order. See `decode_read_order_bytes`.
    fn read_order_range(&self) -> Option<(u64, u64)> {
        self.inner.read_order_range().map(|r| (r.start, r.end))
    }

    /// Whether sequence is coded against a reference stored between the row groups, so
    /// that decoding it takes a `SequenceReader`.
    #[getter]
    fn needs_reference(&self) -> bool {
        self.inner.needs_reference()
    }

    /// Verify the bytes fetched for `read_order_range`, raising on corruption.
    fn verify_read_order(&self, coded: &[u8]) -> PyResult<()> {
        self.inner.verify_read_order(coded).map_err(map_err)
    }

    /// `(start, end)` of each of the two copies of the quality table, or `None`
    /// when the archive has none. Fetch the first, check it with
    /// `verify_quality_table`, and fall back to the second if that raises. See
    /// `decode_qualities_with_table`.
    fn quality_table_ranges(&self) -> Option<Vec<(u64, u64)>> {
        let ranges = self.inner.quality_table_ranges()?;
        Some(ranges.iter().map(|r| (r.start, r.end)).collect())
    }

    /// Verify the bytes fetched for either of `quality_table_ranges`, raising on
    /// corruption, and on an archive that has no quality table.
    fn verify_quality_table(&self, table: &[u8]) -> PyResult<()> {
        self.inner.verify_quality_table(table).map_err(map_err)
    }

    /// Decode a fetched **quality** column that is coded from the archive's quality
    /// table (`quality_needs_table_bytes`). `sequences` are the same row group's reads,
    /// from `decode_sequences_bytes` or, with `needs_reference`, from
    /// `SequenceReader.sequences`, and `table` the bytes of one of
    /// `quality_table_ranges`, which are verified here too.
    ///
    /// An index from `open_index` knows the archive's reads per spot and refuses a
    /// column that names another number. One from `index_from_suffix` has not read
    /// the header and cannot make that check. A column for which
    /// `quality_needs_matches_bytes` is true is refused: that is for
    /// `SequenceReader.qualities`.
    fn decode_qualities_with_table<'py>(
        &self,
        py: Python<'py>,
        coded: &[u8],
        sequences: Vec<Bound<'py, PyBytes>>,
        table: &[u8],
    ) -> PyResult<Vec<Bound<'py, PyBytes>>> {
        let table = self.inner.decode_quality_table(table).map_err(map_err)?;
        let mut lens = Vec::with_capacity(sequences.len());
        let mut bases = Vec::new();
        for s in &sequences {
            lens.push(s.as_bytes().len() as u32);
            bases.extend_from_slice(s.as_bytes());
        }
        let (lens, qual) =
            decode_quality_with_table(coded, &lens, &bases, &table).map_err(map_err)?;
        let mut out = Vec::new();
        slice_reads(&lens, &qual, &mut out);
        Ok(to_bytes_list(py, out))
    }

    fn __repr__(&self) -> String {
        format!(
            "Index(total_reads={}, num_groups={})",
            self.inner.total_reads(),
            self.inner.groups().len()
        )
    }
}

/// Decodes the sequence and quality of single row groups, also of an archive that stores a reference
/// for it (`Index.needs_reference`). `header` is the first `MAX_HEADER` bytes of the
/// archive, or all of it if it is shorter. Keep one reader and go through the groups in
/// file order, so that each part of the reference is fetched once.
#[pyclass(name = "SequenceReader")]
struct PySequenceReader {
    inner: SequenceReader,
}

#[pymethods]
impl PySequenceReader {
    #[classattr]
    const MAX_HEADER: usize = SequenceReader::MAX_HEADER;

    #[new]
    #[pyo3(signature = (index, header, *, max_reference = None))]
    fn new(index: &PyIndex, header: &[u8], max_reference: Option<u64>) -> PyResult<Self> {
        let inner =
            SequenceReader::new(header, index.inner.clone(), max_reference).map_err(map_err)?;
        Ok(PySequenceReader { inner })
    }

    /// The sequence of each read in row group `group`. `fetch(start, end)` returns the
    /// archive's bytes in that range; an exception it raises comes through.
    fn sequences<'py>(
        &mut self,
        py: Python<'py>,
        group: usize,
        fetch: Py<PyAny>,
    ) -> PyResult<Vec<Bound<'py, PyBytes>>> {
        let inner = &mut self.inner;
        let (lens, bases) = with_fetch(py, fetch, |f| inner.sequence(group, f))?;
        Ok(reads_of(py, &lens, &bases))
    }

    /// The quality of each read in row group `group`, however it is coded. `fetch` is as
    /// for `sequences`, and is also asked for the sequence and the quality table if the
    /// quality needs them.
    fn qualities<'py>(
        &mut self,
        py: Python<'py>,
        group: usize,
        fetch: Py<PyAny>,
    ) -> PyResult<Vec<Bound<'py, PyBytes>>> {
        let inner = &mut self.inner;
        let (lens, quals) = with_fetch(py, fetch, |f| inner.quality(group, f))?;
        Ok(reads_of(py, &lens, &quals))
    }

    /// `(sequences(...), qualities(...))` for the work of one of them, where quality
    /// depends on sequence.
    #[allow(clippy::type_complexity)]
    fn sequences_and_qualities<'py>(
        &mut self,
        py: Python<'py>,
        group: usize,
        fetch: Py<PyAny>,
    ) -> PyResult<(Vec<Bound<'py, PyBytes>>, Vec<Bound<'py, PyBytes>>)> {
        let inner = &mut self.inner;
        let (lens, bases, quals) = with_fetch(py, fetch, |f| inner.sequence_and_quality(group, f))?;
        Ok((reads_of(py, &lens, &bases), reads_of(py, &lens, &quals)))
    }

    fn __repr__(&self) -> String {
        format!("{:?}", self.inner)
    }
}

/// Run `f`, which gets its bytes from the Python function `fetch`. An exception that raises
/// comes before the error it led to.
fn with_fetch<T: Send>(
    py: Python<'_>,
    fetch: Py<PyAny>,
    f: impl FnOnce(
        &mut dyn FnMut(std::ops::Range<u64>) -> io::Result<Vec<u8>>,
    ) -> Result<T, fqxv_core::Error>
    + Send,
) -> PyResult<T> {
    let mut raised = None;
    let got = py.detach(|| {
        f(&mut |r| {
            Python::attach(|py| fetch.call1(py, (r.start, r.end))?.extract::<Vec<u8>>(py)).map_err(
                |e| {
                    raised = Some(e);
                    io::Error::other("fetch raised an exception")
                },
            )
        })
    });
    match raised {
        Some(e) => Err(e),
        None => got.map_err(map_err),
    }
}

/// A concatenated stream as one `bytes` a read.
fn reads_of<'py>(py: Python<'py>, lens: &[u32], data: &[u8]) -> Vec<Bound<'py, PyBytes>> {
    let mut out = Vec::new();
    slice_reads(lens, data, &mut out);
    to_bytes_list(py, out)
}

/// A `fetch` for [`SequenceReader`] on a local archive.
fn fetch_from(r: &mut SeekReader) -> impl FnMut(std::ops::Range<u64>) -> io::Result<Vec<u8>> + '_ {
    |range| {
        r.seek(SeekFrom::Start(range.start))?;
        let mut buf = vec![0u8; (range.end - range.start) as usize];
        r.read_exact(&mut buf)?;
        Ok(buf)
    }
}

/// Slice a concatenated stream into per-read byte vectors using `lengths`.
fn slice_reads(lengths: &[u32], data: &[u8], out: &mut Vec<Vec<u8>>) {
    let mut off = 0usize;
    for &l in lengths {
        let l = l as usize;
        out.push(data[off..off + l].to_vec());
        off += l;
    }
}

/// Read the archive's quality table from whichever copy is intact. `None` for an
/// archive without one.
fn read_quality_table(
    r: &mut SeekReader,
    index: &Index,
) -> Result<Option<QualityTable>, fqxv_core::Error> {
    let Some(ranges) = index.quality_table_ranges() else {
        return Ok(None);
    };
    let mut last = None;
    for range in ranges {
        r.seek(SeekFrom::Start(range.start))?;
        let mut buf = vec![0u8; (range.end - range.start) as usize];
        r.read_exact(&mut buf)?;
        match index.decode_quality_table(&buf) {
            Ok(table) => return Ok(Some(table)),
            Err(e) => last = Some(e),
        }
    }
    Err(last.unwrap_or(fqxv_core::Error::Malformed("no quality table")))
}

/// Fetch and decode one projected stream across the requested groups (or all).
fn project(
    mut r: SeekReader,
    stream: Stream,
    groups: Option<Vec<usize>>,
) -> Result<Vec<Vec<u8>>, fqxv_core::Error> {
    let index = Index::read(&mut r)?;
    let whole = groups.is_none();
    let selected: Vec<usize> = groups.unwrap_or_else(|| (0..index.groups().len()).collect());
    let ranges = index.byte_ranges(&selected, stream)?;
    let mut out = Vec::new();
    if stream == Stream::Sequence && index.needs_reference() {
        r.seek(SeekFrom::Start(0))?;
        let mut reader = SequenceReader::new(&mut r, index, None)?;
        for &g in &selected {
            let (lens, bases) = reader.sequence(g, fetch_from(&mut r))?;
            slice_reads(&lens, &bases, &mut out);
        }
        return Ok(out);
    }
    // For quality that needs its group's sequence, where that needs a reference. One
    // reader for all groups, so that it follows the reference once.
    let mut with_reference: Option<SequenceReader> = None;
    // The quality table, read the first time a group's quality needs it.
    let mut table: Option<QualityTable> = None;
    for (&g, range) in selected.iter().zip(ranges) {
        r.seek(SeekFrom::Start(range.start))?;
        let mut buf = vec![0u8; (range.end - range.start) as usize];
        r.read_exact(&mut buf)?;
        index.verify_stream(g, stream, &buf)?;
        match stream {
            Stream::Names => out.extend(decode_names(&buf)?),
            Stream::Sequence => {
                let (lens, bases) = decode_sequence(&buf)?;
                slice_reads(&lens, &bases, &mut out);
            }
            Stream::Quality => {
                // Long-read quality is coded against the sequence, so its stream
                // can't be projected alone — fetch and decode this group's
                // sequence first, then hand it to the quality decoder.
                let (lens, qual) = if quality_needs_sequence(&buf) {
                    if index.needs_reference() {
                        if with_reference.is_none() {
                            r.seek(SeekFrom::Start(0))?;
                            let reader = SequenceReader::new(&mut r, index.clone(), None)?;
                            with_reference = Some(reader);
                        }
                        let reader = with_reference.as_mut().expect("just set");
                        let (lens, qual) = reader.quality(g, fetch_from(&mut r))?;
                        slice_reads(&lens, &qual, &mut out);
                        continue;
                    }
                    let srange = index.byte_ranges(&[g], Stream::Sequence)?;
                    let srange = srange
                        .into_iter()
                        .next()
                        .ok_or(fqxv_core::Error::Malformed("row-group index out of range"))?;
                    r.seek(SeekFrom::Start(srange.start))?;
                    let mut sbuf = vec![0u8; (srange.end - srange.start) as usize];
                    r.read_exact(&mut sbuf)?;
                    index.verify_stream(g, Stream::Sequence, &sbuf)?;
                    let (slens, bases) = decode_sequence(&sbuf)?;
                    if quality_needs_table(&buf) {
                        if table.is_none() {
                            table = read_quality_table(&mut r, &index)?;
                        }
                        let table = table.as_ref().ok_or(fqxv_core::Error::Malformed(
                            "quality coded from a table the archive does not have",
                        ))?;
                        decode_quality_with_table(&buf, &slens, &bases, table)?
                    } else {
                        decode_quality_with_lens(&buf, &slens, &bases)?
                    }
                } else {
                    decode_quality(&buf)?
                };
                slice_reads(&lens, &qual, &mut out);
            }
        }
    }
    // A whole column comes back in the original read order. Chosen groups come back
    // as they are stored: there is no telling where a caller wants the gaps.
    match index.read_order_range().filter(|_| whole) {
        Some(range) => {
            r.seek(SeekFrom::Start(range.start))?;
            let mut buf = vec![0u8; (range.end - range.start) as usize];
            r.read_exact(&mut buf)?;
            index.verify_read_order(&buf)?;
            restore_order(&index, &decode_read_order(&buf)?, out)
        }
        None => Ok(out),
    }
}

/// Put a whole column, in stored order, back into the original read order.
fn restore_order(
    index: &Index,
    order: &[u32],
    mut column: Vec<Vec<u8>>,
) -> Result<Vec<Vec<u8>>, fqxv_core::Error> {
    let mut next: Vec<usize> = Vec::with_capacity(index.groups().len());
    let mut at = 0;
    for g in index.groups() {
        next.push(at);
        at += g.read_count as usize;
    }
    order
        .iter()
        .map(|&g| {
            let i = next.get_mut(g as usize)?;
            *i += 1;
            column.get_mut(*i - 1).map(std::mem::take)
        })
        .collect::<Option<_>>()
        .ok_or(fqxv_core::Error::Malformed(
            "read order names a missing read",
        ))
}

/// Fetch and decode one whole block into records. How long the block is comes from the
/// index, which is checked against the file.
fn read_one_block(
    mut r: SeekReader,
    group: usize,
) -> Result<Vec<fqxv_core::Record>, fqxv_core::Error> {
    let index = Index::read(&mut r)?;
    r.seek(SeekFrom::Start(0))?;
    let mut reader = SequenceReader::new(&mut r, index, None)?;
    Ok(records_of(reader.block(group, fetch_from(&mut r))?))
}

/// The records of a decoded block.
fn records_of(bc: fqxv_core::BlockContents) -> Vec<fqxv_core::Record> {
    let mut recs = Vec::with_capacity(bc.names.len());
    let mut off = 0usize;
    for (i, name) in bc.names.into_iter().enumerate() {
        let l = bc.lengths[i] as usize;
        recs.push(fqxv_core::Record {
            name,
            seq: bc.sequence[off..off + l].to_vec(),
            qual: bc.quality[off..off + l].to_vec(),
        });
        off += l;
    }
    recs
}

/// Convert a list of raw byte vectors into a Python `list[bytes]`.
fn to_bytes_list<'py>(py: Python<'py>, items: Vec<Vec<u8>>) -> Vec<Bound<'py, PyBytes>> {
    items.iter().map(|v| PyBytes::new(py, v)).collect()
}

/// Open an archive for streaming record iteration. `source` may be a path,
/// `bytes`, or a file-like object with `.read()` — an HTTP response streams
/// straight in (see `fqxv.remote.stream`).
///
/// `streams` selects which of the three per-read streams to decode: `None`
/// (the default) decodes everything; otherwise pass one stream name or an
/// iterable of them — `"names"`, `"sequence"`, `"quality"` (or `"name"`,
/// `"seq"`, `"qual"`). Deselected `Record` fields come back as empty `bytes`,
/// and their coded streams are genuinely skipped — never entropy-decoded — so
/// e.g. `streams=("seq",)` saves the names and quality streams' full decode
/// cost (~12x measured on ONT long-read archives, where quality dominates;
/// ~1.3-1.6x single-threaded on short-read Illumina). Caveats: a skipped
/// stream's integrity digest cannot be checked (use `verify` for a full
/// check), and on long-read archives quality is coded against the bases, so
/// selecting quality still decodes the sequence stream internally.
///
/// Records come in their original order. A long-read archive written without `--fast`
/// may store overlapping reads together (`inspect(...).grouped`); restoring the order
/// then decodes everything before the first record, holding more than 2 GiB of reads
/// in a file under `$TMPDIR`. `any_order=True` yields them as stored instead, at once.
#[pyfunction]
#[pyo3(signature = (source, *, threads = 0, streams = None, password = None, any_order = false))]
fn open(
    source: &Bound<'_, PyAny>,
    threads: usize,
    streams: Option<&Bound<'_, PyAny>>,
    password: Option<&Bound<'_, PyAny>>,
    any_order: bool,
) -> PyResult<PyReader> {
    let selection = match streams {
        None => StreamSelection::ALL,
        Some(obj) => selection_of(obj)?,
    };
    let reader = open_read_source(source)?;
    let opts = fqxv_core::DecodeOptions {
        threads,
        password: password_bytes(password)?,
        stored_order: any_order,
        ..Default::default()
    };
    // A full selection rides the pre-existing constructor (the canonical decode
    // path with every integrity check), byte-for-byte what this API always did.
    let inner = if selection == StreamSelection::ALL {
        fqxv_core::RecordReader::new(reader, opts)
    } else {
        fqxv_core::RecordReader::with_selection(reader, opts, selection)
    };
    Ok(PyReader {
        inner,
        failed: None,
    })
}

/// Decompress an archive to interleaved FASTQ at `dest`. Returns the read count.
///
/// `fasta=True` writes single-line FASTA (`>name` + sequence) instead,
/// mirroring the CLI's `decompress --fasta`: the quality stream is skipped —
/// never entropy-decoded — which measured ~12x faster on ONT long-read
/// archives (where the sequence-conditioned quality model dominates decode)
/// and ~1.3-1.6x single-threaded on short-read Illumina. The skipped quality
/// stream's integrity digest is not checked (use `verify` for a full check).
#[pyfunction]
#[pyo3(signature = (source, dest, *, threads = 0, fasta = false, password = None, any_order = false))]
fn decompress_to_path(
    py: Python<'_>,
    source: &Bound<'_, PyAny>,
    dest: PathBuf,
    threads: usize,
    fasta: bool,
    password: Option<&Bound<'_, PyAny>>,
    any_order: bool,
) -> PyResult<u64> {
    let reader = open_read_source(source)?;
    let file =
        File::create(&dest).map_err(|e| PyIOError::new_err(format!("{}: {e}", dest.display())))?;
    let opts = fqxv_core::DecodeOptions {
        threads,
        password: password_bytes(password)?,
        stored_order: any_order,
        ..Default::default()
    };
    let stats = py
        .detach(move || {
            if fasta {
                // decompress_fasta buffers its writer internally.
                fqxv_core::decompress_fasta(reader, file, opts)
            } else {
                fqxv_core::decompress(reader, io::BufWriter::new(file), opts)
            }
        })
        .map_err(map_err)?;
    Ok(stats.reads)
}

/// Decompress an archive and return interleaved FASTQ as `bytes` — or
/// single-line FASTA with `fasta=True`, which skips the quality stream's
/// decode entirely (see [`decompress_to_path`]).
#[pyfunction]
#[pyo3(signature = (source, *, threads = 0, fasta = false, password = None, any_order = false))]
fn decompress_to_bytes<'py>(
    py: Python<'py>,
    source: &Bound<'_, PyAny>,
    threads: usize,
    fasta: bool,
    password: Option<&Bound<'_, PyAny>>,
    any_order: bool,
) -> PyResult<Bound<'py, PyBytes>> {
    let reader = open_read_source(source)?;
    let opts = fqxv_core::DecodeOptions {
        threads,
        password: password_bytes(password)?,
        stored_order: any_order,
        ..Default::default()
    };
    let out = py
        .detach(move || {
            let mut buf = Vec::new();
            if fasta {
                fqxv_core::decompress_fasta(reader, &mut buf, opts).map(|_| buf)
            } else {
                fqxv_core::decompress(reader, &mut buf, opts).map(|_| buf)
            }
        })
        .map_err(map_err)?;
    Ok(PyBytes::new(py, &out))
}

/// Read an archive's metadata (header + footer index; no payload decode).
#[pyfunction]
fn inspect(py: Python<'_>, source: &Bound<'_, PyAny>) -> PyResult<PyInfo> {
    let reader = open_source(source)?;
    let info = py
        .detach(move || fqxv_core::inspect(reader))
        .map_err(map_err)?;
    Ok(PyInfo { inner: info })
}

/// What an archive records about its origin: a dict with `sources`, one dict a source
/// file, and `user`, the JSON given with `compress --metadata` (or `None`). `None` if it
/// records nothing. An encrypted archive needs `password`.
#[pyfunction]
#[pyo3(signature = (source, *, password=None))]
fn read_metadata<'py>(
    py: Python<'py>,
    source: &Bound<'_, PyAny>,
    password: Option<&Bound<'_, PyAny>>,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let reader = open_source(source)?;
    let opts = fqxv_core::DecodeOptions {
        password: password_bytes(password)?,
        ..Default::default()
    };
    let found = py
        .detach(move || fqxv_core::read_metadata(reader, opts))
        .map_err(map_err)?;
    let Some(m) = found else {
        return Ok(None);
    };
    let sources = m.sources.iter().map(|s| {
        let d = PyDict::new(py);
        d.set_item("name", s.name.as_deref())?;
        d.set_item("bytes", s.file.map(|c| c.bytes))?;
        d.set_item("md5", s.file.map(|c| c.hex()))?;
        d.set_item("fastq_bytes", s.text.map(|c| c.bytes))?;
        d.set_item("fastq_xxh128", s.text.map(|c| c.hex()))?;
        Ok(d)
    });
    let user = match &m.user {
        Some(text) => Some(py.import("json")?.call_method1("loads", (text,))?),
        None => None,
    };
    let out = PyDict::new(py);
    out.set_item("sources", sources.collect::<PyResult<Vec<_>>>()?)?;
    out.set_item("user", user)?;
    Ok(Some(out))
}

/// Parse the footer row-group index (plain layout only; rejects reorder archives).
#[pyfunction]
fn open_index(py: Python<'_>, source: &Bound<'_, PyAny>) -> PyResult<PyIndex> {
    let mut reader = open_source(source)?;
    let inner = py
        .detach(move || Index::read(&mut reader))
        .map_err(map_err)?;
    Ok(PyIndex { inner })
}

/// Parse the footer index from a fetched archive **tail** — the body of a
/// `Range: bytes=-N` request — without any I/O. `suffix` is the final
/// `len(suffix)` bytes of the archive and `file_len` its total size. Returns
/// `(index, None)` when the tail reached the footer, or `(None, need_at_least)`
/// when it fell short: refetch that many trailing bytes and call again (at most
/// one extra round trip, since the second length is exact). This is the entry
/// point `fqxv.remote` uses to read an archive over HTTP.
#[pyfunction]
fn parse_index_suffix(
    py: Python<'_>,
    suffix: &[u8],
    file_len: u64,
) -> PyResult<(Option<Py<PyIndex>>, Option<u64>)> {
    match Index::from_suffix(suffix, file_len).map_err(map_err)? {
        SuffixParse::Parsed(inner) => Ok((Some(Py::new(py, PyIndex { inner })?), None)),
        SuffixParse::NeedAtLeast(n) => Ok((None, Some(n))),
    }
}

/// Decode a fetched read-order frame (`Index.read_order_range`) into the row group
/// each read is in, in original order: read `i` is the next unread one of its group.
#[pyfunction]
fn decode_read_order_bytes(coded: &[u8]) -> PyResult<Vec<u32>> {
    decode_read_order(coded).map_err(map_err)
}

/// Decode a fetched **names** column (coded bytes from one row group) into per-read
/// name bytes. Verify it with [`PyIndex::verify_stream`] first.
#[pyfunction]
fn decode_names_bytes<'py>(py: Python<'py>, coded: &[u8]) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    let names = decode_names(coded).map_err(map_err)?;
    Ok(to_bytes_list(py, names))
}

/// Decode a fetched **sequence** column into per-read sequence bytes.
#[pyfunction]
fn decode_sequences_bytes<'py>(
    py: Python<'py>,
    coded: &[u8],
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    let (lens, bases) = decode_sequence(coded).map_err(map_err)?;
    let mut out = Vec::new();
    slice_reads(&lens, &bases, &mut out);
    Ok(to_bytes_list(py, out))
}

/// Decode a fetched **quality** column into per-read quality bytes. Long-read
/// quality is coded against the sequence, and some archives store read lengths with
/// the sequence only: when [`quality_needs_sequence_bytes`] is true, pass that
/// group's concatenated decoded bases as `seq` and its read lengths as `lengths`.
#[pyfunction]
#[pyo3(signature = (coded, seq = None, lengths = None))]
fn decode_qualities_bytes<'py>(
    py: Python<'py>,
    coded: &[u8],
    seq: Option<&[u8]>,
    lengths: Option<Vec<u32>>,
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    let (lens, qual) = match (seq, lengths) {
        (Some(seq), Some(lens)) => decode_quality_with_lens(coded, &lens, seq).map_err(map_err)?,
        (Some(seq), None) => decode_quality_with_seq(coded, seq).map_err(map_err)?,
        (None, _) => decode_quality(coded).map_err(map_err)?,
    };
    let mut out = Vec::new();
    slice_reads(&lens, &qual, &mut out);
    Ok(to_bytes_list(py, out))
}

/// Whether a fetched quality column is coded against the sequence (long-read
/// blocks) and so needs the group's decoded bases handed to
/// [`decode_qualities_bytes`].
#[pyfunction]
fn quality_needs_sequence_bytes(coded: &[u8]) -> bool {
    quality_needs_sequence(coded)
}

/// Whether a fetched quality column is coded from the archive's quality table and
/// so must be decoded with `Index.decode_qualities_with_table`.
#[pyfunction]
fn quality_needs_table_bytes(coded: &[u8]) -> bool {
    quality_needs_table(coded)
}

/// Whether a fetched quality column is coded beside where the reads match the archive's
/// shared reference. Only `SequenceReader.qualities` decodes it.
#[pyfunction]
fn quality_needs_matches_bytes(coded: &[u8]) -> bool {
    quality_needs_matches(coded)
}

fn read_column<'py>(
    py: Python<'py>,
    source: &Bound<'_, PyAny>,
    stream: Stream,
    groups: Option<Vec<usize>>,
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    let reader = open_source(source)?;
    let data = py
        .detach(move || project(reader, stream, groups))
        .map_err(map_err)?;
    Ok(to_bytes_list(py, data))
}

/// Decode just the read names for the given row groups (or all). `list[bytes]`.
#[pyfunction]
#[pyo3(signature = (source, groups = None))]
fn read_names<'py>(
    py: Python<'py>,
    source: &Bound<'_, PyAny>,
    groups: Option<Vec<usize>>,
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    read_column(py, source, Stream::Names, groups)
}

/// Decode just the sequences for the given row groups (or all). `list[bytes]`.
#[pyfunction]
#[pyo3(signature = (source, groups = None))]
fn read_sequences<'py>(
    py: Python<'py>,
    source: &Bound<'_, PyAny>,
    groups: Option<Vec<usize>>,
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    read_column(py, source, Stream::Sequence, groups)
}

/// Decode just the qualities for the given row groups (or all). `list[bytes]`.
#[pyfunction]
#[pyo3(signature = (source, groups = None))]
fn read_qualities<'py>(
    py: Python<'py>,
    source: &Bound<'_, PyAny>,
    groups: Option<Vec<usize>>,
) -> PyResult<Vec<Bound<'py, PyBytes>>> {
    read_column(py, source, Stream::Quality, groups)
}

/// Random access: decode one whole row group into a `list[Record]`.
#[pyfunction]
fn read_block(py: Python<'_>, source: &Bound<'_, PyAny>, group: usize) -> PyResult<Vec<PyRecord>> {
    let reader = open_source(source)?;
    let recs = py
        .detach(move || read_one_block(reader, group))
        .map_err(map_err)?;
    Ok(recs.into_iter().map(|inner| PyRecord { inner }).collect())
}

/// Counts the bytes taken from a source, on the scale of its size, and fails once
/// `stop` is set, which ends the reading of an estimate that nobody waits for.
struct Counted<R> {
    inner: R,
    count: Arc<AtomicU64>,
    stop: Arc<AtomicBool>,
}

impl<R: Read> Read for Counted<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.stop.load(Ordering::Relaxed) {
            return Err(std::io::Error::other("the estimate was stopped"));
        }
        let n = self.inner.read(buf)?;
        self.count.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// Open a FASTQ `source` (path or `bytes`), transparently decompressing gzip — BGZF is
/// gzip-framed, so `MultiGzDecoder` reads it too. As the CLI's `--estimate` opens its
/// inputs, so that the two take the same from them. Also returns the path, of a source
/// that has one.
fn open_fastq(
    obj: &Bound<'_, PyAny>,
    stop: &Arc<AtomicBool>,
) -> PyResult<(fqxv_core::EstimateSource<'static>, Option<PathBuf>)> {
    let (raw, bytes, path): (Box<dyn Read + Send>, Option<u64>, Option<PathBuf>) =
        if let Ok(b) = obj.cast::<PyBytes>() {
            let data = b.as_bytes().to_vec();
            let len = data.len() as u64;
            (Box::new(Cursor::new(data)), Some(len), None)
        } else {
            let path: PathBuf = obj.extract().map_err(|_| {
                PyTypeError::new_err("source must be bytes, a str path, or an os.PathLike")
            })?;
            let file = File::open(&path)
                .map_err(|e| PyIOError::new_err(format!("{}: {e}", path.display())))?;
            let len = file
                .metadata()
                .ok()
                .filter(|m| m.is_file())
                .map(|m| m.len());
            (Box::new(file), len, Some(path))
        };
    let consumed = Arc::new(AtomicU64::new(0));
    let mut raw = Counted {
        inner: raw,
        count: Arc::clone(&consumed),
        stop: Arc::clone(stop),
    };
    // Peek at the first bytes, then chain them back so nothing is consumed.
    let mut magic = [0u8; 18];
    let mut got = 0;
    while got < magic.len() {
        match raw
            .read(&mut magic[got..])
            .map_err(|e| PyIOError::new_err(e.to_string()))?
        {
            0 => break,
            n => got += n,
        }
    }
    let gzipped = got >= 2 && magic[..2] == [0x1f, 0x8b];
    let chained = Cursor::new(magic[..got].to_vec()).chain(raw);
    let reader: Box<dyn Read + Send> = if gzipped {
        Box::new(MultiGzDecoder::new(chained))
    } else {
        Box::new(chained)
    };
    let source = fqxv_core::EstimateSource {
        reader,
        bytes,
        consumed,
    };
    Ok((source, path))
}

/// How often a running estimate is looked in on, for signals and the progress line.
const POLL: Duration = Duration::from_millis(100);

/// Write `text` to `sys.stderr`, which is where a notebook looks too. A stream that
/// cannot be written to is no reason to fail, but `KeyboardInterrupt` raised here is.
fn show(py: Python<'_>, text: &str) -> PyResult<()> {
    let written = py
        .import("sys")
        .and_then(|sys| sys.getattr("stderr"))
        .and_then(|err| {
            err.call_method1("write", (text,))?;
            err.call_method0("flush")
        });
    match written {
        Err(e) if !e.is_instance_of::<PyException>(py) => Err(e),
        _ => Ok(()),
    }
}

/// Whether `sys.stderr` is a terminal.
fn stderr_is_terminal(py: Python<'_>) -> bool {
    py.import("sys")
        .and_then(|sys| sys.getattr("stderr")?.call_method0("isatty")?.extract())
        .unwrap_or(false)
}

/// Run `work` on a thread of its own, so that Ctrl-C is answered at once and elapsed
/// time can be shown. An interrupted estimate is left to run out: `stop` ends its
/// reading, but a sample that is being compressed is finished first.
fn watch<T: Send + 'static>(
    py: Python<'_>,
    progress: bool,
    stop: &AtomicBool,
    work: impl FnOnce() -> fqxv_core::Result<T> + Send + 'static,
) -> PyResult<T> {
    let (done, result) = mpsc::channel();
    std::thread::spawn(move || {
        // Nobody listens after an interrupt.
        let _ = done.send(work());
    });
    let mut result = result;
    let started = Instant::now();
    let mut shown = None;
    let outcome = loop {
        if progress {
            let seconds = started.elapsed().as_secs();
            if shown != Some(seconds) {
                shown = Some(seconds);
                if let Err(e) = show(py, &format!("\restimating... {seconds} s")) {
                    break Err(e);
                }
            }
        }
        let receiver = &mut result;
        match py.detach(move || receiver.recv_timeout(POLL)) {
            Ok(done) => break done.map_err(map_err),
            Err(RecvTimeoutError::Timeout) => {}
            Err(RecvTimeoutError::Disconnected) => {
                break Err(FqxvError::new_err("the estimate stopped unexpectedly"));
            }
        }
        if let Err(e) = py.check_signals() {
            break Err(e);
        }
    };
    if outcome.is_err() {
        stop.store(true, Ordering::Relaxed);
    }
    if shown.is_some() {
        let ended = if outcome.is_ok() {
            "done in"
        } else {
            "stopped after"
        };
        let seconds = started.elapsed().as_secs();
        let line = format!("\restimating... {ended} {seconds} s\n");
        // The estimate's own error matters more than one from the last line.
        let written = show(py, &line);
        if outcome.is_ok() {
            written?;
        }
    }
    outcome
}

/// Parse a `quality_binning` name onto a [`QualityBinning`]. Names match the
/// CLI's `--quality-bin` values.
fn parse_binning(s: &str) -> PyResult<QualityBinning> {
    Ok(match s.to_ascii_lowercase().as_str() {
        "lossless" | "none" => QualityBinning::Lossless,
        "bin8" => QualityBinning::Bin8,
        "bin4" => QualityBinning::Bin4,
        "bin2" => QualityBinning::Bin2,
        "ont" => QualityBinning::BinOnt,
        "hifi" => QualityBinning::BinHifi,
        other => {
            return Err(PyValueError::new_err(format!(
                "unknown quality_binning {other:?}; expected lossless, bin8, bin4, bin2, ont, or hifi"
            )));
        }
    })
}

/// Projected compression of a FASTQ — the result of [`estimate`]. `sample_reads` and
/// `sample_bases` say what was compressed to make it; the byte counts are of the whole
/// input.
#[pyclass(name = "Estimate", frozen)]
struct PyEstimate {
    inner: fqxv_core::Projection,
}

impl PyEstimate {
    fn compression_ratio(&self) -> f64 {
        if self.inner.archive_bytes == 0 {
            0.0
        } else {
            self.inner.raw_bytes as f64 / self.inner.archive_bytes as f64
        }
    }
}

#[pymethods]
impl PyEstimate {
    #[getter]
    fn sample_reads(&self) -> u64 {
        self.inner.sample_reads
    }
    #[getter]
    fn sample_bases(&self) -> u64 {
        self.inner.sample_bases
    }
    #[getter]
    fn raw_bytes(&self) -> u64 {
        self.inner.raw_bytes
    }
    #[getter]
    fn names_bytes(&self) -> u64 {
        self.inner.names_bytes
    }
    #[getter]
    fn sequence_bytes(&self) -> u64 {
        self.inner.seq_bytes
    }
    #[getter]
    fn quality_bytes(&self) -> u64 {
        self.inner.qual_bytes
    }
    #[getter]
    fn archive_bytes(&self) -> u64 {
        self.inner.archive_bytes
    }
    /// `True` when the whole input fit in the sample and was compressed, so the sizes
    /// are those of the archive.
    #[getter]
    fn exhausted(&self) -> bool {
        self.inner.exact
    }
    /// Platform resolved from the sample: `"illumina"`, `"nanopore"`, `"pacbio"`,
    /// `"mgi"`, or `"unknown"`.
    #[getter]
    fn platform(&self) -> &'static str {
        self.inner.platform.token()
    }
    /// Uncompressed FASTQ bytes ÷ archive bytes. Scale-invariant; `0.0` if empty.
    #[getter]
    fn ratio(&self) -> f64 {
        self.compression_ratio()
    }
    fn __repr__(&self) -> String {
        format!(
            "Estimate(sample_reads={}, archive_bytes={}, ratio={:.3}, exhausted={})",
            self.inner.sample_reads,
            self.inner.archive_bytes,
            self.compression_ratio(),
            self.inner.exact,
        )
    }
}

/// Estimate the size of the archive that `fqxv compress` would write for a FASTQ
/// `source` (path or `bytes`, gzip/BGZF transparently decoded), without writing it: the
/// library behind `fqxv compress --estimate`. It compresses the first reads and projects
/// the whole input from them.
///
/// With no `level` it is the default of the command; `level` is its `--fast-level` (5 is
/// `--fast`). `sample_reads` lowers how many reads are compressed, from about a million.
///
/// `source` may also be a list/tuple of sources — paired mates (R1/R2), 10x
/// R1/R2/I1/I2 — which compress into one archive.
///
/// A large input can take a minute. `progress` shows the time taken on `sys.stderr`;
/// `None` does so where that is a terminal.
#[pyfunction]
#[pyo3(signature = (source, *, level = None, quality_binning = "lossless", sample_reads = None, threads = 0, progress = None))]
fn estimate(
    py: Python<'_>,
    source: &Bound<'_, PyAny>,
    level: Option<u8>,
    quality_binning: &str,
    sample_reads: Option<usize>,
    threads: usize,
    progress: Option<bool>,
) -> PyResult<PyEstimate> {
    let stop = Arc::new(AtomicBool::new(false));
    let binning = parse_binning(quality_binning)?;

    // A list/tuple is a group of inputs feeding one archive (paired mates, etc.);
    // anything else (str/PathLike/bytes) is a single source. `bytes` and `str` are
    // themselves iterable, so gate on the concrete container types rather than
    // iterability.
    let sources: Vec<Bound<'_, PyAny>> =
        if source.is_instance_of::<PyList>() || source.is_instance_of::<PyTuple>() {
            source.try_iter()?.collect::<PyResult<Vec<_>>>()?
        } else {
            vec![source.clone()]
        };
    if sources.is_empty() {
        return Err(PyValueError::new_err(
            "estimate() requires at least one source",
        ));
    }
    // Grouped inputs make one archive, which records one platform. Reject an accidental
    // cross-platform mix; an Unknown input (SRA-renamed, no content signal) is
    // compatible with any.
    if sources.len() > 1 {
        let mut group_platform: Option<Platform> = None;
        for src in &sources {
            let reader = open_fastq(src, &stop)?.0.reader;
            let platform = py
                .detach(|| fqxv_core::estimate(reader, Params::default(), 16))
                .map_err(map_err)?
                .platform;
            if platform == Platform::Unknown {
                continue;
            }
            match group_platform {
                Some(p) if p != platform => {
                    return Err(FqxvError::new_err(format!(
                        "grouped sources span multiple platforms ({} and {}); \
                         estimate a single archive's mates together, not different datasets",
                        p.label(),
                        platform.label(),
                    )));
                }
                _ => group_platform = Some(platform),
            }
        }
    }

    let (opened, paths): (Vec<_>, Vec<_>) = sources
        .iter()
        .map(|src| open_fastq(src, &stop))
        .collect::<PyResult<Vec<_>>>()?
        .into_iter()
        .unzip();
    let paths: Option<Vec<PathBuf>> = paths.into_iter().collect();
    let params = Params {
        quality_binning: binning,
        threads,
        member_labels: paths.map_or_else(Vec::new, |p| fqxv_core::member_labels(&p)),
        ..Params::preset(level, opened.len())
    };
    let spots = sample_reads.map(|n| (n / opened.len()).max(1));
    let progress = progress.unwrap_or_else(|| stderr_is_terminal(py));
    let est = watch(py, progress, &stop, move || match spots {
        Some(n) => fqxv_core::estimate_compressed_sampled(opened, None, params, n),
        None => fqxv_core::estimate_compressed(opened, None, params),
    })?;
    Ok(PyEstimate { inner: est })
}

/// Verify an archive's integrity — header, footer, and the parallel whole-file CRC
/// (the globally-reordered layout, which has no footer, is checked by a full
/// decode). Accepts a path or `bytes`. Returns `None` on success and raises
/// `fqxv.FqxvError` (or `OSError`) if the archive is corrupt or unreadable.
#[pyfunction]
#[pyo3(signature = (source, *, threads = 0, password = None))]
fn verify(
    py: Python<'_>,
    source: &Bound<'_, PyAny>,
    threads: usize,
    password: Option<&Bound<'_, PyAny>>,
) -> PyResult<()> {
    let reader = open_source(source)?;
    let opts = fqxv_core::DecodeOptions {
        threads,
        password: password_bytes(password)?,
        ..Default::default()
    };
    py.detach(move || fqxv_core::verify(reader, opts))
        .map_err(map_err)
}

/// The compiled core module. Imported and re-exported by the `fqxv` Python
/// package (`python/fqxv/__init__.py`), which adds `fqxv.remote` on top.
#[pymodule]
fn _fqxv(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyRecord>()?;
    m.add_class::<PyReader>()?;
    m.add_class::<PyInfo>()?;
    m.add_class::<PyIndex>()?;
    m.add_class::<PySequenceReader>()?;
    m.add_class::<PyGroupLoc>()?;
    m.add_class::<PyEstimate>()?;
    m.add("FqxvError", m.py().get_type::<FqxvError>())?;
    m.add_function(wrap_pyfunction!(open, m)?)?;
    m.add_function(wrap_pyfunction!(decompress_to_path, m)?)?;
    m.add_function(wrap_pyfunction!(decompress_to_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(inspect, m)?)?;
    m.add_function(wrap_pyfunction!(read_metadata, m)?)?;
    m.add_function(wrap_pyfunction!(open_index, m)?)?;
    m.add_function(wrap_pyfunction!(read_names, m)?)?;
    m.add_function(wrap_pyfunction!(read_sequences, m)?)?;
    m.add_function(wrap_pyfunction!(read_qualities, m)?)?;
    m.add_function(wrap_pyfunction!(read_block, m)?)?;
    m.add_function(wrap_pyfunction!(estimate, m)?)?;
    m.add_function(wrap_pyfunction!(verify, m)?)?;
    // Random-access primitives for the remote (HTTP Range) reader.
    m.add_function(wrap_pyfunction!(parse_index_suffix, m)?)?;
    m.add_function(wrap_pyfunction!(decode_read_order_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(decode_names_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(decode_sequences_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(decode_qualities_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(quality_needs_sequence_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(quality_needs_table_bytes, m)?)?;
    m.add_function(wrap_pyfunction!(quality_needs_matches_bytes, m)?)?;
    Ok(())
}
