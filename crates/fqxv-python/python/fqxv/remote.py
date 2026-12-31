"""Read an ``.fqxv`` archive over HTTP without downloading the whole file.

Two capabilities, both driven by the container's footer index (per-stream
``(offset, length, crc32c)`` reachable from a fixed 12-byte EOF trailer):

* **Streaming** the whole archive — :func:`stream` / :func:`download` feed an HTTP
  response straight into the decoder, so reads flow out as blocks arrive. This is
  the whole-file path; for a private object presign the URL or pass an
  ``Authorization`` header. (Equivalent to the CLI's
  ``aws s3 cp s3://… - | fqxv decompress -``.)
* **Column projection** — :class:`RemoteArchive` fetches just the footer index from
  the archive tail, then only the column(s) you ask for with HTTP ``Range``
  requests (read names are typically <1% of the file), CRC-verified per stream. A
  copy tool can't do this — it downloads the whole object — which is why this lives
  here rather than delegating to ``aws s3 cp``.

The HTTP client is the standard library (``urllib``), so this module has no
dependencies. Everything it does rests on IO-free primitives in the compiled core
(``fqxv.parse_index_suffix``, ``Index.stream_range`` / ``verify_stream``,
``fqxv.decode_{names,sequences,qualities}_bytes``); to drive it with a different
client — an async ``httpx``/``aiohttp`` session for concurrent range fetches, or a
``boto3`` client — call those primitives directly (see :class:`RemoteArchive` for
the shape). A short async example:

    idx_bytes = (await client.get(url, headers={"Range": "bytes=-65536"})).content
    index, need = fqxv.parse_index_suffix(idx_bytes, total_size)
    start, end = index.stream_range(0, "names")
    coded = (await client.get(url, headers={"Range": f"bytes={start}-{end-1}"})).content
    index.verify_stream(0, "names", coded)
    names = fqxv.decode_names_bytes(coded)

Long-read archives written without ``--fast`` may store overlapping reads together. A whole
column still comes back in the original read order (one more small range request), but
the rows of selected ``groups`` come back as stored; a client driving the primitives
itself finds the order with ``Index.read_order_range``.

Short-read archives may code sequence against a reference that is stored between the row
groups (``Index.needs_reference``). Names are read as above. Sequence then also needs
every part of the reference before the row group, and so does quality coded beside it
(``fqxv.quality_needs_sequence_bytes``; usual for four-value qualities), so reading a late
one can fetch and decode much of what comes before; the archive object keeps the reference, so
going through groups in order fetches each part once. A client driving the primitives
itself uses ``fqxv.SequenceReader``.

The globally-reordered layout (``--order any`` or ``shuffle`` with ``--no-rescue``, and
without it up to release 0.8) has no footer index and cannot be projected; :func:`fqxv.parse_index_suffix` raises for it. An encrypted archive
also cannot be projected — whole-block encryption means a single stream can't be
decrypted without its whole block — but the error is less precise here than for
:func:`fqxv.open_index` (which reads the header first and raises a clear "archive
is encrypted" error): :func:`fqxv.parse_index_suffix` is IO-free and never sees the
header, so on an encrypted archive it just fails the footer's own checksum and
raises a generic ``fqxv.FqxvError``. :class:`RemoteArchive.open` (and so
:func:`open_index`/:func:`read_names`/:func:`read_sequences`/:func:`read_qualities`
here) go through that IO-free path. Use :func:`stream` / :func:`download` with
``password=`` instead for an encrypted archive — those decode the whole archive
and support encryption.
"""

from __future__ import annotations

import urllib.request
from collections import namedtuple
from itertools import accumulate
from typing import Iterable, List, Optional, Tuple, Union

from . import _fqxv

__all__ = [
    "RemoteRecord",
    "RemoteArchive",
    "open_index",
    "read_names",
    "read_sequences",
    "read_qualities",
    "stream",
    "download",
]

# A projected record; field names mirror the compiled `Record`.
RemoteRecord = namedtuple("RemoteRecord", ["name", "sequence", "quality"])

# First tail fetch: big enough that the footer almost always fits in one round trip.
DEFAULT_TAIL = 64 << 10


def _total_size(content_range: Optional[str], body_len: int) -> int:
    """Total archive size from a 206 ``Content-Range`` (``bytes 100-199/12345``),
    or the body length when the server ignored the range and sent the whole file."""
    if content_range:
        tail = content_range.rsplit("/", 1)[-1].strip()
        if tail.isdigit():
            return int(tail)
    return body_len


def _decode_column(
    stream_name: str, coded: bytes, seq: Optional[bytes] = None
) -> List[bytes]:
    if stream_name == "names":
        return _fqxv.decode_names_bytes(coded)
    if stream_name == "sequence":
        return _fqxv.decode_sequences_bytes(coded)
    if stream_name == "quality":
        return _fqxv.decode_qualities_bytes(coded, seq)
    raise ValueError(
        f"unknown stream {stream_name!r}; expected names, sequence, or quality"
    )


# --------------------------------------------------------------------------- #
# Column projection over HTTP Range (synchronous, standard library only)
# --------------------------------------------------------------------------- #
class RemoteArchive:
    """A remote reader over one archive URL, holding the parsed footer index so each
    column read costs one range request (no re-fetch of the tail). ``bytes_fetched``
    tracks the total transferred, which stays a small fraction of ``size`` for a
    projection."""

    def __init__(
        self, url: str, index, size: int, *, headers=None, bytes_fetched: int = 0
    ):
        self.url = url
        self.index = index
        self.size = size
        self._table: Optional[bytes] = None
        self.headers = dict(headers or {})
        self.bytes_fetched = bytes_fetched
        self._reader: Optional[_fqxv.SequenceReader] = None

    def _get(self, range_header: str) -> Tuple[bytes, Optional[str]]:
        headers = dict(self.headers)
        headers["Range"] = range_header
        req = urllib.request.Request(self.url, headers=headers)
        with urllib.request.urlopen(req) as resp:
            return resp.read(), resp.headers.get("Content-Range")

    def _get_range(self, start: int, end: int) -> bytes:
        # HTTP byte ranges are inclusive on both ends; ours are half-open.
        body, _ = self._get(f"bytes={start}-{end - 1}")
        self.bytes_fetched += len(body)
        return body

    @classmethod
    def open(
        cls, url: str, *, tail: int = DEFAULT_TAIL, headers=None
    ) -> "RemoteArchive":
        """Open ``url``, fetching only the archive tail to parse the footer index."""
        arc = cls(url, index=None, size=0, headers=headers)
        body, content_range = arc._get(f"bytes=-{tail}")
        arc.bytes_fetched += len(body)
        size = _total_size(content_range, len(body))
        index, need = _fqxv.parse_index_suffix(body, size)
        if need is not None:
            body, content_range = arc._get(f"bytes=-{need}")
            arc.bytes_fetched += len(body)
            size = _total_size(content_range, len(body))
            index, need = _fqxv.parse_index_suffix(body, size)
            if need is not None:
                raise _fqxv.FqxvError("footer did not fit in the refetched tail")
        arc.index, arc.size = index, size
        return arc

    def _column(self, stream_name: str, group: int) -> bytes:
        start, end = self.index.stream_range(group, stream_name)
        coded = self._get_range(start, end)
        self.index.verify_stream(group, stream_name, coded)
        return coded

    def _sequences(self, group: int) -> List[bytes]:
        if not self.index.needs_reference:
            return _decode_column("sequence", self._column("sequence", group))
        return self._sequence_reader().sequences(group, self._get_range)

    def _sequence_reader(self) -> _fqxv.SequenceReader:
        if self._reader is None:
            header = self._get_range(0, min(self.size, _fqxv.SequenceReader.MAX_HEADER))
            self._reader = _fqxv.SequenceReader(self.index, header)
        return self._reader

    def _beside_matches(
        self, group: int, qcoded: bytes
    ) -> Tuple[List[bytes], List[bytes]]:
        """The sequences and qualities of a row group whose quality column ``qcoded`` is
        coded beside where the reads match the shared reference."""
        quality = tuple(self.index.stream_range(group, "quality"))

        def fetch(start: int, end: int) -> bytes:
            return qcoded if (start, end) == quality else self._get_range(start, end)

        return self._sequence_reader().sequences_and_qualities(group, fetch)

    def _groups(self, groups: Optional[Iterable[int]]) -> List[int]:
        return list(range(self.index.num_groups)) if groups is None else list(groups)

    def _restore(self, column: list, groups: Optional[Iterable[int]]) -> list:
        """Put a whole column into the original read order. Chosen ``groups`` stay as
        stored."""
        order = self.index.read_order_range() if groups is None else None
        if order is None:
            return column
        coded = self._get_range(*order)
        self.index.verify_read_order(coded)
        starts = list(
            accumulate((g.read_count for g in self.index.groups()), initial=0)
        )
        rows = [iter(range(a, b)) for a, b in zip(starts, starts[1:])]
        return [column[next(rows[g])] for g in _fqxv.decode_read_order_bytes(coded)]

    def names(self, groups: Optional[Iterable[int]] = None) -> List[bytes]:
        """Fetch and decode the read names (one range GET per row group)."""
        out: List[bytes] = []
        for g in self._groups(groups):
            out.extend(_decode_column("names", self._column("names", g)))
        return self._restore(out, groups)

    def sequences(self, groups: Optional[Iterable[int]] = None) -> List[bytes]:
        """Fetch and decode the sequences, skipping the quality stream entirely."""
        out: List[bytes] = []
        for g in self._groups(groups):
            out.extend(self._sequences(g))
        return self._restore(out, groups)

    def _quality_table(self) -> bytes:
        """The archive's quality table, fetched once: the first copy, or the second
        if the first does not verify."""
        if self._table is None:
            ranges = self.index.quality_table_ranges()
            if ranges is None:
                raise _fqxv.FqxvError(
                    "quality coded from a table the archive does not have"
                )
            for i, (start, end) in enumerate(ranges):
                table = self._get_range(start, end)
                try:
                    self.index.verify_quality_table(table)
                except _fqxv.FqxvError:
                    if i + 1 == len(ranges):
                        raise
                    continue
                self._table = table
                break
        assert self._table is not None
        return self._table

    def _qualities_of(
        self,
        group: int,
        qcoded: bytes,
        seqs: Optional[List[bytes]] = None,
    ) -> List[bytes]:
        """Decode one row group's quality column. ``seqs`` are its decoded sequences,
        where they have been fetched already."""
        if not _fqxv.quality_needs_sequence_bytes(qcoded):
            return _decode_column("quality", qcoded)
        if _fqxv.quality_needs_matches_bytes(qcoded):
            return self._beside_matches(group, qcoded)[1]
        if seqs is None:
            seqs = self._sequences(group)
        if _fqxv.quality_needs_table_bytes(qcoded):
            return self.index.decode_qualities_with_table(
                qcoded, seqs, self._quality_table()
            )
        return _decode_column("quality", qcoded, b"".join(seqs))

    def qualities(self, groups: Optional[Iterable[int]] = None) -> List[bytes]:
        """Fetch and decode the qualities. Long-read quality is coded against the
        sequence, and so is quality coded from the archive's quality table, so those
        groups also fetch their sequence, and the shared reference if it needs one."""
        out: List[bytes] = []
        for g in self._groups(groups):
            out.extend(self._qualities_of(g, self._column("quality", g)))
        return self._restore(out, groups)

    def records(self, groups: Optional[Iterable[int]] = None) -> List[RemoteRecord]:
        """Fetch all three columns for the selected groups and zip them into
        :class:`RemoteRecord` tuples (this reads the whole archive body)."""
        out: List[RemoteRecord] = []
        for g in self._groups(groups):
            names = _decode_column("names", self._column("names", g))
            qcoded = self._column("quality", g)
            if _fqxv.quality_needs_matches_bytes(qcoded):
                seqs, quals = self._beside_matches(g, qcoded)
            else:
                seqs = self._sequences(g)
                quals = self._qualities_of(g, qcoded, seqs)
            out.extend(RemoteRecord(n, s, q) for n, s, q in zip(names, seqs, quals))
        return self._restore(out, groups)


def open_index(url: str, *, tail: int = DEFAULT_TAIL, headers=None) -> RemoteArchive:
    """Open a remote archive and parse its footer index (one tail GET)."""
    return RemoteArchive.open(url, tail=tail, headers=headers)


def read_names(url: str, groups: Optional[Iterable[int]] = None, **kw) -> List[bytes]:
    return RemoteArchive.open(url, **kw).names(groups)


def read_sequences(
    url: str, groups: Optional[Iterable[int]] = None, **kw
) -> List[bytes]:
    return RemoteArchive.open(url, **kw).sequences(groups)


def read_qualities(
    url: str, groups: Optional[Iterable[int]] = None, **kw
) -> List[bytes]:
    return RemoteArchive.open(url, **kw).qualities(groups)


# --------------------------------------------------------------------------- #
# Streaming whole-archive decode (mirrors `fqxv decompress -`)
# --------------------------------------------------------------------------- #
def _urlopen(url: str, headers=None):
    return urllib.request.urlopen(
        urllib.request.Request(url, headers=dict(headers or {}))
    )


def stream(
    url: str,
    *,
    headers=None,
    threads: int = 0,
    streams: Optional[Union[str, Iterable[str]]] = None,
    password: Optional[Union[str, bytes]] = None,
    any_order: bool = False,
):
    """Iterate records from a remote archive without staging it to disk. The HTTP
    response feeds straight into the streaming decoder, so records flow out as
    blocks arrive. Yields fqxv ``Record`` objects in original order; see
    :func:`fqxv.open` for ``any_order``, without which a grouped long-read archive
    may be decoded whole before the first record.

    ``streams`` selects which per-read streams to decode (see :func:`fqxv.open`):
    e.g. ``streams=("seq",)`` skips the names and quality decode entirely —
    deselected fields come back as empty ``bytes``. The whole archive body is
    still transferred (it is a forward stream); for fetching *only* some columns'
    bytes, use the :class:`RemoteArchive` projection instead.

    ``password`` decrypts an encrypted archive (``str`` is UTF-8-encoded, ``bytes``
    used as-is); unlike :class:`RemoteArchive`'s column projection, this whole-file
    streaming path supports encrypted archives.

    For a private object presign the URL or pass an ``Authorization`` header via
    ``headers``. For ``s3://`` with the AWS credential chain, hand a boto3 body to
    :func:`fqxv.open` directly (``fqxv.open(s3.get_object(...)["Body"])``) or use the
    CLI (``aws s3 cp s3://… - | fqxv decompress -``)."""
    return _fqxv.open(
        _urlopen(url, headers),
        threads=threads,
        streams=streams,
        password=password,
        any_order=any_order,
    )


def download(
    url: str,
    dest,
    *,
    headers=None,
    threads: int = 0,
    fasta: bool = False,
    password: Optional[Union[str, bytes]] = None,
    any_order: bool = False,
) -> int:
    """Stream a remote archive and decode it to interleaved FASTQ at ``dest``
    without buffering the archive in memory. Returns the read count.
    ``fasta=True`` writes single-line FASTA instead, skipping the quality
    stream's decode (see :func:`fqxv.decompress_to_path`). ``password`` decrypts
    an encrypted archive (``str`` is UTF-8-encoded, ``bytes`` used as-is);
    ``any_order`` is as in :func:`stream`."""
    return _fqxv.decompress_to_path(
        _urlopen(url, headers),
        str(dest),
        threads=threads,
        fasta=fasta,
        password=password,
        any_order=any_order,
    )
