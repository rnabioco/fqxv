"""Archives that store overlapping long reads together (``--max`` on long reads).

Uses the golden fixture of the Rust crate, whose reads are numbered in file order.
"""

import pathlib
import threading
from http.server import ThreadingHTTPServer

import pytest

import fqxv
import fqxv.remote as remote
from test_remote import _RangeServer

ARCHIVE = (
    pathlib.Path(__file__).resolve().parents[2] / "fqxv/tests/fixtures/grouped.fqxv"
)
NAMES = [f"read_{i:05} runid=fixture".encode() for i in range(160)]


def test_records_come_in_original_order():
    assert fqxv.inspect(ARCHIVE).grouped
    assert [r.name for r in fqxv.open(ARCHIVE)] == NAMES

    stored = [r.name for r in fqxv.open(ARCHIVE, any_order=True)]
    assert stored != NAMES
    assert sorted(stored) == NAMES
    fastq = fqxv.decompress_to_bytes(ARCHIVE, any_order=True)
    assert [line[1:] for line in fastq.splitlines()[::4]] == stored


def test_columns_come_in_original_order():
    records = list(fqxv.open(ARCHIVE))
    assert fqxv.read_names(ARCHIVE) == NAMES
    assert fqxv.read_sequences(ARCHIVE) == [r.sequence for r in records]
    assert fqxv.read_qualities(ARCHIVE) == [r.quality for r in records]

    # Chosen groups are as stored, like read_block.
    index = fqxv.open_index(ARCHIVE)
    block = [r.name for r in fqxv.read_block(ARCHIVE, 1)]
    assert fqxv.read_names(ARCHIVE, groups=[1]) == block

    data = ARCHIVE.read_bytes()
    order_range = index.read_order_range()
    assert order_range is not None
    start, end = order_range
    index.verify_read_order(data[start:end])
    order = fqxv.decode_read_order_bytes(data[start:end])
    assert [n for n, g in zip(NAMES, order) if g == 1] == block
    with pytest.raises(fqxv.FqxvError):
        index.verify_read_order(data[start : end - 1])


def test_encrypted():
    path = ARCHIVE.with_name("encrypted_grouped.fqxv")
    info = fqxv.inspect(path)
    assert info.encrypted and info.grouped
    assert info.sequence_bytes == 0 and info.encrypted_bytes > 0
    password = b"fqxv-golden-fixture-passphrase"
    plain = list(fqxv.open(ARCHIVE))
    for streams in (("names", "sequence", "quality"), "names"):
        got = list(fqxv.open(path, password=password, streams=streams))
        assert [r.name for r in got] == NAMES
    got = fqxv.open(path, password=password)
    assert [(r.name, r.sequence, r.quality) for r in got] == [
        (r.name, r.sequence, r.quality) for r in plain
    ]
    stored = [r.name for r in fqxv.open(path, password=password, any_order=True)]
    assert stored == [r.name for r in fqxv.open(ARCHIVE, any_order=True)]
    fqxv.verify(path)
    fqxv.verify(path, password=password)
    for wrong in (None, b"wrong"):
        with pytest.raises(fqxv.FqxvError):
            list(fqxv.open(path, password=wrong))
    with pytest.raises(fqxv.FqxvError):
        fqxv.open_index(path)
    data = path.read_bytes()
    with pytest.raises(fqxv.FqxvError):
        fqxv.parse_index_suffix(data, len(data))


def test_remote_columns_come_in_original_order():
    httpd = _RangeServer(str(ARCHIVE.parent))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        host, port = httpd.server_address[:2]
        url = f"http://{host}:{port}/{ARCHIVE.name}"
        local = list(fqxv.open(ARCHIVE))
        # A 16-byte tail makes the client work out a grouped footer's size.
        arc = remote.open_index(url, tail=16)
        assert arc.names() == NAMES
        assert arc.names(groups=[0]) == fqxv.read_names(ARCHIVE, groups=[0])
        assert [(r.name, r.sequence, r.quality) for r in arc.records()] == [
            (r.name, r.sequence, r.quality) for r in local
        ]
        assert [r.name for r in remote.stream(url)] == NAMES
    finally:
        httpd.shutdown()
