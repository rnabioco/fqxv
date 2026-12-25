"""Archives that code short reads against a reference stored between the row groups.

Uses the golden fixtures of the Rust crate.
"""
import pathlib
import threading
from http.server import ThreadingHTTPServer

import pytest

import fqxv
import fqxv.remote as remote
from test_remote import _RangeHandler

FIXTURES = pathlib.Path(__file__).resolve().parents[2] / "fqxv/tests/fixtures"
# The first was written before frames had parity.
ARCHIVES = [FIXTURES / "shared_paired.fqxv", FIXTURES / "shared_parity.fqxv"]


def fields(records):
    return [(r.name, r.sequence, r.quality) for r in records]


@pytest.mark.parametrize("path", ARCHIVES, ids=lambda p: p.stem)
def test_columns_and_blocks(path):
    whole = fields(fqxv.open(path))
    index = fqxv.open_index(path)
    assert index.needs_reference
    assert fqxv.read_names(path) == [r[0] for r in whole]
    assert fqxv.read_sequences(path) == [r[1] for r in whole]
    assert fqxv.read_qualities(path) == [r[2] for r in whole]
    # Any one group, from the last to the first.
    end = len(whole)
    for g in reversed(range(index.num_groups)):
        start = end - index.groups()[g].read_count
        assert fields(fqxv.read_block(path, g)) == whole[start:end]
        assert fqxv.read_sequences(path, groups=[g]) == [r[1] for r in whole[start:end]]
        end = start


def test_sequence_reader():
    data = ARCHIVES[1].read_bytes()
    index = fqxv.open_index(ARCHIVES[1])
    reader = fqxv.SequenceReader(index, data[: fqxv.SequenceReader.MAX_HEADER])
    last = index.num_groups - 1

    def broken(start, end):
        raise KeyError("no network")

    with pytest.raises(KeyError):
        reader.sequences(last, broken)
    with pytest.raises(fqxv.FqxvError):
        reader.sequences(last, lambda a, b: bytes(b - a))
    got = reader.sequences(last, lambda a, b: data[a:b])
    assert got == fqxv.read_sequences(ARCHIVES[1], groups=[last])
    # Without the reference there is nothing to decode against.
    start, end = index.stream_range(last, "sequence")
    with pytest.raises(fqxv.FqxvError, match="SequenceReader"):
        fqxv.decode_sequences_bytes(data[start:end])

    plain = fqxv.open_index(FIXTURES / "multiblock.fqxv")
    assert not plain.needs_reference


def test_remote():
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), _RangeHandler)
    httpd.directory = str(FIXTURES)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        host, port = httpd.server_address
        url = f"http://{host}:{port}/{ARCHIVES[1].name}"
        whole = fields(fqxv.open(ARCHIVES[1]))
        arc = remote.open_index(url, tail=16)
        assert [tuple(r) for r in arc.records()] == whole
        assert arc.names() == [r[0] for r in whole]
        assert arc.sequences(groups=[1]) == fqxv.read_sequences(ARCHIVES[1], groups=[1])
        assert remote.read_sequences(url) == [r[1] for r in whole]
        assert fields(remote.stream(url)) == whole
    finally:
        httpd.shutdown()


def test_encrypted():
    path = FIXTURES / "encrypted_shared.fqxv"
    password = "fqxv-golden-fixture-passphrase"
    assert fqxv.inspect(path).encrypted
    assert len(list(fqxv.open(path, password=password))) == fqxv.inspect(path).reads
    with pytest.raises(fqxv.FqxvError):
        fqxv.open_index(path)
