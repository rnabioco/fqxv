"""Archives that code short reads against a reference stored between the row groups.

Uses the golden fixtures of the Rust crate.
"""

import pathlib
import threading
from http.server import ThreadingHTTPServer

import pytest

import fqxv
import fqxv.remote as remote
from test_remote import _RangeServer

FIXTURES = pathlib.Path(__file__).resolve().parents[2] / "fqxv/tests/fixtures"
# The first was written before frames had parity. `static` and `matched` have a quality table, which
# one of their blocks does without, and which in the second goes by matches to the reference.
# Those named for tails have reads that run into an adapter.
ARCHIVES = [
    FIXTURES / f"shared_{name}.fqxv"
    for name in (
        "paired",
        "parity",
        "static",
        "matched",
        "tails_paired",
        "tails_single",
    )
]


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


def test_quality_table_beside_the_reference():
    path = ARCHIVES[2]
    info = fqxv.inspect(path)
    assert info.static_quality and 0 < info.static_quality_blocks < info.blocks
    data = path.read_bytes()
    index = fqxv.open_index(path)
    want = fqxv.read_qualities(path)
    start, end = index.stream_range(0, "quality")
    with pytest.raises(fqxv.FqxvError):
        fqxv.decode_qualities_bytes(data[start:end])
    # What the remote reader does: bases from the reader, the table from the archive.
    table_ranges = index.quality_table_ranges()
    assert table_ranges is not None
    start_t, end_t = table_ranges[1]
    table = data[start_t:end_t]
    index.verify_quality_table(table)
    reader = fqxv.SequenceReader(index, data[: fqxv.SequenceReader.MAX_HEADER])
    bases = reader.sequences(0, lambda a, b: data[a:b])
    got = index.decode_qualities_with_table(data[start:end], bases, table)
    assert got == want[: len(got)] and len(got) == index.groups()[0].read_count
    with pytest.raises(fqxv.FqxvError):
        index.decode_qualities_with_table(data[start:end], bases[1:], table)


def test_quality_beside_matches():
    path = ARCHIVES[3]
    data = path.read_bytes()
    index = fqxv.open_index(path)
    want = fqxv.read_qualities(path)
    first = index.groups()[0].read_count
    start, end = index.stream_range(0, "quality")
    coded = data[start:end]
    assert fqxv.quality_needs_matches_bytes(coded) and fqxv.quality_needs_table_bytes(
        coded
    )
    other = slice(*index.stream_range(0, "names"))
    assert not fqxv.quality_needs_matches_bytes(data[other])
    reader = fqxv.SequenceReader(index, data[: fqxv.SequenceReader.MAX_HEADER])

    def fetch(a, b):
        return data[a:b]

    assert reader.qualities(0, fetch) == want[:first]
    seqs, quals = reader.sequences_and_qualities(0, fetch)
    assert quals == want[:first] and seqs == fqxv.read_sequences(path, groups=[0])
    # The bases alone are not enough, and would give wrong qualities.
    table_ranges = index.quality_table_ranges()
    assert table_ranges is not None
    table = data[slice(*table_ranges[0])]
    with pytest.raises(fqxv.FqxvError, match="SequenceReader"):
        index.decode_qualities_with_table(coded, seqs, table)

    def broken(a, b):
        raise KeyError("no network")

    with pytest.raises(KeyError):
        reader.qualities(0, broken)


@pytest.mark.parametrize("archive", ARCHIVES[1:], ids=lambda p: p.stem)
def test_remote(archive):
    httpd = _RangeServer(str(FIXTURES))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        host, port = httpd.server_address[:2]
        url = f"http://{host}:{port}/{archive.name}"
        whole = fields(fqxv.open(archive))
        arc = remote.open_index(url, tail=16)
        assert [tuple(r) for r in arc.records()] == whole
        assert arc.names() == [r[0] for r in whole]
        assert arc.qualities() == [r[2] for r in whole]
        assert arc.sequences(groups=[1]) == fqxv.read_sequences(archive, groups=[1])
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
