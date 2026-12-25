"""Archives whose qualities are coded from a quality table (the hidden
``--static-quality``): whole-archive decode, local projection and remote projection
must all read them, from either copy of the table.

Run after ``maturin develop``:  pytest crates/fqxv-python/tests/test_static_quality.py
"""
import os
import random
import subprocess

import pytest

import fqxv
import fqxv.remote as remote

from test_remote import _RangeHandler, _fqxv_cli, server  # noqa: F401  (pytest fixture)


@pytest.fixture(scope="session")
def archive(tmp_path_factory):
    """Paired reads whose four quality values follow the bases, which only the
    table-driven coder can use, so that a table pays for itself in 8,000 reads."""
    cli = _fqxv_cli()
    if cli is None:
        pytest.skip("fqxv CLI not found (set FQXV_BIN or build the workspace)")
    d = tmp_path_factory.mktemp("static")
    rng = random.Random(77)
    quality = {"A": "F", "C": ":", "G": ",", "T": "F"}
    paths = [d / "r1.fastq", d / "r2.fastq"]
    handles = [p.open("w") for p in paths]
    for i in range(12_000):
        for mate, fh in enumerate(handles):
            seq = "".join(rng.choices("ACGT", k=100))
            qual = "".join(quality[b] if rng.random() > 0.05 else "#" for b in seq)
            fh.write(f"@spot{i}/{mate + 1}\n{seq}\n+\n{qual}\n")
    for fh in handles:
        fh.close()
    out = d / "reads.fqxv"
    subprocess.run(
        [cli, "--quiet", "compress", "--static-quality", "--block-reads", "8000"]
        + [str(p) for p in paths]
        + ["-o", str(out)],
        check=True,
        capture_output=True,
    )
    return str(out)


def test_inspect_reports_the_table(archive):
    info = fqxv.inspect(archive)
    assert info.static_quality
    assert info.quality_table_bytes > 0
    assert info.static_quality_blocks == info.blocks == 3


def test_local_projection_matches_a_full_decode(archive):
    local = list(fqxv.open(archive))
    assert len(local) == 24_000
    assert fqxv.read_qualities(archive) == [r.quality for r in local]
    assert fqxv.read_qualities(archive, groups=[1]) == [r.quality for r in local[8000:16000]]
    block = fqxv.read_block(archive, 2)
    assert [(r.name, r.sequence, r.quality) for r in block] == [
        (r.name, r.sequence, r.quality) for r in local[16000:]
    ]
    assert [r.quality for r in fqxv.open(archive, streams="quality")] == [r.quality for r in local]


def test_remote_projection_fetches_the_table_once(server, archive):
    local = list(fqxv.open(archive))
    arc = remote.RemoteArchive.open(server)
    assert arc.qualities() == [r.quality for r in local]
    assert arc.qualities(groups=[2]) == [r.quality for r in local[16000:]]
    assert [tuple(r) for r in arc.records(groups=[0])] == [
        (r.name, r.sequence, r.quality) for r in local[:8000]
    ]
    assert arc.bytes_fetched < 2 * os.path.getsize(archive)


def test_either_copy_of_the_table_is_enough(archive, tmp_path):
    index = fqxv.open_index(archive)
    ranges = index.quality_table_ranges()
    assert ranges is not None and len(ranges) == 2
    data = bytearray(open(archive, "rb").read())
    want = [r.quality for r in fqxv.open(archive)]
    for start, end in ranges:
        bad = bytearray(data)
        bad[(start + end) // 2] ^= 0x20
        path = tmp_path / "bad.fqxv"
        path.write_bytes(bad)
        assert [r.quality for r in fqxv.open(str(path))] == want
        assert fqxv.read_qualities(str(path)) == want
        with pytest.raises(fqxv.FqxvError):
            fqxv.verify(str(path))
    both = bytearray(data)
    for start, end in ranges:
        both[(start + end) // 2] ^= 0x20
    path = tmp_path / "both.fqxv"
    path.write_bytes(both)
    with pytest.raises(fqxv.FqxvError):
        list(fqxv.open(str(path)))
    with pytest.raises(fqxv.FqxvError):
        fqxv.read_qualities(str(path))
