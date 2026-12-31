"""Archives whose qualities are coded from a quality table (the hidden
``--static-quality``): whole-archive decode, local projection and remote projection
must all read them, from either copy of the table.

Run after ``maturin develop``:  pytest crates/fqxv-python/tests/test_static_quality.py
"""

import os
import pathlib
import random
import subprocess

import fqxv
import pytest
from fqxv import remote
from test_remote import _RangeHandler, server  # noqa: F401  (pytest fixture)


def _compress(cli, tmp_path_factory, name, fifth_value_from=None):
    """Paired reads whose four quality values follow the bases, which only the
    table-driven coder can use, so that a table pays for itself in 8,000 reads.
    From spot ``fifth_value_from`` on, some qualities take a fifth value, which the
    table cannot code."""
    d = tmp_path_factory.mktemp(name)
    rng = random.Random(77)
    quality = {"A": "F", "C": ":", "G": ",", "T": "F"}
    paths = [d / "r1.fastq", d / "r2.fastq"]
    handles = [p.open("w") for p in paths]
    for i in range(12_000):
        rare = "I" if fifth_value_from is not None and i >= fifth_value_from else "#"
        for mate, fh in enumerate(handles):
            seq = "".join(rng.choices("ACGT", k=100))
            qual = "".join(
                quality[b] if rng.random() > 0.05 else rng.choice("#" + rare)
                for b in seq
            )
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


@pytest.fixture(scope="session")
def archive(tmp_path_factory, fqxv_cli):
    """Three row groups, all coded from the table."""
    return _compress(fqxv_cli, tmp_path_factory, "static")


@pytest.fixture(scope="session")
def mixed_archive(tmp_path_factory, fqxv_cli):
    """Three row groups: two coded from the table, and a last one that the table
    cannot code, which keeps the adaptive coder."""
    return _compress(fqxv_cli, tmp_path_factory, "mixed", fifth_value_from=8_000)


def test_inspect_reports_the_table(archive):
    info = fqxv.inspect(archive)
    assert info.static_quality
    assert info.quality_table_bytes > 0
    assert info.static_quality_blocks == info.blocks == 3


def test_local_projection_matches_a_full_decode(archive):
    local = list(fqxv.open(archive))
    assert len(local) == 24_000
    assert fqxv.read_qualities(archive) == [r.quality for r in local]
    assert fqxv.read_qualities(archive, groups=[1]) == [
        r.quality for r in local[8000:16000]
    ]
    block = fqxv.read_block(archive, 2)
    assert [(r.name, r.sequence, r.quality) for r in block] == [
        (r.name, r.sequence, r.quality) for r in local[16000:]
    ]
    assert [r.quality for r in fqxv.open(archive, streams="quality")] == [
        r.quality for r in local
    ]


def test_remote_projection_fetches_the_table_once(server, archive):  # noqa: F811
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
    data = bytearray(pathlib.Path(archive).read_bytes())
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


def test_a_block_that_needs_no_table_is_read_without_it(mixed_archive, tmp_path):
    info = fqxv.inspect(mixed_archive)
    assert (info.blocks, info.static_quality_blocks) == (3, 2)
    want = [(r.name, r.sequence, r.quality) for r in fqxv.read_block(mixed_archive, 2)]
    assert len(want) == 8000
    data = bytearray(pathlib.Path(mixed_archive).read_bytes())
    table_ranges = fqxv.open_index(mixed_archive).quality_table_ranges()
    assert table_ranges is not None
    for start, end in table_ranges:
        data[(start + end) // 2] ^= 0x20
    path = str(tmp_path / "both.fqxv")
    with open(path, "wb") as fh:
        fh.write(data)
    # Neither copy of the table is left. The block that was not coded from it
    # still reads, as `decompress --recover` would have it; the others do not.
    got = [(r.name, r.sequence, r.quality) for r in fqxv.read_block(path, 2)]
    assert got == want
    assert fqxv.read_qualities(path, groups=[2]) == [q for _, _, q in want]
    for group in (0, 1):
        with pytest.raises(fqxv.FqxvError):
            fqxv.read_block(path, group)
        with pytest.raises(fqxv.FqxvError):
            fqxv.read_qualities(path, groups=[group])


def test_an_archive_without_a_table_has_none_to_verify(
    mixed_archive, tmp_path, fqxv_cli
):
    plain = str(tmp_path / "plain.fqxv")
    subprocess.run(
        [
            fqxv_cli,
            "--quiet",
            "decompress",
            mixed_archive,
            "-o",
            str(tmp_path / "reads.fastq"),
        ],
        check=True,
        capture_output=True,
    )
    subprocess.run(
        [fqxv_cli, "--quiet", "compress", str(tmp_path / "reads.fastq"), "-o", plain],
        check=True,
        capture_output=True,
    )
    index = fqxv.open_index(plain)
    assert index.quality_table_ranges() is None
    with pytest.raises(fqxv.FqxvError):
        index.verify_quality_table(b"")
