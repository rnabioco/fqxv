"""The properties of `Info`, `Index`, `GroupLoc` and `Estimate`, on the golden fixtures."""

import pathlib

import fqxv
import pytest

FIXTURES = pathlib.Path(__file__).resolve().parents[2] / "fqxv" / "tests" / "fixtures"
ENCRYPTED_FEATURE = 1 << 1


def _crc32c(data):
    """CRC-32C (Castagnoli), bit by bit: a second opinion on the footer's checksums."""
    crc = 0xFFFFFFFF
    for byte in data:
        crc ^= byte
        for _ in range(8):
            crc = (crc >> 1) ^ (0x82F63B78 if crc & 1 else 0)
    return crc ^ 0xFFFFFFFF


def test_info_of_a_single_end_archive():
    info = fqxv.inspect(FIXTURES / "plain_se.fqxv")
    assert info.group_size == 1
    assert info.member_labels == []
    assert info.keep_order and not info.reordered
    assert not info.regenerated_names
    assert info.plus_normalized
    assert info.seq_order > 0
    assert info.required_features == 0


def test_info_of_a_paired_archive():
    info = fqxv.inspect(FIXTURES / "paired_labels.fqxv")
    assert info.group_size == 2
    assert len(info.member_labels) == 2
    assert all(isinstance(label, str) and label for label in info.member_labels)


def test_info_quality_binning_tells_lossy_from_lossless():
    lossless = fqxv.inspect(FIXTURES / "plain_se.fqxv").quality_binning
    assert fqxv.inspect(FIXTURES / "bin8.fqxv").quality_binning != lossless


def test_info_required_features_of_an_encrypted_archive():
    info = fqxv.inspect(FIXTURES / "encrypted.fqxv")
    assert info.required_features & ENCRYPTED_FEATURE


def test_index_locations_and_checksums():
    path = FIXTURES / "multiblock.fqxv"
    data = path.read_bytes()
    index = fqxv.open_index(path)
    assert index.whole_file_crc == fqxv.inspect(path).whole_file_crc

    groups = index.groups()
    offsets = [g.block_offset for g in groups]
    assert len(groups) > 1
    assert offsets == sorted(set(offsets))
    assert 0 < offsets[0] and offsets[-1] < len(data)

    for number, group in enumerate(groups):
        for stream in ("names", "sequence", "quality"):
            start, end = index.stream_range(number, stream)
            assert group.block_offset <= start <= end <= len(data)
            assert index.stream_crc(number, stream) == _crc32c(data[start:end])

    with pytest.raises(fqxv.FqxvError):
        index.stream_crc(len(groups), "names")


def test_estimate_raw_bytes(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text("@r\nACGTACGT\n+\nIIIIIIII\n" * 100)
    estimate = fqxv.estimate(str(fastq))
    assert estimate.exhausted
    # At least the bases and their qualities; names and line ends come on top.
    assert estimate.raw_bytes > 2 * estimate.sample_bases
    assert estimate.raw_bytes <= fastq.stat().st_size
