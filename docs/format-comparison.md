# Format comparison

Where `fqxv` sits among the formats people use to store FASTQ. This page compares
**capabilities and guarantees**; for compression ratios and throughput on real
data, see [Benchmarks](benchmarks.md).

FASTQ archiving splits into a few families:

- **General-purpose byte compressors**: `gzip` (`.fastq.gz`), `zstd`, `xz`. They
  compress the FASTQ *bytes* without parsing them. Everything round-trips because
  nothing is interpreted, but they gain nothing from FASTQ structure (the three
  streams, the small quality alphabet, cross-read redundancy).
- **FASTQ-specialized compressors**: `fqz_comp`, `SPRING`. They split names /
  sequence / quality and model each; SPRING additionally reorders reads to expose
  cross-read redundancy.
- **Long-read specialized**: `CoLoRd`. Codes each long read against a similar
  earlier read (overlap + edit script), the dominant lever at high coverage.
- **Reference / repository formats**: `CRAM` (needs the alignment and a reference
  genome) and the native `.sra` of NCBI (the columnar archive SRA distributes). Different
  category: not something you run over a raw FASTQ file.

`fqxv` is a FASTQ compressor for both short and long reads. It needs no reference.

## Capability matrix

| | Reference-free | Lossless seq+qual | Preserves order + names | Deterministic[^det] | Forward streaming[^stream] | Seekable random access[^ra] | Integrity + recovery[^crc] | Long-read overlap |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`fqxv`** | ✓ | ✓ | ✓ (default) | **✓** | ✓ | ✓ | ✓ | ✓ |
| `gzip` (`.fastq.gz`) | ✓ | ✓[^blind] | ✓[^blind] | ✓ | ✓ | — | CRC only | — |
| `zstd` / `xz` | ✓ | ✓[^blind] | ✓[^blind] | ✓ | ✓ | —[^xz] | checksum only | — |
| `fqz_comp` | ✓ | configurable[^fqz] | ✓ | — | ✓ | — | — | — |
| `SPRING` | ✓ | ✓ (reordered) | **✗ (reorders)** | — | ✗[^spring] | — | — | — |
| `CoLoRd` | ✓ | ✓ (`-q org`) | ✓ | — | ✗ | — | — | ✓ |
| `CRAM` | **✗ (needs reference)** | configurable | ✓ | — | ✗[^seekonly] | ✓ | ✓ | n/a (aligned) |
| `SRA` / VDB | ✓ | **✗ (`.sralite`; not byte-exact)**[^sra] | ✓[^sra] | — | ✗[^seekonly] | ✓ | ✓ | n/a |

[^det]: **Deterministic** = the archive is byte-identical on any number of threads. The
    others run on one thread or do not promise this.
[^stream]: **Forward streaming** = decompresses from a pipe as the bytes arrive (e.g. `aws s3
    cp s3://bkt/reads.fqxv - | fqxv decompress -`). For long-read archives with grouped reads,
    `fqxv` holds reads back to restore their order, in a temporary file above 2 GiB
    (`--any-order` avoids that), and default short-read archives keep a reference in memory
    that grows with the file. `SPRING` and `CoLoRd` need scratch disk and several passes;
    `CRAM` and `SRA` need a source they can seek in.
[^ra]: **Seekable random access** = fetch one block, or only the read names, with range
    requests, without decompressing the whole file. `CRAM` (`.crai`) and `SRA` also offer
    random access.
[^seekonly]: Random access only, from a local file or HTTP ranges with an index. The usual SRA
    workflow (`prefetch`) downloads the whole file first.
[^sra]: NCBI distributes a full-quality form (`.sra`) and a Lite form (`.sralite`) that keeps
    one quality value per read. Neither promises a byte-exact FASTQ.
[^spring]: `SPRING` needs a scratch directory (about 10 to 30% of the input, more when lossy),
    so it cannot stream from a pipe.
[^crc]: **Integrity + recovery** = every part of the file has a checksum, and the intact parts
    of a damaged file can still be read. General compressors can detect damage but cannot
    read past it.
[^blind]: General compressors do not parse FASTQ, so they keep everything, and cannot use its
    structure to make the file smaller.
[^xz]: `xz` and `zstd` can be written in seekable blocks, but neither can fetch only the
    names or sequences of a FASTQ.
[^fqz]: `fqz_comp` can run losslessly, but its quality model is lossy by default, and it
    failed the content check on both Illumina [benchmark](benchmarks.md) sets.

## What sets fqxv apart

- **The same bytes on any number of threads**, so archives can be compared by checksum.
- **Checked on the way out.** Each block has a checksum of its decompressed content, so a
  wrong decompression is an error and not wrong reads. `compress --verify` checks a new
  archive in full.
- **Streaming and random access.** It decompresses from a pipe as data arrives, and can also
  fetch only the read names, sequences or qualities from object storage with range requests.
  `CRAM` and `SRA` offer random access only, and the others neither.
- **Damage stays local.** `decompress --recover` reads the intact blocks of a damaged file.

## Modes

| Mode | Size | Read order | Names | Sequence and quality |
| --- | --- | --- | --- | --- |
| default | smallest that keeps everything | kept | kept | kept |
| `--fast` | larger | kept | kept | kept |
| `--order shuffle` | smallest | discarded | replaced by numbers | kept (mates stay together) |

Lossy quality (`--quality-bin`, or `--max-lossy`) can be added to any of these.

## Choosing a format

- **A lossless archive for storage:** `fqxv`, or `fqxv --fast` on smaller machines.
- **Reading from S3 or HTTP:** `fqxv` streams from a pipe and can fetch single columns.
- **Smallest short-read archive:** `fqxv --order shuffle` or `SPRING`. On both
  [benchmark](benchmarks.md) sets `fqxv` was smaller, in shuffle mode and in the default
  mode, which keeps order. `SPRING` wins on an MGI/BGISEQ set.
- **Long reads:** on PacBio HiFi `fqxv` was the smallest on every set, by 17% on an
  ordinary-coverage Revio WGS run, 7% on a ~300× Sequel II set and 10% on a Revio amplicon
  set. On Nanopore `fqxv` was 8% smaller on a MinION run and 9% on a PromethION run, and
  decompressed more slowly. `CoLoRd` needs less memory, and at its best ratio compresses
  faster than the `fqxv` default on two of five sets and slower than `--fast` on all five.
- **Aligned reads with a reference genome:** `CRAM` is made for that.
- **Readable by anything:** `.fastq.gz`, which is the largest.
