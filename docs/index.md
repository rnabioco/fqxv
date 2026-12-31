# 🗜️ fqxv

[![Bioconda](https://img.shields.io/conda/vn/bioconda/fqxv?label=bioconda)](https://anaconda.org/bioconda/fqxv)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/fqxv?label=downloads)](https://anaconda.org/bioconda/fqxv)
[![PyPI](https://img.shields.io/pypi/v/fqxv)](https://pypi.org/project/fqxv/)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](https://github.com/rnabioco/fqxv#license)

`fqxv` compresses FASTQ files into `.fqxv` archives for storage. It needs no reference genome,
keeps every read exactly, and makes smaller files than gzip. It works on Illumina, MGI,
PacBio and Nanopore reads, single-end, paired-end or single-cell.

![fqxv compress and decompress demo](images/readme.gif)

```bash
fqxv compress reads.fastq.gz                  # writes reads.fqxv
fqxv decompress reads.fqxv -o reads.fastq.gz
```

## What is kept

By default you get back the same read names and descriptions, sequences, quality scores and
read order. There are three differences from the input file:

- a repeated name on the `+` line is dropped, leaving a bare `+`;
- Windows line endings become Unix line endings;
- a gzipped input is not rebuilt byte for byte. The FASTQ text inside it is what is kept.

You can also give something up for a smaller archive. [`--quality-bin` and
`--max-lossy`](cli/compress.md#lossy-quality-binning) round quality scores, and [`--order
shuffle`](cli/compress.md#discarding-order-and-names) discards read order and names.

Archives are checksummed, and [`--verify`](cli/compress.md#verifying-on-write) decodes a new
archive before you delete the source. The same input gives the same archive bytes on any
number of threads.

## How small

Compression ratio of the default lossless mode on whole files, against gzip (v0.12.0):

| Data | fqxv | gzip |
| --- | ---: | ---: |
| Illumina NovaSeq 6000 (binned quality) | 28.2× | 5.0× |
| Illumina NovaSeq X (*Arabidopsis* WGS, binned quality) | 21.7× | 6.2× |
| Illumina GAIIx (full-range quality) | 10.7× | 3.7× |
| Illumina MiSeq (*E. coli* WGS) | 7.6× | 2.9× |
| PacBio HiFi (Revio WGS) | 38.5× | 9.3× |
| PacBio HiFi (*E. coli*, Sequel II, ~300×) | 5.1× | 2.3× |
| Oxford Nanopore (MinION) | 3.4× | 1.9× |
| Oxford Nanopore (PromethION) | 6.6× | 2.6× |

Your ratios depend on platform, coverage and quality encoding. `fqxv compress --estimate`
predicts the size for your own file. [Benchmarks](benchmarks.md) compares other tools.

## Time and memory

The default searches for redundancy across reads, which takes memory. On a 30x human genome
with 32 threads:

| Mode | Archive | Peak memory | Compress |
| --- | ---: | ---: | ---: |
| default | 9.97 GB | 37.9 GB | 18 min 7 s |
| `--fast` | 31.65 GB | 10.2 GB | 4 min 41 s |

Use `--fast` on smaller machines. See [Choosing a mode](cli/compress.md#choosing-a-mode).

## Install

```bash
pixi global install -c conda-forge -c bioconda fqxv   # Bioconda
conda install -c conda-forge -c bioconda fqxv         # or conda / mamba
uv pip install fqxv                                   # read-only Python package
```

[Installation](getting-started/installation.md) also covers containers, Nextflow, prebuilt
binaries and building from source.

!!! warning "Older releases cannot read most new archives"

    Upgrade everywhere your archives will be read. This release reads every archive that
    older releases wrote. See [which archives older releases can
    read](cli/compress.md#reading-archives-with-fqxv-08).

## Next

- [Quick Start](getting-started/quickstart.md): compress, inspect, decompress
- [CLI Reference](cli/index.md): every command and option
- [Python API](python/index.md): read archives from Python
- [Format comparison](format-comparison.md): how `.fqxv` differs from gzip, zstd, SPRING,
  CoLoRd, CRAM and `.sra`
- [Design](design/index.md): the codecs and the file format
