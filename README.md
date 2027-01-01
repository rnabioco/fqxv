# 🗜️ fqxv

[![Bioconda](https://img.shields.io/conda/vn/bioconda/fqxv?label=bioconda)](https://anaconda.org/bioconda/fqxv)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/fqxv?label=downloads)](https://anaconda.org/bioconda/fqxv)
[![PyPI](https://img.shields.io/pypi/v/fqxv)](https://pypi.org/project/fqxv/)
[![License](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](#license)

`fqxv` compresses FASTQ files into `.fqxv` archives for storage. It needs no reference genome,
keeps every read exactly, and works on Illumina, MGI, PacBio and Nanopore reads, single-end,
paired-end or single-cell. [Documentation](https://rnabioco.github.io/fqxv/).

![fqxv compress and decompress demo](docs/images/readme.gif)

By default you get back the same read names, sequences, quality scores and read order. A
repeated name on the `+` line is dropped and Windows line endings become Unix ones. Archives
are checksummed, and the same input gives the same bytes on any number of threads.

## Results

Compression ratio on whole files with v0.12.0, against the strongest other tool for that
data ([full benchmarks](docs/benchmarks.md),
[all datasets](bench/RESULTS.md)):

| Platform | fqxv | best alternative | gzip |
| --- | ---: | ---: | ---: |
| Illumina NovaSeq 6000 (binned quality) | **35.0×** | SPRING 25.3× | 5.0× |
| Illumina NovaSeq X (*Arabidopsis* WGS, binned quality) | **28.0×** | SPRING 16.1× | 6.2× |
| Illumina GAIIx (full-range quality) | **12.8×** | SPRING 10.0× | 3.7× |
| Illumina MiSeq (*E. coli* WGS) | **7.9×** | SPRING 7.3× | 2.9× |
| PacBio HiFi (*E. coli*, Sequel II, ~300×) | **5.1×** | CoLoRd 4.7× | 2.3× |
| PacBio HiFi (Revio WGS) | **38.5×** | CoLoRd 31.7× | 9.3× |
| Oxford Nanopore (MinION) | **3.4×** | CoLoRd 3.2× | 1.9× |
| Oxford Nanopore (PromethION) | **6.6×** | CoLoRd 6.0× | 2.6× |

The Illumina rows use `--renumber`, which discards read order and replaces names with
numbers (mates stay together; v0.12.0, which was measured, calls it `--order shuffle`). SPRING
also reorders, but keeps names. The default, which keeps order and names, is still ahead of
SPRING on NovaSeq 6000 (28.2×), NovaSeq X (21.7×), GAIIx (10.7×) and MiSeq (7.6×). The long-read rows use the default, which keeps both, and compare
with CoLoRd at its best-ratio preset (`-p ratio -q org`). On MGI/BGISEQ data SPRING is still
smaller.

**The default needs memory and time.** On a 30x human genome with 32 threads it made a
10.0 GB archive with a peak of 38 GB of memory in about 18 minutes. `--fast` made a 31.6 GB
one with 10 GB in about 5. Use `--fast` on smaller machines.

`fqxv` can also decompress from a pipe (`… | fqxv decompress -`) and fetch only the read names
or sequences of an archive over HTTP. See the [format
comparison](docs/format-comparison.md) with gzip, zstd, SPRING, CoLoRd, CRAM and SRA.

## Install

Install via [Bioconda](https://bioconda.github.io/):

```bash
pixi global install -c conda-forge -c bioconda fqxv
# or: conda install -c conda-forge -c bioconda fqxv
```

To add it to a pixi project, add the channel first: `pixi workspace channel add bioconda`,
then `pixi add bioconda::fqxv`.

Or download a prebuilt binary. Every release has a `fqxv`
(Linux x86-64/arm64, macOS Intel/Apple silicon, Windows x86-64) plus a
`SHA256SUMS.txt` to its
[GitHub Release](https://github.com/rnabioco/fqxv/releases):

```bash
VER=v0.12.0  # the latest release tag
curl -LO https://github.com/rnabioco/fqxv/releases/download/$VER/fqxv-$VER-x86_64-unknown-linux-musl.tar.gz
tar xzf fqxv-$VER-x86_64-unknown-linux-musl.tar.gz && mv fqxv ~/.local/bin/
```

Or build from source with Cargo (Rust 1.95+):

```bash
cargo install --git https://github.com/rnabioco/fqxv fqxv-cli
```

### Containers

Because fqxv is on Bioconda, [BioContainers](https://biocontainers.pro/)
publishes a Docker and Singularity image of every release.

```bash
# Docker / Podman
docker run --rm quay.io/biocontainers/fqxv:0.9.0--hfa8f182_0 fqxv --help

# Singularity / Apptainer
singularity run \
  https://depot.galaxyproject.org/singularity/fqxv:0.9.0--hfa8f182_0 fqxv --help
```

There is no `latest` tag, so name a full `<version>--<build>` tag from
[quay.io](https://quay.io/repository/biocontainers/fqxv?tab=tags). A new release can take a
day or two to appear there.

### Python

A separate, read-only Python package reads `.fqxv` archives (compression is done by the
command):

```bash
uv pip install fqxv
```

[Installation](https://rnabioco.github.io/fqxv/getting-started/installation/) covers
[Nextflow](https://rnabioco.github.io/fqxv/getting-started/installation/#nextflow), all
binaries and building from source.

## Usage

```bash
fqxv compress reads.fastq.gz                               # writes reads.fqxv
fqxv decompress reads.fqxv -o reads.fastq
fqxv compress R1.fq.gz R2.fq.gz -o sample.fqxv             # paired-end in one archive
fqxv decompress sample.fqxv --split out                    # out_R1.fastq.gz, out_R2.fastq.gz
```

`--fast` needs much less time and memory and makes a larger archive. `--verify` decodes a new
archive before reporting success, and `--rm-source` also deletes the source once the two have
been compared. Quality is lossless unless you ask for `--lossy-quality`. See
the [command reference](https://rnabioco.github.io/fqxv/cli/) or `fqxv --help`.

**Older releases cannot read most new archives**, so upgrade everywhere they will be read.
This release reads every archive that older ones wrote. See [which archives older releases can
read](docs/cli/compress.md#reading-archives-with-fqxv-08).

## Acknowledgments

`fqxv` builds on a large body of prior work. Everything here is a clean-room
implementation from public specifications and papers. No third-party source is
vendored, with one deliberate exception for the cryptographic primitives behind
optional archive encryption (see [`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md)).
These projects and their authors made it possible, and we cross-checked
against several of them for correctness:

- **htscodecs** ([samtools/htscodecs](https://github.com/samtools/htscodecs),
  James Bonfield / Genome Research Ltd) and the [CRAM 3.1 codecs
  spec](https://samtools.github.io/hts-specs/CRAMcodecs.pdf): the reference for
  our rANS Nx16 coder, fqzcomp quality model, and name tokenizer.
- **fqzcomp** (James Bonfield): the quality-score context model our
  `fqxv-fqzcomp` codec is modeled on.
- **noodles** ([zaeleus/noodles](https://github.com/zaeleus/noodles),
  Michael Macias): Rust CRAM codec implementation we cross-checked test vectors
  against.
- **rANS / ryg_rans**: asymmetric numeral systems (Jarek Duda), `ryg_rans` (Fabien Giesen, public
  domain / CC0) and the range-coder design of Eugene Shelwien underpin our entropy coders.
- **SPRING** (Chandak et al., *Bioinformatics* 2019) and **PgRC2** (Kowalski &
  Grabowski, *Bioinformatics* 2025): the algorithmic references for the
  read-reordering engine.
- **CoLoRd** (Kokot et al., *Nature Methods* 2022) and **minimap2** / **miniasm**
  (Heng Li, *Bioinformatics* 2018 / 2016): the references for the long-read
  quality-binning tables and the long-read overlap work.

See [`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md) for licenses and full
attribution.

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or
[MIT license](LICENSE-MIT) at your option.
