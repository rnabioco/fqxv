# Installation

[![Bioconda](https://img.shields.io/conda/vn/bioconda/fqxv?label=bioconda)](https://anaconda.org/bioconda/fqxv)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/fqxv?label=downloads)](https://anaconda.org/bioconda/fqxv)
[![PyPI](https://img.shields.io/pypi/v/fqxv)](https://pypi.org/project/fqxv/)

## Bioconda

`fqxv` is packaged on [Bioconda](https://bioconda.github.io/), which is the
easiest way to get it.

With [pixi](https://pixi.sh), to install the command for your user:

```bash
pixi global install -c conda-forge -c bioconda fqxv
```

To add it to a pixi project instead, the project has to list the `bioconda` channel, or
`pixi add` fails with `requested unavailable channel`:

```bash
pixi workspace channel add bioconda
pixi add bioconda::fqxv
```

With `conda` (or `mamba`/`micromamba`). Bioconda needs the `conda-forge`
channel alongside it:

```bash
conda install -c conda-forge -c bioconda fqxv
```

Pin the version for reproducibility:

```bash
pixi add "bioconda::fqxv==0.9.0"
```

Or declare it in a `pixi.toml` / `environment.yml`:

```toml
# pixi.toml
[workspace]
channels = ["conda-forge", "bioconda"]

[dependencies]
fqxv = { version = "==0.9.0", channel = "bioconda" }
```

```yaml
# environment.yml
channels: [conda-forge, bioconda]
dependencies:
  - fqxv=0.9.0
```

Archives written by one release stay readable by later ones, whichever version you pin.

## Containers

[BioContainers](https://biocontainers.pro/) publishes a Docker and Singularity image of
every Bioconda release.

```bash
# Docker / Podman
docker run --rm -v "$PWD:/data" -w /data \
  quay.io/biocontainers/fqxv:0.9.0--hfa8f182_0 fqxv compress reads.fastq.gz

# Singularity / Apptainer
singularity run \
  https://depot.galaxyproject.org/singularity/fqxv:0.9.0--hfa8f182_0 fqxv --help
```

There is no `latest` tag, so you have to name a full `<version>--<build>` tag. The tags
are listed on [quay.io](https://quay.io/repository/biocontainers/fqxv?tab=tags). A new
release can take a day or two to appear there.

The image holds only the `fqxv` command. Mount your working directory, as `-v` does above;
Singularity mounts `$PWD` by default.

## Nextflow

In [Nextflow](https://www.nextflow.io/), point a process at the image directly
or let the `conda` directive resolve it:

```groovy
process FQXV_COMPRESS {
    container 'quay.io/biocontainers/fqxv:0.9.0--hfa8f182_0'
    // or: conda 'bioconda::fqxv=0.9.0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.fqxv")

    script:
    """
    fqxv compress ${reads} -o ${meta.id}.fqxv --verify --threads ${task.cpus}
    """
}
```

Pass `--threads ${task.cpus}` to keep `fqxv` within the cores that the executor allocated.
The archive is the same on any number of threads. `--verify` decodes each new archive before
reporting success, which is worth the time in a pipeline that deletes its FASTQ afterwards.
The default mode needs much more memory than `--fast` on large inputs (see [Choosing a
mode](../cli/compress.md#choosing-a-mode)).

The same image and Bioconda package work with Snakemake, WDL and CWL.

## Prebuilt binaries

Every release has a `fqxv` binary for each platform to its [GitHub
Release](https://github.com/rnabioco/fqxv/releases), plus a `SHA256SUMS.txt`:

| Asset | Platform |
| --- | --- |
| `fqxv-vX.Y.Z-x86_64-unknown-linux-musl.tar.gz` | Linux x86-64 (static, any distro) |
| `fqxv-vX.Y.Z-aarch64-unknown-linux-musl.tar.gz` | Linux arm64 (static) |
| `fqxv-vX.Y.Z-x86_64-apple-darwin.tar.gz` | macOS Intel |
| `fqxv-vX.Y.Z-aarch64-apple-darwin.tar.gz` | macOS Apple silicon |
| `fqxv-vX.Y.Z-x86_64-pc-windows-msvc.zip` | Windows x86-64 |

```bash
VER=v0.12.0  # the latest release tag
curl -LO https://github.com/rnabioco/fqxv/releases/download/$VER/fqxv-$VER-x86_64-unknown-linux-musl.tar.gz
tar xzf fqxv-$VER-x86_64-unknown-linux-musl.tar.gz
mv fqxv ~/.local/bin/
```

One binary runs on old and new CPUs, and uses AVX2 or AVX-512 where the CPU has them.
Windows is available only this way.

## Building from source

You need Rust 1.95 or later. To install the latest code from the repository into
`~/.cargo/bin`:

```bash
cargo install --git https://github.com/rnabioco/fqxv fqxv-cli
fqxv --version
```

Or build a checkout:

```bash
git clone https://github.com/rnabioco/fqxv.git
cd fqxv
cargo build --release          # the binary is target/release/fqxv
```

On x86-64 Linux a build in a checkout links with `lld`, which must be installed, and the
binary needs a CPU with AVX2.

The Rust crates are not on crates.io. To use them as a library, see [Using the
crates](../design/index.md#using-the-crates).

## Python

A separate, read-only package reads `.fqxv` archives from Python (see the [Python
API](../python/index.md)):

```bash
uv pip install fqxv
```

Install both this and the command if you want to compress in the shell and read archives in
Python.
