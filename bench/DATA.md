# Benchmark data and scratch setup

Where the benchmark data lives, how to get it, and how to run on it. The harness itself
(tools, suites, the `rt` column, release check) is described in [README.md](README.md).
Commands run from the repo root.

## Rules on the cluster

- Fetching, building, compressing and timing each run in their own Slurm allocation, named
  with both `-J` and `--comment`. Never on the login node or in an interactive session.
  `submit_parallel.sh` is the exception: it only submits jobs, so run it from a login node.
- `/tmp` is node-local. Use it for work files and `CARGO_TARGET_DIR`; anything another job
  or node must see (binaries, inputs, results) goes under `$SCRATCH`.
- Never copy bulk data (FASTQ, BAM, `.sra`) into a repo or a worktree. Point at the shared
  directory with `FQXV_DATA_DIR`, or symlink.
- On a shared node, times are noisy. Quote times only from a node you had to yourself
  (`alone=yes` rows of a `submit_parallel.sh` run).

## Layout

Everything defaults to `${SCRATCH:-$HOME/scratch}/fqxv`:

| path | holds | override |
| --- | --- | --- |
| `data/` | the panel's FASTQ, uncompressed | `FQXV_DATA_DIR` |
| `tools/{bin,lib,src}/` | `fqzcomp5`, `PgRC`, `fqdigest`, `bamcmp` | `FQXV_TOOLS_DIR` |
| `results/` | the default results directory | `FQXV_RESULTS_DIR` |
| `results-<date>-<commit or tag>/` | a kept run (a naming habit, not set by any script) | `FQXV_RESULTS_DIR` |
| `corpus/` | robustness corpus, only if you make one (below) | `FQXV_CORPUS_DIR` |
| `<topic>/` | your own throwaway work, e.g. an A/B | |

Setting `SCRATCH` moves all of them. The pixi `bench` environment is not on scratch: it is
`.pixi/envs/bench` in the checkout that ran `pixi install -e bench`.

## Datasets

The source of truth is [`panels/datasets.tsv`](panels/datasets.tsv). Sizes are the
uncompressed FASTQ on disk (both mates for paired runs), about 27 GB in all.

| label | accession | instrument | reads | quality | GB | good for |
| --- | --- | --- | --- | --- | --- | --- |
| `ecoli_miseq` | SRR2627175 | MiSeq | paired | full-range | 2.5 | DNA resequencing; variant concordance and BAM round trip |
| `rnaseq_novaseq` | DRR174812 | NovaSeq 6000 | paired | binned | 11.2 | binned Illumina RNA-seq; decode scaling, `docs4m` |
| `rnaseq_fullrange` | SRR453566 | GAIIx | paired | full-range | 3.7 | full-range Illumina; release check, `docs4m` |
| `ecoli_ont` | DRR205413 | MinION | single | full-range | 0.6 | the only Nanopore set (~14 kb mean) |
| `ecoli_hifi` | ecoli_hifi (first 120k reads of SRR11434954) | Sequel II | single | 93 symbols | 3.1 | full-range HiFi quality, ~300x depth |
| `hifi_revio_wgs` | SRR36938642 | Revio | single | 7 symbols | 2.7 | current HiFi: the sequence stream dominates |
| `hifi_revio_amplicon` | SRR37533400 | Revio | single | 7 symbols | 1.3 | many near-identical long reads |
| `mgi_bgiseq_hard` | DRR732136 | BGISEQ-500 | single | 36 symbols | 0.2 | hardest short reads (137 bp); smallest file |
| `mgi_mirna_22bp` | SRR11412616 | BGISEQ-500 | single | full-range | 2.1 | 22 bp reads: names dominate |

A HiFi result measured only on `ecoli_hifi` is mostly a statement about full-range Sequel II
quality coding, so check Revio too. Quality alphabet of any file:
`pixi run -e bench qstats <file.fastq>`.

Not in the panel:

- **30x human** (HG001 NovaSeq, 53 GB of `.fastq.gz`): `FQXV_SUITES=human` downloads it into
  the job's `/tmp` on every run (needs ~120 GB there, 64 GB of memory) and keeps no copy.
- **`.sra` comparison**: [`panels/sra_panel.tsv`](panels/sra_panel.tsv); the full HiFi run is
  marked `large` and skipped.
- **Robustness corpus**: random ENA runs, not a fixed set; `bash bench/scripts/corpus.sh
  sample`, then `fetch` (see [README.md](README.md)). `sample -s SEED` seeds the draw.
- **Synthetic reads**: `tools/fqsim.rs`, no download.

## Set up

First look at what is there: `ls -lh ${SCRATCH:-$HOME/scratch}/fqxv/{data,tools/bin}`.
`fetch.sh` and `submit_parallel.sh` skip an accession that already has a
`<accession>*.fastq` in the data directory. To use someone else's copy, set `FQXV_DATA_DIR`
to it (read access is enough for benchmarking).

```bash
pixi install -e bench        # once per checkout, in an allocation

# fetch: everything missing, or name the accessions
srun -p rna -c 8 --mem 16G -t 8:00:00 -J fqxv-fetch --comment fqxv-fetch \
  pixi run -e bench bash bench/scripts/fetch.sh [ACCESSION ...]

# optional: fqzcomp5 and PgRC from source (without it fqzcomp5 records rt=miss)
srun -p rna -c 8 --mem 16G -t 1:00:00 -J fqxv-tools --comment fqxv-tools \
  pixi run -e bench build-tools
```

There is no per-platform fetch flag; pass that platform's accessions:

| platform | `fetch.sh` arguments |
| --- | --- |
| Illumina | `SRR2627175 DRR174812 SRR453566` |
| Nanopore | `DRR205413` |
| PacBio HiFi | `ecoli_hifi SRR36938642 SRR37533400` |
| BGI/MGI | `DRR732136 SRR11412616` |

`ecoli_hifi` downloads a ~44 GB run and keeps only the subsample. Single-end runs may be
named `<acc>.fastq` or `<acc>_0.fastq`; `release_check.sh` expects `<acc>.fastq`.
(`scripts/stage_hifi.sh` is an older way to get `ecoli_hifi`; use `fetch.sh`.)

**From a git worktree**, do not install a second environment. Borrow the main checkout's:

```bash
MAIN=$(dirname "$(git rev-parse --path-format=absolute --git-common-dir)")
export PATH="$MAIN/.pixi/envs/bench/bin:$PATH"          # fetch.sh, run_bench.sh
export FQXV_ENV="$MAIN/.pixi/envs/bench"                # submit_parallel.sh
```

## Run the suite

`submit_parallel.sh` builds the checkout, fetches what is missing and submits one job per
dataset and tool. It refuses a results directory that already holds a run. The jobs run the
scripts of this checkout, so leave it alone until `results.tsv` appears.

```bash
export FQXV_RESULTS_DIR=${SCRATCH:-$HOME/scratch}/fqxv/results-$(date +%Y%m%d)-$(git rev-parse --short HEAD)
pixi run -e bench bash bench/scripts/submit_parallel.sh            # the whole matrix

# narrower (pick one):
FQXV_DATASETS="ecoli_ont" pixi run -e bench bash bench/scripts/submit_parallel.sh     # by label
FQXV_ONLY=long pixi run -e bench bash bench/scripts/submit_parallel.sh                # long | short
FQXV_DATASETS="ecoli_ont" FQXV_TOOLS="fqxv-max colord-ratio" \
  pixi run -e bench bash bench/scripts/submit_parallel.sh
```

For one platform, list its labels in `FQXV_DATASETS`. `FQXV_DATASETS` and `FQXV_ONLY`
apply to the `matrix` suite only. The other suites and knobs are listed at the top of
[`scripts/submit_parallel.sh`](scripts/submit_parallel.sh); tool names are in
[`scripts/toolsets.sh`](scripts/toolsets.sh). `fqxv` there is `--fast`, `fqxv-max` is the
default mode. Paired datasets are measured on R1 (`FQXV_INPUT=cat` for R1+R2).

## Quick A/B on one file

For one platform's standard dataset, default and `--fast`, with a comparison against the
previous run, use the release check with a binary per side:

```bash
FQXV_BIN=$OLD FQXV_CHECK_ONLY=ont sbatch bench/slurm/release_check.sbatch
FQXV_BIN=$NEW FQXV_CHECK_ONLY=ont sbatch bench/slurm/release_check.sbatch   # after the first ends
```

`FQXV_CHECK_ONLY` takes `illumina`, `hifi`, `ont` and `mgi`. For any other file, keep the
two binaries on scratch and run both in one job:

```bash
srun -p rna -c 16 --mem 64G -t 1:00:00 -J fqxv-ab --comment fqxv-ab bash -c '
  set -euo pipefail
  d=$(mktemp -d /tmp/fqxv-ab.XXXXXX); trap "rm -rf $d" EXIT
  cp "$1" $d/in.fastq
  for bin in "$2" "$3"; do
    echo "== $bin"
    /usr/bin/time -f "compress %e s, %M KB" "$bin" compress $d/in.fastq -o $d/a.fqxv -f -q --threads 16
    stat -c "%s bytes" $d/a.fqxv
    /usr/bin/time -f "decompress %e s, %M KB" "$bin" decompress $d/a.fqxv -Z -q --threads 16 |
      cmp - <(sed "3~4s/.*/+/" $d/in.fastq) && echo "round trip ok"
  done' _ "${SCRATCH:-$HOME/scratch}/fqxv/data/DRR205413.fastq" "$OLD" "$NEW"
```

Add compress flags (`--fast`, `--quality-bin ont`) after `compress`; with lossy quality the
`cmp` is expected to fail. To build a side, compile on the compute node's `/tmp` and copy
the binary out:

```bash
srun -p rna -c 16 --mem 32G -t 1:00:00 -J fqxv-build --comment fqxv-build bash -c '
  t=$(mktemp -d /tmp/fqxv-build.XXXXXX); trap "rm -rf $t" EXIT
  CARGO_TARGET_DIR=$t cargo build --release --locked -p fqxv-cli && cp $t/release/fqxv "$1"' \
  _ "${SCRATCH:-$HOME/scratch}/fqxv/<topic>/fqxv-new"
```
