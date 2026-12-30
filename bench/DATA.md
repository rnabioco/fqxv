# Benchmark data and scratch setup

Where the benchmark data lives, how to get it, and how to run on it. The harness itself
(tools, suites, the `rt` column, release check) is described in [README.md](README.md).
Commands run from the repo root.

## Quick start

From a clean scratch directory, in the repo root:

```bash
# once per checkout: the environment
srun -p rna -c 4 --mem 16G -t 1:00:00 -J fqxv-env --comment fqxv-env pixi install -e bench
# every panel dataset (about 44 GB; a few minutes), then the optional baseline tools
srun -p rna -c 16 --mem 32G -t 8:00:00 -J fqxv-fetch --comment fqxv-fetch \
  env FQXV_FETCH_JOBS=5 FQXV_FETCH_THREADS=3 pixi run -e bench bash bench/scripts/fetch.sh
srun -p rna -c 8 --mem 16G -t 1:00:00 -J fqxv-tools --comment fqxv-tools pixi run -e bench build-tools
# what is still missing, with the command for each gap
pixi run -e bench check
```

`check` only looks (at file sizes, `PATH` and the tools directory), so it can run anywhere.
It exits 1 on any gap. `--platform`, `--corpus` and `--deep` (MD5s too) narrow or widen it.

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
| `corpus/` | robustness corpus, only if you fetch it (below) | `FQXV_CORPUS_DIR` |
| `<topic>/` | your own throwaway work, e.g. an A/B | |

Setting `SCRATCH` moves all of them. The pixi `bench` environment is not on scratch: it is
`.pixi/envs/bench` in the checkout that ran `pixi install -e bench`.

## Datasets

The source of truth is [`panels/datasets.tsv`](panels/datasets.tsv); what each file must be
on disk (bytes, reads, MD5) is in [`panels/files.tsv`](panels/files.tsv). Sizes below are
the uncompressed FASTQ (both mates for paired runs), about 44 GB in all.

| label | accession | instrument | reads | quality | GB | good for |
| --- | --- | --- | --- | --- | --- | --- |
| `ecoli_miseq` | SRR2627175 | MiSeq | paired | full-range | 2.5 | DNA resequencing; variant concordance and BAM round trip |
| `rnaseq_novaseq` | DRR174812 | NovaSeq 6000 | paired | binned | 11.2 | binned Illumina RNA-seq; decode scaling, `docs4m` |
| `rnaseq_fullrange` | SRR453566 | GAIIx | paired | full-range | 3.7 | full-range Illumina; release check, `docs4m` |
| `ath_novaseqx` | ERR13510779 | NovaSeq X | paired | binned (4 values) | 13.7 | current Illumina: Arabidopsis genomic DNA, 2x151 |
| `ecoli_promethion` | ecoli_promethion (first 120k reads of ERR14126979) | PromethION, R10.4.1 | single | up to Q50 | 2.7 | current Nanopore: Dorado SUP 5.0.0, original read names |
| `ecoli_ont` | DRR205413 | MinION | single | full-range | 0.6 | old, noisy Nanopore (~14 kb mean); release check, decode scaling |
| `ecoli_hifi` | ecoli_hifi (first 120k reads of SRR11434954) | Sequel II | single | 93 symbols | 3.1 | full-range HiFi quality, ~300x depth |
| `hifi_revio_wgs` | SRR36938642 | Revio | single | 7 symbols | 2.7 | current HiFi: the sequence stream dominates |
| `hifi_revio_amplicon` | SRR37533400 | Revio | single | 7 symbols | 1.3 | many near-identical long reads |
| `mgi_bgiseq_hard` | DRR732136 | BGISEQ-500 | single | 36 symbols | 0.2 | hardest short reads (137 bp); smallest file |
| `mgi_mirna_22bp` | SRR11412616 | BGISEQ-500 | single | full-range | 2.1 | 22 bp reads: names dominate |

A HiFi result measured only on `ecoli_hifi` is mostly a statement about full-range Sequel II
quality coding, so check Revio too; likewise `ecoli_ont` says little about current Nanopore
data. Quality alphabet of any file: `pixi run -e bench qstats <file.fastq>`.

`ecoli_promethion` is E. coli DSM 18039 (K-12 MG1655) from BioProject PRJEB74343. 1.35 Gbase,
N50 16.5 kb, longest read 642 kb. `panels/last_run.tsv` has no row for it yet, so its first
parallel run asks for the default 32 GB and 2 h per cell.

The two subsets are defined in [`panels/subsets.tsv`](panels/subsets.tsv): the first N reads
of a run, cut by `sracha get --max-spot-id`. The whole run is still downloaded (17.6 GB of
`.sra` for HiFi), to the fetch's staging directory, and removed.

Not in the panel:

- **30x human** (HG001 NovaSeq, 53 GB of `.fastq.gz`): `FQXV_SUITES=human` downloads it into
  the job's `/tmp` on every run (needs ~120 GB there, 64 GB of memory) and keeps no copy.
- **`.sra` comparison**: [`panels/sra_panel.tsv`](panels/sra_panel.tsv); the full HiFi run is
  marked `large` and skipped.
- **Robustness corpus**: 48 runs, 12 each of Illumina, Nanopore, PacBio HiFi and BGI/MGI,
  listed in [`panels/corpus.tsv`](panels/corpus.tsv) with their read and base counts (9.7
  Gbase in all). The list is the December 2026 pre-release draw, not the set behind the
  July results, which was never committed. See [README.md](README.md) for running it.

  ```bash
  srun -p rna -c 16 --mem 32G -t 8:00:00 -J fqxv-corpus-fetch --comment fqxv-corpus-fetch \
    env FQXV_FETCH_JOBS=8 FQXV_FETCH_THREADS=2 pixi run -e bench bash bench/scripts/fetch.sh --corpus
  ```

- **Synthetic reads**: `tools/fqsim.rs`, no download.

## Fetching

`fetch.sh` takes labels or accessions, `--platform illumina|nanopore|hifi|mgi`, `--corpus`,
or nothing (the whole panel). Run it in an allocation, as in the quick start.

```bash
pixi run -e bench bash bench/scripts/fetch.sh ecoli_promethion
pixi run -e bench bash bench/scripts/fetch.sh --platform nanopore
```

A dataset counts as present only if its files are whole: both mates, at the sizes in
`files.tsv` (corpus runs: the read count in `corpus.tsv`). Anything else is fetched again,
and a download is checked, MD5 included, before it appears in the data directory.
`submit_parallel.sh` and `release_check.sh` use the same test, and `run_bench.sh` stops on
a wrong-sized input (`FQXV_SKIP_DATA_CHECK=1` to use one anyway). Single-end runs may be
named `<acc>.fastq` or `<acc>_0.fastq`; every script takes either.

The expected sizes go with the `sracha` pinned in `pixi.lock` (0.12.0), which writes the
headers. If an upgrade changes them, fetches fail on size: fetch into an empty directory
with the old version to compare, then rewrite the rows from
`bench/scripts/check.sh --manifest <dir>`.

To use someone else's copy, set `FQXV_DATA_DIR` to it (read access is enough).

**From a git worktree**, do not install a second environment. Borrow the main checkout's:

```bash
MAIN=$(dirname "$(git rev-parse --path-format=absolute --git-common-dir)")
export PATH="$MAIN/.pixi/envs/bench/bin:$PATH"          # fetch.sh, check.sh, run_bench.sh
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

`FQXV_CHECK_ONLY` takes `illumina`, `hifi`, `ont` and `mgi`. For any other file, use
`ab.sh`, which submits its own job and prints size, time, memory and round trip for both:

```bash
bench/scripts/ab.sh $OLD $NEW ${SCRATCH:-$HOME/scratch}/fqxv/data/ecoli_promethion.fastq [--fast]
```

The binaries and the file must be on scratch, not `/tmp`. `FQXV_REPS=3` takes the fastest of
three alternating runs. `FQXV_SRUN_OPTS="--overlap --jobid=N -c 16"` uses an allocation you
already hold.

To build a side, compile on the compute node's `/tmp` and copy
the binary out:

```bash
srun -p rna -c 16 --mem 32G -t 1:00:00 -J fqxv-build --comment fqxv-build bash -c '
  t=$(mktemp -d /tmp/fqxv-build.XXXXXX); trap "rm -rf $t" EXIT
  CARGO_TARGET_DIR=$t cargo build --release --locked -p fqxv-cli && cp $t/release/fqxv "$1"' \
  _ "${SCRATCH:-$HOME/scratch}/fqxv/<topic>/fqxv-new"
```
