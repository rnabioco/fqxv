# fqxv benchmark harness (M0)

Baseline the field so every `fqxv` release can be measured against it. All tools
live in a pixi env; data and results live on `$SCRATCH` (never in the repo).

## Layout

```
bench/
  scripts/   the drivers        submit_parallel.sh, run_bench.sh, corpus.sh, edgecases.sh, sra_compare.sh,
                               release_check.sh, bam_identity.sh, concordance.sh, fetch.sh, report.py, …
  slurm/     batch job files    job.sbatch (what submit_parallel.sh submits), bench.sbatch, release_check.sbatch, …
  panels/    input tables       datasets.tsv (ratio matrix), sra_panel.tsv (vs .sra), last_run.tsv (sizes requests)
  tools/     rustc helpers      fqdigest.rs (round-trip digest), bamcmp.rs (BAM digests),
                               fqsim.rs (synthetic per-platform FASTQ)
  RESULTS.md headline numbers
```

Scripts locate their siblings relative to their own path, so they can be invoked
from anywhere. The batch files resolve the harness root from `SLURM_SUBMIT_DIR`
(Slurm runs a spool copy, so `$0` is not the original path) and tolerate
submission from the repo root, `bench/`, or `bench/slurm/`.

## Environment

The repo has a **single** pixi manifest at the root with two environments:
`default` (docs toolchain) and `bench` (this harness). Everything below runs
under `-e bench`; `pixi` finds the manifest by searching upward, so the commands
work from the repo root or from `bench/`.

```bash
pixi install -e bench   # conda-forge + bioconda: sracha, spring, fqz_comp, colord, zstd, xz, pigz, seqkit, samtools, bwa, bcftools
```

## 1. Fetch data

`submit_parallel.sh` (below) downloads what is missing, one job per accession. By hand, in
an allocation:

```bash
pixi run -e bench bash scripts/fetch.sh              # all accessions in datasets.tsv, raw .fastq to $SCRATCH/fqxv/data
pixi run -e bench bash scripts/fetch.sh SRR453566    # just one
```

Datasets span both quality regimes (the thing a quality codec cares about), all
four platforms fqxv compresses, and the read-length range from 22 bp to ~14 kb:

| accession | label | platform | quality |
| --- | --- | --- | --- |
| SRR2627175 | ecoli_miseq | MiSeq | full-range |
| ERR10213669 | human_novaseq_exome | NovaSeq 6000 | binned |
| DRR174812 | rnaseq_novaseq | NovaSeq 6000 | binned |
| SRR453566 | rnaseq_fullrange | GAIIx | full-range |
| DRR205413 | ecoli_ont | MinION | full-range |
| ecoli_hifi | ecoli_hifi | Sequel II | full-range (93-symbol) |
| SRR36938642 | hifi_revio_wgs | Revio | binned (7-symbol) |
| SRR37533400 | hifi_revio_amplicon | Revio | binned (7-symbol) |
| DRR732136 | mgi_bgiseq_hard | BGISEQ-500 | full-range |
| SRR11412616 | mgi_mirna_22bp | BGISEQ-500 | full-range |

The bottom four were promoted from the robustness corpus, which had been
recording ratio data nothing read. They close gaps the curated panel could not
see, and the Revio pair is the important one: `ecoli_hifi` is a Sequel II run
with a 93-symbol quality alphabet and ~640 MB of its 656 MB archive is quality,
so a HiFi result measured only there is really a statement about full-range
Sequel II quality coding. Every Revio run in the corpus has a **7-symbol**
alphabet (Phred 3–40), which collapses the quality stream and leaves sequence
dominant. Revio is the current PacBio instrument, so without those rows the HiFi
claim is untested on the data the field actually produces.

Check the quality alphabet of any file with `pixi run -e bench qstats <file.fastq>`.

## 2. Run the benchmark

```bash
pixi run -e bench bash scripts/submit_parallel.sh      # the matrix, as parallel Slurm jobs
FQXV_SUITES="human matrix docs4m decode sra bam" FQXV_RESULTS_DIR=$SCRATCH/fqxv/results-new \
  pixi run -e bench bash scripts/submit_parallel.sh    # everything the README and the docs print
```

It builds this checkout, then runs one job per dataset and tool. Nothing waits for more
than it needs: a dataset's cells start when its own reads are there and digested. The
whole chain is submitted at once with dependencies, so it does not need the shell it was
started from. `jobs.tsv` and `logs/` in the results directory say what was submitted and
how it went; `results.tsv` appears when the last cell has ended. Leave `bench/scripts`
alone until then, because the jobs run the scripts from this checkout.

**Where a cell runs depends on whether its times are published.** Ratios and round trips
do not depend on the machine, so most cells share nodes. The ones whose seconds and memory
are printed somewhere (`FQXV_TIMED_*` in `toolsets.sh`, and all of `docs4m`, `decode` and
`human`) get a whole node each, all of one CPU model (`FQXV_TIMED_NODES` in `cluster.sh`),
and the others keep off those nodes. The columns `node`, `cpu` and `alone` of `results.tsv`
say which was which: **quote times only from rows with `alone` = `yes`**. Every job works on
the node's own disk and is bound to its CPUs; `docs4m` alone runs its 44 threads unbound.
Each cell runs once.

**Requests are sized from the last full run**, in `panels/last_run.tsv`: peak memory plus a
quarter plus 2 GB, and three times the time plus 10 minutes. After a run, copy the
`last_run.tsv` it wrote over that file.

The sequential driver does the same on one node, one tool after another:

```bash
sbatch slurm/bench.sbatch                 # one exclusive node, 64 threads
```

Knobs (env vars): `FQXV_THREADS`, `FQXV_INPUT=r1|cat` (R1 only vs R1+R2
concatenated), `FQXV_READS` (only the first N), `FQXV_TOOLS="gzip zstd19 fqz_comp"`
(subset), `FQXV_DATA_DIR`, `FQXV_RESULTS_DIR`. Those of `submit_parallel.sh` are at its top.

### Which cluster

Submission parameters live in one place, [`scripts/cluster.sh`](scripts/cluster.sh),
which the drivers source. It probes `sinfo` and picks a profile:

| cluster | partition | notes |
| --- | --- | --- |
| **bodhi** (default) | `rna` | 88+ cores / 754G, no per-core memory cap |
| alpine | `amilan` | caps memory at 3840M/core; may need `--account` |

`submit_parallel.sh` passes `--partition`/`--qos` explicitly, so submission does
not depend on each `.sbatch` file's own default — those had drifted (five said
`amilan`, three said `rna`), and a plain run on Bodhi queued against a partition
that does not exist there. The in-file defaults remain as a working fallback for
direct `sbatch slurm/foo.sbatch`.

Override with `FQXV_CLUSTER=bodhi|alpine`, or set `FQXV_PARTITION` / `FQXV_QOS` /
`FQXV_ACCOUNT` individually. Sourcing `cluster.sh` also exports
`SBATCH_PARTITION`/`SBATCH_QOS`, which Slurm honors over a script's own `#SBATCH`
lines — so a bare `sbatch` from that shell lands correctly too.

### Which tools run

By default each dataset runs the tool set for **its platform**, defined in one
place — [`scripts/toolsets.sh`](scripts/toolsets.sh) — and shared by both the
sequential driver (`run_bench.sh`) and the parallel Slurm driver
(`submit_parallel.sh`). Illumina gets the full field matrix including
`fqxv-max`/`fqxv-shuffle` and SPRING's two lossy modes; ONT and PacBio get the
long-read set with CoLoRd and platform-calibrated quality bins.

CoLoRd has one compression subcommand per platform, and `run_bench.sh` picks it
from the dataset's platform: `compress-ont` for Nanopore, `compress-pbhifi` for
PacBio HiFi. The choice matters a great deal: the ONT mode on HiFi data is far
weaker. The matrix runs CoLoRd twice, at its default priority (`colord`) and at
`-p ratio` (`colord-ratio`), its best-ratio preset.

Platform filtering keeps the matrix meaningful rather than merely large: SPRING
is Illumina-only, CoLoRd long-read-only, and `fqxv-reorder*` auto-disables above
the long-read length threshold (so it would just duplicate the plain `fqxv` rows
on a separate node). `fqz_comp` is deliberately kept in the long-read sets even
though it cannot parse long reads — it records `rt=no`, which distinguishes
"inapplicable" from "never tested".

The `rt` column carries three values, and the distinction is the point:

| `rt` | meaning |
| --- | --- |
| `yes` | ran, and the content round-trip matched (lossless, or lossy-expected) |
| `no` | ran, but the round-trip did not match — failed, or inapplicable to this data |
| `miss` | **did not run: the binary is not installed** |

`miss` exists because a silent skip made an *untested* tool look identical to an
*inapplicable* one — the very thing the deliberate `rt=no` rows above are there
to prevent. `fqzcomp5` contributed zero rows across five datasets in two
consecutive full runs and nothing in `results.tsv` revealed it (#195). A `miss`
row is recorded with 0 bytes so it ranks last; run `build_tools.sh` to populate
the from-source baselines.

Add a tool to `toolsets.sh` and every driver picks it up. `FQXV_TOOLS` overrides
the platform sets with one explicit list for every dataset; `FQXV_LR_TOOLS_ONT`
and `FQXV_LR_TOOLS_HIFI` override a single long-read platform.

## 3. Read the table

```bash
pixi run -e bench python scripts/report.py
```

`vs_gzip` is how many times smaller than plain `.fastq.gz` a tool is — the number
that actually matters for an archive. `bits/base` is the size normalized to
sequence length.

`rt` is a **content** round-trip check, not just a record count: the decompressed
output is reduced to a sorted multiset of `name / sequence / quality` tuples and
hashed against the input, so any corrupted base or quality fails it. It is
order-independent (SPRING and `fqxv --order any` reorder reads), and it excludes
the `+` line (fqxv normalizes it — the one documented lossy-by-design deviation).
For **lossy-quality** tools the check verifies the intended lossy output: the
fqxv `--quality-bin` rows are hashed against the input passed through that exact
bin table (a full end-to-end check of names + bases + *binned* quality), while
the SPRING lossy rows — whose internal tables we don't reproduce — are checked on
names + bases only. `det` is fqxv's thread-determinism check: the archive built
with `--threads 1` must be byte-identical to the many-threaded one (a core
invariant).

Every lossy row also reports a **quality-distortion** line (`Δqual`): the mean
absolute error, RMSE, and percentage of bases whose quality changed, measured
against the original qualities (records matched by name, so reordering is fine).
This is the fidelity half of the lossy tradeoff — read it next to the ratio, not
instead of it.

The fqxv rows also print a per-stream breakdown (`names / seq / qual` bytes, from
`fqxv info --tsv`) so you can see which stream to invest in. The matrix runs
several fqxv points — `fqxv` (`--fast`, level 5), `fqxv9` (level 9), `fqxv-reorder`
(`--order any`), `fqxv-max` (fqxv's default mode, its best lossless ratio),
and the lossy quality sweep `fqxv-bin8` / `fqxv-bin4`
/ `fqxv-bin2` — plus a `fqxv-paired` self-check that compresses R1+R2 as one
spot-interleaved archive. For a **like-for-like** lossy comparison the matrix also
runs SPRING's own binning: `spring-illbin` (`-q ill_bin`, Illumina 8-level —
compare to `fqxv-bin8`) and `spring-binary` (`-q binary 25 37 15`, 2-level —
compare to `fqxv-bin2`). SPRING is the only field tool with Illumina-comparable
binning; `fqz_comp`/`fqzcomp5` have no such mode, so they run lossless only and
`fqxv-bin4` has no competitor row.

## Before a release (`scripts/release_check.sh`)

The Criterion benches (`cargo bench`) time one codec at a time, and nothing in CI
times a whole run, so do this before tagging a release. It compresses and
decompresses one dataset per platform, by default and with `--fast`, checks that
the reads come back unchanged and in order, and compares wall time, peak memory and
archive size with the previous run.

```bash
# once: stage the inputs in $FQXV_DATA_DIR (about 9 GB)
pixi run -e bench bash scripts/fetch.sh SRR453566 SRR36938642 DRR205413 SRR11412616

sbatch slurm/release_check.sbatch     # builds this checkout, then runs the check
```

| platform | accession | why this one |
| --- | --- | --- |
| Illumina | SRR453566 | paired, full-range quality |
| PacBio HiFi | SRR36938642 | Revio, and over the 2 GiB at which long reads go through a temporary file |
| Nanopore | DRR205413 | MinION |
| BGI/MGI | SRR11412616 | 22 bp reads, and enough of them for several blocks |

The table is at the end of the job's log, each value followed by its change since
the previous run. Results stay in `$FQXV_RESULTS_DIR/release_check/`, one TSV per
run; `release_check.sh compare OLD.tsv NEW.tsv` compares any two. To compare with
a release that has no result yet, run its binary first with
`FQXV_BIN=/path/to/fqxv sbatch slurm/release_check.sbatch`.

The job fails only if a cell fails or does not round-trip. A slower, larger or
hungrier cell is for you to judge: sizes are exact, but a few percent of time is
noise with one run per cell (`FQXV_REPS=3` takes the fastest of three). Times
compare only on the same CPU model and thread count, so the batch file keeps to one
node type and the comparison warns if they differ.

## Baselines

- **gzip** (`pigz -6`) — the baseline of record.
- **zstd -19 --long**, **xz -9** — general-purpose strong baselines.
- **fqz_comp** — FASTQ-specific quality/context coder (htscodecs family).
- **fqzcomp5** — Bonfield's newer quality/context + LZP coder (built from source).
- **spring** — reference-free read-reordering archiver.

### From-source tools

`fqzcomp5` and `PgRC` aren't in bioconda; build them with:

```bash
pixi run -e bench build-tools        # clones + compiles into $SCRATCH/fqxv/tools/bin
```

`fqzcomp5` is a full lossless FASTQ compressor and is in the default tool set.

**PgRC is deliberately *not* in the default tool set.** It is a read/*sequence*
compressor: by default it drops read names and simplifies quality, and its
decompressed output is one sequence per line (not FASTQ), so its ratio is not
comparable to full-FASTQ archivers. It's kept built for sequence-stream
experiments (relevant to the M4 reordering work):

```bash
PgRC -o -Q -t 8 -i reads.fastq arch     # compress (‑o keep order, ‑Q lossless qual)
PgRC -d -t 8 arch                        # -> arch_out (sequences, one per line)
```

Once `fqxv` produces output, it joins the comparable table as another tool.

## Decode thread-scaling (`scripts/decode_scaling.sh`)

The matrix above measures ratio and one-configuration wall-clock. This measures
the *analysis-substrate* property the BINSEQ paper (doi:10.1371/journal.pcbi.1014181)
benchmarks: how full-decompression throughput scales with thread count — fqxv's
independent parallel blocks vs `gzip`'s serial DEFLATE — against `gzip`, `pigz`,
and `zstd` decoding the same FASTQ. Output goes through a pipe to `wc -c` (never
`/dev/null`, never disk), and the byte count doubles as a correctness check
across tools and thread counts. Each point is timed once, after an untimed pass
(`FQXV_REPS=3` for a median of three). Compressed inputs are synthesized once per
dataset (idempotent; `FQXV_REPREP=1` rebuilds): `.fqxv` and `.max.fqxv` from
the current build (the `--fast` and default operating points), `.fastq.gz` from
`pigz -6`, `.fastq.zst` from `zstd -19 --long=27`.

```bash
FQXV_SUITES=decode pixi run -e bench bash scripts/submit_parallel.sh   # one node per dataset and tool
sbatch slurm/decode_scaling.sbatch      # or all in turn, in one 32-CPU allocation
# results -> $FQXV_RESULTS_DIR/decode_scaling.tsv
```

Knobs: `FQXV_DECODE_DATASETS`, `FQXV_THREAD_STEPS` (default `1 2 4 8 16 32`),
`FQXV_DECODE_TOOLS`, `FQXV_REPS`, plus the usual `FQXV_DATA_DIR` /
`FQXV_RESULTS_DIR` / `FQXV_BIN`. The write-up lives in
[`docs/decode-scaling.md`](../docs/decode-scaling.md); the committed raw TSV in
[`docs/charts/decode_scaling.tsv`](../docs/charts/decode_scaling.tsv).

## fqxv vs the archive the data shipped in (`scripts/sra_compare.sh`)

`.sra` is the format most public data actually ships in, and it is itself a
compressed columnar store (2-bit-packed bases, a quality model, spot/name
columns). For anyone pulling from SRA/ENA the honest question is "is an `.fqxv`
worth keeping instead of the `.sra` I'd otherwise store?" — not just "how does it
compare to gzip". This records, per run, the `.sra` size and the fqxv size at
several operating points, and reports **fqxv/.sra** (< 1.0 = fqxv is smaller).

The `.sra` size comes from `sracha info --format tsv` — **metadata only**, so the
multi-GB archive is never downloaded. That splits the run in two, because the
lookup needs the network and the compression needs a compute node:

```bash
pixi run -e bench bash scripts/sra_compare.sh sizes   # login node: cache .sra sizes
# then inside an srun/sbatch allocation:
pixi run -e bench bash scripts/sra_compare.sh run     # compute: compress + join
# results -> $FQXV_RESULTS_DIR/sra_compare.tsv, rendered by scripts/report.py
```

The panel is `panels/sra_panel.tsv`; `SRA_POINTS` selects the fqxv points
(default `max bin8 bin4 bin2`) and `SRA_INCLUDE_LARGE=1` opts into the big rows.
Compare **lossless fqxv vs `.sra` first** — `.sra` bundles both mates, read names
and spot metadata, and its quality handling is platform-adaptive (binned Illumina
vs full-range), so match the fqxv point to the `.sra`'s own quality regime before
reading anything into the lossy rows. Reference-compressed cSRA runs aren't
reconstructable to raw FASTQ and are flagged/excluded.

## Downstream fidelity — variant-call concordance (`scripts/concordance.sh`)

`scripts/run_bench.sh` reports the *rate* of lossy quality binning (ratio) and its raw
*distortion* (`Δqual`). `scripts/concordance.sh` answers the question that actually
matters for lossy quality: **does binning change variant calls?**

For each dataset with a `reference` genome (the last column of `panels/datasets.tsv`),
it aligns the lossless reads and each `fqxv --quality-bin` output to the
reference, calls variants (`bwa mem` → `bcftools mpileup`/`call`), and reports
SNP and indel **recall** and **precision** of the binned calls against the
lossless baseline. The binned FASTQ is produced by the real codec (compress
`--quality-bin` then decompress), so the concordance is exactly what fqxv would
store. It is **heavy** (alignment + calling) and is *not* part of `scripts/run_bench.sh`.

```bash
# inside an srun/sbatch allocation:
pixi run -e bench bash scripts/concordance.sh              # every dataset with a reference
pixi run -e bench bash scripts/concordance.sh ecoli_miseq  # just one
# results land in $FQXV_RESULTS_DIR/concordance.tsv
```

Read the concordance next to the ratio — a bin that compresses well but drops
SNP precision (coarser binning tends to inflate false-positive calls) is not
free. Only DNA-resequencing datasets carry a reference; RNA-seq needs
splice-aware calling and is left out (`-` in `panels/datasets.tsv`). Extra pixi deps:
`bwa`, `bcftools` (`samtools` was already present).

## Downstream fidelity — BAM round-trip (`scripts/bam_identity.sh`)

Where `scripts/concordance.sh` asks "do variant calls change?", `scripts/bam_identity.sh` asks
the sharper question: **is the aligned BAM itself identical before vs after
fqxv?** It aligns the original reads and each fqxv round-trip (`bwa mem`) and
compares the alignments with `bamcmp` — an `rustc -O` streaming tool (sibling of
`tools/fqdigest.rs`) that emits order-independent multiset digests of `samtools view`
in one pass (no `samtools sort`, no `sort | md5sum`), plus a fast `qualdelta`.
Three digests per BAM: `content` (whole record), `body` (drop QNAME — survives
renaming), `place` (FLAG..SEQ — survives renaming *and* quality binning).

```bash
# inside an srun/sbatch allocation:
sbatch slurm/bam_identity.sbatch              # default dataset (ecoli_miseq)
sbatch slurm/bam_identity.sbatch ecoli_miseq  # any datasets.tsv row with a reference
# results -> $FQXV_RESULTS_DIR/bam_identity.tsv
```

On E. coli MiSeq (2.19 M reads): **lossless is byte-identical at the BAM level**
(content/body/place and the coordinate-sorted file all match); `--order any`
keeps the order of this input (`order_changed=no`) so it is identical
too, while `--order shuffle` renames and reorders the reads, as asked, and differs; and lossy `--quality-bin` never moves a read (`place` matches) — only QUAL
changes, by a bounded amount (`qualdelta`). A `reorder-forced` control shuffles
the identical read set and realigns: it exposes that **`bwa mem` itself is
order-sensitive** (~1.2% of reads realign differently — deterministic, not
threading, unaffected by `-K`), which is why preserving read order is what makes
a BAM reproducible. Tools: `bwa`, `samtools`, `rustc`.

## Robustness corpus (`scripts/corpus.sh`) — correctness *and* a ratio signal

`scripts/run_bench.sh` is a curated comparison against the field.
`scripts/corpus.sh` is the complement: a *correctness net* that throws a random pile of
real SRA runs at fqxv and asserts every archive round-trips and builds
identically regardless of thread count. It's how we shake out the messy long
tail (odd read lengths, wide/narrow quality alphabets, Ns, empty reads, long
names) that a handful of curated datasets never hit. Modeled on sracha-rs'
`validation/random_corpus.sh`.

It is **also** a ratio signal. The run already recompresses every accession in
every mode, so it records `bits_per_base` per row for free — a 48-dataset,
4-platform regression check the curated panel is far too small to provide. This
matters more the greener the corpus gets: once every accession PASSes, the
pass/fail column is saturated and says nothing, and bits/base is the only thing
still moving. `summary` prints per-mode mean/min/max; `diff` compares two runs:

```bash
pixi run -e bench bash scripts/corpus.sh diff results-prev.tsv results.tsv
```

Rows written before the column existed simply have no `bits_per_base` field and
are skipped, so old `results.tsv` files still summarize cleanly.

For each accession, per compression **mode** it runs:

- `compress` → `decompress` → order-independent **content** round-trip
  (name/seq/qual multiset, `+` line excluded — fqxv's one documented deviation;
  reordering-safe for `--order any`);
- `compress --threads 1` → **byte-compare** against the many-threaded archive
  (the determinism invariant).

Modes: `default` (`--fast`), `max` (fqxv's default mode), and `bin8`
(lossy Illumina 8-level, checked against the *binned-expected* content). Set
`FQXV_MODES` to change. Outcomes: `PASS` / `FAIL_RT` / `FAIL_DET` /
`FAIL_COMPRESS` / `FAIL_DECOMPRESS` / `ERROR_FETCH`.

```bash
pixi run -e bench bash scripts/corpus.sh sample -n 20 -s 42   # random ENA accessions -> $CORPUS_DIR/accessions.txt
pixi run -e bench bash scripts/corpus.sh build-digest         # compile fqdigest (fast round-trip hash; optional)
pixi run -e bench bash scripts/corpus.sh fetch                # sracha get every accession (login node — I/O bound)
pixi run -e bench bash scripts/corpus.sh sbatch               # fan out as a slurm array (COMPUTE) — one accession/task
pixi run -e bench bash scripts/corpus.sh summary              # pass/fail tally + failures + bits/base by mode
pixi run -e bench bash scripts/corpus.sh diff OLD.tsv [NEW]   # bits/base delta between two runs
```

`sample` draws random Illumina runs by default (`-p all` for every platform);
seed the shuffle for a reproducible corpus. Everything lands under
`FQXV_CORPUS_DIR` (default `$SCRATCH/fqxv/corpus`): `data/`, per-accession
`logs/`, and `results.tsv`. On a **`FAIL_*`** the offending archive is kept in
`work/<acc>/` for post-mortem (`fqxv info`, re-decompress with `-v`).

`tools/fqdigest.rs` is the round-trip hash: an order-independent multiset digest
(sum of per-record hashes — commutative, so read order doesn't matter) in one
O(n) streaming pass with bounded memory, replacing a slow `awk | sort | md5sum`
(~4× faster, and it sidesteps awk's per-byte quality-binning loop entirely).
`scripts/corpus.sh` uses it when built and falls back to the awk pipeline otherwise, so
results are identical either way. Build it once with `corpus.sh build-digest`
(needs `rustc` on PATH; the harness never builds on the login node otherwise).

## Synthetic input (`tools/fqsim.rs`)

For tests that need FASTQ but not a specific accession — interrupt handling,
edge cases, quick ratio sanity checks — `fqsim` generates it far faster than
fetching, and reproducibly from a seed.

```bash
rustc -O -o "$SCRATCH/fqxv/tools/bin/fqsim" bench/tools/fqsim.rs

fqsim --platform novaseq --reads 1000000 --paired sample   # sample_1/_2.fastq
fqsim --platform ont  --reads 20000 --coverage 25 -o ont.fastq
fqsim --platform hifi --reads 20000 --coverage 25 -o hifi.fastq
```

Platforms (`novaseq`, `hiseq`, `ont`, `hifi`) carry their own read length,
error mix, quality model and name layout: NovaSeq emits 4-level RTA3-binned
quality where HiSeq emits a continuous range, and the long-read profiles raise
the indel rate inside homopolymer runs. Individual knobs (`--len`,
`--sub-rate`, `--ins-rate`, `--del-rate`) override the profile.

The important part is that reads are **sampled from a generated reference
genome** at a chosen `--coverage`, not drawn independently. Independent random
reads share no sequence, so the codecs built to exploit cross-read redundancy
have nothing to find and measure the same as the plain context coder — which
makes such data actively misleading. With genome-backed sampling the redundancy
is real and coverage-tunable: on 400k NovaSeq reads, `--order any` beats
`--order preserve` by 47% at 5× coverage and 31% at 60×.

Output is plain FASTQ; pipe to `bgzip`/`gzip` if you need it compressed. Same
`--seed` gives byte-identical output, so a failing case can be reproduced
without staging a data file.
