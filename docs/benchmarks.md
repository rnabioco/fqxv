# Benchmarks

!!! note "Mode names on this page"

    These runs predate the change of default. What they call the **default** is now
    `--fast`, and what they call **`--max`** is now the default. On Nanopore the new
    default gives up a percent or two of the size to decode in parallel, so its archives
    are slightly larger than the `--max` layout.

!!! warning "Some fqxv figures are older than the current release"

    They will be measured again. The figures for the other tools still stand. Until then:

    - **Short reads, `--max` rows:** size, speed and memory all differ now, because
      `--max` [changed how it codes short reads](#what-max-does-now).
    - **Short reads, default rows:** the ratios hold, because `--fast` writes the same
      bytes. It has become faster since.
    - **Long reads, all fqxv rows:** archives are smaller now. The match model, read
      grouping and the larger quality model all came later. On the Revio WGS run,
      grouping alone reached 36.3× (see [that table](#long-reads-ont-pacbio)).

Field comparison against general-purpose and FASTQ-specific compressors on two
real Illumina RNA-seq runs spanning both quality regimes. Produced by the
harness in `bench/`, 4M-read subsets, 44 threads per tool, single node.
[Long reads](#long-reads-ont-pacbio) are measured separately, against CoLoRd.
How decompression throughput scales with thread count is measured separately in
[Decode scaling](decode-scaling.md).

!!! note
    Ratios and throughput vary with data type (WGS vs RNA-seq), coverage, and
    quality regime (full-range vs binned). Run the `bench/` harness on your own
    libraries before drawing conclusions.

!!! note "Provenance"
    The Illumina tables were regenerated 2026-08-11 (4M-read R1 subsets, freshly
    staged with `sracha`; not byte-comparable with subsets staged for earlier
    revisions of this page). The long-read tables were revised 2026-12-24: CoLoRd
    was re-run on every PacBio HiFi set in its HiFi mode (`compress-pbhifi`;
    earlier revisions used the Nanopore mode, which understated it badly), and
    fqxv was re-measured at commit `796528e` (after v0.8.1, unreleased). The
    Illumina tables are **4M-read subsets**; the whole-file
    per-dataset matrix — the source of the ratios quoted in the README, which are
    higher because ratio grows with file size — lives in the repository's
    `bench/RESULTS.md`, along with MiSeq, MGI/BGISEQ and miRNA rows this page
    does not cover. Field-tool versions are whatever the repository's `pixi.lock`
    pins for the `bench` environment (`pixi list -e bench`).

`fqxv` has three operating points, all **lossless** on sequence and quality and,
uniquely among the tools here, **deterministic** (byte-identical output
regardless of thread count):

- **`fqxv`** (the default then, `--fast` now) — fast, block-local, preserves everything.
- **`--max`** (the default now) — deepest context, plus redundancy across reads. Every read and
  name comes back exactly, in order (see [`--max`](#what-max-does-now)).
- **`--order shuffle`** — the reorder-lossy best-ratio point: reads come back as
  the same sequence+quality multiset but **renumbered** (original names and order
  discarded), so no permutation is stored. This is the same trade SPRING makes by
  default, and it is where `fqxv` is smallest.

### What `--max` does now

The `--max` figures on this page (now the default) were measured with releases up to 0.8, where it
reordered short reads and stored a permutation to restore their order. Since then
it codes them against a [shared reference](design/shared-reference.md) instead,
which keeps the order without a permutation. The short-read `--max` rows have not
been measured again.

## NovaSeq 6000, binned quality (DRR174812) — 4M reads, 572 Mbase

![NovaSeq compression ratio — fqxv vs the field](images/illumina_ratio_novaseq.dark.png)
![NovaSeq compression ratio — fqxv vs the field](images/illumina_ratio_novaseq.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Lossless | Deterministic |
| --- | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **24.0×** | 20 MB/s | 137 MB/s | seq+qual (renumbered) | **yes** |
| SPRING | 22.0× | 71 MB/s | 137 MB/s | reordered | — |
| **`fqxv --max`** | 20.4× | 21 MB/s | 118 MB/s | **yes (order-preserving)** | **yes** |
| `fqxv` (default) | 9.9× | **116 MB/s** | 110 MB/s | **yes** | **yes** |
| fqz_comp | 9.7× | 107 MB/s | 65 MB/s | **no** | — |
| zstd -19 | 9.5× | 11 MB/s | 283 MB/s | yes | — |
| xz -9 | 9.0× | 10 MB/s | 356 MB/s | yes | — |
| gzip | 5.0× | 380 MB/s | 173 MB/s | yes | — |

![NovaSeq compress throughput — fqxv vs the field](images/illumina_speed_novaseq.dark.png)
![NovaSeq compress throughput — fqxv vs the field](images/illumina_speed_novaseq.light.png)

*Compress throughput in MB/s at the default operating point (higher is faster);
fqxv default in teal. Only gzip — far weaker on ratio — compresses faster, and
fqxv is ~10× faster than zstd -19 / xz -9 while beating them on ratio.*

## GAIIx, full-range quality (SRR453566) — 4M reads, 385 Mbase

![GAIIx compression ratio — fqxv vs the field](images/illumina_ratio_gaiix.dark.png)
![GAIIx compression ratio — fqxv vs the field](images/illumina_ratio_gaiix.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Lossless | Deterministic |
| --- | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **11.97×** | 22 MB/s | 202 MB/s | seq+qual (renumbered) | **yes** |
| **`fqxv --max`** | 10.48× | 24 MB/s | 132 MB/s | **yes (order-preserving)** | **yes** |
| SPRING | 10.32× | 67 MB/s | 134 MB/s | reordered | — |
| `fqxv` (default) | 7.80× | **140 MB/s** | 138 MB/s | **yes** | **yes** |
| fqz_comp | 7.45× | 101 MB/s | 80 MB/s | **no** | — |
| xz -9 | 6.15× | 7 MB/s | 286 MB/s | yes | — |
| zstd -19 | 6.00× | 13 MB/s | 491 MB/s | yes | — |
| gzip | 3.77× | 414 MB/s | 166 MB/s | yes | — |

## Reading the numbers

- **`fqxv --order shuffle` is the smallest lossless compressor here — it beats
  SPRING on both datasets** (24.0× vs 22.0× on NovaSeq, 11.97× vs 10.32× on
  full-range), under the same rules SPRING plays by (reorder + renumber). SPRING
  keeps the original read *names*; `fqxv --order shuffle` renumbers, but the name
  stream is a rounding error either way (~a few KB on a 60 MB archive), so this is
  an apples-to-apples ratio win from `fqxv`'s sequence and quality coding. It does
  not hold everywhere: on the hardest short-read case in the wider matrix
  (MGI/BGISEQ, `bench/RESULTS.md`) SPRING is still smaller.
- **`fqxv --max` is the best-ratio *fully* lossless option** — on these runs it
  also preserves original read order and names, which SPRING does not, and on the
  full-range set it now beats SPRING outright (10.48× vs 10.32×) despite that
  stronger guarantee. The guarantee costs a read-order permutation: on NovaSeq
  the `--max` archive is names 0.1 MB + sequence 42.7 MB (of which ~11 MB is the
  permutation) + quality 30.7 MB. Dropping just that permutation (via
  `--order shuffle`) is what takes the sequence stream from 42.7 MB to 31.3 MB
  and puts `fqxv` further ahead of SPRING.
- **Determinism and verified losslessness are `fqxv`'s alone here.** Every `fqxv`
  archive round-trips its exact content (sequence+quality multiset, and names in
  the order-preserving modes) and is byte-identical across thread counts;
  `fqz_comp` fails the content round-trip in this harness on both sets.
- **The default mode trades ratio for speed cleanly**: still ahead of fqz_comp /
  zstd / xz on ratio, at ~115–140 MB/s — an order of magnitude faster to compress
  than zstd -19 or xz -9.
- **Lossy quality is a separate tier.** `fqxv --quality-bin bin8|bin4|bin2` and
  SPRING's `ill_bin` / `binary` modes quantize quality for more ratio; compare
  those against each other, not against the lossless rows above.

## Long reads (ONT / PacBio)

Long-read FASTQ compresses correctly today — read lengths are `u32` end to end,
blocks are cut by a raw-byte budget so ragged reads still parallelize, and the
short-read reorder codec auto-disables. Long-read blocks pick a sequence codec per
block from several candidates and keep the smallest (see
[the sequence codecs](#the-sequence-codecs) below), so no block ever regresses
below the within-read order-k model.

The tables below compare against CoLoRd `-q org` (its lossless quality mode),
using the subcommand for the platform (`compress-ont` or `compress-pbhifi`), at
its default priority and at `-p ratio`, its best-ratio preset. CoLoRd's sequence
and quality columns are the stream sizes it reports itself; fqxv's come from
`fqxv info`. Totals also include names and container overhead. Sizes are decimal
MB (bytes ÷ 10⁶); bits/base is sequence only, over the true base count.

![Long-read compression ratio — fqxv vs CoLoRd](images/longread_ratio.dark.png)
![Long-read compression ratio — fqxv vs CoLoRd](images/longread_ratio.light.png)

*Whole-file lossless ratio, fqxv `-l9` vs CoLoRd `-p ratio -q org` (higher is
better); fqxv in teal. Measured before read grouping, which puts fqxv ahead on the
Revio WGS run.*

**`ecoli_ont`** (DRR205413, 301 Mbase, 21,140 reads, mean Q≈11.5 — noisy older
basecaller):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| CoLoRd `-p ratio` | **3.15×** | **191.6M** | **28.2M** | **163.3M** | **0.750** |
| `fqxv -l9` | 3.06× | 197.1M | 33.4M | 163.7M | 0.887 |
| CoLoRd (default) | 3.05× | 197.9M | 31.4M | 166.5M | 0.833 |

**`ecoli_hifi`** (SRR11434954 subset, Sequel II, 1.55 Gbase, mean Q≈27, ~300×):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv --max` | **4.77×** | **649.5M** | 12.3M | **635.6M** | 0.064 |
| CoLoRd `-p ratio` | 4.71× | 658.3M | **9.0M** | 649.0M | **0.046** |
| CoLoRd (default) | 4.69× | 661.3M | 9.7M | 651.2M | 0.050 |

**`hifi_revio_wgs`** (SRR36938642, Revio, 1.35 Gbase, ordinary coverage):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| CoLoRd `-p ratio` | **31.75×** | **86.4M** | **31.3M** | 53.2M | **0.186** |
| CoLoRd (default) | 26.17× | 104.8M | 43.4M | 59.5M | 0.257 |
| `fqxv -l9` | 19.63× | 139.7M | 93.4M | **44.8M** | 0.553 |

This table predates [read grouping](design/longread.md#grouping-reads-into-blocks), which
the default now uses. With it this run came to **75.6M (36.3×)**, with 29.2M of
sequence: smaller than CoLoRd `-p ratio` on both. The larger quality model that came
after is not in that figure either.

**`hifi_revio_amplicon`** (SRR37533400, Revio, 604 Mbase):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv -l9` | **21.80×** | **58.4M** | 6.3M | **49.2M** | 0.083 |
| CoLoRd `-p ratio` | 21.49× | 59.3M | **3.8M** | 52.0M | **0.050** |
| CoLoRd (default) | 20.08× | 63.5M | 4.3M | 55.6M | 0.057 |

CoLoRd's default priority is `-p memory`. Its third preset, `-p balanced`, falls
between the two shown: 3.09× on ONT, 4.69× on `ecoli_hifi`, 28.68× on Revio WGS
and 20.17× on the amplicon set.

!!! note "Default-level long-read archives chunk quality"
    The fqxv rows above are the best-ratio serial layout (`-l9`/`--max`). Since
    v0.7.0 the *default* level codes long-read quality in parallel-decodable
    chunks (context mode 5/6), trading a little archive size (**+0.36%** ONT,
    **+0.19%** `ecoli_hifi`) for full decode **~1.9× faster at 16+ threads** and
    HiFi compress **17% faster** — see [Decode scaling](decode-scaling.md).
    `--max` pins the serial smallest-archive layout. Releases after 0.8 code
    long-read quality as context mode 7, which is smaller and slower to decode;
    these tables predate it ([contexts](design/longread.md#quality-contexts)).

What the streams show in these runs, all measured before read grouping:

- **HiFi quality is where fqxv leads.** Its binary-decomposition, context-mixing
  quality coder is smaller than CoLoRd's on all three HiFi sets (by 2% on
  `ecoli_hifi` and 16% on Revio WGS, against CoLoRd `-p ratio`). On ONT it is
  level with CoLoRd `-p ratio` (163.7M vs 163.3M) and ~2% smaller than CoLoRd's
  default.
- **CoLoRd leads on sequence, on every set here.** On Revio WGS its sequence
  stream is a third of fqxv's (31.3M vs 93.4M) at `-p ratio` and under half at
  default; on `ecoli_hifi` it is 9.0M vs 12.3M, and on ONT 28.2M vs 33.4M.
- **Totals split.** fqxv is smallest on `ecoli_hifi` (by 1.3%) and the Revio
  amplicon set (by 1.5%), where quality is 98% and 84% of its archive. CoLoRd
  `-p ratio` is smaller on ONT (by 3%) and much smaller on Revio WGS (fqxv's
  archive is 62% larger).

**Compress speed.** The long-read codecs are the compute-heavy part of `fqxv`, and
recent work cut that cost without touching the output: on a 16-thread node,
default-mode compress of the noisy ONT run is now **~3× faster** (skipping an
always-discarded consensus candidate and the redundant shared-reference assembly
on Nanopore, and de-packing the alignment traceback), and HiFi is ~9% faster —
same archives, same ratios. The anchor-restricted tiler coder (#231) makes ONT
another **1.54× faster at 16 threads** *and* smaller (it aligns only inter-anchor
gaps), and chunked quality (#279) makes default-level HiFi compress **17% faster**
still (the chunks encode in parallel too). The deepest sequence lever (best-of-N
tiling references) stays gated to `--max`, so the default stays fast and `--max`
buys the extra ratio only when you ask for it.

### Lossy quality

`--quality-bin ont` cuts the ONT quality stream by ~3.5× (mean |Δ| 3.35). Binning
removes the stream fqxv is best at and leaves sequence dominant, so the platform
match matters — see [Lossy quality binning](cli/compress.md#lossy-quality-binning).
CoLoRd's default lossy mode is still smaller on ONT (76.8M vs 85.7M for
`binont`). On HiFi the two are not at matched fidelity: on `ecoli_hifi` CoLoRd's
default keeps far more quality detail than `binhifi` (mean |Δ| 6.3 vs 14.3) in a
slightly larger archive (132.1M vs 119.1M).

### The sequence codecs

Long-read blocks are coded by up to four sequence methods and the **smallest is
kept per block**, so selection is automatic and a block can never regress below the
within-read order-k model. All are clean-room Rust, byte-identical across thread
counts, and every archive round-trips (per-block content digest plus
`compress --verify`). Three of them are the long-read levers, each tuned to a
different coverage/error regime:

- **Shared whole-file overlap reference** — the high-coverage HiFi lever
  (`fqxv-lroverlap`: minimizers → overlaps → consensus → per-read banded edit
  script → rANS). The container assembles **one** consensus over the whole file,
  stores it once in a framed region before the first block, and codes every block's
  reads against that frozen frame — so a read codes identically no matter which
  block holds it, and blocks stay independently decodable. On `ecoli_hifi` (120k
  reads, 1.55 Gbase, ~300×) this puts the sequence stream at **0.064 bits/base**,
  a ~10× shrink over the within-read model. Storing the
  reference once instead of per block was the whole gap to the harness result.
  CoLoRd in HiFi mode still codes this stream smaller (0.046–0.050 bits/base).
- **Raw large-window LZMA** — an ordinary-coverage lever. A real genome at typical
  (not 300×) coverage carries **exact** cross-read matches that neither the
  within-read model nor a per-block voted consensus can reach. On the **Revio
  WGS** run (`hifi_revio_wgs`, SRR36938642, 1.35 Gbase) it cut the sequence stream
  from **1.391 to 0.683 bits/base**, taking the whole archive from **9.7× to 17×**.
- **Multi-reference tiling + anchor-restricted coding** — the Nanopore lever,
  offered on PacBio too since #301. Each read is coded against earlier *raw* reads
  with best-of-N reference selection (engaged at `-l9`/`--max`), which pays where a
  read sits closer to another single read than to a divergent consensus. Rather
  than re-aligning the whole read, the coder seeds minimizers, chains them, and
  aligns only the short inter-anchor gaps (CoLoRd-style). On ONT, `-l9` sequence is
  **0.887 bits/base**. On Revio WGS it takes the stream from 0.683 to **0.553** and
  the archive to **19.6×**, ahead of zstd -19 and xz -9 and behind CoLoRd's HiFi mode
  (26.2× default, 31.7× `-p ratio`). Grouping reads, which came later, takes it to 36.3×.

See [Long-read support](design/longread.md) for the full analysis.

## Storage vs the native NCBI `.sra`

Most public FASTQ ships as NCBI's `.sra` — itself a compressed columnar store
(2-bit-packed bases, a quality model, spot/name columns). So for anyone pulling
from SRA/ENA the honest question is not "fqxv vs gzip" but "is a lossless `.fqxv`
worth keeping instead of the `.sra` I'd otherwise store?" It is: `fqxv --max`
(fully lossless) is smaller than the native `.sra` on every platform — **~2× on
average** (geomean 0.51 of the `.sra` size).

![fqxv vs native .sra — archive size by run](images/sra_vs_native.dark.png)
![fqxv vs native .sra — archive size by run](images/sra_vs_native.light.png)

*Storage per run in each format (smaller is better): the raw `.fastq` you
download, the native `.sra` NCBI ships, and the lossless `fqxv --max` archive.
Both mates counted; `.sra` sizes from `sracha info`. NovaSeq wins most (its
quality is pre-binned, so the lossless point is already compact); ONT wins least
(its long-read sequence stream dominates the archive). Refreshed 2026-07-23 —
regenerate with `bench/scripts/sra_compare.sh`.*

## Round-trip fidelity (alignment level)

A compression ratio only counts if the reads survive intact. Beyond `fqxv`'s
internal round-trip digest, the `bench/scripts/bam_identity.sh` harness proves fidelity
*through a real analysis*: it aligns the original reads and the `fqxv`
round-tripped reads with `bwa mem` and compares the BAMs with an order-independent
multiset digest (`bench/tools/bamcmp.rs`).

On E. coli MiSeq (SRR2627175, 2.19 M reads, GCF_000005845.2):

| Mode | BAM vs original | Detail |
| --- | --- | --- |
| lossless (default) | **byte-identical** | every field, including the coordinate-sorted file |
| `--order any` / `--order shuffle` | **byte-identical** | paired input, whose order and names both modes keep |
| `--quality-bin bin8` | reads unmoved; QUAL only | mean \|Δ\| 1.10, max 4 Phred (72.7% of bases) |
| `--quality-bin bin4` | reads unmoved; QUAL only | mean \|Δ\| 2.79, max 10 Phred (96.7%) |
| `--quality-bin bin2` | reads unmoved; QUAL only | mean \|Δ\| 1.90, max 13 Phred (78.0%) |

- **Lossless is byte-identical at the BAM level**, not just the FASTQ: placement
  (FLAG/POS/MAPQ/CIGAR/SEQ), quality, and read names all match.
- **Lossy quality binning never moves a read.** Placement is identical for every
  bin; only the quality string changes, by a bounded amount.

!!! note "Read order is load-bearing"
    A control that shuffles the *identical* read set (same multiset, verified by
    `fqdigest`) and realigns shows `bwa mem` itself placing **~1.2%** of reads
    differently — deterministically, independent of thread count and unaffected
    by `-K`. So a reproducible BAM depends on preserving read order, which `fqxv`
    does by default and in its `--max` mode on real data. This is an aligner
    property, not a `fqxv` effect: the reads going in are byte-identical.

## Codecs

Every codec is clean-room, pure Rust — there is **no external/C compressor
dependency**. The reordered sequence path assembles a shared reference over the
clustered reads and codes each read as a position on it; the reference itself is
2-bit-packed and coded with a clean-room LZMA (or the order-*k* `fqxv-seq` model,
whichever is smaller), split into fixed blocks compressed in parallel. Quality is
a fqzcomp-class context model coded over only the quality levels that occur.
Assembly, the overlap-merge, the reference coder, and the per-block codecs all fan
out with `rayon`, and every stage uses fixed, thread-independent boundaries so
output never depends on the thread count.
