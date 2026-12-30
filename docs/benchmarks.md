# Benchmarks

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
    Measured 2026-12-29 at commit `166f3af` (after v0.9.0, unreleased), every tool
    included, except where a figure says otherwise. Every time and memory figure is one
    run, alone on its node, reading and writing the node's own disk; all those nodes have
    Xeon Gold 6240R CPUs. Revisions of this page from before December 2026 used the
    cluster's shared filesystem, so their speeds,
    decompression above all, are not comparable with these. The Illumina tables are
    **4M-read subsets**; the whole-file per-dataset matrix, the source of the
    ratios quoted in the README, lives in the repository's `bench/RESULTS.md`, along
    with MiSeq, MGI/BGISEQ and miRNA rows this page does not cover. Its ratios are
    higher because ratio grows with file size. Field-tool versions are whatever the
    repository's `pixi.lock` pins for the `bench` environment (`pixi list -e bench`).

`fqxv` has three lossless operating points and, uniquely among the tools here, is
**deterministic** (byte-identical output regardless of thread count):

- **`fqxv`** (the default) — the smallest archive that gives everything back. It looks
  for redundancy across reads: short reads are coded against a
  [shared reference](design/shared-reference.md) assembled from them, and
  [overlapping long reads are grouped](design/longread.md#grouping-reads-into-blocks).
  Up to v0.8 this was `--max`, which on short reads reordered instead.
- **`fqxv --fast`** — block-local, preserves everything. This was the default up to v0.8.
- **`fqxv --order shuffle`** — reads come back as the same sequence+quality multiset but
  **renumbered** (original names and order discarded; mates stay together). SPRING discards the order too, but
  keeps the names. The rows here add `-l 9`.

### What the default costs

The default buys its ratio with memory and time. On a 30x human genome (HG001), 32
threads:

| | Archive | Peak memory | Compress |
| --- | ---: | ---: | ---: |
| `fqxv` (default) | 10.02 GB | 35.3 GB | 21 min 58 s |
| `fqxv --fast` | 31.65 GB | **9.8 GB** | **4 min 50 s** |
| `fqxv --order shuffle` | **8.82 GB** | 34.7 GB | 21 min 31 s |

The default's archive is 3.2× smaller than `--fast`'s, for 3.6× the memory and 4.5× the time. All three
round trips matched. The default is slower here than at the previous revision (`31aa27f`, 10.13 GB):
run in turn on one node, twice each, that build took 16 to 17 minutes and this one 22. **On a smaller machine, use `--fast`.**

On the 4M-read subsets below the default peaks at 5.1 to 6.1 GB and `--fast` at 2.3 to
2.5 GB.

## NovaSeq 6000, binned quality (DRR174812) — 4M reads, 572 Mbase

![NovaSeq compression ratio — fqxv vs the field](images/illumina_ratio_novaseq.dark.png)
![NovaSeq compression ratio — fqxv vs the field](images/illumina_ratio_novaseq.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **28.9×** | 152 MB/s | 523 MB/s | 5.3 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 24.4× | 178 MB/s | 584 MB/s | 6.1 GB | **yes (order-preserving)** | **yes** |
| SPRING | 22.0× | 103 MB/s | 262 MB/s | 5.9 GB | reordered | — |
| `fqxv --fast` | 9.9× | 355 MB/s | 220 MB/s | 2.5 GB | **yes** | **yes** |
| fqz_comp | 9.7× | 115 MB/s | 78 MB/s | 0.1 GB | **no** | — |
| zstd -19 | 9.5× | 11 MB/s | 746 MB/s | 3.9 GB | yes | — |
| xz -9 | 9.0× | 10 MB/s | **773 MB/s** | 6.8 GB | yes | — |
| gzip | 5.0× | **383 MB/s** | 381 MB/s | <0.1 GB | yes | — |

![NovaSeq compress throughput — fqxv vs the field](images/illumina_speed_novaseq.dark.png)
![NovaSeq compress throughput — fqxv vs the field](images/illumina_speed_novaseq.light.png)

*Compress throughput in MB/s (higher is faster); fqxv modes in teal. `--fast` runs at 93% of
the speed of gzip (`pigz`) for twice its ratio. The default is 1.7× as fast as SPRING, 1.5× as
fast as fqz_comp, and 16 to 18× as fast as zstd -19 and xz -9.*

## GAIIx, full-range quality (SRR453566) — 4M reads, 385 Mbase

![GAIIx compression ratio — fqxv vs the field](images/illumina_ratio_gaiix.dark.png)
![GAIIx compression ratio — fqxv vs the field](images/illumina_ratio_gaiix.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **13.10×** | 192 MB/s | 393 MB/s | 4.0 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 10.85× | 266 MB/s | 373 MB/s | 5.1 GB | **yes (order-preserving)** | **yes** |
| SPRING | 10.32× | 95 MB/s | 243 MB/s | 4.7 GB | reordered | — |
| `fqxv --fast` | 7.81× | 380 MB/s | 256 MB/s | 2.3 GB | **yes** | **yes** |
| fqz_comp | 7.45× | 111 MB/s | 85 MB/s | 0.1 GB | **no** | — |
| xz -9 | 6.15× | 7 MB/s | 543 MB/s | 6.2 GB | yes | — |
| zstd -19 | 6.00× | 13 MB/s | **634 MB/s** | 3.4 GB | yes | — |
| gzip | 3.77× | **418 MB/s** | 286 MB/s | <0.1 GB | yes | — |

## Reading the numbers

- **The default is smaller than SPRING on both datasets** (24.4× vs 22.0× and 10.85× vs
  10.32×) while keeping read order, which SPRING does not. It compresses 1.7× as fast on
  NovaSeq and 2.8× as fast on the full-range set, and decompresses 1.5 to 2.2× as fast.
- **`fqxv --order shuffle` is the smallest here**: 16 to 17% smaller than the default, in
  1.2 to 1.4 times the time and slightly less memory. SPRING keeps the
  read *names*, which cost it 12.4 MB on the full-range set and almost nothing on NovaSeq;
  shuffle is ahead by more than that.
- **Neither holds everywhere.** On the hardest short-read case in the wider matrix
  (MGI/BGISEQ, `bench/RESULTS.md`) SPRING is still smaller, and on 22 bp miRNA reads the
  default (10.23×) is behind SPRING (12.22×) and fqz_comp (12.94×). There
  `--order shuffle` is the smallest, at 15.14×.
- **The default decodes faster than `--fast`**, by 1.5× on the full-range set and 2.7× on
  NovaSeq, and faster than gzip on both. Small files used to have too few blocks for that; see
  [Decode scaling](decode-scaling.md). zstd and xz are still faster.
- **`--fast` trades ratio for speed**: still ahead of fqz_comp, zstd and xz on ratio, at
  over 90% of the compress speed of gzip.
- **Determinism and verified losslessness are `fqxv`'s alone here.** Every `fqxv`
  archive round-trips its exact content (sequence+quality multiset, and names in
  the order-preserving modes); `fqz_comp` fails the content round-trip in this harness
  on both sets.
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

*Whole-file lossless ratio, fqxv default vs CoLoRd `-p ratio -q org` (higher is
better); fqxv in teal.*

**`ecoli_ont`** (DRR205413, 301 Mbase, 21,140 reads, mean Q≈11.5 — noisy older
basecaller):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv -l 9` | **3.19×** | **189.4M** | 33.4M | **156.0M** | 0.887 |
| CoLoRd `-p ratio` | 3.15× | 191.6M | **28.2M** | 163.3M | **0.750** |
| `fqxv` (default) | 3.14× | 192.2M | 34.4M | 157.6M | 0.915 |
| `fqxv --fast` | 3.08× | 196.4M | 38.6M | 157.7M | 1.025 |
| CoLoRd (default) | 3.05× | 197.9M | 31.4M | 166.5M | 0.833 |

On Nanopore the default is not the smallest mode: it keeps the blocks and quality
segments of `--fast`, which decode in parallel. `-l 9` gives that up for 1.4% of the
archive.

**`ecoli_hifi`** (SRR11434954 subset, Sequel II, 1.55 Gbase, mean Q≈27, ~300×):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **5.07×** | **611.9M** | 10.2M | 601.4M | 0.053 |
| `fqxv --fast` | 5.04× | 614.6M | 12.2M | 601.0M | 0.064 |
| CoLoRd `-p ratio` | 4.71× | 658.3M | **9.0M** | 649.0M | **0.046** |
| CoLoRd (default) | 4.69× | 661.3M | 9.7M | 651.2M | 0.050 |

**`hifi_revio_wgs`** (SRR36938642, Revio, 1.35 Gbase, ordinary coverage):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **38.46×** | **71.3M** | **29.2M** | **40.5M** | **0.173** |
| CoLoRd `-p ratio` | 31.75× | 86.4M | 31.3M | 53.2M | 0.186 |
| CoLoRd (default) | 26.17× | 104.8M | 43.4M | 59.5M | 0.257 |
| `fqxv --fast` | 23.01× | 119.2M | 77.2M | 40.5M | 0.457 |

**`hifi_revio_amplicon`** (SRR37533400, Revio, 604 Mbase):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **23.89×** | **53.3M** | 4.8M | **45.8M** | 0.063 |
| `fqxv --fast` | **23.89×** | **53.3M** | 4.8M | **45.8M** | 0.063 |
| CoLoRd `-p ratio` | 21.48× | 59.3M | **3.8M** | 52.0M | **0.050** |
| CoLoRd (default) | 20.08× | 63.5M | 4.3M | 55.6M | 0.057 |

CoLoRd's default priority is `-p memory`. Its third preset, `-p balanced`, falls
between the two shown: 3.09× on ONT, 4.69× on `ecoli_hifi`, 28.68× on Revio WGS
and 20.17× on the amplicon set. Those four figures are from 2026-12-24, and CoLoRd's stream
sizes from 2026-12-26. Neither was measured again; the other CoLoRd archives came out the same
size as then, to within 0.01%.

What the streams show:

- **fqxv is smaller than CoLoRd on all three HiFi sets**: by 17% on Revio WGS, 10% on
  the amplicon set and 7% on `ecoli_hifi`, against `-p ratio`. On ONT the default is
  0.3% larger, and `-l 9` is 1.1% smaller.
- **Quality is where fqxv leads**, on every set: by 7.3% on `ecoli_hifi`, 12% on the
  amplicon set, 24% on Revio WGS and 3.5% on ONT.
- **CoLoRd still codes sequence smaller on three of the four sets.** The exception is
  Revio WGS, where grouping overlapping reads takes fqxv's sequence stream from 77.2M
  to 29.2M.

### Long-read speed

Compress seconds and peak memory, 16 threads:

| Tool | `ecoli_ont` | `ecoli_hifi` | `hifi_revio_wgs` | `hifi_revio_amplicon` |
| --- | ---: | ---: | ---: | ---: |
| `fqxv` (default) | 57 s, 11.9 GB | 137 s, 14.9 GB | 110 s, 14.7 GB | 89 s, 5.9 GB |
| `fqxv --fast` | **21 s**, 11.6 GB | **98 s**, 20.1 GB | **75 s**, 10.8 GB | **57 s**, 5.0 GB |
| CoLoRd `-p ratio` | 48 s, **3.2 GB** | 301 s, **3.7 GB** | 94 s, **4.1 GB** | 167 s, **2.9 GB** |

**`--fast` compresses faster than CoLoRd's best-ratio preset on all four sets, and the default
on two of them.** fqxv takes 1.7 to 5.4 times the memory. This is new since v0.8.1, when CoLoRd
was the faster on every set: the slow sequence codecs are now chosen on the first block
([#378](https://github.com/rnabioco/fqxv/pull/378)), and overlap search and alignment are
faster (#380, #381). CoLoRd's default priority, `-p memory`, is quicker than its `-p ratio` and
was not timed under the same conditions.

**On HiFi, whether the default is worth its time depends on coverage.** On Revio WGS its
archive is 40% smaller than `--fast`'s for 1.5 times the time. On the two sets where a shared reference
already covers the reads it gains 0.4% (`ecoli_hifi`) and nothing (amplicon) for 1.4 to 1.6×
the time: use `--fast` there.

**Long reads are smaller and faster to compress than in v0.8.1, but PacBio is mostly slower
to decode**, because of a larger quality model ([contexts](design/longread.md#quality-contexts)).
Nanopore decodes faster by default, as it now runs in parallel. Both versions on Xeon Gold
6240R nodes, 16 threads (v0.8.1 on 2026-12-26); compress / decompress seconds, then archive size:

| | v0.8.1 default | `--fast` now | v0.8.1 `--max` | default now |
| --- | ---: | ---: | ---: | ---: |
| `ecoli_ont` | 48 / 12 | 21 / 18 | 165 / 52 | 57 / 19 |
| | 203.9M | 196.4M | 197.1M | 192.2M |
| `ecoli_hifi` | 381 / 46 | 98 / 73 | 476 / 64 | 137 / 85 |
| | 650.7M | 614.6M | 649.5M | 611.9M |
| `hifi_revio_amplicon` | 491 / 7 | 57 / 16 | 530 / 17 | 89 / 16 |
| | 58.5M | 53.3M | 58.4M | 53.3M |

### Lossy quality

The fqxv rows here are `--fast`. `--quality-bin ont` cuts the ONT quality stream by 3.6×
(mean |Δ| 3.35). Binning removes the stream fqxv is best at and leaves sequence
dominant, so the platform match matters — see
[Lossy quality binning](cli/compress.md#lossy-quality-binning).
CoLoRd's default lossy mode is still smaller on ONT (76.8M vs 82.3M for
`binont`). On HiFi the two are not at matched fidelity: on `ecoli_hifi` CoLoRd's
default keeps far more quality detail than `binhifi` (mean |Δ| 6.3 vs 14.3) in a
larger archive (132.1M vs 107.1M).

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
  a ~10× shrink over the within-read model, and 0.053 with reads grouped by default. Storing the
  reference once instead of per block was the whole gap to the harness result.
  CoLoRd in HiFi mode still codes this stream smaller (0.046–0.050 bits/base).
- **Raw large-window LZMA** — an ordinary-coverage lever. A real genome at typical
  (not 300×) coverage carries **exact** cross-read matches that neither the
  within-read model nor a per-block voted consensus can reach. On the **Revio
  WGS** run (`hifi_revio_wgs`, SRR36938642, 1.35 Gbase) it cut the sequence stream
  from **1.391 to 0.683 bits/base**, taking the whole archive from **9.7× to 17×**.
- **Multi-reference tiling + anchor-restricted coding** — the Nanopore lever,
  offered on PacBio too since #301. Each read is coded against earlier *raw* reads
  with best-of-N reference selection (by default and at `-l 9`), which pays where a
  read sits closer to another single read than to a divergent consensus. Rather
  than re-aligning the whole read, the coder seeds minimizers, chains them, and
  aligns only the short inter-anchor gaps (CoLoRd-style). On ONT, `-l 9` sequence is
  **0.887 bits/base**. On Revio WGS it took the stream from 0.683 to **0.553**
  when it was added. The [match model](design/longread.md#the-match-model) then took it to
  0.457, and grouping reads to **0.173**, where the archive is 38.5×.

See [Long-read support](design/longread.md) for the full analysis.

## Storage vs the native NCBI `.sra`

Most public FASTQ ships as NCBI's `.sra` — itself a compressed columnar store
(2-bit-packed bases, a quality model, spot/name columns). So for anyone pulling
from SRA/ENA the honest question is not "fqxv vs gzip" but "is a lossless `.fqxv`
worth keeping instead of the `.sra` I'd otherwise store?" It is: the default
(fully lossless) is smaller than the native `.sra` on every platform — **~2× on
average** (geomean 0.47 of the `.sra` size).

![fqxv vs native .sra — archive size by run](images/sra_vs_native.dark.png)
![fqxv vs native .sra — archive size by run](images/sra_vs_native.light.png)

*Storage per run in each format (smaller is better): the raw `.fastq` you
download, the native `.sra` NCBI ships, and the lossless default `fqxv` archive.
Both mates counted; `.sra` sizes from `sracha info`. NovaSeq wins most (its
quality is pre-binned, so the lossless point is already compact); ONT wins least
(its full-range quality stream is most of the archive). Refreshed 2026-12-29 —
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
| `--order any` | **byte-identical** | kept the order of this single-end input |
| `--order shuffle` | differs | reads are renamed and reordered, as asked |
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
    does by default and with `--fast`. This is an aligner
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
