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
    Measured 2026-12-26 at commit `9fdda26` (after v0.8.1, unreleased), every tool
    included, except where a figure says otherwise. Each tool ran alone on an
    otherwise idle node, once, reading and writing the node's own disk. Earlier
    revisions of this page used the cluster's shared filesystem, so their speeds,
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
| `fqxv` (default) | **11.32 GB** | 41.6 GB | 20 min 10 s |
| `fqxv --fast` | 31.81 GB | **8.2 GB** | **5 min 11 s** |

A 2.8× smaller archive for 5× the memory and 4× the time. Both round trips matched.
This is a separate run from the tables below, at the same commit: one run each on a
shared, busy node, so take the times as rough. **On a smaller machine, use `--fast`.**
On the 4M-read subsets below the default peaks at 3.1 to 4.0 GB and `--fast` at 1.7 to
1.9 GB.

## NovaSeq 6000, binned quality (DRR174812) — 4M reads, 572 Mbase

![NovaSeq compression ratio — fqxv vs the field](images/illumina_ratio_novaseq.dark.png)
![NovaSeq compression ratio — fqxv vs the field](images/illumina_ratio_novaseq.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **24.0×** | 46 MB/s | 225 MB/s | 8.8 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 22.9× | 83 MB/s | 245 MB/s | 4.0 GB | **yes (order-preserving)** | **yes** |
| SPRING | 22.0× | 105 MB/s | 251 MB/s | 5.8 GB | reordered | — |
| `fqxv --fast` | 9.9× | **386 MB/s** | 208 MB/s | 1.9 GB | **yes** | **yes** |
| fqz_comp | 9.7× | 115 MB/s | 78 MB/s | 0.1 GB | **no** | — |
| zstd -19 | 9.5× | 11 MB/s | 758 MB/s | 3.9 GB | yes | — |
| xz -9 | 9.0× | 10 MB/s | 765 MB/s | 6.8 GB | yes | — |
| gzip | 5.0× | 384 MB/s | 381 MB/s | <0.1 GB | yes | — |

![NovaSeq compress throughput — fqxv vs the field](images/illumina_speed_novaseq.dark.png)
![NovaSeq compress throughput — fqxv vs the field](images/illumina_speed_novaseq.light.png)

*Compress throughput in MB/s (higher is faster); fqxv modes in teal. `--fast` keeps up
with gzip at twice its ratio. The default is slower than SPRING and fqz_comp, and 7 to 8×
faster than zstd -19 and xz -9.*

## GAIIx, full-range quality (SRR453566) — 4M reads, 385 Mbase

![GAIIx compression ratio — fqxv vs the field](images/illumina_ratio_gaiix.dark.png)
![GAIIx compression ratio — fqxv vs the field](images/illumina_ratio_gaiix.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **11.97×** | 57 MB/s | 332 MB/s | 5.3 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 10.83× | 66 MB/s | 109 MB/s | 3.1 GB | **yes (order-preserving)** | **yes** |
| SPRING | 10.32× | 98 MB/s | 230 MB/s | 4.7 GB | reordered | — |
| `fqxv --fast` | 7.80× | **432 MB/s** | 252 MB/s | 1.7 GB | **yes** | **yes** |
| fqz_comp | 7.45× | 111 MB/s | 84 MB/s | 0.1 GB | **no** | — |
| xz -9 | 6.15× | 7 MB/s | 547 MB/s | 6.2 GB | yes | — |
| zstd -19 | 6.00× | 13 MB/s | 630 MB/s | 3.4 GB | yes | — |
| gzip | 3.77× | 416 MB/s | 287 MB/s | <0.1 GB | yes | — |

## Reading the numbers

- **The default is smaller than SPRING on both datasets** (22.9× vs 22.0× and 10.83× vs
  10.32×) while keeping read order, which SPRING does not. It no longer stores a
  permutation to do so: on NovaSeq the archive is 34.4 MB of sequence and 30.7 MB of
  quality, where the reordered layout of v0.8 needed 42.7 MB for the sequence (20.4×
  overall). It compresses more slowly than SPRING.
- **`fqxv --order shuffle` is the smallest here**, but by less than before: 5% smaller
  than the default on NovaSeq and 10% on the full-range set, for up to 2.2× the memory.
  It beats SPRING on both. SPRING keeps the read *names*, which cost it 12.4 MB on the
  full-range set and almost nothing on NovaSeq.
- **Neither holds everywhere.** On the hardest short-read case in the wider matrix
  (MGI/BGISEQ, `bench/RESULTS.md`) SPRING is still smaller, and on 22 bp miRNA reads the
  default (10.25×) is behind SPRING (12.22×) and fqz_comp (12.94×). There
  `--order shuffle` is the smallest, at 15.14×.
- **The default decodes more slowly than `--fast` when there are few blocks**: 109 against
  252 MB/s on the full-range subset. With more blocks it is faster; see
  [Decode scaling](decode-scaling.md).
- **`--fast` trades ratio for speed**: still ahead of fqz_comp, zstd and xz on ratio, at
  the compress speed of gzip.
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
| `fqxv` (default) | **5.07×** | **611.0M** | 10.2M | 600.5M | 0.053 |
| `fqxv --fast` | 5.04× | 614.8M | 12.3M | 601.0M | 0.064 |
| CoLoRd `-p ratio` | 4.71× | 658.3M | **9.0M** | 649.0M | **0.046** |
| CoLoRd (default) | 4.69× | 661.3M | 9.7M | 651.2M | 0.050 |

**`hifi_revio_wgs`** (SRR36938642, Revio, 1.35 Gbase, ordinary coverage):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **38.47×** | **71.3M** | **29.2M** | **40.5M** | **0.173** |
| CoLoRd `-p ratio` | 31.75× | 86.4M | 31.3M | 53.2M | 0.186 |
| CoLoRd (default) | 26.17× | 104.8M | 43.4M | 59.5M | 0.257 |
| `fqxv --fast` | 23.01× | 119.2M | 77.2M | 40.5M | 0.457 |

**`hifi_revio_amplicon`** (SRR37533400, Revio, 604 Mbase):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **23.90×** | **53.3M** | 4.8M | **45.7M** | 0.063 |
| `fqxv --fast` | 23.89× | 53.3M | 4.8M | 45.8M | 0.063 |
| CoLoRd `-p ratio` | 21.48× | 59.3M | **3.8M** | 52.0M | **0.050** |
| CoLoRd (default) | 20.08× | 63.5M | 4.3M | 55.6M | 0.057 |

CoLoRd's default priority is `-p memory`. Its third preset, `-p balanced`, falls
between the two shown: 3.09× on ONT, 4.69× on `ecoli_hifi`, 28.68× on Revio WGS
and 20.17× on the amplicon set. Those four figures are from 2026-12-24 and were not
measured again; the other CoLoRd archives came out the same size as then.

What the streams show:

- **fqxv is smaller than CoLoRd on all three HiFi sets**: by 17% on Revio WGS, 10% on
  the amplicon set and 7% on `ecoli_hifi`, against `-p ratio`. On ONT the default is
  0.3% larger, and `-l 9` is 1.1% smaller.
- **Quality is where fqxv leads**, on every set: by 7.5% on `ecoli_hifi`, 12% on the
  amplicon set, 24% on Revio WGS and 3.5% on ONT.
- **CoLoRd still codes sequence smaller on three of the four sets.** The exception is
  Revio WGS, where grouping overlapping reads takes fqxv's sequence stream from 77.2M
  to 29.2M.

### Long-read speed

fqxv is much slower than CoLoRd at compressing long reads, and takes more memory. 16
threads on an idle node, compress seconds and peak memory. Each column was measured on
one machine, but the machines differ, so compare down a column and not across.

| Tool | `ecoli_ont` | `ecoli_hifi` | `hifi_revio_wgs` | `hifi_revio_amplicon` |
| --- | ---: | ---: | ---: | ---: |
| `fqxv` (default) | 274 s, 12.2 GB | 2,979 s, 13.5 GB | 679 s, 12.2 GB | 1,108 s, 16.4 GB |
| `fqxv --fast` | 58 s, 10.5 GB | 907 s, 20.4 GB | 297 s, 11.3 GB | 557 s, 16.0 GB |
| CoLoRd `-p ratio` | 50 s, 3.2 GB | 354 s, 3.7 GB | 91 s, 4.1 GB | 173 s, 2.9 GB |

These times, and the ones in the next table, predate #378, which cut PacBio HiFi compress
times by 1.3 to 13 times at practically the same archive sizes. Before and after are in
[the design notes](design/longread.md#wiring-and-the-per-block-coverage-cap).

**On HiFi, whether the default is worth its time depends on coverage.** On Revio WGS its
archive is 40% smaller than `--fast`'s for 2.3× the time. On the two sets where a shared reference
already covers the reads it gains 0.6% (`ecoli_hifi`) and 0.05% (amplicon) for 2 to 3.3×
the time: use `--fast` there.

**Long reads are smaller but mostly slower than in v0.8.1.** A larger quality model
([contexts](design/longread.md#quality-contexts)) and, in the default, grouping came
since; their shares of the time were not measured apart. The exception is Nanopore
decoding by default, which now runs in parallel. Both versions on Xeon Gold 6240R nodes,
16 threads; compress / decompress seconds, then archive size:

| | v0.8.1 default | `--fast` now | v0.8.1 `--max` | default now |
| --- | ---: | ---: | ---: | ---: |
| `ecoli_ont` | 48 / 12 | 49 / 19 | 165 / 52 | 235 / 19 |
| | 203.9M | 196.4M | 197.1M | 192.2M |
| `ecoli_hifi` | 381 / 46 | 1,011 / 75 | 476 / 64 | 3,381 / 130 |
| | 650.7M | 614.8M | 649.5M | 611.0M |
| `hifi_revio_amplicon` | 491 / 7 | 530 / 16 | 530 / 17 | 1,051 / 30 |
| | 58.5M | 53.3M | 58.4M | 53.3M |

### Lossy quality

The fqxv rows here are `--fast`. `--quality-bin ont` cuts the ONT quality stream by 3.6×
(mean |Δ| 3.35). Binning removes the stream fqxv is best at and leaves sequence
dominant, so the platform match matters — see
[Lossy quality binning](cli/compress.md#lossy-quality-binning).
CoLoRd's default lossy mode is still smaller on ONT (76.8M vs 82.3M for
`binont`). On HiFi the two are not at matched fidelity: on `ecoli_hifi` CoLoRd's
default keeps far more quality detail than `binhifi` (mean |Δ| 6.3 vs 14.3) in a
larger archive (132.1M vs 107.3M).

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
(its full-range quality stream is most of the archive). Refreshed 2026-12-26 —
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
