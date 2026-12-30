# Benchmarks

How `fqxv` compares with general-purpose and FASTQ compressors on size, speed and memory.
Results depend on the data (WGS or RNA-seq, coverage, full-range or binned qualities), so
try it on your own files. Decompression on many threads has [its own page](decode-scaling.md).

The tables compare three lossless modes of `fqxv`:

- **`fqxv`** (the default): the smallest archive that gives everything back.
- **`fqxv --fast`**: faster and much lighter on memory, also keeps everything.
- **`fqxv --order shuffle`**: keeps sequences and qualities but discards read order and
  replaces names with numbers (mates stay together). SPRING also discards order, but keeps
  names. These rows add `-l 9`.

## What the default costs

The default spends memory and time to get a smaller archive. On a 30x human genome (HG001),
32 threads:

| | Archive | Peak memory | Compress |
| --- | ---: | ---: | ---: |
| `fqxv` (default) | 10.02 GB | 35.2 GB | 15 min 5 s |
| `fqxv --fast` | 31.65 GB | **10.1 GB** | **4 min 38 s** |
| `fqxv --order shuffle` | **8.82 GB** | 36.2 GB | 21 min 57 s |

The default archive is 3.2× smaller than the `--fast` one, for 3.5× the memory and 3.3× the
time. **On a smaller machine, use `--fast`.** On the 4M-read sets below the default peaks at
5.2 to 6.1 GB and `--fast` at 2.3 to 2.5 GB.

## NovaSeq 6000, binned quality (DRR174812), 4M reads, 572 Mbase

![NovaSeq compression ratio: fqxv vs the field](images/illumina_ratio_novaseq.dark.png)
![NovaSeq compression ratio: fqxv vs the field](images/illumina_ratio_novaseq.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **28.9×** | 156 MB/s | 531 MB/s | 5.6 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 24.4× | 179 MB/s | 589 MB/s | 6.1 GB | **yes (order-preserving)** | **yes** |
| SPRING | 22.0× | 104 MB/s | 260 MB/s | 5.8 GB | reordered | — |
| `fqxv --fast` | 9.9× | 357 MB/s | 228 MB/s | 2.5 GB | **yes** | **yes** |
| fqz_comp | 9.7× | 115 MB/s | 78 MB/s | 0.1 GB | **no** | — |
| zstd -19 | 9.5× | 11 MB/s | 750 MB/s | 3.9 GB | yes | — |
| xz -9 | 9.0× | 10 MB/s | **777 MB/s** | 6.8 GB | yes | — |
| gzip | 5.0× | **383 MB/s** | 380 MB/s | <0.1 GB | yes | — |

![NovaSeq compress throughput: fqxv vs the field](images/illumina_speed_novaseq.dark.png)
![NovaSeq compress throughput: fqxv vs the field](images/illumina_speed_novaseq.light.png)

*Compress throughput in MB/s (higher is faster); fqxv modes in teal. `--fast` runs at 93% of
the speed of gzip (`pigz`) for twice its ratio. The default is 1.7× as fast as SPRING, 1.6× as
fast as fqz_comp, and 16 to 18× as fast as zstd -19 and xz -9.*

## GAIIx, full-range quality (SRR453566), 4M reads, 385 Mbase

![GAIIx compression ratio: fqxv vs the field](images/illumina_ratio_gaiix.dark.png)
![GAIIx compression ratio: fqxv vs the field](images/illumina_ratio_gaiix.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --order shuffle`** | **13.10×** | 195 MB/s | 392 MB/s | 3.0 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 10.85× | 256 MB/s | 379 MB/s | 5.2 GB | **yes (order-preserving)** | **yes** |
| SPRING | 10.32× | 97 MB/s | 213 MB/s | 4.7 GB | reordered | — |
| `fqxv --fast` | 7.81× | 382 MB/s | 256 MB/s | 2.3 GB | **yes** | **yes** |
| fqz_comp | 7.45× | 111 MB/s | 84 MB/s | 0.1 GB | **no** | — |
| xz -9 | 6.15× | 7 MB/s | 545 MB/s | 6.2 GB | yes | — |
| zstd -19 | 6.00× | 13 MB/s | **637 MB/s** | 3.4 GB | yes | — |
| gzip | 3.77× | **416 MB/s** | 287 MB/s | <0.1 GB | yes | — |

## What the short-read tables show

- **The default is smaller than SPRING on both sets** (24.4× against 22.0×, and 10.85×
  against 10.32×) and keeps read order. It compresses 1.7× as fast on NovaSeq and 2.6× as
  fast on GAIIx, and decompresses 1.8 to 2.3× as fast.
- **`--order shuffle` is the smallest**, 16 to 17% smaller than the default, in 1.2 to 1.3
  times the time and with less memory. SPRING keeps read names, which cost it 12.4 MB on the
  GAIIx set and almost nothing on NovaSeq. The lead of shuffle is larger than that.
- **SPRING is still smaller on some data.** It wins on an MGI/BGISEQ set
  ([`bench/RESULTS.md`](https://github.com/rnabioco/fqxv/blob/main/bench/RESULTS.md)). On
  22 bp miRNA reads the default (10.23×) is behind SPRING (12.22×) and fqz_comp (12.94×),
  and `--order shuffle` is the smallest at 15.14×.
- **The default decompresses faster than `--fast`**, 1.5× on GAIIx and 2.6× on NovaSeq, and
  faster than gzip on both. zstd and xz are faster still (see [Decode
  scaling](decode-scaling.md)).
- **`--fast` trades size for speed**: a smaller archive than fqz_comp, zstd and xz, at over
  90% of the compression speed of gzip.
- **Every `fqxv` archive gave back the original content** (sequences and qualities, plus
  names in the order-preserving modes). `fqz_comp` failed that check on both sets.

## Long reads (ONT / PacBio)

For Nanopore, per-base qualities usually matter little: the data are noisy and the
common uses (contig assembly, mRNA isoform discovery) are not single-base assays, so
[quality binning](#lossy-quality) is usually a sensible choice. Variant calling and
similar single-base work is where qualities can still matter.

The tables below compare lossless archives with CoLoRd `-q org`, its lossless quality mode,
in the mode for the platform (`compress-ont` or `compress-pbhifi`), at its default priority
and at `-p ratio`, its best-ratio preset. Sizes are in MB (10⁶ bytes); totals include read
names, and bits/base counts sequence only.

!!! note

    The Nanopore figures on this page were measured with v0.10.0. The default and `--level 9`
    have since changed how they [compress Nanopore
    sequence](design/longread.md#the-k-mer-graph-coder): archives are 2 to 6% smaller and
    decompress 1.8 to 3.5 times as slowly. `--fast` is unchanged.

![Long-read compression ratio: fqxv vs CoLoRd](images/longread_ratio.dark.png)
![Long-read compression ratio: fqxv vs CoLoRd](images/longread_ratio.light.png)

*Whole-file ratio (higher is better); fqxv in teal. Bars are lossless, the fqxv default
against CoLoRd `-p ratio -q org`, except the two marked **lossy**: the fqxv default with
`--quality-bin ont` and the default lossy quality of CoLoRd (at its default priority). Those
two discard quality detail (mean \|Δ\| 3.35 and 2.64 Phred), so compare them only with
each other.*

**`ecoli_ont`** (DRR205413, 301 Mbase, 21,140 reads, mean Q≈11.5, noisy older
basecaller):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv -l 9` | **3.19×** | **189.4M** | 33.4M | **156.0M** | 0.887 |
| CoLoRd `-p ratio` | 3.15× | 191.6M | **28.2M** | 163.3M | **0.750** |
| `fqxv` (default) | 3.14× | 192.2M | 34.4M | 157.6M | 0.915 |
| `fqxv --fast` | 3.08× | 196.4M | 38.6M | 157.7M | 1.025 |
| CoLoRd (default) | 3.05× | 197.9M | 31.4M | 166.5M | 0.833 |

On Nanopore the default is not the smallest mode. It gives up 1.4% to `-l 9` in order to
decompress on many threads.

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

The default priority of CoLoRd is `-p memory`. Its third preset, `-p balanced`, falls between
the two shown: 3.09× on ONT, 4.69× on `ecoli_hifi`, 28.68× on Revio WGS and 20.17× on the
amplicon set.

In summary:

- **On PacBio HiFi fqxv is smaller than CoLoRd on all three sets**: by 17% on Revio WGS, 10%
  on the amplicon set and 7% on `ecoli_hifi`, against `-p ratio`. On Nanopore the default is
  0.3% larger, and `-l 9` is 1.1% smaller.
- **fqxv stores quality scores smaller on every set**: by 7.3% on `ecoli_hifi`, 12% on the
  amplicon set, 24% on Revio WGS and 3.5% on ONT.
- **CoLoRd stores sequence smaller on three of the four sets.** The exception is Revio WGS,
  where grouping overlapping reads takes the sequence from 77.2M to 29.2M.

### Long-read speed

Compress seconds and peak memory, 16 threads:

| Tool | `ecoli_ont` | `ecoli_hifi` | `hifi_revio_wgs` | `hifi_revio_amplicon` |
| --- | ---: | ---: | ---: | ---: |
| `fqxv` (default) | 57 s, 7.8 GB | 141 s, 10.4 GB | 112 s, 14.1 GB | 91 s, 5.9 GB |
| `fqxv --fast` | **22 s**, 6.6 GB | **102 s**, 15.3 GB | **75 s**, 10.8 GB | **57 s**, 5.0 GB |
| CoLoRd `-p ratio` | 48 s, **3.2 GB** | 301 s, **3.7 GB** | 94 s, **4.1 GB** | 167 s, **2.9 GB** |

**`--fast` compresses faster than the best-ratio preset of CoLoRd on all four sets, and the default
on two of them.** fqxv takes 1.8 to 4.1 times the memory. The default priority of CoLoRd,
`-p memory`, is quicker than its `-p ratio` and was not timed under the same conditions.

**On HiFi, whether the default is worth its time depends on coverage.** On Revio WGS, at
ordinary coverage, its archive is 40% smaller than that of `--fast` for 1.5 times the time.
On the high-coverage and amplicon sets it gains 0.4% and nothing for 1.4 to 1.6× the time, so
use `--fast` there.

## Lossy quality

`--quality-bin` rounds quality scores for a smaller archive; sequences, names and order are
kept. The tables give the ratio of **default-mode** archives of whole files (R1 alone for
paired runs), so they differ from the 4M-read tables above. The mean absolute error per base
(mean \|Δ\|, Phred) is in parentheses or in its own column.

| Short-read set | lossless | `bin8` | `bin4` | `bin2` |
| --- | ---: | ---: | ---: | ---: |
| NovaSeq 6000 (DRR174812) | 27.76× | 27.76× (0.21) | 27.76× (2.85) | 41.44× (0.67) |
| GAIIx (SRR453566) | 10.53× | 17.98× (1.18) | 31.30× (2.61) | 35.66× (3.47) |

The NovaSeq run already has only four quality values. `bin8` and `bin4` change some of them
but merge none, so there they lose accuracy without making the archive smaller.

| Long-read set | table | lossless | binned | mean \|Δ\| |
| --- | --- | ---: | ---: | ---: |
| `ecoli_ont` | `ont` | 3.14× | 7.72× | 3.35 |
| `ecoli_hifi` | `hifi` | 5.07× | 29.87× | 14.33 |
| `hifi_revio_wgs` | `hifi` | 38.46× | 56.72× | 4.83 |
| `hifi_revio_amplicon` | `hifi` | 23.89× | 48.47× | 4.56 |

`ont` and `hifi` differ only in Q93, which `hifi` keeps as its own level. Use the table for
your platform (see [Lossy quality binning](cli/compress.md#lossy-quality-binning)).

Compared with the default lossy quality of CoLoRd, on `ecoli_ont` the CoLoRd archive is 2%
smaller (76.8M against 78.2M) and keeps more detail (mean \|Δ\| 2.64 against 3.35). On
`ecoli_hifi` CoLoRd keeps far more detail than `hifi` (mean \|Δ\| 6.3 against 14.3) in a
larger archive (132.1M against 103.8M).

## Storage vs the native NCBI `.sra`

Public FASTQ usually comes from NCBI as `.sra`, which is already compressed. A lossless
`.fqxv` archive from the default mode is smaller than the `.sra` on every platform, about
half its size on average (geometric mean 0.47).

![fqxv vs native sra: archive size by run](images/sra_vs_native.dark.png)
![fqxv vs native sra: archive size by run](images/sra_vs_native.light.png)

*Size of each run in each format (smaller is better): the raw `.fastq`, the `.sra` from
NCBI and the default `fqxv` archive. Both mates are counted, and `.sra` sizes come from
`sracha info`. NovaSeq gains most, since its qualities are binned already, and ONT least,
since full-range qualities are most of its archive.*

## Do the reads survive?

We aligned original reads and reads that had been through `fqxv` with `bwa mem` and compared
the BAM files (`bench/scripts/bam_identity.sh`). On *E. coli* MiSeq (SRR2627175, 2.19 M
reads, GCF_000005845.2):

| Mode | BAM compared with original | Detail |
| --- | --- | --- |
| lossless (default) | **byte-identical** | every field, including the coordinate-sorted file |
| `--order any` | **byte-identical** | kept the order of this single-end input |
| `--order shuffle` | differs | reads are renamed and reordered, as asked |
| `--quality-bin bin8` | same alignments; QUAL differs | mean \|Δ\| 1.10, max 4 Phred (72.7% of bases) |
| `--quality-bin bin4` | same alignments; QUAL differs | mean \|Δ\| 2.79, max 10 Phred (96.7%) |
| `--quality-bin bin2` | same alignments; QUAL differs | mean \|Δ\| 1.90, max 13 Phred (78.0%) |

With quality binning no read moved; only the quality strings changed.

!!! note "Read order can change alignments"

    Shuffling the same reads and aligning them again made `bwa mem` place about 1.2% of them
    differently, whatever the thread count or `-K`. To reproduce a BAM exactly, keep the read
    order, as the default and `--fast` do.

## How these were measured

- Measured 2026-12-30 with v0.10.0 (commit `ac46eb3`), except the 30x genome (commit
  `5a24677`), the CoLoRd `-p balanced` ratios (2026-12-24) and the CoLoRd stream sizes
  (2026-12-26).
- Every time and memory figure is one run, alone on its node (Xeon Gold 6240R), reading and
  writing local disk.
- The Illumina tables use the first 4M reads and 44 threads. Ratios are higher on whole files,
  which [`bench/RESULTS.md`](https://github.com/rnabioco/fqxv/blob/main/bench/RESULTS.md)
  reports, along with MiSeq, MGI/BGISEQ and miRNA data.
- Tool versions are those of `pixi.lock` for the `bench` environment. The scripts are in
  [`bench/`](https://github.com/rnabioco/fqxv/tree/main/bench).
