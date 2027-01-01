# Benchmarks

How `fqxv` compares with general-purpose and FASTQ compressors on size, speed and memory.
Results depend on the data (WGS or RNA-seq, coverage, full-range or binned qualities), so
try it on your own files. Decompression on many threads has [its own page](decode-scaling.md).

The tables compare three lossless modes of `fqxv`:

- **`fqxv`** (the default): the smallest archive that gives everything back.
- **`fqxv --fast`**: faster and much lighter on memory, also keeps everything.
- **`fqxv --renumber`**: keeps sequences and qualities but discards read order and
  replaces names with numbers (mates stay together). SPRING also discards order, but keeps
  names. These rows add `-l 9`. The releases measured here, and the charts, call this mode
  `--order shuffle`.

## What the default costs

The default spends memory and time to get a smaller archive. On a 30x human genome (HG001),
32 threads:

| | Archive | Peak memory | Compress |
| --- | ---: | ---: | ---: |
| `fqxv` (default) | 9.97 GB | 37.9 GB | 18 min 7 s |
| `fqxv --fast` | 31.65 GB | **10.2 GB** | **4 min 41 s** |
| `fqxv --renumber` | **8.77 GB** | 39.3 GB | 23 min 2 s |

The default archive is 3.2× smaller than the `--fast` one, for 3.7× the memory and 3.9× the
time. **On a smaller machine, use `--fast`.** On the 4M-read sets below the default peaks at
5.1 to 6.4 GB and `--fast` at 2.3 to 2.5 GB.

## NovaSeq 6000, binned quality (DRR174812), 4M reads, 572 Mbase

![NovaSeq compression ratio: fqxv vs the field](images/illumina_ratio_novaseq.dark.png)
![NovaSeq compression ratio: fqxv vs the field](images/illumina_ratio_novaseq.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --renumber`** | **29.2×** | 97 MB/s | 540 MB/s | 5.4 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 24.6× | 110 MB/s | 552 MB/s | 6.4 GB | **yes (order-preserving)** | **yes** |
| SPRING | 22.0× | 104 MB/s | 242 MB/s | 5.8 GB | reordered | — |
| `fqxv --fast` | 9.9× | 353 MB/s | 208 MB/s | 2.5 GB | **yes** | **yes** |
| fqz_comp | 9.7× | 115 MB/s | 78 MB/s | 0.1 GB | **no** | — |
| zstd -19 | 9.5× | 11 MB/s | 750 MB/s | 3.9 GB | yes | — |
| xz -9 | 9.0× | 10 MB/s | **773 MB/s** | 6.8 GB | yes | — |
| gzip | 5.0× | **380 MB/s** | 380 MB/s | <0.1 GB | yes | — |

![NovaSeq compress throughput: fqxv vs the field](images/illumina_speed_novaseq.dark.png)
![NovaSeq compress throughput: fqxv vs the field](images/illumina_speed_novaseq.light.png)

*Compress throughput in MB/s (higher is faster); fqxv modes in teal. `--fast` runs at 93% of
the speed of gzip (`pigz`) for twice its ratio. The default is about as fast as SPRING and
fqz_comp, and 10 to 11× as fast as zstd -19 and xz -9.*

## GAIIx, full-range quality (SRR453566), 4M reads, 385 Mbase

![GAIIx compression ratio: fqxv vs the field](images/illumina_ratio_gaiix.dark.png)
![GAIIx compression ratio: fqxv vs the field](images/illumina_ratio_gaiix.light.png)

*Compression ratio (higher is better); fqxv modes in teal. Full numbers below.*

| Tool | Ratio | Compress | Decompress | Compress memory | Lossless | Deterministic |
| --- | ---: | ---: | ---: | ---: | :---: | :---: |
| **`fqxv --renumber`** | **13.28×** | 119 MB/s | 390 MB/s | 4.4 GB | seq+qual (renumbered) | **yes** |
| **`fqxv`** (default) | 11.00× | 148 MB/s | 375 MB/s | 5.1 GB | **yes (order-preserving)** | **yes** |
| SPRING | 10.32× | 96 MB/s | 242 MB/s | 4.7 GB | reordered | — |
| `fqxv --fast` | 7.81× | 386 MB/s | 247 MB/s | 2.3 GB | **yes** | **yes** |
| fqz_comp | 7.45× | 109 MB/s | 85 MB/s | 0.1 GB | **no** | — |
| xz -9 | 6.15× | 7 MB/s | 547 MB/s | 6.2 GB | yes | — |
| zstd -19 | 6.00× | 12 MB/s | **634 MB/s** | 3.4 GB | yes | — |
| gzip | 3.77× | **416 MB/s** | 286 MB/s | <0.1 GB | yes | — |

## What the short-read tables show

- **The default is smaller than SPRING on both sets** (24.6× against 22.0×, and 11.00×
  against 10.32×) and keeps read order. It compresses about as fast on NovaSeq and 1.5× as
  fast on GAIIx, and decompresses 1.6 to 2.3× as fast.
- **`--renumber` is the smallest**, 16 to 17% smaller than the default, in 1.1 to 1.2
  times the time and with less memory. SPRING keeps read names, which cost it 12.4 MB on the
  GAIIx set and almost nothing on NovaSeq. The lead of `--renumber` is larger than that.
- **On NovaSeq X** (15.2M Arabidopsis reads, ERR13510779, whole R1 file) the default is 21.7×
  and `--renumber` 28.0×, against 16.1× for SPRING.
- **SPRING is still smaller on some data.** It wins on an MGI/BGISEQ set
  ([`bench/RESULTS.md`](https://github.com/rnabioco/fqxv/blob/main/bench/RESULTS.md)). On
  22 bp miRNA reads the default (10.23×) is behind SPRING (12.22×) and fqz_comp (12.94×),
  and `--renumber` is the smallest at 15.14×.
- **The default decompresses faster than `--fast`**, 1.5× on GAIIx and 2.7× on NovaSeq, and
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
| `fqxv -l 9` | **3.43×** | **176.0M** | **20.2M** | **155.7M** | **0.538** |
| `fqxv` (default) | 3.41× | 177.1M | **20.2M** | 156.8M | **0.538** |
| CoLoRd `-p ratio` | 3.15× | 191.6M | 28.2M | 163.3M | 0.750 |
| `fqxv --fast` | 3.08× | 196.4M | 38.6M | 157.7M | 1.025 |
| CoLoRd (default) | 3.05× | 197.9M | 31.4M | 166.5M | 0.833 |

**`ecoli_promethion`** (first 120,000 reads of ERR14126979, PromethION R10.4.1, 1.35 Gbase):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv -l 9` | **6.66×** | **405.6M** | **21.6M** | **382.2M** | **0.128** |
| `fqxv` (default) | 6.61× | 408.8M | **21.6M** | 385.3M | **0.128** |
| `fqxv --fast` | 6.10× | 443.3M | 54.6M | 386.8M | 0.324 |
| CoLoRd `-p ratio` | 6.03× | 448.3M | 27.4M | 419.0M | 0.163 |
| CoLoRd (default) | 5.80× | 466.4M | 36.2M | 428.3M | 0.215 |

**`ecoli_hifi`** (SRR11434954 subset, Sequel II, 1.55 Gbase, mean Q≈27, ~300×):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **5.07×** | **611.9M** | 10.2M | 601.4M | 0.053 |
| `fqxv --fast` | 5.04× | 615.0M | 12.2M | 601.3M | 0.063 |
| CoLoRd `-p ratio` | 4.71× | 658.3M | **9.0M** | 649.0M | **0.046** |
| CoLoRd (default) | 4.69× | 661.3M | 9.7M | 651.2M | 0.050 |

**`hifi_revio_wgs`** (SRR36938642, Revio, 1.35 Gbase, ordinary coverage):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **38.46×** | **71.3M** | **29.2M** | **40.5M** | **0.173** |
| CoLoRd `-p ratio` | 31.75× | 86.4M | 31.3M | 53.2M | 0.186 |
| CoLoRd (default) | 26.17× | 104.8M | 43.4M | 59.5M | 0.257 |
| `fqxv --fast` | 23.00× | 119.2M | 77.2M | 40.5M | 0.457 |

**`hifi_revio_amplicon`** (SRR37533400, Revio, 604 Mbase):

| Tool | Ratio | Total | Sequence | Quality | Sequence bits/base |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **23.88×** | **53.4M** | 4.8M | **45.8M** | 0.063 |
| `fqxv --fast` | **23.88×** | **53.4M** | 4.8M | **45.8M** | 0.063 |
| CoLoRd `-p ratio` | 21.48× | 59.3M | **3.8M** | 52.0M | **0.050** |
| CoLoRd (default) | 20.08× | 63.5M | 4.3M | 55.6M | 0.057 |

The default priority of CoLoRd is `-p memory`. Its third preset, `-p balanced`, falls between
the two shown: 3.09× on ONT, 4.69× on `ecoli_hifi`, 28.68× on Revio WGS and 20.17× on the
amplicon set.

In summary:

- **fqxv is smaller than CoLoRd on all five sets.** Against `-p ratio`, the default is
  smaller by 17% on Revio WGS, 10% on the amplicon set, 7% on `ecoli_hifi`, 8% on MinION and
  9% on PromethION.
- **fqxv stores quality scores smaller on every set**: by 7.3% on `ecoli_hifi`, 12% on the
  amplicon set, 24% on Revio WGS, 3.9% on MinION and 8.0% on PromethION.
- **fqxv stores sequence smaller on both Nanopore sets and on Revio WGS**, and CoLoRd on
  `ecoli_hifi` and the amplicon set. On Revio WGS, grouping overlapping reads takes the
  sequence from 77.2M to 29.2M. On Nanopore the [k-mer graph
  coder](design/longread.md#the-k-mer-graph-coder) is what `--fast` leaves out.

### Long-read speed

Compress seconds and peak memory, 16 threads:

| Tool | `ecoli_ont` | `ecoli_promethion` | `ecoli_hifi` | `hifi_revio_wgs` | `hifi_revio_amplicon` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | 63 s, 7.0 GB | 143 s, 12.3 GB | 140 s, 10.5 GB | 111 s, 14.4 GB | 91 s, 5.9 GB |
| `fqxv --fast` | **21 s**, 6.7 GB | **92 s**, 13.0 GB | **98 s**, 15.4 GB | **75 s**, 10.8 GB | **57 s**, 5.0 GB |
| CoLoRd `-p ratio` | 48 s, **3.2 GB** | 429 s, **5.3 GB** | 301 s, **3.7 GB** | 93 s, **4.2 GB** | 167 s, **2.9 GB** |

**`--fast` compresses faster than the best-ratio preset of CoLoRd on all five sets, and the
default on three of them.** fqxv takes 1.7 to 4.2 times the memory. The default priority of
CoLoRd, `-p memory`, is quicker than its `-p ratio` and was not timed under the same conditions.

**Default Nanopore archives are slow to decompress**: 55 s for the MinION run and 131 s for the
PromethION run on 16 threads, against 18 s and 60 s for `--fast` and 32 s and 94 s for CoLoRd
`-p ratio`.

**On HiFi, whether the default is worth its time depends on coverage.** On Revio WGS, at
ordinary coverage, its archive is 40% smaller than that of `--fast` for 1.5 times the time.
On the high-coverage and amplicon sets it gains 0.5% and nothing for 1.4 to 1.6× the time, so
use `--fast` there.

## Lossy quality

`--lossy-quality` rounds quality scores for a smaller archive; sequences, names and order are
kept. The tables give the ratio of **default-mode** archives of whole files (R1 alone for
paired runs), so they differ from the 4M-read tables above. The mean absolute error per base
(mean \|Δ\|, Phred) is in parentheses or in its own column.

| Short-read set | lossless | `bin8` | `bin4` | `bin2` |
| --- | ---: | ---: | ---: | ---: |
| NovaSeq 6000 (DRR174812) | 28.18× | 28.18× (0.21) | 28.18× (2.85) | 42.37× (0.67) |
| NovaSeq X (ERR13510779) | 21.69× | 21.69× (0.13) | 21.69× (0.00) | 22.68× (3.20) |
| GAIIx (SRR453566) | 10.67× | 18.41× (1.18) | 32.62× (2.61) | 37.39× (3.47) |

Both NovaSeq runs already have only four quality values, so `bin8` and `bin4` do not make
their archives smaller, and where they change a value they only lose accuracy.

| Long-read set | table | lossless | binned | mean \|Δ\| |
| --- | --- | ---: | ---: | ---: |
| `ecoli_ont` | `ont` | 3.41× | 9.45× | 3.35 |
| `ecoli_promethion` | `ont` | 6.61× | 47.72× | 10.18 |
| `ecoli_hifi` | `hifi` | 5.07× | 29.87× | 14.33 |
| `hifi_revio_wgs` | `hifi` | 38.46× | 56.72× | 4.83 |
| `hifi_revio_amplicon` | `hifi` | 23.88× | 48.47× | 4.56 |

`ont` and `hifi` differ only in Q93, which `hifi` keeps as its own level. Use the table for
your platform (see [Lossy quality binning](cli/compress.md#lossy-quality-binning)).

Compared with the default lossy quality of CoLoRd, on Nanopore the fqxv archive is smaller
and CoLoRd keeps more detail: 63.9M against 76.8M on `ecoli_ont` (mean \|Δ\| 3.35 against
2.64), and 56.6M against 72.7M on `ecoli_promethion` (10.18 against 4.46). On `ecoli_hifi`
CoLoRd keeps far more detail than `hifi` (mean \|Δ\| 6.3 against 14.3) in a larger archive
(132.1M against 103.8M).

## Storage vs the native NCBI `.sra`

Public FASTQ usually comes from NCBI as `.sra`, which is already compressed. A lossless
`.fqxv` archive from the default mode is smaller than the `.sra` on every platform, about
43% of its size on average (geometric mean).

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
| `--renumber` | differs | reads are renamed and reordered, as asked |
| `--lossy-quality=bin8` | same alignments; QUAL differs | mean \|Δ\| 1.10, max 4 Phred (72.7% of bases) |
| `--lossy-quality=bin4` | same alignments; QUAL differs | mean \|Δ\| 2.79, max 10 Phred (96.7%) |
| `--lossy-quality=bin2` | same alignments; QUAL differs | mean \|Δ\| 1.90, max 13 Phred (78.0%) |

With quality binning no read moved; only the quality strings changed.

!!! note "Read order can change alignments"

    Shuffling the same reads and aligning them again made `bwa mem` place about 1.2% of them
    differently, whatever the thread count or `-K`. To reproduce a BAM exactly, keep the read
    order, as the default and `--fast` do.

## How these were measured

- Measured 2026-12-31 with v0.12.0 (commit `6e5302c`), except the CoLoRd `-p balanced` ratios
  (2026-12-24).
- Every time and memory figure is one run, alone on its node (Xeon Gold 6240R), reading and
  writing local disk.
- The Illumina tables use the first 4M reads and 44 threads. Ratios are higher on whole files,
  which [`bench/RESULTS.md`](https://github.com/rnabioco/fqxv/blob/main/bench/RESULTS.md)
  reports, along with NovaSeq X, MiSeq, MGI/BGISEQ and miRNA data.
- Tool versions are those of `pixi.lock` for the `bench` environment. The scripts are in
  [`bench/`](https://github.com/rnabioco/fqxv/tree/main/bench).
