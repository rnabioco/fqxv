# Decode scaling

How fast an archive turns back into FASTQ as you add threads, compared with `gzip`, `pigz`
and `zstd` on the same reads. `gzip` files cannot be decompressed in parallel, so tools that
read them gain nothing past a few threads. `fqxv` archives are made of independent blocks,
which decompress in parallel. ([Teyssier & Dobin 2026](https://doi.org/10.1371/journal.pcbi.1014181)
describe why this matters for analysis tools.)

## Results

Speed is in MB of FASTQ written per second (one timed run per point). "ratio" is the size of
the FASTQ divided by the compressed size, on these inputs.

### NovaSeq 6000, paired 2×151 bp (DRR174812), 10.09 GB, 29.4 M reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **0.402 GB** | **25.1×** | 122 | 233 | 451 | 773 | 1115 | 1085 |
| `fqxv --fast` | 1.168 GB | 8.6× | 45 | 87 | 154 | 265 | 422 | 503 |
| `gzip -dc` | 2.137 GB | 4.7× | 183 | — | — | — | — | — |
| `pigz -dc -p N` | 2.137 GB | 4.7× | 287 | 359 | 359 | 360 | 356 | 360 |
| `zstd -dc -T N` | 1.133 GB | 8.9× | 765 | 759 | 770 | 765 | 760 | 762 |

The default archive is **2.8× smaller than `zstd -19 --long`**, and faster than `--fast` at
every thread count. It passes `pigz` at 4 threads and `zstd` at 8, and is **9.1×** as fast on
16 threads as on 1 (122 to 1,115 MB/s), with no further gain at 32. `--fast` gains 11× from 1
to 32 threads and passes `pigz` between 8 and 16.

### MiSeq, paired 2×301 bp, full-range quality (SRR2627175), 2.34 GB, 4.4 M reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **383 MB** | **6.1×** | 40 | 81 | 146 | 222 | 355 | 341 |
| `fqxv --fast` | 568 MB | 4.1× | 30 | 52 | 101 | 183 | 191 | 191 |
| `gzip -dc` | 881 MB | 2.7× | 134 | — | — | — | — | — |
| `pigz -dc -p N` | 881 MB | 2.7× | 185 | 212 | 212 | 212 | 213 | 212 |
| `zstd -dc -T N` | 536 MB | 4.4× | 562 | 550 | 568 | 564 | 481 | 560 |

The default stops gaining at 16 threads, where it is 1.7 times as fast as `pigz`. `--fast`
ends just short of `pigz`. This file has fewer blocks than the NovaSeq one (13, and 5 with
`--fast`), and full-range qualities take more work per byte. The default archive is 1.4×
smaller than `zstd -19`.

### ONT MinION, ~14 kb reads (DRR205413), 0.60 GB, 21,140 reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **192 MB** | **3.1×** | 4.7 | 8.0 | 14 | 26 | 38 | 46 |
| `fqxv --fast` | 196 MB | 3.1× | 4.7 | 8.1 | 15 | 26 | 38 | 47 |
| `gzip -dc` | 311 MB | 1.9× | 115 | — | — | — | — | — |
| `pigz -dc -p N` | 311 MB | 1.9× | 176 | 201 | 198 | 201 | 201 | 201 |
| `zstd -dc -T N` | 254 MB | 2.4× | 344 | 344 | 342 | 343 | 342 | 353 |

Nanopore is where `fqxv` decompresses slowest: at 32 threads it is well under half the speed
of `gzip`. Its archive is 24% smaller than that of `zstd -19 --long`, and 32 threads are
**9.7×** as fast as 1 (127.6 s down to 13.1 s), with little gain past 16.

!!! note

    These Nanopore figures were measured before the default and `--level 9` changed how they
    [compress Nanopore sequence](design/longread.md#the-k-mer-graph-coder). The file above now
    takes 57 s at 16 threads by default and 272 s with `--level 9`. `--fast` is unchanged.

## Choosing for speed

- **Few threads, speed above all:** `zstd` decompresses fastest, on one thread. Its archive
  is larger than the `fqxv` default (2.8× larger on NovaSeq, 1.4× on MiSeq, 1.3× on ONT).
- **Many threads:** the default `fqxv` archive passes `gzip` and `pigz` on Illumina data.
  One `fqxv` thread is slower than one `gzip` thread.
- **A file cannot use more threads than it has blocks.** Large files have more blocks. See
  [`--block-reads`](cli/compress.md#row-group-sizing).

## Method

Run with `bench/scripts/decode_scaling.sh`; raw numbers are in
[`charts/decode_scaling.tsv`](charts/decode_scaling.tsv).

- Each point is a full decompression piped to `wc -c`, timed once by hyperfine after an
  untimed run. Every tool and thread count gave the same number of bytes.
- Paired runs are the R1 and R2 bytes together, with `+` lines reduced to a bare `+` for all
  tools, as `fqxv` does.
- Inputs: the default and `--fast` `.fqxv` archives, `.fastq.gz` from `pigz -6`, and
  `.fastq.zst` from `zstd -19 --long=27`.
- Commands at N threads: `fqxv decompress in.fqxv -Z --quiet --threads N`, `gzip -dc`,
  `pigz -dc -p N`, `zstd -dc --long=27 -T N` (zstd decompresses on one thread whatever `-T`
  says).
- Xeon Gold 6240R nodes with nothing else running, 32 CPUs, local disk, measured 2026-12-30
  with v0.10.0 (commit `ac46eb3`). gzip 1.12, pigz 2.8, zstd 1.5.7, hyperfine 1.20.0.
