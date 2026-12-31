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
| `fqxv` (default) | **0.390 GB** | **25.8×** | 111 | 216 | 404 | 709 | 1022 | 1090 |
| `fqxv --fast` | 1.168 GB | 8.6× | 46 | 87 | 153 | 266 | 424 | 516 |
| `gzip -dc` | 2.137 GB | 4.7× | 182 | — | — | — | — | — |
| `pigz -dc -p N` | 2.137 GB | 4.7× | 290 | 360 | 360 | 360 | 360 | 360 |
| `zstd -dc -T N` | 1.133 GB | 8.9× | 773 | 768 | 764 | 786 | 778 | 766 |

The default archive is **2.9× smaller than `zstd -19 --long`**, and faster than `--fast` at
every thread count. It passes `pigz` at 4 threads and `zstd` at 16, and is **9.2×** as fast on
16 threads as on 1 (111 to 1,022 MB/s), with little further gain at 32. `--fast` gains 11× from 1
to 32 threads and passes `pigz` between 8 and 16.

### MiSeq, paired 2×301 bp, full-range quality (SRR2627175), 2.34 GB, 4.4 M reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **382 MB** | **6.1×** | 38 | 77 | 138 | 215 | 349 | 346 |
| `fqxv --fast` | 568 MB | 4.1× | 30 | 51 | 101 | 183 | 190 | 192 |
| `gzip -dc` | 881 MB | 2.7× | 135 | — | — | — | — | — |
| `pigz -dc -p N` | 881 MB | 2.7× | 184 | 212 | 212 | 212 | 212 | 212 |
| `zstd -dc -T N` | 536 MB | 4.4× | 546 | 566 | 561 | 563 | 563 | 559 |

The default stops gaining at 16 threads, where it is 1.6 times as fast as `pigz`. `--fast`
ends just short of `pigz`. This file has fewer blocks than the NovaSeq one (13, and 5 with
`--fast`), and full-range qualities take more work per byte. The default archive is 1.4×
smaller than `zstd -19`.

### ONT MinION, ~14 kb reads (DRR205413), 0.60 GB, 21,140 reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **177 MB** | **3.4×** | 1.5 | 2.8 | 5.2 | 8.4 | 13 | 14 |
| `fqxv --fast` | 196 MB | 3.1× | 4.7 | 8.2 | 14 | 26 | 38 | 47 |
| `gzip -dc` | 311 MB | 1.9× | 116 | — | — | — | — | — |
| `pigz -dc -p N` | 311 MB | 1.9× | 176 | 201 | 201 | 201 | 201 | 202 |
| `zstd -dc -T N` | 254 MB | 2.4× | 343 | 344 | 352 | 344 | 345 | 346 |

Nanopore is where `fqxv` decompresses slowest. The default codes the sequence with the [k-mer
graph coder](design/longread.md#the-k-mer-graph-coder), whose decoder does all the work of the
encoder: at 32 threads it runs at an eighth of the speed of `gzip`. Its archive is 30% smaller
than that of `zstd -19 --long`, and 32 threads are **9.4×** as fast as 1 (397.7 s down to
42.2 s), with little gain past 16. `--fast` leaves the coder out and is about 3 times as fast.

## Choosing for speed

- **Few threads, speed above all:** `zstd` decompresses fastest, on one thread. Its archive
  is larger than the `fqxv` default (2.9× larger on NovaSeq, 1.4× on MiSeq and ONT).
- **Many threads:** the default `fqxv` archive passes `gzip` and `pigz` on Illumina data, but
  not on Nanopore. One `fqxv` thread is slower than one `gzip` thread.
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
- Xeon Gold 6240R nodes with nothing else running, 32 CPUs, local disk, measured 2026-12-31
  with v0.12.0 (commit `6e5302c`). gzip 1.12, pigz 2.8, zstd 1.5.7, hyperfine 1.20.0.
