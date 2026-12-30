# Decode scaling

How fast does the archive turn back into FASTQ when you throw cores at it?

The BINSEQ paper ([Teyssier & Dobin 2026, *PLOS Comput Biol*,
doi:10.1371/journal.pcbi.1014181](https://doi.org/10.1371/journal.pcbi.1014181))
makes the case that a sequencing format is an *analysis substrate*, not just an
archive: consumers reading gzip-compressed FASTQ saturate at 2–4 threads —
DEFLATE inflation is inherently serial, so allocating more cores buys nothing —
while block-based binary formats keep scaling near-linearly. `fqxv` has the
structural properties BINSEQ builds on (independent, parallel-decodable blocks;
a footer index for random access; paired mates in one file) *plus*
FASTQ-specialized compression, but the [benchmarks](benchmarks.md) page only
reports ratio and single-configuration throughput. This page measures the
scaling story directly: full-decompression throughput versus thread count, for
`fqxv` against `gzip`, `pigz`, and `zstd` decoding the same FASTQ.

## Results

Throughput is MB/s of decompressed FASTQ (decimal MB, one timed run per point). Every
cell decoded to the byte-identical output — the piped byte count is checked for
every tool at every thread count. "ratio" is compressed-size ÷ plain FASTQ,
measured on these exact inputs (it differs slightly from `bench/RESULTS.md`,
which divides by the *raw* SRA dump before `+`-line normalization).

### NovaSeq 6000, paired 2×151 bp (DRR174812) — 10.09 GB, 29.4 M reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **0.402 GB** | **25.1×** | 121 | 233 | 448 | 760 | 1102 | 1107 |
| `fqxv --fast` | 1.168 GB | 8.6× | 45 | 88 | 154 | 267 | 419 | 508 |
| `gzip -dc` | 2.137 GB | 4.7× | 185 | — | — | — | — | — |
| `pigz -dc -p N` | 2.137 GB | 4.7× | 284 | 361 | 361 | 361 | 361 | 362 |
| `zstd -dc -T N` | 1.133 GB | 8.9× | 773 | 766 | 760 | 764 | 770 | 769 |

The default archive is **2.8× smaller than `zstd -19 --long`** and the faster of the two
`fqxv` points at every thread count. Coding against a shared reference leaves the
decoder less work per read, and its qualities now decode from a table fitted to the file
(#385): one thread is 1.7 times as fast as before that change. It passes
`pigz` at 4 threads and `zstd` at 16, and scales **9.1×** from 1→32 threads
(121 → 1,107 MB/s), with all of that reached by 16. `--fast` scales
11× and passes `pigz` between 8 and 16 threads.
`pigz` gains once from its separate read/write/CRC threads (1.3× over one
thread) and is then flat — its own documentation is clear that DEFLATE
decompression cannot be parallelized. `zstd` ignores `-T` on decode entirely
(single-threaded by design), it is just a very fast serial decoder.

### MiSeq, paired 2×301 bp, full-range quality (SRR2627175) — 2.34 GB, 4.4 M reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **383 MB** | **6.1×** | 40 | 81 | 147 | 223 | 349 | 354 |
| `fqxv --fast` | 568 MB | 4.1× | 30 | 52 | 101 | 184 | 190 | 192 |
| `gzip -dc` | 881 MB | 2.7× | 133 | — | — | — | — | — |
| `pigz -dc -p N` | 881 MB | 2.7× | 183 | 212 | 212 | 212 | 212 | 212 |
| `zstd -dc -T N` | 536 MB | 4.4× | 566 | 565 | 572 | 564 | 564 | 564 |

The default stops gaining at 16 threads, where it is 1.7 times as fast as `pigz`. It has
**13 blocks** (see below); before short-read blocks were made to grow with the file it had 5,
and stopped at 8 threads and 188 MB/s. `--fast` still has **5 blocks** and ends just short of
`pigz`. The default archive is 1.4× smaller than `zstd -19`.
Full-range quality also makes each decoded byte more expensive than NovaSeq's
4-symbol binned quality.

### ONT MinION, ~14 kb reads (DRR205413) — 0.60 GB, 21,140 reads

| tool | size | ratio | 1 thr | 2 | 4 | 8 | 16 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fqxv` (default) | **192 MB** | **3.1×** | 4.7 | 8.0 | 14 | 26 | 38 | 39 |
| `fqxv --fast` | 196 MB | 3.1× | 4.7 | 8.2 | 15 | 27 | 38 | 40 |
| `gzip -dc` | 311 MB | 1.9× | 116 | — | — | — | — | — |
| `pigz -dc -p N` | 311 MB | 1.9× | 176 | 202 | 202 | 202 | 202 | 202 |
| `zstd -dc -T N` | 254 MB | 2.4× | 343 | 350 | 343 | 344 | 342 | 343 |

Nanopore is where `fqxv` decodes slowest: at 32 threads it is well under half the speed of
serial `gzip`. It wins the ratio comparison outright (24% smaller than
`zstd -19 --long`) and it scales, **8.2×** from 1→32 threads (128.4 s → 15.6 s full
decode). Two choices make that possible. A 64 MiB Nanopore block budget
(#275) cuts this file into **5 blocks** instead of 2, and each block's quality stream,
most of the decode work, is split into a warmup prefix plus 7 chunks that decode in
parallel once the bases exist (#279). The curve
bends at 16 threads not for lack of tasks but
because concurrent chunk decoders random-walk context models of about 500 MiB each —
memory parallelism, not cores, is the ceiling. At 32 threads this build is about 13% slower
than the previous revision's (`31aa27f`: 13.6 s against 15.4 s, means of five runs on one
node), and 2 to 3% faster at 16.

Quality is slower to decode than in v0.7 and v0.8: `--fast` reached 67 MB/s on this file
at 32 threads then, and 40 MB/s now. The larger quality model responsible
([contexts](design/longread.md#quality-contexts)) made its archive 3.7% smaller. The default,
in v0.8 called `--max`, went the other way, from 11 to 39 MB/s, because it took over the
parallel layout. `--level 9` still writes the smallest Nanopore archive, with 2 blocks and
serial quality; its curve was not measured here, but in the
[benchmark matrix](benchmarks.md) it took 110 s at 16 threads where the default took 19 s.

## Why the curves look like this

**The unit of `fqxv` decode parallelism is the block.** Blocks are independent
by construction (the same property that makes compression deterministic and
random access possible), so decode fans out block-per-task — but it cannot fan
out further than the archive has blocks:

| dataset | blocks (default) | saturates at | blocks (`--fast`) | saturates at |
| --- | ---: | --- | ---: | --- |
| DRR174812 | 26 | ~16 threads | 29 | ~32 threads |
| SRR2627175 | 13 | ~16 threads | 5 | ~8 threads |
| DRR205413 | 5 | ~16 threads (chunked) | 5 | ~16 threads (chunked) |

By default, blocks of short reads start at 67 Mbase and
[grow with the file](cli/compress.md), so a small file has more of them than with `--fast` and
a large one fewer.

For long reads, blocks alone could not be un-serialized from the inside: quality is coded
*conditioned on the decoded bases*, so a block's sequence
must finish decoding before its quality can start. Coding quality as a serial
warmup plus K−1 chunks (issue #278/#279; design and measured costs in
`docs/design/parallel-decode.md`) lets within-block quality fan-out compose with the
block-level parallelism, which is what the ONT table measures. The sequence stream itself
still decodes serially per block. Short-read archives never chunk.

**`gzip`'s flat line is a property of the format, not a slow implementation.**
A `.gz` member is one DEFLATE stream whose back-references chain each byte to
the bytes before it; nothing can be inflated before what precedes it. `pigz`
parallelizes *compression*, but on decode it can only offload read/write/CRC —
the ~1.3× step from 1→2 threads above, then flat forever. This is exactly the
2–4-thread FASTQ saturation BINSEQ measures, reproduced here at the
decompression layer itself.

**`zstd` decode is serial too — just fast.** `-T` affects compression only;
decode of a standard single-frame `.zst` is one thread, and its ~0.35–0.8 GB/s
makes it the raw-decode-speed champion in this field. If pure decode
throughput on a few threads is the only thing that matters, `zstd` is the
honest recommendation — what it gives up is the ratio (the `fqxv` default is 2.8×
smaller on NovaSeq, 1.4× on MiSeq, 1.3× on ONT), record-level random access,
and the container's verify/determinism guarantees.

**`fqxv` buys its ratio with per-byte decode work.** Sequence and quality come
back through adaptive context-model range coders — inherently serial per block,
several times more work per byte than DEFLATE. One `fqxv` thread is therefore
slower than one `gzip` thread, and parallel blocks are how the archive earns it
back: with enough blocks (DRR174812) the default passes serial `gzip` at 2 threads and
`--fast` at 8. At high thread counts the range-coder
working set makes decode increasingly memory-bandwidth-bound, so the `--fast` curve
bends (419 → 508 MB/s from 16 → 32 threads, not 2×) — more cores past that
point buy little.

## Method

Produced by `bench/scripts/decode_scaling.sh` (submit it with
`FQXV_SUITES=decode bench/scripts/submit_parallel.sh`, one node per dataset and tool); raw numbers with full run metadata in
[`docs/charts/decode_scaling.tsv`](charts/decode_scaling.tsv).

- **Datasets** (staged with `sracha`, plain FASTQ): see tables above; paired
  runs are the concatenated R1+R2 bytes. The `+` separator lines are
  normalized (`+SRR… length=…` → `+`) *before* compressing the byte-stream
  tools' inputs, because `fqxv` performs that normalization by design (its one
  documented deviation from byte-losslessness, shared with SPRING/fqz_comp) —
  without it no byte-count comparison could succeed.
- **Compressed inputs**, synthesized once from the same bytes: `.fqxv` (`--fast`) and
  `.max.fqxv` (the default) from the build below (paired runs as one spot-interleaved archive),
  `.fastq.gz` from `pigz -6` (the harness's gzip baseline of record; standard
  DEFLATE, decodable by `gzip`), `.fastq.zst` from `zstd -19 --long=27` (the
  `zstd19` point in `bench/scripts/toolsets.sh`).
- **Measurement**: each cell is a full decompression with output piped to
  `wc -c` — a real pipe, never `/dev/null` (tools can fast-path a null sink)
  and never the filesystem. hyperfine, one timed run after an untimed one.
  The byte count is asserted identical across every tool and thread count
  (for paired archives `fqxv -Z` emits the same records interleaved, so the
  byte *count* matches the R1+R2 concatenation).
- **Commands** at thread count N: `fqxv decompress in.fqxv -Z --quiet
  --threads N`, `gzip -dc` (no thread knob), `pigz -dc -p N`,
  `zstd -dc --long=27 -T N`.
- **Hardware/versions**: Bodhi `rna`-partition nodes (Intel Xeon Gold 6240R), each step
  bound to 32 CPUs of a node with nothing else running, files on the node's own disk,
  measured 2026-12-29. All three tables use build `v0.9.0-46-g166f3af` (after v0.9.0,
  unreleased). gzip 1.12, pigz 2.8, zstd 1.5.7, hyperfine 1.20.0. The gzip, pigz and
  zstd rows came out within 4% of the previous revision's.
