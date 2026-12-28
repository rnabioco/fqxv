# Quick Start

## Compress

```bash
fqxv compress reads.fastq -o reads.fqxv
```

Gzipped input is detected automatically, and `-o` is optional — it defaults to the
input's name with the FASTQ/gzip extension replaced by `.fqxv`:

```bash
fqxv compress reads.fastq.gz            # writes reads.fqxv
```

This writes the smallest lossless archive, which takes time and memory: about 43 GB
for a 30x human genome, against 9.5 GB with `--fast`, whose archive is 3.1 times the size.
Use `--fast` on smaller machines. Set
threads with `--threads` (default: all available cores):

```bash
fqxv compress reads.fastq.gz -o reads.fqxv --fast --threads 16
```

See [Choosing a mode](../cli/compress.md#choosing-a-mode).

!!! warning "Archives need this release or newer to read"

    fqxv 0.8 and older refuse most archives this release writes, with an "upgrade fqxv"
    error. `--fast` does not avoid that: most Illumina runs and all long reads need this
    release there too. Upgrade everywhere the archives will be read.
    [Which archives 0.8 can read](../cli/compress.md#reading-archives-with-fqxv-08) has the
    details. This release reads every archive that older ones wrote.

Not sure how well your data will compress? Add `--estimate` to predict the
archive size and ratio from a sample of the input, writing nothing. The estimate is
for `--fast`; the default comes out that size or smaller:

```bash
fqxv compress reads.fastq.gz --estimate
# reads.fastq.gz (436.93 MB)  →  estimated fqxv ~216.87 MB  (50% smaller, ~2.01x)
```

A per-stream breakdown (names / sequence / quality) follows that headline; see
[`compress --estimate`](../cli/compress.md#estimating-compression) for the full
report and its accuracy.

## Inspect

```bash
fqxv info reads.fqxv
```

```text
reads.fqxv
╭────────────────┬─────────────────────────────╮
│ property       │ value                       │
├────────────────┼─────────────────────────────┤
│ layout         │ single-end (group size 1)   │
│ reads          │ 1,000,000                   │
│ blocks         │ 4 (avg 250,000 reads)       │
│ platform       │ Illumina                    │
│ sequence order │ 11                          │
│ quality        │ lossless                    │
│ reordered      │ no                          │
│ plus line      │ normalized                  │
│ format         │ v1.0                        │
│ whole-file crc │ a1b2c3d4                    │
│ file size      │ 44.11 MB (46,254,058 bytes) │
│ encrypted      │ no                          │
╰────────────────┴─────────────────────────────╯
╭──────────┬────────────┬────────┬────────────╮
│ stream   │      bytes │  share │ bytes/read │
├──────────┼────────────┼────────┼────────────┤
│ names    │  6,189,536 │  13.4% │      6.190 │
│ sequence │ 17,980,884 │  38.9% │     17.981 │
│ quality  │ 22,083,418 │  47.7% │     22.083 │
│ total    │ 46,253,838 │ 100.0% │     46.254 │
╰──────────┴────────────┴────────┴────────────╯
46.25 bytes/read
```

`info` reads only the header and footer index, so it does not decode any payload;
add `--stats` for content statistics, or `--tsv`/`--json` for scripts. To check an
archive's integrity without writing output:

```bash
fqxv verify reads.fqxv
```

## Decompress

Pick a destination — a file (`-o`), split mate files (`--split`), or a stdout
stream (`-Z`). A bare `decompress` with none of these errors rather than flooding
the terminal.

```bash
fqxv decompress reads.fqxv -o reads.fastq        # plain FASTQ
fqxv decompress reads.fqxv -o reads.fastq.gz     # block-gzip (BGZF)
```

## Paired-end and single-cell

Give multiple inputs to interleave per-spot files into one archive:

```bash
fqxv compress sample_R1.fq.gz sample_R2.fq.gz -o sample.fqxv   # paired
fqxv compress R1.fq R2.fq I1.fq I2.fq -o sample.fqxv           # 10x single-cell
```

Restore the separate files, or stream interleaved straight to an aligner:

```bash
fqxv decompress sample.fqxv --split out                  # out_R1.fastq.gz, out_R2.fastq.gz, ...
fqxv decompress sample.fqxv -Z | bwa mem -p ref.fa -     # interleaved, raw, on stdout
```

`--split` writes block-gzip `.fastq.gz` with `_R1`/`_R2` labels by default; add
`--no-gzip` for plain FASTQ or `--mate-style num` for `_1`/`_2` labels.

## Lossy quality (optional)

Quality is lossless by default. Opt into binning for smaller archives when you
don't need exact quality. `--max-lossy` picks the coarsest table for your platform;
`--quality-bin` names one:

```bash
fqxv compress reads.fastq -o reads.fqxv --max-lossy
fqxv compress reads.fastq -o reads.fqxv --quality-bin bin8   # or bin4 / bin2
```

The `bin8`/`bin4`/`bin2` tables are Illumina-calibrated. Long reads have their
own, and the tables are not interchangeable — pick the one matching your
platform:

```bash
fqxv compress ont_reads.fastq -o ont_reads.fqxv --quality-bin ont    # Nanopore
fqxv compress hifi_reads.fastq -o hifi_reads.fqxv --quality-bin hifi # PacBio HiFi
```

See [Lossy quality binning](../cli/compress.md#lossy-quality-binning) for what
each table costs.
