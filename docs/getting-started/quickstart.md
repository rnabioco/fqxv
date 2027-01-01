# Quick Start

## Compress

```bash
fqxv compress reads.fastq.gz                 # writes reads.fqxv
fqxv compress reads.fastq -o archive.fqxv    # or name the output
```

The input may be plain or gzipped. When `fqxv` is done, it says [what it
wrote](../cli/compress.md#the-summary):

```text
compressed reads.fastq.gz -> reads.fqxv
  6.13 MB -> 681.16 KB  (9.00x, 88.9% saved)
  single-end · 100,000 reads · Illumina · lossless
  1.1s · 5.6 MB/s
```

The default makes the smallest lossless archive, which takes memory: about 35 GB for a 30x
human genome. `--fast` needs about 10 GB for the same input and makes an archive 3.2 times
the size:

```bash
fqxv compress reads.fastq.gz --fast --threads 16
```

`fqxv` uses all available cores unless you set `--threads`. See [Choosing a
mode](../cli/compress.md#choosing-a-mode).

To predict the size before compressing, add `--estimate`. It reads a sample of the input and
writes nothing. The prediction is for `--fast`, and the default archive comes out that size
or smaller ([details](../cli/compress.md#estimating-compression)):

```bash
fqxv compress reads.fastq.gz --estimate
# reads.fastq.gz (6.13 MB)  →  estimated fqxv ~2.89 MB  (53% smaller, ~2.12x)
```

!!! warning "Older releases cannot read most new archives"

    Upgrade everywhere your archives will be read. See [which archives older releases can
    read](../cli/compress.md#reading-archives-with-fqxv-08).

## Paired-end and single-cell

Give all the files of a run to make one archive:

```bash
fqxv compress sample_R1.fq.gz sample_R2.fq.gz -o sample.fqxv   # paired
fqxv compress R1.fq R2.fq I1.fq I2.fq -o sample.fqxv           # 10x single-cell
```

## Check

```bash
fqxv compress reads.fastq.gz --verify      # decode the new archive before reporting success
fqxv compress reads.fastq.gz --rm-source   # compare with the source, then delete the source
fqxv verify reads.fqxv                     # check a stored archive for damage
fqxv info reads.fqxv                       # reads, platform and sizes
```

## Decompress

Choose a file, separate mate files, or standard output:

```bash
fqxv decompress reads.fqxv -o reads.fastq               # plain FASTQ
fqxv decompress reads.fqxv -o reads.fastq.gz            # block-gzip (BGZF)
fqxv decompress sample.fqxv --split out                 # out_R1.fastq.gz, out_R2.fastq.gz
fqxv decompress sample.fqxv -Z | bwa mem -p ref.fa -    # interleaved, to an aligner
```

`--split` writes gzipped files with `_R1`/`_R2` labels. Add `--no-gzip` for plain FASTQ, or
`--mate-style num` for `_1`/`_2`.

## Lossy quality (optional)

Quality scores are kept exactly unless you ask otherwise. Rounding them makes the archive
smaller. `--lossy-quality` picks the coarsest table for your platform, and `--lossy-quality=TABLE` names
one (the `=` is required):

```bash
fqxv compress reads.fastq.gz --lossy-quality
fqxv compress reads.fastq.gz --lossy-quality=bin8   # Illumina: bin8, bin4 or bin2
fqxv compress ont.fastq.gz --lossy-quality=ont      # Nanopore
fqxv compress hifi.fastq.gz --lossy-quality=hifi    # PacBio HiFi
```

Use the table for your platform. See [Lossy quality
binning](../cli/compress.md#lossy-quality-binning).
