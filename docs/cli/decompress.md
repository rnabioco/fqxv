# fqxv decompress

Restore FASTQ from a `.fqxv` archive to a file, to split mate files, or
streamed to stdout for a pipe. Name a destination with `-o`, `--split` or `-Z`, or name
none and the reads go to the current directory under the archive's name: `s.fqxv` gives
`s_1.fastq.gz` and `s_2.fastq.gz` for paired reads (the recorded slot labels), and
`s.fastq.gz` for single-end. An archive read from stdin needs a destination.

![fqxv decompress demo](../images/decompress.gif)

## Usage

```bash
fqxv decompress <INPUT> [-o <OUTPUT> | --split <PREFIX> | -Z]
```

## Arguments

| Argument | Description |
| --- | --- |
| `<INPUT>` | Input `.fqxv` file, or `-` to stream from stdin (see [Reading a remote archive](#reading-a-remote-archive)). |

## Options

| Option | Description |
| --- | --- |
| `-o, --output <PATH>` | Interleaved FASTQ output file, or a directory to write `<archive name>.fastq.gz` into. A `.gz` extension writes block-gzip (BGZF); any other extension writes plain FASTQ. `-o -` streams to stdout. |
| `-Z, --stdout` | Stream interleaved, always-raw FASTQ to stdout (for piping into an aligner). Required to write to stdout. |
| `--split <PREFIX>` | Restore separate per-spot files: `<PREFIX>_R1.fastq.gz … _R<G>.fastq.gz` (block-gzip by default), or the slot labels recorded in the archive. If `<PREFIX>` is a directory the files go into it, under the archive's name. |
| `--mate-style <auto\|r\|num>` | `--split` labels: `auto` → the recorded slot labels, else `_R1`,`_R2`,… (default); `r` → always `_R1`,`_R2`,…; `num` → always `_1`,`_2`,…. |
| `--no-gzip` | Write plain `.fastq` for `--split` and the default outputs instead of `.fastq.gz`. |
| `--fasta` | Write FASTA instead of FASTQ. Quality scores are not decoded, which is much faster. For k-mer counters, classifiers and aligners that ignore base qualities. See [below](#sequence-only-decode-fasta). |
| `--recover` | Best-effort decode of a corrupted archive: skip damaged blocks and write the rest. See [below](#recovering-a-corrupted-archive). |
| `--stored-order` | Let reads come out as they are stored. Only matters for long-read archives whose reads were grouped; see [below](#grouped-long-read-archives). |
| `--temp-dir <DIR>` | Directory for temporary files (default: `$TMPDIR`, or the system temporary directory), for the same archives. |
| `-f, --force` | Overwrite output FASTQ file(s) if they already exist. By default an existing `-o` file or `--split` mate file is left untouched and the command errors before decoding. Ignored when writing to stdout (`-Z` / `-o -`). |
| `--threads <N>` | Worker threads (0 = all cores). |
| `--password-file <PATH>` | Passphrase for an [encrypted](#encryption) archive (a single trailing newline stripped). Ignored, with no error, against a plain archive. |

`--output`, `--split`, and `--stdout` are mutually exclusive, as are `--split` and
`--recover`; `--fasta` cannot be combined with `--split` or `--recover`.
`--mate-style` / `--no-gzip` apply to `--split` and the default outputs, and are refused
with `-o` or `-Z`.

## Examples

```bash
# to a file (plain FASTQ)
fqxv decompress reads.fqxv -o reads.fastq

# to a block-gzip file (BGZF, indexable by tabix/samtools)
fqxv decompress reads.fqxv -o reads.fastq.gz

# stream interleaved to an aligner (no temp files); -Z is required for stdout
fqxv decompress sample.fqxv -Z | bwa mem -p ref.fa -
fqxv decompress sample.fqxv -Z | bowtie2 --interleaved - -x idx

# split a paired / single-cell archive back into its files (BGZF by default)
fqxv decompress sample.fqxv --split out
#   -> out_R1.fastq.gz, out_R2.fastq.gz   (paired)
#   -> out_R1/_R2/_I1/_I2.fastq.gz        (single-cell, recorded slot labels)
#   -> out_R1.fastq.gz ... out_R4.fastq.gz (no labels recorded: positional)

# plain, numbered mate files
fqxv decompress sample.fqxv --split out --no-gzip --mate-style num
#   -> out_1.fastq, out_2.fastq

# FASTA, straight into a k-mer counter
fqxv decompress reads.fqxv --fasta -Z | kmc -fa ...
```

## Reading a remote archive

`decompress -` decodes an archive from standard input as it arrives. To read one from S3 or a
URL, pipe it in with a transfer tool, which handles authentication and retries:

```bash
# S3 with the AWS CLI — uses your normal credentials (IAM instance/task role,
# SSO, env vars, or ~/.aws profile); no fqxv-specific config
aws s3 cp s3://my-bucket/reads.fqxv - | fqxv decompress - -Z | bwa mem -p ref.fa -

# a presigned S3 URL, or any HTTP(S) endpoint
curl -fsSL "https://my-bucket.s3.amazonaws.com/reads.fqxv?X-Amz-Signature=…" \
  | fqxv decompress - -Z | bowtie2 --interleaved - -x idx

# Google Cloud Storage
gsutil cat gs://my-bucket/reads.fqxv | fqxv decompress - -o reads.fastq
```

A truncated transfer ends in an error. `--recover` and `--split` need a file, so download
the archive first for those, or decode interleaved with `-Z` and split afterwards.

The Python package can also read a remote archive,
by streaming the whole file (`fqxv.open(response)` / `fqxv.remote.stream(url)`) or by fetching
just one column over HTTP range requests (`fqxv.remote.RemoteArchive`). See the
[Python bindings](../python/index.md).

## Output that differs from the original

Most archives give back what was compressed. If one does not, `decompress` adds a line to its
summary:

```text
decompressed reads.fqxv -> reads.fastq
  20,000 reads · 1 block in 0.1s  ·  4.85 MB (70.9 MB/s)
note: differs from the original: quality scores were rounded to 2 levels
```

It names rounded quality scores, read order or names that were discarded when compressing, and
reads that `--stored-order` left as they are stored. `-q` leaves it out.

## Grouped long-read archives

Long-read archives written without `--fast` may store overlapping reads together (`fqxv info`
shows `read order: preserved (overlapping reads grouped)`). Reads still come out in
their original order, but the first can only be written once the last block is
decoded. Up to 2 GiB of FASTQ waits in memory, and more goes to a temporary file
about as large as the output, in `--temp-dir`. That holds for stdin input too. If the
archive is encrypted, so is the temporary file.

Long-read archives also take up to a few gigabytes of memory per thread to decode. On
Linux fewer blocks are decoded at once when that much is not available; `--threads`
lowers the use further.

If order does not matter, `--stored-order` starts writing at once and uses no temporary
space:

```bash
fqxv decompress hifi.fqxv --stored-order -Z | minimap2 -ax map-hifi ref.fa -
```

## Notes

- For a grouped archive, the `-o`/`-Z` (interleaved) output emits `m0, m1, …` per
  spot, the interleaved layout that aligners expect with `-p` /
  `--interleaved`.
- `--split` reads the group size from the archive header and creates that many
  output files, in the original input order.
- Where the input file names had labels such as `_2` and `_4`, the archive records them and
  `--mate-style auto` (the default) uses them again. Pass `--mate-style r` or `num` to number
  the files in order instead. Archives without recorded labels are always numbered in order.
- BGZF output is valid gzip and can be indexed for random access (`bgzip`, `samtools`,
  `tabix`).

## Integrity

Every block is checked before and after decoding, so a damaged archive ends in an error and
not in wrong reads. When reading from a file, `decompress` also checks the number of reads
against the archive, so a truncated file is refused. Use
[`--recover`](#recovering-a-corrupted-archive) to salvage a damaged archive.

## Sequence-only decode (FASTA)

`--fasta` writes `>name` and the sequence on one line each, and does not decode the quality
scores. In tests this was about 12× faster on a Nanopore archive and 1.3 to 1.6× faster on
Illumina archives on one thread.

```bash
fqxv decompress reads.fqxv --fasta -o reads.fasta
fqxv decompress reads.fqxv --fasta -Z | kmc -fa @/dev/stdin out workdir
```

Records come in the same order as from a full decompression. The quality scores that are
skipped are also not checked, so use [`fqxv verify`](verify.md) to check a whole archive.

## Recovering a corrupted archive

If [`fqxv verify`](verify.md) reports an archive as corrupt, `--recover` salvages
everything that is still intact instead of failing outright:

```bash
fqxv decompress --recover damaged.fqxv -o recovered.fastq
```

Damaged blocks are skipped, so damage in one place costs one block and not the whole file.
Each skipped block is reported with the number of reads lost:

```text
warning: skipping corrupt block block=6 off=1222390 reads_lost=5000 error=corrupted fqxv data: block 6 (crc mismatch)
warning: skipping corrupt block block=9 off=1832544 reads_lost=5000 error=corrupted fqxv data: block 9 (crc mismatch)
warning: recovered 18 block(s), skipped 2 corrupt block(s) — 10000 read(s) lost
decompressed damaged.fqxv -> recovered.fastq
  90,000 reads · 18 blocks in 0.4s  ·  33.06 MB (81.9 MB/s)
```

Notes and limits:

- Output is interleaved FASTQ, as from a normal `decompress`. `--recover` cannot be
  combined with `--split`.
- The exit status is `0` when anything was recovered, so read the warnings. It is `1`, and no
  output file is written, when the archive is damaged and no reads could be recovered.
- **A truncated file** has lost the index at its end. The remaining blocks are still found
  and recovered, but the number of missing reads cannot be known.
- **A damaged header** is read from a second copy near the end of the archive. Archives
  written before 0.14 have none, and the `--renumber` layout that has no footer has none
  either.
- **Archives of short reads made by default** store a reference that their blocks share.
  `fqxv` can repair a short run of damage in it. If part of it is lost beyond repair, the
  blocks that need that part are skipped, which can be all that follow.
- **Encrypted archives** are recovered in the same way, with their passphrase. If nothing
  opens, the command fails and writes no file: the passphrase is wrong, or nothing is intact.
- An archive made with the deprecated `--order any --no-rescue`, or a reordered one from an older release,
  cannot be partly recovered. `decompress` without `--recover` is the only way to read it.

## Encryption

`--password-file <PATH>` gives the passphrase of an [encrypted](compress.md#encryption)
archive. Without it, `decompress` uses the `FQXV_PASSWORD` environment variable, and then, for
a file on a terminal, asks for it. With standard input (`-`) it cannot ask. A passphrase
given for an unencrypted archive is ignored.
