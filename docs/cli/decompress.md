# fqxv decompress

Restore FASTQ from a `.fqxv` archive — to a file, to split mate files, or
streamed to stdout for a pipe — or the source files as they were. You must choose exactly one destination
(`-o`, `--split`, `--original`, or `-Z`); a bare `decompress` with none errors rather than
flooding the terminal.

![fqxv decompress demo](../images/decompress.gif)

## Usage

```bash
fqxv decompress <INPUT> (-o <OUTPUT> | --split <PREFIX> | --original <DIR> | -Z)
```

## Arguments

| Argument | Description |
| --- | --- |
| `<INPUT>` | Input `.fqxv` file, or `-` to stream from stdin (see [Reading a remote archive](#reading-a-remote-archive)). |

## Options

| Option | Description |
| --- | --- |
| `-o, --output <PATH>` | Interleaved FASTQ output file. A `.gz` extension writes block-gzip (BGZF); any other extension writes plain FASTQ. `-o -` streams to stdout. |
| `-Z, --stdout` | Stream interleaved, always-raw FASTQ to stdout (for piping into an aligner). Required to write to stdout. |
| `--split <PREFIX>` | Restore separate per-spot files: `<PREFIX>_R1.fastq.gz … _R<G>.fastq.gz` (block-gzip by default), or the archive's recorded slot labels if it has them. |
| `--original <DIR>` | Restore the source files into `<DIR>` under their own names, each `.gz` byte for byte. See [below](#restoring-the-source-files). |
| `--mate-style <auto\|r\|num>` | `--split` labels: `auto` → the archive's recorded slot labels, else `_R1`,`_R2`,… (default); `r` → always `_R1`,`_R2`,…; `num` → always `_1`,`_2`,…. |
| `--no-gzip` | Write plain `.fastq` for `--split` instead of the default `.fastq.gz`. |
| `--fasta` | Write FASTA instead of FASTQ. The quality stream is **skipped, not decoded** — ~12× faster on long-read archives, ~1.3–1.6× single-threaded on short-read Illumina — for k-mer counters, classifiers, and aligners that ignore base qualities. See [below](#sequence-only-decode-fasta). |
| `--recover` | Best-effort decode of a corrupted archive: skip blocks that fail their CRC and emit the rest. See [below](#recovering-a-corrupted-archive). |
| `--any-order` | Let reads come out as they are stored. Only matters for long-read archives whose reads were grouped; see [below](#grouped-long-read-archives). |
| `--temp-dir <DIR>` | Directory for temporary files (default: `$TMPDIR`, or the system's), for the same archives. |
| `-f, --force` | Overwrite output FASTQ file(s) if they already exist. By default an existing `-o` file or `--split` mate file is left untouched and the command errors before decoding. Ignored when writing to stdout (`-Z` / `-o -`). |
| `--threads <N>` | Worker threads (0 = all cores). |
| `--password-file <PATH>` | Passphrase for an [encrypted](#encryption) archive (a single trailing newline stripped). Ignored, with no error, against a plain archive. |

`--output`, `--split`, `--original`, and `--stdout` are mutually exclusive, as are `--split` and
`--recover`; `--fasta` cannot be combined with `--split` or `--recover`.
`--mate-style` / `--no-gzip` apply only with `--split`.

## Examples

```bash
# to a file (plain FASTQ)
fqxv decompress reads.fqxv -o reads.fastq

# to a block-gzip file (BGZF, indexable by tabix/samtools)
fqxv decompress reads.fqxv -o reads.fastq.gz

# stream interleaved to an aligner (no temp files) — -Z is required for stdout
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

# sequence-only FASTA, straight into a k-mer counter — the quality stream is
# never decoded (~12x faster on long-read archives)
fqxv decompress reads.fqxv --fasta -Z | kmc -fa ...
```

## Restoring the source files

`--original` gives back the files that were compressed, rather than new ones with the same reads:

```bash
fqxv decompress sample.fqxv --original restored/
#   -> restored/sample_R1.fastq.gz, restored/sample_R2.fastq.gz, as they were
```

It needs what [`compress` recorded](compress.md#getting-the-gz-back) about the source files, so it does not work for archives
from fqxv 0.8 or older. [`fqxv info`](info.md#source-files-and-metadata) shows, as `source gzip`, whether a `.gz` can be rebuilt and
whether that was proven. The MD5 of every file is compared with that of the source, and unless all of
them match, none is written. The reads can still be had with `-o` or `--split`.

The directory must exist. A file that was recorded without a name gets that of the archive. A `.gz` of many blocks is
compressed on all threads; one that is a single long stream takes one core as long as `gzip` took to
write it, which at level 9 can be long. Not available from stdin.

## Reading a remote archive

`decompress` reads `-` from stdin and decodes it as it arrives (it only reads
forward and stops at the archive's terminator frame), so an archive in S3 or behind
a URL is read by piping a transfer tool into it. The tool owns the download — auth,
retries, resume, multipart — and fqxv just decodes the stream; no fqxv network
dependency, no temp file:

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

A truncated transfer is caught (the decode hits EOF before the terminator frame and
errors) rather than yielding a silent short prefix. `--recover` and `--split` need a
seekable file — a stream can't be rewound — so download to a file first for those,
or decode interleaved (`-Z`) and split downstream.

For programmatic access, the Python bindings read a remote archive without the CLI —
whole-file streaming (`fqxv.open(response)` / `fqxv.remote.stream(url)`) or fetching
just one column over HTTP range requests (`fqxv.remote.RemoteArchive`). See the
[Python bindings](../python/index.md).

## Grouped long-read archives

Long-read archives written without `--fast` may store overlapping reads together instead of in file order (`fqxv info`
shows `read order: preserved (overlapping reads grouped)`). Reads still come out in
their original order, but the first can only be written once the last block is
decoded. Up to 2 GiB of FASTQ waits in memory, and more goes to a temporary file
about as large as the output, in `--temp-dir`. That holds for stdin input too. If the
archive is encrypted, so is the temporary file.

Long-read archives also take up to a few gigabytes of memory per thread to decode. On
Linux fewer blocks are decoded at once when that much is not available; `--threads`
lowers the use further.

If order does not matter, `--any-order` starts writing at once and uses no temporary
space:

```bash
fqxv decompress hifi.fqxv --any-order -Z | minimap2 -ax map-hifi ref.fa -
```

## Notes

- For a grouped archive, the `-o`/`-Z` (interleaved) output emits `m0, m1, …` per
  spot — exactly the interleaved layout aligners expect with `-p` /
  `--interleaved`.
- `--split` reads the archive's group size from its header and creates that many
  output files, in the original input order.
- Newer archives also record each member's **original slot label**
  when it could be derived from the input file names, and `--mate-style auto` (the
  default) restores those names. This matters for runs whose read slots are empty
  over part of the run: their per-slot files are numbered by original slot and can
  have gaps (`_2` and `_4`, no `_1`/`_3`), so positional naming would silently
  renumber them to `_1`/`_2`. Pass `--mate-style r` or `num` to force positional
  names, and note that older archives (and inputs without a recognizable slot
  token) have no labels to restore and always number positionally.
- BGZF outputs use a multithreaded block-gzip encoder on the `--threads` pool, so
  the resulting `.gz` files are valid gzip and additionally support random access
  via a `.gzi` index (`bgzip`/`samtools`/`tabix`).

## Integrity

Every decode verifies, per block, the stored CRC-32C (before decode) and an
xxh3-64 digest of the decoded content (after decode), so on-disk corruption or a
codec that decodes valid bytes into wrong output is caught rather than emitted. In
addition, a file `decompress` reads the footer's authoritative read count up front
and confirms the decode produced exactly that many reads — a truncated archive
(which also loses its footer) is rejected instead of yielding a short, silent
prefix. Use [`--recover`](#recovering-a-corrupted-archive) to intentionally salvage
a damaged archive.

## Sequence-only decode (FASTA)

Many analysis tools — k-mer counters, taxonomic classifiers, aligners run without
base-quality awareness — never look at quality scores. `--fasta` emits single-line
`>name` + sequence records and **seeks past the quality stream without decoding
it**, which makes the archive directly usable as sequence input at the quality
stream's full decode cost saved. The win tracks where decode compute sits: on
long-read archives the sequence-conditioned quality model dominates, and `--fasta`
measured **~12× faster** (ONT E. coli, 1 and 16 threads); on short-read Illumina
the sequence context model shares the cost, for ~1.3–1.6× single-threaded
(NovaSeq/MiSeq) — at high thread counts short-read decode is bounded by the serial
output path, so the saving shows up as ~35% less CPU rather than less wall time.

```bash
fqxv decompress reads.fqxv --fasta -o reads.fasta
fqxv decompress reads.fqxv --fasta -Z | kmc -fa @/dev/stdin out workdir
```

Records come back in the same order (and for grouped archives, the same
interleaving) a full decompress would emit. Integrity: every stream that **is**
decoded keeps its per-block content-digest check; the skipped quality stream's
digest cannot be checked (its content is never reconstructed), so `fqxv verify`
remains the tool for whole-archive integrity. Programmatic equivalents:
`decompress_fasta` and the stream-selective `decompress_records_select` /
`RecordReader::with_selection` (names / sequence / quality, each independently
selectable) in the Rust API.

## Recovering a corrupted archive

If [`fqxv verify`](verify.md) reports an archive as corrupt, `--recover` salvages
everything that is still intact instead of failing outright:

```bash
fqxv decompress --recover damaged.fqxv -o recovered.fastq
```

Because blocks are independent and the footer's row-group index records each
block's absolute offset, a block that fails its CRC (or won't decode) is skipped
by seeking straight to the next one — one bad byte costs a single row group, not
the whole file. Each skipped block is logged with the reads lost, and a summary
is printed at the end:

```text
warning: recovered 812 block(s), skipped 3 corrupt block(s) — 30000 read(s) lost
```

Notes and limits:

- Output is interleaved FASTQ, exactly like a normal `decompress`; `--recover`
  cannot be combined with `--split`.
- Recovery applies to the **plain** layout only. A globally-clustered
  [reordered](../design/container.md#reordered-archives) archive is all-or-nothing
  (its streams are mutually dependent) and returns an error directing you to a
  plain `decompress`.
- **A lost footer is handled.** When the footer index is unreadable — the common
  truncated-download case, which also takes the trailing blocks with it — recovery
  falls back to scanning for each block's sync marker, so it resynchronizes past a
  corrupt length prefix or a bad block and still recovers every intact block. (In
  that mode the per-block read counts are gone, so the "reads lost" tally is
  unavailable, but the recovered reads are all emitted.) **Not for an [encrypted](#encryption)
  archive**, though: an encrypted block's decryption key is derived from its
  position in the archive, and marker-scanning cannot reliably recover that position
  once the footer (which records it directly) is gone — recovery on an encrypted
  archive requires an intact footer and the right passphrase, and errors otherwise rather than risk
  decrypting blocks under the wrong position. Recompress from source if both are
  lost.

- An archive that codes short reads against a **shared reference** (the default for
  short reads) stores it in frames between the blocks. A frame with one short run of
  damage is repaired. If one is lost, the blocks that need it are skipped,
  which can be all that follow. Both are reported:

    ```text
    warning: repaired 1 damaged reference frame(s) — nothing is lost by that, but recompress the output to have an intact archive
    warning: 1 reference frame(s) could not be repaired — blocks that need them are skipped
    ```

    Without a footer, "reads lost" counts the reads of the skipped blocks that are
    themselves intact. An encrypted archive needs its footer here too.

## Encryption

`--password-file <PATH>` supplies the passphrase for an [encrypted](compress.md#encryption)
archive; without it, `decompress` falls back to the `FQXV_PASSWORD` environment
variable, then — for a seekable file input on a real terminal — an interactive
hidden prompt. stdin input (`-`) can't pause mid-stream to prompt, so it relies on
`--password-file`/`FQXV_PASSWORD` or errors clearly. A passphrase against a
*plain* archive is simply unused, no error. See
[`compress --encrypt`](compress.md#encryption) for the full passphrase-precedence
rules and the format's design.
