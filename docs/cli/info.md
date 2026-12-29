# fqxv info

Print container metadata and per-stream compressed sizes for a `.fqxv` archive.

![fqxv info demo](../images/info.gif)

## Usage

```bash
fqxv info <INPUTS>... [--stats] [--tsv | --json]
```

By default `info` prints a human-readable report of two tables (metadata and
per-stream sizes) from the header and footer index alone — it does not decode any
payload. Pass `--tsv` or `--json` for machine-readable output; the two are
mutually exclusive.

Give several files, or a directory (scanned recursively for `*.fqxv`), to report
a batch — see [Reporting a batch](#reporting-a-batch).

## Arguments

| Argument | Description |
| --- | --- |
| `<INPUTS>...` | Input `.fqxv` file(s), or a directory scanned for `*.fqxv`. |

## Options

| Option | Description |
| --- | --- |
| `-s, --stats` | Also report content statistics — read-length spread, base composition, GC%, and the quality distribution. This decodes the whole archive, so it costs a full decompress. An [encrypted](#encryption) archive needs its passphrase for this. |
| `--tsv` | Emit a single machine-readable TSV line instead of the human report (a batch prepends a `file` column and prints one row per archive). |
| `--json` | Emit a JSON object instead of the human report (a batch emits an array of them). |
| `--password-file <PATH>` | Passphrase for an [encrypted](#encryption) archive, to show its [source files and metadata](#source-files-and-metadata). `FQXV_PASSWORD` works too. `info` never prompts. |
| `--threads <N>` | Worker threads (0 = all cores); only relevant with `--stats`. |

## Example

```bash
fqxv info sample.fqxv
```

```text
sample.fqxv
╭──────────────────┬──────────────────────────────────╮
│ property         │ value                            │
├──────────────────┼──────────────────────────────────┤
│ layout           │ paired (group size 2)            │
│ reads            │ 20,000                           │
│ spots            │ 10,000                           │
│ platform         │ Illumina                         │
│ quality          │ lossless                         │
│ reordered        │ no                               │
│ file size        │ 218.50 KB (218,502 bytes)        │
│ encrypted        │ no                               │
│ blocks           │ 1 (avg 20,000 reads)             │
│ sequence order   │ 11                               │
│ shared reference │ 104.51 KB, part of the sequence  │
│ plus line        │ normalized                       │
│ format           │ v1.0                             │
│ whole-file crc   │ b2c44da7                         │
│ source file 1    │ sample_R1.fastq.gz               │
│ source md5 1     │ 08a642278ed84a70e2d51e7d165a1bc3 │
│ fastq xxh128 1   │ 54e96777b02a1a3437ece376138ff4d4 │
│ source file 2    │ sample_R2.fastq.gz               │
│ source md5 2     │ 94d02194eff1ef6f153287debc617ed9 │
│ fastq xxh128 2   │ 5a0f272719df234bfbd36a740ddd2056 │
╰──────────────────┴──────────────────────────────────╯
╭──────────┬─────────┬────────┬────────────╮
│ stream   │   bytes │  share │ bytes/read │
├──────────┼─────────┼────────┼────────────┤
│ names    │  19,426 │   9.1% │      0.971 │
│ sequence │ 148,702 │  69.4% │      7.435 │
│ quality  │  46,155 │  21.5% │      2.308 │
│ total    │ 214,283 │ 100.0% │     10.714 │
╰──────────┴─────────┴────────┴────────────╯
10.71 bytes/read
```

## Machine-readable output

`--tsv` emits a fixed header line plus one data line. The column names are stable, so it is safe to parse in scripts and the
benchmark harness. Note that `format_version` here is the numeric packing
`(major << 8) | minor` — `256` for format 1.0 — not the `v1.0` string the human
report prints:

```bash
fqxv info sample.fqxv --tsv
```

```text
file_size	reads	blocks	group_size	seq_order	quality_binning	reordered	names_bytes	seq_bytes	qual_bytes	platform	format_version	whole_file_crc	encrypted	encrypted_bytes
218502	20000	1	2	11	0	0	19426	148702	46155	illumina	256	b2c44da7	0	
```

`encrypted` and `encrypted_bytes` are always the last two columns; the second is empty
unless the archive is encrypted. With `--stats`, five more columns
(`bases min_len max_len gc_fraction mean_quality`) come before them, so look columns up
by name rather than by position.

`--json` emits a single object with the same facts plus derived fields
(percentage shares, `bytes_per_read`, and human labels). The shares and rates are
rounded here; the real output has full precision, and ends with the
[`sources`](#source-files-and-metadata) left out here. `spots` and
`bytes_per_read` are omitted for single-end or empty archives:

```bash
fqxv info sample.fqxv --json
```

```json
{
  "file": "sample.fqxv",
  "file_size": 218502,
  "file_size_human": "218.50 KB",
  "platform": "illumina",
  "complete": true,
  "reads": 20000,
  "spots": 10000,
  "blocks": 1,
  "layout": "paired",
  "group_size": 2,
  "sequence_order": 11,
  "quality": "lossless",
  "quality_binning": 0,
  "reordered": false,
  "read_order_preserved": true,
  "grouped": false,
  "plus_normalized": true,
  "streams": {
    "names": { "bytes": 19426, "pct": 9.1, "per_read": 0.971 },
    "sequence": { "bytes": 148702, "pct": 69.4, "per_read": 7.435 },
    "quality": { "bytes": 46155, "pct": 21.5, "per_read": 2.308 },
    "total": { "bytes": 214283, "pct": 100.0, "per_read": 10.714 }
  },
  "bytes_per_read": 10.71,
  "format_version": 256,
  "whole_file_crc": "b2c44da7",
  "encrypted": false
}
```

With `--stats`, the object gains a nested `stats` block (read/base counts, length
spread, GC fraction, base composition, mean quality, and a quality histogram).

Every report also carries `"encrypted": false`; on an encrypted archive
`"encrypted"` is `true`, `"streams"` and `"bytes_per_read"` are omitted (a
per-stream split can't be known without decrypting every block), and
`"encrypted_bytes"` gives the total on-disk ciphertext instead. See
[Encryption](#encryption).

## Encryption

`info` does not need a passphrase: `encrypted`/`encrypted_bytes` come from the
header and footer alone, the same as every other field here except the source files and
metadata, which are encrypted. Give `--password-file` or `FQXV_PASSWORD` to see those. See
[`compress --encrypt`](compress.md#encryption) for how to create one and
[`verify`](verify.md#encryption) for the deeper, password-gated integrity
check.

## Source files and metadata

The report shows what [`compress`](compress.md#source-files-and-metadata) recorded: each input's
name, the MD5 of the file if it was gzipped, and the XXH3-128 hash of its FASTQ. A JSON document stored with
`compress --metadata` is printed below the tables.

`--json` has them as `sources` and `metadata`. A field that was not recorded is left out, and so are both keys for an
archive without any, such as one from fqxv 0.8 or older:

```json
{
  "sources": [
    {
      "name": "reads.fastq.gz",
      "bytes": 1893,
      "md5": "0f6b…",
      "fastq_bytes": 10240,
      "fastq_xxh128": "5d41…",
      "fastq_restored": true
    }
  ],
  "metadata": { "sample": "HG002" }
}
```

`fastq_restored` says whether `decompress` gives a FASTQ with that hash. It does not where quality was
binned, for example.

If the record is damaged, or encrypted and no passphrase was given, the rest is still reported and `metadata_error`
says why. `--tsv` does not have these fields.

## Content statistics (`--stats`)

`--stats` decodes the whole archive and appends a content-statistics table plus a
quality-distribution histogram (read-length spread, GC%, per-base composition,
mean quality). Because it fully decodes, it costs a `decompress` rather than the
default header/footer-only read.

```bash
fqxv info sample.fqxv --stats
```

```text
╭───────────────┬───────────────────────────────╮
│ content       │ value                         │
├───────────────┼───────────────────────────────┤
│ reads         │ 20,000                        │
│ bases         │ 3,000,000                     │
│ read length   │ 150 (fixed)                   │
│ GC content    │ 50.0%                         │
│ A / C / G / T │ 25.0% / 25.0% / 25.0% / 25.0% │
│ N bases       │ 0 (0.00%)                     │
│ mean quality  │ Q34.5                         │
╰───────────────┴───────────────────────────────╯
quality distribution
  Q 0–4                             0.9%
  Q10–14 █                          4.5%
  Q25–29 ██                         8.2%
  Q35–39 ████████████████████████  86.4%
```

## Reporting a batch

Several inputs — or a directory, scanned recursively for `*.fqxv` — report one
entry per archive. The human output prints each archive's tables under its
filename; the machine-readable forms stay keyed by file, so a batch is directly
loadable:

```bash
fqxv info archives/ --tsv
```

```text
file	file_size	reads	blocks	group_size	seq_order	quality_binning	reordered	names_bytes	seq_bytes	qual_bytes	platform	format_version	whole_file_crc	encrypted	encrypted_bytes
archives/reads.fqxv	681160	100000	1	1	11	0	0	74176	372885	229943	illumina	256	ae25aa12	0	
archives/sample.fqxv	218502	20000	1	2	11	0	0	19426	148702	46155	illumina	256	b2c44da7	0	
```

`--json` emits an array of the same per-file objects.

An input that cannot be read is named on stderr and left out of the report. The others are
still reported, and the exit status is then `1`.

## Incomplete archives

An archive whose end is missing, after a broken download for example, or damaged is still
reported, but the counts and sizes are only of the blocks that were found. The human
report then starts with an `INCOMPLETE` row (`cut short or damaged; counts and sizes are of
what is left`), `--json` has `"complete": false`, and `--tsv`,
whose columns are fixed, comes with a warning on stderr. The exit status is `0` all the
same. `"complete": true` does not mean that the archive is intact: use
[`verify`](verify.md) for that.

## Fields

| Field | Meaning |
| --- | --- |
| `layout` | `single-end`, `paired`, or `grouped xG (single-cell)`, followed by the group size in the human report. |
| `reads` / `spots` | Total reads; spots = reads / group size (paired/grouped only). |
| `blocks` | Number of independently-coded blocks. |
| `platform` | Sequencing platform (`Illumina`, `Oxford Nanopore`, `PacBio`, `MGI/BGI`, or `unknown`), detected from read names at compress time. Override with `compress --platform`. |
| `sequence order` | Order of the sequence context model. |
| `quality` | `lossless` or the lossy binning level used. |
| `reordered` | Whether reads were clustered/reordered for a better ratio. |
| `read order` | For reordered archives, whether the original order is restored; for grouped long reads, that it is. |
| `shared reference` | For short reads coded against a [shared reference](../design/shared-reference.md), its compressed size, which is part of the sequence. |
| `quality table` | For archives that hold a [fitted quality table](../design/static-quality.md) (by default, short reads with at most four quality values), its size and how many blocks use it. |
| `plus line` | Whether the `+` line was normalized. |
| `format` | On-disk container format version, `vMAJOR.MINOR` (currently `v1.0`). |
| `whole-file crc` | Stored whole-file CRC-32C (hex); the value `verify` recomputes. Shown as `—` (and omitted from `--json`) for a globally reordered archive, which carries per-frame CRCs instead. |
| `names` / `sequence` / `quality` | Compressed bytes per stream, with share of the three-stream total. Omitted for an [encrypted](#encryption) archive — see `encrypted`. |
| `source file` / `source md5` / `fastq xxh128` | Name of each input file, the MD5 of the file as given (gzipped input only), and the XXH3-128 hash of its FASTQ. See [above](#source-files-and-metadata). |
| `encrypted` | Whether the archive is [encrypted](#encryption) — readable without a passphrase. When true, the per-stream table is replaced by the total on-disk ciphertext size. |
