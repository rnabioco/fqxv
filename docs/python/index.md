# Python API

The `fqxv` Python package reads `.fqxv` archives directly, without the command and without
an intermediate FASTQ file. It cannot compress: use the [command](../cli/index.md) for that.
`estimate()` predicts archive sizes without writing anything.

```bash
uv pip install fqxv
```

It needs CPython 3.9 or later. No Rust toolchain is needed. To build from a
checkout instead:

```bash
uv pip install maturin
maturin develop            # from crates/fqxv-python/
```

## Iterating records

`fqxv.open()` streams records from any archive, in the original file order unless the archive
was made with `--renumber` or the deprecated `--order any` (check `fqxv.inspect(path).keep_order` if that
matters; mates stay together either way). Records are decoded in the background and memory
stays bounded for most archives. Those made with the deprecated `--order any --no-rescue`, and reordered ones
from older releases, are held in memory whole.

A long-read archive written without `--fast` may store overlapping reads together
(`fqxv.inspect(path).grouped`). Its records still come in their original order, which
means decoding everything before the first one; more than 2 GiB of reads wait in a
file under `$TMPDIR`. Pass `any_order=True` to `open()`, `decompress_to_path()` or
`decompress_to_bytes()` to get them as stored instead, streaming as usual.

```python
import fqxv

for rec in fqxv.open("reads.fqxv"):
    print(rec.name, rec.sequence, rec.quality)  # all bytes
    print(len(rec))  # sequence length
```

Each `Record` exposes `name` (the header with the leading `@` stripped),
`sequence`, and `quality` as `bytes`, because read names are not necessarily UTF-8.

In-memory input works anywhere a path does: pass `bytes` instead of a filename:

```python
data = open("reads.fqxv", "rb").read()
n = sum(1 for _ in fqxv.open(data))
```

So does any file-like object with `.read()`, such as an HTTP response or an AWS SDK body:

```python
import boto3

body = boto3.client("s3").get_object(Bucket=bucket, Key=key)["Body"]
for rec in fqxv.open(body):
    ...
```

File-like sources work for the forward-only functions: `open()`,
`decompress_to_path()`, `decompress_to_bytes()`. Everything else (`inspect`,
`open_index`, the projections, `read_block`, `verify`) seeks, so it takes a path
or `bytes`.

`open()` also works as a context manager, and you can stop early:

```python
with fqxv.open("reads.fqxv") as reader:
    for rec in reader:
        if rec.sequence.startswith(b"ACGT"):
            break
```

For long archives, take records in batches: `reader.read_batch(n)` returns the next `n`
records as a list, and an empty list at the end. This is faster than one record at a time:

```python
reader = fqxv.open("reads.fqxv")
while batch := reader.read_batch(4096):
    for rec in batch:
        ...
```

Pass `threads=` to control the decode pool (default `0` = all cores). Pass
`password=` (`bytes` or `str`; a `str` is UTF-8-encoded, the same rule the CLI
uses for its own passphrase sources) for an [encrypted](#reading-encrypted-archives)
archive. It is ignored for a plain one.

## Decoding only some streams

If you need only sequences, or only names, say so with `streams=`: one of `"names"`,
`"sequence"`, `"quality"` (or `"name"`, `"seq"`, `"qual"`), or several of them. The others
come back as empty `bytes` and are not decoded, which saves time.

```python
# Sequences only, for k-mer counting or classification.
for rec in fqxv.open("reads.fqxv", streams=("seq",)):
    count(rec.sequence)  # rec.name == rec.quality == b""

ids = [r.name for r in fqxv.open("reads.fqxv", streams="names")]

# streams=() decodes nothing: count reads.
n = sum(1 for _ in fqxv.open("reads.fqxv", streams=()))
```

In tests, decoding only sequences was about 12× faster than decoding everything on a
Nanopore archive, and 1.3 to 1.6× faster on Illumina archives on one thread. Keep in mind:

- Long-read quality scores are compressed against the sequence, so selecting quality also
  decodes the sequence.
- Skipped data is not checked for damage. Use `fqxv.verify()` to check the whole archive.

This works on every archive. The [column functions](#column-projection-random-access) below
can also avoid reading the skipped data at all, but not on every archive.

### FASTA output

`decompress_to_path()` and `decompress_to_bytes()` take `fasta=True`, like
`fqxv decompress --fasta`: `>name` and the sequence, without quality scores.

```python
fqxv.decompress_to_path("reads.fqxv", "reads.fasta", fasta=True)
fa = fqxv.decompress_to_bytes("reads.fqxv", fasta=True)
```

## Whole-archive convenience

```python
# Write interleaved FASTQ to a file; returns the read count.
n = fqxv.decompress_to_path("reads.fqxv", "reads.fastq")

# ...or get the FASTQ bytes directly.
raw = fqxv.decompress_to_bytes("reads.fqxv")

# Metadata only, without decompressing.
info = fqxv.inspect("reads.fqxv")
print(info.reads, info.blocks, info.format_version, info.platform)
```

`inspect()` returns an `Info` with `reads`, `blocks`, `group_size`,
`reordered`, `keep_order`, `regenerated_names`, `plus_normalized`,
`format_version`, `seq_order`, `quality_binning`, `names_bytes`,
`sequence_bytes`, `quality_bytes`, `platform`, `whole_file_crc`,
`required_features`, `member_labels`, `grouped`, `encrypted`, `encrypted_bytes`, and, for
the [fitted quality table](../design/static-quality.md), `static_quality`,
`quality_table_bytes` and `static_quality_blocks`.
`read_metadata()` returns what `compress` recorded about the
[source files](../cli/compress.md#source-files-and-metadata), and the JSON stored with `--metadata`,
or `None` for an archive without either. A source has `name`, `bytes` and `md5` of the file
(`None` if it was not gzipped), and `fastq_bytes` and `fastq_xxh128` of its FASTQ:

```python
meta = fqxv.read_metadata("reads.fqxv")
for source in meta["sources"]:
    print(source)
print(meta["user"])
```

`inspect()` never needs a passphrase; `decompress_to_path`/
`decompress_to_bytes` take a `password=` keyword for an
[encrypted](#reading-encrypted-archives) archive, same as `fqxv.open()`.

`format_version` is the version of the **file format**, as `(major << 8) | minor` (`256` for
format 1.0). It is separate from the
`fqxv` package version. `member_labels` holds the original per-slot labels
(`["R1", "R2"]`, `["2", "4"]`, …) when the archive recorded them, and is empty
otherwise. `platform` is the human label (`"Illumina"`, `"Oxford Nanopore"`,
`"PacBio"`, `"MGI/BGI"`, `"unknown"`); `seq_order`, `quality_binning`, and
`required_features` are the raw header codes (`quality_binning` `0` = lossless);
`whole_file_crc` is `None` for the footer-less globally-reordered layout.

## Column projection & random access

An index at the end of the archive records where the names, sequences and quality scores of
each block (row group) are. You can read one of these columns, or one block, without the
rest. Read names are typically under 1% of the archive, so a pass over only the read IDs reads
about 100× less.

```python
# Just the read names (IDs), a fraction of the archive.
ids = fqxv.read_names("reads.fqxv")

# Just the sequences, skipping quality entirely.
seqs = fqxv.read_sequences("reads.fqxv")  # list[bytes], one per read

# Restrict to specific row groups.
first_group = fqxv.read_sequences("reads.fqxv", groups=[0])
```

`read_names`, `read_sequences`, and `read_qualities` each return a flat
`list[bytes]` across the requested groups (all groups when `groups` is omitted),
and check what they read against its checksum. For long reads `read_qualities` also reads the
sequences of those groups.

Inspect the index and decode a whole row group as records:

```python
idx = fqxv.open_index("reads.fqxv")
print(idx.total_reads, idx.num_groups)
for g in idx.groups():
    print(g.block_offset, g.read_count)

block0 = fqxv.read_block("reads.fqxv", 0)  # list[Record]
```

`groups()` returns `GroupLoc` objects with `block_offset` and `read_count`.
`Index` also carries the per-stream primitives a remote client drives:
`stream_range(group, stream)` → `(start, end)` (half-open),
`stream_crc(group, stream)`, and `verify_stream(group, stream, coded)`, where
`stream` is `"names"`, `"sequence"`, or `"quality"`.

When an archive stores overlapping long reads together (`Info.grouped`), a column read
without `groups=` is still in the original order, but the rows of chosen groups, and
`read_block`, are as stored. `Index.read_order_range()` locates the record of the
original order, `None` for every other archive.

!!! note "Default short-read archives"

    These (`Index.needs_reference`) store a reference built from the reads, spread between the
    blocks. Names, qualities and whole columns cost what they always do. The *sequences* of one
    block, by `read_sequences(groups=…)` or `read_block`, also need all of the reference before
    it, so a late block takes much of the time and memory of decompressing the archive. Ask for
    several blocks in one call, in file order, or keep a `SequenceReader`.

!!! note "Reordered archives"

    Some reordered archives have no index (the deprecated `--no-rescue` with `--order any` or `--renumber`, or
    without it from release 0.8 or older, or for very short reads), and these functions raise
    `fqxv.FqxvError` on them. Use `fqxv.open()` instead, with `streams=` if you need only part.
    To test, call `info = fqxv.inspect(path)`: there is no index if `info.reordered` and not
    `info.shared_reference`. A smaller `--block-reads` makes column access finer-grained.

!!! note "Encrypted archives"

    These functions also raise `fqxv.FqxvError` on an
    [encrypted](#reading-encrypted-archives) archive, where one column cannot be decrypted
    alone. `inspect(path).encrypted` tells you without a password. Use `fqxv.open()`/`decompress_to_path`/`decompress_to_bytes` with
    `password=` to read the whole archive instead.

## Estimating a compression ratio

`fqxv.estimate()` predicts the size of the archive that `fqxv compress` would write for a
**FASTQ** input (not an archive), without writing it. It is the same estimate as
[`fqxv compress --estimate`](../cli/compress.md#estimating-compression), from the same
code and settings: it compresses the first reads and projects the whole input from them.
gzip/BGZF input is decoded transparently. It takes seconds to a minute and up to a few GB
of memory on a large file.

```python
est = fqxv.estimate("reads.fastq.gz")  # level=5 by default
print(est.ratio, est.archive_bytes, est.exhausted)

# Mates that would compress into one archive: pass a list (or tuple).
est = fqxv.estimate(["R1.fastq.gz", "R2.fastq.gz"], level=9)
```

`Estimate` carries `sample_reads`, `sample_bases`, `raw_bytes`, `names_bytes`,
`sequence_bytes`, `quality_bytes`, `archive_bytes`, `exhausted`, `platform`, and
`ratio`. `sample_reads` and `sample_bases` say how much was compressed; the byte counts are
projections for the whole input, and `ratio` is `raw_bytes` ÷ `archive_bytes`.
`exhausted` is `True` when the whole input fit in the sample; the sizes are then those of
the archive, but for a few hundred bytes about the source files. `platform` is the
lowercase token detected from the sample (`"illumina"`, `"nanopore"`, `"pacbio"`, `"mgi"`,
`"unknown"`), which is not spelled like `Info.platform`, which is the human label.

Keyword arguments: `level` (1-9, or `None`, the default, for what `fqxv compress` does
with no `--fast-level`; `5` is `--fast`), `quality_binning` (`"lossless"`, `"bin8"`, `"bin4"`,
`"bin2"`, `"ont"`, `"hifi"`), `sample_reads` (to compress fewer than the default of about
a million reads, which is quicker and rougher), and `threads`. A list of sources is
interleaved into one archive, and a cross-platform mix is rejected.

`progress=True` shows the time taken on `sys.stderr` while it runs; the default, `None`,
does so where that is a terminal. Ctrl-C raises `KeyboardInterrupt` at once. Threads of
the interrupted estimate finish compressing the sample in the background, which can take
some seconds more, unless the process exits first.

## Verifying an archive

```python
fqxv.verify("reads.fqxv")  # returns None; raises if the archive is bad
```

Checks the whole file against its checksums. Archives without an index are checked by
decompressing them. Use this to ask whether an archive is intact: a *streaming* read of a
truncated archive can end early without an error.

`verify()` needs no passphrase for these checks. With `password=` on an
[encrypted](#reading-encrypted-archives) archive it also detects blocks removed from the end
of the archive, which the checksums alone cannot.

## Reading encrypted archives

```python
info = fqxv.inspect("reads.fqxv")
print(info.encrypted, info.encrypted_bytes)  # readable without a password

raw = fqxv.decompress_to_bytes("reads.fqxv", password="hunter2")
for rec in fqxv.open("reads.fqxv", password=b"hunter2"):  # bytes or str
    ...
```

Archives encrypted with `fqxv compress --encrypt` are read with the same `fqxv.open`/`decompress_to_path`/
`decompress_to_bytes`/`verify` entry points above, plus a `password=` keyword
(`bytes` used verbatim, or `str` UTF-8-encoded, the same rule as for
`--password-file`/`FQXV_PASSWORD`/prompt sources follow, so one passphrase
works everywhere). `inspect()` needs no password. Column access (`open_index`, `read_names`
and the column functions of `fqxv.remote`) does not work on an encrypted archive; see the note
above.

## Reading over HTTP

`fqxv.remote` reads an archive over HTTP with the Python standard library alone. It can
stream the whole archive, or fetch the index and then only the columns you ask for, with
`Range` requests.

```python
import fqxv.remote as remote

for rec in remote.stream("https://host/reads.fqxv"):  # or a presigned S3 URL
    ...  # streams; no full download

arc = remote.open_index("https://host/reads.fqxv")  # one tail GET
names = arc.names()  # ~1% of the file, CRC-checked
print(arc.bytes_fetched, "of", arc.size)

n = remote.download("https://host/reads.fqxv", "reads.fastq")  # read count
```

`RemoteArchive` exposes `.names()`, `.sequences()`, `.qualities()`, and
`.records()` — each taking an optional `groups=`, plus `.index`, `.size` and
`.bytes_fetched`. The module-level shortcuts are `open_index`, `read_names`,
`read_sequences`, `read_qualities`, `stream`, and `download`; all accept
`headers=` for an `Authorization` header on a private object. `stream()` also
takes [`streams=`](#decoding-only-some-streams) (decode only some streams while
streaming; the whole archive is still transferred) and `download()` takes
`fasta=True`. Both also take `password=` and support
[encrypted](#reading-encrypted-archives) archives, since they transfer and
decode the whole body. `RemoteArchive`, `open_index` and the other column functions raise an
error on one.

To use your own HTTP client, for instance an async `httpx` or `aiohttp` session, call the
functions that do no I/O:

```python
index, need = fqxv.parse_index_suffix(tail, file_size)  # tail = bytes=-65536 body
start, end = index.stream_range(0, "names")  # then GET bytes=start-(end-1)
index.verify_stream(0, "names", coded)
names = fqxv.decode_names_bytes(coded)
```

`parse_index_suffix(suffix, file_len)` returns `(Index, None)` when the fetched
tail reached the footer, or `(None, need_at_least)` when it fell short. Then fetch
that many trailing bytes and call again, which needs at most one extra request.
For long reads, and for a column that leaves the read lengths out, decoding quality needs the
sequence: `quality_needs_sequence_bytes(coded)` reports that, and
`decode_qualities_bytes(coded, seq, lengths)` takes the concatenated decoded bases of the group
and the length of each read:

```python
seqs = fqxv.decode_sequences_bytes(coded_seq)
quals = fqxv.decode_qualities_bytes(coded, b"".join(seqs), [len(s) for s in seqs])
```

If `index.needs_reference`, sequence columns are decoded by a `SequenceReader` instead.
It needs the start of the archive, and asks for the byte ranges it wants, so a late row
group may take many. It checks all of them, and keeps the reference from one call to the
next:

```python
header = get(0, min(file_size, fqxv.SequenceReader.MAX_HEADER))
reader = fqxv.SequenceReader(index, header)
seqs = reader.sequences(0, get)  # get(start, end) -> bytes
```

`reader.qualities(0, get)` decodes a quality column however it is coded. One for which
`quality_needs_matches_bytes(coded)` is true, usual for four-value qualities beside a
reference, can be decoded in no other way.

## Errors

Decode and I/O failures raise exceptions: a missing or unreadable file raises
`OSError`; a corrupt or truncated archive, an unsupported format version or
feature, a missing or wrong `password` against an encrypted archive, and any
projection on a reordered or encrypted archive raise `fqxv.FqxvError`. A
`source` (or `password`) of the wrong type raises `TypeError`, and a bad
argument value (an unknown `quality_binning` or stream name, an empty source
list) raises `ValueError`.

```python
try:
    fqxv.verify("suspect.fqxv")
except fqxv.FqxvError as e:
    print("archive problem:", e)
except OSError as e:
    print("cannot read it:", e)
```

## API reference

| Function | Returns | Notes |
| --- | --- | --- |
| `open(source, *, threads=0, streams=None, password=None, any_order=False)` | `Reader` | Iterator of `Record`. `streams=` decodes some columns; the others are `b""` |
| `Reader.read_batch(n)` | `list[Record]` | The next `n` records; fewer at the end, then `[]` |
| `decompress_to_path(source, dest, *, threads=0, fasta=False, password=None, any_order=False)` | `int` | Read count; interleaved FASTQ, or single-line FASTA with `fasta=True` (quality skipped) |
| `decompress_to_bytes(source, *, threads=0, fasta=False, password=None, any_order=False)` | `bytes` | Interleaved FASTQ, or single-line FASTA with `fasta=True` |
| `inspect(source)` | `Info` | Metadata, without decompressing; no password needed |
| `read_metadata(source, *, password=None)` | `dict` or `None` | Source file names and checksums, and your JSON; an encrypted archive needs `password=` |
| `open_index(source)` | `Index` | Block index; raises on an encrypted archive or one without an index |
| `read_names(source, groups=None)` | `list[bytes]` | Names for the groups (or all) |
| `read_sequences(source, groups=None)` | `list[bytes]` | Sequences for the groups (or all) |
| `read_qualities(source, groups=None)` | `list[bytes]` | Qualities for the groups (or all) |
| `read_block(source, group)` | `list[Record]` | Decode one whole row group |
| `estimate(source, *, level=None, quality_binning="lossless", sample_reads=None, threads=0, progress=None)` | `Estimate` | Projected size/ratio from a FASTQ; `source` may be a list of mates |
| `verify(source, *, threads=0, password=None)` | `None` | Raises if the archive is damaged. With `password=`, also detects blocks removed from the end |

`password` is `bytes` (used verbatim) or `str` (UTF-8-encoded); see
[Reading encrypted archives](#reading-encrypted-archives).

Functions that do no I/O, for your own remote client (`fqxv.remote` is built on them):

| Function | Returns | Notes |
| --- | --- | --- |
| `parse_index_suffix(suffix, file_len)` | `(Index \| None, int \| None)` | Footer index from a fetched tail, else the bytes needed |
| `decode_read_order_bytes(coded)` | `list[int]` | The row group of each read in original order, from `Index.read_order_range()`; read `i` is the next unread one of its group |
| `decode_names_bytes(coded)` | `list[bytes]` | Decode one fetched names column |
| `decode_sequences_bytes(coded)` | `list[bytes]` | Decode one fetched sequence column |
| `decode_qualities_bytes(coded, seq=None, lengths=None)` | `list[bytes]` | Decode one fetched quality column |
| `quality_needs_sequence_bytes(coded)` | `bool` | Whether that column needs `seq` |
| `quality_needs_matches_bytes(coded)` | `bool` | Whether only `SequenceReader.qualities` can decode that column |
| `SequenceReader(index, header, *, max_reference=None).sequences(group, fetch)` | `list[bytes]` | Sequence of one row group, also if `Index.needs_reference`; `max_reference` limits the reference, in bases |
| `….qualities(group, fetch)`, `….sequences_and_qualities(group, fetch)` | `list[bytes]`, or two | Qualities of one row group, however coded; or both columns for the work of one |

`source` is a path (`str` / `os.PathLike`) or `bytes`; `open`,
`decompress_to_path`, and `decompress_to_bytes` also accept a file-like object
with `.read()`. `Record` has `.name` / `.sequence` / `.quality` (bytes) and
`len()`; `Index` has `.total_reads` / `.num_groups` / `.whole_file_crc` /
`.needs_reference`,
`.groups()`, and `.stream_range()` / `.stream_crc()` / `.verify_stream()` / `.read_order_range()` /
`.verify_read_order()`;
`GroupLoc` has `.block_offset` / `.read_count`.
