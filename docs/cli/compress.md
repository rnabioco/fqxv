# fqxv compress

Compress one or more FASTQ files into a single `.fqxv` archive.

![fqxv compress demo](../images/compress.gif)

## Usage

```bash
fqxv compress <INPUTS>... [-o <OUTPUT>] [OPTIONS]
```

Give one input for single-end, two for paired-end, or three/four for single-cell
(R1/R2/I1[/I2]). Each input's slot label (the `R1`/`I1`/`2` token before its
extension) is recorded in the archive when every input has a distinct one, so
`decompress --split` can restore the original per-slot names rather than
renumbering positionally. Multiple inputs are interleaved per spot into one archive and
can be split back out with [`decompress --split`](decompress.md). Input order is
preserved for the split.

## Arguments

| Argument | Description |
| --- | --- |
| `<INPUTS>...` | Input FASTQ file(s), plain or gzipped (gzip auto-detected). |

## Options

| Option | Description |
| --- | --- |
| `-o, --output <PATH>` | Output `.fqxv` path. Defaults to the first input's name with the FASTQ/gzip extension replaced by `.fqxv` (`reads.fastq.gz` → `reads.fqxv`), alongside the input. Required when reading from stdin (`-`). An archive cannot be written to stdout, so `-o -` is refused. |
| `-f, --force` | Overwrite the output archive if it already exists. By default `compress` refuses to clobber an existing file and errors before doing any work. |
| `--verify` | After writing the archive, re-read and fully decode it to confirm it round-trips before reporting success — recommended before deleting the source FASTQ. See [Verifying on write](#verifying-on-write). |
| `--rm-source` | Delete the input files, but only once the archive has been compared with them and flushed to disk. Implies `--verify`. See [Deleting the source](#deleting-the-source). |
| `--fast` | Compress quickly and in less memory, for a larger archive. Still lossless. The same as `--level 5`. See [Choosing a mode](#choosing-a-mode). |
| `--max-lossy` | Smallest archive, at the cost of quality detail: **changes the data**. Rounds quality scores to the coarsest table for the platform (2 levels for short reads, 4 for Nanopore, 5 for PacBio) and otherwise compresses as the default does. See [Choosing a mode](#choosing-a-mode). |
| `--estimate [<FORMAT>]` | Predict the archive size and compression ratio from a sample of the input, then exit **without writing anything**. Bare `--estimate` prints the human report; `--estimate tsv` prints a two-line table (`file`, `input_bytes`, `est_fqxv_bytes`, `ratio`). Conflicts with `--verify`. See [Estimating compression](#estimating-compression). |
| `--metadata <FILE>` | Store a JSON document of your own in the archive, compressed. `fqxv info` prints it. See [Source files and metadata](#source-files-and-metadata). |
| `--threads <N>` | Worker threads (default 0 = all available cores). |

### Advanced options

| Option | Description |
| --- | --- |
| `-l, --level <N>` | Effort 1–9 for `--fast` compression; implies `--fast`. Other values are refused. Higher raises the sequence context order (up to order 11, reached at level 5) and the block size, and enables a hashed high-order tier at level 8+. `--fast` alone is level 5. |
| `--block-reads <N>` | Reads per row group, overriding the size `--level` would pick. Decouples random-access granularity from effort: smaller groups give finer remote/parallel access and more parallelism at some ratio cost; larger groups the reverse. On long-read input, where a byte budget normally cuts blocks, an explicit N makes the read count alone govern the cut. Not used where reads are clustered (`--no-rescue`), with a warning, nor where [grouping long reads](#grouping-long-reads) wins. See [Row-group sizing](#row-group-sizing). |
| `--order <MODE>` | Read-order guarantee: `preserve` (default, restores original order), `any` (single-end reads may come back in another order where that is smaller; for short reads it rarely is, because names cost more out of order than the order does, so the archive is mostly that of `preserve`), or `shuffle` (discards the original order and all original names, and numbers the reads instead, with a warning; see [below](#discarding-order-and-names)). |
| `--interleaved <N>` | Interleaving of a *single* input, in members per spot (1 = single-end, 2 = paired as from `sracha get -Z`). Auto-detected from read names by default. Ignored with multiple inputs. |
| `--keep-order` | With `--order any`, force original read order to be restored (store a permutation, code names/quality in original order). Chosen automatically when it makes the archive smaller. Without `--order any` it does nothing, and warns. |
| `--no-rescue` | With `--order any` or `shuffle`, cluster the reads and use the faster single-contig sequence codec only, without a shared reference or the adaptive assembly codecs. Holds the whole input in memory: at least twice the size of the uncompressed FASTQ, and often much more. Without reordering it does nothing, and warns. |
| `--quality-bin <MODE>` | `lossless` (default), or a lossy table: `bin8`, `bin4`, `bin2` (Illumina), `ont`, `hifi` (long read). See [Lossy quality binning](#lossy-quality-binning). |
| `--platform <NAME>` | Sequencing platform to record: `illumina`, `nanopore`, `pacbio`, `mgi`. Auto-detected from read names by default; pass to override. |
| `--source-info <WHAT>` | What to record about the input files: `all` (default: names, sizes and checksums), `checksums` (no names) or `none`. See [Source files and metadata](#source-files-and-metadata). |
| `--temp-dir <DIR>` | Directory for temporary files (default: `$TMPDIR`, or the system's). Used only on more than 2 GiB of long reads, and not with `--fast` or `--level`. |

### Encryption options

| Option | Description |
| --- | --- |
| `--encrypt` | Encrypt the archive with a passphrase (ChaCha20-Poly1305, per-block AEAD). Not supported together with `--order any`/`shuffle`. Spots of more than four reads are then not reordered, so those archives are larger. **There is no recovery without the passphrase** — losing it means losing the archive. See [Encryption](#encryption). |
| `--password-file <PATH>` | Read the passphrase from a file's contents (a single trailing newline is stripped). Requires `--encrypt`. |

## Choosing a mode

| | default | `--fast` | `--max-lossy` |
| --- | --- | --- | --- |
| Names, order, sequence | kept exactly | kept exactly | kept exactly |
| Quality | kept exactly | kept exactly | rounded, cannot be recovered |
| Looks for redundancy across reads | yes | no | yes |
| Time and memory | most | least | as the default |

**The default** writes the smallest archive that gives everything back. It codes
short reads against a [reference assembled from them](../design/shared-reference.md)
and [groups long reads that overlap](#grouping-long-reads), and keeps either only if
it is smaller. A 30x human genome comes to 10.0 GB against 31.6 GB with `--fast`, but
needed 35 GB of memory and about 22 minutes on 32 threads, where `--fast` needed 9.8 GB and
about 5 minutes ([Benchmarks](../benchmarks.md#what-the-default-costs)). Spots of more than four
reads are [reordered](../design/reordering.md) instead, which holds the whole input
in memory; their order is restored.

**Use `--fast`** on smaller machines, when time is short, or when the archive must decode on
many threads or be read at random: reading sequence from the middle of a default
short-read archive first decodes the reference up to there, and default PacBio
archives have few blocks to decode in parallel.

**Long reads take memory by the thread**, up to a few gigabytes each. On Linux fqxv codes
fewer blocks at once when the machine or its Slurm job does not have that much left,
which is slower but gives the same archive. To use less than what is available, lower
`--threads`.

**Nanopore is an exception to "smallest".** By default its archives are laid out as
`--fast` lays them out, in 64 MiB blocks whose qualities are coded in eight segments,
so that they decode on many threads. On a 0.6 GB run the default's archive was 1.6%
larger than that of `--level 9`, and decoded in 57 s on 16 threads against 272 s. The default still searches harder for overlaps
than `--fast` and groups reads. `--level 9` writes the larger blocks and unsegmented
qualities, but does not group reads.

**Nanopore archives decode more slowly than those of `--fast`.** The
default and `--level 9` code Nanopore sequence with a
[k-mer graph](../design/longread.md#the-k-mer-graph-coder), which has to be rebuilt to
read it. On three *E. coli* runs it took 25 to 40% off the sequence and 2 to 6% off the
default's archive, and decoding took 1.8 to 3.5 times as long: 57 s instead of 17 s for the 0.6 GB run,
95 s instead of 53 s for a 2.7 GB one, on 16 threads. With binned qualities, where
sequence is most of the archive, the archive of the 0.6 GB run shrank by 14%. `--fast` does not use it.

`--order shuffle` is [smaller still](#discarding-order-and-names) for short reads, by
discarding their order and names.

!!! warning "Archives need this release or newer to read"

    fqxv 0.8 and older refuse most archives this release writes, with an "upgrade fqxv"
    error. `--fast` does not avoid that: most Illumina runs and all long reads need this
    release there too. fqxv 0.9 refuses those of most Nanopore runs,
    and most default archives of short reads with binned qualities. fqxv 0.10 refuses
    Nanopore archives, except those written with `--fast`.
    Upgrade everywhere the archives will be read.
    [Which archives 0.8 can read](#reading-archives-with-fqxv-08) has the
    details. This release reads every archive that older ones wrote.

!!! warning "`--max` is deprecated"

    Maximum lossless compression used to need `--max`. It is now the default, and
    `--max` still works, still lossless, with a warning. It does not mean
    `--max-lossy`.

### Reading archives with fqxv 0.8

fqxv 0.8 refuses an archive that uses anything added since, before it writes any output. It
depends on the reads and the mode:

| Reads | Mode | fqxv 0.8 |
| --- | --- | --- |
| Long (Nanopore, PacBio) | any | refuses |
| Short | default, `--max-lossy`, `--order any` or `shuffle` | refuses, with few exceptions |
| Short, names with flowcell coordinates or sample indexes, as most Illumina and Element runs have | `--fast`, `--level` | mostly refuses |
| Short, other names, such as those of MGI and of `fasterq-dump` (`@SRR1.1 1`) | `--fast`, `--level` | reads |

With `--fast` and `--level` it is the coding of read names that decides. The new form is used for the whole
archive if it saves at least 4 KiB on the first 65,536 names. So a small file, or one whose names
gain little, stays readable even from Illumina. On the first 30,000 reads or fewer of 87
short-read uploads to the SRA, fqxv 0.8.1 refused 62 of the `--fast` archives and read 25; two of
those 25 were refused once more of their reads were included.

No option of `compress` keeps to what 0.8 can read, and `info` does not show it. Before sending an archive to someone who
cannot upgrade, try it with their version: `fqxv verify` reports `upgrade fqxv` at once. In the Rust library,
`Params::compact_names = Some(false)` keeps names in the old form.

fqxv 0.9 reads what 0.8 does and more, but refuses

- archives of reads with UUIDs or long lists of numbers in their names, as most Nanopore reads
  have. `Params::name_units = Some(false)` keeps to what it can read;
- most default archives of short reads with binned qualities (at most four values, as from
  NovaSeq), whose qualities are coded by [where the reads match the shared
  reference](../design/static-quality.md#beside-matches-to-the-reference). `--fast` avoids
  that, as does `SharedReference::quality_matches = false` in the library.

## Source files and metadata

Every archive records, for each input file:

- its name, without the folder it was in;
- if it is gzipped, the size and MD5 of the file as it was given, which is what
  `md5sum reads.fastq.gz` prints;
- the size and XXH3-128 hash of the FASTQ text, which is what `xxh128sum` prints for the
  decompressed file. [`verify --source`](verify.md#checking-against-the-source) decodes the archive and compares.

The text has no MD5, because MD5 is slow enough to hold up compression. To get one, run
`fqxv decompress reads.fqxv -Z | md5sum`, or `--split` for more than one file.

Standard input has no name and is recorded without one. The checksums are taken while the
input is read, on threads of their own.

`--metadata` adds a JSON document of your own:

```bash
echo '{"sample": "HG002", "instrument": "NovaSeq X", "run": "20261227_A01"}' > run.json
fqxv compress reads_R1.fastq.gz reads_R2.fastq.gz -o reads.fqxv --metadata run.json
fqxv info reads.fqxv
```

Any valid JSON up to 15 MiB is accepted, and it is kept as written. All of this is stored compressed
at the end of the archive. In an [encrypted](#encryption) archive it is encrypted too.

The name is part of the archive, so compressing the same reads from a renamed file gives an archive that
differs in those bytes. Use `--source-info checksums` to leave names out, for
archives that are compared byte for byte or that others should not learn a file name from.

The MD5 of the `.gz` tells you which file the archive came from. It does not mean that fqxv can write
that `.gz` again: `decompress` restores the FASTQ, and compressing it again usually gives
different bytes.

## Examples

```bash
# single-end, gzipped input (-o defaults to reads.fqxv)
fqxv compress reads.fastq.gz

# paired-end
fqxv compress sample_R1.fq.gz sample_R2.fq.gz -o sample.fqxv --threads 16

# 10x single-cell (R1 + R2 + I1 + I2)
fqxv compress R1.fq R2.fq I1.fq I2.fq -o sample.fqxv

# lossy quality (Illumina 8-level binning)
fqxv compress reads.fastq -o reads.fqxv --quality-bin bin8

# lossy quality on long reads (match the table to the platform)
fqxv compress ont_reads.fastq -o ont_reads.fqxv --quality-bin ont
fqxv compress hifi_reads.fastq -o hifi_reads.fqxv --quality-bin hifi

# finer row groups for remote/parallel access (smaller range fetches)
fqxv compress reads.fastq.gz -o reads.fqxv --block-reads 65536

# quickly and in less memory, for a larger archive
fqxv compress reads.fastq.gz --fast

# smallest archive, discarding quality detail
fqxv compress reads.fastq.gz --max-lossy

# verify the archive round-trips before trusting (or deleting) the source
fqxv compress reads.fastq.gz --verify

# ...or compare it with the source and then delete the source
fqxv compress reads.fastq.gz --rm-source

# estimate the ratio and archive size from a sample, writing nothing
fqxv compress reads.fastq.gz --estimate

# ...the same estimate as a two-line table for scripts
fqxv compress reads.fastq.gz --estimate tsv

# encrypt with a passphrase read from a file
fqxv compress reads.fastq.gz -o reads.fqxv --encrypt --password-file secret.txt

# ...or scripted via an environment variable (no file, no prompt)
FQXV_PASSWORD=hunters2 fqxv compress reads.fastq.gz -o reads.fqxv --encrypt
```

## The summary

When it is done, `compress` says on stderr what it wrote:

```text
compressed sample_R1.fastq.gz + sample_R2.fastq.gz -> sample.fqxv
  2.79 MB -> 823.92 KB  (3.38x, 70.4% saved)
  paired · 40,000 reads · Illumina · lossless
  0.7s · 4.1 MB/s
```

The third line describes the archive as it was written, and names whatever differs from the
default:

| Text | Meaning |
| --- | --- |
| `unknown platform` | The platform could not be told from the reads; give it with `--platform`. |
| `Oxford Nanopore (set)` | The platform was given with `--platform`. |
| `LOSSY quality (2 levels)` | Quality scores were rounded (`--max-lossy`, `--quality-bin`). |
| `lossless sequence and quality · order and names discarded` | `--order shuffle` [took effect](#discarding-order-and-names). |
| `read order not kept` | `--order any` gave up the order of the reads. |
| `encrypted` | The archive needs its passphrase. |

Sizes are decimal (1 MB is 1,000,000 bytes), here and in every other command. The size and
speed on the left are of the input as it was read, compressed or not, from a file or a pipe. `-v` adds a line with the
number of blocks and threads, and whether a shared reference, read grouping or a quality
table was used. `-q` leaves the summary out.

## Verifying on write

`--verify` closes the window between writing an archive and trusting it. After the
archive is written, it is reopened and **fully decoded** — exercising every block
CRC-32C and content digest — and the decoded read count is checked against what was
written, all before `compress` reports success:

```bash
fqxv compress reads.fastq.gz --verify
```

This catches a codec or in-flight memory error that produced a CRC-valid but wrong
archive, which the archive's own on-disk checksums cannot detect on their own. It
is the check to run before deleting the source FASTQ, or let
[`--rm-source`](#deleting-the-source) do both. It does not read the source again.

- On any failure — a decode error or a read-count mismatch — the command exits
  non-zero and nothing appears at the output path. What was written is kept beside it
  as `.<name>.<pid>.partial` for inspection.
- It adds a full decode pass, so expect a longer run.
- It validates the bytes the encoder emitted, not long-term on-disk durability;
  for the latter, re-run [`fqxv verify`](verify.md) against the stored file later.

## Deleting the source

`--rm-source` replaces "compress, check, delete" with one command:

```bash
fqxv compress sample_R1.fastq.gz sample_R2.fastq.gz -o sample.fqxv --rm-source
```

The inputs are deleted at the very end, after each of these has succeeded:

1. The archive's checksums hold, and it decodes to exactly the records of the inputs,
   which are read again and compared byte for byte. `--verify` alone shows that the
   archive holds what `fqxv` parsed; this also covers the parsing.
2. The archive is flushed to disk, moved to its name, and its directory is flushed.
3. No input has changed since it was first read.

After an error or an interruption before that point, every input is still there and the
exit status is not zero. If deleting itself fails, the archive is complete and the
message says which input is left. The comparison ignores what archives drop by design:
text after the `+` of a separator line, and whether the last line ends in a newline. For
gzipped input it is the FASTQ that is compared; the `.gz` file cannot be recreated
byte for byte.

It is refused, before anything is written, for:

- stdin, symbolic links, and anything else that is not a regular file;
- an input that is also the output, under any name, or that is given twice;
- `--max-lossy`, a lossy `--quality-bin`, `--order shuffle`, and `--order any` without
  `--keep-order`;
- files with Windows line endings, which archives do not keep.

It works with `--encrypt`: the passphrase is then the only way back to the reads. Data
flushed to a disk can still be lost with that disk, so this is no substitute for a second
copy. A filesystem that cannot flush a directory makes the command fail and keep the
inputs.

## Estimating compression

`--estimate` tells you how well an input will compress **before** committing to a
full run. It takes a bounded sample of the leading reads (up to 300,000 reads, or
one block's worth of bases — whichever binds first, which on long reads is the
bases) and predicts the archive **without coding it**: the real codecs are
entropy coders, so a histogram pass measures directly what they converge to —
static order-k sequence entropy (blended with a k-mer duplication sketch on the
long-read path), order-1 quality entropy, and the real tokenizer for names, each
scaled by a small per-platform calibration factor. It then projects the whole-file
archive at the chosen `--level`/`--quality-bin` and prints the result — no archive
is written:

```text
reads.fastq.gz (62.90 MB)  →  estimated fqxv ~39.41 MB  (37% smaller, ~1.60x)

Estimated from a 300,000-read sample (107.23 MB uncompressed FASTQ):
  stream      compressed     share   rate
  names        11.54 KB     0.0%   0.31 bits/read
  sequence      9.35 MB    31.6%   1.663 bits/base
  quality      20.20 MB    68.3%   3.590 bits/base
  vs uncompressed FASTQ (~142.94 MB):  ~3.63x
```

The top line leads with the outcome: input size(s) → estimated archive size, as a
percent reduction and ratio against the input **on disk**. The per-stream table
below shows where the bytes go (names / sequence / quality) for the sample, and
the final line gives the ratio against the whole file's **uncompressed** FASTQ
bytes. Multiple inputs are listed individually under a combined headline; a
streaming stdin input has no on-disk size, so it reports the sample's own
reduction and omits the whole-file projection (pass a file to get one).

For scripting, `--estimate tsv` prints the same projection as a header line plus
one data row:

```text
file	input_bytes	est_fqxv_bytes	ratio
reads.fastq.gz	62898962	39405273	1.5962
```

**Accuracy.** Because blocks are coded independently and the models are per-block
stationary, the sample's ratio is a faithful proxy for the whole file — in
practice within ~1–2% of a real `--fast` run (every projected figure is marked `~`). The
projection scales the sample by the fraction of on-disk bytes it consumed, so it
works for plain and gzipped inputs alike.

**By default the estimate is an upper limit.** Redundancy across reads is *not*
modeled: it grows with read count, so a small sample can't capture it. The estimate
is what `--fast` would write. Without `--fast` or `--level` the real archive comes
out that size or smaller, often by half or more on deeply sequenced short reads, and
the report says so.

## Row-group sizing

The archive is a run of independently-coded **row groups** (blocks); the row
group is the unit of parallelism, of coarse random access, and of remote column
projection. Its size comes from `--level` — higher effort uses larger groups, which train the
sequence model on more reads for a better ratio. The default uses the largest, except on Nanopore
and in the first 1.6 Gbase of short reads (below). Pass
`--block-reads <N>` to set it directly and decouple granularity from effort.

The trade-off is real. Smaller groups mean finer random access and more
parallelism, but a worse ratio (the order-*k* sequence model has fewer reads to
train on per group) and a slightly larger footer index. Larger groups compress
better but make the smallest independently-fetchable unit coarser. When archiving
to object storage where clients issue small `Range` reads — say, fetching just
the read names, or just one row group — a smaller `--block-reads` makes those
fetches cheaper; for a write-once/read-sequentially archive leave it alone.

**Every group costs about 5 kB, whatever it holds**, nearly all of it in the names. That
is nothing at the default sizes, but very small groups are mostly that cost: 20,000 reads
of 150 bases (6.4 MB of FASTQ) came to 1.0 MB by default, 1.2 MB with `--block-reads
1000`, 2.5 MB with 100, and 110 MB with 1. `compress` writes what was asked for, and
warns after 10,000 groups if they average under 26 kB.

**Long reads are sized in bytes, not reads.** A long-read file holds so few
reads that the read count never binds; blocks are cut by a raw-sequence byte
budget instead. For Nanopore input that budget is **64 MiB**, by default and up to
`--level 8` (other platforms use the 256 MiB cap): on a 576 MB MinION file that is 5 blocks
instead of 2, which took full decode from flat-at-any-thread-count to 3.2×
faster at 8 threads, and `--fasta` from 4.6 s to 1.9 s, for +1.08% archive
size. `--level 9` keeps maximal 256 MiB blocks, since the last ~1% lives in the
sequence codec's per-block coverage.
To trade further in either direction pass `--block-reads`: with it the read
count alone governs the cut (e.g. `--block-reads 2000` on ~14 kb reads is
~28 MB groups — more parallelism at ~+3% size; a large N restores maximal
blocks at any level).

**By default, groups of short reads grow with the file**: each holds a sixth of the bases before
it, and at least 67 Mbase, until they are of full size. A group's quality decodes on one thread, so
the two or three groups that a file of 4 million reads had kept only as many threads busy. On three
files of 400 to 600 Mbase, 44 threads now decode 1.7 to 3.4× as fast and compress 1.3 to 2.0× as
fast, for 0.14% and 0.09% more size on two and 0.5% less on the third. `--level 9` keeps full-size
groups, as does `--block-reads 4194304`.

**`--order shuffle` cuts small files into more groups than `--level` says**: up to six, of
at least 67 Mbase each, since a group's quality decodes on one thread. On three files of 400 to
600 Mbase that made decoding 1.2 to 3.4× as fast on 44 threads, for 0.05 to 0.4% of size. An
explicit `--block-reads` is taken as given; `--block-reads 4194304` gives the smallest archive.

The per-group and per-stream byte offsets recorded in the footer are what make
this projection possible without reading whole blocks — see
[Container format → Column projection](../design/container.md#footer-index-info-and-random-access).
The reorder path (`--order any --no-rescue`) clusters globally and does not use this
sizing, so `--block-reads` is not used there, unless the input comes out smaller
without reordering.

## Discarding order and names

`--order shuffle` makes archives of short reads smaller than the default: by up to 40% for
single-end reads (2 to 32% on the five [benchmark sets](../benchmarks.md)) and 10 to 25% for pairs, on inputs of up to 22 million spots. It warns about what it gives up:

| | with `--order shuffle` |
| --- | --- |
| Sequence and quality | kept exactly |
| Mates, and the reads of a 10x spot | stay together, in their order (R1, R2, ...) |
| Order of the reads or spots | **discarded** |
| Names | **replaced by numbers**. Names that only count, as `@SRR1.1 1`, keep their form but land on other reads. All others become `1`, `2`, ...; the reads of a spot share a number |

Neither order nor names can be recovered. It keeps both, however,

- with `--keep-order`;
- for spots of several reads with `--no-rescue`, or of more than four reads, with a warning;
- for long reads, and for spots of several reads that overlap too little for the shared
  reference to pay. The warning appears all the same, as this shows only during
  compression; `fqxv info` on the archive says whether order was kept.

Compression took 1.0 to 1.3 times as long as the default on four of those sets, and 2.3 times on
22-base miRNA. A 30x human genome came to 8.82 GB against 10.02 GB, in about 22 minutes and 35 GB of memory for
either on 32 threads. On inputs of more than about 25 million spots reads are held back until the shared
reference is built, as by default, so nothing is written before that. The whole input is held only for
single-end reads that average less than 32 bases or do not overlap, which are clustered.

## Grouping long reads

Long reads that overlap are usually far apart in the file. The default finds them and
stores them in the same row group, which on ordinary-coverage PacBio HiFi makes the
archive much smaller. The original order is recorded and restored by `decompress`.
It is compared with the archive that would otherwise be written, and the smaller is
kept. `--fast` and `--level` skip this.

This needs the whole input before anything can be written, whether it comes from a
file or a pipe. Up to 2 GiB of FASTQ is held in memory, and more goes to a temporary
file about as large as the uncompressed FASTQ. If the system's temporary directory is
small or held in memory, point `--temp-dir` at a disk with room. With `--encrypt` the
temporary file is encrypted too.

Paired and single-cell input is not grouped.

## Lossy quality binning

Quality is lossless by default. `--quality-bin` maps each quality byte through a
fixed table before coding — an explicit, opt-in lossy transform that shrinks the
quality stream (usually the largest part of the archive). Sequence and read names
are never touched, and a binned read still aligns exactly where the original did.

| Mode | Levels | Calibrated for |
| --- | --- | --- |
| `lossless` | all | default; nothing is discarded |
| `bin8` | 8 | Illumina standard binning |
| `bin4` | 4 | Illumina documented 4-level (NovaSeq X / RTA4) |
| `bin2` | 2 | custom, most aggressive |
| `ont` | 4 | Oxford Nanopore (CoLoRd ONT cutpoints) |
| `hifi` | 5 | PacBio HiFi (CoLoRd HiFi cutpoints; Q93 kept exact) |

`--max-lossy` picks the coarsest table for the platform it detects: `bin2`, `ont` or
`hifi`. Long reads whose platform is unclear get `hifi`.

**Match the table to the platform.** The tables are not interchangeable: the
Illumina bins are absolute-Phred cutpoints that collapse HiFi's narrow high-Q
band into a single level, and `ont` applied to HiFi data folds the Q93
max-quality symbol into the 26+ bin, destroying its application meaning (measured
mean |Δ| 42.84, 99.4% of bases changed). `hifi` keeps Q93 as its own level. On
ONT data the `ont` and `hifi` tables are byte-identical, since ONT never reaches
Q93.

If a table other than `hifi` is used on input that holds Q93 (`~`), `compress`
warns that those values are lost, and suggests `--quality-bin hifi`. This covers
`--max-lossy` too, which can pick `ont` or `bin2` for such input, for instance
with `--platform nanopore`. It is a warning only: the archive is written and the
exit status does not change. `--quiet` hides it, and `--estimate`, which writes
nothing, does not give it.

On the `ecoli_ont` benchmark, `--quality-bin ont` cuts the quality stream from
157.7 MB to 43.7 MB (3.6×) — the whole archive, with `--fast`, from 3.08× to 7.33×, and by default from 3.14× to
7.72× — at mean |Δ| 3.35. Cutpoints should ultimately be
judged by downstream fidelity, not raw ratio — see
[Long-read support](../design/longread.md).

## Encryption

`--encrypt` seals the archive with a passphrase (ChaCha20-Poly1305, per-block
AEAD via Argon2id key derivation) — natively, inside the container's own
framing, rather than wrapping the file with a separate tool. An old `fqxv`
build refuses an encrypted archive cleanly (it recognizes the feature bit and
reports "upgrade fqxv") rather than misreading it.

The passphrase is resolved from, in order:

1. `--password-file <PATH>` — the file's raw bytes (a single trailing newline
   stripped); keep this file access-controlled, `fqxv` does not manage its
   permissions or lifecycle.
2. the `FQXV_PASSWORD` environment variable — scriptable/CI-friendly, but
   visible to other processes of the same user (e.g. via `/proc/<pid>/environ`
   on Linux).
3. an interactive hidden-terminal prompt, asked twice with confirmation (a
   typo here is unrecoverable, unlike a wrong guess at decode time, which just
   fails cleanly and can be retried) — the safest source against shell-history
   or process-inspection leakage, but needs a real terminal.

An empty passphrase is refused, whichever of these it comes from.

**There is no recovery without the passphrase.** Losing it means losing the
archive; there is no back door, and no CLI flag to reset or rotate it in
place. `fqxv info`/`fqxv verify` on an encrypted archive both work without a
password — `info` reports `encrypted: yes` and the total ciphertext size but
no per-stream breakdown (that can't be known without decrypting every block);
`verify` runs its usual checksum checks and, given the passphrase via
`--password-file`, additionally checks a footer-authentication tag that
catches an archive whose trailing blocks were silently dropped — see
[`fqxv verify`](verify.md#encryption).

The size and number of reads of each block stay visible, and so does the layout. More
than 2 GiB of long reads wait in a [temporary file](#grouping-long-reads) while they are
grouped. It is encrypted under a random key that is never written, so neither the file nor
what it leaves on the disk can be read. The memory of the process is not protected from
being swapped out. See [Encryption](../design/encryption.md#temporary-files) for details.

Not supported with `--order any`/`shuffle`. For short reads use the default,
which looks for the same redundancy and keeps the read order. Column-projection random
access (`fqxv.remote` in the Python bindings) is also not supported against an
encrypted archive: whole-block encryption means a single stream can't be
fetched or authenticated independently of the block that contains it, so
`fqxv.remote` falls back to fetching and decrypting the whole archive instead.
Full design and rationale: [Encryption](../design/encryption.md).

## Notes

- Input is plain or gzipped FASTQ. `compress` recognizes zstd, bzip2 and xz files and
  refuses them; decompress those on the way in:
  `zstd -dc reads.fastq.zst | fqxv compress - -o reads.fqxv`.
- Input that is not valid FASTQ or is cut short, and files with different numbers of reads,
  are errors that name the file, and where it can be told the read. No archive is written.
- Windows line endings are not kept: decompressing gives the same reads with Unix line
  endings. `compress` warns when an input starts with one.
- **Losslessness:** read name + description, sequence, and quality are preserved
  exactly. The `+` separator line is normalized to a bare `+`.
- **Grouping:** interleaving mates shrinks the archive — near-identical mate
  names collapse to matches, and a spot's related reads sit together for the
  sequence model.
