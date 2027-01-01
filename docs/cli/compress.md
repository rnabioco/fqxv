# fqxv compress

Compress one or more FASTQ files into a single `.fqxv` archive.

![fqxv compress demo](../images/compress.gif)

## Usage

```bash
fqxv compress <INPUTS>... [-o <OUTPUT>] [OPTIONS]
```

Give one input for single-end, two for paired-end, or three/four for single-cell
(R1/R2/I1[/I2]). The files are interleaved spot by spot into one archive, and
[`decompress --split`](decompress.md) writes them out again in the order you gave them. If
each file name has its own label before the extension (`R1`, `I1`, `2`), the split files get
the same labels.

## Arguments

| Argument | Description |
| --- | --- |
| `<INPUTS>...` | Input FASTQ file(s), plain or gzipped (gzip auto-detected). |

## Options

| Option | Description |
| --- | --- |
| `-o, --output <PATH>` | Output `.fqxv` path. Defaults to, in the current directory, the name of the first input with the FASTQ/gzip extension replaced by `.fqxv` (`reads.fastq.gz` → `reads.fqxv`). Mate files that differ only in `1`, `R2`, `I1` and the like lose that part too (`s_1.fastq.gz s_2.fastq.gz` → `s.fqxv`), as does a `001` left at the end. If `-o` names a directory, the archive goes there under that default name. Required when reading from stdin (`-`). An archive cannot be written to stdout, so `-o -` is refused. |
| `-f, --force` | Overwrite the output archive if it already exists. By default `compress` refuses to clobber an existing file and errors before doing any work. |
| `--verify` | After writing the archive, re-read and fully decode it to confirm it round-trips before reporting success. Recommended before you delete the source FASTQ. See [Verifying on write](#verifying-on-write). |
| `--rm-source` | Delete the input files, but only once the archive has been compared with them and flushed to disk. Implies `--verify`. See [Deleting the source](#deleting-the-source). |
| `--fast` | Compress quickly and in less memory, for a larger archive. Still lossless. The same as `--fast-level 5`. See [Choosing a mode](#choosing-a-mode). |
| `--lossy-quality` | A smaller archive, at the cost of quality detail: **changes the data**. Rounds quality scores to the coarsest table for the platform (2 levels for short reads, 4 for Nanopore, 5 for PacBio) and otherwise compresses as the default does, or as `--fast` does if that is given too. See [Choosing a mode](#choosing-a-mode). |
| `--lossy-quality=<TABLE>` | The same, with a named table (the `=` is required): `auto` (what the bare flag does), `bin8`, `bin4`, `bin2` (Illumina), `ont`, `hifi` (long read). See [Lossy quality binning](#lossy-quality-binning). |
| `--renumber` | A smaller short-read archive: **discards the original read order and all original names**, and numbers the reads instead, with a warning. See [Discarding order and names](#discarding-order-and-names). |
| `--estimate [<FORMAT>]` | Predict the archive size and compression ratio from a sample of the input, then exit **without writing anything**. Bare `--estimate` prints the human report; `--estimate tsv` prints a two-line table (`file`, `input_bytes`, `est_fqxv_bytes`, `ratio`). Conflicts with `--verify`. See [Estimating compression](#estimating-compression). |
| `--metadata <FILE>` | Store a JSON document of your own in the archive, compressed. `fqxv info` prints it. See [Source files and metadata](#source-files-and-metadata). |
| `--name-prefix <ID>` | With `--renumber`, name the reads `<ID>.1`, `<ID>.2`, …: a run accession or sample name. See [below](#discarding-order-and-names). |
| `--allow-mismatched-names` | Compress files given together even if their first reads are named differently. Without it they are refused, since they are then usually not mates: two samples matched by one glob, for instance. |
| `--threads <N>` | Worker threads (default 0 = all available cores). |

### Advanced options

| Option | Description |
| --- | --- |
| `-l, --fast-level <N>` | Effort 1–9 for `--fast` compression; implies `--fast`. Other values are refused. Higher levels give a smaller archive for more time and memory. `--fast` alone is level 5. |
| `--block-reads <N>` | Reads per block. Smaller blocks give finer random access and faster decompression on many threads, for a larger archive. Not used where reads are reordered together (spots of more than four reads), which warns, or where [grouping long reads](#grouping-long-reads) makes the archive smaller. See [Row-group sizing](#row-group-sizing). |
| `--reads-per-spot <N>` | Interleaving of a *single* input, in reads per spot (1 = single-end, 2 = paired as from `sracha get -Z`). Auto-detected from read names by default. Ignored with multiple inputs. |
| `--platform <NAME>` | Sequencing platform: `illumina`, `nanopore`, `pacbio`, `mgi`. Auto-detected from read names by default; pass it where the platform is not recognized. It is recorded in the archive, and also decides block sizes, the codecs used and the `--lossy-quality` table. |
| `--source-info <WHAT>` | What to record about the input files: `all` (default: names, sizes and checksums), `checksums` (no names) or `none`. See [Source files and metadata](#source-files-and-metadata). |
| `--temp-dir <DIR>` | Directory for temporary files (default: `$TMPDIR`, or the system temporary directory). Used only on more than 2 GiB of long reads, and not with `--fast` or `--fast-level`. |

### Encryption options

| Option | Description |
| --- | --- |
| `--encrypt` | Encrypt the archive with a passphrase (ChaCha20-Poly1305). Not supported together with `--renumber`. Spots of more than four reads are then not reordered, so those archives are larger. **There is no recovery without the passphrase.** See [Encryption](#encryption). |
| `--password-file <PATH>` | Read the passphrase from the contents of a file (a single trailing newline is stripped). Requires `--encrypt`. |

### Old option names

These still work, with a deprecation warning, but `--help` does not list them.

| Old | Now |
| --- | --- |
| `--max-lossy` | `--lossy-quality` |
| `--quality-bin <TABLE>` | `--lossy-quality=<TABLE>`. Lossless is the default, so there is no `lossless` table. |
| `--level <N>` | `--fast-level <N>` (`-l` is unchanged) |
| `--interleaved <N>` | `--reads-per-spot <N>` |
| `--order shuffle` | `--renumber` |
| `--order preserve` | leave it out: it is the default |
| `--order any`, `--keep-order`, `--no-rescue` | no replacement |
| `decompress --any-order` | `decompress --stored-order` |

## Choosing a mode

| | default | `--fast` | `--lossy-quality` |
| --- | --- | --- | --- |
| Names, order, sequence | kept exactly | kept exactly | kept exactly |
| Quality | kept exactly | kept exactly | rounded, cannot be recovered |
| Looks for redundancy across reads | yes | no | yes |
| Time and memory | most | least | as the default |

**The default** writes the smallest lossless archive. For short reads it builds a reference
from the reads themselves, and for long reads it [stores overlapping reads
together](#grouping-long-reads). A 30x human genome comes to 10.0 GB against 31.6 GB with
`--fast`, but takes 37.9 GB of memory and about 18 minutes on 32 threads, where `--fast`
takes 10.2 GB and under 5 minutes ([Benchmarks](../benchmarks.md#what-the-default-costs)).
Reads with more than four reads per spot are compressed by reordering them, which holds the
whole input in memory. Their order is restored.

**Use `--fast`** on smaller machines, when time is short, or when you need fast decompression
or random access. Reading sequence from the middle of a default short-read archive first
decodes everything before it that it depends on, and default PacBio archives have few blocks
to decode in parallel.

**Long reads need up to a few gigabytes of memory per thread.** On Linux, `fqxv` works on
fewer blocks at once if the machine or the Slurm job has less than that free. This is slower
and gives the same archive. Lower `--threads` to use less memory.

**Nanopore.** `--fast-level 9` gives an archive 0.5 to 0.8% smaller than the default, and
decompresses its qualities on one thread per block: three to four times as long on 16
threads. Both code the sequence with a method that is [slow to
decompress](../design/longread.md#the-k-mer-graph-coder). On three *E. coli* runs it made the
default archive 5 to 8% smaller. A 0.6 GB run takes 55 s to decompress on 16 threads, against
19 s with `--fast`, which does not use it. Where that method
is used alone, a block of 1.35 Gbase takes 12 GB to compress and 7 GB to decompress,
whatever the number of threads.

`--renumber` makes short-read archives [smaller still](#discarding-order-and-names) by
discarding their order and names.

!!! warning "Older releases cannot read most new archives"

    Upgrade everywhere your archives will be read. See [which archives older releases can
    read](#reading-archives-with-fqxv-08).

!!! warning "`--max` is deprecated"

    Maximum lossless compression used to need `--max`. It is now the default, and
    `--max` still works, still lossless, with a warning. It does not mean
    `--lossy-quality`.

### Reading archives with fqxv 0.8

This release reads every archive that older releases wrote. Older releases refuse many of
the archives that this release writes, with an "upgrade fqxv" error and before writing any
output.

For fqxv 0.8 and older:

| Reads | Mode | fqxv 0.8 |
| --- | --- | --- |
| Long (Nanopore, PacBio) | any | refuses |
| Short | default, `--lossy-quality` or `--renumber` | refuses, with few exceptions |
| Short, names with flowcell coordinates or sample indexes, as most Illumina and Element runs have | `--fast`, `--fast-level` | mostly refuses |
| Short, other names, such as those of MGI and of `fasterq-dump` (`@SRR1.1 1`) | `--fast`, `--fast-level` | reads |

With `--fast` and `--fast-level` it depends on the read names. A small file, or one whose names
gain little from the newer coding, stays readable.

fqxv 0.9 reads what 0.8 does and more, but refuses

- archives of reads with UUIDs or long lists of numbers in their names, as most Nanopore
  reads have;
- most default archives of short reads with binned qualities (at most four values, as from
  NovaSeq). `--fast` avoids that.

fqxv 0.10 refuses Nanopore archives, except those written with `--fast`.

No option of `compress` keeps to what an older release can read, and `info` does not show
it. Before you send an archive to someone who cannot upgrade, run `fqxv verify` on it with
their version.

## Source files and metadata

Every archive records, for each input file:

- its name, without the folder it was in;
- if it is gzipped, the size and MD5 of the file as it was given, which is what
  `md5sum reads.fastq.gz` prints;
- the size and XXH3-128 hash of the FASTQ text, which is what `xxh128sum` prints for the
  decompressed file. [`verify --source`](verify.md#checking-against-the-source) decodes the archive and compares.

No MD5 is kept of the FASTQ text itself. To get one, run
`fqxv decompress reads.fqxv -Z | md5sum`, or `--split` for more than one file.

Standard input has no name and is recorded without one.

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
fqxv compress reads.fastq -o reads.fqxv --lossy-quality=bin8

# lossy quality on long reads (match the table to the platform)
fqxv compress ont_reads.fastq -o ont_reads.fqxv --lossy-quality=ont
fqxv compress hifi_reads.fastq -o hifi_reads.fqxv --lossy-quality=hifi

# smaller blocks, for finer remote and parallel access
fqxv compress reads.fastq.gz -o reads.fqxv --block-reads 65536

# quickly and in less memory, for a larger archive
fqxv compress reads.fastq.gz --fast

# smallest archive, discarding quality detail
fqxv compress reads.fastq.gz --lossy-quality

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

The third line describes the archive, and names whatever differs from the default:

| Text | Meaning |
| --- | --- |
| `unknown platform` | The platform could not be told from the reads; give it with `--platform`. |
| `Oxford Nanopore (set)` | The platform was given with `--platform`. |
| `LOSSY quality (2 levels)` | Quality scores were rounded (`--lossy-quality`). |
| `lossless sequence and quality · order and names discarded` | `--renumber` [took effect](#discarding-order-and-names). |
| `read order not kept` | The order of the reads was given up (the deprecated `--order any`). |
| `encrypted` | The archive needs its passphrase. |

Sizes are decimal (1 MB is 1,000,000 bytes), here and in every other command. The size and
speed on the left are of the input as it was read, compressed or not, from a file or a pipe. `-v` adds a line with the
number of blocks and threads, and which of the optional methods were used. `-q` leaves the summary out.

## Verifying on write

`--verify` decodes the whole archive after writing it, checks every checksum and the number
of reads, and only then reports success:

```bash
fqxv compress reads.fastq.gz --verify
```

This catches an error in compression or in memory, which the checksums in the archive cannot
show by themselves. Run it before you delete the source FASTQ, or use
[`--rm-source`](#deleting-the-source) to do both. It adds the time of a decompression.

On failure the command exits non-zero and nothing appears at the output path. What was
written is kept beside it as `.<name>.<pid>.partial`. To check a stored archive for damage
later, use [`fqxv verify`](verify.md).

## Deleting the source

`--rm-source` replaces "compress, check, delete" with one command:

```bash
fqxv compress sample_R1.fastq.gz sample_R2.fastq.gz -o sample.fqxv --rm-source
```

The inputs are deleted at the very end, after each of these has succeeded:

1. The checksums of the archive hold, and it decodes to exactly the records of the inputs,
   which are read again and compared byte for byte. This checks more than `--verify`, which
   does not read the source again.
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
- `--lossy-quality` and `--renumber`;
- files with Windows line endings, which archives do not keep.

It works with `--encrypt`: the passphrase is then the only way back to the reads. Data
flushed to a disk can still be lost with that disk, so this is no substitute for a second
copy. A filesystem that cannot flush a directory makes the command fail and keep the
inputs.

## Estimating compression

`--estimate` predicts the size of the archive that the same command would write, without
writing one. It works with the default mode and with `--fast`, `--fast-level` and
`--lossy-quality`:

```text
2 FASTQ files (422.41 MB total)  →  estimated fqxv ~141.03 MB  (67% smaller, ~3.00x)
    SRR2584863_1.fastq.gz          208.06 MB
    SRR2584863_2.fastq.gz          214.35 MB

Estimated from the first 1,118,482 reads:
  stream      compressed     share   rate
  names         4.26 MB     3.0%   10.98 bits/read
  sequence     14.77 MB    10.5%   0.254 bits/base
  quality     121.94 MB    86.5%   2.094 bits/base
  vs uncompressed FASTQ (~1.17 GB):  ~8.30x
```

The first line compares the estimate with the input as it is on disk. The table shows the
names, sequence and quality of the whole archive, and the last line compares it with the
uncompressed FASTQ.

For scripts, `--estimate tsv` prints a header line and one row:

```text
file	input_bytes	est_fqxv_bytes	ratio
reads.fastq.gz	62898962	39405273	1.5962
```

A spinner on stderr shows that it is working, where stderr is a terminal and without
`--quiet`. It compresses the first reads of the input, about a million short reads or 96 million bases
of long ones, with your options. It then reads further, without compressing, to work out
how much the reads of the whole file repeat each other, which decides how small the
sequence gets. That takes seconds to a minute and up to about 8 GB of memory, against
minutes or hours for a large file. An input small enough to be compressed whole gets its
exact size, but for a few hundred bytes about the source files.

Measured against the archive written, for short reads from *E. coli*, yeast, Arabidopsis
and human, and for Nanopore and HiFi runs:

| Input | Default mode | `--fast` |
| --- | --- | --- |
| Short reads | within 9% (12% with `--lossy-quality`), except as below | within 5% |
| Long reads | within 12% | within 12% |

Where it is off:

- A deep file of which much is not found on the reference, as with a 14x Arabidopsis
  NovaSeq X run, comes out larger than estimated: by 28% there.
- The reads estimated from are the first in the file. If they are better or worse than the
  rest, so is the estimate.
- Where all reads are reordered together (spots of more than
  four reads), the archive may be smaller, and the report says so.
- Standard input that is too long to be read through has no known length, so the figures
  are those of the reads compressed.

## Row-group sizing

An archive is a series of independently compressed blocks, also called row groups. A block is
what can be decompressed in parallel or fetched by itself, for instance just the read names
of one block from object storage.

You rarely need to set the size. `--block-reads <N>` sets the number of reads in each block.
Smaller blocks suit clients that fetch small ranges; larger blocks compress better. Every
block costs about 5 kB whatever it holds, so very small blocks make a much larger archive:
20,000 reads of 150 bases (6.4 MB of FASTQ) came to 1.0 MB by default, 1.2 MB with
`--block-reads 1000`, 2.5 MB with 100, and 110 MB with 1. `compress` warns after 10,000
blocks if they average under 26 kB.

Long-read blocks are cut by the number of bases (64 MiB for Nanopore, up to 256 MiB
otherwise), unless you give `--block-reads`. Nanopore reads that cover a genome many times
go in blocks of up to 1 GiB of bases instead, and a file of up to 1.5 GiB is one block,
which is compressed and decompressed on up to 32 threads. The details are in [Container
format](../design/container.md#row-group-sizing-short-and-long-reads).

## Discarding order and names

`--renumber` makes short-read archives smaller than the default: by up to 40% for
single-end reads (2 to 32% on the six short-read [benchmark sets](../benchmarks.md)) and 10 to 25% for
pairs, on inputs of up to 22 million spots. It warns about what it gives up:

| | with `--renumber` |
| --- | --- |
| Sequence and quality | kept exactly |
| Mates, and the reads of a 10x spot | stay together, in their order (R1, R2, ...) |
| Order of the reads or spots | **discarded** |
| Names | **replaced by numbers**. Names that only count, as `@SRR1.1 1`, keep their form but land on other reads. All others become `1`, `2`, ...; the reads of a spot share a number and are told apart as `1/1`, `1/2`. Where every name starts with the same SRA accession, the number follows it: `SRR123.1/1`. `--name-prefix ID` names the reads `ID.1/1` instead. The numbers count the new order, so `SRR123.1` is not the read SRA calls that |

Neither order nor names can be recovered. Both are kept, however,

- for spots of more than four reads, with a warning;
- for long reads, and for spots of several reads that overlap very little. The warning
  appears all the same; `fqxv info` on the archive says whether order was kept.

Compression took 1.0 to 1.3 times as long as the default on five of those sets, and 2.8
times on 22-base miRNA. A 30x human genome came to 8.77 GB against 9.97 GB, in 23 min 2 s
and 39.3 GB of memory on 32 threads.

## Grouping long reads

Long reads that overlap are usually far apart in the file. The default stores them together,
which makes PacBio HiFi archives at ordinary coverage much smaller. The original order is
recorded, and `decompress` restores it. If grouping does not make the archive smaller, it is
not used. `--fast` and `--fast-level` skip it.

Grouping needs the whole input before anything can be written, from a file or a pipe. Up to
2 GiB of FASTQ is held in memory, and more goes to a temporary file about as large as the
uncompressed FASTQ. If the system temporary directory is small or held in memory, point
`--temp-dir` at a disk with room. With `--encrypt` the temporary file is encrypted too.

Paired and single-cell input is not grouped.

## Lossy quality binning

Quality scores are kept exactly by default. `--lossy-quality` rounds them to a few levels,
which shrinks the quality part of the archive, usually the largest one. Sequence and read
names are not touched.

| Table | Levels | For |
| --- | --- | --- |
| `bin8` | 8 | Illumina standard binning |
| `bin4` | 4 | Illumina 4-level (NovaSeq X / RTA4) |
| `bin2` | 2 | Illumina, most aggressive |
| `ont` | 4 | Oxford Nanopore (CoLoRd cutpoints) |
| `hifi` | 5 | PacBio HiFi (CoLoRd cutpoints; Q93 kept exact) |

`--lossy-quality` alone (or `=auto`) picks the coarsest table for the platform it detects, or
that `--platform` gives: `bin2`, `ont` or `hifi`. Long reads whose platform is unclear get
`hifi`. `--lossy-quality=<TABLE>` names the table. It combines with `--fast` and `--fast-level`.

**Use the table for your platform.** The Illumina tables collapse the narrow high-quality
range of HiFi into one level, and `ont` on HiFi data folds Q93 into the top bin, which
changed 99.4% of bases by a mean of 42.84 Phred when measured. `compress` warns if a table
other than `hifi` is used on input that holds Q93 (`~`). On Nanopore data, which does not
reach Q93, `ont` and `hifi` give the same result.

On the `ecoli_ont` benchmark, `--lossy-quality=ont` took the default archive from 3.41× to
9.45× (and `--fast` from 3.08× to 7.33×), at a mean error of 3.35 Phred. See
[Benchmarks](../benchmarks.md#lossy-quality) for other data. Whether rounded qualities are
good enough depends on your analysis.

## Encryption

`--encrypt` encrypts the archive with a passphrase (ChaCha20-Poly1305, with the key derived
by Argon2id). The passphrase comes from the first of:

1. `--password-file <PATH>`: the contents of the file, less one trailing newline. Restrict
   access to this file yourself.
2. the `FQXV_PASSWORD` environment variable, which other processes of your user can see.
3. a hidden prompt on a terminal, asked twice.

An empty passphrase is refused.

**There is no recovery without the passphrase.** Losing it means losing the archive, and it
cannot be changed in place.

Without the passphrase, `fqxv info` and `fqxv verify` still work. `info` reports
`encrypted: yes` and the total encrypted size, but not the sizes of names, sequence and
quality. The size and number of reads of each block, and the layout, stay visible. With the
passphrase, `verify` also detects blocks cut from the end of the archive (see [`fqxv
verify`](verify.md#encryption)).

`--encrypt` cannot be combined with `--renumber`. Temporary files are
encrypted, but the memory of the process is not protected from being swapped to disk. Column
access over HTTP (`fqxv.remote` in Python) does not work on an encrypted archive, so the
whole archive is fetched. See the [design of encryption](../design/encryption.md) for what it
does and does not protect.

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
- Compressing mates into one archive makes it smaller than two separate archives.
