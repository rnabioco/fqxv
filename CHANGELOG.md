# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

The on-disk `.fqxv` format is **stable at 1.0**. That version is independent of the
release versions below — the format is at 1.0 while the crates are still 0.x, and
the two numbers move separately. Format 1.0 starts with v0.3.0; archives from the
earlier v0.1.0 and v0.2.0 cannot be read by later releases. Archives written by any
format-1.x writer remain
readable by later releases: a reader accepts its own format major version and
tolerates newer minors, skips additions it can safely ignore (a non-critical header
extension record), and refuses the ones it cannot — a required-feature bit or a
per-block codec method it does not know — with an "upgrade fqxv" error rather than
misreading. Compatibility fails loudly, never silently. A format major bump would
be announced as a breaking change; see the
[evolution policy](docs/design/container.md#versioning-and-evolution-policy).

<!-- towncrier release notes start -->

## [0.14.0] - 2027-01-01

### Added
- **`decompress --recover` recovers encrypted archives whose index at the end is lost** (#523), such as truncated ones. A wrong passphrase fails and writes nothing.
- **A damaged header no longer loses the archive** (#524). Archives carry a second copy of
  the header near their end, which `decompress --recover` reads when the header at the start
  is damaged. It adds the header plus 16 bytes: 44 bytes for a default single-end archive,
  and about 120 for a paired, encrypted one with a quality table. Earlier releases read
  such archives as before. Archives in the clustered layout of `--renumber` have no copy.

### Fixed
- **`decompress` fails on archives with missing or repeated blocks** (#521). A stream cut at a block boundary, or with a block removed or repeated, decoded with exit status 0. Decoding now requires the terminator and checks the footer's block and read counts against what was decoded, and an encrypted archive's footer tag. Data appended after the footer, such as a second concatenated archive, is now an error too. Reads may already have been written when the error is reported, so check the exit status.
- **`decompress --recover` goes on without a damaged long-read reference** (#522). Blocks that do not need it are written, and the others are counted as lost.
- **Reading the index of an encrypted archive from its tail says that it is encrypted** (#526). `Index::from_suffix`, and so `fqxv.parse_index_suffix` and `fqxv.remote`, reported a malformed footer; they now give the same error as `Index::read`.
- Decompressing an encrypted archive now limits the long-read blocks in flight by the memory available, as for a plain one. It could run out of memory where the plain archive decoded.

### Performance
- **Compression of long reads takes less memory** (#517). Nanopore reads that are not
  grouped are coded from the temporary file instead of being read back whole (unless
  encrypted), and the input checksum thread holds a few MiB of input instead of as much as
  gigabytes. Archives are unchanged.
- **Archives of variable-length reads are smaller.** Read lengths were stored raw, often twice.
  Where the first reads show that it pays, they are now entropy-coded, and the quality stream
  leaves them to the sequence stream: about 14% smaller on small RNA, 2 to 3% on trimmed MiSeq
  and PacBio amplicons, 1% on PacBio Revio WGS, and unchanged where reads have one length or are
  very long. Such archives set the new `CODED_LENS` feature bit, so earlier releases cannot read them;
  old archives read as before. Reading only the qualities of one now decodes the sequence too
  (#527).
- **Less allocation in long-read compression**. Alignment and minimizer buffers are now reused per
  thread, and one-base gaps skip the DP. On a Revio HiFi run, a musl build compressed about twice
  as fast; glibc builds changed little. Archives are byte-identical.
- **The Linux release binaries are faster on many threads.** The static musl builds of the
  `fqxv` command now use mimalloc, because musl's allocator takes one lock for all threads. At
  32 threads, compressing PacBio Revio HiFi reads at the default level took 105 s instead of
  289 s, and paired Illumina reads 30 s instead of 47 s. They can also use more memory, most
  on decompression: up to 10 GB instead of 4 GB on the HiFi reads at 8 threads. Archives are
  byte-identical. glibc, macOS and Windows builds, the library and the Python package are
  unchanged.

## [0.13.1] - 2027-01-01

### Changed
- **Messages are at the right level and no longer point to hidden options** (#519). Lossy
  quality is now a `warning:`, also when the table is named. A deprecated option that does
  nothing gives one warning, not two. `--quiet` silences the notice of a repaired archive
  under `--recover`, but not what could not be recovered. Errors start with `error:`.

## [0.13.0] - 2027-01-01

### Changed
- **`compress` and `decompress` options are named for what they do** (#516). `--renumber`
  (was `--order shuffle`) discards read order and names. `--lossy-quality[=TABLE]` (was
  `--max-lossy` and `--quality-bin`) rounds quality scores, and now works with `--fast`.
  `--fast-level` (was `--level`), `--reads-per-spot` (was `--interleaved`) and
  `decompress --stored-order` (was `--any-order`). The old spellings still work but are hidden
  and warn, as do `--order`, `--keep-order` and `--no-rescue`.

### Fixed
- **The time left on a progress bar no longer reads as years** after a pause in reading the
  input. It is now worked out from the average speed since the start.

## [0.12.0] - 2026-12-31

### Changed
- **Mate files get one archive name** (#502). Without `-o`, the archive is named for what they share:
  `s_1.fastq.gz s_2.fastq.gz` gives `s.fqxv`, not `s_1.fqxv`. Scripts that expect the
  old name need updating or `-o`.

  The default archive is now written to the current directory, not next to the input,
  and `-o <directory>` writes it into that directory instead of refusing it as an
  existing file.
- **Files that are not mates are refused** (#504). `compress` now stops when the first reads of the
  files given together have different names, as when one glob matches two samples.
  `--allow-mismatched-names` compresses them anyway.

  **`decompress` needs no destination** (#504). Without `-o`, `--split` or `-Z` it writes to the
  current directory under the archive's name: `s.fqxv` gives `s_1.fastq.gz` and
  `s_2.fastq.gz`, or `s.fastq.gz` for single-end reads.
- **Renumbered names can say where they came from** (#508). With `--order shuffle`, `--name-prefix ID`
  names the reads `ID.1`, `ID.2`, …; without it, an SRA accession that every name starts with
  is used. The reads of a pair or spot are told apart with `/1`, `/2`. Only new archives are
  affected.
- **Progress bars look like `sracha`'s** (#510). A bar is labelled with the command and file, shows
  the time elapsed and left, and adds the read rate while decompressing. Terminals narrower
  than 136 columns get a compact line that does not wrap.
- **`verify` says when it did not check something** (#511). A skipped check reads `skipped` in the table
  and in `--tsv`, not `ok`, and `--json` marks it. A file that is not named `.fqxv` and is not an
  archive, such as a FASTQ given by mistake, is `NOT CHECKED` rather than `CORRUPT`.
- **`compress --estimate` predicts the archive that the same options would write** (#512).
  It modelled only `--fast`, so for the default mode, far smaller, it said up to almost three
  times too much. It now compresses the first reads with your options and projects the whole
  archive from them, looking further into the input to tell how much more the reads of the
  whole file repeat each other. It takes seconds to a minute and a few GB of memory rather
  than about a second.

  `fqxv.estimate()` in Python is now the same estimate. With no `level` it predicts the
  command's default mode, where it used to mean `--fast` (`level=5`). Its byte counts are for
  the whole input rather than the sample, mates are interleaved rather than summed, and
  `sample_reads` defaults to `None`.

  While it works, the command shows a spinner and `estimate()` the time taken
  (`progress=`), on a terminal. Ctrl-C now interrupts `estimate()` in Python at once.

### Fixed
- **Smaller CLI annoyances** (#505). `decompress -o` and `--split` accept a directory. An
  `--estimate` larger than its input says so instead of showing a negative saving. A
  destination that cannot be written is reported before `decompressing…`. Errors are one
  line, and a directory given to `compress` is named as one.
- **Progress no longer runs into reads shown on the terminal** (#509). `decompress -Z` draws no
  progress when its stdout is a pipe or a terminal, where `| head` or `| less` would share
  the screen with it. The summary still prints, and `-Z > file` keeps the progress bar.

## [0.11.0] - 2026-12-31

### Added
- **Warning when a lossy table discards Q93.** `compress` now warns if the input holds
  Q93 (`~`), a marker in PacBio HiFi data, and the quality table (`ont`, `bin8`, `bin4` or
  `bin2`) folds it into a lower value. `--quality-bin hifi` keeps it.

### Changed
- **Nanopore archives are 2 to 6% smaller, and slower to decompress** (#486). By default and at `--level 9`,
  Nanopore sequence is coded with a k-mer graph of all earlier reads, which takes 25 to 40% off it.
  Decompressing a default archive takes 1.8 to 3.5 times as long (57 s against 17 s for a 0.6 GB
  run on 16 threads). `--fast` is unchanged. fqxv 0.10 cannot read these archives and asks for
  an upgrade; those of older releases are read as before.
- **Nanopore archives are another 0.4 to 2.4% smaller, and written twice as fast.** The k-mer
  graph coder of #486 now codes a block on up to 32 threads, in lanes whose bytes do not depend
  on the thread count. Where it is far ahead of the other codecs on the first reads, and lanes
  cost little there (#490: on amplicons they cost 2 to 10% of the sequence, so those are coded
  as before), a file is coded by it alone, in blocks of up to 1 GiB of bases, or one block for a
  file of up to 1.5 GiB. Its constants were tuned again as well. On three E. coli runs the sequence is 3 to 28%
  smaller than in #486 (21.6 MB instead of 29.8 MB for 1.35 Gbase), compression takes 39 to 124 s
  instead of 91 to 256 s on 16 threads, and decompression the same or up to 15% less.
  `--level 9` archives are 1.1 to 1.6% smaller; at that level a 300 Mbase file decompresses
  in 60% of the time, but the 1.35 Gbase file, now one block with one quality stream, takes
  2.7 times as long. Such a block is held in memory whole: the 1.35 Gbase file takes 12 GB to
  compress and 6.7 GB to decompress by default, on any number of threads.
- **Short reads that run into an adapter take less space** (#492). By default, the adapter and
  what else follows a short insert is now coded by a template learned from the reads and stored in
  the archive, and only the insert is placed on the shared reference. Nothing is trimmed, and
  no option is needed. Paired archives of four Illumina runs were 3 to 18% smaller, and two of single reads 1.5 and 9%. Where such reads
  are found, the first 24 million spots are coded both ways and the smaller is kept, so
  compressing those runs took 31 to 72% longer. Other files give the same bytes as before.
  fqxv 0.10 cannot read the new archives and asks for an upgrade.

### Fixed
- **A small damaged or hostile archive no longer keeps the reader busy for long** (#496).
  One wrong read length could claim gigabases that the block does not hold, and the sequence and
  quality decoders then made them up: a file of 77 kB took 44 seconds and 2.3 GB. They now stop
  where a stream's bytes end and report the block as damaged. Every valid archive reads as before.

## [0.10.0] - 2026-12-30

### Changed
- **Long reads are not slowed by the copy limit on small-memory machines** (#304). The
  copies of the quality model may now take half of a memory budget, not a quarter, up to
  the same limit as without one. Archives are unchanged.
- **Smaller archives of Nanopore reads** (#419). UUIDs in read names are stored as 16 bytes, or
    next to nothing if they were seen before, and long lists of numbers, such as move tables, are
    coded in streams of their own. Files of 125-base RNA reads came out 39% smaller, tRNA reads with a run
    id in the name 24%, and those with move tables 52% and 55%. cDNA reads of 2 kb with Dorado tags gained 12%, and
    reads of 3.7 kb with only a UUID 5%.
    Compression of these files takes no longer than before.
    An archive that uses this sets a new feature bit (`NAME_UNITS`), so fqxv 0.9 and earlier ask for an
    upgrade. Names without UUIDs or lists are coded as before, and every older archive still
    decodes. In the library, `Params::name_units` set to `Some(false)` turns it off.
- **A summary that says what the archive holds** (#466). `compress` now names the platform and
  whether the archive is lossless, and points out whatever differs from the default: a platform that was given or could
  not be told, rounded quality, discarded order or names, encryption. The block count moved to `-v`, together with the
  shared reference, read grouping, quality table and threads. `decompress` adds a note if its output
  differs from the original reads.
- **Errors that name the file and say what to do** (#466). Input that is not FASTQ is reported with the file and the number
  of the read, files with different numbers of reads with the one that ends first, and gzipped input that is cut short or damaged as such.
  `compress` recognizes archives and zstd, bzip2 and xz files. For a damaged archive `decompress` suggests `--recover`, and for an
  encrypted one it names `--password-file` and `FQXV_PASSWORD`. `--level` must be 1 to 9; other values used to be
  taken as the nearest. A missing input, and `--no-gzip` or `--mate-style` without `--split`, are usage errors with exit
  status 2. The library has new error variants for these: `InvalidFastq`, `Input`, `UnequalInputs` and
  `PartialSpot`.
- **Tidier logs, help and progress** (#466). Warnings read `warning: …` everywhere, and redirected logs have no
  color codes. Help is wrapped at the width of the terminal, up to 100 columns, with the global options in a section of their own. `info` lists what the
  archive holds before how it is coded. The progress bar says when all input is read and coding goes on,
  and `verify` and `info --stats` show that they are working.

### Fixed
- **A damaged header could make the memory estimate allocate about 1 GiB** (#407). Before
  decoding a long-read block, fqxv reads from its quality header how much memory it needs.
  That step built the array of read lengths the header declares, which a few bytes can put
  at about 268 million reads. It now adds the lengths up without building the array.
- `--rm-source` help now says what its comparison ignores: text after the `+` of a separator line, and a missing final newline.
- **Reported size of a reordered archive** (#437). The compressed size reported for the
  whole-file reorder layout (`--order any`/`shuffle`) left out the name-template frame;
  it now equals the number of bytes written. Archive bytes are unchanged.
- **Output size after decompressing a reordered archive** (#439). Decompressing the
  whole-file reorder layout (`--order any`/`shuffle`) to one output reported 0 bytes
  written, so the summary left out the output size and speed. It now reports the bytes
  written, as every other layout and the split output already did.
- **CLI reports that were wrong or missing** (#466).

  - `decompress --recover` warns when the end of the archive is missing, and fails, without
    writing an output file, when no reads could be recovered.
  - `info` says when an archive is incomplete: an `INCOMPLETE` row, `"complete": false` in
    `--json`, a warning with `--tsv`.
  - `verify` says `NOT CHECKED` instead of `CORRUPT` when only the passphrase is wrong or
    missing, and `--json` has a `verdict`. The exit status is still 1.
  - One unreadable file no longer stops an `info` or `verify` batch. Errors name the file,
    and the exit status is 1.
  - `compress` warns that Windows line endings are not kept.
  - `compress -o -` is an error instead of writing a file named `-`.
  - A reader of stdout that stops early (`| head`) ends the run quietly with status 141
    instead of a panic or an error.
  - `SIGTERM` and `SIGHUP` remove unfinished output files, as Ctrl-C does, and exit with 130.
- **Illumina reads named `/3` or `/4`** (#439). A file whose read names all end in `/3`
  or `/4`, such as an index read of a four-file run, was recorded with an unknown platform,
  while the same names ending in `/1` or `/2` were recorded as Illumina. All four suffixes
  are now recognised. For short reads only the platform tag and the header checksum change.
  Reads longer than 500 bases with such names are now coded as Illumina, as `/1` and `/2`
  already were, instead of having their platform guessed from their qualities.
- **One definition of MB, and correct speed for piped input** (#466). `info` and `--estimate` called
  1,048,576 bytes a MB and the summaries 1,000,000; all sizes are decimal now, and summaries no longer repeat them
  in MiB. This changes `file_size_human` in `info --json`; every byte count is as before. The speed of compressing standard
  input was measured against the archive, and the ratio left out. Both now use the bytes read.
  An archive larger than its input is reported as `5458.0% larger` and not as `-5458.0% saved`.

### Performance
- **Long reads take less memory, and the copies of the quality model no longer grow with
  the thread count** (#304). The copies that parallel segments code on come out of one
  allowance for all threads, 16 GiB unless the machine or a memory budget allows less.
  PacBio reads with unbinned qualities are also coded faster and in less memory, as their
  grouped and ungrouped archives are now written one after the other. Archives are byte
  for byte the same.
- **Short reads with binned qualities take less space by default** (#382). Where qualities
  are coded from a table, the table now also goes by where a read differs from the shared
  reference, if that is smaller. Archives are 0.02 to 1.9% smaller on four sets, most on
  an RNA-seq and a yeast run. Compression takes 8 to 15% longer and decompression no
  longer. Such archives set a new feature bit, at which 0.9.0 and earlier ask for an
  upgrade; `--order any` and `--order shuffle` are unchanged. In Python,
  `SequenceReader.qualities` and `SequenceReader.sequences_and_qualities` read these
  qualities one block at a time.
- **10x-style pairs compress better** (#418). Where one read of a spot is under 32 bases
  on average and another is not, as with a barcode and UMI read beside cDNA, the short
  read is now stored as it is instead of being placed in and added to the shared
  reference. The format does not change, and 0.9.0 reads the new archives.
- **Faster default compression of short reads** (#422). The read-name encoder now reuses
  its buffers instead of allocating for every name, so threads no longer wait on each
  other for memory. Archives are byte for byte the same.
- **Gzipped output is compressed on all threads.** `decompress` to a `.gz` file (including
  `--split`) used a single compression thread whatever `--threads` said. The files written
  are byte for byte the same.
- **Long reads compress faster by default** (#428). The grouped archive and the ungrouped one it
  is compared with are now coded at the same time on the same threads, when the machine
  has memory for both. The archive written is byte for byte the same.
- **Faster default compression of short reads** (#430). What a chunk adds to the shared
  reference and the bases it stores as they are, are now coded at the same time, and so are
  the two models tried on small parts of either. About 5% less time at 16 threads, for the
  same bytes.
- **Default compression of short reads takes up to a quarter less time** (#431). Building the
  shared reference no longer waits for names and qualities to be coded, and a block coded
  without the reference, to compare, is given up early where the reference is likely to do
  better. At 16 threads a GAIIx run takes 15.2 s instead of 20.6 s and a NovaSeq run 22.1 s
  instead of 30.2 s, together with #430. The archive written is byte for byte the same.
- `fqxv info --stats` counts each block's bases and qualities on the thread that decodes
  it, instead of counting the whole output on one thread. Its output is unchanged.
- **Faster decoding of long reads stored against a consensus** (#439). These blocks now decode their sequences in 25 to 40% less time, because each read is rebuilt directly from its edit stream instead of through a list of edits. Archives are unchanged.
- **Faster decompression of archives coded block by block**, such as those written
  with `--fast` or `--level`. The thread that takes up a block now decodes its
  sequence itself, so a finished block is no longer held back behind another one.
  About 10% less wall time at 8 and 16 threads on two short-read sets; no change to
  the archive or the output.
- **Faster decompression of short reads.** The line count behind the progress display
  uses `memchr`, and the AVX2 quality decoders also use BMI1, BMI2, LZCNT and POPCNT
  where the CPU has them. At 16 threads on one Xeon node, decompression took 8 to 11%
  less wall time on NovaSeq, 14 to 18% less on HiSeq and 3% less on Nanopore. Archives
  and output are unchanged.
- **Long reads with many quality levels take less memory, and use up to 32 threads**
  (#304). The quality model now stores most of a context's counters only once the context
  occurs, so the copies that parallel segments work on are much smaller, and the allowance
  for them no longer holds back 17 to 32 threads. On a Nanopore run at 32 threads,
  decompression peaks at 7.7 GB, where 0.9.0 took 16.7. Archives are byte for byte the same.
- **Nanopore sequence decodes about 1% faster** (#471). A piece of a read coded against an
  earlier one now takes only the part of that read it can use, not all of it.
- **PacBio archives decompress faster by default** (#429). The default now codes PacBio
  quality in segments that decode in parallel, as `--fast` and Nanopore already did.
  Archives are slightly larger (+0.03% on a Revio set); `--level 9` keeps the old,
  smaller layout. Releases from 0.9.0 read the new archives, and older ones ask for an
  upgrade, as they do for every long-read archive 0.9.0 writes.

### Security
- **A few bytes could make the quality decoder take seconds and 1 GB of memory** (#407).
  A stream of a dozen bytes could declare about 268 million empty reads, which cost no
  quality and so passed the output bound. `fqxv_fqzcomp::decode_seq_bounded` now also
  limits the read count: at most `max_quals` reads, or 2^20 if that is more. The
  container's bound is far above that, so no archive is affected.
- **A crafted reordered archive could crash the decoder** (#439). An archive marked as
  keeping the read order that also carried a name template has no stored names, and
  decompressing, splitting or verifying it aborted the process; reading only some
  streams could return empty names. Every decoder now refuses it with an error. No
  version of fqxv writes such an archive.
- **A crafted read count could exhaust memory when no stream was decoded** (#462). Reading
  an archive with no stream selected, or only the names of an `--order shuffle` archive that
  makes them from a template, trusted the read count it states: a 39 KB file could ask for
  308 GB, or deliver billions of empty reads. The count is now checked against the archive's
  names stream or, in a reordered archive, the size of the bitmap that has a bit for each
  read. Full decoding was not affected.
- **Crafted counts in an archive could crash or stall a reader** (#463). An audit of the
  counts and lengths that decoding takes from an archive found these, all fixed:
  a contig back-reference in a reordered archive that indexed past the end of a list; a
  long-read block that listed one read millions of times, each a full rebuild; read names
  that repeated one long string without limit; an encrypted archive that asked for up to
  4 TiB of memory to derive its key (at most 4 GiB is allowed now, and new archives have the
  same limit); and, in Python, `fqxv.read_block` allocating whatever length the block stated.
  Four sums of stored steps, which wrapped around on overflow, are now refused.
- **Empty passphrases are refused** (#466). `compress --encrypt` accepted an empty passphrase
  from `--password-file` or `FQXV_PASSWORD`. Archives made with one can still be read.
- **Small crafted archives could take far more time or memory than their size suggests**
  (#471). Decoding a long-read block no longer copies a whole neighbouring read for each
  short reverse-strand piece coded against it, and all streams of the block share one limit
  on their size instead of having one each. Recovery without a footer gives up on a file full
  of false block markers. A footer must list blocks and reference frames in file order, and a
  block may not reach into the next, so none is decoded twice. The slice list of a
  shared-reference block is read once. Names made from a template in a reordered archive are
  no longer all held in memory. Valid archives decode as before.

## [0.9.0] - 2026-12-28

### Added
- **`compress --rm-source`** (#201) deletes the input files once the archive is known to
  hold them: it decodes the archive, compares it byte for byte with the inputs read again,
  and flushes it to disk first. After any error or interruption every input is still there.
  It is refused for stdin, symbolic links, an input that is also the output, and options
  that do not keep the quality scores, names and order.
- **`--encrypt` with read grouping** (#293). Encrypting long reads no longer turns grouping
  off, so those archives are as small as unencrypted ones (up to 39% smaller on Revio than
  before). The read order is sealed with the rest and cannot be removed or changed, and a
  cut-off archive is noticed even when it is streamed. Reads that have to wait in a
  temporary file are encrypted there under a key that is never stored. Released versions
  refuse these archives and ask for an upgrade.
- **`Reader.read_batch(n)` in Python** (#307) returns the next `n` records as a list, for
  less overhead than iterating one at a time.
- **`--max-lossy`** (#320) writes the smallest archive by rounding quality scores to the
  coarsest table for the platform: 2 levels for short reads, 4 for Nanopore, 5 for
  PacBio. Sequence, names and read order are kept exactly.
- **A container layout for short reads coded against a shared reference** (#342). It
  assembles a reference from the reads, stores it between the blocks, and keeps the
  reads in file order. The new default uses it when it is smaller. Older releases refuse
  these archives.
- **A container layout for qualities coded from a table fitted to the file** (#349).
  For Illumina qualities that take four values, a table is stored twice after the
  header and each block keeps whichever quality stream is smaller, its usual one or
  one coded from the table. The new default uses it for such files (see
  Changed). Older releases refuse these archives.
- **Shared-reference archives can be repaired, encrypted and read at random** (#342).
  Each frame of the reference now carries parity, about 3% of its size, from which
  `decompress --recover` rebuilds a short run of damage; if a frame is lost, it keeps the
  blocks that do not need it. `--encrypt` works with these archives. `SequenceReader`, in
  Rust and Python, reads the sequence of single row groups, as do `read_sequences`,
  `read_block` and `fqxv.remote`.
- **Archives record where they came from.** `compress` stores each input file's name (without
  its folder), the size and XXH3-128 hash of its FASTQ and, if it is gzipped, the size and MD5 of the file. `--metadata FILE` adds a JSON document
  of your own, stored compressed. `fqxv info` shows all of it, as does `fqxv.read_metadata()`
  in Python, and `verify --source` decodes an archive and compares it with the recorded hashes. Because the
  name is stored, the same reads from a renamed file give a slightly different archive; `--source-info
  checksums` leaves names out, and `--source-info none` records nothing. In an encrypted archive the record is
  encrypted. It does not keep an older release from reading an archive.
- **Warnings about options that do nothing or give something up** (#320). `compress` warns
  when `--keep-order`, `--no-rescue` or `--block-reads` has no effect, when `--order
  shuffle` discards read order and names, and when reordering holds a large input in
  memory, with the least that takes. `--quiet` silences them.

### Changed
- **`compress` warns when blocks are mostly overhead** (#133). Every block costs about 5 kB
  whatever it holds, so a very small `--block-reads` on a large input makes a huge archive.
  It still writes what was asked for. It also says so when grouping long reads replaced the
  `--block-reads` given.
- **Default Nanopore archives decode in parallel** (#273). The new default lays Nanopore
  reads out as `--fast` does, in 64 MiB blocks with segmented qualities, instead of the
  smallest layout, which decoded no faster on 32 threads than on two. That layout cost
  1.6% of the archive when it was measured at level 5. PacBio and short reads are
  unchanged, and `--level 9` still writes the larger blocks.
- **Long reads use the memory there is** (#304). A block of long reads can take several
  gigabytes to code, quality model copies included, and there used to be one a thread
  whatever the machine had. Compression and decompression now keep fewer in memory if
  more would not fit in three quarters of what the machine, or a control group such as a
  Slurm job's, has left. Archives do not depend on it. With enough memory nothing
  changes, and `--threads` still lowers the use further. Linux only; encrypted archives
  are not limited when they are decoded. Library callers can set the figure with
  `Params::memory` and `DecodeOptions::memory`.
- **The default is now the smallest lossless archive** (#320). `fqxv compress` does what
  `--max` did: on a 30x human genome, 10.1 GB instead of 31.6 GB. It takes more time and
  memory, about 43 GB for that genome against 9.5 GB with `--fast`, and releases up to 0.8 cannot read most of these
  archives. `--fast` has the settings of the old default, and `--level N` implies it. Its archives are not always
  readable by 0.8 either: not those of long reads, nor of most Illumina runs, whose names are coded in a
  new form. `--max` still works and is still lossless, but is deprecated and warns.
  `--encrypt` now accepts spots of more than four reads at every setting.
- **Smaller PacBio HiFi archives** (#336, closes #301). PacBio blocks are now also
  coded with the multi-reference tiler, kept when it is the smallest, and the
  consensus codecs are skipped for the rest of a file once they are hopeless on its
  first block. A full Revio WGS run is 12.5% smaller and compresses faster; some
  other PacBio runs take up to 2.2× as long. No format change.
- **Smaller long-read archives** (#339). Long-read blocks are now also coded with a
  match model that follows overlaps on either strand through sequencing errors, kept
  when it is the smallest. A full Revio WGS run is 12.7% smaller and recent Nanopore
  runs are 1–4% smaller. LZMA and the consensus codecs are no longer coded where they
  cannot win, so the same runs compress up to twice as fast. Archives that use it need
  this release to read; short-read archives are unchanged.
- **Much smaller ordinary-coverage HiFi archives** (#340), by default. Overlapping long
  reads are now stored in the same block wherever they are in the file, when that is
  smaller. A full Revio WGS run goes from 22.2× to 36.3× (38.5× with the quality model of #348). The original read order is
  recorded and restored. Compressing takes up to about three times as long, and more than 2 GiB
  of FASTQ waits in a temporary file (`--temp-dir`) on both sides; `decompress
  --any-order` avoids that. Older releases refuse these archives.
- **Maximum compression codes short reads against a shared reference** (#342). What was
  `--max`, and is now the default, assembles a reference from the reads instead of
  reordering them, so single-end reads now come back in their original order, paired
  archives no longer store a permutation, and it works with `--encrypt`. These archives
  need this release or newer to read.
  Long reads are unchanged.
- **Smaller archives of NovaSeq reads, by default** (#369). For Illumina qualities that
  take four values, the default mode now codes quality from a table fitted to the file,
  together with the shared reference, wherever that is smaller. Two whole NovaSeq runs are
  2.0% and 3.1% smaller (quality 7.2% and 5.0%) and take 26 to 36% less CPU to
  decompress, though up to 2 s more on 32 threads. `--encrypt`
  seals the table. Reading only the qualities of such an archive now also reads its
  sequence. `--fast`, `--level` and `--order any` are unchanged, and so is any file whose
  qualities take more than four values. Releases up to 0.8.1 refuse these archives and ask
  for an upgrade; this release reads all older ones.
- **`--order shuffle` codes short reads against the shared reference, and now discards the
  order and names of pairs too** (#384). It sorts reads by position within each chunk of
  the file, where it used to cluster the whole input in memory. Sequence and quality are
  kept exactly, and mates, or the two to four reads of a 10x spot, stay together and in their
  order. The original order and names are not kept: reads are numbered instead. Up to 0.8
  that was so for single-end reads only, while pairs kept both; use the default to keep
  them. Archives came out 7 to 29% smaller than before for single-end reads, and 10 to 25%
  smaller than the default for pairs (for more than 25 million
  spots, see #395). Order and names are still kept with `--keep-order`,
  for more than four reads per spot, for several with `--no-rescue`, and for pairs that overlap
  too little to gain. `--order any` now writes what the default does for short reads of 32
  bases or more, which was smaller in every test. `--order shuffle` archives of short reads need this
  release to read; older releases ask for an upgrade. All older archives still decode.
- **`--threads` defaults to all available cores** (#320), as its help implied, instead of
  16. On a machine with more than 16 cores this is faster and takes more memory; pass
  `--threads 16` for the old behaviour. Archives do not depend on the number of threads.

### Fixed
- **`decompress --recover` with a wrong passphrase is an error** (#293). It used to report
  every block as corrupt and write an empty file.
- **Decoding no longer hangs on a corrupt quality stream** (#335).
- **Published HiFi comparisons against CoLoRd were wrong** (#337). The benchmark harness
  ran CoLoRd's Nanopore mode (`compress-ont`) on PacBio HiFi data. With `compress-pbhifi`,
  CoLoRd is ahead of fqxv on sequence on every long-read set measured then, and much
  smaller overall on a Revio WGS run (31.7× at `-p ratio` against 19.6× for fqxv before
  read grouping, which reaches 36.3×; see #340). CoLoRd's `-p ratio` preset, now measured
  too, is also ahead on the Nanopore set (3.15× against 3.06×). Claims in earlier entries
  below that fqxv reached or passed CoLoRd rest on the old runs; see `docs/benchmarks.md`.
- **A write error during compression is returned instead of hanging** (#357). When
  the output could not be written, for example on a full disk, streaming compression
  of an input with many blocks still to read could wait forever. It now stops and
  reports the error.
- **The `--order shuffle` warning says what is lost** (#372). It replaces all original read
  names with numbers. The warning and help said that it did so only for
  names that count, such as SRA's.
- **A crafted long-read archive no longer aborts `decompress`.** A read coded against a
  reference could copy from beyond the reference's end, which stopped the program with
  `range start index out of range`. Such an archive is now refused as corrupt. Files damaged
  by accident were not affected, because their checksums fail first.
- **Names of more than 64 parts can be read back.** A name is split where digits and other
  characters meet. If a block's names averaged more than 64 such parts, as long Nanopore
  headers can, the archive was written but its names could not be decoded, and `decompress`
  failed with `op run too long`. The archives themselves are intact, and this release
  reads them.
- A damaged footer offset near the largest 64-bit value is now refused as out of range.
  It could overflow the bounds check, which panics in a build with overflow checks.
- A damaged reference frame declaring a length near the largest 64-bit value is now
  skipped. It could overflow a sum, which panics in a build with overflow checks.

### Performance
- **Long-read order-k stops early** (#305). The order-k sequence streams, one of them
  with the hashed table of level 8 and above, are now coded after a long-read block's
  other candidates and dropped as soon as they are longer than the best of those.
  Archives do not change. `FQXV_DIAG_SEQ` codes both in full and reports each.
- **Fewer allocations and copies** (#307). Compressing paired files no longer allocates
  per record and reads its inputs in larger pieces (about 15% faster on a GAIIx run at 32
  threads with `--fast`); read names are rebuilt without allocating per token (about 10%
  off decompressing it); and `decompress_records`, `RecordReader` and Python's
  `fqxv.open` hand out records without going through FASTQ text. Archives and decoded
  output are unchanged.
- **Faster sequence and quality coders** (#335). Archives are byte-identical. With
  32 threads on the GAIIx test set, compression went from 12.0 to 8.6 s and
  decompression from 11.2 to 6.3 s; `-l9` compression went from 48.1 to 18.9 s.
- **Faster `--order any` compression of short reads** (#347), and of spots of more than
  four reads by default. Archives are byte-identical. Paired inputs are parsed on one
  thread per file, the reference frame is coded while the blocks are, and the reference
  assembly and overlap-merge use flatter data structures. With 32 threads, a 3.1 GB paired
  bacterial genome went from 33 to 22 s and a 1.5 GB RNA-seq pair from 31 to 20 s, with
  0.7 and 2.3 GB less peak memory.
- **Smaller long-read quality** (#348). Long-read qualities are coded with contexts
  that see the whole homopolymer around each base, the read's mean quality and a
  six-base window. Archives are 3.6 to 5.6% smaller on the Revio, Sequel II and ONT
  test sets. The cost is on alphabets of more than eight qualities (Sequel II, ONT):
  decompression takes 2 to 2.3 times as long, and the quality model takes up to
  500 MiB per thread instead of 336 MiB. These archives need this release or newer to read;
  releases from v0.3.0 on refuse them and ask to upgrade. When the input is coded as
  it is read and its first block holds short reads, long reads further on are coded
  as before. All archives since v0.3.0 still decode, and short-read archives are
  unchanged.
- **Faster PacBio HiFi compression** (#378). Compressing a 300x bacterial run takes 256 s
  instead of 3,376 s, or 156 s instead of 1,010 s with `--fast`; a Revio amplicon run is about 6
  times as fast and a full Revio WGS run 1.3 to 1.7 times. The first block, or a quarter of it,
  now decides which of the slow sequence codecs the rest of the file is coded with, instead
  of coding every block with all of them. Archives of the four test files are not larger, but
  a file whose later blocks are unlike its first can be. The shared reference is built from
  fewer reads on deep data, which changes `--fast` archives slightly. No format change.
- **A NEON path for the static quality table** (#386). 64-bit ARM, Linux and Apple
  silicon, no longer runs the scalar coder for four-value qualities, in either
  direction. Archives are byte-identical on every CPU, as before.
- **`--order shuffle` builds the shared reference before it codes large inputs** (#395), as the
  default does. A 30x human genome came to 8.90 GB, against 9.58 GB when each chunk was coded as
  it came and 10.20 GB for the default, with peak memory down from 69 to 41 million KiB
  (default 39). Reads and qualities that wait are now packed, which lowers memory for smaller
  files too. It does not
  always pay: two files only a little over one chunk (27.6 and 30.6 million spots of ATAC-seq
  and ChIP-seq) came out 0.4% and 0.1% larger than without it, in 27 to 37% more time. Files of one chunk (up to about 25 million
  spots) are coded as before, and neither the format nor the default's output changes.
- **No more stalls while compressing against a shared reference** (#406). A thread waiting in
  the middle of a step of the sequence coder could start on a whole block's qualities, and that
  step, then the coder and then the reader waited for it, with most threads idle for seconds at
  a time. Threads now start on a block only between steps. Archives are byte-identical.
- **Faster alignment of long reads.** Banded alignment now computes 64 cells at a time in
  ordinary integer registers, on any CPU, and wavefront alignment compares eight bases at a
  time. With 16 threads, on top of the faster overlap search, compressing an ONT run takes 55 s
  instead of 134 s, or 19 s instead of 30 s with `--fast`; `--fast` on three PacBio HiFi runs
  takes 11 to 56% less time. Archives are unchanged, byte for byte.
- **Faster default compression with much less memory.** A thread waiting on one
  block's streams could pick up a whole further block, holding finished blocks in
  memory; a block's streams are now independent tasks. Gzip input inflates on its own
  thread per file, BGZF input gets more inflate workers, and checksums use the CPU's
  CRC-32C instruction. Archives are unchanged, byte for byte.
- **Faster overlap search on long reads.** The minimizer index is looked up from a table of
  hash prefixes, anchors are grouped without a full sort, and chaining stops as soon as no
  earlier anchor can win. With 16 threads, `--fast` compression takes 7 to 24% less time on
  three PacBio HiFi runs and 17% less on an ONT run. Archives are unchanged, byte for byte.
- **Large short-read files get smaller archives.** With more than one chunk of input (about
  25 million spots), the default now builds the shared reference from up to 112 million
  spots before it codes any, instead of coding early reads against an unfinished reference
  and then storing its rewrites. A 30x human genome went from 10.98 to 10.36 GB (sequence
  12% smaller), for 7% more time and 11% more CPU. An input just over one chunk takes the
  longest in proportion: 40 million spots took 43% more time. Reads waiting to be coded are
  now held at two bits a base, so peak memory did not rise (39.9 million KiB, from 42.0).
  Smaller files give the same bytes as before, and the format is unchanged. Nothing is
  written to the output until that part of the input has been read.
- **Less CPU time for the short-read default mode.** Rescuing and splitting reads and checking
  overlaps now compile to vector instructions. Compressing uses 31% less CPU time on a GAIIx run
  and 21% less on a NovaSeq run. With 4 to 8 threads the GAIIx run finishes 13 to 23% sooner;
  the NovaSeq run takes as long as before. Archives are unchanged, byte for byte.
- **Small short-read files compress and decode on more threads by default.** Quality decodes on one thread per block, and
  a file of 4 million reads had two or three. Blocks now start at 67 Mbase and grow with the file. On 44 threads, 4 million
  GAIIx reads decode in 3.5 s instead of 11.9 and compress in 7.7 s instead of 15.2, for an archive 0.14% larger; NovaSeq
  reads take 0.09% more and MiSeq reads 0.5% less. `--level 9` and an explicit `--block-reads` keep the old sizes. The format
  does not change.
- **Smaller read names from Illumina flowcells.** Coordinates are coded as steps on the
  flowcell's grid of wells, and sample indexes that recur are stored once. On NovaSeq names
  this takes about 40% off the name stream. A block is coded this way only if that makes it
  smaller. That goes for `--fast` and `--level` too. Archives that use it, which are those of
  most Illumina runs, need this release or later: earlier ones refuse them and ask for an upgrade.
  Names from the SRA or MGI stay readable. Set `Params::compact_names` to `Some(false)` to keep names in the older form.
- **The new default overlaps more of its work on short reads.** The trial without the shared
  reference runs in the background while the first chunk is gathered and encoded, and
  each later chunk is finished and written while the next is encoded. Archives are
  unchanged, byte for byte.
- **`--order shuffle` archives of small files decode on more threads.** Since #384 a file of
  4 million reads held only two or three blocks, and quality decodes on one thread per block. It
  is now cut into up to six, of at least 67 Mbase each: on 44 threads, 4 million GAIIx reads
  decode in 3.4 s instead of 11.5 and compress in 27 s instead of 36, for an archive 0.14% larger. NovaSeq
  and MiSeq files grew by 0.05% and 0.40%. Files of six blocks or more do not change, nor does the format. An
  explicit `--block-reads` is still followed exactly, and a large one gives the smallest archive.
- **`--order shuffle` is much faster on short reads.** With 44 threads, 4 million NovaSeq
  reads take 11 s instead of 30 and 4 million RNA-seq reads 8 s instead of 27; with 4 threads
  the NovaSeq reads take 29 s instead of 42. The check that the shared reference pays stops as
  soon as the answer is certain and runs beside the assembly, and reading, packing, sorting and
  coding of the first chunk use more threads. Reads too short for the shared reference (miRNA)
  take about a third less time. Archives are byte-identical to before. Peak memory
  is up to a fifth higher on some files and lower on others, and a small file can need about
  2 GB where it took 0.9.
- A shared reference decodes on several threads: its new sequence is coded in up to 16 parts of 16 Mbase or more, where
  it had one per 67 Mbase. 4 million NovaSeq RNA-seq reads decode in 4.4 s instead of 7.1 on 44 threads, for 0.05% of size.
- Default compression of a short-read file of a few blocks takes about a third less time. The first chunk is coded with
  and without a shared reference; the second way now starts beside the qualities instead of after them. Archives do not
  change.
- Default compression of short reads stops coding the first chunk without the shared reference once that is sure to take
  more bytes, which saves some CPU time. Archives do not change.
- Short reads with the shared reference now keep more threads busy on large files. On a human 30x set with 32 threads, compression was 14% faster and decompression 15% faster to a pipe (37% to `/dev/null`). Archives are unchanged.
- The new sequence that short reads add to a shared reference is coded with a model of lower order, which such
  sequence can train. It takes up to 11% fewer bytes: archives of 4 million NovaSeq RNA-seq reads are 2.7% smaller, of
  GAIIx reads 0.2%. The format does not change.

### Security
- **Damaged or crafted input no longer drives huge allocations.** A few bytes of a
  long-read sequence block could ask for hundreds of gigabytes, and a quality stream
  could declare up to 16 GiB. Both are now refused against what the block can hold.
  Quality streams whose symbol alphabet is out of order are rejected as damaged.
- The reorder reference decoder refuses a contig-length stream longer than its contig
  count allows, so a few damaged bytes can no longer make it unpack megabytes first.

## [0.8.1] - 2026-10-17

Patch: performance and memory only. There are no format changes — the on-disk
format stays 1.0 and archives are byte-identical to v0.8.0.

### Performance

- **Ordered streaming decode writer** (#309, refs #297): decode writes blocks
  to the output in order as they complete instead of staging them. 6-10%
  faster decode on 5-6 block short-read files; neutral on ONT.

### Changed

- **Auto-detected ONT now streams** (#308, refs #225): content-detected
  Nanopore input streams from the peek like `--platform nanopore` does,
  rather than buffering the whole input. Saves about the input size in peak
  RSS at low thread counts.
- **Lower reorder memory** (#310, refs #303): `--max` / `--order any` now cut
  the plain gate candidate from the buffered reads instead of re-serializing
  them to text. About 15% lower peak RSS.

## [0.8.0] - 2026-09-23

Minor: native passphrase encryption. Purely additive — an unencrypted archive
compresses, decompresses, and verifies exactly as before; encryption is
opt-in via `--encrypt` and gated by a new `required_features` bit, so an
older `fqxv` refuses an encrypted archive cleanly ("upgrade fqxv") rather
than misreading it. The on-disk format stays 1.0.

### Added

- **`fqxv compress --encrypt`** (#289): seal an archive with a passphrase
  (ChaCha20-Poly1305, per-block AEAD; Argon2id key derivation) inside the
  container's own framing — no external tool wrapper needed, and
  `fqxv info`/`inspect`/`--recover` keep working on the sealed archive.
  Passphrase sources, in order: `--password-file`, `$FQXV_PASSWORD`, or an
  interactive hidden-terminal prompt (asked twice on `compress`, never
  prompted on `verify`). New `fqxv-crypt` crate wraps RustCrypto's
  `chacha20poly1305`/`argon2` — the one deliberate exception to the
  workspace's otherwise clean-room codec policy (see
  `THIRD-PARTY-NOTICES.md`, `docs/design/encryption.md`).
- **`decompress`/`verify`/`info` support for encrypted archives**: `verify
  --password-file` additionally checks a footer-authentication tag that
  catches an archive whose trailing blocks were silently dropped, which the
  existing (keyless) CRC checks alone cannot; `info` reports `encrypted`/
  `encrypted_bytes` without a password. `decompress --recover`'s
  footer-driven path works on an encrypted archive; its marker-scan fallback
  (used only when the footer itself is unreadable) does not, since scan-
  assigned block positions can desync from the true encryption nonce under
  partial corruption.
- **Python**: `password=` on `fqxv.open`/`decompress_to_path`/
  `decompress_to_bytes`/`verify`; `Info.encrypted`/`encrypted_bytes`;
  `fqxv.remote.stream`/`download` support it. Column-projection random
  access (`open_index`, `fqxv.remote`'s per-column fetches) does not support
  encrypted archives — whole-block encryption means a single stream can't be
  fetched independently of its block — and raises clearly instead.
- Not supported yet, by design: recipient/public-key mode, a raw-keyfile
  mode, per-stream (rather than per-block) encryption, encrypting the
  read-reordered layout (`--order any`/`shuffle`, `--max`), and passphrase
  rotation in place. See `docs/design/encryption.md` for the full scope and
  rationale.

## [0.7.0] - 2026-08-12

Minor: this cycle makes decode parallel-first — the archive is an analysis
substrate, not just cold storage. Additive Rust and Python APIs (stream
selection, a parallel record visitor, FASTA output) plus one
**writer-side compatibility note**: long-read archives written at the default
level now use chunked quality coding (context modes 5/6), which v0.6.x readers
refuse with an "upgrade fqxv" error. The on-disk format stays 1.0 — this
release reads every archive written by v0.3.0 or later, and short-read archives
are byte-identical in both directions.

### Added

- **Stream-selective decode** (#269): `StreamSelection` plus
  `decompress_records_select` / `RecordReader::with_selection` skip deselected
  streams *without entropy-decoding them*. The range coders are ~96–98% of
  decode compute, so sequence-only decode of an ONT archive runs ~12× faster.
  `decompress_fasta` and `fqxv decompress --fasta` emit names+sequence as
  single-line FASTA, skipping quality entirely. No format change; a full
  selection keeps the canonical full-decode path bit-for-bit.
- **Parallel record visitor** (#271, #276): `decompress_records_par` — a
  map-reduce visitor (`init`/`visit`/`merge`) that scales record consumers with
  the block parallelism instead of funneling through one serial channel — and
  `decompress_records_par_select`, its composition with stream selection
  (parallel sequence-only decode measured 13× on ONT).
- **Python: `streams=` and `fasta=`** (#274): `fqxv.open(..., streams="seq")`
  decodes only the selected streams; `decompress_to_path` /
  `decompress_to_bytes` accept `fasta=True`; `fqxv.remote` passes both through.
- **Decode thread-scaling benchmark** (#270): `bench/scripts/decode_scaling.sh`
  plus `docs/decode-scaling.md` measure full-decode throughput versus thread
  count against gzip/pigz/zstd, with byte-identity asserted for every cell.
- **`Params::block_seq_bytes`** (#275): the long-read per-block raw-sequence
  budget is a library parameter (0 = platform auto) instead of a hard-wired
  constant.

### Changed

- **Long-read quality is coded in parallel-decodable chunks by default**
  (#279; design and measurements in #277/#278). Quality — 92–98% of long-read
  decode — was one adaptive coding pass per block; it is now a serially-coded
  warmup prefix plus K−1 whole-read chunks that encode and decode in parallel
  (context modes `5`/`6`, K = 8, Nanopore + PacBio only). Measured on ONT/HiFi:
  full decode **~1.9× faster at 16–32 threads** (ONT 17.7 → 9.1 s, HiFi 66.5 →
  33.8 s), HiFi **compress 17% faster**, for **+0.36% / +0.19%** archive size.
  **Compatibility**: v0.6.x binaries cannot read mode-5/6 archives — they
  refuse loudly (`unsupported quality context mode 5; this archive needs a
  newer fqxv`), never misread. Short-read archives are byte-identical, and
  `--max` (level 9) pins the serial smallest-archive layout, also
  byte-identical — chunking is a default-level trade only, and
  `Params::quality_chunks` (0 auto / 1 serial / K ≥ 2) opts out or tunes it.
- **Nanopore default block budget dropped 256 → 64 MiB of raw sequence**
  (#275): the benchmark ONT file cuts 5 blocks instead of 2, unlocking
  block-parallel decode (measured 3.2× at 8 threads) for +1.1% archive size.
  `--max` and explicit `--block-reads` keep maximal blocks. Combined with
  chunked quality, the flat ~11 MB/s ONT decode becomes 8.3 → 67 MB/s over
  1→32 threads (`docs/decode-scaling.md`).
- Bumped the cargo minor/patch dependency group (#268).

## [0.6.2] - 2026-08-05

Patch: no public Rust API changed and the on-disk format is untouched, so every
existing archive reads and writes exactly as before. The changes are additive — a
second unit on the run summary, and type information plus a version attribute on
the Python bindings.

### Added

- **The Python bindings ship type information.** A `py.typed` marker and a
  hand-written `_fqxv.pyi` stub give downstream mypy / `ty` / IDE users full types
  for every class, property, and function instead of `Any`, and `fqxv.__version__`
  now reports the installed version. CI type-checks the stubs against the binding
  surface (with `ty`) so they cannot silently drift.

### Changed

- **Run summaries show the binary size beside the SI size** — e.g.
  `archive 211.96 MB (202.14 MiB)`. fqxv reports decimal SI (`MB = 10⁶`) while
  `ls -lh` / `du -h` report binary units labelled `M` (`MiB = 2²⁰`); showing both
  reconciles the reported figure with a file listing at a glance. The decimal
  number and `MB` label are unchanged.
- Bumped `noodles-bgzf` 0.49 → 0.51.

## [0.6.1] - 2026-08-01

Patch rather than minor: no public API changed (every helper involved is
crate-private), no new flag or entry point was added, and the on-disk format is
untouched — group sizes 3 and 4 were always valid and always reachable via
`--interleaved`, so this only changes *when* they are chosen. Archives already on
disk are unaffected, and both cross-release compatibility directions are
unchanged.

### Fixed

- **Single-cell interleaving is no longer archived as paired.** Layout detection
  only ever compared records pairwise, so a 4-member spot whose members share one
  read name — 10x R1/R2/I1/I2 as `fasterq-dump` and `sracha` emit it, where the
  members differ only in `length=` — looked like a mate pair at every offset and
  was recorded as *paired*. `fqxv info` reported twice the real spot count, and
  `--split` wrote two mate files that each interleaved two different slots at two
  different read lengths, with no warning. Detection now cuts the peeked records
  into runs of consecutive same-spot names and infers the common run length (up to
  4), so 3- and 4-member layouts are detected and restored to one file per slot.
  Archives written before this are unaffected: the stream itself was always
  byte-lossless, only the recorded grouping was wrong.
- **Interleaved SRA deflines are detected as paired.** `@RUN.5 5 length=150` repeats
  the *spot name* on both mates, and its leading digit was read as a Casava mate
  number — so both mates looked like member 5, and since members must be distinct
  that vetoed the pairing and the stream was archived single-end, leaving `--split`
  unable to restore the mate files. A leading description digit now counts as a mate
  field only when followed by `:` (`1:N:0:…`), which is what distinguishes it from a
  numeric spot name. This is the defline the documented
  `sracha get -Z … | fqxv compress -` pipeline produces.
- **Out-of-step inputs warn instead of silently mis-pairing.** With `G > 1` member
  assignment is positional, so a stream missing one member mid-file shifts every
  later read into the wrong mate file while the read count stays a clean multiple of
  `G` — invisible to the spot-multiple check and to every CRC. Compression now
  compares the members' names within each spot and warns with the count and the
  first offending spot. This is the shape `fasterq-dump --split-files` produces for a
  spot whose `READ_LEN` slot is 0: it writes no record at all for the empty slot.
- Two FASTQ shapes SRA conversion produces now have container-level tests, having
  been covered only at the codec level: a zero-length read inside a `G > 1` spot
  surviving `--split` in its own slot, and `.` plus the full IUPAC ambiguity set and
  lowercase bases round-tripping (SRA's 4na→text map is `.ACMGRSVTWYHKDBN`, so
  converted FASTQ carries more than `N`).

## [0.6.0] - 2026-07-31

### Added

- **Golden archive fixtures pin the on-disk format.** `crates/fqxv/tests/fixtures/`
  now holds one small archive per on-disk layout — plain/order-k, grouped (with the
  header extension record), the whole-file reorder layout, and the long-read overlap
  codec — plus a manifest of what each must decode to. Until now *every* test in the
  workspace compared a build against itself: the round-trips, the proptests, the
  fuzz targets, the thread-determinism byte-comparisons, and the accession corpus
  (which recompresses from FASTQ each run) are all invariant to a change that moves
  the encoder and decoder together, which is exactly the change that breaks archives
  already written. Regenerate with
  `cargo run --release -p fqxv --example make_fixtures -- crates/fqxv/tests/fixtures`,
  but note that regenerating is almost always the wrong response to a failure.
- **CI checks cross-release compatibility.** A new `compat` job downloads the
  previous release's CLI, compresses with it and decompresses with the PR build
  (a hard failure if that breaks), then does the reverse and requires the old binary
  to either reproduce the bytes exactly or refuse loudly — a silent success with
  different output fails the job.
- **The changelog is on the documentation site.** Included verbatim from this file,
  so the two cannot drift.
- **A documented format evolution policy** (`docs/design/container.md`): which
  mechanism a given change belongs in, the rule that any change to the footer's
  shape or the block payload's stream layout must be gated by a `required_features`
  bit, and the project's intent on major bumps (a last resort; a format-1 read path
  is retained if one ever happens).

### Changed

- **Three implicit parts of the layout now fail closed.** Each was a structural
  convention living in a constant rather than on disk, and each would accept an
  archive from a future writer and get it wrong:
  - A block payload carrying a **fourth stream** decoded its first three and dropped
    the rest with no error at all — and the per-block content digests, which cover
    only the streams that were read, still matched, so the archive looked healthy.
    Trailing bytes after the three streams are now rejected.
  - A **footer written at a different per-group stride** (a future fourth stream
    location) passed its CRC and was then walked at the wrong stride, producing an
    index that could satisfy every range check: `fqxv info` reported a 1,000-read
    archive as 46,048 reads. The footer body length must now match its row-group
    count exactly.
  - **Unknown header flag bits** (6 and 7) were ignored, so a future flag whose
    meaning is purely semantic would decode under the old interpretation with every
    CRC and digest still matching. Unknown bits are now refused with a new
    `Error::UnsupportedFlags`.

  All three are backward compatible: no archive any release has written trips them.
- **Original per-slot member labels are recorded and restored.** Member identity in
  the container is positional, so `decompress_split` could only number its outputs
  `_R1.._RG` — compressing a run's `_2.fastq` + `_4.fastq` and restoring them
  renamed them `_R1`/`_R2`, and a 10x `I1` came back as `_R3`. The CLI now derives
  each member's slot token from the input file names (all-or-nothing: every input
  must yield a distinct token, or nothing is recorded) and stores them in the
  header. `--mate-style auto` (the new default) restores the stored labels, falling
  back to `_R1`,`_R2`,…; explicit `r`/`num` stay positional. This is the **first
  user of the header extension region**: a non-critical TLV record (tag `0x01`), so
  a reader that predates the tag skips it and decodes byte-identical reads under
  positional names. The format version deliberately stays at **1.0** — the record is
  skippable, and nothing about decoding depends on it. Archives compressed without
  labels still write an empty extension region.

### Fixed

- **`--estimate`'s help text described the wrong mechanism.** It claimed to code the
  leading reads with the real codecs; it measures the sample's empirical entropy and
  projects from that, which is why it is so much faster than a real run. The
  documentation was right and the shipped `--help` string was not. A documentation
  audit against the actual CLI, bindings, and codecs corrected this and a good deal
  more — the `fqxv info` sample output was internally impossible, `-v` was
  documented as debug when it is info, batch mode over several archives or a
  directory was undocumented, and the container layout diagram omitted the
  whole-file reference frame that sits between the header and the first block.
- **`fqxv.Index.groups()` no longer panics** on an allocation failure; it raises.
- **Unequal input read counts are rejected in both directions.** `compress_multi`
  treated member 0's EOF as a clean end of input, so a *short* member 0 ended the
  archive early and silently dropped the surplus reads from the longer members —
  yielding a well-formed, CRC-valid archive that was quietly missing data and still
  reported success (with an inflated ratio, since it is computed against the full
  input size). All three interleaving sites now confirm members 1..G are also spent.
  The reverse direction already errored.
- **A trailing partial spot is rejected in the reorder layout too.** The plain
  layout refuses an interleaved stream whose record count is not a multiple of the
  group size, but the reorder layout only checked it at one call site, which
  `compress_auto` bypasses — so `--order any` / `--max` on a mate-named stream with
  an odd record count recorded `group_size = 2` over a stream that is not
  spot-aligned and split it into mismatched files. The check moved into
  `encode_reordered`, the choke point every reorder entry point passes through.
- **The streaming parser validates the `+` separator line.** `read_raw_record`
  compared only the sequence and quality lengths, so a header line followed by EOF
  (`"@name\n"`) parsed as a zero-length record — silently repairing a truncated file
  into a valid archive — and a garbage third line was consumed and discarded. Both
  were reachable only through the multi-input path (a single-file compress rejects
  them at the noodles-based peek). The `+` line's *content* is still dropped; `+`
  normalization is unchanged.
- **A non-empty header extension region no longer corrupts the footer.**
  `FooterIndex::new` seeded block offsets from the extension-empty header length and
  the recovery scan started there, so any extension record shifted every recorded
  offset and failed the footer CRC. Both now use the header's actual length. The
  region had never been exercised before the member-label record.

## [0.5.2] - 2026-07-29

### Added

- **`fqxv.estimate()` accepts paired-end (and other grouped) inputs.** Pass a list
  or tuple of sources — paired mates, 10x R1/R2/I1/I2, sharded lanes — and each is
  sampled with a split of the `sample_reads` cap, with the per-stream sizes summed
  into one aggregate `Estimate`, matching `fqxv compress … --estimate` byte for
  byte. Single-source behavior is unchanged. `Estimate` also gains a `platform`
  field (`"illumina"`, `"nanopore"`, `"pacbio"`, `"mgi"`, `"unknown"`).
- **Cross-platform guard on grouped estimates.** A group whose inputs resolve to
  two different *known* platforms is now a hard error in both the Python API and
  the CLI's `--estimate`, instead of silently summing two differently-calibrated
  numbers. An `Unknown` input (SRA-renamed, no content signal) stays compatible
  with anything, so real SRA data never trips a false positive.

### Changed

- **New `fqxv-align` crate.** The two edit-distance alignment implementations —
  banded Needleman-Wunsch (AVX2 + scalar) and the wavefront aligner — moved out of
  `fqxv-lroverlap` into a zero-dependency leaf crate, so an external consumer can
  reach them without pulling in the whole long-read codec cone. The move is a pure
  rename: `fqxv-lroverlap` re-exports all seven public names at their existing
  paths, and its public surface is unchanged. `fqxv-lroverlap` is now
  `#![forbid(unsafe_code)]`, since the AVX2 backend that motivated the weaker
  `deny` has left the crate.
- Dependency bumps: `noodles-bgzf` 0.48 → 0.49, `clap` 4.6.2 → 4.6.3,
  `xxhash-rust` 0.8.17 → 0.8.18, `serde_json` 1.0.150 → 1.0.151.

## [0.5.1] - 2026-07-23

### Performance

- **`fqxv compress --estimate` is now 15–60× faster** — always subsecond on a
  block-sized sample. It predicts the archive from the sample's measured *entropy*
  (what the real entropy coders converge to) instead of coding it: static order-k
  sequence entropy, a k-mer duplication sketch that captures long-read cross-read
  redundancy, order-1 quality entropy, and the real tokenizer for names — each
  scaled by a small per-platform calibration factor. The measurement passes run in
  parallel across read chunks, and the sample is capped by read count for short
  reads and by one block of bases for long reads (so the sketch sees a real block's
  coverage). Predicted archive size stays within ~1% of the previous coding-based
  estimate across Illumina, PacBio HiFi, and Nanopore.

## [0.5.0] - 2026-07-23

### Added

- **`fqxv decompress -` reads from stdin,** streaming the archive straight into the
  decoder (it only reads forward and stops at the terminator frame). This is how you
  read a remote archive — pipe a transfer tool in, so all the auth, retries, and
  resume stay in the tool built for it and fqxv gains no HTTP dependency:
  `aws s3 cp s3://bucket/reads.fqxv - | fqxv decompress - -Z | bwa mem ref.fa -`
  (or `curl` on a presigned URL, `gsutil cat`, …). A truncated stream still fails
  (premature EOF) rather than yielding a short file. `--recover` and `--split` need
  a seekable file (a stream can't be rewound) and refuse stdin with a clear message.
- **Python: read archives over the network.** The `fqxv` wheel gains a
  dependency-free `fqxv.remote` module (standard-library `urllib`). The streaming
  entry points — `fqxv.open`, `decompress_to_*` — now accept **any file-like
  object**, so a `boto3`/`urllib`/`httpx` response streams straight in
  (`fqxv.open(s3.get_object(...)["Body"])`); `fqxv.remote.stream(url)` /
  `download(url, dest)` wrap that for a URL. `fqxv.remote.RemoteArchive` adds
  **column projection** over HTTP byte-range requests: fetch just the footer index
  from the archive tail, then only the names (~1% of the file) or the sequence,
  CRC-verified per stream. It rests on IO-free primitives —
  `parse_index_suffix`, per-stream ranges/CRCs on `Index`, and
  `decode_{names,sequences,qualities}_bytes` — that a custom async client can drive
  directly for concurrent range fetches.

### Performance

- **Reorder compress: SIMD merge scan, malloc-free placement, incremental
  `cast_vote`.** Three byte-identical, zero-ratio-cost speedups on the hot
  short-read reorder assembly/merge phases (`--order any`/`shuffle`/`--max`).
  (1) The overlap-merge successor scan now compares 16 bytes at a time
  (`_mm_cmpeq_epi8` + movemask popcount, budget checked per block) behind a
  runtime `is_x86_feature_detected!("sse2")` dispatch with a byte-identical
  scalar fallback (no raised global baseline) — the count matches the scalar
  loop exactly when within budget and exceeds it exactly when the scalar loop
  would break, so `best_key` and the archive are unchanged. (2) `place_on_contig`
  and the rescue assembler's `try_place`/`place` no longer allocate a
  `Vec<usize>` of mismatch positions per candidate: candidates are scored with a
  count-only pass and only the winner's positions are materialized (into a
  caller-reused scratch buffer on the clustered path). (3) `cast_vote` updates
  the per-column plurality in O(1) by comparing the just-incremented base against
  the current winner (lowest-index tie rule preserved) instead of `max_by_key`
  over all four counts. About **2% faster single-thread** (54.87 s → 53.83 s,
  1.02× ± 0.00, on 1M-read NovaSeq `--order shuffle` compress); within noise at
  `--threads 16` (1.00× ± 0.04), where the wall clock is dominated by the serial
  assembly prelude. **Byte-identical** archives on the validation datasets
  (NovaSeq/GAIIx/MiSeq/MGI, both `--order shuffle` and `--max`), and
  thread-deterministic (`--threads 1` == `--threads 16`). (#219)
- **Skip the quality-quantizer probe on Nanopore.** The per-block quantizer trial
  (`MODE_SEQ_BINMIX_Q`) only wins on skewed PacBio HiFi/Revio quality; on the flatter
  Nanopore distribution it never does, yet the bounded prefix probe still ran and cost
  ~5% of ONT compress for 0 bytes saved. `encode_seq` now takes a `try_quantizer` flag
  and the container passes `false` on Nanopore, skipping the histogram build and the
  probe entirely. **Output is byte-identical** (the kept stream was the baseline either
  way); only ONT compress speed changes. HiFi/Revio still trial and keep the quantizer.

### Internal

- **Optimize the workspace codec crates in dev/test builds.** The `[profile.dev]`
  `package."*"` override optimized external dependencies but not workspace members, so
  the codec crates compiled at opt-level 0 for tests — and the test suite runs real
  compression, so the long-read round-trip tests took 30–45 s each. Per-package
  `opt-level = 2` overrides for the compute crates cut the CI test suite roughly 4–5×
  with no behavior change (SIMD is runtime-detected; determinism holds across opt-levels).
  The CLI stays at opt-level 0 to keep the edit-compile loop fast.

- **Byte-identical speed in the long-read overlap search (chaining).** The minimizer
  overlap search (`fqxv-lroverlap`) is the top self-cost of Nanopore compress, and a
  overlap search (`fqxv-lroverlap`) is the top self-cost of Nanopore compress, and a
  query's per-anchor chaining dominates it (a fresh profile put `Chainer::chain` at
  ~23% and `find_overlaps` at ~14% of ONT compress). Three output-preserving changes
  strip wasted work without moving a single archive byte:
  - **The chainer's redundant re-sort is dropped.** `find_overlaps` already sorts a
    query's whole anchor set by `(target, strand, tpos, qpos)`, so each
    `(target, strand)` group it hands the chainer arrives already in `(tpos, qpos)`
    order — exactly what the chainer's own `sort_unstable` would produce. A new
    `Chainer::chain_presorted` entry point skips that re-sort (it still dedups),
    saving hundreds of sorts per read at high coverage.
  - **The chaining DP's scratch buffers are reused.** The per-anchor score,
    predecessor, order, and used arrays — plus the per-chain path — were
    heap-allocated on every group (hundreds of small allocations per read). They are
    now thread-local buffers, cleared and resized per group, never read stale — so
    the chain set stays a pure function of the input.
  - **The hot anchor-bucket sort is a radix sort.** Each anchor's group-and-position
    key `(target, strand, tpos, qpos)` packs losslessly into a `u128` whose
    ascending order is exactly the tuple order, so the per-query sort (~7% of ONT
    compress) is now a deterministic LSD radix sort producing the identical total
    order rather than a comparison sort.
  About **15% faster single-thread** ONT compress (`ecoli_ont`/DRR205413,
  559 s → 475 s), where chaining is the largest self-cost. At 16 threads long-read
  compress is block-bound — a handful of large blocks gate the wall clock, not the
  per-anchor work — so the gain is dataset-shaped: ~noise on ONT (few, large blocks)
  but about **10% faster** on high-coverage HiFi (`ecoli_hifi`, `--platform pacbio`,
  254 s → 228 s at 16 threads), where the many smaller blocks keep the cores fed.
  Archives are **byte-identical** on ONT (default and `--max`) and HiFi, and
  thread-count invariant (`--threads 1` == `--threads 16`). Proptests pin the radix
  order to the comparison sort's and the presorted chain path to the sorting path.
  The levers mirror minimap2's own presorted chaining and `radix_sort_128x`. (#151)
- **Per-block quality context quantizer, trialled and kept only when it wins
  (HiFi/Revio).** The long-read quality coder used to build its recent-quality
  context with one fixed quantization (`q1>>1`/`q2>>3`/`q3>>4`), which merges
  adjacent Phred values — costly on HiFi/Revio, where quality is packed at the top
  of the scale and neighbouring high-Q values need to be told apart. The encoder now
  also builds a per-block quantizer from the block's quality histogram (the fqzcomp
  `qtab` / CoLoRd platform-quantizer idea): full context resolution where quality
  actually varies, equal-population folding elsewhere. Both quantizers code the
  block and the **smaller** is kept, with the choice recorded in a self-describing
  header mode byte (`MODE_SEQ_BINMIX_Q`) and the small table transmitted so decode is
  unambiguous — so a block can only match or shrink (never-worse by construction).
  Quality-stream savings, measured against a clean baseline: **PacBio HiFi (ecoli,
  Sequel II) −1.17%**, **Revio amplicon −3.25%**, **Revio WGS −0.25%**; **Nanopore
  0%** and **short reads 0% (byte-identical)** — neither is touched. A bounded
  prefix probe decides whether the second full encode is worth coding, so the trial
  costs ≈ +5% compress on Nanopore (where it never wins) and is paid in full only on
  the skewed long-read data where it does. Lossless and thread-deterministic;
  archives round-trip byte-for-byte and are identical regardless of thread count.

- **Anchor-restricted long-read tile coding (CoLoRd-style).** The multi-reference
  ONT tiler used to re-align each tile with one banded DP over the whole
  `read × reference` window, re-deriving the exact-match stretches its own minimizer
  chain had already proven identical. It now walks that chain, emits each anchor as a
  free `Match` copy-run, and runs the aligner only on the short inter-anchor gaps and
  the two flanks — so alignment work scales with divergence, not read length. About
  **2.5× faster** single-thread ONT tiler compress, with an aggregate ratio
  improvement across the ONT corpus (most accessions smaller — e.g. DRR205413 −2.9%,
  DRR351396 −2.8%, DRR424350 −2.6%; worst real-data case ≈ +0.3%). Lossless and
  thread-deterministic; the edit-op stream keeps the same semantics, so the decoder
  is unchanged and archives still round-trip byte-for-byte. A tile whose chain is not
  recovered falls back to the whole-window DP; `FQXV_TILE_NO_ANCHORGAP=1` forces the
  DP everywhere for A/B. (#226)

- **Anchor-restricted coding for the shared-reference consensus codec (HiFi).** The
  same lever as #226, now on the non-tiler path the high-coverage HiFi/PacBio blocks
  take: each read used to be re-aligned against its consensus with one banded DP over
  the whole `read × consensus` window (`align_banded`, the dominant HiFi compress
  self-cost). It now recovers the read↔consensus exact-k-mer chain, emits each anchor
  as a free `Match` copy-run, and aligns only the short inter-anchor gaps and two
  flanks — so alignment work scales with the read's divergence from its consensus,
  not its length. On low-error HiFi the read shares nearly all of its k-mers with the
  consensus, collapsing the DP area. About **1.23× faster** at-scale (16-thread)
  full-file `ecoli_hifi` compress (313s → 254s, two trials), at an equal-or-slightly-better ratio
  (−0.05% archive on the full file; byte-identical on a single-block subset, where the
  anchor path emits the same equal-cost edit stream). Lossless and thread-deterministic
  — the edit-op stream keeps the same semantics, so the decoder is unchanged and
  archives still round-trip. A read whose chain is not recovered falls back to the
  whole-window DP;
  `FQXV_LRO_NO_ANCHORGAP=1` forces the DP everywhere for A/B. The `anchor_chain` /
  `anchorgap_build` machinery is now shared by both coders (new `anchorgap` module).
  (#220)

- **Reorder drops the redundant v2 single-contig sequence candidate per block.** On
  the adaptive `rescue` path (`--order any`/`--max` default) each block coded both
  the v2 single-contig codec and the v3 literal-rescue codec and kept the smaller.
  v3 generalizes v2 — it attaches the reads v2 strands as literals and otherwise
  degenerates to the same coding — so it is the block-local floor on its own;
  coding v2 too was near-redundant. v2 is now coded only under `--no-rescue` (its
  intended fast single-contig path). Output is **byte-identical** on the validation
  datasets (NovaSeq/GAIIx/MiSeq/MGI, `--order shuffle` and `--max`) — v3 was never
  larger than v2 on any block — for one fewer per-block sequence encode
  (~1.08× faster single-thread `--max` on a 2M-read NovaSeq subset).

- **Single-end reorder codes quality and names once, not twice.** The never-worse
  gate on `--order any`/`--order shuffle`/`--max` used to code the whole file both
  clustered and plain and keep the smaller *full* archive — coding the quality and
  name streams a second time. The keep/skip decision is really "did clustering +
  the permutation beat plain order-k *on the sequence*", so the gate now codes each
  candidate's sequence + names + permutation, decides on that non-quality total,
  and only the winning layout codes quality — once, in the order it emits (the
  clustered encode is split into a prepare/finish pair; the plain candidate reuses
  its coded names+sequence via a new `write_plain_layout` path). Output is
  **byte-identical** to the previous build on the validation datasets
  (NovaSeq/GAIIx/MiSeq/MGI, both `--order shuffle` and `--max`) and
  thread-deterministic; it removes a redundant whole-file quality/name encode
  (a small single-thread win, since quality coding is cheap next to the reorder
  assembly and the still-required plain sequence coding).

- **Lower peak memory on Nanopore compression — the whole-input buffer is gone.**
  `compress_auto` routed every long-read input to a buffered path that held the
  entire file in memory to build the whole-file shared reference (#168). #211
  disabled that reference on high-error Nanopore, leaving the buffer as dead
  weight there. Explicit-Nanopore single-end input now takes the streaming path
  instead (one block in flight, not the whole file): heap-profiling put the buffer
  at ~25% of peak, and on a 600 MB ONT file peak RSS drops **3.72 GB → 2.91 GB**
  (−22%). The archive is **byte-identical** — streaming cuts blocks at the same
  `MAX_BLOCK_SEQ_BYTES` budget and, with no shared reference, each Nanopore block
  codes with the same plain per-block codec either way (verified by `cmp` and the
  determinism round-trips). HiFi still buffers (its shared reference pays off); an
  auto-detected ONT set without `--platform` also still buffers, since the
  streaming path detects platform from read names (issue #225).
  
### Changed

- **Long-read compress is faster at identical output.** Two changes cut compress
  time without moving any ratio or byte of the archive: the overlap-consensus
  candidate that Nanopore always discarded is no longer built (#223, ~42% faster
  ONT default), and the banded-DP traceback is de-packed to one byte per cell
  (#222, ~25% faster ONT / ~13% faster HiFi). Combined, default-mode ONT compress
  is ~2.3× faster than v0.4.0. A full benchmark rerun on this build reproduced
  every ratio and per-stream size byte-for-byte.

### Added

- **Python bindings expose `estimate()` and `verify()`** (#218).

## [0.4.0] - 2026-07-21

### Added

- **Best-of-N reference selection takes the ONT tiler to CoLoRd parity** — the
  multi-reference tiling codec (`SEQ_METHOD_TILE`) now weighs several earlier-read
  references per tile and keeps the cheapest edit script, instead of blindly taking
  the furthest-reaching neighbour. At ONT coverage many earlier reads span the same
  region with independent error patterns, so the lowest-cost reference agrees with
  the query at more positions — the way CoLoRd picks its anchor, applied per tile.
  With a wider alignment band on top this is the dominant ONT sequence-ratio lever:
  on the `ecoli_ont` archive the sequence stream drops from **43.3 MB to 34.5 MB
  (1.150 → 0.915 bits/base)**, matching CoLoRd's ~34 MB, and the whole archive goes
  **2.92× → 3.05×** — losslessly (`--verify`). It is encoder-only (the tile block
  self-describes, so the decoder is unchanged and single-reference coding is
  byte-for-byte identical to before) and compute-heavy (~linear in the fan-out on
  the tiler's already-vectorised alignment), so it is gated to the top effort
  levels: the default keeps the single-reference cover and today's ONT speed,
  `-l7`/`-l8` enable best-of-2/-4, and `--max` reaches the parity operating point.
  Nanopore long reads only. `FQXV_TILE_BAND` / `FQXV_TILE_REFS` override the band
  and fan-out for rebuild-free A/B measurement.

- **Raw-LZMA sequence codec for ordinary-coverage long reads** — a new per-block
  sequence method (`SEQ_METHOD_LZMA`) codes the block's ASCII bases with a
  large-window LZ, kept only when it beats the existing candidates. At ordinary
  long-read coverage — a real genome, not 300× of one organism — overlapping HiFi
  reads share long *exact* substrings that neither the within-read order-k model
  nor the consensus-edit overlap codec captures, but a large-window LZ finds
  directly. On the full PacBio Revio WGS run the archive goes from **9.72× to
  13.35×** — from second-worst in the lossless field, below plain `zstd19`/`xz9`,
  to above both — losslessly. The overlap codec still wins on
  high-coverage/amplicon data, and the per-block `keep_smaller` gate picks the
  right one automatically. `FQXV_SEQ_NO_LZMA` disables the candidate for A/B
  measurement.

### Changed

- **`--version` reports git provenance on development builds.** A binary built
  from a clean checkout of the release tag still prints just `fqxv 0.4.0`;
  anything else — commits past the tag, a dirty tree, an untagged branch —
  appends the git description (`fqxv 0.4.0 (v0.4.0-7-gab12cd34-dirty)`), so a
  bug report identifies the exact build. Source trees with no git (a crates.io
  tarball) print the plain version.

- **Real progress bars for paired compress and decompress.** Both paths showed a
  bare indeterminate spinner for the whole run — minutes of no information on a
  paired sample at a few cores. Compress picked its indicator on input *count*, so
  paired mates always fell through to the spinner even though the summed input
  length the bar needs was already computed; interleaving reads every input in
  lockstep, so one shared counter against that sum drives the same bar the
  single-input path already used. Decompress had no counter at all and now reports
  reads finished against the footer's read count (already read up front for the
  truncation check) — counting output records, not archive bytes consumed, which in
  `--threads`-sized batches runs ahead of the work and would pin at 100% while the
  last batch is still decoding. Both bars now carry an ETA. The reorder and stdin
  carve-outs still degrade to an indeterminate readout rather than report a
  percentage that would stall or lie, and `--quiet` and non-TTY output are
  unchanged (#189).

### Performance

- **Lower peak memory on Nanopore compression.** The minimizer-occurrence record
  (`Occ`) that dominates the long-read overlap index is packed from 24 bytes to 16
  — the read index and the strand flag now share one `u32` (read in the low 31
  bits, strand in the high bit) instead of a `u32` beside a `bool` that padded the
  struct out to a third 8-byte word. That is a one-third cut of the index's largest
  allocation, on the order of a gigabyte on a large ONT block, so it directly eases
  the Nanopore memory pressure. Output is byte-identical — a hand-written `Ord`
  reproduces the previous `(hash, read, pos, strand)` sort order exactly — and that
  was verified both by the determinism round-trips and by an archive-level diff
  against the previous build.

- **Nanopore compression is ~2.3x faster** — the shared whole-file reference layout
  (#168) is now skipped on high-error Nanopore, where it never pays off. It helps
  low-error PacBio HiFi (a clean consensus stored once), but on noisy ONT the
  reference frame always costs more than it saves, so the whole-file gate (#184)
  rejects it every time — *after* building the whole-file reference and coding every
  block against it, a second full long-read assembly per block that profiling put at
  ~45% of ONT compress CPU, all discarded. Skipping it on Nanopore goes straight to
  the plain layout the gate would fall back to regardless, so the output is
  **byte-identical** — measured 7:20 → 3:11 on a 600 MB E. coli ONT file. HiFi is
  unaffected. Mirrors the Nanopore LZMA gate above.

- **PacBio HiFi is smaller *and* ~2x faster to compress** — the raw-sequence LZMA
  codec (`SEQ_METHOD_LZMA`, #197) now seeds its match finder on **12 bytes**
  instead of 4. On raw ASCII a 4-byte seed keys only ~256 distinct DNA 4-grams, so
  the hash chains collided catastrophically and the depth cap truncated them —
  which both cost time (millions of pointer-chases through a capped chain) and
  *lost matches* beyond the cap. A 12-base seed keys ~16.7M grams, so a 12-mer
  recurs only ~a dozen times: chains are short, the cap never binds, and the
  finder sees every candidate. On a 40k-read Revio WGS subset the sequence stream
  drops **0.791 → 0.638 b/base** and the whole archive **29.4 → 25.2 MB
  (−14%)**, while compress time **falls ~2x** (329s → 166s, below even the
  original 4-byte path). Validated lossless and on a second HiFi dataset. The
  match finder is tuned per call site, so the 2-bit packed-reference path keeps
  its 4-byte seed and byte-identical output; decode is seed-agnostic, so no format
  change. The match-extension inner loop is also AVX2-vectorized (CPU-feature
  gated, byte-identical, ~8% on top; `FQXV_LZMA_NO_SIMD` forces scalar).

- **Nanopore compression is ~5.5x faster** — the raw-LZMA sequence candidate
  (`SEQ_METHOD_LZMA`) is now skipped on high-error Nanopore, where it cannot win.
  LZMA pays off only where reads share long *exact* substrings — ordinary-coverage
  low-error PacBio HiFi (0.60 vs the overlap codec's 1.39 b/base); on Nanopore a
  base error every ~10 bases chops those matches short, so it reliably *loses* to
  the overlap/order-k codecs (2.2 vs 1.79 b/base) while costing the most encode
  time of any candidate. Because it runs on the serial block-0 probe as well as
  the fan-out blocks, coding-and-discarding it dominated the ONT wall-clock: on a
  600 MB E. coli ONT run compress drops **1362s → 246s with byte-identical
  output** (LZMA was ~82% of the time and changed nothing). The gate keys off the
  detected platform, so PacBio still codes LZMA and keeps its win, and any
  platform where the loss can't be ruled out up front (Unknown) still codes it —
  the never-worse ratio guarantee is unchanged. `keep_smaller` continues to floor
  every block regardless.

- **Long-read compression is ~40% faster where the shared reference wins
  outright.** Making the whole-file gate exact meant coding both layouts for
  every block, which costs a second long-read assembly per block — on PacBio
  HiFi that roughly doubled compress time (225s → 461s on `ecoli_hifi`) to
  evaluate a candidate that never had a chance. The encoder now probes only the
  **first** block both ways and, when the reference wins by a wide enough margin
  to cover the reference frame three times over, skips the plain candidate for
  the remaining blocks. `ecoli_hifi` drops 461s → 275s with byte-identical
  output; `ecoli_ont`, where the plain layout genuinely wins, sees a negative
  margin and still runs the exact gate, so the ONT ratio is unchanged. The probe
  is integer arithmetic over block 0, so the decision stays thread-count
  invariant, and a shortcut block is still floored at order-k.

### Fixed

- **Higher effort no longer produces a larger archive.** On a low-redundancy
  library (BGISEQ-500) `--max` and `-l9` compressed *worse* than the default,
  because two effort knobs were applied unconditionally even where they cost more
  than they saved (#196). Both are now never-worse: (1) the level-8+ hashed
  high-order sequence tier is coded alongside plain order-k and the smaller kept,
  so enabling it can only help; (2) single-end `--order any`/`--max` codes the
  clustered and plain layouts and keeps the smaller, so reordering is used only
  when it pays — the same "code both, keep the smaller" rule the long-read shared
  reference (#192) and the overlap-vs-order-k choice already use. On the BGISEQ
  case `--max` drops from a 340 KB regression to matching the default; on a
  reorder-favourable NovaSeq set `--max` keeps its 2.4x win. Grouped (paired /
  10x) reorder is unchanged: it pays the permutation for spot reconstruction
  regardless, so the tradeoff differs.

- **The long-read shared-reference gate now measures against the layout it falls
  back to.** Adoption of the whole-file reference was gated on beating the plain
  *order-k* total, but the fallback path keeps the smaller of the per-block
  overlap codec and order-k — a stronger result than the bar being tested. A
  reference that lost to the per-block overlap codec could therefore still be
  adopted. Both layouts are now coded in the first pass and the smaller wins, so
  the never-worse property holds against the real alternative; the fallback
  reuses those streams instead of re-coding them. No archive changes on the
  benchmark corpus — ONT and HiFi output are byte-identical — so this closes a
  latent hole rather than changing current results (#184). **Correction:** this
  entry originally claimed coding both ways "costs no measurable wall time". That
  was wrong; it came from an A/B in which the build had not picked up the change,
  so two identical binaries were compared. Measured properly, coding the second
  candidate roughly doubles long-read compress time (`ecoli_hifi` 225s → 461s,
  six blocks). The correctness argument for the gate is unchanged, but the cost
  is real and is the price of an exact never-worse comparison.

- **ONT seeding is chosen by index coverage, recovering 2.79 MB.** Closed
  syncmers conserve anchors better than window minimizers at ONT error rates, but
  only once coverage is deep enough for the extra anchors to find partners. The
  long-read encoder builds two indexes on opposite sides of that crossover, and
  using syncmers for both put the ONT archive behind. Measured on `ecoli_ont`
  (block 1, 268 Mbase):

  | index | syncmer | minimizer |
  |---|---:|---:|
  | whole-file reference | **1.280 b/base** | 1.416 |
  | per-block overlap | 1.517 | **1.243 b/base** |

  Each index now takes the scheme that suits its coverage, so both land on their
  better number instead of one giving up ~18%. `ecoli_ont` goes 216,381,249 →
  213,587,759 bytes (ratio 2.791 → 2.827), verified content-lossless. Both
  schemes share `w` and `k`, so anchor density and index cost are unchanged.
  PacBio is deliberately left unsplit — at <1% error minimizers are already
  near-optimal at either coverage — and HiFi output is byte-identical (#184).

- **Interrupting a decompress no longer leaves a partial FASTQ at the
  destination.** Ctrl-C during a decode published truncated output at its real
  name, and a short FASTQ is undetectable — BGZF blocks are self-contained so
  `zcat` exits 0 with no warning, and FASTQ carries no terminator or record
  count, so most of a run could sit there looking like a clean decode. Compress
  was already protected (sibling temp, rename on completion, registered with the
  signal handler); decompress created split mates and `-o FILE` directly at their
  final paths, so the handler had nothing to clean up and `process::exit(130)`
  never unwound to run `Drop`. Decompress outputs now route through the same
  `AtomicOutput` as compress, and the commit is deferred until *after* the footer
  read-count check, so a truncated archive also leaves the destination untouched
  instead of publishing a short file and then erroring. Recover commits too — its
  output is deliberately partial but still a finished artifact. Exit code is still
  130, and a full decode round-trips byte-identically (#188).

### Security

- **Decode-path allocation guards for the long-read overlap and reorder codecs.**
  Several decoders sized allocations straight from untrusted on-disk length fields,
  before the backing bytes were known to exist — the #142 allocation-bomb class the
  tiler and the reorder reference decoder already guard against, ported to the
  siblings that had missed it. In `fqxv-lroverlap`'s consensus overlap decoder
  (sequence methods `SEQ_METHOD_OVERLAP` / `SEQ_METHOD_OVERLAP_REF`) a ~10-byte
  crafted block could pre-reserve a read-count or contig-count vector from a raw
  header varint (a capacity-overflow *abort* under `panic = "abort"`) or drive a
  multi-terabyte `total_bases` zero-fill; it now rejects an implausible
  `total_bases` up front against a shared `MAX_BASES_PER_BYTE` ceiling, leaves the
  count-driven vectors unreserved (each is bounded by the stream it reads from),
  and caps every insertion run at the read length. The reorder clustered / rescue /
  global block decoders bounded each input stream but not the *aggregate*
  reconstructed output, so a few kilobytes of `MATCH`-clone and `CONTIG`-copy ops
  could expand into unbounded memory; they now accumulate output bases against the
  same per-block ceiling the streams use. All of these are reachable from
  `fqxv decompress` on a crafted or corrupt archive (frame CRCs do not help — an
  attacker recomputes them). Decode-only and byte-identical on every valid archive;
  covered by a new regression test and the existing decode round-trips.

## [0.3.0] - 2026-07-19

### Added

- **Sequence-conditioned, context-mixed quality for long reads** — the quality
  coder now conditions each score on the read's bases and recent qualities instead
  of read position (which carries no signal on long reads). It mixes several
  context models of increasing richness (coarse/mid/rich) with adaptive,
  confidence-gated weights — a logistic mixer — because a per-block adaptive model
  can't exploit a richer *single* context but *can* blend a well-trained coarse one
  with a sparse rich one. On PacBio HiFi this takes the quality stream (the dominant
  share of a HiFi archive) below CoLoRd, lossless. The mode is chosen automatically
  by mean read length and recorded in a self-describing header byte, so short-read
  archives are byte-identical to before; long-read archives decode the sequence
  first and feed it to the quality decoder. The mixer is fixed-point/integer
  throughout, so archives are bit-identical across platforms. New `fqzcomp` API:
  `encode_seq`/`decode_seq`/`needs_sequence`; new random-access projection helpers
  `decode_quality_with_seq`/`quality_needs_sequence`.

- **Long-read (ONT / PacBio) support** — platform-aware compression for
  Nanopore and PacBio reads: `--platform illumina|nanopore|pacbio` (with header
  auto-detection), long-read quality binning (`--quality-bin ont|hifi`, matching
  CoLoRd's cutpoints), and a dedicated long-read overlap sequence codec that
  drives its minimizer sketch from the detected platform.
- **Long-read overlap sequence codec (`fqxv-lroverlap`)** — a new cross-read
  overlap codec (minimizers → overlaps → layout → consensus → per-read banded
  edit script → rANS) wired into the container as the sequence path for long-read
  blocks, auto-selected and kept only when it beats order-k. It reaches CoLoRd
  parity on ONT/HiFi (e.g. ~0.653 → ~0.067 bits/base at depth) and codes its edit
  streams (substitutions, ops, insertions) with per-stream context models rather
  than a flat order-0 code — worth a further −4.3% on the ONT sequence stream,
  losslessly. A WFA aligner (HiFi) and an AVX2 anti-diagonal aligner accelerate
  encoding, both byte-identical to the scalar reference.
- **Closed-syncmer seeding for ONT** — the overlap codec seeded from window
  minimizers, which a base error in *any* k-mer of the window can deselect; at
  Nanopore's ~10% error that is the dominant loss of shared anchors. ONT now seeds
  with closed syncmers (a k-mer is an anchor when its minimal `s`-mer sits at its
  first or last position), so selection depends only on the k-mer's own bases and
  an intact shared k-mer is co-selected regardless of neighbouring errors. Density
  is `2/(w+1)` as before, so `k`, anchor count and specificity are unchanged — only
  conservation improves: ONT overlap-coded sequence goes 1.631 → 1.559 bits/base
  against an order-k baseline of 1.808, widening with per-block coverage. Seeding
  is encode-only, so archives stay decodable by any reader. PacBio keeps window
  minimizers, which are already near-optimal below ~1% error.
- **Content-based platform detection** — platform was detected from read-name
  grammar alone, so SRA-reformatted runs (bare `SRR…` headers) recorded `unknown`
  and were handed the Nanopore sketch. When names carry no platform signal, fqxv
  now classifies long-read runs by mean per-base quality, which separates the
  platforms cleanly (measured across 24 corpus accessions with ENA ground truth:
  Nanopore 6.9–23.5, PacBio 36.9–84.5). Ambiguous data stays `unknown`, so a wrong
  platform is still never recorded. On a real HiFi run this restores the
  low-divergence WFA path and cuts encode time ~31%.
- **Shared whole-file reference for long reads** — the overlap codec reaches
  CoLoRd parity *within* a block, but the container re-assembled and re-stored the
  same consensus reference in every 256 MiB block. It now assembles one consensus
  over the whole file and stores it **once** in a framed region between the header
  and the first block, coding every block's reads against that frozen frame — so
  the genome is stored once, not once per block. Auto-selected for long-read input,
  behind a whole-file never-worse gate against order-k, and gated on the
  `GLOBAL_REFERENCE` feature bit (which is set in the plain layout now as well as
  the reorder layout, so a reader without it refuses rather than misreads). On
  PacBio HiFi this drops the sequence stream ~0.102 → ~0.084 bits/base at two
  blocks, widening with block count. New `fqxv-lroverlap` API: `Reference`,
  `build_reference`, `encode_against`/`decode_against`.
- **Python bindings (`fqxv` via PyO3 / maturin)** — read-only access from
  Python: a streaming record iterator and column projection (fetch just names,
  sequence, or quality) over an existing archive.
- **`compress --verify`** — an opt-in read-after-write check that round-trips the
  freshly written archive back to the original records before exiting, backed by a
  public `verify_roundtrip` in the library.
- **Block sync markers + footer-independent recovery** — each block carries a
  sync marker so a reader can resynchronize and recover blocks even when the
  footer index is missing or truncated.
- **`compress -f`/`--force`** — compression now refuses to overwrite an existing
  output unless `--force` is given.
- **Remote / parallel column projection** — the footer row-group index now
  records, per group, a `(offset, len, crc32c)` triple for each of the three
  coded streams (names, sequence, quality). A client can fetch the archive tail,
  parse the index, and issue a single range request for just one stream — read
  names are <1% of the archive, so an ID-only client fetches ~100× less than
  before, and a sequence-only client (k-mer screening, classification) skips the
  quality stream. The joint block content digest can't verify a single fetched
  stream, so each stream carries its own CRC-32C.
- **Random-access API** — a public, IO-free `Index` (parse from a seekable
  reader or a fetched suffix buffer via `Index::from_suffix`), `Index::byte_ranges`
  to turn `(groups, stream)` into byte ranges to `GET`, `Index::verify_stream`,
  and per-stream (`decode_names`/`decode_sequence`/`decode_quality`) and
  whole-block (`decode_block_contents`) decoders. The caller drives fetching
  (local `File`, `object_store`, async HTTP, …).
- **`compress --block-reads N`** — set the reads-per-row-group directly,
  decoupling random-access granularity from the `--level` effort knob. Smaller
  groups give finer remote access and more parallelism at some ratio cost.
- **Per-stream content digests** — the plain block payload now carries three
  xxh3-64 digests (names, sequence, quality) in place of the single joint digest.
  A post-decode mismatch (a codec round-tripping CRC-valid bytes into
  wrong-but-in-bounds output) now names the offending stream instead of only the
  block. Each digest still folds in `n_reads` and its stream's per-read lengths,
  so boundary pinning is unchanged; cost is 16 extra bytes per block.
- **Crash-safe compress output** — compression writes to a sibling temp file and
  atomically renames it into place only once the whole archive (header, blocks,
  *and* footer trailer) is on disk. Interrupting a stream mid-run (Ctrl-C on
  `sracha get -Z | fqxv compress -`, say) or hitting any error no longer leaves a
  corrupt, footer-less `.fqxv` at the destination: the partial temp is removed on
  a `?` bail and by a SIGINT/SIGTERM/SIGHUP handler, and the destination path only
  ever holds a complete archive.
- **Live compress progress** — the compress indicator now reports how much data
  has been processed and the rate. With a known input size (a file) it renders a
  percentage bar; for a stdin stream of unknown length it shows a bytes + rate
  readout, so a pause waiting on an upstream producer reads as `0 B` rather than a
  hang.

### Changed

- **The on-disk format is stable at 1.0.** Versioning moved from a single
  monotonic `FORMAT_VERSION` integer to `FORMAT_MAJOR.FORMAT_MINOR`: a reader
  refuses a differing major and tolerates a newer minor, and additive features are
  gated behind required-feature bits so a reader that predates a feature refuses
  the archive outright rather than misreading it. That contract is now a stability
  guarantee — archives written by any format-1.x writer stay readable by later
  releases, and a major bump would be announced as a breaking change. The 1.0 format carries the
  long-read overlap codec, the extended per-stream footer index, and the
  per-stream block digests below.
- **`platform` has its own header byte** — the platform tag no longer shares bits
  with the flags byte (a prior collision made Illumina `--order any` archives
  undecodable).
- **`inspect`** now sums per-stream sizes straight from the footer index instead
  of seeking to each block header — one footer read is the whole metadata cost.
- **`fqxv-dna` primitives crate** — the 2-bit ACGT lookup and reverse-complement
  helpers are extracted into a shared leaf crate, and the `fqxv-reorder` monolith
  is split into focused modules.
- **Default log verbosity is `warn`** — routine per-run `info` diagnostics now
  require `-v`, so they no longer interleave with and smear the live compress
  indicator on a shared stderr (`-vv` = debug, `-vvv` = trace with targets).
- **`--verify` verifies before publishing** — the read-after-write check now runs
  against the temp file, so a failed verification leaves the unverified output off
  the destination path (kept aside for inspection) and exits non-zero, rather than
  leaving a suspect archive in place.
- **`--help` layout** — the flags most runs need are listed first and the
  rarely-touched knobs are grouped under an `Advanced` heading, so the default
  help is short enough to read. `-h` prints a one-line summary per flag and
  `--help` expands the detail (when a knob changes the data or the guarantees,
  the long form says so).
- **Rust edition 2024** — the workspace moved from edition 2021. The MSRV is
  unchanged at 1.95, so this is invisible to downstream builds on a supported
  toolchain.

### Performance

- **Single-end compress** now streams through a block pipeline instead of
  buffering the whole input.
- **Reorder read storage** flattens `cl_reads` into an arena, cutting ~168 MB of
  peak memory with byte-identical output.
- **Quality models** are sized to the alphabet actually present in the file
  (~17% faster quality coding, ~45 MB less memory).

### Fixed

- **Silent quality corruption** on certain inputs and a `--block-reads`
  compression-bomb path, both surfaced by CLI stress testing.
- **fqzcomp** no longer rejects legitimately compressible quality (which could
  drop data).
- **Read-name headers** are preserved byte-exactly.
- **Long-read memory** — the overlap codec's overlap/layout/placement and the
  banded aligner's DP matrix are now bounded, fixing OOMs on high-error ONT and
  large amplicon inputs (with O(n) placement).
- Assorted CLI fixes: `--order any` no longer aborts on a truncated FASTQ that
  `preserve` rejects, `--estimate` handles empty input, `--interleaved 0` is
  rejected, and `--verify` honors `--threads`.
- **Python binding tests** now build their own tiny `.fqxv` fixture with the CLI
  instead of latching onto whatever archive sits at the repo root (the suite ran
  for minutes against a large sample and could fail on a half-written one); they
  now finish in well under a second. The `Info` repr also shows the container
  version as `format=major.minor` instead of the raw packed integer.

### Security

- **Decode-path hardening** — a fuzzing-driven pass (cargo-fuzz targets over the
  public decode entries, plus a weekly fuzz schedule) closed multiple
  decompression bombs across the rANS, quality, sequence, name, reorder, and
  container decoders: untrusted length/size headers can no longer trigger
  unbounded allocation.

### Documentation

- Long-read benchmark tables, a format-comparison page, a Python API reference,
  and `--quality-bin ont|hifi` documentation.

## [0.2.0] - 2026-07-15

### Added

- **`compress --estimate`** — predict the compression ratio and archive size
  for a FASTQ without writing an archive. `--estimate tsv` emits machine-readable
  output, and `info`/`verify` now accept multiple files or directories for batch
  reporting.
- **Reference sequence coder for `--max`/reorder** — a SPRING-style codec that
  2-bit-packs the assembled global reference and entropy-codes it with a
  clean-room LZMA, adopted only when it beats the raw representation.
- **`--order shuffle` renumber mode** — a true SPRING-style read renumbering that
  discards the input permutation, reaching SPRING-competitive ratios on datasets
  where read order carries no information.
- **CLI run feedback** — a TTY-aware progress spinner and human-readable
  compress/decompress run summaries (suppressed under `--quiet` and when stderr
  is not a terminal).

### Changed

- **Quality coding** — fqzcomp now models quality over the symbol alphabet that
  actually occurs in the file rather than a fixed `0..QMAX` range, shrinking the
  quality stream on data with sparse quality alphabets. Byte-identical
  round-trips are preserved.

### Performance

- **Reorder merge** — the overlap-merge k-mer index now uses a rolling hash with
  sharding (~10% faster `--max`, byte-identical output), and the
  `merge_reference` vote-scatter is parallelized.

### Documentation

- VHS-rendered terminal demos on the docs site, refreshed benchmarks (including
  an `fqxv-shuffle` row), and clearer positioning.

## [0.1.0] - 2026-07-14

Initial release of `fqxv`, a Rust toolkit for lossless (opt-in lossy) archiving
of FASTQ. Codecs are clean-room implementations from specs and papers
(CRAM 3.1 codecs, fqzcomp/SPRING/PgRC2); see `THIRD-PARTY-NOTICES.md`.

### Added

- **`fqxv` container format and library** — the `.fqxv` on-disk layout: a header
  followed by independent, parallel-codable **row groups** (blocks), a footer
  index, and an EOF trailer. Each row group splits FASTQ into three streams
  (names, sequence, quality) handled by three codecs and is byte-budgeted. The
  footer index makes `inspect` O(row groups) rather than O(bytes) and enables
  coarse random access (seek to and decode only the row groups overlapping a read
  range). The terminator lets the same file serve both a streaming reader and a
  seeking reader. Public API: `compress`, `compress_auto`, `compress_multi`,
  `compress_interleaved`, `decompress`, `decompress_split`, `inspect`, `peek`,
  and the `Info`/`Params`/`Stats` types.
- **`fqxv` CLI** — clap front-end (`fqxv` binary) with `compress`, `decompress`,
  `info`, and `verify` subcommands. Reads gzip-compressed or plain FASTQ, supports
  stdin/stdout streaming, and auto-detects interleaved paired streams. `--level
  1-9` maps to sequence context order and block size; `--max` is the best-ratio
  preset (deepest context plus read reordering, applied where it helps);
  `--order preserve|any|shuffle` names the order guarantee (`--keep-order`,
  `--no-rescue`, `--interleaved` refine it); `info --stats` reports content
  statistics and `verify --quick` does a fast footer-index CRC check. `--threads`
  defaults to 16 and is clamped to available cores.
- **`fqxv-rans`** — rANS Nx16 entropy coder (CRAM 3.1) with 32 interleaved
  states and order-0/order-1 models. Backends are selected at runtime via CPU
  feature detection: scalar (correctness reference, all orders) plus SIMD
  order-0 encode and decode on **AVX2** and **AVX-512**, dispatched to the
  widest available path. Every backend produces byte-identical output.
- **`fqxv-range`** — serial binary range coder with adaptive bit models, the
  arithmetic-coding primitive underlying the quality and sequence codecs.
- **`fqxv-fqzcomp`** — fqz_comp-class quality-score context model. Owns
  `QualityBinning`: lossless by default, with opt-in lossy `Bin8`/`Bin4`/`Bin2`
  modes (re-exported as `fqxv::QualityBinning`).
- **`fqxv-tokenizer`** — positional read-name tokenizer with per-column delta
  bucketing and per-role payload streams; rANS entropy backend.
- **`fqxv-seq`** — order-k adaptive context model over 2-bit ACGT symbols
  (range-coded, variable read lengths); non-ACGT bytes go to an exception list.
- **`fqxv-reorder`** — PgRC2/SPRING-class read reordering via canonical-minimizer
  clustering (reverse-complement aware) to exploit cross-read redundancy.
  Includes a whole-file **global-reference** sequence codec: an assembler builds
  a shared reference over the clustered reads and codes each read as a position
  on it, an **overlap-merge** pass consolidates the reference, and it is adopted
  only when it beats the block-local codecs (never worse). Assembly (windowed),
  the overlap-merge, and the reference coder are all parallel.
- **`fqxv-bytes`** — shared byte-serialization primitives (LEB128 varints,
  zig-zag) used across the codec crates.
- **Spot grouping / interleaving** — N-way grouping for paired mates and 10x
  R1/R2/I1/I2; blocks always hold whole spots and start on member 0 so they
  split cleanly. Grouped reorder records the group size and stores a permutation,
  so it is always order-preserving.
- **Parallelism** — block-level `rayon` parallelism throughout compress and
  decompress (assembly, overlap-merge, reference coding, per-block codecs, FASTQ
  parsing), all with **fixed, thread-independent boundaries**, so output is
  byte-identical regardless of thread count. No external/C compressor dependency.
- **Logging** — `tracing`-based logging with `-v`/`-vv`/`-vvv` verbosity.
- **Documentation site** — zensical-based GitHub Pages site.
- **Benchmark harness** — separate `bench/` harness (pixi env, Slurm) for
  comparing against fqz_comp, SPRING, PgRC2, zstd, and gzip, plus criterion
  microbenchmarks for the rANS hot paths.

### Security

- Guarded the fqzcomp and seq decoders against length-header allocation bombs
  (untrusted length prefixes can no longer trigger unbounded allocation).

### Notes

- **`+` normalization** — the optional repeated `+` header line is dropped (as
  SPRING and fqz_comp do). Name, sequence, and quality are otherwise preserved
  exactly; this is the one documented deviation from byte-losslessness.

[0.6.0]: https://github.com/rnabioco/fqxv/releases/tag/v0.6.0
[0.5.2]: https://github.com/rnabioco/fqxv/releases/tag/v0.5.2
[0.5.1]: https://github.com/rnabioco/fqxv/releases/tag/v0.5.1
[0.5.0]: https://github.com/rnabioco/fqxv/releases/tag/v0.5.0
[0.4.0]: https://github.com/rnabioco/fqxv/releases/tag/v0.4.0
[0.3.0]: https://github.com/rnabioco/fqxv/releases/tag/v0.3.0
[0.2.0]: https://github.com/rnabioco/fqxv/releases/tag/v0.2.0
[0.1.0]: https://github.com/rnabioco/fqxv/releases/tag/v0.1.0
