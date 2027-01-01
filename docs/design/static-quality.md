# Static-table quality coding for four-value Illumina qualities

> **Status: implemented, and on by default for short reads in their original order.**
> The coder is `fqxv-qtable`. The default mode uses it together with the [shared
> reference](shared-reference.md); see [With the shared
> reference](#with-the-shared-reference). `--fast`, `--fast-level` and the deprecated `--order any` use it
> only with the hidden `--static-quality` (`Params::static_quality`). The sizes and
> speeds under [Evidence](#evidence) come from a prototype that codes only the quality stream of
> paired NovaSeq reads. [In the container](#in-the-container) has what was measured
> on step 3, before the shared reference had a table.

On this page `--max` is what it was up to 0.8: reads reordered into the clustered layout.
That is now the deprecated `--order any`; `--max` is a deprecated name for the default, which codes short
reads against a [shared reference](shared-reference.md). "Default" here is now `--fast`.

## Summary

- Today's quality coder adapts as it goes: every symbol updates the model the
  next one is coded with. That is why it cannot code several reads at once.
- This proposes fitting a small table to each file, storing it once (about
  40 KB), and coding every quality from that fixed table. With nothing to
  update, sixteen reads are coded side by side with SIMD.
- On 17 held-out NovaSeq runs the quality stream is 7.9% (NovaSeq 6000) and
  11.2% (NovaSeq X) smaller than the shipped coder's, before the table.
  Decode is 2.2 to 3.1 times faster per thread with AVX-512 and 1.8 to 2.7
  times with AVX2.
- It applies only to qualities that take four values. On full-range qualities
  the same idea does not beat the shipped coder ([Full-range
  qualities](#full-range-qualities)).
- Recommendation: build it as a new quality method for four-value data,
  opt-in first.

## Evidence

Seventeen runs held out from the 48-run NovaSeq corpus of #344: eight NovaSeq
6000 and nine NovaSeq X. Each is the last 480,000 reads (240,000 pairs of
2x150, 72 million qualities) of a run. The four quality values are 2, 11, 25,
37 on the 6000 run checked and 2, 12, 24, 40 on the X run checked. Every
figure below comes from streams that were decoded and compared with the input.

### Size

Mean change in quality bytes against the shipped coder
(`fqxv_fqzcomp::encode`, lossless) on the same reads:

| | NovaSeq 6000 (8 runs) | NovaSeq X (9 runs) |
| --- | --- | --- |
| before the table | -7.9% | -11.2% |
| with the table charged | -7.1% | -9.4% |

The table is a fixed cost of 35 to 41 KB a file, so on a file larger than
480,000 reads it weighs less than it does here.

Quality is a median 22% of a default NovaSeq archive on these runs, so this is
worth about 2% of the archive today. If the
[shared reference](shared-reference.md) lands, quality becomes about half of
the archive (5.96 of 11.3 GB on its human example) and the same saving is
worth about 5%.

### Speed

MB of qualities per second on one thread, median over the runs. "Scalar" is a
plain reference decoder for the same stream.

| CPU | runs | decode: shipped / scalar / AVX2 / AVX-512 | encode: shipped / AVX2 / AVX-512 |
| --- | --- | --- | --- |
| Xeon Gold 6240R | 17 | 53 / 30 / 142 / 164 | 80 / 108 / 130 |
| Xeon E5-2699 v4 | 17 | 48 / 31 / 100 / none | 68 / 78 / none |
| Xeon Gold 6326 | 6 | 95 / 45 / 178 / 208 | 128 / 136 / 170 |
| Xeon Gold 6526Y | 6 | 108 / 57 / 196 / 266 | 136 / 152 / 214 |

Encode speed excludes fitting the table, which takes 1.3 to 1.6 s on eight
threads (7 to 9 s on one) whatever the file size, plus 0.5 s to collect the
sample.

### What was and was not checked

Checked:

- every run round-trips through the AVX-512, AVX2 and scalar decoders;
- the AVX2 and AVX-512 encoders write identical bytes (29 runs on three CPUs);
- the fitted table is byte-identical at 1, 8 and 16 threads (two runs);
- the E5-2699 v4 has no AVX-512, so its rows exercise the AVX2 path alone.

Not checked:

- a whole file, or any input over 480,000 reads. That the fixed-size fitting
  sample is enough for a large file is expected, not measured;
- single-end reads (the prototype codes pairs only), and variable read
  lengths or lengths other than 150 (handled in the code, but every run here
  is 2x150);
- ARM. The prototype has no NEON path (the crate has: see [Costs and
  limits](#costs-and-limits)), and the scalar decoder is slower than today's coder;
- damaged or hostile input, random access, encryption.

## Algorithm

Written to be implemented from this page. A **spot** is one read or one pair.

**1. Roles.** The file's four quality values, in decreasing order, are roles
0 (top), 1, 2 and 3. The values themselves are stored once. A file with more
than four values does not use this method.

**2. Order within a read.** Positions are coded in five levels: level 0 is
positions 0, 16, 32, ... left to right; level 1 the remaining multiples of 8;
then of 4, of 2, and the odd positions. At level `v >= 1` the step is
`s = 16 >> v`, and a position's neighbours at `±s`, `±3s` and `±5s` all belong
to earlier levels, so they are known. At level 0 only the left neighbours at
16, 32 and 48 exist.

**3. Decisions.** A role is coded as up to three yes/no decisions: top? if
not, role 1? if not, role 2? About 1.03 to 1.11 decisions are coded per
quality.

**4. Probability.** Each decision's logit is the sum of one row from each of
six tables. A row holds three signed bytes, one per decision, in units of 1/16.
The sum is clamped to [-512, 511] and looked up in a fixed 14-bit sigmoid
table that is part of the format (no decoder computes `exp`). With `l1, r1`
the roles at `-s, +s` (5 values: a role, or "none"), `l3, r3` and `l5, r5`
likewise at `±3s` and `±5s`, the six rows are indexed by:

| table | index |
| --- | --- |
| 1 | level, `l1`, `r1`, `l3`, `r3`, mate |
| 2 | level, `l1`, `r1`, count bucket, mate role, mate |
| 3 | level, cycle (`position / 4`, capped at 63), mate, `l1`, `r1` |
| 4 | level, base at this position, the one before, the one after, `l1`, `r1` |
| 5 | level, mate count bucket, mate role, `l5`, `r5` |
| 6 | level, count bucket, `l3`, `r3`, `cycle / 8` |

"Count bucket" is the number of non-top qualities already known in this read
from earlier levels (within level 0, from earlier positions), in six buckets:
0, 1, 2, 3-4, 5-8, more. "Mate" is 0 for read 1 and 1 for read 2. For read 2,
"mate role" is read 1's role at the same position and "mate count bucket" is
read 1's count of non-top qualities in four buckets: 0, 1-3, 4-9, more.
Sequence feeds quality here; quality never feeds sequence.

**5. Lanes.** Sixteen spots are coded in lockstep: read 1 of all sixteen, then
read 2. At each position, the lanes that have that position decode "top?" in
lane order, then the lanes that were not top decode "role 1?", then the rest
decode "role 2?". Sixteen is part of the format: AVX-512 codes a step in one
vector, AVX2 as two halves, NEON as four quarters, and scalar code one lane at
a time, all reading the same bytes.

**6. Entropy coder.** Binary rANS: 14-bit probabilities, 32-bit state, 16-bit
renormalisation. There are two sets of sixteen states, each with its own word
stream, and step `t` of a batch uses set `t mod 2`. Within a round the lanes
that renormalise take the stream's next words in lane order. The encoder runs
the batches in reverse and writes each stream backwards; it needs no list of
decisions. Every state starts at 2^16 in the encoder, so a decoder ends there
too, and refuses a stream that leaves a state anywhere else or a word unread.

**7. Fitting.** Take 80,000 spots, evenly spaced through what the compressor
holds when the header is due. Where the input is read as it is compressed
(single-end files, paired files) that is the first block. Where it is buffered
(interleaved input, and the clustered layout of `--max` and `--order any`) it is
the whole input. For each of the three decisions, cycle three times over the six tables; for one table at a
time every row's update is an exact Newton step (rows of one table never occur
together), with a ridge of 0.5. Round to bytes. The sample is cut into a fixed
number of chunks whose sums are added in a fixed order, so the table does not
depend on thread count.

Fitting on a GPU gives the same result: fitted on a whole run, the CPU fit is
0.02% smaller than the GPU fit; on the 80,000-spot sample it is 0.18% larger.
No GPU is needed, which is consistent with [GPU encoding](gpu-encoding.md).
Lockstep batching, which did not help the network studied there, is what
makes this coder fast, because a step here is table lookups and adds.

## Format

An archive that may code quality this way sets `required_features` bit 5
(`STATIC_QUALITY`) and keeps the table in two frames after the header:

```text
header extension record 0x82 (critical):
  [4] table length (LE)   [8] xxh3-64 of the table (LE)
after the header, twice:
  [4] "FQXT"   [4] CRC-32C of the table (LE)   [ ] the table
a quality stream coded from the table:
  [1] 0x40   [8] xxh3-64 of the table (LE)   [1] reads per spot (1 or 2)
  [ ] the 16-lane stream
footer of the plain layout, after the row groups:
  [4] "FQXQ"   [8] offset of the first copy's table   [4] table length   [4] CRC-32C
```

The same frames follow the header of the clustered layout (`--max`, `--order any`),
which has no footer. The rest of the container is in
[the container format](container.md#quality-tables).

**The reads-per-spot byte** of a stream has to equal the header's group size.
Every reader that has the header refuses a stream that says otherwise. An index
parsed from the archive's tail alone (`Index::from_suffix`) has not read the
header: there the byte is taken as it stands, under the stream's CRC-32C in the
footer.

**The table**, all of it in bytes (`Table::to_bytes`). It was 19 to 42 KB on the 48
runs below.

```text
[1]     n, how many quality values the file has (0 to 4)
[n]     the values, strictly decreasing: roles 0, 1, ...
[8157]  one bit for each of the 65,250 rows, row i at bit (i mod 8) of byte
        (i / 8): set if the row is stored
[3]     for each stored row, in row order: its three logits, signed bytes, for
        "top?", "role 1?" and "role 2?"
```

One table has one byte form: a row is stored exactly when it is not all zero, a
row that is not stored is all zero, the bits past the last row are zero, and
nothing follows the last stored row. A reader refuses anything else. The rows are
those of the six tables of [the algorithm](#algorithm), one after another, 6,250,
7,500, 16,000, 27,000, 2,500 and 6,000 of them. With the roles `l1` to `r5` from 0
to 4 (4 is "none"), bases as A, C, G, T = 0 to 3 in either case, anything else 4
and "no base there" 5, `cyc = min(position / 4, 63)`, and the buckets counted
from 0, a row's place in its table is:

| table | row |
| --- | --- |
| 1 | `((((level*5 + l1)*5 + r1)*5 + l3)*5 + r3)*2 + mate` |
| 2 | `((((level*5 + l1)*5 + r1)*6 + bucket)*5 + mate_role)*2 + mate` |
| 3 | `(((level*64 + cyc)*2 + mate)*5 + l1)*5 + r1` |
| 4 | `((((level*6 + base)*6 + base_before)*6 + base_after)*5 + l1)*5 + r1` |
| 5 | `(((level*4 + mate_bucket)*5 + mate_role)*5 + l5)*5 + r5` |
| 6 | `(((level*6 + bucket)*5 + l3)*5 + r3)*8 + cyc/8` |

For read 1, and for a single read, `mate_role` is 4 and `mate_bucket` is 0.
`mate_role` is also 4 where read 1 is too short to have the position.

**The 16-lane stream**, little-endian throughout:

```text
[128]  32 rANS states, 4 bytes each: the sixteen lanes of set 0, then of set 1
[4]    n0, the 16-bit words in set 0's stream     [4] n1, likewise for set 1
[2*n0] set 0's words, in the order a decoder takes them
[2*n1] set 1's words
```

The two word streams fill the rest of the stream exactly. A decoder starts from
the stored states and has to end with every state at 2^16 and every word taken.

What was decided, and why:

| decision | why |
| --- | --- |
| A feature bit, not only a new method byte | The frames sit where a reader expects the first block. With the bit, the previous release stops at the header: `fqxv archive requires unsupported features (bits 0x20); upgrade fqxv`. Bits 3 and 4 are the [shared reference](shared-reference.md)'s and quality mode 7's. |
| The method is the quality stream's first byte | Every existing quality stream opens with `fqxv-fqzcomp`'s version byte, 2. `0x40` names this coder instead, so no byte is added to any stream that exists, and archives written without the flag are the same bytes as before. |
| The table's length and digest are in the header | The header is checked before anything else is read. A streaming reader then knows where both copies and the first block start, whatever has happened to a frame. |
| Two copies, back to back | A reader takes the first copy whose marker, CRC and digest all hold, so a pipe can use the second as easily as a file. The price is that damage longer than a table can take both. `verify` reports one damaged copy as damage; decoding goes on. |
| Every block names its table | A stream coded from the table carries the table's digest, and one that names another table is refused before a quality is decoded. Behind that are the coder's own end-of-stream checks and the block's digest of its decoded quality, so a table swapped in together with every digest that names it is still an error. |
| The stream holds no read lengths | They and the bases come from the block's sequence stream. Decoding quality alone therefore decodes that block's sequence too, as it already does for long reads. |
| Each block keeps the smaller stream | Both coders run on every block that the table can code, and a tie keeps today's. The table is written only if it pays for itself: in the first block of the plain layout, over all blocks of the clustered one, where everything is in memory. See [the first-block gate](#the-first-block-gate). An archive made with the flag is then never larger than one made without, which is step 4's first acceptance test, at the cost of coding quality twice. |
| The table is fitted to the first block when streaming | A streaming compressor has to write the table before the second block is read. A buffered one (interleaved input, `--max`, `--order any`) fits it to an even sample of the whole input. See [Where the table comes from](#where-the-table-comes-from). |
| Lossy binning comes first | `--lossy-quality` is applied before the fit and before coding, so a binned file with four values or fewer qualifies. |
| In the clustered layout, quality keeps the read's own direction | That layout stores some reads reverse-complemented and, today, their qualities reversed. A block coded from the table is coded forwards with the read's own bases, since the table knows cycles; the decoder turns the stored read back first. See [the clustered layout](#the-clustered-layout). |
| A footer entry as well | A reader that sees only the archive's tail (`Index::from_suffix`) finds the table there, and one from before this change refuses the footer by its size. |

In an encrypted archive the table is [sealed](encryption.md), and the length, digest and
CRC-32C outside the blocks are those of the sealed bytes.

Not combined with: more than two reads per spot, long reads (mean length over 500), and the long-read
layouts. A block with a fifth quality value keeps today's coder. So does a whole
file whose first block has more than four values. Blocks of long reads can share an
archive with the table when the input is buffered: they keep today's coder, mode 7
included, and the header then carries both feature bits. A table's size grows with
the longest read (67 KB for 600-base reads in the test suite), which the first
block has to pay for like any other.

### The clustered layout

The clustered layout (`--max`, `--order any`) stores sequence and quality in
separate runs of blocks, and a stream coded from the table carries neither a read
count nor lengths. So:

- **Quality block `j` holds as many reads as sequence block `j`,** and a reader
  takes the count from there. With more or fewer quality blocks than sequence
  blocks, the archive is refused.
- **Without kept order,** those are the reads of sequence block `j` themselves, in
  clustered order, one read a spot.
- **With kept order** (always, for pairs), quality is in original order: block `j`
  holds the reads at the same positions of the original order, a spot's reads next
  to each other, and each is found among the clustered reads through the
  permutation.
- **A block coded from the table is stored forwards.** Each read's qualities lie in
  the read's own direction and were coded beside its own bases, so a reader turns a
  reverse-complemented read back before decoding. Without kept order, a block that
  kept the adaptive coder is stored as before, with the qualities of a
  reverse-complemented read reversed to lie along the stored bases. Both kinds can
  be in one archive, and the stream's first byte says which a block is.
- The flip bitmap has to hold one bit a read for a table-coded block to be decoded.

### The first-block gate

In the plain layout the table is kept only if **the first block's own saving** is
more than the table costs (its two frames, the header record and the footer
entry: 72 to 79 KB on DRR174812). This holds whether the input is read as it is
compressed or buffered; the two differ only in what the table is fitted to. The
later blocks are not asked, because a streaming compressor has not read them when
the header is due.

So with small row groups the flag does nothing but cost time. The DRR174812 pair
(2 million spots, 2x150), at 32 threads on the Xeon Gold 6240R, by `--block-reads`:

| reads in a row group | first block saves | table costs | table kept | archive, flag off | flag on |
| --- | --- | --- | --- | --- | --- |
| 100,000 | 47,859 | 74,857 | no | 173,081,958 | the same bytes |
| 150,000 | 70,161 | 76,051 | no | 171,334,311 | the same bytes |
| 160,000 | 74,823 | 77,377 | no | 170,968,070 | the same bytes |
| 170,000 | 79,052 | 76,879 | yes | 170,734,841 | 168,986,697 (-1.02%) |
| 200,000 | 92,448 | 78,553 | yes | 169,747,129 | 168,001,601 (-1.03%) |
| 1,048,576 (default) | 465,802 | 75,061 | yes | 157,931,297 | 156,186,668 (-1.10%) |

- **The break-even is between 160,000 and 170,000 reads a row group** for this
  pair, about 83,000 spots of 2x150. As one interleaved file, where the table is
  fitted to an even sample of everything, it is between 160,000 and 200,000 (not
  kept at 160,000, kept at 200,000).
- **Below it the archive is byte for byte the one written without the flag,** and
  compression has still fitted a table and coded the first block twice: 39 s of
  user time against 25 s at 160,000 reads, and 6.3 s against 6.2 s of wall time.
- **What is given up there is most of the gain.** At 100,000 reads the first block
  alone would save 48 KB and the file has 40 such blocks: about 1.9 MB, or 1.1% of
  the archive, against a table of 75 KB.
- The default row group is 2^20 reads, six times the break-even here. Levels 1 and
  2 use smaller ones, and a table was kept at level 1 on SRR30762237 (62 blocks).
- With the shared reference the gate asks more blocks; see [below](#with-the-shared-reference).
  The plain layout still asks one, which matters only for `--static-quality` with
  `--fast` or `--fast-level`. The buffered plain path, which holds every block before it
  writes the header, could add up all of them as the clustered layout does.

### With the shared reference

The default mode codes short reads against a [shared reference](shared-reference.md),
and qualities from a table where that is smaller. Both feature bits are then set, and an
archive holds the table's two frames, then the reference's frames and the blocks.
Nothing in either format changed. Releases up to 0.8.1 know neither bit.

- **The table is fitted to the first block,** as in the plain layout.
- **The whole first chunk decides whether it is kept.** The writer holds the first
  24 million spots before the header anyway, to choose between the reference and the plain
  layout. Every block is coded both ways, and the table is kept if the blocks of the
  chunk together save more than it costs. So a file with small row groups gets a table
  too, and the choice covers all of a file up to that size. If the table is given up, or
  the plain layout is chosen, the blocks are the bytes they would have been.
- **Never larger.** Every later block also keeps the smaller stream.
- **Quality needs the reference.** A block's quality is decoded once its bases are, on
  whichever thread is free, while the reference goes on to the next chunk. Reading only
  names still skips the reference. Reading only quality no longer does.
- **Mismatches count.** Where that is smaller, the table goes by where the reads match the
  reference too: see [below](#beside-matches-to-the-reference).
- **Damage.** A lost piece of the reference now takes the quality of the blocks that
  need it as well as their sequence. `--recover` already skipped those blocks whole.

### Beside matches to the reference

A base that differs from the reference is likely an error, and errors have poor quality.
A read with many of them is poor all over. A decoder knows both once it has the block's
sequence, for which table-coded quality waits anyway. So in an archive with a shared
reference (#382):

- A base that is not the reference's is taken for N, wherever table 4 looks at it: as the
  base of the position and as the one before.
- In place of the base after the position, table 4 has the read's class: 0, 1 or 2
  mismatches, 3 for three or four of them, 4 for more, and 5 for a read that is not on the
  reference.

The table keeps its 65,250 rows, its byte form and its two frames. A stream coded this way
opens with `0x41` instead of `0x40`, and the archive sets `required_features` bit 9
(`QUALITY_MATCH`), at which 0.9 and earlier ask for an upgrade.

- **The writer codes these qualities a second time.** It codes them before the encoder has
  placed the reads, and that is still what decides whether there is a table. When a chunk's
  sequence is done, the streams coded from that table are decoded and coded again from one
  fitted to the first block's matches. That includes blocks for which the first table was
  passed over: the second does better on them than the adaptive coder on SRR31911293. Neither step runs the adaptive coder.
- **It does so beside the encoder, for several chunks at once.** A block takes seconds, more
  than the encoder needs for a whole chunk. As jobs of the thread pool the blocks were taken
  up by threads in the middle of the encoder's steps, which then waited for them, and with
  one chunk at a time they held up everything on large inputs. They go in the queue that
  names and first codings go through, ahead of those.
- **The first chunk decides.** The new table replaces the old if the chunk's qualities,
  with the table, take fewer bytes. Otherwise the archive is the bytes it would have been.
- **Never larger than without a table.** The size of each block's adaptive stream is
  remembered. A later block that would exceed it is coded the adaptive way again.
- **Not with `--renumber` or the deprecated `--order any`,** which keep the table that goes by the bases.
  Their readers would accept the bit.
- `SharedReference::quality_matches` set to `false` turns it off.

What else the digits could hold was measured by coding every block of whole archives again,
each time with a table fitted to the first block. The change is in the quality
stream with both copies of the table:

| input | mismatches, literal reads | quality, by the bases | flag | N | N and class |
| --- | --- | --- | --- | --- | --- |
| DRR174812 (RNA, NovaSeq 6000) | 0.72%, 0.97% | 253,595,600 | -1.21% | -1.85% | -2.40% |
| ERR13510779 (Arabidopsis genome, NovaSeq X) | 2.70%, 2.05% | 148,157,494 | +0.92% | -0.96% | -1.12% |
| SRR14344971 (Drosophila) | 2.58%, 4.39% | 309,722,390 | -0.38% | -1.03% | -1.17% |
| SRR30762237 (NovaSeq 6000) | 0.81%, 1.05% | 153,607,946 | -1.66% | -2.31% | -3.20% |
| SRR30835853 (mouse, about 1.2-fold) | 1.62%, 2.57% | 84,771,674 | +1.55% | -0.42% | -0.13% |
| SRR31911293 (yeast) | 0.40%, 0.31% | 154,364,632 | -2.18% | -3.07% | -3.22% |

"Flag" is one bit, match or mismatch, in place of a base, as #382 first proposed: that
loses on the runs where the base itself says much. "N" keeps the base unless it is a mismatch.

Whole archives, before and after, on a Xeon Gold 6240R with 32 threads on 16 cores. Compression
is the mean of two runs and decompression the median of three, or the mean of two at 8 threads:

| input | archive | compress | decompress | at 8 threads |
| --- | --- | --- | --- | --- |
| DRR174812 | 408,155,566 to 402,072,024 (-1.49%) | 62.3 to 69.2 s | 9.8 to 9.6 s | 13.0 to 12.6 s |
| ERR13510779 | 552,196,132 to 550,537,422 (-0.30%) | 87.7 to 94.5 s | 16.4 to 16.2 s | 22.9 to 22.3 s |
| SRR30835853 | 464,110,931 to 463,997,059 (-0.02%) | 66.3 to 72.9 s | 13.9 to 13.9 s | 19.2 to 19.1 s |
| SRR31911293 | 247,865,725 to 243,258,444 (-1.86%) | 44.6 to 51.1 s | 8.4 to 7.9 s | 13.2 to 10.7 s |

Compression takes 8 to 15% longer, for 6 to 11% more CPU time. Decompression takes no
longer: the quality of a block waited for its sequence before. On SRR31911293 it is faster
because three blocks no longer need the adaptive coder. Peak memory is within 5% when
compressing and up to 7% higher when decompressing. The first 28
million spots of a human genome (ERR3239334) get no quality table, so nothing changes there.

## In the container

Measured on this code. None of the inputs is a whole run: the FASTQ pairs are the
first 4 million spots of SRR30762237 and the first 2 million of DRR174812 (both
NovaSeq 6000, 2x150), and the 48 runs of #344 are 240 million qualities each,
taken after the first million spots.

### Where the table comes from

`examples/qtable_sample.rs` of the `fqxv` crate cuts an input into the container's
blocks of 2^20 reads and codes every block's quality four ways: today's coder,
and tables fitted to an even sample of the whole input, to its first 80,000 spots,
and to its first block. Quality bytes, before the table:

| input | spots | today | even sample | first 80,000 spots | first block |
| --- | --- | --- | --- | --- | --- |
| SRR30762237, pair | 4.0 M | 84,639,936 | 80,516,084 (-4.87%) | +0.09% | +0.02% |
| SRR30762237, read 1 alone | 4.0 M | 38,330,877 | 36,513,966 (-4.74%) | +0.10% | +0.00% |
| DRR174812, pair | 2.0 M | 35,563,476 | 33,729,006 (-5.16%) | +0.07% | +0.04% |
| DRR174812, read 1 alone | 2.0 M | 14,988,584 | 14,193,218 (-5.31%) | +0.08% | +0.01% |
| 47 of the 48 runs | 0.5 to 2.4 M | | -3.9% to -51.8% | -0.00% to +1.80% | -0.01% to +0.18% |
| SRR26279107 (16-base reads) | 7.5 M | 33,314,727 | 14,707,662 (-55.9%) | +19.0% | +18.0% |

The last two columns are against the even sample. Today's coder in the container
gives the same bytes as the first column (`fqxv info`: 84,639,936 and 35,563,476).

- **The first 80,000 spots are not enough.** They cost more than 1% on three runs
  of 48 (1.3%, 1.8%, 19%). They are the first tile or two.
- **The first block is enough on 47 runs of 48,** at most 0.18% over the even
  sample. That is what a streaming compressor uses.
- **On one run it is not.** SRR26279107's qualities change two thirds of the way
  through the 7.5 million spots taken. A table from the first block does as well
  as the even sample's for seven blocks, is 2 to 5% over for the next four, and 32
  to 105% over for the last four. It still beat today's coder in every block there
  (2,145,876 against 2,430,725 bytes in the worst), and the keep-the-smaller rule
  guarantees no block does worse, but most of the gain in those blocks is gone.
- **No input here is a whole run,** so how often a run drifts like that over its
  full length is not known from them. The first block of most of these inputs is also
  most of the input. [Two whole runs](#whole-runs-with-the-shared-reference) did not
  drift. If it matters, the fix is in
  the encoder and the format has room for it: blocks already name their table, so a
  later table frame between the blocks would need one more feature bit and no
  change to a block.
- No block of any input held a quality value that a table from the head lacked.
- The gain over today's coder is about 5% on the two pairs and 4.5 to 8% on most
  of the 2x150 runs, less than the means under [Size](#size), which a few runs
  with gains of 20 to 55% pull up.

### End to end

`fqxv compress` on the two pairs, 32 threads on a Xeon Gold 6240R, with the flag
and without. Every archive was decompressed and compared with the input. "Quality"
includes the table's two copies (about 70 KB).

| input, mode | | archive | quality | compress | decompress | peak RSS, compress / decompress |
| --- | --- | --- | --- | --- | --- | --- |
| SRR30762237, default | off | 324,080,782 | 84,639,936 | 13.3 s | 9.3 s | 3.9 / 4.5 GB |
| | on | 320,040,005 (-1.25%) | 80,599,124 (-4.77%) | 13.3 s | 10.1 s | 4.1 / 4.0 GB |
| SRR30762237, `--max` | off | 148,149,656 | 84,659,493 | 21.6 s | 13.4 s | 8.5 / 4.9 GB |
| | on | 144,078,710 (-2.75%) | 80,588,532 (-4.81%) | 25.0 s | 13.4 s | 8.6 / 5.7 GB |
| DRR174812, default | off | 157,931,297 | 35,563,476 | 7.6 s | 7.3 s | 2.0 / 2.3 GB |
| | on | 156,186,668 (-1.10%) | 33,818,812 (-4.91%) | 9.0 s | 8.4 s | 2.1 / 2.3 GB |
| DRR174812, `--max` | off | 79,341,969 | 35,572,966 | 20.5 s | 8.4 s | 8.7 / 2.5 GB |
| | on | 77,571,932 (-2.23%) | 33,802,914 (-4.98%) | 22.1 s | 8.4 s | 8.7 / 2.9 GB |

Times are the better of two runs, memory the larger. Every block of every flagged
archive was coded from the table: 8 and 4 blocks in default mode, 31 and 16 in the
clustered layout that `--max` chose.

- The whole gain of the quality stream arrives in the archive: 1.1 to 1.3% of a
  default archive and 2.2 to 2.8% of a `--max` one, where sequence is smaller.
- **Compression costs CPU.** On SRR30762237 in default mode, user time goes from
  50 to 77 s: about 11 s is the table's coder, which runs on every block beside
  today's (18 s, as before, for a stream that is then dropped), and about 12 s is
  fitting the table, once a file. A build that skipped the comparison, and with
  it the guarantee that no block is larger, took 58 s; the code has no such switch.
- **In wall time it costs 0 to 3.4 s.** A streaming compressor fits the table (1.7 s
  on 32 threads) and codes its first block both ways while the reader parses on,
  so SRR30762237 takes the same time with the flag as without (12.7 to 14.0 s
  against 13.4 to 13.8 s over twelve runs each; it was 17.2 s before the two were
  overlapped). DRR174812 has four blocks and less reading to hide that behind,
  and takes 1.4 s more. Under `--max` the fit and the both-ways coding are not
  overlapped with anything, and cost 1.6 to 3.4 s.
- **Decompression is not faster in wall time when there are more threads than
  blocks, and can be slower** (SRR30762237, 8 blocks, to `/dev/null` at 32
  threads: 9.3 s without the table, 10.2 s with it). A block's adaptive quality
  used to decode beside its sequence; quality coded from the table waits for the
  sequence. Total CPU does fall: 95 to 72 s of user time in that run, and with
  fewer threads the wall time follows, 13.2 to 12.9 s at 8 threads and 70.5 to
  54.4 s at one.
- **The clustered layout's reader holds more.** Decompressing a `--max` archive
  with a table peaked 0.4 to 0.9 GB higher, since the quality blocks need the
  decoded reads beside them.

### What was and was not checked

Checked, in the test suite unless a command is named:

- round trips with the flag for single-end, paired files, interleaved input, blocks
  that mix the two coders, a table beside long-read blocks in mode 7, empty and
  tiny input, variable and zero-length reads, lossy binning, and the clustered
  layout in original and clustered order;
- every reader: streaming, split, record and parallel-record readers, quality-only
  selection, recovery, `verify`, `inspect`, the projection API and the Python
  bindings, local and over HTTP ranges;
- one damaged copy of the table decodes; both damaged is an error; another file's
  table is an error, with and without the header rewritten to name it, and so is a
  block relabelled to name it;
- with both copies damaged, `--recover` returns the blocks that do not need the
  table and no read from one that does;
- archives written without the flag are the same bytes as those of `main` at
  2ac196e, the commit this was built on: a generated corpus under nine option
  sets (`--shared-reference` among them), single-end, paired, interleaved,
  Nanopore and HiFi inputs, in default mode and `--max`, and standard input (37
  cases, `fqxv` binaries compared);
- the same bytes at 1, 8 and 32 threads with the flag, plain and clustered layouts;
- v0.8.1's binary refuses a flagged archive of either layout with the message
  above, and still reads archives written without the flag;
- the container fuzz target, seeded with two fixtures that have a table, for
  8 x 300 s;
- each of a table frame's three checks alone, the footer's agreement with the
  header, both copies in `verify --quick`, the tie that keeps today's stream, a
  stream whose method or reads-per-spot byte lies, a read longer than the vector
  coders take, and a clustered quality block beside reads, a flip bitmap or a
  permutation that do not fit it.

Not checked: ARM; `--estimate`, which does not model the table.

### Whole runs, with the shared reference

The default mode before and after the table came to it, 32 threads, one run each.
ERR13510779 is NovaSeq X DNA (15.2 million pairs, 2x151), DRR174812 NovaSeq 6000 RNA
(14.7 million pairs, 2x150), both whole. SRR453566 has full-range qualities.

| input | | archive | quality | compress: wall, CPU, RSS | decompress: wall, CPU, RSS |
| --- | --- | --- | --- | --- | --- |
| ERR13510779 | before | 582,245,242 | 159,614,847 | 145 s, 1,657 s, 22.6 GB | 24.1 s, 304 s, 16.5 GB |
| | after | 570,782,320 (-1.97%) | 148,151,890 (-7.18%) | 118 s, 1,680 s, 22.4 GB | 26.2 s, 218 s, 17.5 GB |
| DRR174812 | before | 425,509,616 | 266,770,763 | 111 s, 1,126 s, 16.8 GB | 15.9 s, 203 s, 14.9 GB |
| | after | 412,258,824 (-3.11%) | 253,519,936 (-4.97%) | 87 s, 1,153 s, 16.9 GB | 17.9 s, 129 s, 16.1 GB |
| SRR453566 | before | 357,966,695 | 284,258,851 | 31 s, 292 s, 6.8 GB | 14.1 s, 78 s, 6.1 GB |
| | after | the same bytes | | 30 s, 286 s, 6.9 GB | 13.9 s, 78 s, 6.0 GB |

- **A first-block table lasts a whole run.** By tenths of the file, quality took 92.5 to
  92.9% of the adaptive coder's bytes on ERR13510779 and 94.8 to 95.3% on DRR174812,
  with no trend; the worst single block took 93.0% and 95.3%. Each is one sample's
  reads. A file of several hundred million pairs, or one joined from several lanes, was
  not measured. There the per-block choice still keeps every block no larger.
- **Compression costs about 2% more CPU.** The wall times are single runs and differ by
  more than the table can explain.
- **Decompression takes 28 to 36% less CPU but 2 s more wall time** on 32 threads,
  because quality now waits for its block's bases, and about 1 GB more memory.

## Costs and limits

- **CPUs without AVX2 or NEON.** The scalar decoder runs at 30 to 57 MB/s where the
  shipped coder runs at 48 to 108, so they decode these archives more slowly than
  today's. 64-bit ARM has a NEON path in both directions (#386). Its speed is not
  recorded here: it was written without ARM hardware, and tested under emulation.
  The `qtable-neon` CI job runs its tests and the benchmark, beside the scalar coder
  and the shipped one, on Linux and Apple ARM machines.
- **Gather instructions are not the way to do the lookups.** A version using
  them ran at half the speed on the two CPUs tried that carry the microcode
  fix for the Downfall flaw (Gold 6240R, Gold 6326), and no faster on the
  Gold 6526Y, which does not.
- **One table per file.** Coding a run with another run's table was 15% larger
  than the shipped coder on the one pair tried. Within a file, a table from the
  first block gave 18% more quality bytes than one from an even sample on one
  run of 48 ([Where the table comes from](#where-the-table-comes-from)).
- **Quality waits for sequence.** A block's quality can no longer be decoded
  beside its sequence, so with idle cores decompression gains nothing in wall
  time, and a quality-only read of such an archive decodes sequence too.
- **Compression codes quality twice** while each block keeps the smaller stream.
- **The fitter uses `exp`.** Its output could differ between platforms. A
  shippable fitter needs a fixed-point sigmoid so the same file gives the same
  archive anywhere.
- **Encoder memory.** The prototype reserves a worst-case stream buffer per
  block. A real encoder should grow it.

### Full-range qualities

Tried on a HiSeq run with 38 quality values (SRR453566, one million pairs of
2x101). The shipped coder spends 1.983 bits a quality there. The best simple
context for this layout, the exact values at `±s` plus the cycle, cannot go
below 1.877 bits before its table, and that table would cost about 0.06 bits
more on this sample. Those are in-sample lower bounds, not coded sizes, and
they already leave at most a few percent. Quality is 56% of that archive, so
it matters, but this method is not the way to get it. Eight-value binned
qualities were not tried.

## Implementation plan

Each step is a pull request that can be reviewed alone.

1. **Codec crate:** the scalar coder and the fitter with a fixed-point
   sigmoid. Done.
   *Accept:* round trips under proptest for one and two reads per spot,
   variable lengths and empty input; a fuzz target finds no panic or oversized
   allocation; no floating point in decode; the same table at any thread
   count.
2. **SIMD paths:** AVX2, AVX-512 and NEON behind runtime detection. Done.
   *Accept:* byte-identical to the scalar coder in both directions; within 10%
   of the speeds above.
3. **Container:** method byte and table frame, behind a hidden flag. Done:
   [Format](#format), [In the container](#in-the-container).
   *Accept:* the previous release refuses the archive cleanly; existing modes
   give the same bytes; a damaged table frame is an error, never wrong
   qualities.
4. **The default for four-value input,** with benchmarks on whole files. Done for short
   reads in their original order, except for CPUs without a vector path (neither AVX2 nor
   NEON): the method is chosen whatever the CPU, so that the same input gives the same
   archive everywhere, and those CPUs decode it more slowly than before.
   *Accept:* never larger than today's quality stream on the 48-run corpus;
   decode no slower than today on a CPU without AVX2, or the method is not
   chosen there. What step 3 left to settle is under [With the shared
   reference](#with-the-shared-reference) and [Whole
   runs](#whole-runs-with-the-shared-reference). Every block is still coded twice.

## Decisions needed

Settled before step 3: build it; sixteen lanes; the table frame twice; not chosen by
default; single-end and paired input both. As they were put:

1. **Is it worth building?** Recommend yes: 7 to 11% of quality and roughly
   two to three times the decode speed on x86, for a method that needs no GPU and no
   pretrained model.
2. **Sixteen lanes, fixed in the format?** Recommend yes. AVX2 loses 0 to 4%
   against a stream laid out for eight lanes, and AVX-512 gains 15 to 35% over
   AVX2.
3. **How is the table protected?** Recommend storing the table frame twice.
4. **What about CPUs without AVX2?** Recommend not choosing the method by
   default until a NEON path exists, and writing that path before step 4.
5. **Paired input only at first?** The prototype codes pairs. Recommend
   single-end support in step 1, since it only removes contexts.

## Not measured

A file of hundreds of millions of pairs, or joined from several lanes; ARM;
any binned alphabet other than four values; the cost of fitting with a fixed-point
sigmoid. Single-end and variable-length input and the interaction with `--max` are
now covered by tests, and `--max` by the measurements above.

## Reproducing

The container's numbers: `cargo run --release -p fqxv --example qtable_sample --
fastq R1.fastq R2.fastq` for the table's placement, and `fqxv compress
--static-quality` with `fqxv info --json` for the rest.

The prototype is throwaway and is not in the repository. It needs a FASTQ
pair split into quality, base and length arrays. It has a fitter that writes a
table, and a coder that takes the arrays and a table and prints one JSON line
with the coded size, the three decoders' verdicts and the speeds, next to the
shipped coder's on the same reads.
