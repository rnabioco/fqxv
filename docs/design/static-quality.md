# Static-table quality coding for four-value Illumina qualities

> **Status: steps 1 to 3 of the [plan](#implementation-plan) are implemented.** The
> coder is `fqxv-qtable`. The container reads archives that use it, and writes them
> only with the hidden `--static-quality` (`Params::static_quality`); nothing
> changes by default until step 4. The sizes and speeds under
> [Evidence](#evidence) come from a prototype that codes only the quality stream of
> paired NovaSeq reads. [In the container](#in-the-container) has what was measured
> on the code that is here, including two things that step 4 has to deal with.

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
- ARM. There is no NEON path, and the scalar decoder is slower than today's
  coder;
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
vector, AVX2 as two halves, and scalar code one lane at a time, all reading
the same bytes.

**6. Entropy coder.** Binary rANS: 14-bit probabilities, 32-bit state, 16-bit
renormalisation. There are two sets of sixteen states, each with its own word
stream, and step `t` of a batch uses set `t mod 2`. Within a round the lanes
that renormalise take the stream's next words in lane order. The encoder runs
the batches in reverse and writes each stream backwards; it needs no list of
decisions. Every state starts at 2^16 in the encoder, so a decoder ends there
too, and refuses a stream that leaves a state anywhere else or a word unread.

**7. Fitting.** Take 80,000 spots evenly spaced through the file. For each of
the three decisions, cycle three times over the six tables; for one table at a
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

The table is `Table::to_bytes`: the quality values, one bit a row saying whether it
is stored, and the three logits of each stored row. It was 19 to 42 KB on the 48
runs below. The same frames follow the header of the clustered layout (`--max`,
`--order any`), which has no footer. The byte-level layout is in
[the container format](container.md#quality-tables).

What was decided, and why:

| decision | why |
| --- | --- |
| A feature bit, not only a new method byte | The frames sit where a reader expects the first block. With the bit, the previous release stops at the header: `fqxv archive requires unsupported features (bits 0x20); upgrade fqxv`. Bits 3 and 4 are the [shared reference](shared-reference.md)'s and quality mode 7's. |
| The method is the quality stream's first byte | Every existing quality stream opens with `fqxv-fqzcomp`'s version byte, 2. `0x40` names this coder instead, so no byte is added to any stream that exists, and archives written without the flag are the same bytes as before. |
| The table's length and digest are in the header | The header is checked before anything else is read. A streaming reader then knows where both copies and the first block start, whatever has happened to a frame. |
| Two copies, back to back | A reader takes the first copy whose marker, CRC and digest all hold, so a pipe can use the second as easily as a file. The price is that damage longer than a table can take both. `verify` reports one damaged copy as damage; decoding goes on. |
| Every block names its table | A stream coded from the table carries the table's digest, and one that names another table is refused before a quality is decoded. Behind that are the coder's own end-of-stream checks and the block's digest of its decoded quality, so a table swapped in together with every digest that names it is still an error. |
| The stream holds no read lengths | They and the bases come from the block's sequence stream. Decoding quality alone therefore decodes that block's sequence too, as it already does for long reads. |
| Each block keeps the smaller stream | Both coders run on every block that the table can code, and a tie keeps today's. The table is written only if it pays for itself: in the first block of the plain layout, over all blocks of the clustered one, where everything is in memory. An archive made with the flag is then never larger than one made without, which is step 4's first acceptance test, at the cost of coding quality twice. |
| The table is fitted to the first block when streaming | A streaming compressor has to write the table before the second block is read. A buffered one (interleaved input, `--max`, `--order any`) fits it to an even sample of the whole input. See [Where the table comes from](#where-the-table-comes-from). |
| Lossy binning comes first | `--quality-bin` is applied before the fit and before coding, so a binned file with four values or fewer qualifies. |
| In the clustered layout, quality keeps the read's own direction | That layout stores some reads reverse-complemented and, today, their qualities reversed. A block coded from the table is coded forwards with the read's own bases, since the table knows cycles; the decoder turns the stored read back first. |
| A footer entry as well | A reader that sees only the archive's tail (`Index::from_suffix`) finds the table there, and one from before this change refuses the footer by its size. |

Not combined with: encryption (the table would have to be sealed, which needs a
reserved nonce in `fqxv-crypt`; the flag is ignored and the CLI refuses the pair),
more than two reads per spot, long reads (mean length over 500), and the long-read
layouts. A block with a fifth quality value keeps today's coder. So does a whole
file whose first block has more than four values. Blocks of long reads can share an
archive with the table when the input is buffered: they keep today's coder, mode 7
included, and the header then carries both feature bits. A table's size grows with
the longest read (67 KB for 600-base reads in the test suite), which the first
block has to pay for like any other.

Asking for the [shared reference](shared-reference.md) as well is an error, from
the library and the CLI. That layout codes quality without the bases on purpose,
so that quality can be read without the reference, and a stream coded from the
table needs its block's bases. It also has its own block writer and reader. Making
the two work together is a decision for whichever of them is turned on by default
second, since quality is half of a shared-reference archive.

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
  full length is not known. The first block of most of these inputs is also most
  of the input. This is the open question for step 4. If it matters, the fix is in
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
| SRR30762237, default | off | 324,080,782 | 84,639,936 | 13.7 s | 9.4 s | 3.8 / 4.4 GB |
| | on | 320,040,005 (-1.25%) | 80,599,124 (-4.77%) | 13.5 s | 10.3 s | 3.8 / 4.1 GB |
| SRR30762237, `--max` | off | 148,149,656 | 84,659,493 | 24.5 s | 14.0 s | 8.3 / 4.9 GB |
| | on | 144,078,710 (-2.75%) | 80,588,532 (-4.81%) | 26.6 s | 13.9 s | 8.3 / 5.7 GB |
| DRR174812, default | off | 157,931,297 | 35,563,476 | 7.9 s | 7.4 s | 1.9 / 2.2 GB |
| | on | 156,186,668 (-1.10%) | 33,818,812 (-4.91%) | 9.2 s | 8.5 s | 2.1 / 2.3 GB |
| DRR174812, `--max` | off | 79,341,969 | 35,572,966 | 21.3 s | 8.5 s | 8.4 / 2.5 GB |
| | on | 77,571,932 (-2.23%) | 33,802,914 (-4.98%) | 22.9 s | 8.5 s | 8.6 / 3.0 GB |

Times are the better of two runs, memory the larger. Every block of every flagged
archive was coded from the table: 8 and 4 blocks in default mode, 31 and 16 in the
clustered layout that `--max` chose.

- The whole gain of the quality stream arrives in the archive: 1.1 to 1.3% of a
  default archive and 2.2 to 2.8% of a `--max` one, where sequence is smaller.
- **Compression costs CPU.** On SRR30762237 in default mode, user time goes from
  50 to 77 s: about 11 s is the table's coder, which runs on every block beside
  today's (18 s, as before, for a stream that is then dropped), and about 12 s is
  fitting the table, once a file. With the comparison turned off (the
  `FQXV_STATIC_NO_COMPARE` environment variable, for measurement only, since it
  gives up the never-larger guarantee) it is 58 s.
- **In wall time it costs 0 to 2 s.** A streaming compressor fits the table (1.7 s
  on 32 threads) and codes its first block both ways while the reader parses on,
  so SRR30762237 takes the same time with the flag as without (12.8 to 13.8 s
  against 13.5 to 13.7 s over six runs each; it was 17.2 s before the two were
  overlapped). DRR174812 has four blocks and less reading to hide that behind,
  and takes 1.3 s more. Under `--max` the fit and the both-ways coding are not
  overlapped with anything, and cost 1.6 to 2.1 s.
- **Decompression is not faster in wall time when there are more threads than
  blocks, and can be slower** (SRR30762237, 8 blocks, to `/dev/null` at 32
  threads: 9.3 s without the table, 10.2 s with it). A block's adaptive quality
  used to decode beside its sequence; quality coded from the table waits for the
  sequence. Total CPU does fall: 95 to 72 s of user time in that run, and with
  fewer threads the wall time follows, 13.2 to 12.9 s at 8 threads and 70.5 to
  54.4 s at one.
- **The clustered layout's reader holds more.** Decompressing a `--max` archive
  with a table peaked 0.5 to 0.8 GB higher, since the quality blocks need the
  decoded reads beside them.

### What was and was not checked

Checked, in the test suite unless a command is named:

- round trips with the flag for single-end, paired files, interleaved input, blocks
  that mix the two coders, a table beside long-read blocks in mode 7, empty and
  tiny input, variable and zero-length reads, lossy binning, and the clustered
  layout in original and clustered order;
- the flag with `--shared-reference` is refused, by the library and by the CLI;
- every reader: streaming, split, record and parallel-record readers, quality-only
  selection, recovery, `verify`, `inspect`, the projection API and the Python
  bindings, local and over HTTP ranges;
- one damaged copy of the table decodes; both damaged is an error; another file's
  table is an error, with and without the header rewritten to name it, and so is a
  block relabelled to name it;
- with both copies damaged, `--recover` returns the blocks that do not need the
  table and no read from one that does;
- archives written without the flag are the same bytes as those of `main` at
  f082e3a, the commit this was built on: a generated corpus under nine option
  sets (`--shared-reference` among them), single-end, paired, interleaved,
  Nanopore and HiFi inputs, in default mode and `--max`, and standard input (37
  cases, `fqxv` binaries compared);
- the same bytes at 1, 8 and 32 threads with the flag, plain and clustered layouts;
- v0.8.1's binary refuses a flagged archive of either layout with the message
  above, and still reads archives written without the flag;
- the container fuzz target, seeded with two fixtures that have a table, for
  8 x 300 s.

Not checked: a whole run; NovaSeq X as a whole file (the 48 runs include it, as
slices); ARM; `--estimate`, which does not model the table.

## Costs and limits

- **CPUs without AVX2.** The scalar decoder runs at 30 to 57 MB/s where the
  shipped coder runs at 48 to 108. Until there is a NEON path, ARM would decode
  these archives more slowly than today's.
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

Each step is a pull request that can be reviewed alone. No user-visible change
until step 4.

1. **Codec crate:** the scalar coder and the fitter with a fixed-point
   sigmoid. Done.
   *Accept:* round trips under proptest for one and two reads per spot,
   variable lengths and empty input; a fuzz target finds no panic or oversized
   allocation; no floating point in decode; the same table at any thread
   count.
2. **SIMD paths:** AVX2 and AVX-512 behind runtime detection. Done.
   *Accept:* byte-identical to the scalar coder in both directions; within 10%
   of the speeds above.
3. **Container:** method byte and table frame, behind a hidden flag. Done:
   [Format](#format), [In the container](#in-the-container).
   *Accept:* the previous release refuses the archive cleanly; existing modes
   give the same bytes; a damaged table frame is an error, never wrong
   qualities.
4. **Opt-in flag, then the default for four-value input,** with benchmarks on
   whole files.
   *Accept:* never larger than today's quality stream on the 48-run corpus;
   decode no slower than today on a CPU without AVX2, or the method is not
   chosen there. Step 3 leaves it three things to settle: whole runs whose
   qualities drift away from the first block's table, whether to keep coding
   every block twice, and decompression that is no faster in wall time when
   cores are idle.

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

A whole run (the largest input so far is the first 4 million spots of one); ARM;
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
