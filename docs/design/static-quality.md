# Static-table quality coding for four-value Illumina qualities

> **Status: proposal, not implemented.** Nothing here is in `fqxv` yet. The sizes
> and speeds come from a prototype that codes only the quality stream of paired
> NovaSeq reads. [Decisions needed](#decisions-needed) lists what has to be
> settled before code is written.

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

Not designed in detail. What it needs:

| item | note |
| --- | --- |
| a quality method byte | new, for blocks coded this way |
| a table frame | the four quality values and the rows that are not zero: about 9,000 to 11,000 of 65,250 rows |
| a rule for when it applies | four values or fewer; otherwise today's coder |

Every quality block of the file needs the table, so damage to the table frame
costs all quality. It is small: storing it twice costs about 40 KB. Blocks
stay independent of each other, so random access to quality needs only the
table.

## Costs and limits

- **CPUs without AVX2.** The scalar decoder runs at 30 to 57 MB/s where the
  shipped coder runs at 48 to 108. Until there is a NEON path, ARM would decode
  these archives more slowly than today's.
- **Gather instructions are not the way to do the lookups.** A version using
  them ran at half the speed on the two CPUs tried that carry the microcode
  fix for the Downfall flaw (Gold 6240R, Gold 6326), and no faster on the
  Gold 6526Y, which does not.
- **One table per file.** Coding a run with another run's table was 15% larger
  than the shipped coder on the one pair tried.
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
   sigmoid.
   *Accept:* round trips under proptest for one and two reads per spot,
   variable lengths and empty input; a fuzz target finds no panic or oversized
   allocation; no floating point in decode; the same table at any thread
   count.
2. **SIMD paths:** AVX2 and AVX-512 behind runtime detection.
   *Accept:* byte-identical to the scalar coder in both directions; within 10%
   of the speeds above.
3. **Container:** method byte and table frame, behind a hidden flag.
   *Accept:* the previous release refuses the archive cleanly; existing modes
   give the same bytes; a damaged table frame is an error, never wrong
   qualities.
4. **Opt-in flag, then the default for four-value input,** with benchmarks on
   whole files.
   *Accept:* never larger than today's quality stream on the 48-run corpus;
   decode no slower than today on a CPU without AVX2, or the method is not
   chosen there.

## Decisions needed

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

Whole files; single-end and variable-length input; ARM; any binned alphabet
other than four values; the cost of fitting with a fixed-point sigmoid; the
interaction with `--max` and reordering, where reads are not in file order.

## Reproducing

The prototype is throwaway and is not in the repository. It needs a FASTQ
pair split into quality, base and length arrays. It has a fitter that writes a
table, and a coder that takes the arrays and a table and prints one JSON line
with the coded size, the three decoders' verdicts and the speeds, next to the
shipped coder's on the same reads.
