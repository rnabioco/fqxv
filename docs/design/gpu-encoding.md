# GPU Encoding for Learned Quality Models

Design and measurement round for running a learned quality model on a GPU when
compressing. **Nothing here ships**: no format change, no code in the
workspace. The numbers come from three throwaway probes (a Rust CPU kernel, a
CUDA kernel, a PyTorch kernel) run against the prototype weights from the
learned-model study (#344).

Mode names are those of releases up to 0.8: "default" is now `--fast`, and `--max` is now
the default.

> **Recommendation: do not build GPU encoding.** On Revio, the one platform
> where a pretrained network is worth shipping, a GPU can remove at most
> **11%** of compress wall-clock at the default level and **7%** at `--max`,
> because sequence coding, not quality inference, is what the encoder waits
> for. Decode has to run the same model on the CPU either way, and a model
> small enough to decode on a CPU is small enough to encode on one. Against
> that saving stand a GPU runtime to package, a code path CI cannot execute,
> and an integrity risk that only a full CPU decode removes, which costs the
> time the GPU saved.
>
> What is worth doing, if a learned model ships at all, is fixing four things
> in the format first (integer-exact inference with a no-overflow rule, state
> reset per read, per-block lanes with a length table, model identity). They
> are cheap, they are what CPU decode needs, and they keep GPU encode and GPU
> decode possible later without another format change.

## Scope

#344 found one clear candidate for a pretrained network: Revio binned quality,
14–17% smaller than today's quality stream on unseen runs with a 17k–46k
parameter GRU. NovaSeq is better served by a hand-built context model without
weights, and every other platform transfers badly. This document is therefore
about Revio-class models: one GRU layer of width 16–64, integer-only
inference, 7 quality symbols.

Three claims were on the table before this round, to be tested rather than
assumed:

1. When encoding, the whole read is known, so a GPU can compute probabilities
   for many reads at once and leave entropy coding to the CPU.
2. An archive can be bit-identical whether a GPU or a CPU produced it.
3. Decode needs many interleaved streams per block so that each network step
   becomes a batched matrix product, and that has to be settled in the format.

Claims 1 and 2 hold. Claim 3 does not hold as stated: batching reads did not
speed the CPU kernel up, so the format needs independent lanes for threads,
not interleaving for SIMD (see [CPU kernel](#cpu-kernel)).

## Measurements

Everything in this section was measured unless a line says *estimated*.

**Setup.** CPU: Xeon Gold 6240R (Cascade Lake, AVX-512 VNNI), 16 physical
cores / 32 hardware threads allocated. GPU: one NVIDIA A30 (24 GB), CUDA 13.0,
driver 580. Data: `revio_wgs.fastq`, 200,000 reads, 1,002,253,229 quality
values, 7 distinct values, mean read length 5,011, longest 23,097. Models: the
study's `revio-lite16/32/64` checkpoints (16.7k / 24.8k / 45.8k parameters),
exported to integers by the study's exporter. These three were trained on the
leading reads of this same file, so their sizes below are for comparing
variants with each other; the ratio claims against fqxv are #344's held-out
ones.

**Probes.** All three compute, for every quality value, the triple the entropy
coder needs (cumulative frequency, frequency, total), and reduce the triples to
one position-weighted 64-bit checksum.

- `qprobe` (Rust): a scalar reference that accumulates in 64 bits and counts
  any sum that would not fit in 32; an AVX2 kernel; an AVX-512 VNNI kernel.
  The vector kernels process N reads in lockstep, stage by stage.
- `qgpu` (CUDA C++): one GPU thread per read runs the whole read. Integer
  arithmetic only, unsigned accumulators, no floating point.
- `qtorch` (PyTorch): the same network as batched tensor operations, one set
  of operations per time step, standing in for a framework runtime.

Unlike the study prototype, the probes treat every read independently: hidden
state and previous quality reset at the read start, the base window clamps at
the read's ends, and homopolymer runs do not cross reads.

### Exactness

| Check | Result |
|---|---|
| Scalar reference vs AVX2 vs AVX-512, 1 to 32 threads, 1 to 128 reads in lockstep | identical checksums |
| CPU vs CUDA A30, all 1.0e9 values, each of the three models | identical checksums (`569f391ceb28519c`, `50799efc891cd4c8`, `cf473ca089b2294c`) |
| CUDA across 1, 4, 10 and 40 launches of the same file | identical |
| PyTorch with float64 matrix products | identical to CPU on 2e7 values |
| PyTorch with float32 matrix products | **different checksum**, same reported size to five digits |
| 32-bit overflow in any accumulated sum (reference, 2e7 values, lite32) | 0 |
| Largest sums seen (lite32): recurrent, base projection, output | 2^28.5, 2^26.5, 2^28.5 |
| Worst case over all inputs, from the weights alone: lite16 / lite32 / lite64 | 2^28.5 / 2^28.8 / 2^30.2 |
| Hidden state magnitude | never above 4096 |

Two things follow. Integer inference on a GPU is bit-identical to the CPU with
no special effort, provided the kernel is written in integers. And the float32
row is the failure to design against: it produces a stream of the right size
that no CPU decoder can read.

The worst-case row matters more than the observed one. The prototype's AVX2
path narrows with a saturating pack and its scalar path with a truncating
cast; they agree only because no value ever leaves range. That is provable
from the weights (row L1 norm times the largest possible input), and lite64 is
within a factor of 1.7 of the limit.

### Cost of making reads independent

| Variant (lite32) | Size against per-read reset |
|---|---|
| State carried across reads, as in the prototype (2e7 values) | −0.05% |
| Reset every 8192 positions within a read | +0.02% |
| every 4096 | +0.15% |
| every 2048 | +0.39% |
| every 1024 | +0.87% |
| every 512 | +1.78% |

lite16 and lite64 behave the same (+1.4% and +0.9% at 1024). Per-read
independence is free. Resetting inside reads is cheap down to about 4096.

### CPU kernel

MB of quality values per second, one thread, 5e7 values:

| | lite16 | lite32 | lite64 |
|---|---|---|---|
| AVX2, one read at a time | 2.88 | 1.86 | 0.76 |
| AVX2, 32 reads in lockstep | 2.97 | 1.89 | 0.83 |
| AVX-512 VNNI, 32 reads in lockstep | 3.07 | 1.72 | 0.89 |
| Study prototype, single stream (#344) | – | 1.45 | 0.63 |

Whole file, lite32, AVX2: **28.9 MB/s on 16 threads, 34.6 MB/s on 32** (16
cores). On 16 threads lite16 reaches 46.0 MB/s and lite64 12.9 MB/s.

Where one lite32 step goes: input sums and base-window projection 40%, gate
activations 29%, recurrent matrix product 18%, output layer and frequencies
12%. Caching the input rows that change slowly along a read gave +12% (1.88 to
2.10 MB/s) with identical output.

So:

- **Lockstep batching does not help** at this model size (+2% lite32, +9%
  lite64). The recurrent product is under a fifth of the time and the kernel
  is limited by throughput, not by the dependency chain. Issue #344's first
  route to faster decode is not supported for the encode-shaped kernel.
  Decode adds the coder's symbol search to the recurrence and was not probed.
- AVX-512 is not a win on this CPU.
- The two largest stages are table gathers and row sums. Both are set by the
  model's definition (activation tables, eight input tables, a 9-base window),
  not by kernel tuning. A faster CPU kernel means changing what is trained,
  which has to happen before weights ship.
- Threads scale linearly on physical cores.

### GPU kernel

MB/s of quality values, kernel time only, A30, whole 1.0e9-value file:

| Reads per launch | lite16 | lite32 | lite64 |
|---|---|---|---|
| 200,000 (whole file) | 547 | 216 | 81 |
| 50,000 (one 256 MiB block of this file) | 312 | 146 | 56 |
| 20,000 | – | 65 | – |
| 5,000 | – | 25 | – |
| any, with state reset every 1024 | 500 | 194 | 73 |

- The earlier guess of "several hundred MB/s" holds for lite16, is 216 MB/s
  for lite32, and is 81 MB/s for lite64.
- Throughput depends on the number of independent chains in flight. A GRU step
  cannot start before the previous one ends, so a launch takes at least the
  longest read's steps. Below about 50,000 chains throughput falls roughly
  in proportion.
  Ordinary Revio reads are 15–20 kb, three to four times longer than this
  file's, so a block holds about 18,000 reads and would run near 60 MB/s
  (*estimated* from the 20,000 row).
- Either pooling several blocks into one launch or resetting state inside
  reads restores full throughput. The second is a format property.
- Transfers are not a constraint: 3.0 GB of inputs up in 0.30 s, 8.0 GB of
  triples down in 0.31 s. Device memory was 10.8 GiB for 1.0e9 values, about
  11 bytes per value.
- One A30 does the work of about 115 CPU threads on this kernel.
- A tuned kernel (several GPU threads cooperating on one read's matrix
  product) could be faster. Not measured.

The PyTorch probe, exact with float64 products, ran at **12 MB/s** on the same
GPU with resets every 1024 (2e8 values), against 194 MB/s for the hand-written
kernel: 16 times slower, and no faster with float32. Without resets it ran at
2.2 MB/s. Per-step framework overhead dominates.

### Where compress time goes today

fqxv at `origin/main` (0.8.1, `320cbe9`) on the same file and cores:

| | Wall | Notes |
|---|---|---|
| compress, 16 threads | 192.5 s | 2,217 CPU-seconds; 5.2 MB/s of quality values |
| compress, 32 threads | 181.2 s | 4 blocks |
| compress `--max`, 16 threads | 407.1 s | |
| decompress, 16 threads | 20.4 s | 49 MB/s of quality values |

Archive: 92.3 MB, quality 35.0 MB (37.9%). With `--max`: 62.9 MB, quality
35.0 MB (55.6%). Today's quality coder runs at about 78 MB/s per thread
(#344), so it accounts for roughly 13 of those 2,217 CPU-seconds. Compress
time on Revio is sequence coding.

Other CPU stages a GPU pipeline would keep, per thread: deriving homopolymer
features 185 MB/s; range-coding the triples 105 MB/s (a plain division-based
coder, 0.19% over the ideal size).

## Does GPU encoding pay?

Put the learned model (lite32) into the measured pipeline, 1.0e9 values, 16
cores:

| | Compress | Compress `--max` | Decompress |
|---|---|---|---|
| Today | 181 s | 407 s | 20 s |
| Learned quality on CPU | about 210 s (+29 s) | about 442 s (+35 s) | about 50–55 s |
| Learned quality on GPU | about 187 s (+5 to 7 s) | about 413 s | about 50–55 s (CPU) |
| GPU saves | **11%** | **7%** | nothing |

The CPU rows are *estimates* that add the measured kernel time to the measured
baseline. They are upper bounds: the baseline keeps only 11.5 of 16 threads
busy on average, and independent reads can use the idle ones.

What the model buys is 14–17% of the quality stream (#344), which is 5–6% of
this archive at the default level and 8–9% at `--max`. That gain comes from
the model, not from the GPU.

Three reasons the answer is no:

1. **The encoder is not waiting for quality.** Sequence coding sets the pace
   at 5 MB/s; the CPU kernel is six times faster than that on the same cores
   and the GPU forty times. The GPU would sit idle 97% of the run.
2. **The codec is symmetric.** Decode must work on a CPU, so the model has to
   be small enough to decode there, and then it is small enough to encode
   there. A GPU can only make encode faster than decode. The cost users will
   notice is decode going from 20 s to about 50 s, and GPU encoding does
   nothing for it.
3. **Integrity.** If the GPU computes one frequency differently from the CPU,
   the archive is undecodable from that read onward, and nothing in the
   encoder notices. A known-answer test and sampled cross-checks catch
   systematic faults; only a full CPU decode (`compress --verify`) catches
   everything, and that costs exactly the CPU time the GPU saved.

When to revisit:

- Revio sequence coding becomes five or more times faster, so that quality
  inference is the larger half of compress.
- A use where encode is much heavier than decode. Per-file fine-tuning
  (#344: a few further points on NovaSeq) is the real candidate: training is
  float work that a GPU does and a CPU cannot, and only the final quantised
  weights need to be exact. That is a different design from this one.

The rest of this document records the design that would be built, because the
format requirements apply to a CPU-only learned model too.

## Design

### Exactness contract

Called QNN-1 below. It is a property of the model specification, not of any
backend.

1. **Integers only, 32 bits at most.** Inference uses add, subtract, 32-bit
   multiply, arithmetic right shift by a constant, clamp, max, table lookup
   and one unsigned 32-bit division per position. No floating point anywhere,
   including building activation tables: sigmoid, tanh and exp tables are data
   in the weight blob at their final resolution. No 64-bit values, so the same
   specification can be written in CUDA, WGSL, AVX2 or scalar Rust. The
   prototype's frequency normalisation divides 2^32 by a sum and needs 64
   bits; it is replaced by `0xFFFF_FFFF / tot`.
2. **No overflow, by construction.** A model is valid only if a static check
   over its weights proves that no intermediate value can leave the signed
   32-bit range for any input: per row, the sum of absolute weights times the
   largest possible operand, for the recurrent, base-projection and output
   products, plus the gate product. The exporter enforces it and a unit test
   re-checks every built-in model. With that guarantee, wrapping, saturating
   and wider accumulation are indistinguishable, so `vpmaddwd`, `vpdpwssd`, a
   saturating pack, a GPU's 32-bit integers and a float64 matrix product all
   agree. The alternative, "sums wrap modulo 2^32", is also well defined but
   rules out saturating and float64 implementations and makes any future
   narrowing a hazard.
3. **Defined shifts and casts.** Right shift of a negative value is floor
   division. Signed overflow is undefined in C and CUDA, so the GPU kernel
   accumulates in unsigned and casts.
4. **Order-free sums.** Under rule 2 the order of additions cannot matter, so
   any vector width, batching or thread split gives the same integers.
5. **Fixed-total frequencies.** Each position's frequencies sum to exactly
   2^16, every symbol at least 1, with the remainder assigned by a stated
   integer rule (to the first largest symbol). The prototype's total varies by
   position, which forces a division per symbol in the decoder.
6. **Per-read features.** Position, read length, distance to the end, the
   base window and homopolymer run are functions of one read's bases and
   length only.
7. **Golden vectors.** Each built-in model has a fixed input and the checksum
   of its triples in the repository. Every backend must reproduce it.

Measured support: the exactness table above. Rule 2 held for all three study
models without retraining.

### Runtime choice

| | CUDA, driver API loaded at run time | wgpu (WGSL compute) | ONNX Runtime or another framework |
|---|---|---|---|
| Exact integers | yes (measured) | yes by specification; depends on driver shader compilers | only by routing integers through float64 (measured exact) |
| Speed, lite32 | 216 MB/s (measured) | unmeasured; same kernel shape | 16 times slower (measured with PyTorch) |
| Hardware | NVIDIA only | Vulkan, Metal, DX12 | whatever its providers cover |
| Build | none if the compiled kernel (PTX text) is checked in; `nvcc` only to regenerate it | about 200 more crates; an MSRV that moves faster than this workspace's | a C++ shared library of hundreds of MB with its GPU provider |
| bioconda | works where the user has a driver; no CUDA build dependency | needs a Vulkan loader at run time | a GPU variant of the package, or none |
| PyPI wheels | not affected: the bindings decode only | same | same |
| Static musl binaries | cannot `dlopen`; feature compiled out | same | not possible |
| CI without a GPU | cannot execute the kernel | can, on a software Vulkan driver | CPU provider only |
| Long-running kernels | fine | at risk from driver watchdogs; needs launches split by time | n/a |
| Maintenance | one kernel of about 150 lines, one generated artefact, a thin loader | shader plus a large moving dependency | version-coupled to a third-party runtime |

If it were built: **CUDA through the driver API, loaded with `dlopen` at run
time, behind an off-by-default cargo feature, with the PTX checked in.** No
build-time or link-time CUDA dependency, nothing new in the default binary,
and the hardware that Revio sites have. wgpu's one real advantage is that CI
can run it; it does not outweigh the dependency. A framework runtime is ruled
out by the measurements.

Whatever the runtime, the GPU path is an accelerator for a computation the CPU
defines. It never has its own model, format or output.

### Pipeline

```text
FASTQ ─ parse ─ block ─┬─ names ───────────────────────────── CPU
                       ├─ sequence ────────────────────────── CPU (the pace)
                       └─ quality: features ── inference ── entropy coding
                                     CPU        GPU or CPU        CPU
```

- A block submits its quality job (bases, qualities, read lengths) to one GPU
  worker thread as soon as the block is formed, then codes names and sequence.
  It collects the triples when it needs them. Sequence coding takes tens of
  seconds per block and inference about two, so the overlap is natural.
- The worker pools jobs from several blocks into one launch, up to a memory
  budget, because throughput follows the number of chains (216 MB/s for the
  whole file against 146 MB/s per block). Pooling cannot change the output:
  each read's triples depend on that read alone.
- **Memory.** About 11 bytes per quality value: a 256 MiB block needs 2.9 GB.
  The worker sizes launches to half of free device memory and splits a block
  across launches at any read boundary when it must.
- **No GPU.** The CPU kernel runs. Same bytes.
- **Failure mid-run.** Any device error (out of memory, device lost, a failed
  cross-check) makes the worker recompute that launch's reads on the CPU,
  disable the GPU for the rest of the run and warn once. Same bytes, slower.
- **Trust.** The worker runs the golden vector on the device before first use
  and recomputes a sample of reads per launch on the CPU. Neither is a
  guarantee; see reason 3 above.
- The entropy coder stays on the CPU, per lane, in parallel. At 105 MB/s per
  thread it is never the constraint.

### What the format must fix now

None of this is GPU-specific. It is what a CPU decoder needs, chosen so that a
GPU encoder or decoder can be added later without touching the format.

1. **QNN-1** as above, with a specification version byte.
2. **Chain = read.** State resets at every read start. Free (−0.05%), and it
   is what makes any parallelism possible.
3. **Optional reset interval `S`** in the block's quality header (`0` = none).
   The decoder cost is one comparison. It lets an encoder trade 0.15% (4096)
   for full GPU throughput on long reads and bounds how far a decode error can
   run. Default 0.
4. **Lanes.** A block's reads are split into `W` lanes by a pure function of
   (read lengths, `W`): whole reads, equal cumulative bases, the rule quality
   modes 5 and 6 already use. Each lane has its own coder and its own
   byte-aligned substream; the header carries `W` and `W` byte lengths.
   - Separate substreams, not word-interleaved ones. Threads need to slice the
     payload without parsing it, a GPU decoder needs random access to each
     lane, and no SIMD benefit was measured that would call for interleaving.
     A CPU decoder can still step several lanes in lockstep in one thread.
   - Number of lanes: `W` is chosen by the encoder per block, 1 to 65,535.
     Default 256 (or the read count if smaller). At about 7 bytes per lane for
     the coder flush and the length, that is under 2 KB on a block whose
     quality stream is several MB, about 0.02% (*estimated*). It exceeds any
     thread count, and blocks multiply it.
   - A GPU decoder would want thousands of lanes in flight. The same field
     allows it at about 1% overhead; an archive written that way still
     decodes on a CPU.
5. **Coder arithmetic in 32 bits** with the fixed 2^16 total, so a lane can be
   decoded by one GPU thread as well. The existing carryless range coder in
   `fqxv-range` qualifies.
6. **Model identity.** The block header names the model by id and by a CRC of
   its canonical weight blob. Models are built into the binary (tens to
   hundreds of KB each). A released id is never changed or removed. Id 0 is reserved for a
   future model carried inside the archive.
7. **Gating.** A `required_features` bit, so an older reader refuses at the
   header, plus a critical header record listing the model ids the archive
   uses, so a reader lacking one refuses before any block.
8. **Fallback per block.** A block with a quality value outside the model's
   alphabet, or one the existing coder codes smaller, uses the existing mode.
   Today's coder is fast enough to trial on every block.

Proposed header for the new quality mode, after the existing
`version | binning | mode | k | syms[k]` prefix:

```text
[1] spec        (QNN specification version, 1)
[v] model_id
[4] model_crc
[v] S           (state reset interval, 0 = per read only)
[v] W           (lane count)
[v] lane_len × W
lens            (the existing read-length array)
payload         (lanes concatenated)
```

### CLI

- Whether the learned model is used is the only choice that changes the
  archive. It should follow platform detection and effort level, with one
  advanced override: `--learned-quality <auto|off>`.
- `--gpu <off|auto|require>`, advanced, default `off` at first, also
  `FQXV_GPU`. It never changes the bytes. `require` fails if no device passes
  the golden vector. `--gpu-memory <bytes>` caps the budget.
- `decompress` gains nothing. `info` shows the quality model's name and id.
- One log line at start names the device and the golden-vector result; one
  warning if the GPU is abandoned mid-run.

### Determinism

The archive is a function of the input and the parameters. It does not depend
on thread count, on device, on how blocks were pooled into launches, or on
whether the GPU failed part-way, because triples are a pure function of one
read, lanes are a pure function of read lengths and `W`, and whether to use
the model is decided from the input and the parameters alone. Three choices
that would break this are ruled out: choosing the model because a GPU is
present, sizing lanes from the thread count, and any floating-point step.

### Testing without GPUs in CI

- The scalar reference is the oracle. Property tests hold every CPU vector
  backend to it, as for `fqxv-rans`, including self-skip when the CPU lacks
  the feature.
- The static no-overflow check runs on every built-in model.
- Golden vectors per model, and a cross-release fixture archive per model id.
- The GPU worker sits behind a backend trait. A mock backend that returns CPU
  results, wrong results, or an error on the n-th launch tests pooling,
  memory splitting, cross-check failure and mid-run fallback, and asserts the
  archive is byte-identical to the CPU-only one in every case.
- The kernel body is written in the C subset that also compiles for the host,
  so a test can run the kernel's source against the reference on a CPU. That
  tests the kernel's logic, not the GPU compiler.
- The real device is covered by the golden vector at every start, the sampled
  cross-check, and a release-checklist job on a cluster GPU that compresses
  with `--gpu require` and compares the archive byte for byte with the CPU
  one. CI never executes the GPU path, and that is a standing cost of this
  feature.
- The fuzz target for the new mode runs CPU-only.

## Phases

**Phase 0: go/no-go measurement. Done; this document.** The bar for GPU
encoding: at least 25% off end-to-end Revio compress wall-clock against the
CPU-only learned encoder on the same 16 cores. Measured upper bound: 11%
default, 7% `--max`. **No-go.**

**Phase 1: freeze QNN-1** (only if a learned Revio model is approved; that is
#344's decision, not this document's). A new leaf crate holding the scalar
reference, the static bound check, the weight-blob format and golden vectors;
weights retrained under per-read reset and the fixed-total rule.
Acceptance: no floating-point arithmetic in the crate; every built-in model
passes the bound check; held-out Revio size within 0.2% of the prototype's.
Before freezing, measure a gather-free activation (piecewise-linear sigmoid
and tanh) and a smaller input stage, since those two stages are 69% of CPU
time and cannot change after weights ship.

**Phase 2: the quality mode, CPU only.** Lanes, header, feature bit, AVX2
kernel behind run-time detection, keep-the-smaller trial against modes 5 and
6, fuzz target, cross-release fixture.
Acceptance: byte-identical archives at 1, 4, 16 and 32 threads; SIMD equals
scalar under proptest; at least 25 MB/s of quality values on 16 cores in both
directions (the encode-shaped kernel measured 28.9); never larger than the
existing mode on any block of the corpus.

**Phase 3: GPU encode. Not planned.** To be reconsidered only if the Phase 0
bar is re-measured and met. It would be: (a) the kernel, loader and golden
vector behind a cargo feature, accepted when the archive is byte-identical to
the CPU one on three Revio runs and throughput is at least 150 MB/s for a
lite32-class model on an A30; (b) pooling, memory budget and fallback,
accepted when the mock-backend tests pass and an injected device error
mid-run still yields the identical archive; (c) the release-checklist GPU job.

## Open decisions

1. **Build GPU encoding?** Recommendation: no. Revisit on the two conditions
   above.
2. **Ship a learned Revio model at all, and at which level?** It trades 5–9%
   of the archive for decode about 2.5 times slower. Recommendation: only
   under `--max` at first.
3. **Model width.** Same-run sizes: lite32 is 1.6% smaller than lite16, lite64
   0.8% smaller than lite32. CPU speed 2.97 / 1.89 / 0.83 MB/s per thread.
   Recommendation: lite32; lite64 costs 2.3 times the time for 0.8%.
4. **Activations.** Table lookups cost 29% of CPU time. Recommendation:
   measure piecewise-linear activations before freezing QNN-1.
5. **Reset interval.** Recommendation: put the field in the header, default 0.
6. **Lanes.** Recommendation: separate substreams with a length table; default
   256, maximum 65,535.
7. **Overflow rule.** Recommendation: prove no overflow per model, rather than
   define wrapping.
8. **Entropy coder for lanes.** Recommendation: the existing range coder with
   a fixed 2^16 total; consider rANS only if decode profiling asks for it.
9. **Where weights live.** Recommendation: built into the binary, named by id
   and CRC, feature bit and critical header record; reserve id 0 for weights
   carried in the archive.
10. **Runtime, if ever built.** Recommendation: CUDA driver API loaded at run
    time, PTX checked in, cargo feature off by default.
11. **GPU trust policy, if ever built.** Recommendation: golden vector at
    start plus sampled cross-check, and document that `--verify` is the only
    complete check.

## Not measured

- A decoder. The CPU numbers are for the encode-shaped kernel; decode adds the
  coder's symbol search to each step.
- A tuned GPU kernel, wgpu, any GPU other than the A30, any CPU other than
  Cascade Lake.
- Typical 15–20 kb Revio reads. The file used has 5 kb reads, which flatters
  per-block GPU throughput.
- The compressed size under QNN-1's fixed-total frequencies and the lane
  overhead; both are estimated to be within 0.1%.
- Models trained on other runs. Speed does not depend on the weights; the size
  comparisons between variants might.

## Reproducing

The probes are throwaway and are not in the repository. They need the study's
checkpoints and exporter (#344), a FASTQ split into quality, base and length
arrays, and for `qgpu` only `nvcc`. Each prints one JSON line with the
checksum, the code length and the throughput; equality of checksums across
`qprobe ref`, `qprobe avx2`, `qprobe avx512`, `qgpu` and `qtorch` is the
exactness result.
