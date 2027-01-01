# fqxv fuzzing

Coverage-guided [`cargo-fuzz`](https://rust-fuzz.github.io/book/cargo-fuzz.html)
targets over every public **decode** entry point. The invariant under test: a
decoder must return `Ok`/`Err` on *any* bytes — never panic or abort (the release
profile is `panic = "abort"`, so a panic is a crash).

This complements the in-tree proptest corruption harness
(`crates/fqxv/tests/corruption.rs`), which runs in normal CI: that harness
encodes valid data and mutates it (reaching deep quickly), while these targets
explore the raw byte space with coverage feedback (finding cases mutation won't).

## Targets

| Target | Entry point(s) |
| --- | --- |
| `container` | `fqxv::{decompress, decompress_recover, inspect, expected_reads, verify, Index, SequenceReader}` |
| `container_records` | `fqxv::{decompress_records_select, decompress_records_par_select, decompress_split}`, with a `StreamSelection` taken from the input |
| `rans` | `fqxv_rans::decode` |
| `tokenizer` | `fqxv_tokenizer::decode`, and the round trip of `encode`, `encode_compact` and `encode_units` |
| `seq` | `fqxv_seq::decode` |
| `matchcm` | `fqxv_seq::matchcm::decode` |
| `graphcm` | `fqxv_seq::graphcm::decode` |
| `fqzcomp` | `fqxv_fqzcomp::decode` |
| `lens` | `fqxv_range::lens::{read, total}` |
| `reorder` | `fqxv_reorder::decode_clustered_auto` + `GlobalReference::{decode,decode_blocked,decode_lzma,decode_packed}` |
| `lroverlap` | `fqxv_lroverlap` decoders |
| `shortref` | `fqxv_shortref::{Histogram::decode, decode_slice}` |
| `shortref_reference` | `fqxv_shortref::{ReferenceDecoder, ChunkLiterals}` |
| `qtable` | `fqxv_qtable::{Table::from_bytes, decode}` |

## Running

Needs a nightly toolchain and `cargo-fuzz`:

```bash
rustup toolchain install nightly
cargo install cargo-fuzz
```

Then, from the repo root:

```bash
export ASAN_OPTIONS=allocator_may_return_null=1
cargo +nightly fuzz run rans -- -malloc_limit_mb=0                     # until a crash
cargo +nightly fuzz run container -- -max_total_time=120 -malloc_limit_mb=0
cargo +nightly fuzz build                                              # just build all targets
```

**The allocation flags are load-bearing.** The decoders use `try_reserve` to
reject a corrupt length gracefully, but that still *asks* the allocator for the
huge size — `-malloc_limit_mb=0` and `ASAN_OPTIONS=allocator_may_return_null=1`
let the allocator return null so the guard can do its job instead of the sanitizer
aborting. A genuine *infallible* over-allocation still aborts via
`handle_alloc_error`, and a hang is caught by libFuzzer's per-input timeout — both
are real crashes.

**An OOM is a finding.** Every decoder is meant to bound what a header may make it allocate, by the
size of its input or against what the block can hold, so a target that runs out of memory
has found a missing bound.

A crash writes a reproducer under `fuzz/artifacts/<target>/`; replay it with:

```bash
cargo +nightly fuzz run <target> fuzz/artifacts/<target>/crash-<hash>
```

## CRC checks are off

`cargo fuzz` builds with `--cfg fuzzing`, and under it the container takes any stored
CRC-32C except zero (`crc_holds` in `crates/fqxv/src/crc.rs`). A mutated payload never
carries its own CRC, so with the check on nearly every case ends there and the decoders
behind it are not reached. An archive's CRCs detect accidents; anyone can write a valid
one over hostile bytes, so what is found this way is real. No other build is affected.

So **a `container` reproducer usually does nothing in a normal build**: `fqxv decompress`
reports a CRC mismatch. Replay it with `cargo fuzz run`, or correct the CRCs first.

Other digests are still checked before what they cover is decoded: the xxh3 of the
quality table and of the chain of reference frames, whose decoders `qtable` and
`shortref_reference` drive directly, and the authentication tags of encrypted archives.

## Seeding the corpus

From an empty corpus the `container` targets have to guess the header and framing.
Seed them with real archives:

```bash
for t in container container_records; do
  mkdir -p fuzz/corpus/$t
  cp crates/fqxv/tests/fixtures/*.fqxv fuzz/corpus/$t/   # the golden fixtures
done
```

The codec targets carry no CRC, so coverage feedback reaches their internals from
an empty corpus; seeding still speeds them up (drop any encoded stream in
`fuzz/corpus/<target>/`).

## On a Slurm cluster

`fuzz/slurm.sh` runs every target at once, one array task per target, each with as many
libFuzzer processes (`-fork`) as it has CPUs:

```bash
bash fuzz/slurm.sh                                                 # all targets, 16 CPUs and an hour each
FQXV_FUZZ_TIME=28800 FQXV_FUZZ_TARGETS="container reorder" bash fuzz/slurm.sh
FQXV_FUZZ_CPUS=32 FQXV_FUZZ_JOBS=4 bash fuzz/slurm.sh              # four targets at a time
```

It builds the targets once, sets the allocation flags, and seeds `container*` with the
golden fixtures. A failure does not stop a target: the input is saved and the fuzzing
goes on. The last job writes `runs/<time>/summary.txt` under `$SCRATCH/fqxv/fuzz`
(`FQXV_FUZZ_DIR`): executions per second, coverage, corpus size and failures of each
target, then one reproducer for each distinct failure.

The corpora are kept there too, one minimised archive per target, and the next campaign
starts from them. To use one with `cargo fuzz`:

```bash
mkdir -p fuzz/corpus/rans
tar -C fuzz/corpus/rans --zstd -xf "${SCRATCH:-$HOME/scratch}/fqxv/fuzz/corpus/rans.tar.zst"
```

The other settings are listed at the top of the script.

## CI

`.github/workflows/fuzz.yml` runs the fuzz targets for a short, bounded time. The
**weekly schedule** (Mondays) and **manual dispatch** run every target above except
`lroverlap`, which has to be run by hand. It is
**non-blocking** — a separate workflow from `ci.yml`, so it never gates a PR. A
crash uploads its reproducer as an artifact and fails that run for visibility.
