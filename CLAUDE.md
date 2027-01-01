# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

`fqxv` is a Rust toolkit for lossless (opt-in lossy) archiving of FASTQ. It's a Cargo workspace of one-crate-per-algorithm codecs plus a container
format library and CLI. All codecs are **clean-room** implementations from specs
and papers (CRAM 3.1 codecs spec, fqzcomp/SPRING/PgRC2), never translated from C
— see `THIRD-PARTY-NOTICES.md`. The on-disk container format is `1.0`
(`FORMAT_MAJOR`.`FORMAT_MINOR` in `crates/fqxv/src/lib.rs`), a number independent
of the crate version: a reader refuses a differing major and tolerates a
newer minor (backward-compatible additions).

## Commands

```bash
cargo nextest run --workspace          # run tests (CI uses --profile ci)
cargo nextest run -p fqxv-rans         # tests for one crate
cargo nextest run -p fqxv-rans decode  # tests matching a substring
cargo test --doc --workspace           # doctests (nextest does NOT run these)
cargo clippy --workspace --all-targets --features fqxv-rans/bench
cargo fmt --all --check
cargo check --workspace                # MSRV is 1.95; keep it building on 1.95
cargo run -p fqxv-cli -- compress reads.fastq.gz -o reads.fqxv
cargo bench -p fqxv-rans               # criterion microbenchmarks
```

**Run every compute command through Slurm — never bare, never in the small
interactive session.** On the Bodhi cluster the login node and the default
`sinteractive` session are tiny (~2 cores); `cargo build`/`check`/`nextest`/
`clippy`/`bench` and any analysis must go to the `rna` partition (88+c/754G) via
`srun`/`salloc`/`sbatch`. Prefer a longer-lived allocation you `srun --overlap`
into over relaunching. Example:

```bash
salloc --no-shell -p rna -c 32 --mem 64G -J fqxv-build --comment fqxv-build   # once
srun --overlap --jobid=<JOBID> -- cargo nextest run -p fqxv   # per command
```

CI (`.github/workflows/ci.yml`) runs nextest, doctests, fmt, clippy, and
an MSRV-1.95 check — all with `RUSTFLAGS=-Dwarnings`, so warnings fail the build.
The `clippy` job passes `--all-targets --features fqxv-rans/bench` and stands in for
`cargo check`; the test job skips the examples, which clippy compiles. Match that when
reproducing CI locally. The jobs that link with `lld` share their setup (lld,
toolchain, cargo cache) in the composite action `.github/actions/rust`. CI runs only on
pushes to `main` and pull requests based on `main`, so a PR stacked on a feature branch
gets no checks. Each crate keeps its unit tests and `proptest!` blocks
inline in `src/` under `#[cfg(test)]`, and ships a runnable `examples/*.rs`.

The `bench/` directory is a **separate** benchmarking harness (pixi env, Slurm,
`$SCRATCH` data) for comparing releases against the field (fqz_comp, SPRING,
PgRC2, zstd, gzip) — it is not part of the Cargo build. See `bench/README.md`.
Before fetching data or benchmarking, read `bench/DATA.md`: what is already on scratch,
the datasets per platform, and the run commands.

## Working in parallel

For several agents or worktrees on this repo at once:

- Home is often over quota and `/tmp` is node-local: put `CARGO_TARGET_DIR`, inputs and
  outputs in `/tmp` on the compute node, and what must cross nodes on the shared
  filesystem.
- Before timing or comparing two builds, check that each binary holds its change. Cargo
  can skip a rebuild after an edit made on another node.
- Keep temporary scripts in a directory of your own; subagents of one session share a
  scratchpad.
- Create worktrees one at a time: concurrent `git worktree add` runs collide on the
  `.git/config` lock.

## Architecture

The crates form a strict dependency DAG; lower layers never depend on higher
ones. Build understanding bottom-up:

- **`fqxv-bytes`** — leaf crate of on-disk byte primitives shared by every codec:
  LEB128 varints, zig-zag, the `Reader<'a, E>` bounds-checked cursor (generic
  over each crate's `Error` via the `ReaderError` trait), and the read-length
  array codec (`write_lens`/`read_lens`). No dependencies; the single source of
  truth for these encodings.
- **`fqxv-dna`** — leaf crate of nucleotide primitives shared by the sequence
  codecs: the 2-bit ACGT lookup (`BASE_LUT`, `code_strict` case-sensitive /
  `code_fold` case-insensitive, `SYM2BASE`, `base_of_sym`, `is_acgt`) and reverse
  complement (`revcomp`/`revcomp_into` complement both cases; `revcomp_acgt`
  complements uppercase only, passing lowercase through). No dependencies; the
  single source of truth so the previously copy-pasted variants can't drift.
- **`fqxv-rans`** — rANS Nx16 entropy coder (CRAM 3.1). 32 interleaved states;
  order-0/order-1 models. Backends live behind one API and are chosen at runtime
  via `is_x86_feature_detected!`: **scalar** (all orders, the correctness
  reference), **AVX2**, and **AVX-512** — the two vector backends cover order-0
  *both* encode and decode (`avx2.rs`, `avx512.rs`), widest path wins. Order-1 is
  scalar only, and `Backend::Sse42` is a reported CPU tier with no SSE module
  behind it, so it runs scalar too. **Every backend must produce byte-identical
  output** — the cross-backend tests also decode each backend's stream with the
  others, and they self-skip when the CPU lacks the feature, so a green run on a
  non-AVX-512 machine has not actually exercised that path. The `bench` feature
  exposes internal entry points for microbenchmarks only.
- **`fqxv-range`** (→ bytes) — serial binary range coder + adaptive bit models. The
  arithmetic-coding primitive that `fqxv-fqzcomp` and `fqxv-seq` build on. `lens.rs` has the
  coded forms of the read-length arrays in their streams (`feature::CODED_LENS`).
- **`fqxv-fqzcomp`** (→ range) — quality-score context model; owns
  `QualityBinning` (lossless default; `Bin8/Bin4/Bin2` lossy). Re-exported as
  `fqxv::QualityBinning`.
- **`fqxv-tokenizer`** (→ bytes, range, rans) — positional read-name tokenizer with
  per-column delta bucketing; entropy backend is rANS. `encode_compact` (`coords.rs`) also
  codes flowcell coordinates on the flowcell's grid with the range coder, and stores
  recurring strings once; the container uses it when `Params::compact_names` settles on
  it (`feature::COMPACT_NAMES`). `encode_units` (`units.rs`) first takes UUIDs and number
  lists out of the names, leaving a mark byte for each (`Params::name_units`,
  `feature::NAME_UNITS`).
- **`fqxv-seq`** (→ dna, range, rayon) — order-k adaptive context model over 2-bit ACGT
  symbols (range-coded, variable read lengths); non-ACGT bytes go to an
  exception list. Not a raw 2-bit *packing* path — every base is context-coded.
  `matchcm` adds a match model that follows the best earlier occurrence on either
  strand, a per-block candidate for long reads. `graphcm` predicts Nanopore bases from a
  k-mer table of all earlier reads (`Params::sequence_graph`, `feature::SEQUENCE_GRAPH`; on at
  level 9 and by default, not with `--fast`); its AVX2 build must write the same bytes. A
  block of 16 Mbase or more is coded in up to 32 lanes at once, whose bytes must not depend
  on the threads (the module doc says how). The container asks for lanes, and gives that
  coder blocks of up to 1 GiB, only where it is far ahead on the first reads and lanes cost
  little there (`Params::sequence_graph_alone`): on amplicons they cost 2 to 10%.
- **`fqxv-reorder`** (→ dna, rans, seq) — PgRC2/SPRING-class read reordering
  (minimizer clustering, reverse-complement aware) for cross-read redundancy.
  `lib.rs` holds only the crate-common core (`Error`, `IntMap`, decode limits),
  `block.rs` the streams and checks that the block codecs share; the codec lives in
  sibling modules (`plan`, `column`, `clustered`, `rescue`, `global`, `merge`, plus
  `refpack`) re-exported flat from the root.
- **`fqxv-align`** — leaf crate of edit-distance alignment primitives, extracted
  from `fqxv-lroverlap` (#252): `align_banded` (banded Needleman-Wunsch,
  bit-parallel, 64 cells per `u64` step) and `wfa_align`/`wfa_align_opt`
  (clean-room wavefront, work scales with score not length; `_opt` abandons a pair
  once the score passes a cap). Same unit-edit cost model, so distances agree —
  but the two pick different equal-cost paths, so their edit scripts are *not*
  byte-identical. No dependencies.
- **`fqxv-lroverlap`** (→ align, dna, rans, range) — long-read cross-read overlap codec
  (minimizers → overlaps → layout → consensus → per-read banded edit script →
  rANS). `encode`/`decode` are the container's sequence path for long-read blocks
  (auto-selected, kept only when it beats order-k). The consensus (`codec.rs`) and tile
  (`tile.rs`) codecs share their edit streams in `edits.rs`. Sibling of `fqxv-reorder`;
  never depends on it.
- **`fqxv-shortref`** (→ bytes, dna, range, seq) — short-read coding against a shared
  reference: packed reference, sampled 24-mer index, mapping, coverage histogram,
  the slice coder, and the `Encoder` that assembles the reference from the reads. The container uses it when
  `Params::shared_reference` is set, which the CLI does by default; the design is
  `docs/design/shared-reference.md` (#342). With
  `--renumber` spots are sorted by position and renamed
  (`container/shared_unordered.rs`, `feature::UNORDERED`). `tail.rs` finds where inserts end
  and learns the template of what follows (adapter, index, dark cycles); only inserts are
  placed on the reference (`feature::READ_TAILS`). Its decoders use no floating point,
  which the crate enforces with a clippy lint.
- **`fqxv-qtable`** (→ rayon only) — static-table coding of qualities with at most four
  values: the table fit (integer Newton steps), the table's byte form, and the coder
  for the 16-lane stream. `encode`/`decode` pick a backend at runtime via
  `is_x86_feature_detected!`: **scalar** (`coder.rs`: the specification, and the only
  path off x86-64 and aarch64), **AVX2** (`avx2.rs`, two 8-lane halves per step),
  **AVX-512** (`avx512.rs`, needs F+BW+DQ+VL) and **NEON** (`neon.rs`, aarch64);
  `lanes.rs` holds what the vector backends share, with the vector half of its
  transposes in `lanes/x86.rs` and `lanes/neon.rs`. All of them write and read the
  same bytes and agree on damaged input (same output, or an error from each). The
  hidden `Path` / `encode_with` / `decode_with` run one backend by name for tests and
  `examples/qtable_probe.rs`; the cross-path tests skip a path the CPU lacks, so run
  them with `FQXV_QTABLE_REQUIRE=avx512` on an AVX-512 node to know that path was
  exercised (the `qtable-neon` job sets it to `neon` on ARM runners; no other job in
  `ci.yml` compiles `neon.rs`). A block with a read longer than
  16,384 is coded by the scalar path. The container uses it when
  `Params::static_quality` is set, which the CLI does by default together with the shared
  reference (hidden `--static-quality` for the other modes), and keeps it only where it
  is smaller (`container/static_quality.rs`, `feature::STATIC_QUALITY`). Beside a shared reference the
  table also goes by mismatches (`encode_classed`; `container/shared_match.rs` codes the
  qualities again once reads are placed, `feature::QUALITY_MATCH`); the plan is
  `docs/design/static-quality.md`. No floating point in the fit, the scalar coder or
  any decoder; the vector encoders divide in `f64` where the quotient is provably
  exact (`div` in `avx2.rs`/`avx512.rs`), and in `f32` with an integer correction on
  NEON (`div` in `neon.rs`).
- **`fqxv-crypt`** — leaf crate wrapping the container's optional encryption
  envelope: Argon2id key derivation and per-block ChaCha20-Poly1305 AEAD
  seal/open. Unlike every other leaf crate in this DAG, it is **not**
  clean-room — it takes real dependencies on RustCrypto's `chacha20poly1305`
  and `argon2` crates (plus `getrandom` for CSPRNG salt/nonce material and
  `zeroize` for wiping key material on drop). This is a deliberate, documented
  exception to the workspace's clean-room codec policy — see
  `THIRD-PARTY-NOTICES.md`. Consumed only by `fqxv`; no codec crate
  (`fqxv-seq`/`fqxv-rans`/`fqxv-fqzcomp`/…) depends on it or is aware
  encryption exists — encryption wraps a block's already-coded bytes, never
  the codecs themselves.
- **`fqxv`** — the `.fqxv` container format; composes all codec crates into
  `compress`/`compress_multi`/`decompress`/`decompress_split`/`inspect`. This is
  where the on-disk layout lives (`src/container/`).
- **`fqxv-cli`** — thin clap front-end over the `fqxv` library (`fqxv` binary). The library's
  errors know neither file names nor options; `errors.rs` adds both. Summaries are in
  `report.rs`, exit statuses in `docs/cli/index.md`.
- **`fqxv-python`** — read-only PyO3 bindings published to PyPI as `fqxv`
  (maturin mixed layout, abi3 wheels). Wraps decode, `inspect`/`estimate`/`verify`,
  and the footer-index projection primitives that `fqxv.remote` drives over HTTP
  range requests. Compression stays in the CLI. Not part of the codec DAG.

The container (`crates/fqxv/src/container/`) is a variable-length header followed
by independent, parallel-codable blocks. The header is a 21-byte fixed prefix, a
TLV extension region (`ext_len` bytes — no longer always empty: tag `0x01` carries
per-member slot labels), and a 4-byte CRC, so anything positioned after it must use
the header's actual length, never a hardcoded 25. Each block splits FASTQ into three
streams handled by three codecs: **names** (tokenizer), **sequence** (order-k seq,
reorder, or the long-read overlap codec — a leading method byte per block picks
one), **quality** (fqzcomp, or qtable from a table stored twice after the header in
an archive with `feature::STATIC_QUALITY`; such a stream needs the block's read
lengths and bases to decode). The exact byte layout is documented in the module doc
comment at the top of `container/mod.rs` — read it before touching the format; the
evolution policy (what warrants a minor bump vs a feature bit vs a major bump) is in
`docs/design/container.md`. Without `--fast`, long reads that overlap share a block
(`container/cluster.rs`, `container/grouped.rs`, `feature::GROUPED`), so code that
walks blocks must not assume they are in file order. Source file names, checksums and the
user's JSON are a section after the last block (`container/metadata.rs`, no feature bit: old
readers skip it); the CLI side is `origin.rs`. Archives therefore depend on input file names.

Every layout that ends in a footer is written through `Archive` (`container/archive.rs`), and
those made of blocks are read through `Opened` (`container/decompress.rs`). New code should use
them rather than frame the header and footer itself. Take `Stats::out_bytes` from the bytes
written (`CrcWriter::written`), never from a sum kept by hand: a term missing from such a
sum was #437. Long-read blocks in flight and copies of the quality model are limited by the
memory available (`container/memory.rs`); the limits decide when work runs, never what is
written.

## Invariants to preserve

- **Counts from an archive are untrusted.** Bound every count and length a decoder reads, by
  the size of its input or by what the block can hold, before allocating or looping on it,
  and the work a small input can ask for in total;
  `try_reserve` alone is no bound. Fuzz changes to a decoder (`fuzz/README.md`;
  `fuzz/slurm.sh` runs every target on the cluster). Under `--cfg fuzzing` the container's
  CRC checks are off.
- **Old archives stay readable.** A new release reads what earlier releases wrote; the
  golden fixtures are in `crates/fqxv/tests/fixtures/`.
- **Ratio outranks speed.** Do not give up compressed size for speed unless asked.
- **Determinism.** Output must be byte-identical regardless of thread count.
  Blocks are the unit of `rayon` parallelism; keep per-block work order-free.
- **SIMD ≡ scalar.** Any vector backend must match the scalar reference exactly.
  Add proptest round-trips when adding a backend or codec path.
- **Interleaving/spots.** With group size `G > 1`, reads from one spot are
  interleaved (paired mates, 10x R1/R2/I1/I2). Blocks always hold whole spots
  and start on member 0 so a block splits cleanly by `local_index % G`.
- **`+` normalization is intentional** — the optional repeated `+` header line is
  dropped (as SPRING/fqz_comp do); name, sequence, and quality are otherwise
  preserved exactly. This is the one documented deviation from byte-losslessness.
- **CLI modes.** The default is the smallest lossless archive (level 9 plus the shared
  reference or read grouping). `--fast` is `--fast-level 5`; `--fast-level 1-9` maps to sequence
  context order and block size in `Params::for_level`, which the Python `estimate` uses
  too. `--lossy-quality` adds quality binning. `--max` is a deprecated, hidden name for the
  default and must stay lossless. On Nanopore the default gives up a percent or two
  for parallel decode (`level_params`); `--fast-level 9` does not.
- **Encryption stays per-block.** When `Params.encrypt`/an archive's
  `feature::ENCRYPTED` bit is set, sealing/opening must stay a per-block,
  order-free operation (`fqxv_crypt::ArchiveCipher`) — never a stream cipher
  over the whole file — so it can't become a new serialization point against
  the parallel-blocks invariant above. Anything new that is sealed needs an index no
  other use has (the table in `docs/design/encryption.md`), and plaintext that has to
  wait on disk goes through `SpoolWriter::sealed`.

## Conventions

- Every crate is independently publishable to crates.io (path + version deps in
  the workspace `Cargo.toml`); dual-licensed MIT OR Apache-2.0. Releasing is
  bump-merge-tag: land a `chore(release): vX.Y.Z` PR (workspace version, the
  internal path-dep pins, `Cargo.lock`, and `pixi run changelog X.Y.Z`, which
  writes the dated `CHANGELOG.md` section from `changelog.d/`), then
  tag the squash commit and push. `.github/workflows/release.yml` does the rest —
  it creates the GitHub Release with that changelog section as the notes and
  attaches the CLI binaries; `wheels.yml` publishes the Python wheels. Distribution
  is via bioconda and PyPI, not crates.io.
- Behaviour changes get a towncrier fragment,
  `changelog.d/<PR-or-issue>.<added|changed|removed|fixed|performance|security>.md`
  (see `changelog.d/README.md`). Never edit `CHANGELOG.md` in a feature PR; CI
  fails a PR with no fragment unless it carries the `skip-changelog` label.
- Workspace lints forbid `unsafe_op_in_unsafe_fn` and warn on missing docs /
  debug impls / unreachable pub. `cast_possible_truncation` and
  `needless_range_loop` are allowed workspace-wide because the coders rely on
  intentional wrapping arithmetic and parallel-array indexing.
- `.cargo/config.toml` pins `target-cpu=x86-64-v3` for local/bench builds only
  (not for published crates). Do not raise the global baseline for SIMD; use
  `#[target_feature]` + runtime detection like `fqxv-rans`.
- `.cargo/config.toml` also links with `lld` (`-C link-arg=-fuse-ld=lld`). This
  is a no-op on fat-LTO release/bench builds (all the cost is in the compiler)
  but speeds the `cargo nextest run` edit-test loop, which links ~10 per-crate
  test binaries. The toolchain ships lld as `rust-lld`; make `cc` find it once
  with `ln -sf "$(rustc --print sysroot)"/lib/rustlib/*/bin/gcc-ld/ld.lld
  ~/.local/bin/`. The flag is set for x86-64 Linux only. There it also applies to
  proc-macro and build-script links, so every compiling CI job on that target installs
  the system `lld`, not just the test jobs (`.github/actions/rust`); the ARM and `fmt`
  jobs do not.
- Release profile is fat-LTO, single codegen unit, `panic = "abort"`. Use the
  `profiling` profile for samply/perf (keeps symbols, no LTO).

## Profiling this codebase

Hard-won on the reorder audit (#113); re-deriving these costs a run each.

- **Profile the `profiling` profile, never release.** `perf --call-graph=dwarf`
  aborts on the fat-LTO release binary (thin/stripped debug) but works fine on
  `cargo build --profile profiling` (`debug=2`, `strip=false`, full
  `.debug_frame`) — exit 0, clean stacks.
- **`--call-graph=fp` is worse than useless here.** The hot loops clobber `rbp`,
  so the frame-pointer walk reads *sequence data* as return addresses. If a call
  graph shows addresses like `0x4341544141434141` (that is the ASCII `ACAATACA`),
  discard it. This is what manufactured the phantom "22% unattributed".
- **`call_mut` is not a mystery, it is the rayon closure shim.**
  `core::ops::function::impls::<impl FnMut for &F>::call_mut` is where any fully
  inlined closure-body code gets billed. Decompose it by srcline rather than
  treating it as one symbol — half of it was hashbrown's get-side probe.
- **Trust perf's own `--full-source-path` srcline resolution** over hand-rolled
  `addr2line`: against a running PIE that needs the exact mmap base from
  `perf script --show-mmap-events`, and guessing it silently resolves hot samples
  into cold symbols (it once "found" 9% in `tabled::Table::fmt`).
- LBR is unavailable on this cluster (`--call-graph=lbr` exits 255) — the PMU is
  virtualised. Use `-e cpu-clock -F 999`.
- Use hyperfine for wall-clock deltas, and **verify the binary you are timing
  actually contains your change** (`strings`, or a probe log line). Cargo can
  skip a rebuild after a `git stash pop`, and an A/B of two identical binaries
  reports a confident, meaningless zero — that mistake shipped a 2x long-read
  encode regression as "no measurable cost".
