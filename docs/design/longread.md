# Long-read (ONT / PacBio) support

Status: **design note + measured results.** fqxv is structurally ready for long
reads (see "What already works" below); this note scopes the two ratio levers —
a cross-read **overlap sequence codec** and **long-read quality tuning** —
against the field (CoLoRd, NanoSpring, ENANO/RENANO).

In the analysis on this page `--max` is the CLI's default, by its old name, and "default"
is `--fast`. The tables under [Where the bytes are](#where-the-bytes-are-measured) use the
current names. One thing has changed: the default now takes `--fast`'s block budget (which differs
on Nanopore only) and quality segments, to decode in parallel (#273). `--fast-level 9` keeps the serial
layout.

Where each lever stands:

| Lever | Status |
| --- | --- |
| Quality binning (`--lossy-quality=ont` / `hifi`) | **shipped** — usable from the CLI |
| Quality base-context (long-read) | **shipped** — sequence-conditioned context-mixing took HiFi quality *below* CoLoRd |
| Overlap sequence codec (`fqxv-lroverlap`) | **shipped** — auto-selected for long-read blocks (not Nanopore, where tiling replaces it), kept only when it beats order-k; a shared whole-file reference codes the HiFi sequence stream ~10× smaller. See [Wiring](#wiring-and-the-per-block-coverage-cap). |
| Raw-LZMA sequence method | **shipped** — ordinary-coverage long reads (Revio WGS: seq 1.39 → 0.68 bits/base, archive 9.7× → 17×). |
| Multi-reference tiling + anchor-restricted coding (Nanopore, PacBio) | **shipped** — best-of-N references at `-l9`/`--max`, align only inter-anchor gaps (#231); ONT seq 1.15 → 0.89 bits/base. On ordinary-coverage HiFi (Revio WGS) seq 0.68 → 0.56 bits/base (#301). |
| Match model (`fqxv_seq::matchcm`) | **shipped** — a base-by-base coder that follows the best earlier match on either strand. Ordinary-coverage HiFi (Revio WGS) seq 0.56 → 0.46 bits/base; offered on every platform. See [The match model](#the-match-model). |
| K-mer graph coder (`fqxv_seq::graphcm`, Nanopore) | **shipped** — a base-by-base coder that predicts from all earlier reads, not one. ONT seq 0.915 → 0.538 bits/base by default, below CoLoRd's 0.750. See [The k-mer graph coder](#the-k-mer-graph-coder). |
| Grouping overlapping reads into blocks (`--max`) | **shipped** — Revio WGS seq 0.46 → 0.17 bits/base, archive 22.2× → 36.3×, now 38.5×. See [Grouping reads into blocks](#grouping-reads-into-blocks). |

The rest of this note is the analysis that set those priorities; it is written
against the pre-`lroverlap` baseline, so the "fqxv seq" rows below are the
within-read order-k model — now the *fallback*, used only when the overlap codec
does not win a block.

## Why long reads are different

Three properties break the assumptions a short-read codec is tuned for:

1. **Ragged lengths.** ONT reads average ~10–20 kb and range from ~200 bp to
   >100 kb in one file; PacBio HiFi ~10–25 kb. There is no "read length" — every
   per-read overhead and every fixed positional model must be length-agnostic.
2. **A different quality model.** ONT quality is comparatively flat per read and
   correlates with *local sequence context* (homopolymers, specific k-mers), not
   with cycle position the way Illumina does. HiFi quality is a narrow band near
   the top of the scale. Both span the full Phred/Sanger range (Q0–Q93).
3. **High, base-level error.** ONT ~5–10 % (older basecallers worse), PacBio CLR
   similar; HiFi <1 %. Cross-read redundancy is still large at typical coverage,
   but overlaps must be found through a noisy channel — exact-anchor tricks that
   work on near-identical short reads do not survive a 10 % error rate.

## What already works (no change needed)

The container and codecs were hardened for long reads already:

- Read lengths are `u32` end to end (`container/*`, `fqxv-seq`, `fqxv-fqzcomp`)
  — a single read can be 4.29 Gbp; no truncation, no per-read overflow.
- Blocks are cut by a **raw-sequence byte budget** — 64 MiB for Nanopore,
  256 MiB otherwise (`LONGREAD_BLOCK_SEQ_BYTES` / `MAX_BLOCK_SEQ_BYTES`,
  overridable via `Params::block_seq_bytes`; the CLI's `--fast-level 9` pins the cap) — not just a
  read count, so a file of 14 kb reads does not collapse into one giant row
  group. The Nanopore budget is deliberately smaller: block count is the decode
  parallelism ceiling, and 256 MiB left typical single-flowcell ONT files at
  ~2 flat-decoding blocks (#273); 64 MiB is the measured knee (+1.08% size for
  3.2× full decode at 8 threads). Nanopore blocks that the k-mer graph coder codes alone
  hold up to 1 GiB, or a whole file of up to 1.5 GiB
  ([one block for the file](#lanes-and-one-block-for-the-file)).
- The quality alphabet cap is the full Sanger range (`QMAX = 94`); the model is
  sized to the alphabet actually present, so narrow HiFi Q pays nothing for
  unused levels.
- The short-read **reorder** codec auto-disables on long reads
  (`is_long_read`, mean length > 500 bp) and falls back to the deep-context
  sequence path — its single-anchor minimizer clustering is useless at ONT
  error rates and is correctly skipped.

So the open question is **ratio**, not correctness: on the sequence and quality
streams, how do we close the gap to CoLoRd?

## Where the bytes are (measured)

Measured per-stream, lossless, vs CoLoRd `-q org` (its lossless quality mode),
with the subcommand for the platform (`compress-ont` / `compress-pbhifi`) at its
default priority and at `-p ratio`.

fqxv's columns come from `fqxv info`; CoLoRd's are the DNA and quality sizes it
reports itself. Totals also include names and container overhead.

Earlier revisions of this note ran CoLoRd's Nanopore mode on HiFi data, and
reported 0.068–0.069 bits/base for its sequence stream. In HiFi mode it is
0.046–0.050, so conclusions that fqxv had passed CoLoRd on HiFi sequence were
wrong.

**`ecoli_ont`** (DRR205413, 301 Mbase, mean Q≈11.5 — noisy older-basecaller):

| tool | total | seq | qual | seq bits/base |
| --- | --- | --- | --- | --- |
| fqxv `-l 9` (k-mer graph) | **176.0M** | **20.2M** | **155.7M** | 0.538 |
| fqxv (default) | 177.1M | **20.2M** | 156.8M | 0.538 |
| CoLoRd `-p ratio` | 191.6M | 28.2M | 163.3M | 0.750 |
| CoLoRd (default) | 197.9M | 31.4M | 166.5M | 0.833 |

**`ecoli_promethion`** (ERR14126979 subset, R10.4.1, 1.35 Gbase, qualities up to Q50):

| tool | total | seq | qual | seq bits/base |
| --- | --- | --- | --- | --- |
| fqxv `-l 9` (k-mer graph) | **405.6M** | **21.6M** | **382.2M** | 0.128 |
| fqxv (default) | 408.8M | **21.6M** | 385.3M | 0.128 |
| CoLoRd `-p ratio` | 448.3M | 27.4M | 419.0M | 0.163 |
| CoLoRd (default) | 466.4M | 36.2M | 428.3M | 0.215 |

**`ecoli_hifi`** (SRR11434954 subset, 1.55G bases, mean Q≈27, ~300× — narrow
high-Q, low error):

| tool | total | seq | qual | seq bits/base |
| --- | --- | --- | --- | --- |
| fqxv (default) | **611.9M** | 10.2M | 601.4M | 0.053 |
| fqxv `--fast` (shared ref) | 615.0M | 12.2M | **601.3M** | 0.063 |
| CoLoRd `-p ratio` | 658.3M | **9.0M** | 649.0M | 0.046 |
| CoLoRd (default) | 661.3M | 9.7M | 651.2M | 0.050 |

The two Revio sets are in [Benchmarks](../benchmarks.md#long-reads-ont-pacbio).

Measured 2026-12-31 with v0.12.0. `--fast` and the default code quality in
chunks that decode in parallel (`docs/design/parallel-decode.md`); `-l 9` is serial.

Where that leaves the two streams:

1. **Quality: fqxv leads everywhere.** The binary-decomposition
   context-mixing coder is smaller than CoLoRd's on `ecoli_hifi` (601.4M vs
   649.0M, 7.3%), on both Revio sets, and on Nanopore (156.8M vs 163.3M on `ecoli_ont`,
   385.3M vs 419.0M on `ecoli_promethion`).
2. **Sequence: CoLoRd leads only on two HiFi sets.** With the [k-mer graph
   coder](#the-k-mer-graph-coder) fqxv is ahead on both Nanopore sets, and on Revio WGS
   since reads are grouped (29.2M vs 31.3M). CoLoRd still leads on `ecoli_hifi` (10.2M vs
   9.0M) and the amplicon set (4.8M vs 3.8M).

### Quality contexts

Long reads are coded as mode **7** (`fqxv-fqzcomp`'s `ctxmix`), whose quality stream is 4.6%
smaller than that of modes 3-6, which v0.8 wrote, on ONT, 5.8% on Sequel II HiFi and 8.6% on Revio WGS (first 64 MiB of bases,
serial). It is the same kind of coder, a mixture of binary context models, with these differences:

- **Homopolymers on both sides.** Error rate in a run depends on the whole run, and
  the decoder already has the sequence, so the context holds the bases left in the
  run as well as those before.
- **Read-level mean.** A running mean of the read's qualities separates good reads
  from bad ones.
- **Six-base windows.** One spans -2..+3 around the base and one -4..+1 behind it,
  each with the previous quality. The second helps Nanopore, where the pore still
  holds bases already called.
- **Adaptive counters and a final correction.** Sparse contexts learn quickly and
  then settle, and an adaptive probability map corrects the mixed prediction.
- **Ranked symbols for small alphabets.** With eight levels or fewer (Revio, or
  `--lossy-quality`), a quality is coded as "the most frequent one? the second?"
  rather than bit by bit, which is smaller and about twice as fast.

The model takes up to 430 to 500 MiB per concurrently coded chunk for a full-range alphabet
(modes 3-6: 336 MiB), and about 34 MiB for Revio's seven levels. With a full-range alphabet
most of a context's counters are stored only once the context occurs, which on Nanopore a
third of them do, so a copy there takes about 200 MiB. Full-range alphabets
decode at roughly half the speed of modes 3-6.

### Lossy regime

Measured vs `colord-lossy` (CoLoRd's default lossy quality for the platform:
`compress-ont` or `compress-pbhifi` with no `-q`). Sizes are decimal MB.

| dataset | tool | total | ratio | seq | qual | Δqual mae |
| --- | --- | --- | --- | --- | --- | --- |
| ONT | fqxv `--quality-bin ont` (default) | **63.9M** | 9.45 | — | — | 3.35 |
| ONT | colord-lossy | 76.8M | 7.87 | 31.4M | 45.3M | 2.64 |
| ONT | fqxv-binont (`--fast`) | 82.3M | 7.33 | 38.6M (47%) | 43.7M (53%) | 3.35 |
| HiFi | fqxv-binhifi (`--fast`) | **107.1M** | 28.9 | 12.2M (11%) | 93.4M (87%) | 14.33 |
| HiFi | colord-lossy | 132.1M | 23.5 | 9.7M (7%) | 122.1M (92%) | 6.27 |

On ONT the default's lossy archive is 17% smaller than CoLoRd's, but CoLoRd's stays closer
to the original qualities. With `--fast`, which has no k-mer graph coder, sequence is large
enough that CoLoRd's archive is ~7% smaller. The HiFi rows are **not at matched fidelity**:
`binhifi` is smaller, but CoLoRd's default 5-level averaged table has less than
half the mean error.

### Platform tables are not interchangeable

`--quality-bin ont` applied to HiFi data is a fidelity disaster: mae **42.84**,
99.4 % of bases changed, because it folds Q93 into the 26+ bin and destroys
HiFi's max-quality semantics (`binhifi` keeps Q93 exact → mae 14.33). On ONT the
two tables are byte-identical (ONT never reaches Q93). Consider warning when the
selected table mismatches the detected `Platform` (the `warn_redundant_binning`
pattern already exists).

Cutpoints must ultimately be set by downstream fidelity (`concordance.sh`), not
raw ratio.

---

## Lever 1 — long-read quality tuning (cheap, high-leverage)

fqxv's quality context (`fqxv-fqzcomp`, `context()`) is
`q1(6b) | q2(4b) | delta(2b) | q3(2b) | pos_bucket(4b)` = 18 bits. Two pieces
are short-read-shaped:

- **`pos_bucket` saturates at ~base 224.** Over >99 % of a 14 kb read, all 4
  position bits are a constant — dead context capacity. ONT quality barely
  depends on absolute position anyway.
- **No surrounding-DNA-base context.** Both ENANO (2 prev-Q + 6 bases) and
  CoLoRd (6 prev-Q + 4 bases) mix neighbouring bases into the quality context
  because ONT quality tracks local sequence. fqxv uses none.

**Proposal.** Add a mode (auto-selected when `is_long_read`) that repurposes the
4 dead position bits for more useful context, gated on the long-read flag so the
short-read context stays byte-identical (preserving determinism and golden
outputs). Two variants, in increasing cost:

- *Local (cheap):* spend the freed bits on **more quality history** — widen `q2`,
  add a fourth previous quality, or a coarse "running average Q" bucket.
  Contained entirely to `fqxv-fqzcomp` + one header bit. `encode`/`decode` today
  take only `(lens, quals)`, so this needs no new inputs.
- *Base-context (the ENANO/CoLoRd trick, moderate):* mix **neighbouring DNA
  bases** into the quality context. This is the bigger win but is **not** local:
  `fqzcomp::encode`/`decode` receive no sequence bytes today, so the container
  must plumb the block's seq stream into the quality codec (both directions).
  A cross-cutting but well-bounded change.

**Shipped as** a separate long-read context selected by a mode byte on the quality
stream, so the short-read context above is untouched and short-read output stays
byte-identical. It went further than the proposal: rather than spending the freed
bits on more quality history, the long-read context drops position and delta
entirely for `q1 | q2 | current base | next base | homopolymer run-length`, and the
coder decomposes each symbol into binary decisions with context mixing. That is
what took HiFi quality below CoLoRd's (see the tables above). Its successor,
mode 7, adds [more context](#quality-contexts) and always fits the context buckets to
the block.

**Binning — shipped.** `QualityBinning::Bin4/Bin8/Bin2` are Illumina-calibrated
(HiSeq / NovaSeq cutpoints, absolute Phred). On HiFi's narrow high-Q band they
collapse almost everything into the top bin. CoLoRd ships platform-specific
tables (ONT 4-level, HiFi 5-level with Q93 kept separate). fqxv now ships the
same two: `QualityBinning::BinOnt` and `BinHifi` (header tags 4 and 5), exposed
as `--lossy-quality=ont` and `--lossy-quality=hifi`. There is published evidence that
ONT Q-resolution can be reduced with little downstream effect (Bonito → 4
levels), so this is a safe, large lossy lever — measured at 3.4× on the ONT
quality stream above.

Effort: **small** (both changes are local to `fqxv-fqzcomp` + a header bit).

---

## Lever 2 — cross-read overlap sequence codec (big lever, big effort)

fqxv's sequence codec is a *within-read* order-k context model. It cannot
exploit **cross-read overlap**: at 65× coverage the same genomic locus is read
~65 times, and today each read is coded independently. NanoSpring (0.35–0.65
bits/base) and CoLoRd (down to ~0.01–0.02 bits/base at high coverage) get their
DNA wins entirely from modelling reads against each other.

### How the field does it

- **NanoSpring:** MinHash index (k=23, 60 hashes) finds candidate overlaps →
  minimap2 aligns → consensus graph; each read stored as (start pos on
  consensus, edits, RC flag, read index). DNA only — drops names + quality.
- **CoLoRd:** k-mer similarity graph; each read encoded as an **edit script**
  (anchors, matches, ins, del, subs) against a similar earlier read, with up to
  3 recursion levels; edit tuples entropy-coded with context from the previous
  tuple type + neighbouring DNA base. Reference set decays probabilistically to
  bound memory.

Both are the same shape: **find overlaps through noise → pick a reference →
encode the difference**.

### Proposed fqxv design

A new block-local method (either a `fqxv-lroverlap` crate → `rans`, `seq`, or a
long-read layout mode inside `fqxv-reorder`, which already has consensus /
assembly-window machinery). Per block (bounded by the 256 MiB seq budget, so
memory and parallelism stay bounded and deterministic):

1. **Overlap detection robust to ~10 % error.** (w, k) minimizers (small k so
   each read carries many); index minimizer → (read, pos); find candidate
   overlaps by **shared minimizer chains** (minimap2-style chaining), not single
   anchors. Reverse-complement aware via canonical minimizers.
2. **Layout.** Greedy overlap layout / union-find clustering ordered by chain
   score; deterministic tie-break on read index to keep output thread-order-free.
3. **Encode each read against its best predecessor:** (reference id or consensus
   offset, RC flag, edit script). Edit ops rANS-coded with a CoLoRd-style
   context (previous op type + local base). Bases with no good overlap fall back
   to the existing order-k context model — so the codec degrades gracefully to
   today's behaviour when coverage/redundancy is low.
4. **Container integration:** a new sequence-method tag (alongside the existing
   reorder reference methods), gated behind `is_long_read` and an effort level.

### Invariants to respect

- **Determinism:** minimizer index build and greedy layout must be order-free;
  seed all tie-breaks on read index. (Same discipline as the existing reorder
  codec.)
- **Block-local:** no cross-block references, so blocks stay independently
  decodable and `rayon`-parallel.
- **Graceful fallback:** a read with no confident overlap is coded exactly as
  today; the codec can never do *worse* than the order-k baseline by more than
  its small per-read header.

### Result (measured)

The design above is implemented in the **`fqxv-lroverlap`** crate: minimizers →
chain → overlaps → layout → consensus → `place_against` → edit scripts → rANS.
Measured on `ecoli_hifi` (120k reads, 1547 Mbase, ~300×, 5.16 Mb genome) by its
own harness, `crates/fqxv-lroverlap/examples/encode.rs`:

| path | seq bits/base |
| --- | --- |
| fqxv within-read order-k (the fallback) | 0.653 |
| **`fqxv-lroverlap`, whole-file harness** | **0.067** |
| CoLoRd `compress-pbhifi` (default / `-p ratio`) | 0.050 / 0.046 |
| oracle (true reference, known placement) | 0.040 |

**This is behind CoLoRd, not parity.** (CoLoRd's figure here was once given as
0.068, from its Nanopore mode.) Across minimizer strides 4–14 the harness result
spans 0.067–0.072 bits/base, and that ~6% spread is sample noise. The oracle bound
at 0.040 was derived for coding against a voted consensus, versus ~0.005
edits/base for coding against another erroneous read; CoLoRd's HiFi mode gets
close to that bound anyway, so the read-versus-read estimate understated what it
can reach.

### Wiring and the per-block coverage cap

`fqxv-lroverlap` is wired into the container. The block sequence stream carries a
leading [method byte](container.md#sequence-method-bytes); a long-read block (mean
length over 500 bp) codes several candidates and keeps the **smallest**:

| candidate | method | coded when |
| --- | --- | --- |
| order-k context model | `0` | always — the floor |
| overlap-consensus, block-local | `1` | every platform *but* Nanopore |
| overlap against the shared whole-file reference | `2` | the shared-reference layout only (see below) |
| raw large-window LZMA | `3` | blocks of up to 4 Mbases on every platform *but* Nanopore |
| multi-reference tiling | `4` | Nanopore and PacBio |
| match model | `5` | always |
| k-mer graph | `7` | Nanopore, by default and at `-l 9` |

Order-k is always among them, so no long-read codec can regress a block. The
platform gates are not merely "throw the loser away": a candidate that cannot win
on a platform is never *coded* there, which is what keeps the never-worse rule from
costing encode time. PacBio codes every candidate, because which one wins depends
on coverage: the consensus codecs at high coverage, the match model or the tiler at ordinary
coverage (#301), where reads do not collapse onto a consensus. Raw LZMA, which has to
restart its match at every mismatch, was coded there too until the match model beat
it on every full-size block measured, by 1.2 to 2.1 times, at a fraction of the time.
It is still coded for small blocks, where it costs little and can win. Selection is automatic (no CLI flag), the archive
round-trips exactly (per-block content digest plus `compress --verify`), and it is
byte-identical across thread counts. The choice is per block, so a file of mixed
lengths codes each block with whichever fits.

**The wired codec runs per block, and that caps its coverage.** Each 256 MiB
block self-assembles its own reference — which is what preserves blocked
parallelism, per-block random access, and thread-determinism — but a block holds
only ~256 MiB of bases, so on a 5 Mb genome one block sees tens of ×, not the
whole file's 300×. The harness's 0.067 codes the *whole file* as one reference;
the container could not without giving up the per-block invariants. With a
per-block reference, a real round-trip-verified archive of the whole `ecoli_hifi`
file (120k reads, 1.55 Gbase, 6 blocks at ~52×) put the sequence stream at 0.107
bits/base — 6.1× smaller than the 0.653 fallback (total archive 4.04×) — but
well above the harness figure, the gap being coverage per reference. That is
what the shared whole-file reference below closes: the same archive now measures
**0.064 bits/base at a 4.77× total** (CoLoRd: 0.046–0.050).

**Shared whole-file reference (implemented).** The gap *is* reference
duplication: each block re-stored the same assembled genome, so a ~300× file kept
~6 copies where 1 is needed. The container now assembles **one** consensus over
the whole file, stores it once in a framed region between the header and the first
block (gated by the `GLOBAL_REFERENCE` feature bit and flag bit5), and codes every
block's reads against that frozen frame (sequence method byte 2,
`fqxv_lroverlap::encode_against`). Because placement is per-read against an
immutable frame, a read codes identically regardless of which block holds it —
**no block-boundary penalty** — so blocks stay 256 MiB, `rayon`-parallel, and
independently decodable given the shared frame. A whole-file never-worse gate
adopts the layout only when `reference frame + Σ reference-coded sequence` beats
**the plain layout it would otherwise fall back to** — the per-block sum of the
smaller of the overlap codec and order-k, not the order-k total alone, which is a
weaker bar than the fallback actually reaches and let a frame that loses to the
per-block overlap codec get adopted anyway (#184). Ties do not adopt: an
equal-sized archive plus a reference frame is pure overhead. Otherwise no frame is
written and the archive is the plain layout, so it can only ever shrink. This is the same pattern the reorder path uses for its
global reference, and it removes the redundant reference copies without touching
the near-optimal per-read edit term. **Nanopore skips this path entirely** (#211):
at ~10% error the whole-file consensus is itself divergent, the gate rejected it
every time, and building it cost a second full assembly per file — so explicit
Nanopore goes straight to the per-block layout above, where the tiler is the
candidate that pays. Measured on `hifi_40k` (516 Mbase, 2 blocks,
default order-11) the sequence stream drops **0.102 → 0.084 bits/base (−18%)**,
storing the ~5 Mb consensus once (a 1.26 MB frame) instead of per block; the win
widens with block count on deeper files. The compress path must **buffer** the
input for this, which is why long-read input is buffered rather than streamed —
with the exception of explicitly-declared Nanopore, which skips the shared
reference and so streams one block at a time (byte-identically, since the block
cuts and the per-block codec are the same either way). Random-access single-stream
projection of a shared-reference block fails closed: it has no access to the frame.
See issues #168 and #211.

**Block 0 decides what the rest of the file is coded with.** The two consensus codecs
and the tiler compare reads with each other, so they take most of the time, and on most
files at least two of the three are coded only to be thrown away. Block 0 is a function
of the input alone, so what follows from it is the same on any number of threads.

- *A codec that is far behind is dropped.* When the per-block overlap stream or the
  tiler's stream on block 0 is at least 15% larger than the smallest candidate, later
  blocks do not code it. The shared reference (its frame not counted) is dropped, and
  the plain layout written, only when it *and* the overlap stream are that far behind.
  Both have to be measured, because the per-block stream does not predict the shared
  one: on SRR26131795 it is 4× the best other candidate while the shared reference,
  which draws on reads from the whole file, is 0.6× and wins the file.
- *The shared reference can win at once.* Block 0 is coded against the reference and with
  the match model first. If the match model is at least 15% larger, and the saving
  over the whole file comes to at least 1.5 times the frame, the file goes to the
  reference and the overlap codec and the tiler are not coded even once. Otherwise both
  streams go into the full contest.
- *A quarter of a deep block goes first.* The cost of the overlap codec and the tiler
  grows with the square of the depth. In a block of more than 64 Mbases that the match
  model takes below 0.1 bits per base, they are tried on the first quarter of the reads,
  and only those within 15% of the best there are coded in full.

These are predictions, not measurements: a file whose later blocks are unlike its first
can come out larger than if every block had been coded every way. Order-k is still coded
for every block, so none falls behind that. On the four files below the archives are
byte for byte what full contests gave, except `ecoli_hifi` with `--fast`, which is 0.03%
smaller because its layout is now thinned (see below).

Compress seconds before and after, with the thinning below and a faster chaining loop
included (16 threads, Xeon Gold 6240R, one run each):

| | `--fast` before | after | default before | after |
| --- | ---: | ---: | ---: | ---: |
| `ecoli_hifi` | 1,010 | 156 | 3,376 | 256 |
| `hifi_revio_amplicon` | 530 | 86 | 1,049 | 183 |
| `hifi_revio_wgs` | 311 | 240 | 715 | 412 |
| `ecoli_ont` | 49 | 48 | 234 | 226 |

Overlap search (#380) and alignment (#381) have become faster since. In v0.12.0 the same
runs took 98, 57, 75 and 21 s with `--fast` and 140, 91, 111 and 63 s by default.

**The layout is thinned by depth.** A layout needs about 40× of each locus and starves
far above that, so the reference is built from every n-th read. The depth is how often
minimizers occur: the value that half of all occurrences reach. It used to be
estimated from the number of distinct minimizers, but at depth nearly all of those are
sequencing errors seen once, so that 300× HiFi was not thinned at all.

### The match model

The candidates above choose an alignment, a consensus or an LZ parse first and then
write it down. `fqxv_seq::matchcm` writes no positions or lengths at all. Encoder and
decoder keep the same table of sampled 20-mers over the bases coded so far, both
follow the copy it finds, on either strand, and the stream holds one flag per base
saying whether the copy was right. The flag is almost free after a long agreement.
After a miss the encoder looks ahead and signals how the copy goes on (substitution,
insertion, short deletion, or dropped), so a sequencing error costs a few bits and
the copy survives it. Bases without a copy come from a small order-k model.

That suits reads that overlap a few earlier ones almost exactly, which is
ordinary-coverage HiFi. It loses where one consensus covers everything (300× HiFi)
and on older, noisy Nanopore data, where few 20-mers survive the error rate. Memory in both
directions is at most two bytes per base of the block. The decoder runs the same model
as the encoder, so it is slower than the LZMA and tiling decoders.

### The k-mer graph coder

**Where the bits went.** On `ecoli_ont` the tiler codes each read against one other raw read,
so it pays for the errors of both, about one edit every ten bases, and ignores the rest of
the coverage. Of the 0.868 bits/base of the deeper `-l 9` block, 0.38 were the lengths of
the matches between edits, 0.20 the edit types, 0.09 inserted and 0.07 substituted bases,
0.07 indel lengths and 0.06 bases without a tile.

`fqxv_seq::graphcm` (method `7`) pays mostly for the errors of the read being coded. Encoder
and decoder count, for every 18-mer on either strand, which bases followed it in the reads
so far. Predicting from those counts is a vote of the whole coverage. The difficulty is
that an error breaks the next 18 k-mers of the read. So the coder does not look up the
read's own k-mer but the genome's: after an unexpected base it follows up to 32 hypotheses
(substituted, inserted, deleted, a variant), each with a cost, and the bases that follow
settle which one was right. After each read the cheapest path is counted into the table. A
base is coded as up to three yes/no decisions, "is it the likeliest one?" and so on,
mixed from the graph, sequencing-error contexts and two order-k models. No positions,
strands or edit scripts are stored.

The first version (#486), with one thread a block and the default's 64 MiB blocks. 16
threads, whole files, every archive decompressed and compared; `ecoli_ont` is DRR205413,
the others are ERR15516490 (305 Mbase) and `ecoli_promethion` (1.35 Gbase):

| | | sequence | archive | compress | decompress |
| --- | --- | ---: | ---: | ---: | ---: |
| `ecoli_ont` | default, before | 34.4M | 192.2M | 48 s, 7.3 GB | 17 s, 4.7 GB |
| | default | **23.8M** | **181.5M** | 106 s, 8.4 GB | 57 s, 4.7 GB |
| | `-l 9`, before | 33.4M | 189.4M | 85 s, 3.9 GB | 113 s, 1.3 GB |
| | `-l 9` | **22.7M** | **178.7M** | 197 s, 5.2 GB | 272 s, 1.6 GB |
| ERR15516490 | default, before | 19.7M | 159.7M | 122 s, 8.9 GB | 17 s, 5.0 GB |
| | default | **11.7M** | **151.8M** | 95 s, 9.2 GB | 41 s, 4.9 GB |
| | `-l 9`, before | 22.2M | 161.3M | 85 s, 4.6 GB | 127 s, 1.3 GB |
| | `-l 9` | 12.9M | 152.0M | 138 s, 5.9 GB | 218 s, 1.7 GB |
| `ecoli_promethion` | default, before | 39.8M | 428.2M | 298 s, 14.5 GB | 53 s, 9.8 GB |
| | default | **29.8M** | **418.3M** | 238 s, 15.4 GB | 95 s, 9.6 GB |
| | `-l 9`, before | 37.8M | 423.0M | 149 s, 12.9 GB | 118 s, 4.6 GB |
| | `-l 9` | **27.1M** | **412.3M** | 195 s, 18.5 GB | 197 s, 7.3 GB |

CoLoRd for comparison, `-p ratio -q org` and then its lossy default beside `--quality-bin ont`
(the qualities kept differ, so the lossy sizes are not at matched fidelity):

| | sequence, fqxv / `-l 9` / CoLoRd | archive, fqxv / CoLoRd | lossy, fqxv / CoLoRd |
| --- | ---: | ---: | ---: |
| `ecoli_ont` | 23.8M / **22.7M** / 28.2M | **181.5M** / 191.6M | **67.6M** / 76.8M |
| ERR15516490 | **11.7M** / 12.9M / 16.6M | **151.8M** / 168.7M | **39.9M** / 49.9M |
| `ecoli_promethion` | 29.8M / **27.1M** / 27.4M | **418.3M** / 448.3M | **65.0M** / 72.7M |

What is left of the gap is on `ecoli_promethion`, where the default's 21 blocks each learn the
genome anew.

Compression can get faster, because the graph beats the tiler by so much on the first block
that the tiler is not run on the rest.

**It is slow to read.** Decoding does all the work of encoding, 0.4 to 0.6 µs a base on one
thread per block, and the qualities wait for the bases. More threads than blocks did not
help, which was worst at `-l 9` with its 256 MiB blocks; the lanes below are what changed
that. `--fast` leaves the coder out.

#### Lanes and one block for the file

The coder gains from every read of the same place, so the default's five blocks of
`ecoli_ont`, each a part of the genome, cost 23.8M where one block costs 20.9M. One block
used to mean one thread. Now a block of 16 Mbase or more is coded in up to 32 *lanes* at
once (stream version 2):

- Each lane has its own range coder, hypotheses and models. All lanes read one k-mer
  table, which changes only between rounds of 8192 bases a lane, when what each lane
  counted is added in lane order. So a lane's bytes do not depend on how far the others
  are, and the stream is the same on any number of threads.
- Which lane codes which read follows from the read lengths: the next read goes to the
  lane that is free first, as if all coded at one speed.
- A lane counts the settled part of a read after every round. Waiting for the end of the
  read, as one lane does, left the others without a 100 kb read's bases for all of it:
  a table 57 kb behind costs 0.1%, one 820 kb behind 1.4%.
- The lanes merge what their models learnt at doubling intervals, and they start one
  after another: the first alone for 2 Mbase, then two, four and so on, each with a copy
  of the first one's models.

Without the last two, 16 lanes cost 1.9% on the grouped blocks of `ecoli_ont`. With them
16 lanes cost 0.4% there, and on the whole file each doubling of the lanes costs 0.2% of
the sequence, which is 0.02% of the archive.

With lanes a block no longer bounds the threads, so the container can make it large.
Where the graph coder is on, every other candidate is at least 15% behind it on the
first reads (16 MiB of a group of overlapping reads, or the first 64 MiB of a stream) and
eight lanes cost at most 1% there,
the file is coded by it alone, with order-k as the floor: blocks of up to 1 GiB of bases,
and one block for a file of up to 1.5 GiB (`Params::sequence_graph_alone`). The other
codecs are not run, and the qualities of such a block are cut into more segments, one for
every 24 MiB. Anything else is coded as before, and there the graph coder codes a block
in one lane.

**Lanes are not for amplicons.** On 16 MiB blocks of the 12 Nanopore runs of the
robustness corpus, eight lanes add 0.04 to 0.33% to the graph stream of the whole-genome
and RNA runs and 2.3 to 10% to that of nine of the ten amplicon runs. One of them, whole
(208 Mbase), is 9.34M in one lane, 1.6% more in two, 5.9% in eight and 11.3% in 26.
Sharing the models after every round still leaves 6%, and rounds of 1024 or 65536 bases
5%, so neither the models nor the age of the table explains it; it is not understood.
Before the test on the sample, three of those runs were 0.5 to 1.2% larger than without
lanes.

The constants were tuned on whole files, and kept where all three agreed: 32 hypotheses
instead of 12 (1.7%), a longer doubt about a k-mer's favourite (`UNSURE`, 0.5%), and
five of the costs of a parting (about 1.5% together). Dropping hypotheses 256/16 bit behind
the best instead of 192 saves another 0.2% and takes 28% longer, and was left out.

16 threads on 12 cores, whole files, every archive decompressed and compared. ERR15516490
was also written on 5 threads, byte for byte the same:

| | | sequence | archive | compress | decompress |
| --- | --- | ---: | ---: | ---: | ---: |
| `ecoli_ont` | default, #486 | 23.8M | 181.5M | 106 s, 8.4 GB | 57 s, 4.7 GB |
| | default | **20.2M** | **177.1M** | 53 s, 6.2 GB | 49 s, 3.3 GB |
| | `-l 9`, #486 | 22.7M | 178.7M | 197 s, 5.2 GB | 272 s, 1.6 GB |
| | `-l 9` | **20.2M** | **176.0M** | 116 s, 4.8 GB | 152 s, 3.3 GB |
| ERR15516490 | default, #486 | 11.7M | 151.8M | 91 s, 8.8 GB | 40 s, 4.9 GB |
| | default | **11.4M** | **151.1M** | 39 s, 6.1 GB | 39 s, 3.7 GB |
| | `-l 9`, #486 | 12.9M | 152.0M | 138 s, 5.9 GB | 218 s, 1.7 GB |
| | `-l 9` | **11.4M** | **150.3M** | 117 s, 5.0 GB | 144 s, 3.2 GB |
| `ecoli_promethion` | default, #486 | 29.8M | 418.3M | 256 s, 17.3 GB | 115 s, 9.4 GB |
| | default | **21.6M** | **408.8M** | 124 s, 11.9 GB | 116 s, 6.7 GB |
| | `-l 9`, #486 | 27.1M | 412.3M | 195 s, 18.5 GB | 197 s, 7.3 GB |
| | `-l 9` | **21.6M** | **405.6M** | 372 s, 7.9 GB | 523 s, 5.8 GB |

CoLoRd's sequence is 28.2M, 16.6M and 27.4M, so `ecoli_promethion` is no longer behind.

`-l 9` codes a block's qualities as one stream, on one thread. With one block for
`ecoli_promethion` instead of six that is 1.3 MB less quality and 2.7 times the time to
read, where the two smaller files, of two blocks before, read faster for the lanes.

A block this large is held whole: `ecoli_promethion` is one block of 1.35 Gbase, which
takes 12 GB to write and 6.7 GB to read on any number of threads, where 64 MiB blocks
took less on fewer threads. Reading is no faster than before on that file, because the
bases still come before the qualities and the lanes get 7 times one thread out of
12 cores, not 12: they wait for each other at every round, and they share the table.

**What did not help here.** Qualities as a context for the bases save 8% of the
sequence, but the bases are worth 10% of the quality stream as *its* context, and only one
of the two can come first. Larger rounds, 16384 to 65536 bases, are up to 18% faster and
cost 0.03 to 0.18%. A table above 2^28 entries is not reached; 2^26 costs 1.3% on a
300 Mbase block. *k* of 16, 20, 22 and 24 cost 2.6, 0.9, 2.2 and 3.8% against 18.

**Not on PacBio.** With few errors, following one copy usually costs less. The sizes are for
the default's grouped blocks. On the two Revio sets the graph is 5 to 33% larger than the
match model in every block. At the 300x of `ecoli_hifi` it is 26% smaller, and would
take the sequence from 10.2M to 7.6M, below CoLoRd's 9.0M. But that is 0.4% of the archive,
for 239 s instead of 124 s to compress and 145 s instead of 83 s to decompress.

**What did not help.** *k* of 14 or less is far worse, 20 or more slightly worse at this
table size. A table of twice or four times the size saves 2%, one of half costs 6 to 9%.
A beam of 8 costs 2% and one of 4 costs 11%; 16 saves 0.5%. Counting k-mers only once
they have been seen twice costs 5%.

### Order-k as a floor

Order-k is coded last, twice at level 8 and above: with the dense order-11 table alone,
and with a hashed order-13 table of up to 400 MB on top. Each stops at the end of the
read that takes it past the smallest other candidate (and past the shared-reference
stream, where the block has one), because from there it cannot be kept. So the archive
is what coding both in full gives, which skipping the hashed table outright could not
promise: how often it wins on real long reads has not been measured. To measure it, run
with `FQXV_DIAG_SEQ=1`, which codes everything in full and prints a line per block, and
look for a `hashed` smaller than every other size on its line.

On synthetic reads (64 Mbases at 5% error, 30 Mbases at 0.1%; not real data) both
order-k streams lost every block. Stopping early cut the time they take by 58% and 84%
on small genomes read many times over, and by 22% and by nothing on large repetitive
ones at under 1x, where every candidate is of similar size. The two passes together
took 2 to 3% of the CPU time of compressing the 64 Mbase sets.

### Grouping reads into blocks

A block can only save what its own reads have in common. On the full Revio WGS run
(1.35 Gbase, 6 blocks) the match model takes 77.2 MB for the sequence in file-order
blocks. `--max` picks the reads of each block by overlap instead and takes 29.2 MB,
close to the 28.5 MB of the whole file as one block. The archive went from 123.5 to
75.6 MB when this was added, and is 71.3 MB with the current quality model, against
86.4 MB for CoLoRd's `-p ratio`. The original order costs a few
kilobytes. Names cost 0.1 MB more, because their counters no longer step by one.

It pays less where one block already covers the genome many times: 0.2–0.5% of the
archive on amplicon and bacterial HiFi, and 1.4% on a recent Nanopore run. On an
older, noisier Nanopore run the grouped archive was larger, and the encoder, which
tries both, kept the other. It codes the grouped archive first. The other one is given
up once it is larger, or, on files small enough for the shared reference, as soon as its
sequence alone is larger than the grouped one's by more than the read order and 0.1% of
the names and qualities. That comes before the qualities are coded a second time. How reads are chosen, the layout and the memory bounds are in
[Container format](container.md#grouped-long-reads).

### Cost / benefit

The benchmark settled the priority, and the levers paid off without closing the
gap. On ONT the tiling codec plus anchor-restricted coding took the sequence
stream from 58.8M (the old within-read baseline) to 33.4M — against CoLoRd's
31.4M at default and 28.2M at `-p ratio`. On high-coverage HiFi the shared
whole-file reference reaches 0.064 bits/base against CoLoRd's 0.046–0.050. On
ordinary-coverage HiFi raw-LZMA, tiling and then the match model took the stream
from 1.39 to 0.46 bits/base, against CoLoRd's 0.19–0.26; that is where the most is
left to gain. Grouping reads by overlap under `--max` reaches 0.17 there.

### Suggested sequencing

1. ~~**ONT/HiFi lossy binning tables**~~ (from Lever 1) — **done.** Smallest
   change, and the biggest *absolute* archive shrink since quality is 72–74% of
   the file. Still needs a downstream-fidelity check (`concordance.sh`) to set
   cutpoints honestly; the current cutpoints are CoLoRd's, not ones fqxv
   validated.
2. **Overlap sequence codec** (Lever 2) — **shipped**, plus two sibling methods
   since. `fqxv-lroverlap` is wired behind a sequence-method tag with `is_long_read`
   gating and a full decode path, auto-selected and kept only when it beats order-k;
   the consensus reference is now assembled once for the whole file and stored once.
   Two more per-block sequence methods joined it (each kept only when smallest):
   **raw large-window LZMA** for ordinary-coverage long reads — the Revio WGS lever
   that took that archive from 9.7× to 17× — and **multi-reference tiling** for
   Nanopore, coding each read against earlier raw reads (best-of-N at `-l9`/`--max`)
   and aligning only inter-anchor gaps (#231), which brought ONT level with CoLoRd's
   default preset.
   What remains is consensus *quality* on ONT —
   the draft consensus still sits above a raw read's error rate, which bounds how far
   tiling and the reference path can go.
3. Quality base-context (rest of Lever 1) — **shipped**, and it overshot the
   estimate: the sequence-conditioned, context-mixed coder took HiFi quality
   below CoLoRd's rather than the ~nil headroom predicted from this ONT data.

## Benchmark

Long-read runs are rows of the main parallel matrix rather than separate job
files — see `bench/README.md`. The datasets live in `bench/panels/datasets.tsv`
and are compared against CoLoRd (`-q org`, lossless; the platform's mode, at
default and `-p ratio`) plus gzip/zstd/xz:

- **`ecoli_ont`** (DRR205413: 21,140 reads, mean 14.2 kb, max 91.7 kb, mean
  Q≈11.5 — ragged, noisy older-basecaller ONT, ~65× E. coli).
- **`ecoli_hifi`** — the narrow-Q / low-error regime where the DNA lever matters
  most, subsampled from SRR11434954 (E. coli E2348/69 HiFi) to ~120k reads /
  ~1.5 Gbp (~300×) by `bench/scripts/fetch.sh`.
- **`ecoli_promethion`** — a current PromethION R10.4.1 run (ERR14126979, first 120k reads,
  1.35 Gbase).

The lossy binning tables are matrix points too, compared against `colord-lossy`.
Submit the matrix with `bench/scripts/submit_parallel.sh`. The `fqxv-lroverlap`
bits/base figures come from the crate's own harness rather than the matrix:

```bash
cargo run --release -p fqxv-lroverlap --example encode -- reads.fastq [ont|hifi]
```
