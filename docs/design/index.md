# Design

`fqxv` treats a FASTQ record as three streams and compresses each with a
purpose-built codec, then composes them into a parallel, block-based container.

## The three streams

| Stream | Share of a lossless archive | What moves it |
| --- | --- | --- |
| Quality scores | ~50% | a context-model entropy coder |
| Sequence | most of the rest | an order-k adaptive base model |
| Read names | small | a positional tokenizer |

## The crates

Each algorithm is a standalone crate, so the codecs can be used and published
independently:

```mermaid
graph TD
    CLI[fqxv-cli] --> C[fqxv &#40;container&#41;]
    C --> TOK[fqxv-tokenizer]
    C --> SEQ[fqxv-seq]
    C --> FQZ[fqxv-fqzcomp]
    C --> REO[fqxv-reorder]
    C --> LRO[fqxv-lroverlap]
    TOK --> RANS[fqxv-rans]
    SEQ --> RANGE[fqxv-range]
    SEQ --> DNA[fqxv-dna]
    FQZ --> RANGE
    REO --> RANS
    REO --> RANGE
    REO --> SEQ
    REO --> DNA
    LRO --> SEQ
    LRO --> RANS
    LRO --> RANGE
    LRO --> DNA
    LRO --> ALIGN[fqxv-align]
```

Three leaf crates sit below the codecs and are shared by several of them:
`fqxv-dna` (nucleotide primitives — the 2-bit ACGT lookup and reverse
complement), `fqxv-bytes` (on-disk byte primitives — LEB128 varints, zig-zag,
the bounds-checked reader), and `fqxv-align` (banded/WFA sequence alignment).
They are omitted from some edges above to keep the graph legible.

- **`fqxv-rans`** — rANS Nx16 entropy coder (32 interleaved states, 16-bit
  renormalization), with scalar, AVX2, and AVX-512 backends selected at runtime
  (the widest detected path wins). The AVX2 and AVX-512 paths cover order-0
  encode and decode; order-1 and everything below AVX2 run the scalar reference.
- **`fqxv-range`** — a Subbotin carryless range coder plus an adaptive
  frequency model; the backend for the quality and sequence context models.
- **`fqxv-fqzcomp`** — a fqzcomp-style quality model: each symbol is coded under
  a context of the two previous qualities and position, one adaptive model per
  context, reset at read boundaries. Long reads instead take a
  sequence-conditioned context (previous qualities, the current and next base, and
  the homopolymer run-length), coded as binary decisions with logistic context
  mixing — the mode is recorded on the stream, so short-read output is unchanged.
  Opt-in lossy binning: Illumina 2/4/8-level, plus ONT and PacBio HiFi tables (see
  [Long-read support](longread.md)).
- **`fqxv-seq`** — an order-k adaptive base model over a 2-bit A/C/G/T alphabet;
  non-ACGT bytes go to a delta-coded exception list. Also carries the clean-room
  LZMA the container uses for its raw-sequence method and the reorder path uses
  for its packed reference, and the match-model coder for long reads
  (`matchcm`), which predicts each base from an earlier copy on either strand.
- **`fqxv-tokenizer`** — splits names into digit/non-digit runs and models each
  token against the previous record's token at the same position (match / delta
  / literal), rANS-coding the op and payload streams.
- **`fqxv-reorder`** — canonical-minimizer read clustering (see
  [Read Reordering](reordering.md)).
- **`fqxv-lroverlap`** — cross-read overlap coding for long reads
  (minimizers → overlaps → layout → consensus → per-read banded edit script →
  rANS). **Wired into the container**: it is the sequence path for long-read
  blocks, auto-selected per block via the sequence stream's method byte and kept
  only when it beats the order-k model — see [Long-read support](longread.md).
- **`fqxv-shortref`** — assembles a reference from short reads and codes them as
  positions on it plus their differences, keeping file order. The
  container uses it only with the hidden `--shared-reference` flag.
- **`fqxv-dna`** — a leaf crate of shared nucleotide primitives (the 2-bit ACGT
  lookup and reverse complement) that `fqxv-seq`, `fqxv-reorder`, and
  `fqxv-lroverlap` build on; the single source of truth so those variants can't
  drift.
- **`fqxv-bytes`** — a leaf crate of shared byte-serialization primitives
  (LEB128 varints, zig-zag, the bounds-checked reader) that `fqxv-seq`,
  `fqxv-reorder`, `fqxv-fqzcomp`, and `fqxv-tokenizer` all read/write on disk; the
  single source of truth for those encodings.
- **`fqxv-align`** — a zero-dependency leaf crate of edit-distance alignment
  primitives under one unit-cost model: banded Needleman-Wunsch (with an AVX2
  anti-diagonal backend) and clean-room WFA, whose work scales with the alignment
  score rather than the sequence length. `fqxv-lroverlap` aligns the gaps between
  chained anchors with these and re-exports the names.

## Clean-room provenance

The CRAM-family codecs (rANS Nx16, the fqzcomp quality model, the name
tokenizer) are implemented from the published CRAM 3.1 codecs specification and
source papers — not translated from C. See `THIRD-PARTY-NOTICES.md` in the
repository. Everything is dual-licensed MIT OR Apache-2.0.

Every compression path is pure-Rust and self-contained: there is **no external or
C compression library** anywhere in the stack. The whole-file reference frame of
the reordering codec was once handed to xz/`liblzma`; it is now coded with the
in-tree order-k `fqxv-seq` model or, more often, with `fqxv-seq`'s own clean-room
LZMA over the 2-bit-packed consensus — whichever comes out smaller.

## Design principles

- **Measure, don't assume.** Codec choices are made on measured bytes, per input.
  The long-read overlap codec, for instance, is adopted for a block only when it
  actually beats the order-k model, and the whole-file global reference frame is
  written only when it nets a size win over the block-local codecs — so a codec
  can never enlarge the archive.
- **Parallelism is a first-class concern.** Everything blocks and fans out with
  `rayon`; output is deterministic across thread counts.

## See also

- [Container Format](container.md) — the on-disk byte layout, the footer index and
  random access, and the versioning/evolution policy a third-party reader would be
  written against.
- [Read Reordering](reordering.md) — the clustering and differential coding behind
  `--order any` / `--order shuffle`.
- [Long-read support](longread.md) — what works on ONT/PacBio today, the
  measured per-stream gap to CoLoRd, and the overlap codec that closes it.
- [Shared reference for short reads](shared-reference.md) — coding short reads
  against a reference assembled from the file. Partly implemented, behind a hidden flag.
- [Static-table quality coding](static-quality.md) — coding four-value Illumina
  qualities from a table fitted to the file, sixteen reads at a time. Readable by
  this release; written only behind a hidden flag so far.
- [Testing & Robustness](testing.md) — coverage map, decoder-robustness
  guarantees, cross-release compatibility, and roadmap drawn from the upstream
  tools' issue trackers.
