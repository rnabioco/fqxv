# External reference for short reads

> **Status: not implemented, not scheduled**
> ([#493](https://github.com/rnabioco/fqxv/issues/493)). A prototype measured it; it is on the
> branch `research/ref-option`, driven by environment variables, and is not for merging.

## Summary

An opt-in `--reference` codes short reads against a FASTA that the user keeps, instead of
storing a reference assembled from the reads. On human data it saves about 12 to 15% of the
whole archive, more for shallow data and less for deep data. The price is that the archive no
longer stands alone: **without the FASTA, sequences and qualities cannot be recovered.**

## Measured

Default lossless, whole archives (all streams, parity and footer). The reference is hg38
without alternate loci.

| data | without, MB | with, MB | change |
| --- | --- | --- | --- |
| WGS HG001, NovaSeq 6000, 35x | 10,024 | 8,834 | -11.9% |
| WGS HG002, NovaSeq X, 43x | 9,593 | 8,282 | -13.7% |
| WGS HG001 subset, 6x | 2,164 | 1,416 | -34.6% |
| human RNA-seq, NovaSeq X Plus lane A, 30 M pairs | 807 | 705 | -12.6% |
| lane A, GENCODE v50 junction hint | 807 | 688 | -14.8% |
| lane B, 26.6 M pairs | 713 | 610 | -14.5% |
| lane B, hint | 713 | 601 | -15.7% |
| four lanes of one sample, 112 M pairs | 2,801 | 2,591 | -7.5% |
| the same, hint | 2,801 | 2,545 | -9.1% |

- The RNA settings were tried on lane A. Lane B and the four-lane set were not tuned on.
- Most of the WGS gain is the reference no longer being stored (746 MB to 64 MB on HG001).
  Mismatches fell too. Qualities (55% of the archive) and names hardly change.
- Only storing today's read-derived reference as copies of hg38 gives about half the gain
  (-6.1% on HG001, -7.3% on lane A).
- Compression is faster for WGS (719 s to 478 s on HG001, 60 threads) and about level for RNA.
  Decode is level for WGS and 8 to 12 s longer for RNA, about what reading the FASTA takes.
  The prototype reads the FASTA as text on one thread (13 to 18 s).
- All of this predates adapter-aware coding (#492). The two gains probably overlap, so
  measure again before quoting either.

## Decisions

- **Opt-in only.** Never the default, and a reference is never found by itself.
- **The genome FASTA is all a decoder needs.** A GENCODE GTF, if added, is a hint for the
  encoder: junction windows are stored as copies of the genome.
- **No transcript FASTA.** hg38 plus GENCODE v50 basic transcripts is over the limit of
  2^32 reference bases, and transcripts alone did much worse than the genome.
- **Qualities need not survive a lost reference.** They are coded knowing the bases
  (`STATIC_QUALITY`, `QUALITY_MATCH`), and qualities without sequences are useless.
- **The identity record, the warnings and the way back ship in the same release** as the mode.

## How it works

The encoder starts the shared reference from the external sequence rather than from nothing.
Reads are placed, those that fit badly are assembled and appended, and the rest are literals,
as today. Before the held reads are coded (up to 112 M spots), it can:

1. correct the reference where the reads outvote it, so a homozygous variant is paid once per
   archive;
2. list sites where reads split between two bases, and code which one each read has;
3. drop added contigs that save less than they cost;
4. drop genome that no read lies on, so that positions stay cheap (RNA);
5. store the result as an existing frame kind, a rewrite, whose copies come from the external
   sequence.

The decoder change is small: start the reference and the digest chain from the external
sequence instead of from nothing, and read the site list if there is one.

Build in this order, by value:

| step | worth |
| --- | --- |
| start from the genome | nearly all of the WGS gain (-11.6% of -11.9% on HG001) |
| drop unread parts, assemble split reads, prune contigs | about 2 points on RNA (-10.7% to -12.6% on lane A, measured together with the vote) |
| archive-wide correction | 0.25 points on WGS |
| site list | 0.3 points at most on WGS; a small loss on RNA |
| GENCODE junction hint | 1.2 to 2.2 points on RNA |

## Interface

```sh
fqxv compress --reference hg38.fa.gz [--reference-url URL] [--reference-name "GRCh38, UCSC"] ...
fqxv decompress --reference hg38.fa.gz ...
```

`verify --source` and everything else that reads bases or qualities takes `--reference` too.
The hint would be `--annotation gencode.gtf.gz`, encoder only.

`compress` prints this on every run, not only with `-v`:

```text
warning: this archive needs hg38.fa.gz to be read. Without that reference its sequences and
         qualities CANNOT be recovered; only read names can. Keep a copy, or use a reference
         anyone can download again. Recorded: hg38.fa.gz, MD5 <md5>, 194 sequences.
```

It also says when no URL was recorded. `--rm-source` is refused with `--reference` unless the
round trip was checked against the reference read again from disk.

`info` shows the whole record without needing the FASTA. Decoding with no reference, or the
wrong one, fails before any output, with its own exit status:

```text
error: x.fqxv was compressed against a reference and cannot be read without it
  needs: hg38.fa.gz, MD5 <md5>, from <url>; pass it with --reference FILE
error: x.fqxv: hg19.fa.gz is not the reference this archive needs
  chr1: length 248956422 and MD5 <md5> wanted; the file's chr1 is 249250621 long
```

The prototype refuses both, but only at the first frame, saying that it does not follow from
the ones before.

## What the archive records

A critical header record, stored twice as the quality table is (in the clear unless the archive
is encrypted), with one entry per reference file:

| field | needed to decode |
| --- | --- |
| role: sequence, or annotation (encoder only) | yes |
| file name (no directory), size, MD5 of the file and of its uncompressed content | no, to find it again |
| source URL, assembly, release, only if given | no |
| each sequence used: name, length, MD5 of its uppercase bases (SAM `M5`) | yes, this is what is checked |
| how the sequences become one (order, N left out, sequences skipped), as a versioned rule | yes |
| digest of the resulting 2-bit reference, which starts the chain of frame digests | yes |

- **Accept by sequence, not by file.** Any FASTA that holds every listed sequence by length and
  M5 will do, whatever its order, name, masking or compression, and with extra sequences.
  A file MD5 that differs is a note, not an error.
- **Space.** The header's extension region is 64 KiB. hg38 has 194 sequences without alternate
  loci, about 45 bytes each, so 9 to 20 KB. List only sequences that something is copied from.
  A transcript FASTA would not fit.
- **Older readers.** A new required feature bit, `EXTERNAL_REFERENCE`: take the next free one
  (`1 << 11` is `READ_TAILS`,
  `1 << 12` is `CODED_LENS`).
- **Dependencies.** `md-5` is a dependency of the CLI only; the library would need it, or take
  the digests from the CLI.
- **Privacy.** Sequence names in a custom FASTA can be private. Settings like `--source none`
  should drop file names, never the M5s.

## Guidance for users

Use only a public reference that anyone can download again, named with its release (UCSC
`hg38.fa.gz`, or a GENCODE or Ensembl primary assembly). Avoid "latest" links, local edits, and
personal or masked genomes. Keep the FASTA with the archives anyway, one copy per project. Do
not use the mode for the only copy of data under a retention rule unless the FASTA is under the
same rule. `fqxv` should be able to rewrite such an archive to hold its own reference again, at
the price of the saving.

## Starting from the prototype

The branch forked before #492, so expect to rewrite rather than rebase: `encoder.rs` and
`slice.rs` in `fqxv-shortref` changed on both sides.

- `crates/fqxv-shortref/src/external.rs`: FASTA loading, the reference digest, the switches
  (listed in its module comment) and byte meters.
- `crates/fqxv-shortref/src/{encoder,reference,copies,patch}.rs`: seeding, voting, pruning,
  dropping unread parts, the site list.
- `crates/fqxv-shortref/src/{decoder,slice}.rs`: starting from the external sequence, and the
  site base.
- `crates/fqxv/src/container/shared_{read,write}.rs`: the container side.
- `bench/research/ref_junctions.py`: junction windows from a GTF.

The prototype's shortcuts must all go: environment variables, panics on bad input, floating
point allowed in the crate, no identity record, and no fallback when the external reference
does not make the archive smaller. The last is required: keep the read-derived reference then.

## Not measured

One genome build, two human WGS samples, and one human RNA-seq study (two cell types, one
library type). No other species, poly-A library or tumour. Also: `--renumber`, T2T-CHM13
or a pangenome, indel correction (estimated at 10 to 20 MB on HG001), a transcript FASTA as a
hint, parity against damage to the one large rewrite frame, recovery and random access.
