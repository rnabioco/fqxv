# Golden archive fixtures

Small `.fqxv` archives written by earlier builds, kept so later releases can
prove they still decode them. Those in `releases/` were written by release binaries
([below](#written-by-releases)). Those beside this file were written by
`make_fixtures`, built from the source tree of the commit that added them. Such a
development build may write bytes that no release does. `manifest.tsv` records what each one is expected to
decode to (byte length and CRC-32C of the decoded stream); the archives
themselves are the fixture, the expected plaintext is not checked in.

Consumed by `../golden.rs`. Also seeds the container fuzz target's corpus, which
otherwise starts from nothing and has to guess the magic and a valid header CRC
before it reaches any decode path.

## Why these exist

Every other test in the workspace compares a build against itself — the
round-trips, the proptests, the fuzz targets, the thread-determinism
byte-comparisons, the accession corpus (which recompresses from FASTQ each run).
All of them are invariant to a change that moves the encoder and decoder
together, and that is exactly the change that breaks archives already on disk.
Reordering context-model initialization in `fqxv-seq`, altering rANS frequency
normalization, repacking a fqzcomp context, changing a minimizer parameter: each
round-trips perfectly, passes everything, and leaves every existing `.fqxv`
either rejected or misdecoded. These fixtures are the only thing that notices.

## Coverage

One fixture per on-disk path, because a fixture whose input is too thin falls
back to another codec and pins nothing new.

| fixture | what it pins |
| --- | --- |
| `plain_se` | plain layout, order-k sequence codec, position-context quality |
| `paired_labels` | `G=2` interleaving, header extension tag `0x01` (member labels) |
| `nonacgt` | order-k exception list (`N`, lowercase, IUPAC) |
| `hashed` | hashed high-order sequence tier (`-l8` and up) |
| `multiblock` | several row groups under one footer |
| `bin8`, `bin4`, `bin2`, `bin_ont`, `bin_hifi` | each lossy binning tag |
| `longread` | sequence method 4 (tiling), single reference; quality mode 3 |
| `ont_tiled` | method 4 with best-of-4 references and a wide band |
| `overlap` | method 1 (per-block overlap consensus); quality mode 4 |
| `longread_ref` | method 2 and the whole-file reference frame |
| `lzma` | method 3 (raw-sequence LZMA) |
| `match_model` | method 5 (match model), several blocks, non-ACGT runs |
| `quality_chunked`, `quality_chunked_q` | chunked quality, modes 5 and 6 |
| `quality_geometry`, `quality_geometry_chunked` | quality mode 7: balanced tree, serial; ranked tree, chunked |
| `quality_feature` | mode 7 announced in `required_features` (bit 0x10); the two above were written without it |
| `reorder` | reorder layout, regenerated names, global reference (2-bit LZ) |
| `reorder_keep`, `reorder_paired` | reorder with a stored permutation, single-end and `G=2` |
| `reorder_discard` | reorder, names coded in clustered order |
| `reorder_norescue`, `reorder_rescue` | sequence block versions 2 and 3 (the others use 4) |
| `reorder_ref_orderk` | reorder global reference coded order-k |
| `shared_paired` | method 6, `G=2`: extend, rewrite and literals frames, a block without the reference |
| `shared_single` | method 6, single-end 50-base reads |
| `shared_parity` | the reads of `shared_paired`, with parity on the frames; the two above were written without it |
| `static_paired` | quality table (`required_features` bit 0x20, extension tag `0x82`, two table frames), quality coded from it and, in one block, by the adaptive coder |
| `static_reorder` | the same table in the reorder layout, `G=2` |
| `shared_static` | a quality table beside the frames of a short-read reference; feature bits 0x28 |
| `shared_matched` | quality coded from the table beside where the reads match the reference (`required_features` bit 0x200, stream method `0x41`), and one block by the adaptive coder; feature bits 0x228 |
| `shared_tails_paired`, `shared_tails_single` | reads that run into an adapter, coded by templates stored with a chunk (`required_features` bit 0x800); feature bits 0x808 |
| `names_compact` | compact names (`required_features` bit 0x40): a coordinate pair and a string list, and one block in the older form; `G=2` |
| `names_units` | UUIDs and number lists apart from the names (`required_features` bit 0x100): new, repeated and recurring UUIDs, both forms of a list and repeated lists, and one block in an older form |
| `shared_unordered` | the reads of `shared_static` with their spots sorted and numbered; feature bits 0xA8 |
| `lens_orderk`, `lens_match`, `lens_graph` | read lengths coded in sequence methods 0, 5 and 7 and left out of the quality stream (`required_features` bit 0x1000) |
| `lens_shared` | quality without lengths beside a shared reference; `G=2`; feature bits 0x1008 |
| `lens_reorder` | read lengths coded in the quality stream of the reorder layout |
| `metadata` | header extension tag `0x02` and the section it announces: source files and the user's JSON (`support::metadata()`) |
| `encrypted`, `encrypted_longread` | encryption envelope; sealed reference frame |
| `encrypted_grouped` | sealed read order, and blocks sealed as those of a grouped archive; feature bits 0x16 |
| `encrypted_shared` | sealed frames of a short-read reference; feature bits 0xA |
| `encrypted_shared_static` | the same with a sealed quality table; feature bits 0x2A |

The passphrase of the encrypted fixtures is `support::PASSPHRASE` in
`../support/mod.rs`. That file also lists the on-disk bytes each fixture must
show; `golden.rs` asserts them, so a fixture cannot be dropped or quietly stop
exercising its path.

### Written by releases

`releases/` holds archives written by the `x86_64-unknown-linux-musl` binaries attached
to the GitHub releases. A name starts with the version that wrote it, and the note in
`releases/manifest.tsv` gives the options. The expected length and CRC-32C are those of
what the same binary decoded.

| fixture | what it pins |
| --- | --- |
| `v0.5.0-blocks`, `-hashed`, `-bin8` | plain layout: exceptions and several blocks, hashed tier, lossy quality |
| `v0.5.0-paired` | `G=2` from before slot labels |
| `v0.5.0-any`, `-shuffle`, `-norescue` | reorder layout: with a permutation (`G=2`), without one, single-contig blocks |
| `v0.5.0-ont_max`, `-hifi`, `-hifi_ref`, `-hifi_lzma` | sequence methods 4, 1, 2 and 3; quality modes 3 and 4 |
| `v0.6.0-paired` | slot labels, the first header extension |
| `v0.6.1-cell` | `G=4`, found in one interleaved input |
| `v0.7.0-ont_chunked`, `-hifi_chunked` | quality modes 5 and 6 |
| `v0.8.0-encrypted`, `v0.8.1-encrypted_ref` | encryption envelope: `G=2` in several blocks; sealed long-read reference |

Each path is there once, from one of the releases from v0.5.0 on that write it; the
older format-1.0 releases, v0.3.0 and v0.4.0, are not covered. v0.5.1, v0.5.2 and
v0.6.2 have none: for the 22 combinations of input and options tried, each wrote the
same bytes as the release before it. So did v0.8.0 and v0.8.1 without encryption.

Not covered: forms that decode but that no 1.x release wrote (quality mode 1,
the warm-frozen chunk variant, reorder reference method 0).

## Regenerating

```sh
cargo run --release -p fqxv --example make_fixtures -- crates/fqxv/tests/fixtures
```

Only missing fixtures are written; an existing archive and its manifest row are
left alone. Fixtures of quality modes 3-6 cannot be written again: the encoder now
uses mode 7, and `make_fixtures` stops when an archive misses its path.

**Regenerating is almost always the wrong response to a failing golden test.** A
failure means this build no longer reproduces what an earlier one wrote, which is
the regression the fixtures exist to catch; regenerating (which takes deleting
the fixture first) makes the red go away and ships it. Regenerate only when adding a fixture, or when a format change has
been made deliberately and gated per the evolution policy in
`docs/design/container.md` — and then keep the old fixtures as well, since the
whole point is that they must still decode.

Adding a fixture for a newly added layout or codec is encouraged. After a release that
writes something new, add an archive written by its binary to `releases/`, with a row in
the manifest there and in `support::REQUIRED`. `make_fixtures` does not touch that
directory. A release that writes the same bytes as the one before needs none.
