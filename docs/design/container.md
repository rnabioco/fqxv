# Container Format

A `.fqxv` file is a small header followed by a sequence of independently-coded
**row groups** (blocks), then a footer index and an EOF trailer. Row groups are
the unit of parallelism and of coarse random access; the footer lets a reader
seek to any of them without scanning the file.

## Layout

```text
[4]  magic "FQXV"
[1]  format version major (LE)  (reader refuses a differing major)
[1]  format version minor (LE)  (tolerated within a major; informational)
[8]  required_features (LE u64) (coarse capability bits; an unknown set bit is
                                 refused rather than mis-decoded; bit0
                                 GLOBAL_REFERENCE, bit1 ENCRYPTED,
                                 bit2 GROUPED, bit3 SHARED_REFERENCE,
                                 bit4 QUALITY_CTXMIX, bit5 STATIC_QUALITY,
                                 bit6 COMPACT_NAMES, bit7 UNORDERED,
                                 bit8 NAME_UNITS, bit9 QUALITY_MATCH,
                                 bit10 SEQUENCE_GRAPH, bit11 READ_TAILS,
                                 bit12 CODED_LENS)
[1]  sequence context order (k)
[1]  quality binning tag        (0 lossless, 1 bin8, 2 bin4, 3 bin2,
                                 4 ont, 5 hifi)
[1]  flags                      (bit0 '+' normalized; bit1 reordered;
                                 bit2 keep-order; bit3 global-reorder;
                                 bit4 regen-names; bit5 global-reference;
                                 bits6-7 free. An unknown set bit is refused,
                                 not ignored — every flag changes how the
                                 archive is read)
[1]  group size G               (1 single-end, 2 paired, 3-4 single-cell)
[1]  platform tag               (0 unknown, 1 Illumina, 2 Nanopore,
                                 3 PacBio, 4 MGI/BGI)
[2]  ext_len (LE u16)           (bytes of the extension region below)
[ ]  extension region           (TLV records [1 tag][2 len][len bytes]; the tag's
                                 high bit marks a record as critical — an unknown
                                 critical tag is refused, an unknown non-critical
                                 tag is skipped. Tag 0x01 (non-critical) carries
                                 the per-member slot labels; tag 0x02
                                 (non-critical, empty) says that there is a
                                 source metadata section; tag 0x81 (critical)
                                 carries passphrase-encryption parameters — see
                                 [encryption.md](encryption.md); tag 0x82
                                 (critical) carries the quality table's length
                                 and digest)
[4]  header CRC-32C (LE)        (over the header prefix + extension region)
quality table frames (present iff the STATIC_QUALITY feature bit is set; in both
layouts they come right after the header), two copies back to back:
  [4]  "FQXT"  [4] CRC-32C (LE)  [ ] table bytes
                                (the table some blocks' quality is coded from;
                                 its length is in the header's 0x82 record. See
                                 [Quality tables](#quality-tables))
optional whole-file reference frame (plain layout only; present iff flag bit5 and
the GLOBAL_REFERENCE feature bit are set):
  [4]  len (LE)  [4] CRC-32C  [len] reference bytes
                                (one framed long-read consensus reference,
                                 assembled once over the whole file; the footer's
                                 block offsets start past it)
read-order frame (present iff the GROUPED feature bit is set; sealed if ENCRYPTED):
  [4]  len (LE)  [4] CRC-32C  [len] order bytes
                                (which block each read is in; see
                                 [Grouped long reads](#grouped-long-reads))
repeated until the terminator:
  [4]  block sync marker "FQXB"          (recovery scans for it to resync)
  [8]  block payload length (LE, nonzero)
  [4]  CRC-32C of the payload (LE)       (verified before the block is decoded)
  [ ]  block payload
  only with SHARED_REFERENCE, between blocks: reference frames, marked "FQXR"
                                (see [Shared reference for short
                                 reads](#shared-reference-for-short-reads))
[4]  "FQXB" [8] 0               (zero-length terminator frame)
header copy (absent before 0.14; not needed to decode):
  [4]  "FQXH"  [ ] header  [4] CRC-32C (LE)  [4] section length (LE)  [4] "FQXH"
                                (see [Header copy](#header-copy))
source metadata (present iff the header has tag 0x02; a reader may ignore it):
  [4]  "FQXM"  [ ] body  [4] CRC-32C (LE)  [4] section length (LE)  [4] "FQXM"
                                (see [Source metadata](#source-metadata))
footer:
  [4]  n_row_groups (LE)
  per row group: [8] byte_offset (LE)   (points at the group's frame marker)
                 [4] read_count  (LE)
                 per stream (names, sequence, quality, in that order):
                   [8] stream_offset (LE)   (absolute offset of the coded bytes)
                   [4] stream_len    (LE)   (coded length)
                   [4] stream_crc32c (LE)   (over exactly those coded bytes)
  only with STATIC_QUALITY: [4] "FQXQ"  [8] offset  [4] len  [4] CRC-32C (LE)
                                        (of the first copy's table bytes)
  only with GROUPED: [4] "FQXO"  [8] offset  [4] len  [4] CRC-32C (LE)
                                        (of the order bytes)
  only with SHARED_REFERENCE: [4] "FQXS"  [4] frame count (LE)
    per reference frame: [8] offset of its marker  [8] payload length
                         [4] CRC-32C  [1] kind
  [8]  total_reads (LE)
  [4]  whole_file_crc (LE)              (CRC-32C of byte 0 .. total_reads)
  [4]  footer_crc (LE)                  (CRC-32C of the footer body above)
trailer (at EOF):
  [8]  footer_offset (LE)
  [4]  magic "FQXF"
```

The on-disk format is versioned `major.minor` (currently **1.0**, independent of
the crate version). A reader refuses an archive whose **major** differs from its
own — that archive is wire-incompatible — but tolerates a newer **minor**, which is
informational: whatever an older reader cannot handle is refused by a
`required_features` bit, a critical extension tag or an unknown method byte. See
[Versioning and evolution policy](#versioning-and-evolution-policy) for what
warrants which.

**The header is variable-length.** The fixed prefix is 21 bytes and the trailing
CRC is 4, but the extension region between them is *not* always empty — a 1.0
archive records per-member slot labels there (tag `0x01`), so its header is longer
than the 25-byte extension-empty minimum. A reader MUST parse the extension region
(regardless of the minor version — 1.0 archives already use it) and MUST derive the
header length as `prefix + ext_len + 4` from the archive's own `ext_len`. Anything
positioned after the header — the first block frame, a recovery scan's start, the
block offsets recorded in the footer — is relative to *that* length, never a
hardcoded 25.

Each block payload:

```text
[8]  names_digest (LE)                 (xxh3-64 of the block's decoded names)
[8]  seq_digest   (LE)                 (xxh3-64 of the block's decoded sequence)
[8]  qual_digest  (LE)                 (xxh3-64 of the block's decoded quality)
[4]  n_reads (LE)
[4]  names_len (LE)  [ ] names   (fqxv-tokenizer)
[4]  seq_len   (LE)  [ ] seq     (fqxv-seq)
[4]  qual_len  (LE)  [ ] qual    (fqxv-fqzcomp)
```

The three streams are contiguous within the payload, so each one's absolute
`(offset, len, crc32c)` is recorded in the footer index (above). That is what
lets a reader fetch a single **column** — just the names, or just the
sequence — without reading the whole block; see
[Column projection](#footer-index-info-and-random-access). The three
`*_digest` fields are an end-to-end round-trip check over the block's *decoded*
content — one digest per stream (names, sequence, post-binning quality), verified
after decode, so a mismatch localizes which stream a codec round-tripped wrong —
see [Integrity](#integrity).

The stream count is a constant, not a field on disk, so a payload is **exactly**
three streams: a reader that finds bytes left over after the quality stream must
reject the block rather than decode the three it recognizes. Otherwise a payload
carrying a fourth stream would decode and pass every CRC and every content digest
while silently discarding data. Adding a stream within format major 1 is not
permitted; see [the gating rule](#versioning-and-evolution-policy).

### Read lengths

The `fqxv-seq` streams (sequence methods 0, 5 and 7), `fqxv-fqzcomp` quality streams and
LZMA streams store their reads' lengths. Methods 0, 5 and 7 and quality streams hold them
as one array:

```text
[ ]  varint number of reads
[1]  form
       0: a varint for each read
       1: all equal; one varint (omitted with no reads)
       2: coded. [varint total] [1 members] [varint len] [len bytes]
       3: stored elsewhere. [varint total]
```

Forms 2 and 3 take the `CODED_LENS` feature bit: releases without it read any nonzero form
byte as "all equal". `total` is the sum of the lengths, checked after decoding. Form 2 is an
adaptive binary model, range-coded: for each length, how many bits it has (a tree of six
decisions), then the bits below the highest, the first 12 of them modelled by those above
and any others stored as they are. Read `i` uses the models of `i % members`, `members`
being 1 to 4, so the mates of a spot are modelled apart. Form 3 is for a quality stream
whose block has its reads in the sequence stream's order: the lengths are those of the
sequence, as for static tables. The globally reordered layout, where quality can be in
another order, uses form 2. Equal lengths stay form 1, and a form that would not be smaller
stays form 0.

Decoding a form-3 quality stream therefore takes the block's sequence. A client that
[projects](#footer-index-info-and-random-access) quality alone fetches the sequence stream
too, and in a shared-reference archive what that takes
(`quality_needs_sequence`, `decode_quality_with_lens`).

The bit is set only if coded lengths save at least 4 KiB on the first 65,536 reads, and a
byte for each 3,072 bases of them. Variable-length short reads and amplicons do; reads of
ten kilobases do not, and binned short reads in the default mode store no lengths in the
first place. `Params::coded_lens = Some(0)` writes archives for older readers.

### Name stream versions

The first byte of a `names` stream is its version. `1` is the form every release reads.
`3` holds names with their [UUIDs and number lists](#uuids-and-number-lists-in-names) taken
out, and a stream of version 1 or 2 for the rest. `2` is the compact form, `[2] [flags]` and then the streams of version 1, less what the
flags say is coded otherwise at the end:

| flag | what |
| --- | --- |
| `1` | each distinct string is stored once, and the string tokens by number. For sample indexes with sequencing errors |
| `2` | two numeric columns, two tokens apart, are a pair of flowcell coordinates; the column of `x` follows the flags |

A coordinate column is stored as the sorted list of the values that occur in the block, or
as their minimum where they fill most of their range, and then each value's position in
it. On a patterned flowcell the list is the grid of wells, so positions step by a well
rather than by 9 or 10. A position is predicted from the previous one, from the start of
the row where `y` has changed, from a running average, or from nothing, whichever a
trial on the block finds smallest. The residual is range-coded with integer adaptive
models. Values off the grid need no escape, being in the list like any other. Any name
round-trips, padded or not: the pair must be numeric in every name of the block, or
the block is not coded this way.

The encoder codes a block both ways and keeps the smaller. A stream of version 2 is only
written in an archive with the `COMPACT_NAMES` feature bit, so that older releases ask for
an upgrade instead of reporting a malformed stream. A reader that knows the form does not
need the bit. The first 65,536 names decide whether to set it: only if they shrink by
4 KiB, or half a bit each. In the reorder layout it is set only if a block then uses the form.
`Params::compact_names` overrides the choice.

The choice depends on the reads. On the first 30,000 reads or fewer of 87 short-read uploads
to the SRA, fqxv 0.8.1 refused 62 of the `--fast` archives and read 25; two of those 25 were
refused once more of their reads were included. To write archives for older readers from the
library, set `Params::compact_names = Some(false)` (0.8), `Params::name_units = Some(false)`
(0.9), `SharedReference::quality_matches = false` (0.9, binned short reads in the
default mode), and `SharedReference::read_tails = false` (0.10, short reads that run into
an adapter in the default mode).

### UUIDs and number lists in names

A UUID splits into a random number of digit and letter runs, so in a stream of version 1 or
2 every tag after it is in another column in each name. A list of numbers, such as a move
table (`mv:B:c,6,1,0,0`), does the same by its length. Version `3` replaces each by one byte
in the name, a mark. The names then line up again, and are coded as version 1 or 2.

```text
[1]  3
[1]  flags                 (bit0: the UUIDs have capital letters)
[ ]  varint length, and the marked names as a stream of version 1 or 2
[2]  which of the 16 bytes of a UUID are entropy-coded (LE, bit i for byte i)
[ ]  those bytes of all new UUIDs, one [varint length][rANS] stream per position
[ ]  the other bytes as they are, position by position
[ ]  the numbers of the UUIDs marked 4, in byte planes
[1]  number of list streams (at most 16), then for each:
       [1] form   [varint] number of lists   [ ] their lengths, in byte planes
       form 0: [ ] all numbers, in byte planes
       form 1: [ ] the first number of each list, in byte planes
               [varint length][ ] the rest, zeros and ones, range-coded
```

Byte planes are those of the numeric deltas: `[varint width]`, then for each byte of the
values, lowest first, `[varint length][rANS]`; width 0 if there are no values. Neither
they nor the UUIDs store how many there are: the marks tell.

| mark | stands for |
| --- | --- |
| `1` | the next new UUID |
| `2` | the first UUID of this name |
| `3` | the UUID at the same place among those of the name before |
| `4` | a UUID the block has had, by number, counted from 0 in order of appearance |
| `5` | the next list of its stream |
| `6` | the last list of its stream again |

A UUID here is 8-4-4-4-12 hexadecimal digits, all letters in the case that the flags give,
and no such digit or hyphen on either side. A list is at least four numbers of at most nine
digits, each after a comma and without leading zeros. Anything else stays in the name as it
is. If a name already has one of the bytes 1 to 6 in it, the block is coded in an older
form.

Which stream a list is in follows from the name: the first six bytes, or as many as there
are before the list, of the field it is in. Fields begin after a tab or space. Streams are
numbered in order of appearance, and from the 16th on all kinds of field share the last. No tag is
known to the format. In form 1 the model of a flag is picked by the distance from the last
one and the two distances between ones before that.

Numbers in lists, repeated ones included, and marks `1` and `4` may be at most 4,096 per
byte of the stream together, or 2^20 if that is more. A reader refuses a stream with more
before it makes room for them.

The encoder codes a block with and without this and keeps the smaller. As for version 2, a
stream of version 3 is only written in an archive with its feature bit, `NAME_UNITS`, which is
set if the first 65,536 names, or 4 MiB of them, shrink by another 4 KiB. The compact form is then allowed
too. `Params::name_units` overrides the choice.

### Sequence method bytes

The `seq` stream leads with one byte naming its codec, so a block is
self-describing and one file may mix codecs block to block:

| byte | codec |
| --- | --- |
| `0` | order-k context model (`fqxv-seq`) — always coded, the floor |
| `1` | long-read overlap-consensus, block-local (`fqxv-lroverlap`) |
| `2` | long-read overlap against the archive's shared reference frame |
| `3` | raw large-window LZMA over the block's bases (`fqxv-seq`'s clean-room LZMA) |
| `4` | multi-reference tiling against earlier raw reads (Nanopore, PacBio) |
| `5` | match model: bases predicted from an earlier copy on either strand (`fqxv-seq`'s `matchcm`) |
| `6` | short reads against the reference in the archive's reference frames (`fqxv-shortref`) |
| `7` | k-mer graph: bases predicted from what followed the same k-mer in all earlier reads (`fqxv-seq`'s `graphcm`). Only in an archive with the `SEQUENCE_GRAPH` feature bit |

The encoder codes several candidates and keeps the smallest, so the method byte
records a measured outcome rather than a mode the user selected; order-k is always
among them, which is what makes a long-read codec unable to enlarge a block. An
unrecognized value is refused (`UnsupportedMethod`) rather than guessed at, and
methods `2` and `6` fail closed without the reference they need. See
[long reads](longread.md#wiring-and-the-per-block-coverage-cap).

### Quality mode bytes

The `qual` stream opens `[version = 2] [binning tag] [mode]`, and the mode names
its context model:

| byte | model | written |
| --- | --- | --- |
| `0` | position contexts, sequence-blind | short reads |
| `1` | single sequence context | no released 1.x writer |
| `3`, `4` | mixing coder, fixed / per-block context buckets | long reads, through 0.8 |
| `5`, `6` | `3` and `4` in parallel chunks | long reads, 0.7 through 0.8 |
| `7` | mixing coder with sequence-geometry contexts, serial or in chunks | long reads |

Every mode but `0` needs the block's decoded sequence. Releases since 0.7 refuse an
unrecognized mode as `unsupported quality context mode N; this archive needs a newer
fqxv`, but earlier ones call it a malformed stream. So an archive with a mode `7`
block also sets the `QUALITY_CTXMIX` feature bit, which every release from 0.3 refuses
at the header with `upgrade fqxv`. The refusal covers the whole archive, so those
releases cannot run `info` or `verify` on it either. Readers that know the mode take it
from the stream and do not require the bit: archives written before it existed lack it.
The layouts are in `fqxv-fqzcomp`'s `MODE_*` docs.

The header goes out before the blocks. Where the input is read as it is compressed,
the first block decides: the bit is set if its reads average 500 bases or more, and
otherwise long reads in later blocks are coded in modes `3` to `6`. Such input mixes
short and long reads in one file, or is sorted by length. Where all reads are in hand,
the bit is set if any block needs it.

### Quality tables

The first byte of a `qual` stream says which coder wrote it. `2`, the version byte
above, is `fqxv-fqzcomp`. `0x40` is the static-table coder of `fqxv-qtable`, in an
archive with the `STATIC_QUALITY` feature bit:

```text
[1]  0x40
[8]  xxh3-64 of the table the stream was coded from (LE)
[1]  reads per spot (1 or 2)
[ ]  the coded qualities
```

The reads-per-spot byte has to equal the header's group size; a reader that has
the header refuses a stream that says otherwise, and `Index::from_suffix`, which
never reads the header, takes the byte as it stands under the stream's CRC-32C.

Such a stream holds no read lengths. It is decoded with the block's lengths and
bases, so selecting quality alone decodes that block's sequence too, as it does for
long reads. The table is in the two frames after the header, and a reader uses the
first copy whose marker, CRC-32C and digest (against the header's `0x82` record)
all hold. A stream names its table by digest: one that names another table than
the archive's is refused before anything is decoded. With both copies damaged,
blocks coded from the table cannot be decoded; `decompress --recover` still returns
the blocks that the adaptive coder wrote.

`0x41` instead of `0x40`, in an archive with the `QUALITY_MATCH` feature bit too, says that
the stream was also coded beside where the reads match the [shared
reference](#shared-reference-for-short-reads); the rest is laid out the same. A decoder
takes every base that is not the reference's for N, and in place of the base after each
position the read's class: 0, 1 or 2 mismatches, 3 for three or four, 4 for more, 5 for a
read that is not on the reference. N in a read is no mismatch. In a block whose sequence is
stored without the reference, every read has class 5. See
[static-quality.md](static-quality.md#beside-matches-to-the-reference).

Mode `7` has a feature bit so that older releases ask for an upgrade; readers that
know it do not need the bit. `STATIC_QUALITY` is required of every reader, because
of the frames: one that does not expect them would read the first as a block. The
bit is set exactly when the archive has a table. Where the input is read as it is
compressed, the first block decides that as well: the table is fitted to it, and
kept if it pays for itself there; an encoder that tries the [shared
reference](#shared-reference-for-short-reads) asks its whole first chunk. With
`ENCRYPTED` the frames hold the sealed table: the header's length and digest, the
frames' CRC-32C and the footer entry are those of the sealed bytes, and the digest a
stream names is that of the table itself. A table is never combined with more than
two reads per spot or with the long-read layouts (`GLOBAL_REFERENCE` in the plain
layout, `GROUPED`). The design and its
measurements are in [static-table quality](static-quality.md).

## Header copy

Between the terminator and the footer stands the gap that a streaming reader never
reaches and a seeking one jumps over. It holds, in this order, a second copy of the
header and the [source metadata](#source-metadata) section:

```text
[4]  "FQXH"
[ ]  the header as at the start of the file, its own CRC-32C included
[4]  CRC-32C of everything above (LE)
[4]  length of the whole section (LE)
[4]  "FQXH"
```

It takes 16 bytes more than the header, so 41 bytes at the least. `decompress
--recover` reads it when the header at the start fails any of its checks, and only
then, so it never overrides a good header. It searches back from the end for the
closing marker, which needs neither the trailer nor the footer. A file cut before the
copy has lost it.

No feature bit announces it, and it changes no offset that a reader computes: the
footer's block offsets come before it, and `footer_offset` counts it. Releases before
0.14 decode such archives as before. Archives that they wrote have no copy, and
`--recover` reports the damaged header as before.

The copy is not authenticated, and neither is the header. Of an encrypted archive it
holds what the header holds (salt, nonce id and KDF costs, none of them secret), and
the same limits on the costs apply. A forged copy gains nothing over a forged header:
blocks and reference frames do not open under the wrong key or domain, and the footer
tag is checked as always.

The globally-clustered reorder layout has no copy. It has no terminator, and
`--recover` refuses it.

## Streaming vs. seeking

The block region carries an inline `[8]` length before every payload, so a
**streaming** decoder reads row groups one after another and stops at the
zero-length terminator — it never needs to seek, so `fqxv decompress` stays
bounded-memory and pipe-friendly (`fqxv decompress x.fqxv -Z | bwa mem -p`). The
exception is a [grouped](#grouped-long-reads) archive, which streams only when
asked for its reads in stored order. A
**seeking** reader instead jumps to the EOF trailer, follows `footer_offset` back
to the footer, and reads the row-group index directly. The terminator is what
lets the same file serve both: the streaming reader knows where the blocks end,
the seeking reader skips straight past it.

Blocks carry no ordinal, so a streaming decoder then reads the rest of the input and
holds the footer's block count, reads per block and total reads (and, if encrypted,
its tag) against what it decoded. Input that ends before the terminator, or a footer
that does not match, is an error. The reads are already written by then, so the exit
status is the signal.

## Footer index, `info`, and random access

The footer records, per row group, its frame-marker byte offset, its read count
(read-start is the running sum), and an `(offset, len, crc32c)` triple for each
of the three coded streams (names, sequence, quality). It covers
the plain layout; reordered archives use a distinct self-describing layout
(below). This buys three things over a scan-everything approach:

- **`info` is O(row groups), not O(bytes).** The per-stream sizes live in the
  footer itself, so `info` reads the footer once and sums them — no per-block
  seeks at all.
- **Coarse random access.** The per-group `read_count` (read-start is the running
  sum) locates the row groups overlapping any read range, so a reader can seek to
  and decode just those. Granularity is the row group, not the read — every codec
  carries model state across the reads within a group, so a group is the smallest
  independently decodable unit.
- **Column projection.** Because the footer pins each stream's absolute
  `(offset, len)`, a reader can fetch a **single column** across some or all row
  groups — just the read names, or just the sequence — with one range request per
  group and never touch the others. Read names are typically <1% of the archive,
  so a client that only wants IDs (counting reads, building an external index)
  fetches ~100× less than the whole file; a sequence-only client (k-mer
  screening, taxonomic classification, alignment-free QC) skips the quality
  stream entirely. The per-stream `crc32c` makes the projection verifiable: the
  block's content digests cover the *decoded* streams and so cannot check a
  projected fetch of *coded* bytes, so each coded stream also carries its own
  CRC-32C in the footer.

The per-group record size is a compile-time constant recorded nowhere on disk, so
a reader checks the footer body's length **exactly** against its `n_row_groups` —
`4 + 60 × n_row_groups + 8 + 4` bytes, 20 more in a grouped archive or one with a
quality table, 8 plus 21 per frame more in a shared-reference archive — and rejects
any other size. Merely
requiring "large enough" would let a footer written at a different stride pass its
own CRC and then be walked at the wrong one, producing offsets that survive the
range checks and get reported as fact. The consequence is deliberate: **the footer
cannot grow within format major 1**, and any change to its shape must set a
`required_features` bit so an older reader refuses at the header, long before it
seeks here.

**Entries are in file order.** Row groups are listed as they lie in the file, and so are
the reference frames, and each block ends before the next one starts. A reader treats a
footer that breaks this as damaged, so no entry can have a block decoded twice.

### Encrypted archives

An archive compressed with `--encrypt` (`feature::ENCRYPTED`, header extension
tag `0x81`) keeps this same footer stride, but every group's three
`StreamLoc` triples are identical — all three point at the group's whole
sealed block, not at three real sub-block ranges, since a single stream can no
longer be fetched or authenticated without its whole block. A 16-byte
footer-authentication tag is also inserted between `whole_file_crc` and
`footer_crc`, checkable only with the passphrase (`fqxv verify` reports it as
explicitly skipped without one). `Index::read`/`from_suffix` refuse an
encrypted archive outright (`Error::EncryptedArchiveNotSupported`) rather than
expose the duplicated per-stream entries as a misleading projection — decode
the whole archive with a passphrase instead. See
[encryption.md](encryption.md) for the full nonce/AAD scheme, the footer tag's
purpose, and why per-stream projection isn't supported.

### Random-access API

This is exposed IO-free so a caller can drive fetching however it likes (a local
`File`, `object_store`, async HTTP over `Range` requests). The `fqxv` library
provides an `Index` that parses from a seekable reader (`Index::read`) or from a
fetched archive **tail** (`Index::from_suffix`, which reports the exact longer
tail to refetch when the first suffix fell short of the footer). From it,
`Index::byte_ranges(groups, stream)` yields the byte ranges to fetch,
`Index::verify_stream` checks a fetched column against its CRC, and
`decode_names` / `decode_sequence` / `decode_quality` (or `decode_block_contents`
for a whole fetched block) turn the fetched bytes back into reads. A quality stream
without [read lengths](#read-lengths) takes `decode_quality_with_lens`. Quality coded
from a [quality table](#quality-tables) (`quality_needs_table`) also needs the
table, from either of `Index::quality_table_ranges` through
`Index::decode_quality_table`, and the row group's sequence:
`decode_quality_with_table`, or `decode_block_contents_with_table` for a whole
block. One coded beside matches (`quality_needs_matches`) takes
`SequenceReader::quality`. The reordered
layout has no footer index, so `Index::read` rejects it — its streams are
mutually dependent and cannot be projected. Sequence that is coded against a [shared
reference](#shared-reference-for-short-reads) (`Index::needs_reference`) takes a
`SequenceReader`, which asks for the ranges it needs.

The Python `fqxv.remote` module surfaces this projection over HTTP `Range`
requests: `RemoteArchive` fetches the footer tail with `parse_index_suffix`, then
reads one column with `Index.stream_range` / `verify_stream` and `decode_*_bytes`
(a custom async client can drive those primitives directly for concurrent fetches).
Whole-archive **streaming** decode needs no index at all — it reads the blocks
front-to-back and checks the footer after the last one — so it works over any forward byte
stream: `fqxv decompress -` (pipe in `aws s3 cp s3://… -`, `curl`, …) on the CLI,
and `fqxv.open(file_like)` / `fqxv.remote.stream(url)` in Python.

## Blocks and parallelism

The compressor reads FASTQ into row groups and hands a batch to `rayon` to
compress concurrently, writing them back in order and recording each in the
footer index. Decompression reads length-prefixed blocks and decodes a batch in
parallel. Because each block is self-contained (its own name/sequence/quality
models), no block depends on another — so the archive, **including the footer
offsets**, is byte-identical regardless of thread count, and a block can be
decoded without touching the rest of the file.

## Row-group sizing (short and long reads)

A row group is cut at whichever comes first: `block_reads` reads (set by
`--fast-level`) or a raw-sequence **byte budget**. For fixed short reads
(Illumina) the read count binds and the byte budget never triggers. For long,
ragged reads (nanopore) the byte budget binds first — otherwise a read-count
block of, say, 1M × 10 kb reads would be a ~10 GB row group that destroys
parallelism and random-access granularity and could overflow the `u32` per-stream
compressed length. Byte cuts still land on whole-spot boundaries. Boundaries
depend only on the read lengths and the two limits, never on thread scheduling,
so determinism holds.

The byte budget resolves per platform (`Params::block_seq_bytes`, 0 = auto):
**64 MiB for Nanopore, 256 MiB otherwise**. Because the byte budget is the sole
cut for long reads, it alone sets the archive's block count — the unit of decode
parallelism — and 256 MiB left a typical single-flowcell ONT file at ~2 blocks
with a decode curve flat in the thread count (issue #273). 64 MiB is the
measured knee: +1.08% archive for 3.2× full decode at 8 threads on a 576 MB
MinION file, the cost concentrated in the overlap codec's per-block coverage.
Blocks that the k-mer graph coder codes alone (`Params::sequence_graph_alone`, which the
writer settles on the first reads of a Nanopore file) are cut at 1 GiB, and a file of up
to 1.5 GiB of bases is one block: that coder and the qualities of such a block are
parallel within the block. A reader therefore takes blocks of up to 2 GiB of bases, and
payloads of up to 2 GiB as before.
The CLI's default takes this budget too; `--fast-level 9` pins the cap back, and an explicit
`--block-reads` also pins it so the read count alone governs. The budget is a
pure function of input and parameters — platform comes from the caller or
content/name detection, never the pool — so thread-count determinism survives.

Capping a block at the byte budget also caps how much coverage a long-read block's
overlap codec sees, and each block otherwise self-assembles (and re-stores) its own
consensus reference. For long-read input the container hoists that reference out
(explicitly-declared Nanopore excepted — at ~10% error the whole-file consensus is
too noisy to pay, so it stays on the per-block layout and streams):
it assembles one consensus over the whole file and stores it **once** in a framed
region between the header and the first block (gated by the `GLOBAL_REFERENCE`
feature bit and flag bit5), then codes every block's reads against that frozen
frame (sequence method byte 2). Placement is per-read against an immutable frame,
so blocks stay byte-budgeted, parallel, and independently decodable given the
frame, while the genome is stored once rather than once per block. A whole-file
never-worse gate adopts the layout only when the frame plus the reference-coded
sequence beats the plain layout it would otherwise fall back to (which is itself
the per-block best of the other methods, not order-k alone). See
[long reads](longread.md#wiring-and-the-per-block-coverage-cap).

**By default, blocks of short reads grow with the file.** Each holds a sixth of the bases
before it, and at least 67 Mbase, until blocks are of full size. A block of quality decodes
on one thread, so the two or three blocks that a file of 4 million reads had kept only as
many threads busy. On three files of 400 to 600 Mbase, 44 threads decoded 1.7 to 3.4× as
fast and compressed 1.3 to 2.0× as fast, for 0.14% and 0.09% more size on two and 0.5% less
on the third. `--fast-level 9` keeps full-size blocks, as does `--block-reads 4194304`.

**`--renumber` cuts small files into more blocks than the level says**, up to six, of
at least 67 Mbase each. On three files of 400 to 600 Mbase this made decoding 1.2 to 3.4× as
fast on 44 threads, for 0.05 to 0.4% of size. An explicit `--block-reads` is taken as given.

## Grouped long reads

At ordinary coverage consecutive long reads almost never overlap, so a block of
them has little to share: on a full Revio WGS run, coding the file as one block
needs about a third of the sequence bytes that file-order blocks do. By default
the CLI therefore chooses which reads share a block (`GROUPED` feature bit).

**Choosing.** Every read is sketched by its canonical 25-mers, one in 64 kept by
hash. Reads sharing sampled k-mers are neighbours, weighted by how many; k-mers in
too many reads are ignored as repeats. The strongest pairs merge first, into
clusters of at most half a block. Clusters are packed into blocks next to the ones
they overlap, and a few passes then move single reads to the block holding most of
their overlaps. The sketch is thinned rather than allowed to pass 2²⁷ entries. The
result depends only on the reads and the block size.

**Order.** Reads keep their file order within a block, so the original order needs
one block number per read: read `i` is the next unread one of its block. That is the
read-order frame ahead of the first block,

```text
[4]  n_blocks (LE)   [8] n_reads (LE)
[8]  xxh3-64 of the block numbers, as LE u16
[4]  low_len (LE)    [low_len] low byte of each block number (rANS)
[ ]  high byte of each block number (rANS), only above 256 blocks
```

It costs a few bits a read. It is a requirement and not a hint, so its count is
checked against every block and its place is recorded in the footer.

**Never worse.** The encoder writes the grouped archive and the archive it would
have written without grouping, and keeps the smaller. The second is given up if it
outgrows the first, or if its sequence alone is larger than the first one's by more than
the read order and 0.1% of everything else. With more than one thread, and enough memory
for both (what the machine has available, or the library's `Params::memory`), the two are
coded at the same time on the same threads, and the second stops early only once the first
is done. PacBio reads with many distinct quality values are the exception. Otherwise it is
coded after the first and stops before it codes any quality that cannot
matter. The archive is the same either way. What each of
the two is coded with is [decided on its first block](longread.md#wiring-and-the-per-block-coverage-cap),
so this compares the two archives and not every way to code them. Above 8 GiB of FASTQ the second does not try the whole-file
reference, which would need several times the input in memory.

**Memory.** Both directions need the whole file before they can finish: the encoder
to know which reads belong together, the decoder because the first read may be
followed by one from the last block. The FASTQ is held in memory up to 2 GiB and
otherwise in an unnamed temporary file (`--temp-dir`, `$TMPDIR`), so memory is
bounded by the blocks being coded, one per thread, and the sketch. With 32 threads,
compression peaked at 18 GB on 1.35 Gbase of human HiFi (6 blocks), 41 GB on 5.4 Gbase
(21) and 61 GB on 37.7 Gbase (145), and decompression of the last at 19 GB. A decoder that does not care about
order skips all that: `fqxv decompress --stored-order` emits block by block, and
`decompress_records_par` hands out records with their original index as blocks
finish.

**When memory is short.** One long-read block a thread is the most the plain layout
keeps in memory (a quarter more when it codes blocks as it reads them). Both directions
keep fewer if that many would need more than three quarters of what is available:
`MemAvailable`, or the limit of a control group the process is in, less what it already
uses. A block is taken to need 8 bytes a base to encode, or 5 to decode, plus its
quality model of up to 500 MiB and a copy of that for each segment that can run at once.
The model size and segment count are read from the block. Limiting whole blocks limits
the copies with them and leaves nothing waiting for memory inside the thread pool. At
least one block always goes ahead, so on many threads one block of segmented quality
still takes up to about 5 GB. The limit decides when a block is coded and not how, so it
cannot change the archive. The code is in `container/memory.rs`. Not covered: short
reads, the reads held for a whole-file reference, and decoding an encrypted archive,
whose blocks do not show their size before they are opened.

**What does not combine.** Only single-end long reads are grouped. Paired and
single-cell input, short reads and `--fast` archives are laid out as before.
`GROUPED` together with a reference frame, reordering or `G > 1` is
refused. Encryption is allowed: the order frame is sealed, and so are the temporary files
([encryption.md](encryption.md#grouped-long-reads-the-read-order-sealed)). `--recover` restores the order of the surviving reads as long as the order
frame and the footer are intact, and otherwise emits them as stored and says so.
Column projection returns a row group as stored; `Index::read_order_range` and
`decode_read_order` give a client what it needs to reorder whole columns.

## Shared reference for short reads

With `Params::shared_reference`, which the CLI sets by default, short-read sequence is
coded as positions on a reference that is assembled from the reads and stored between the blocks
(`SHARED_REFERENCE` feature bit, sequence method 6). Reads keep their file order, unless
the `UNORDERED` bit is set as well: then the spots of each chunk are sorted by position
and named anew, as `--renumber` has it. With the `READ_TAILS` bit, the adapter and what else
follows the insert of a read is coded by a template from the chunk's extend frame
([how](shared-reference.md#reads-that-run-past-their-insert)).
[The design](shared-reference.md) has the algorithm and the reasons; this is the layout.

**Frames.** The writer works in chunks of several blocks. A chunk is written as an
optional rewrite frame, an extend frame, a literals frame, and then its blocks:

```text
[4]  "FQXR"
[8]  payload length (LE)
[4]  CRC-32C of the payload (LE)
[4]  parity length (LE)
[ ]  payload:
       [1] kind             (1 extend, 2 rewrite, 3 literals)
       [1] options          (bit0: standalone, applies to an empty reference)
       [4] ordinal (LE)     (counts all frames from 0)
       [8] state digest     (kinds 1 and 2 only)
       [ ] contents
[ ]  parity
```

An extend or rewrite frame changes the reference, and its digest names the resulting
state: xxh3-64 of the previous digest (0 at the start or if standalone), the kind,
options and ordinal, and the contents. A missing, repeated or exchanged frame
therefore breaks the ordinals or the chain, and is an error. An unknown kind or option
asks for an upgrade.

**Parity** rebuilds a frame with one short run of damage. The payload is cut into 64
segments, segment `i` from byte `⌊i·n/64⌋` of its `n`, and the parity is

```text
[p]      XOR of segments 0, 2, 4, …     (p = ⌈n/64⌉; a shorter segment is
[p]      XOR of segments 1, 3, 5, …      taken to end in a zero)
[64 × 4] CRC-32C of each segment (LE)
```

A damaged run of up to `⌊n/64⌋` bytes touches at most two neighbouring segments, one of
each half, wherever it is. The result is accepted only if the payload's CRC-32C then
matches. That is `2p + 256` bytes, about 3% of a frame and never less than 258. The
footer repeats a frame's length and CRC-32C, so damage to the 20 bytes before the
payload does no harm as long as the footer is intact.

Only `--recover` repairs. Everything else skips parity of any length, and fails on a
damaged payload. An archive written before there was parity has length 0. `verify`
takes any length but these two for damage.

**Blocks.** A method 6 stream is

```text
[1] 6
[8] state digest            (the reference must be in this state)
[4] literals frame ordinal
[4] index of the block's first slice in that frame
[2] slice count             (one per 131,072 spots)
per slice: [4] coded length  [4] bases
[ ] slices
```

all little-endian. A block coded so has at most 2²⁹ bases and 2²⁶ reads. Any other sequence method
may appear too, except 2.

**Literals ahead.** A literals frame depends on nothing before it. It must precede the
blocks that name it, and blocks name literals frames in order, so naming one releases
those before it. Otherwise its place is free, within two limits that bound a reader's
memory: at most 16 literals frames, holding at most 2³³ bases, may be waiting for their
blocks. A reader can so decode literals several chunks ahead, while the reference, which
is serial, catches up. This matters because literals are the slowest part of a genome
that has outgrown the reference limit. The reader looks as many blocks ahead as it has
threads.

**Quality** may be coded from a [quality table](#quality-tables), which stands before the
first frame. Such a block's quality needs its bases and so the reference. Names never do,
nor does any other quality.

**Never larger, on the first chunk.** The first chunk is also coded with order-k. If the
reference does not make it smaller, the archive is the plain one, byte for byte. Later,
only blocks that take more than 1.7 bits a base are tried both ways.

**Recovery.** `--recover` repairs what parity can, and skips the blocks whose reference
or literals are lost: after an extend or rewrite frame every later method 6 block up to a
standalone frame, after a literals frame those of its chunk. Blocks with another method
always decode. Without the footer it scans for `FQXR` as well as `FQXB`, and then needs
the head of a damaged frame to repair it.

**Random access.** Names, and quality not coded from a table, are projected as in any
archive. For sequence, and for quality coded from a table,
`SequenceReader` takes an `Index` and the header (for the reads per spot), and fetches
the frames that a row group needs: all extend and rewrite frames before it, and one
literals frame. It keeps the reference, so reading row groups in order fetches each
frame once.

**Encryption.** Each frame's whole payload is sealed as one ciphertext; length, CRC-32C
and parity are over the sealed bytes. See [encryption.md](encryption.md).

**What does not combine.** The bit is refused together with any other feature bit but
`ENCRYPTED`, `STATIC_QUALITY`, `QUALITY_MATCH`, `UNORDERED`, `READ_TAILS` and those of names, with the clustered layout, and with more than four reads per spot.
`DecodeOptions::max_reference` limits the memory a reader will spend on the reference.

## Grouping (paired-end and single-cell)

When `G > 1`, per-spot reads are interleaved (`m0₀, m1₀, …, m0₁, m1₁, …`). Blocks
always contain whole spots and start on member 0, so a block splits back into
its `G` files by local read index mod `G`. Interleaving lets the name tokenizer
collapse the near-identical mate names and keeps a spot's reads adjacent for the
sequence model.

`fqxv decompress` emits interleaved FASTQ (ideal for aligners); `--split`
restores the `G` separate files.

## Reordered archives

The deprecated `--no-rescue` with `--order any` or `--renumber` uses a distinct whole-file,
globally-clustered layout (flag bit3,
global-reorder) that is self-describing and carries no footer or terminator —
decode dispatches on the flag before reading any block, so the footer index
applies only to the plain layout. Both reorder modes share this one path: with
keep-order (flag bit2) names/quality are coded in original order and a
permutation restores it; without it they follow the clustered order and no
permutation is written. Grouped (paired / single-cell) input reorders too: the
reads are clustered ignoring mate structure, but the group size is recorded in
the header and the permutation reconstructs the original spot interleaving, so
keep-order is forced on and the archive de-interleaves cleanly on `--split`. See
[Read Reordering](reordering.md).

After the shared header, the reorder layout is a run of length-prefixed,
CRC-guarded frames (each `[4] len · [4] CRC-32C · payload`):

```text
     quality table      (two `"FQXT"` frames, only with STATIC_QUALITY; not framed
                         like the rest: see the layout at the top)
[8]  n_reads (LE)
     flip bitmap        (one bit per clustered read: stored reverse-complemented)
     permutation        (byte-plane split → rANS; empty when order is not kept)
     name template      (counter template for regenerated names; empty otherwise)
     global reference   (present only when flag bit5, global-reference, is set)
[4]  n_blocks (LE)
     per block: sequence payload
     per block: names payload, quality payload
     output digest      (xxh3-64 over the reads in emit order)
     source metadata    (only with header tag 0x02; see [Source metadata](#source-metadata))
```

**Quality blocks.** Quality block `j` holds as many reads as sequence block `j`.
Without keep-order they are that block's reads, in clustered order, and the
adaptive coder's stream stores the qualities of a reverse-complemented read
reversed, to lie along the stored bases. With keep-order they are the reads at the
same positions of the original order, the reads of a spot next to each other. A
block coded from the [quality table](#quality-tables) (first byte `0x40`) carries
no count and no lengths: a reader takes the count from sequence block `j`, finds
each read among the clustered ones (through the permutation, with keep-order),
turns a reverse-complemented read back, and decodes the qualities in the read's
own direction beside its own bases. Both kinds of block can be in one archive. The
details are in [static-table quality](static-quality.md#the-clustered-layout).

**Sequence codecs (chosen per block, smaller wins).** Each sequence block is
differential-coded against the clustered order and tagged with a leading version
byte, so blocks may mix versions and decode dispatches on the byte:

- **v2** — single-contig clustered coding (block-local).
- **v3** — adds literal-rescue (block-local): reads the single-contig codec would
  strand as literals are recovered against a block-local reference.
- **v4** — codes reads as `(contig, offset, mismatches)` positions on **one frozen
  whole-file global reference** assembled (SPRING-style) over every clustered read,
  so cross-block overlaps v3 strands as literals collapse to a cheap
  back-reference. The reference is assembled once, then **overlap-merged** (contigs
  whose suffix overlaps another's prefix are chained into fewer, longer
  super-contigs) and stored once in the `global reference` frame.

Exactly one block-local codec is coded per archive: v3 on the adaptive rescue path
(the default where the clustered layout is used) and v2 under the deprecated `--no-rescue`, since v3 generalizes
v2 and degenerates to the same coding, making it the block-local floor on its own.
v4 is a candidate only on the rescue path, coded per block alongside the
block-local one; the smaller wins, and the whole-file layout is adopted only when
`reference frame + Σ min(block-local, v4)` is strictly smaller than `Σ block-local`.
So the flag bit5 reference is written only when it nets a whole-file win — v4 can
never enlarge the archive. Ties keep the lower version, for determinism.

**Reference-frame coding.** The `global reference` frame begins with its own method
byte. Every method is clean-room and pure-Rust — there is no external compressor
here (the earlier xz/`liblzma` reference path was removed):

- `0` — the whole reference in a single order-k `fqxv-seq` pass. Decode-only: no
  current writer emits it, but archives that carry it still read.
- `1` — the reference split into a fixed 64 contig blocks, each coded with order-k
  `fqxv-seq` **in parallel**. The block count is fixed (never derived from
  `--threads`), so the coded bytes are identical regardless of thread count.
- `4` — SPRING's approach: 2-bit-pack the ACGT consensus (a hard 2 bits/base floor,
  non-ACGT bytes held in an exception list) and run the clean-room LZMA over the
  packed bytes, which reaches the long-range near-duplicate-contig repeats the
  context model cannot see. Usually the winner on a real reference.

The encoder codes `4` and `1` and keeps the smaller, so the method byte here is
also a measured outcome. Method tags `2` (LZ77) and `3` (BWT) were prototypes that
lost on the raw bases and were removed.

## Source metadata

An archive can say which files it was made from, and carry a JSON document of the
user's. None of it is needed to decode. It is one section at the end of the archive, because
the checksums are known only once all input has been read and the output may be a pipe:

```text
[4]  "FQXM"
[ ]  body, sealed if ENCRYPTED:
       [1]  coding of the records       (0 as they are, 1 LZMA)
       [4]  length of the records (LE)
       [ ]  records
[4]  CRC-32C of everything above (LE)
[4]  length of the whole section (LE)
[4]  "FQXM"
```

With a footer, the section lies between the terminator frame and the footer. Without
one, in the reorder layout, it is the last thing in the file. The marker and length at its end let a
reader find it from there in both cases. The whole-file CRC covers it.

A record is `[1] tag  [4] length (LE)  [ ] bytes`:

- **1, a source file**, one per input and in input order. Its bytes are fields of the same shape:
  1 is the name without its folder; 2 the `[8] size (LE)  [16] MD5` of the file as it was given,
  only if it was compressed; 4 whether decoding gives the FASTQ text in it back exactly
  (it does not where the source had text after the `+`, `\r`, or no newline at the end); and
  5 the `[8] size (LE)  [16] XXH3-128 (BE)` of that text. Field 3 is not used: builds between
  releases wrote an MD5 of the text there.
- **2, the user's JSON**, as it was written.

Readers skip tags they do not know, at both levels. A later release can therefore add a field to a source file
without a format change.

The records may take 16 MiB at most. **The section has no feature bit**, because a reader that predates it
still gets every read right: a streaming reader stops at the terminator frame, a seeking one goes by the
trailer's offset, and a reader of the reorder layout stops at the output digest. The header's tag `0x02` is
non-critical and has no payload. It is there so that a damaged section is told from one that
was never written. The section does make the archive depend on the names of the input files. It does not depend on the
number of threads.

## Integrity

Every archive carries CRC-32C (Castagnoli) checksums — the same checksum family
BGZF/BAM and CRAM use — layered so a single flipped bit is both *detected* and
*localized* rather than silently decoded into wrong bases or quality scores.
Four checksums sit at four levels of the layout above:

- **Per-block payload CRC.** Each block frame is `[8] length · [4] CRC-32C · [ ]
  payload`; the CRC is verified *before* the payload is handed to the codecs, so
  corruption is caught and confined to one row group. This is what makes
  [`decompress --recover`](../cli/decompress.md#recovering-a-corrupted-archive)
  possible — a bad block is identified and skipped, not decoded into garbage.
- **Per-stream CRC.** The footer's per-group `(offset, len, crc32c)` triples carry
  a CRC-32C over each coded stream's bytes, so a projected single-column fetch
  ([Column projection](#footer-index-info-and-random-access)) stays verifiable —
  the per-block payload CRC covers all three coded streams at once, and the
  content digests cover the *decoded* streams, so neither can check a projected
  fetch of one coded stream in isolation.
- **Footer CRC** (`footer_crc`) guards the row-group index. It covers the footer
  body and is checked before any byte offset in the index is trusted, so a
  damaged footer can't send a seeking reader to a bogus location.
- **Whole-file CRC** (`whole_file_crc`) is a CRC-32C over the archive from byte 0
  through the `total_reads` field — a single end-to-end digest of everything but
  the two footer CRCs and the trailer.

A fifth check is not a CRC: each block payload leads with three xxh3-64 digests
over its *decoded* content — one each for names, sequence, and post-binning
quality — verified after decode. Where the CRCs catch corruption of the *stored*
bytes, these digests catch a codec that turned CRC-valid bytes into
wrong-but-in-bounds output, and localize the failure to the offending stream.

An encrypted archive layers a sixth, genuinely different kind of check on top
of these four CRCs: ChaCha20-Poly1305 authentication. Where CRC-32C only
detects *accidental* corruption (it is trivially forgeable by anyone who can
edit the file), AEAD detects deliberate tampering too, and it supersedes the
CRCs for that purpose — but the two coexist rather than one replacing the
other, since the frame CRC is a cheap, keyless first-pass filter checked
before the costlier AEAD open. See
[encryption.md](encryption.md#nonceaad-scheme-and-what-it-does-and-does-not-defeat)
for what the position-bound AEAD construction does and does not defeat on its
own, and what the footer's added authentication tag closes.

[`fqxv verify`](../cli/verify.md) runs without any codec (unless given `--source`), so it is far cheaper
than a full `decompress`: it validates the header CRC, validates `footer_crc`
before trusting an offset, and re-hashes the archive prefix against
`whole_file_crc`. That last digest covers every block payload byte, so it subsumes
the per-block CRCs rather than repeating them; a whole-file failure then triggers a
block-by-block scan to name the damaged row groups. `--quick` inverts the trade —
it walks the footer index and checks each block's stored CRC with parallel
positioned reads, skipping the whole-file digest (and so the bytes no block
covers). The per-stream CRCs are checked on demand by the projection path rather
than by either mode. The globally-clustered
[reordered layout](#reordered-archives) carries no footer, so `verify` there
drives every frame CRC by decoding into a sink instead.

## Losslessness

Read name + description, sequence, and quality bytes are preserved exactly. The
`+` separator line is normalized to a bare `+` (its optional repeated header is
not retained), matching SPRING and fqz_comp. With `--lossy-quality`, quality is
mapped through the chosen binning table (Illumina, ONT, or PacBio HiFi) before
coding — an explicit, opt-in lossy transform.

## Versioning and evolution policy

The format version (`major.minor`, currently 1.0) is **independent of the crate
version** — the format is at 1.0 while the crates are still 0.x. The format
version changes only when the bytes on disk do.

The format has four escalating ways to add something, and the choice is decided by
one question: *what must an old reader do when it meets this?*

- **A non-critical extension record** — the old reader may ignore it and still
  decode every byte correctly. Old readers skip the record. This needs no minor
  bump: the extension region is self-describing, and the minor is informational
  (nothing branches on it).
  The per-member slot labels (tag `0x01`) are the worked example: they change only
  what `decompress_split` *names* its outputs, so an archive that carries them
  decodes to identical reads on a reader that has never heard of them. The
  [source metadata](#source-metadata) (tag `0x02`) is the second.
- **A `required_features` bit** — the old reader cannot decode the archive at all
  without a capability, and that is knowable before the blocks are written. The bit
  is refused at header-read (`UnsupportedFeature`, "upgrade fqxv"), before a single
  block is touched. This is the gate for whole-archive structural change; the
  whole-file `GLOBAL_REFERENCE` frame is the existing one, and `ENCRYPTED`
  (see [encryption.md](encryption.md)) the second — an old reader cannot
  decode even one byte of ciphertext, so it refuses at the header rather than
  attempt it. `GROUPED` is the third: an old reader would decode every block and
  return the reads in the wrong order. `QUALITY_CTXMIX` gates a
  [quality mode](#quality-mode-bytes) rather than structure, so that old releases
  ask for an upgrade instead of reporting a malformed stream. `STATIC_QUALITY` gates
  both: an old reader would take the [quality table](#quality-tables)'s frames for
  the first block. `COMPACT_NAMES` gates a [name stream version](#name-stream-versions),
  for the same reason as `QUALITY_CTXMIX`, and `NAME_UNITS` another. `UNORDERED` gates another coding of positions,
  and tells a reader that order and names are not the original ones. `QUALITY_MATCH` gates another
  way of coding quality from the table, and is refused without the two bits it builds on.
  `READ_TAILS` gates another form of the shared reference's slices, and is refused without that bit.
  `SEQUENCE_GRAPH` gates [sequence method](#sequence-method-bytes) `7`, so that a release without it
  refuses at the header and not at the first such block. (An unknown *flags* bit
  is refused the same way, as `UnsupportedFlags` — every flag changes how the
  archive is read, so a bit a reader does not act on must not be ignored — but the
  flags byte has only two free bits, so it is not an evolution mechanism. A new flag
  should normally come with a feature bit; refusing unknown bits makes forgetting
  that fail closed rather than decode under the old interpretation.)
- **A critical extension tag** (tag high bit set) — the same "refuse it" outcome
  (`UnsupportedExtension`) for a *header field* whose meaning an old reader must not
  guess. Prefer a feature bit for capabilities; reserve a critical tag for metadata
  that is genuinely header-shaped and load-bearing. Encryption's tag `0x81`
  (salt, nonce id, KDF params — [encryption.md](encryption.md)) is the second
  worked example, paired with the `ENCRYPTED` feature bit above: the bit gates
  the capability, the tag carries the metadata a reader needs to exercise it.
- **A major bump** — the change cannot be expressed by any of the above: the fixed
  header prefix, the frame/trailer framing, or the magic itself changes, so an old
  reader cannot even parse far enough to be told no.

**The gating rule.** Any change to the footer's shape — the field set or order of
the row-group index — or to the block payload's stream layout MUST be gated by a
`required_features` bit, so an old reader refuses at the header instead of parsing
a differently-shaped structure into plausible garbage. Encrypted archives are the
second worked example: the footer gains a 16-byte authentication tag
([encryption.md](encryption.md)) that an old reader has no idea to expect, so
it is gated by `ENCRYPTED` exactly like `GLOBAL_REFERENCE`'s reference frame. A *per-block codec* choice
is the exception, and only because it is already self-describing: it rides the
sequence stream's leading method byte and surfaces as `UnsupportedMethod`
mid-decode. That fails loudly, but it fails later than a header refusal — so a new
method byte is acceptable for an alternative encoding of the same streams, and is
*not* a substitute for a feature bit when the block's layout itself changes.

**The rule is enforced, not merely stated.** A structure that grew without its
feature bit would otherwise still pass every checksum, because the CRCs and content
digests only attest to what a reader chose to look at. So the reader closes both
implicit extension points itself:

- a footer body whose length is not exactly `4 + 60 × n_row_groups + 8 + 4` (plus
  20 for a grouped archive or one with a quality table, whose entry must carry its
  marker) is rejected, rather than walked at a stride it guessed;
- a block payload with bytes left over after its three streams is rejected, rather
  than decoded as three streams and silently shortened.

Together with the unknown-flag refusal above, that is three places where a
plausible-looking newer archive now stops at a clear error instead of being
mis-read as valid.

**On major bumps.** A major bump is a last resort. The extension mechanisms are
sized so it should not be needed: 52 unused `required_features` bits, a TLV
extension region that can hold up to 64 KiB of skippable or critical header
records, and 248 unused sequence method-byte values. Between them, foreseeable
evolution — new codecs, new metadata, new whole-file structures — fits inside
format 1. Today a differing major is refused unconditionally, with no legacy read
path; if a major bump ever does happen, the reader will keep a read path for
format 1 archives, so an archive written today does not become unreadable.
