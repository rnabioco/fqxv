# Shared reference for short reads

> **Status: steps 1 to 5 of the [plan](#implementation-plan) are implemented**
> (#342). Step 6 is too: the default writes this layout for short reads, and what this
> page calls the default level is now `--fast`. `--max` is the
> default's old name. The sizes and times on this page come from the prototype, unless
> they say otherwise.

## Summary

- At the default level, short-read sequence is coded without looking for overlaps
  between reads. On a 30x human genome that costs 25.4 GB. The prototype needs
  4.95 GB, keeps the reads in file order, and decodes every read exactly.
- It assembles a reference from the reads as they arrive, stores it once in
  pieces, and codes each read as a position plus differences. Blocks still code
  and decode in parallel.
- It costs about four times the CPU of today's default, and makes blocks depend on
  the reference stored before them, so damage to the reference is more serious
  than damage to a block.
- Recommendation: build it for `--max` first, where it also replaces a path that
  runs out of memory on a human genome. Decide on the default level after one
  release.

## Measured in fqxv

With all streams, the 30x human genome below compressed to 11.30 GB (sequence 4.92 GB)
in 1,931 s with a peak of 34.9 GB, and decoded in 578 s with a peak of 18.6 GB. The
decoded reads were identical to the input. This was with 32 threads and gzip input, on
cores shared with other work, so the times are upper bounds.

Parity, encryption and recovery were measured on yeast RNA-seq (SRR453566, 11.5 M
reads, 2x101) and chr21 of NA12878 (11.3 M reads, 2x150), with 32 threads:

| | yeast RNA | chr21 |
| --- | --- | --- |
| default | 501.3 MB | 418.3 MB |
| shared reference, no parity | 357.86 MB | 110.12 MB |
| **with parity** | **358.21 MB** (+0.10%) | **110.52 MB** (+0.37%) |
| encrypted | 358.21 MB (+271 B) | 110.52 MB (+269 B) |
| compress: no parity, parity, encrypted | 38.0, 38.6, 38.7 s | 34.6, 34.4, 34.9 s |
| decompress: no parity, parity, encrypted | 12.1, 12.0, 12.2 s | 12.5, 12.5, 12.7 s |
| `--recover`, nothing damaged | 15.7 s | 15.9 s |

Each is one run on a shared node.

### As `--max`

Whole archives, in MB, from `--max` before and after it used this layout, both with 32
threads. Every new archive was decoded and compared with its input. Times are single
runs on shared nodes.

| run | default | `--max` before | **`--max`** | smaller by | peak memory, before and after |
| --- | --- | --- | --- | --- | --- |
| DRR174812, human RNA-seq | 1167.7 | 496.1 | **425.5** | 14% | 28.8, 22.7 GB |
| DRR174812, read 1 alone | 561.1 | 234.5 | **211.9** | 10% | 20.3, 11.6 GB |
| SRR30869059, mouse RNA-seq | 1433.2 | 547.6 | **468.8** | 14% | 40.2, 34.4 GB |
| NA12878, chr21 slice | 418.3 | 150.8 | **110.5** | 27% | 11.7, 8.9 GB |
| SRR31911293, yeast | 973.4 | 321.0 | **260.5** | 19% | 18.0, 18.7 GB |
| ERR13510779, Arabidopsis | 1146.4 | 618.5 | **582.2** | 6% | 45.3, 30.9 GB |
| SRR14344971, Drosophila | 1341.8 | 775.0 | **693.1** | 11% | 56.0, 30.4 GB |
| SRR30835853, mouse | 676.9 | 523.7 | **496.1** | 5% | 53.8, 22.4 GB |
| SRR001665, *E. coli*, 2x36 | 367.9 | 274.7 | **240.8** | 12% | 7.2, 7.1 GB |
| SRR1042852, yeast RNA, 51 | 735.1 | 693.9 | **679.9** | 2% | 20.6, 10.2 GB |
| SRR1045806, human ChIP, 36 | 606.9 | 593.4 | **592.3** | 0.2% | 30.1, 12.3 GB |

Peak memory is as `/usr/bin/time` reports it, in millions of KiB.

The 30x human genome compressed with `--max` to 11.32 GB, against 31.81 GB at the default
level, in 1,469 s with a peak of 58.7 million KiB (60 GB), and decoded identically.

## Problem and evidence

The default codes each base from the 11 before it. That model never learns that a
read repeats one seen earlier, so 30x coverage is stored nearly 30 times.
`--max` does find overlaps, by sorting reads into clusters, but must then store a
permutation to restore paired reads to file order. On DRR174812 the permutation
is 91 of its 225 MB.

A permutation is not needed. Storing each read's position in the reference, in
file order, costs about the same as sorting by position and storing the
permutation, and it leaves blocks independent of each other. Grouping reads by
overlap, as #340 does for long reads, does not help here: naming a short read's
block costs about as much as it saves. On a chr21 slice, grouping gave 74 to 78
MB against 50 MB for a shared reference.

### 30x human genome

NA12878, PCR-free NovaSeq, 361 million pairs of 2x151 (109 Gbases). Sequence
stream only. "Whole archive" for the prototype is computed by adding `fqxv`'s
measured names (0.42 GB) and quality (5.96 GB).

| | sequence | whole archive | encode | peak memory | decode |
| --- | --- | --- | --- | --- | --- |
| `fqxv` default | 25.43 GB | 31.81 GB | 381-442 s, all streams | 36-42 GB | 543 s, 20.3 GB |
| `fqxv --max` | none | none | killed after 35 min | 778 GB | |
| **prototype, suggested settings** | **4.95 GB** | **11.3 GB (computed)** | 1,304 s | 21.8 GB | 329 s, 11.7 GB |
| SPRING, order kept | 4.15 GB | | 4,705 s | 45.4 GB | 219 s, 7.1 GB |
| PgRC, order kept | 3.57 GB | | 3,395 s | 47.4 GB | 208 s, 26.8 GB |

The prototype is still 19% larger than SPRING and 39% larger than PgRC here. Its
times exclude gzip and FASTQ parsing, and some nodes were shared, so read the
times as approximate. The suggested settings used 407 CPU-minutes for sequence;
the default uses about 100 for all three streams.

### Other datasets

An earlier prototype, which also used quality to code mismatches (worth 1.6% on
the human run, and dropped from this design). Sequence, MB:

| dataset | default | `--max` | SPRING | PgRC | prototype |
| --- | --- | --- | --- | --- | --- |
| DRR174812, human RNA-seq | 900.7 | 224.6 | 180.8 | 156.0 | 152.8 |
| SRR30869059, mouse RNA-seq | 1188.2 | 295.6 | 233.9 | 210.1 | 212.1 |
| NA12878, chr21 slice | 357.0 | 87.7 | 55.4 | 46.8 | 50.4 |
| SRR31911293, yeast, ~300x | 789.4 | 133.2 | 92.3 | 80.0 | 67.6 |
| ERR13510779, Arabidopsis | 951.3 | 418.7 | 543.8 | crashed | 379.2 |
| SRR14344971, Drosophila | 1018.3 | 446.7 | 391.8 | 359.4 | 364.2 |
| SRR30835853, mouse, ~1.2x | 566.3 | 409.5 | 347.7 | crashed | 356.4 |

### What was and was not checked

Checked: every prototype size in the two tables above comes from an archive that
was decoded and compared read by read, with no differences. Output was identical
with 9 and 40 threads on 8 million pairs.

Not checked:

- the final version on anything but the human genome, or a second human;
- peak memory with names and quality coded in the same process;
- variable read lengths, or qualities with more than four values. The prototype's
  input format allowed neither;
- a genome over 4.29 Gbases;
- damaged or hostile input, recovery, restarts, random access and encryption, none of
  which the prototype had.

## Algorithm

Written to be implemented from this page alone. A **spot** is one read or one
pair. Read counts below are part of the design: they never depend on thread count
or free memory.

**1. Chunks.** Buffer the first 24M spots, then work in chunks of 2,097,152 spots
(four default blocks of pairs), always ending on a block boundary. The large first chunk matters: small chunks assemble a
large genome into many short pieces.

**2. Map.** The index holds canonical 24-mers, keeping the 1 in 16 with the lowest
hashes: 5 bytes a slot (position, 7-bit tag, strand), load at most 0.75, at most 8
entries per tag. For each read, look up its sampled k-mers, collect candidate
diagonals, and count mismatches without gaps on the best 16. Then:

- Score 9 per mismatch, plus 31 for a free-standing position or 9 for one near its
  mate. Choose a pair's two placements together.
- If a mate has no good placement nearby, search the 1,023 bases beside the placed
  one using 12-mers.
- Let a read split once into two placements, for reads that cross from one contig
  to another.
- Over 480, store the read as a **literal**.

Reads under 100 bases on average use 1 k-mer in 4 instead of 1 in 16, both in the index
and to assemble. A 36-base read holds 13 24-mers, so at 1 in 16 most have none sampled.
See [Sampling for short reads](#sampling-for-short-reads).

<a id="tag-reads"></a>**Tag reads.** A member of the spots whose reads are under 32 bases on average in
a chunk, beside a member whose reads are not, holds tags such as the barcode and UMI
of a 10x pair. Its reads are literals: they are not mapped, paired or added to the
reference (#418). It is decided for the member, not read by read, so a mate trimmed
short is still placed. Where every member is that short, as in 2x25, none is a tag.
Single-end input that short does not take this layout at all.

**3. Extend.** A read is novel if it scores above 49 + 30% of its length and its
qualities predict fewer than 2 errors. Assemble novel reads and append contigs of
two or more reads. During the first 80M spots, then also assemble reads that still
score above 49 + 80% of their length and predict under 1 error, and append those
even if they stay single. Remap the affected reads.

**4. Assemble.** Sort sampled k-mers to find read pairs that share one, and accept
overlaps of at least 32 bases with at most 2 + length/32 mismatches. Join longest
first, one neighbour per read end, tracking strand with a weighted union-find. Take
the majority base in each column, and set aside reads that disagree and retry
them. Repeat on the contigs, then place contigs linked by mate pairs side by side.

**5. Patch.** Where at least three more reads in the chunk disagree with a
reference base than agree, change that base. Patches apply before the chunk is
coded.

**6. Rewrite.** After 48M and 112M spots, merge contigs using mate links and one
saved split read per contig junction. Code the new reference as copies of the old
one, then drop the old. On the human run this took the reference from 3.68 to 2.91
Gbases, and later from 3.54 to 3.10, for 194 MB in total.

Steps 1 to 6 describe input coded as it arrives. Input of more than one chunk is now
[held back until the reference is built](#building-the-reference-first), and rewrites
within that part are not stored.

**7. Code the reference.** Find copies of at least 28 bases in the existing
reference on either strand, continuing over single substitutions. Code what is
left with `fqxv-seq` (order 6 plus a hashed order 14, or 11 and 16 if a small part comes out
smaller), in up to 16 parts of at least 2^24 bases, which decode side by side.

**8. Code the reads.** Each block is cut into slices of 131,072 spots. A slice is
range coded with its own models, so slices run in parallel. Per spot:

| field | coding |
| --- | --- |
| repeat of one of the last 512 spots | flag and distance |
| read length | flag for "same as last", else a number |
| placements | one, two or literal |
| position | by the chunk's coverage histogram, then uniform in the bin; strand bit |
| mate | template length 0-1,023, or a signed distance, or a position |
| perfect match | flag, given whether the mate was perfect |
| mismatches | flag per base, given mismatches so far, in the last 20 bases and at the last base, position in the read, and mate |
| substituted base | given the reference base and the one before it |
| N, lowercase, IUPAC | N as flags; the rest as an exception list, as in `fqxv-seq` |

Literal bases go in one stream per chunk, because fresh models per slice would
code them poorly.

Three rules for the implementation:

- **No floating point in the decoder.** The prototype builds its position table with
  `powf`, whose result may differ between platforms. Use an integer table.
- **Sequence must not depend on quality.** Quality only decides, in the encoder,
  which reads may enter the reference. That leaves quality free to be coded from
  sequence, as it is where the archive has a quality table.
- **Clean room.** The ideas of assembling a reference and coding against it are
  from the SPRING and PgRC papers. Implement from this page and the papers, never
  from their source, and update `THIRD-PARTY-NOTICES.md`.

### Building the reference first

Coding each chunk as it arrives stores reference that a rewrite then replaces, and codes
the early chunks against a poor one. On the human run 4.71 Gbases were stored as new
sequence and 185 MB as rewrites, for a reference of 3.52 Gbases, and spots took 10 to 12
bytes until the rewrite at 112M against 9 after it.

So if a second chunk follows the first, the encoder holds reads back:

1. Encode the first chunk and decide whether the reference pays, as before. If there is
   no second chunk, that is the archive.
2. Otherwise discard what was coded and keep the reference. Extend it from later chunks,
   with the usual rewrites but coding nothing, until 112M spots are held or they take
   16 GiB.
3. Merge once more. Encode the held spots, in chunks of the usual later size, against the
   result. The first extend frame stores all of it. Held reads add nothing further; they
   have had their chance.
4. Go on with the rest of the input as it arrives.

The format does not change: these are the frames any writer could have written. Limits
count spots and coded bytes, so the output does not depend on threads or free memory.

**Why hold part of the input in memory.** A second pass over the input cannot serve
pipes, and inflates and parses everything twice. A temporary file for a human genome
would need about 34 GB (computed). Neither buys much: on a 1/64-scale model of the human run
(chr21, every size divided by 64), a prototype's sequence went from 57.79 MB to 51.63 MB with
the equivalent of 112M spots held and to 51.23 MB with all of them. 48M spots gave
54.53 MB. Held spots take about 12.9 GB for human: bases at two bits, names and quality as they
will be stored. That is less than assembling the first chunk needed, so the peak stays
there or at the last merge.

**Measured**, whole human genome with a quality table, 32 threads, one run each on the
same node. The new archive was decoded by the code from before this change, and matched
the input.

| | as it arrives | **reference first** |
| --- | --- | --- |
| archive | 10.983 GB | **10.363 GB** (-5.6%) |
| sequence | 4.894 GB | **4.286 GB** (-12.4%) |
| compress, wall and CPU | 874 s, 19,776 s | 939 s, 21,948 s |
| compress, peak memory | 42.0 million KiB | 39.9 million KiB |
| decompress to a pipe, wall and CPU | 255 s, 3,483 s | 205 s, 3,418 s |
| decompress, peak memory | 26.2 million KiB | 20.8 million KiB |

Peak memory fell because blocks waiting for the encoder are now held at two bits a base,
which both layouts would gain from. Without that, holding the spots took 49 million KiB.

An input just over one chunk pays the most time, as its first chunk is coded twice. The
first 40M spots of the same set, read from pipes, took 404 s for 283 s, and 5,993 CPU
seconds for 3,780. The archive went from 1.846 GB to 1.734 GB (-6.1%).

One cost is latency: nothing is written until the held part is in, instead of the first
chunk. Another is access: a reader that wants a block near the start now decodes the
whole reference first, though one that wants the last block decodes less than before.

### Reads that run past their insert

A read longer than its insert runs into the adapter, then the index, the flowcell primer,
and dark cycles, which are called G. Taken as it is, such a read is a poor match to the
reference and often enters it, adapter and all. So the **insert** is coded apart from its
**tail**. Only the insert is assembled, mapped and patched with, and the tail is coded
against a **template**, which is stored in the archive. Nothing is trimmed: a tail is
stored with all its differences. No option or hint is needed, and the reader needs no list
of adapters.

**Finding the templates.** From up to 524,288 spots of the first chunk:

- *Pairs* need no known adapter. Both mates of a short insert are each other's reverse
  complement up to its end, and what follows is the tail. An insert of at least 25 bases
  with at most 10% mismatches counts. The most common base in each column after it makes
  the template of that mate. This is done again with the inserts that these templates find, which
  adds the shortest and so the far end of the template.
- *Reads without a mate* are searched for the start of a known adapter, and the template is what
  follows it. The list has TruSeq, Nextera and TruSeq Small RNA ([Illumina Knowledge article
  1314](https://knowledge.illumina.com/library-preparation/general/library-preparation-general-reference_material-list/000001314)),
  and Element (Library Sequences Technical Note, LT-00014 rev. C). MGI adapters are not in
  it, as no vendor document with their sequences could be read. Pairs from MGI do not need it.

There are no templates, and the archive is as before, unless at least 0.1% of the
sampled reads and 200 of them have a tail, and at least 60% of these agree on each of
its first 12 bases. A template is at most 255 bases and ends where fewer than 50 reads reach.

**Finding the insert.** For pairs, the place is chosen where the mates' inserts mirror each
other and what follows fits the templates, with the fewest mismatches. That can be the
very first base (an adapter dimer), or within 12 bases of the end, where the tail alone
would show nothing. Otherwise a read must have 12 bases of tail that fit. A
read over 1,023 bases is taken whole.

**The reference.** Two mates of one short insert hold the same bases, so only the better one can
enter the reference. They have one placement: the second is mapped where the first is.

**Coding.** In a chunk with templates, each read codes:

| field | coding |
| --- | --- |
| where the insert ends | for a second mate, whether it ends where the first one's does; else whether there is a tail, and a number |
| the insert | as in step 8, or nothing if it is empty |
| same insert as the mate | flag; then the insert has the mate's placement, or, if that is a literal, is coded as its reverse complement with mismatches |
| tail | whether it is all as expected, else a flag per base, given the place, recent mismatches and whether cycles are dark; and the substituted base |

After four G in a row where the template has something else, the rest is expected to be
G. That is also what follows a template's end.

**Mates that overlap** share sequence even where neither has a tail. The mismatch flags of a second
mate go by what the first one has at the same place of the reference. Where the first one
differs from the reference, a flag says whether the second one has the same base.
This too is only in chunks with templates, so that an archive without them is
the same as before.

**Room for tags.** The format can set aside up to 64 bases at the start of each read, such as a UMI, as a
**head**: the stored templates have a length for each member, and the bases are coded with
a model of their own, or against the end of the mate's tail, which has them reversed.
Decoders read this now. The encoder does not look for any yet, so when it does, no other
feature bit is needed.

Default archives of pairs on 32 threads. Each run fits in one first chunk, so all of it was coded
both ways, which is where the added time goes. All archives were decoded and compared with the input.

| run | before | **with templates** | compress | peak memory |
| --- | --- | --- | --- | --- |
| NovaSeq X RNA-seq, short inserts | 806.5 MB | **661.6 MB** (-18.0%) | 201 to 263 s | 22.8 to 25.7 GB |
| DRR174812, NovaSeq 6000 RNA-seq | 402.1 MB | **390.4 MB** (-2.9%) | 74 to 120 s | 13.7 to 13.6 GB |
| ERR13510779, NovaSeq X *Arabidopsis* DNA | 550.5 MB | **519.5 MB** (-5.6%) | 116 to 178 s | 28.0 to 28.4 GB |
| SRR453566, GAIIx yeast RNA-seq | 357.9 MB | **346.4 MB** (-3.2%) | 18 to 31 s | 7.3 to 6.6 GB |

### Sampling for short reads

Sequence stream of public runs at different sampling rates, and today's `fqxv` on the
same files, in MB. Denser sampling helps the index as much as the assembly: 1 in 4 for
assembly alone gives only part of the gain.

| run | reads | 1 in 16 | 1 in 4 for assembly only | **1 in 4** | 1 in 2 | default | `--max` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SRR001665, *E. coli* | 2x36 | 143.5 | 91.1 | **60.1** | 48.8 | 186.6 | 87.6 |
| SRR1045806, human ChIP | 36 | 409.2 | 384.2 | **292.0** | 280.8 | 287.6 | over 70 GB of memory |
| SRR1042852, yeast RNA | 51 | 256.3 | 221.1 | **179.1** | 172.7 | 234.4 | 186.1 |
| SRR13872969, human RNA | 2x51 | 452.3 | 388.0 | **328.9** | 320.4 | 596.3 | over 70 GB |
| SRR1039508, human RNA | 2x63 | 211.2 | 168.3 | **156.9** | 155.3 | 645.4 | 246.4 |
| SRR11361902, human ATAC | 2x75 | 494.9 | 466.1 | **429.2** | 418.0 | 613.9 | over 70 GB |

1 in 2 saves another 1 to 4%, and 19% on *E. coli*, for up to 60% more CPU. The
ChIP run covers little of the genome more than once, so the reference does not pay
there. Such files are what the never-larger check is for.

## Format

| item | value | already taken |
| --- | --- | --- |
| sequence method byte | **6** | 0-5 (5 is the match model, #339); #340 adds none |
| required feature | **bit 3, `0x8`, `SHARED_REFERENCE`** | `0x1` global reference, `0x2` encrypted, `0x4` grouped (#340) |
| frame marker | **`FQXR`** | `FQXB`, `FQXF`, `FQXO` (#340) |
| footer marker | **`FQXS`** | |
| header flags, major, minor | unchanged | |

The feature bit is needed as well as the method byte, because the stream gains
frames that old readers do not know. `0x8` cannot be combined with `0x1` or `0x4`,
nor with the clustered layout. It can be with `0x20` and `0x80` ([without the
order](#effects-on-the-rest-of-fqxv)), and with `0x2`, which readers from before step 4
refuse as an unknown combination, asking for an upgrade.

**Frames.** Each chunk is written as its frames, then its blocks:

```text
[4] "FQXR"  [8] payload length  [4] CRC-32C  [4] parity length  payload  parity
payload:
  [1] kind       1 extend, 2 rewrite, 3 literals
  [1] options    bit0: standalone, needs no earlier frame
  [4] frame ordinal
  [8] state digest after this frame (kinds 1, 2)
  [ ] kind 1: patches, new reference bases, coverage histogram (with templates)
      kind 2: the new reference, as copies of the old one
      kind 3: literal bases, and where each slice's begin
```

Archives written before step 4 have parity length 0. Readers from before it skip the
parity, so adding it took no other feature bit.

The state digest is a hash of the previous digest and this frame's payload, so it
identifies the whole chain. The histogram describes one chunk but sits in the
extend frame because every block in the chunk needs it.

**Templates.** The first byte of the histogram is its bin width as a power of two, 9 to
24. Bit `0x80` marks a [sorted chunk](#effects-on-the-rest-of-fqxv), and bit `0x40` a chunk
whose reads are coded [in parts](#reads-that-run-past-their-insert). In that case the
templates come next, in the same range coder at fixed probabilities, for each of four
members: a head's length in 8 bits (at most 64), the template's length in 8 bits, and its bases in 2 bits
each. An archive with such a chunk has feature bit 11 (`0x800`, `READ_TAILS`), which is only valid
with bit 3. Releases without it ask for an upgrade.

**Blocks** keep their layout. A method 6 sequence stream starts:

```text
[1] 6   [8] state digest   [4] literal frame ordinal
[4] index of the block's first slice in that frame   [2] slice count
[4 coded length, 4 bases] x count   slices
```

The first-slice index makes a block readable without the ones before it in its chunk.
Stating the bases of each slice bounds what a reader allocates.

A block whose digest does not match the reader's state is refused. It is never
decoded against the wrong reference. The existing digest of decoded sequence still
applies.

**Literals ahead.** On human with a full reference, decoding took three times as long
because only one chunk's literals were known at a time. So a literals frame may stand
any distance ahead of its blocks, up to 16 frames and 2^33 bases, and a reader decodes
literals as soon as it reads them, chunks before the reference gets there.

**Quality** that takes at most four values is by default coded from a table fitted to
the file ([static-table quality](static-quality.md#with-the-shared-reference)), which
needs the block's bases. Reading that quality then needs the reference; reading names
never does. Any other quality is coded without sequence.

**Footer.** Between the row groups and `total_reads`: `"FQXS"`, a frame count, and
for each frame its offset, length, CRC and kind. As in #340, the changed size also
stops an old reader that sees only the footer.

**Compatibility.** Old readers stop at the header with `UnsupportedFeature` and
"upgrade fqxv". New readers read every existing archive as before. The bit is
written only when the new method is used, so other archives do not change.

**Never larger.** After the first chunk, the encoder also codes it with the order-k
model. If the shared reference is not smaller, it writes a plain archive without
the bit. After that, a block that codes above 1.7 bits a base is also tried with
order-k, and the smaller is kept. This bounds the loss but, unlike today's gates,
does not strictly rule it out: later reference frames may not pay for themselves.

Templates are checked the same way. If the first chunk's reads have tails, the chunk is coded
with and without them, each with a reference of its own, and the rest of the file goes
the smaller way. The sizes compared are those of all sequence frames and slices.

## Damage and recovery

Today a damaged block costs that block. Here, a damaged block or literal frame
costs at most one chunk's sequence, but a damaged extend or rewrite frame costs the
**sequence of every later block** until a standalone frame. Names survive, and quality
that is not coded from a table. Truncation costs nothing extra, because a block needs only what comes
before it.

Extend and rewrite frames total about 1.11 GB of the 4.95 GB on the human run.
Parity is built; the other options are not. The costs are arithmetic from that run:

| option | adds to sequence | to archive | protects against |
| --- | --- | --- | --- |
| nothing | 0 | 0 | |
| **parity in each frame** | ~0.7% | ~0.3% | one damaged run of up to 1/64 of a frame |
| standalone reference, each time | ~13-18% | ~6-8% | everything before it |
| second copy of the frames | ~22% | ~10% | loss of any whole frame |

**Parity** was chosen. Each payload is split into 64 segments with a CRC each, and
there are two parity segments, one over the even segments and one over the odd. A run no
longer than a segment touches at most two neighbours, so it can be rebuilt. For a 2
MB frame that is 32 KB, which covers a bad disk sector. [The
layout](container.md#shared-reference-for-short-reads) has the details. The standalone
option is reserved: readers support it, and nothing writes it.

`decompress --recover` works as follows:

- Repair frames from parity where possible, and say so.
- If a reference frame is lost, skip the blocks that need it and report the reads
  lost, as for damaged blocks now. Blocks coded with order-k still decode.
- With no footer, scan for `FQXR` as well as `FQXB`.
- `verify` checks and names damaged frames.

Measured on 72.2 M reads (the two sets above, repeated, and DRR174812) in 69 blocks and
seven chunks:

| damage | reads lost |
| --- | --- |
| a run of 1/64 of any of the four frames tried | none; output identical |
| first extend frame destroyed | all |
| last extend frame destroyed | 863,978: the one block after it |
| literals of the first chunk destroyed | 50,331,648: that chunk |
| literals of the last chunk destroyed | 863,978: that chunk |
| last 1,000 bytes before the footer, and the footer, cut off | 863,978: the last block |

Without a footer, a block that is itself damaged is not counted in the reads lost, as in
any archive.

One thing to avoid copying: `decompress_recover` today returns an error if the
long-read reference frame is damaged, although its comment says the affected blocks
are skipped.

## Memory

| encoder setting (human) | sequence | encode peak | decode peak |
| --- | --- | --- | --- |
| first 48M spots, 1 in 8 k-mers | 4.41 GB | 36.5 GB | 12.6 GB |
| first 24M, 1 in 8 | 4.77 GB | 23.5 GB | 11.1 GB |
| **first 24M, 1 in 16** | **4.95 GB** | **21.8 GB** | **11.7 GB** |
| first 8M, 1 in 16, chunks of 1M | 5.30 GB | 17.8 GB | 6.5 GB |

The first and last rows rewrote the reference at other points (64M and 112M; 16M,
40M and 104M).

The peak comes from assembling the first chunk. Between peaks the suggested
setting holds about 2.4-3.5 GB. Names and quality of buffered reads can be coded at
once and held compressed, but their effect on the peak is not measured.

That was the prototype. In `fqxv` blocks waiting for the encoder hold their bases at two
bits each, which made room for the spots
[held while the reference is built](#building-the-reference-first).

**Encoder limits.**

- *Reference length.* At most 2^32 bases, or a lower number the user sets. At the
  limit the reference stops growing, reads that do not map become literals, and the
  archive stays valid. A limit costs a lot of size: 2 Gbases gave 9.8 GB and 1 Gbase
  16.3 GB on human (these two were not decoded). It does not lower the peak.
- *Working memory.* The first-chunk size is the real control. Before assembling, the
  encoder estimates the need from the number of novel bases; if it is over budget,
  it assembles them in fixed-size parts. The budget is a parameter, never the
  machine's free memory, so the same command gives the same bytes anywhere.

Human reached 3.7 of the 4.29 Gbases before a rewrite. Larger genomes will hit the
limit, so a rewrite should also run at 90% full. That is untested.

**Decoder limits.** The packed reference takes at most 1.07 GB, and up to twice that
during a rewrite. The rest of the prototype's peak is mostly literals expanded to
one byte a base, which can be streamed instead. The decoder checks a frame's stated
length against the limit before allocating, and refuses with the memory needed if
the user set a lower one.

## Effects on the rest of fqxv

| area | effect |
| --- | --- |
| Random access | Names, and quality not coded from a table: unchanged. Sequence, and quality coded from one, through `SequenceReader`: needs every extend and rewrite frame before the block, and its chunk's literals. For the last block of the human run that is 1.1 GB and about 3 minutes, mostly serial. A reader going through blocks in order pays once. Python's `read_sequences`, `read_block` and `fqxv.remote` use it. |
| Streaming decode | Works from a pipe. Memory rises from a few blocks to the figures above. |
| Streaming encode | Works from a pipe, but writes nothing until the first chunk is in, or the first 112M spots if there are more chunks. |
| Encryption | Each frame is sealed on its own, with a new domain tag. **All domains share one key and build the nonce from the index alone, so frames need indexes that blocks can never use**: 2^63 + ordinal. Parity covers the sealed bytes. With step 5 this would also allow `--max --encrypt` for short reads, which is refused today. |
| Paired reads | Mates are coded together, as measured. |
| Single-end | Measured with the earlier prototype only: 99.3 MB against 118.9 for `--max` on DRR174812 read 1. |
| Groups of 3 or 4 (10x) | Untested. Map each member alone, and pair only members of similar length. Barcode reads are [tags](#tag-reads). |
| Variable lengths | Supported by the design, untested. Reads over 1,023 bases are literals. |
| Full-range quality | Not used by the decoder. The error limits in step 3 were tuned on four-value NovaSeq quality and need checking on older data. |
| Threads | Assembly sorts by content, never by arrival, and slices are independent, so output does not depend on thread count. Hash maps must not be iterated in the encoder. |
| Long reads, #340 | Unaffected. Short reads only. |

**`--max` and `--order`.** For short reads, `--max` uses the shared reference and
always keeps file order, except for spots of more than four reads, which it still reorders. It was smaller than today's `--max` on all seven datasets.
The deprecated `--order any` gives the same archive, and `--renumber` the one described next.

**Without the order** (#384). `--renumber` sorts the spots of each chunk by the
position of their first placed read. That position is then coded as its distance from the
one before, under a context of how large recent distances were; all else is coded as
usual. The spots are numbered anew. Feature bit 7 (`0x80`, `UNORDERED`) marks such an
archive, and the top bit of the histogram's first byte marks a chunk that is sorted. So a
reader needs nothing else, and tables, parity, recovery and random access work as they
do otherwise. Archive sizes in MB, on 16 threads:

| set | default | clustered `--renumber -l 9`, before | sorted |
| --- | --- | --- | --- |
| NovaSeq RNA-seq, DRR174812 read 1 | 206.3 | 191.3 | **165.1** |
| NovaSeq human, NA12878 chr21 read 1 | 64.5 | 54.0 | **38.6** |
| *E. coli*, SRR001665 read 1, 36 bases | 131.2 | 84.8 | **78.6** |
| DRR174812, pairs | 412.3 | 496.1 (order kept) | **368.8** |
| NA12878 chr21, pairs | 106.9 | 150.8 (order kept) | **80.4** |
| SRR001665, pairs | 238.9 | 274.8 (order kept) | **183.6** |

Three choices follow from the measurements:

- *Order goes only where names go.* Sorted, the names of DRR174812 take 88 MB instead of
  0.1, more than the 43 MB that sorting saves in sequence. So `--order any`, which keeps
  names, keeps the order too.
- *Whole spots are sorted*, so mates stay together and in order. Up to release 0.8
  `--renumber` (then `--order shuffle`) kept the order and names of pairs, which cost more than it saved.
- *Each chunk is sorted alone*, so memory does not grow with the file. A chunk's
  qualities and bases are held, packed, until it has been placed.

The reference is [built first](#building-the-reference-first) here too, with three
differences:

- *Qualities wait uncoded*, because they are coded in the new order. They are packed (four
  to a byte if they take at most four values, two if at most 16, else one) and then rANS
  coded, which on the human genome brings a spot to about 101 bytes with its bases. So
  112M spots take 12.0 GB. The limit of 16 GiB holds fewer spots of data with more
  quality values.
- *Held spots are coded in chunks as large as the first*, 24M spots, since small chunks save
  less from sorting: on 40 million human pairs, chunks of 2M gave 969 MB of sequence and
  large ones 960 (the encoder alone). If more than half the memory limit is held, chunks have
  6M spots, because each is unpacked to be coded.
- *Later chunks have 6M spots too*. One of 2M is only two or three blocks of pairs, too few
  to keep the threads busy with quality.

*Few blocks are cut into more.* Quality decodes on one thread per block, and at `-l 9` a
block takes up to 4M reads or 256 MiB of bases. So 4M reads made two or three blocks, and decoded no
faster than one thread gets through the largest; the clustered layout had 262,144 reads to
a block. The sorted spots need not keep the input's blocks, so an input of one chunk is cut
into six (`SharedReference::min_blocks`) if each then has 2^26 bases or more. Larger inputs
have enough blocks. At `-l 9` with 44 threads, seconds to decode and archive size:

| | input's blocks | **six blocks** |
| --- | --- | --- |
| GAIIx, SRR453566 read 1, 4M reads | 11.5 s, 98.30 MB | **3.4 s**, 98.43 MB (+0.14%) |
| NovaSeq, DRR174812 read 1, 4M reads | 7.2 s, 53.86 MB | **5.8 s**, 53.88 MB (+0.05%) |
| MiSeq, SRR2627175 read 1, 2.2M reads | 11.8 s, 158.23 MB | **4.5 s**, 158.86 MB (+0.40%) |

Eight blocks on the first took 2.9 s and 0.19%, sixteen 2.3 s and 0.37%.

The default layout streams, so how many blocks there will be is not known when the first is cut.
There a block is closed at a sixth of the bases before it, or 2^26 if that is more (and at the
usual limits). So 4M reads make seven to nine blocks, and the size reaches 256 MiB after 1.6
Gbases. With 44 threads, before and after:

| | compress | decode | archive |
| --- | --- | --- | --- |
| GAIIx | 15.2 s, **7.7 s** | 11.9 s, **3.5 s** | 118.32 MB, 118.49 MB (+0.14%) |
| NovaSeq | 15.6 s, **12.3 s** | 4.4 s, **2.6 s** | 62.39 MB, 62.45 MB (+0.09%) |
| MiSeq | 13.2 s, **6.9 s** | 11.7 s, **3.5 s** | 165.79 MB, 164.94 MB (−0.51%) |

Measured with 32 threads, one run each, sizes in MB and memory in million KiB. The new
archives were decoded by the code from before this change, and every spot matched the
input. The genome's new archive was made on another node, of the same kind.

| NA12878 | default | sorted, as it comes | **sorted, reference first** |
| --- | --- | --- | --- |
| 361M pairs, archive | 10,200 | 9,585 | **8,895** |
| sequence | 4,286 | 3,903 | **3,233** |
| compress | 1,016 s | 1,820 s | 1,278 s |
| peak memory | 39.4 | 69.0 | 40.7 |

It does not always pay. Two inputs only a little over one chunk came out slightly larger
than as it comes, and took longer. Nothing checks for this yet:

| | default | sorted, as it comes | sorted, reference first |
| --- | --- | --- | --- |
| SRR11361902, human ATAC, 27.6M pairs of 75 | 804.9 | **702.0**, 173 s | 704.6, 220 s |
| SRR1045806, human ChIP, 30.6M reads of 36 | 592.3 | **462.2**, 70 s | 462.6, 95 s |

If the first chunk is not smaller this way than without a reference, single reads are
clustered as before and pairs get the plain layout, with their order and names.

**An existing bug.** Before this, `--max` was killed at 778 GB on this human genome, in a
job with a 745 GiB limit. The clustered layout holds the whole file and its indexes in memory. This
design avoids that for `--max`, and since #384 for `--order any` and `--renumber`. With
`--no-rescue` they use the same path and would still fail. No issue has been filed.

## Implementation plan

Each step is a pull request that can be reviewed alone. No user-visible change
until step 5.

1. **Codec crate** (`crates/fqxv-shortref`, using `fqxv-bytes`, `-dna`, `-range`,
   `-seq`): packed reference, index, mapping, slice coder.
   *Accept:* round trips under proptest for variable lengths, N, lowercase, one to
   four reads per spot and empty input; a fuzz target finds no panic or
   oversized allocation; no floating point in decode.
2. **Building the reference:** assembly, patches, rewrites, reference coding, limits.
   *Accept:* identical output at 1, 8 and 32 threads; human sequence within 2% of
   4.95 GB; a run that hits the reference limit decodes correctly.
3. **Container:** feature bit, frames, footer, method 6, behind a hidden flag.
   *Accept:* the previous release refuses the archive at the header; all archives
   in the compatibility tests still decode; existing modes give the same bytes.
4. **Robustness:** parity, `--recover`, `verify`, encryption, random access, Python.
   *Accept:* tests that damage each frame kind recover exactly the reads this page
   says; a missing or swapped frame is an error, never wrong bases; no nonce is
   used twice.
5. **`--max` for short reads**, with the size check, documentation and benchmarks.
   *Accept:* smaller than today's `--max` on the seven datasets; the 30x human
   genome completes under 64 GB with all streams and round-trips.
6. **Default level**, if chosen, after a release with step 5.
   *Accept:* never larger than today's default on the 48-run test corpus; peak
   memory no higher than today's default on human; CPU cost published.

Not in scope: supplying an external genome, matching SPRING or PgRC on size, and
changes to quality or names. A supplied GRCh38 would cut human sequence to about
3.2 GB (extrapolated from 2M pairs), but the archive would then need that file to
decode.

## Decisions needed

1. **Is it worth building, given that blocks come to depend on earlier frames?**
   Recommend yes. The human archive would drop from 31.8 to about 11.3 GB.
2. **Opt-in or default?** Recommend `--max` first, and the default level after one
   release. It saves more than any other known change, but it costs four times the
   CPU, and default archives would lose cheap random access to sequence.
3. **How much protection against damage?** Recommend parity at about 0.3% of the
   archive, with standalone references reserved but not written. If archives must
   survive losing a whole frame, a second copy costs about 10%.
4. **Which memory setting?** Recommend 24M spots and 1 in 16, about 22 GB on human.
   The 48M setting makes sequence 11% smaller for 37 GB, and could be an option for `--max`.
5. **Should `--max` stop reordering single-end short reads?** Recommend yes. `--max`
   then always keeps order, and `--order any` remains for those who do not need it.
6. **What should happen to the `--max` memory bug in the meantime?** Recommend
   filing an issue, and making the clustered path refuse early with an estimate
   of the memory it needs.
