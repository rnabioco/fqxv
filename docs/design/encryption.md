# Native Archive Encryption

> **Status: shipped.** The container format, `fqxv-crypt`, and the `fqxv`
> library's compress/decompress/inspect/verify/random-access paths implement
> the design below. This document is the design record: read it before
> touching the `0x81` header extension, the footer's encrypted shape, or the
> nonce/AAD scheme in `fqxv-crypt`.

## Problem

`.fqxv` archives can carry sensitive genomic data — unpublished results,
patient or participant samples, anything under an embargo — and until now the
format had no confidentiality mechanism. The workaround (pipe the archive
through `age`/`gpg`) works, but it throws away everything the container format
gives you: `fqxv info`/`inspect` can no longer read the header without first
decrypting the whole file, `decompress --recover` has no block structure to
recover into, and the archive stops being a self-identifying `.fqxv` file at
all. This adds a real, native `--encrypt` capability instead: the ciphertext
lives inside the container's own framing, gated so an old reader refuses
cleanly rather than misdecoding it.

## Scope decisions

1. **Native format support**, not an external-tool wrapper. Encryption is a
   real feature of the container — a header feature bit, a critical extension
   record, per-block ciphertext — not something layered on top of the file.
2. **Passphrase-based** key derivation via Argon2id. No recipient/public-key
   mode, no raw keyfile mode, in this release (see [Out of
   scope](#out-of-scope-for-this-release)).
3. **Whole-block encryption, not per-stream.** `fqxv-python`'s `fqxv.remote`
   per-stream column-projection random access is explicitly *not* preserved on
   encrypted archives — a single stream (names, sequence, or quality) cannot
   be fetched or authenticated independently of the block that contains it
   once that block is sealed as one ciphertext. `random_access::Index::read`
   refuses an encrypted archive outright (`Error::EncryptedArchiveNotSupported`)
   rather than exposing a misleading partial projection.
4. **Real Cargo dependencies for the cryptography** — RustCrypto's
   `chacha20poly1305` and `argon2` — rather than a clean-room reimplementation.
   This is a deliberate, explicit exception to the rest of the workspace's
   clean-room codec policy (CLAUDE.md, `THIRD-PARTY-NOTICES.md`): hand-rolling
   AEAD/KDF primitives carries constant-time, nonce-misuse, and side-channel
   risks that the "reimplement from a published spec" methodology used
   everywhere else in this codebase was never built to guarantee. `fqxv-crypt`
   is the one crate in the DAG that takes on this dependency, quarantined so
   no codec crate is aware encryption exists or gains a transitive crypto
   dependency (CLAUDE.md's Architecture section).

## The `fqxv-crypt` crate

A leaf crate wrapping RustCrypto directly: `chacha20poly1305` (AEAD),
`argon2` (KDF, `default-features = false` — the low-level
`Argon2::hash_password_into` API needs only the `alloc` feature, not the
`password-hash` PHC-string machinery, since `fqxv` owns on-disk salt storage
itself), `getrandom` (CSPRNG for the salt/nonce material), and `zeroize`
(wipe key material on drop). See its module doc comment
(`crates/fqxv-crypt/src/lib.rs`) for the full public API
(`KdfParams`, `Passphrase`, `ArchiveKey`, `derive_key`, `random_bytes32`,
`ArchiveCipher`).

`KdfParams::DEFAULT` is RFC 9106 §4's "less memory available" profile — 64
MiB, 3 iterations, 4 lanes — deliberately not the stronger 2 GiB profile: KDF
cost is paid once per archive *open* (not per block, so it never sits in the
per-block `rayon` hot path), but `fqxv` runs everywhere from a laptop to a
memory-constrained CI runner, and 2 GiB just to open one archive is a real
availability cost for marginal extra resistance over a threshold that is
already far beyond a realistic cracking budget here. The chosen params are
recorded per archive (not baked into a build), so a later release can raise
the default without breaking any archive already written.

**A reader limits what they may cost.** The parameters come from the archive and are used
before anything in it is authenticated, so a crafted header could otherwise ask for up to
4 TiB. `derive_key` refuses more than 4 GiB of memory (`KdfParams::MAX_M_COST_KIB`, twice
the largest set RFC 9106 recommends) or 64 GiB filled over all iterations
(`KdfParams::MAX_WORK_KIB`). Writing goes through the same check, so no archive can be made
that would then be refused.

## On-disk layout

### Header: feature bit + critical extension

`crates/fqxv/src/lib.rs` defines:

```rust
pub const ENCRYPTED: u64 = 1 << 1;
```

in `feature`, folded into `KNOWN_FEATURES`. An archive with this bit set
cannot be decoded at all without a passphrase, so — exactly like
`GLOBAL_REFERENCE` before it — it is a `required_features` bit: an old reader
refuses at `read_header`, before a single block is touched, rather than
attempting to entropy-decode ciphertext as if it were a coded stream. This is
the format's second worked example of [`container.md`'s evolution
policy](container.md#versioning-and-evolution-policy): "capability → feature
bit."

The accompanying metadata rides a new **critical** header extension tag,
`0x81` (`EXT_CRITICAL_BIT | 0x01`, `format.rs::EXT_TAG_ENCRYPTION`) — critical,
unlike the non-critical member-label tag, because there is no safe way to
"decode without it": without the salt/nonce/KDF params, no block in the
archive can be opened. Its 42-byte payload:

```text
[1]  crypt_version        -- 1 = ChaCha20-Poly1305 + Argon2id (the only value
                              this build writes or understands; an unknown
                              value is Error::UnsupportedEncryptionVersion,
                              distinct from an unrecognized *tag*)
[16] salt                 -- Argon2id salt, random per archive
[16] nonce_id             -- random per archive; seeds every block/footer/
                              frame nonce and AAD (see below)
[4]  argon2_m_cost_kib (LE u32)
[4]  argon2_t_cost     (LE u32)
[1]  argon2_p_cost      (u8)
```

`read_header` cross-checks the feature bit against the extension's presence —
one set without the other is a structural `Malformed` error, never silently
tolerated (`format.rs`, right after the unknown-flags check). `format.rs`'s
`setup_encryption` (compress side) and `open_encryption` (decode side) are the
only places that turn a passphrase into an `ArchiveCipher`; the container code
elsewhere only ever holds `Option<&ArchiveCipher>`.

### Block payload: sealed, framing unchanged

The outer block frame (`[4 BLOCK_MAGIC][8 payload_len][4 crc32c][payload]`) is
byte-for-byte identical to the plaintext layout. For an encrypted archive,
`payload` is `ArchiveCipher::seal_block(block_index, plaintext_payload)` —
the same `[24 digests][4 n_reads]([4 len][bytes])×3` bytes any archive
produces, now ciphertext-plus-tag. The frame's own `crc32c` still covers
exactly those on-disk bytes, checked before the (much more expensive) AEAD
open — a cheap, keyless first-pass corruption filter that coexists with AEAD
rather than being superseded by it: AEAD is the *authenticity* check (defeats
a deliberate adversary), the frame CRC is the cheap *accidental-corruption*
filter, and there's no reason to give up the second for having the first.

### Footer: same stride, degraded per-stream index, plus an authentication tag

The footer keeps its existing wire shape and per-group stride (`[8 offset][4
read_count]` + three `[8 offset][4 len][4 crc32c]` `StreamLoc` triples,
`FOOTER_GROUP_BYTES` = 60) — no new distinct encrypted-footer shape. What
changes is what's written into those triples: `block::write_block`'s
`whole_block_stream_locs` gives all three `StreamLoc` entries the *same*
`(offset, len, crc32c)`, pointing at the whole sealed block rather than at
three real sub-block ranges. That's the honest value to record once a stream
can't be fetched or authenticated independently of its block — inventing
per-stream offsets inside ciphertext would be actively misleading, and
duplicating the whole-block location keeps the on-disk stride (and every
existing size-exactness check in `parse_footer_body`) unchanged rather than
adding yet another footer shape to validate. `inspect`'s encrypted branch
sums just one of the three (identical) entries per group into
`Info::encrypted_bytes`, rather than fabricating a names/seq/qual split that
cannot be known without decrypting every block.

A second, real addition: a 16-byte **footer authentication tag**
(`ArchiveCipher::mac_footer`/`verify_footer`), inserted between
`whole_file_crc` and `footer_crc` when the archive is encrypted
(`format.rs::footer_crc_tail`). It authenticates the whole footer body — the
row-group offsets, read counts, and `total_reads` — a tail-truncation
attacker would otherwise leave unchecked (see [Nonce/AAD
scheme](#nonceaad-scheme-and-what-it-does-and-does-not-defeat) below).
`footer_crc` covers the tag too, so its own bytes stay bit-rot-protected like
the rest of the body. Checking it needs the passphrase (`verify`'s
`opts.password`), so `verify`/`verify_report` treat it as an *additional*
check layered on the existing keyless ones, explicitly reported as skipped
— not silently omitted — when no password is supplied.

### Reference frame: sealed when present

The plain layout's optional whole-file long-read reference frame
(`FLAG_GLOBAL_REFERENCE`) carries real assembled consensus sequence, so it is
sealed too whenever both it and `feature::ENCRYPTED` are set —
`read_reference_frame`/its writer gain an `Option<&ArchiveCipher>` branch,
using a reserved nonce/AAD index (`GREF_INDEX = u64::MAX - 1`) distinct from
any real block ordinal.

### Short-read reference frames: sealed one by one

An archive with a [shared reference for short
reads](container.md#shared-reference-for-short-reads) (`feature::SHARED_REFERENCE`)
stores it in frames between the blocks. Each frame's payload is sealed whole with
`ArchiveCipher::seal_shared_frame(ordinal, …)`, under the domain tag `FQXVSRF1` and the
index `2^63 + ordinal`, where the ordinal counts the archive's frames from 0. A reader
takes the ordinal from the frame's position, so a frame that was moved, dropped or
repeated does not authenticate, and it also checks the ordinal inside.

The frame's CRC-32C and parity are over the sealed bytes. They reveal nothing more than
the ciphertext does, `verify` can check frames without the passphrase, and what
`--recover` rebuilds from parity must still authenticate. The footer's frame list is
covered by the footer tag.

What stays visible is the number, kind and size of the frames, as the number and size of
blocks does in every encrypted archive.

### Quality table: sealed once, stored twice

An archive with a [quality table](container.md#quality-tables)
(`feature::STATIC_QUALITY`) keeps it in two frames after the header. The table says how
the file's qualities are distributed, so it is sealed whole with
`ArchiveCipher::seal_quality_table`, under the domain tag `FQXVQTB1` and an index of its
own. It is sealed once, and both frames hold the same ciphertext, so no nonce is used
for two texts. The header's record and the frames' CRC-32C are of the sealed bytes: the
table's own digest would let anyone test a guess at it. That digest is only named inside
the blocks, which are sealed. `verify` can check both copies without the passphrase.

Someone who cuts the frames out and clears the header bit gets an archive whose blocks
open and whose qualities are refused for want of the table.

What stays visible is the table's size, and that the qualities take at most four values
in most of the file.

### Grouped long reads: the read order sealed

A [grouped](container.md#grouped-long-reads) archive (`feature::GROUPED`) has a frame
ahead of the first block that says which block each read is in. Its contents are sealed
whole with `ArchiveCipher::seal_order_frame`, under the domain tag `FQXVORD1` and an
index of its own. The CRC-32C in the frame, and the location, length and CRC in the
footer, are those of the sealed bytes.

**The frame cannot be taken away.** Which layout an archive has is said by a header bit,
and the header's CRC can be recomputed by anyone. Someone who cleared the bit and cut the
frame out would have an archive whose reads decode in the wrong order. So the blocks of a
grouped archive are sealed under another domain tag, `FQXVGBK1` instead of `FQXVBLK1`
(`ArchiveCipher::for_grouped_archive`). A reader that has been told there is no read order
opens them as ordinary blocks, and that fails.

**A lost tail is noticed without the footer.** The frame says how many blocks there are
and how many reads each has. Every decoder checks that, so a grouped archive cut after a
whole block and given a new terminator is refused also when it is streamed. No other
encrypted layout has this.

**No new feature bit.** Both bits were there, and each is refused by a release that does
not know it. Released readers know `ENCRYPTED` but not `GROUPED`, and ask for an upgrade.

**What stays visible** is what the footer of any encrypted archive shows: the size and
read count of each block. The size of the read-order frame adds nothing to that, because
it is coded with an order-0 model of the block numbers, whose size follows from those
counts. But here the blocks were chosen by content. That an archive is grouped says that
its reads overlap enough to be worth it, and uneven blocks say a little about how large
the sets of overlapping reads are. `--fast` or `--fast-level` avoid that.

**Two archives are made and one is kept.** The encoder writes the grouped archive and the
ungrouped one and compares them. Each has its own salt and `nonce_id`, and so its own
key. Under a shared key the two would use the same nonces for different data.

### Temporary files

Grouping needs the whole input before the first block can be written, and restoring the
order needs every block before the first read can be. More than 2 GiB of FASTQ
(`SpoolOptions::memory`) waits in a temporary file, on both sides.

**For an encrypted archive that file is encrypted too.** The text is sealed in chunks of
64 KiB with `fqxv_crypt::SpoolCipher`: ChaCha20-Poly1305 under a random key made for that
one file, which is in no other place than the process's memory. The file has no name on
Unix and its space is freed however the process ends, but the freed blocks may stay
readable on the disk, and a network file system or a snapshot may keep a copy. Without
the key those are worthless. Unencrypted archives use a plain temporary file as before.

This does not cover:

- **memory**: the reads and the key are not locked, so the system may write them to swap;
- the FASTQ given to `compress`, and what `decompress` writes, which are the caller's;
- the size of the file, which is about that of the FASTQ.

`decompress --stored-order` needs no temporary file, nor do `--fast` and `--fast-level`.

### Reorder layout: not supported

`--encrypt` is refused with `--renumber` and the deprecated `--order any` (`FLAG_GLOBAL_REORDER`),
before any I/O, in the one function that every way to that layout goes through
(`encode_reordered`). This was a gap in the first release. It is now a decision (#293):

- The layout has no footer and consists of many small frames: flip bitmap, permutation,
  name template, reference, one frame per block of sequence, two more per block of names
  and quality, and a digest. Three counts lie bare between them. Each would need a
  domain and an index, the counts would need to be authenticated, and
  it has decoders of its own to change. Nothing of the plain layout's scheme carries over as it is.
- What it offered was a better ratio for short reads. The default now gets that from the
  shared reference, which keeps the read order and can be encrypted.
- `--renumber` uses the shared reference too now. That could be encrypted, but the
  option is still refused, because it may fall back to this layout.
- What is left is `--renumber` or the deprecated `--order any` for data where dropping the order is still
  smaller. Whoever needs that can encrypt the finished archive with another tool. It has
  no random access or recovery to lose by that.

## Nonce/AAD scheme, and what it does and does not defeat

`fqxv-crypt::ArchiveCipher` builds every nonce and AAD internally from the
archive's `nonce_id` and a position index — callers never construct one:

- `nonce(idx) = nonce_id[0..4] ‖ LE64(idx)` (96-bit ChaCha20-Poly1305 nonce).
  A block's `idx` is its 0-based footer ordinal, unique and strictly
  increasing within one archive by construction, so `(key, nonce)` never
  repeats within an archive — the property a stream cipher's nonce must have.
  It's a pure function of position rather than a stored random value, so it
  costs nothing on disk.
  All domains share the key, and the nonce does not depend on the domain, so their
  indexes must not overlap:

  | index | what it seals |
  | --- | --- |
  | `0 … 2^63 - 1` | blocks (a higher one is refused by an assertion) |
  | `2^63 … 2^63 + 2^32 - 1` | short-read reference frames |
  | `2^64 - 5` | the source metadata |
  | `2^64 - 4` | the quality table |
  | `2^64 - 3` | the read-order frame |
  | `2^64 - 2` | the long-read reference frame |
  | `2^64 - 1` | the footer tag |

- `aad(domain, idx) = domain ‖ nonce_id ‖ LE64(idx)`, with distinct 8-byte
  domain tags for blocks, blocks of a grouped archive, the footer, the read-order frame,
  the quality table, the source metadata and each kind of reference frame. This binds
  three things: domain separation (a block ciphertext can't be replayed as a
  footer tag or reference frame even though all three share one key), archive
  identity (`nonce_id`), and — for blocks — *position*.

**Position-bound AAD is what defeats splicing, reordering, and duplication
for the primary decode path.** `decompress`/`decompress_split` read blocks
strictly sequentially from the start of the block region (`decode_ordered`
tracks the ordinal as it reads, exactly the index a block was sealed under);
they never skip past a failure. So for that path, "the block's position in
the byte stream" and "the ordinal it was sealed under" are the same thing by
construction — an attacker who moves, drops, or duplicates a block changes
what a decoder encounters at that stream position, and the recomputed AAD no
longer matches, so authentication fails before any bytes are trusted.

**It does not, on its own, catch dropping only the archive's *trailing*
blocks behind a forged terminator** — every surviving block still sits at its
correct ordinal, so each still authenticates. `mac_footer`/`verify_footer`
(above) closes that specific gap for any reader that checks the footer with a
passphrase. In a grouped archive the read-order frame closes it for every reader.

**Marker-scan recovery (`decompress_recover`'s footer-unreadable fallback) is
refused for encrypted archives — not merely out of scope, but actually
unsafe to attempt naively.** `recover_via_scan` finds blocks by scanning for
the `BLOCK_MAGIC` sync marker, and its block-ordinal counter only advances on
a *successfully CRC-validated* frame; a frame whose CRC fails is silently
absorbed as noise and the counter does not advance past it. For a plaintext
archive that's harmless (the counter is cosmetic there). For an encrypted
archive it is not: if an interior frame's CRC has failed, every block after
it would be opened under an assumed ordinal one (or more) lower than the true
one it was sealed under, turning one genuinely corrupt block into a cascade
of spurious AEAD failures on blocks that were otherwise intact. Rather than
attempt this and silently lose more data than the corruption alone caused,
`decompress_recover` refuses scan recovery outright for an encrypted archive
once the footer is confirmed unreadable, with a message directing the caller
to recompress from source. **Footer-driven recovery is unaffected**: the
footer's row-group index gives each block's *true* ordinal directly
(`footer.groups.iter().enumerate()`), regardless of what corruption exists in
the blocks themselves, so it remains the fully supported recovery path. It checks the
footer's tag first: the tag lies under the footer's own CRC, so if that holds and the tag
does not, the passphrase is wrong, and recovery says so instead of reporting every block
as corrupt.

### Determinism

Two claims that don't conflict:

1. **Ciphertext is *not* byte-identical across separate `compress` runs of
   identical input and passphrase — deliberately.** `setup_encryption` draws
   a fresh random `salt`/`nonce_id` (one `getrandom` call) on every
   invocation. A fixed scheme would let anyone holding two archives compare
   their ciphertext bytes and learn whether the underlying content matched,
   without ever decrypting either — exactly the confidentiality leak a
   passphrase is supposed to prevent.
2. **Output *is* byte-identical across thread counts within one run** — the
   existing invariant (CLAUDE.md) holds unchanged. `salt`/`nonce_id` are drawn
   once, up front, before the per-block parallel loop runs; each block's
   nonce/AAD is a pure function of that fixed `nonce_id` and the block's
   ordinal. Blocks are coded in parallel and sealed as they are written, in file
   order (`block::write_block`); a reader opens each on the thread that decodes
   it. Sealing needs nothing but the block and its ordinal, so it depends on
   no other block.

## Out of scope for this release

- **Recipient/public-key mode** and **raw keyfile mode** — passphrase-only for
  now (scope decision 2). Both are addable later as a new `crypt_version`/
  extension shape without disturbing archives already written.
- **Per-stream AEAD / preserving `fqxv.remote` column projection** on
  encrypted archives (scope decision 3) — `Index::read` refuses outright.
- **Encrypting the `FLAG_GLOBAL_REORDER` layout** (`--renumber`
  or the deprecated `--order any`): see [above](#reorder-layout-not-supported).
- **CLI-tunable Argon2id cost.** `KdfParams::DEFAULT` is used
  unconditionally; the chosen params still travel per-archive, so a future
  release can both expose a CLI override and raise the shipped default
  without breaking any archive already written.
- **Solving streaming-decode tail-truncation detection.** `fqxv decompress -`
  (piped, non-seekable) never reads the footer and so cannot detect a
  truncated tail regardless of encryption — a pre-existing limitation for
  plaintext archives too, not something this feature regresses or resolves. A
  [grouped](#grouped-long-reads-the-read-order-sealed) archive is the exception.
- **Passphrase rotation without a full re-compress.** Changing the passphrase
  means re-running `compress --encrypt` with a new passphrase (fresh
  salt/nonce_id/key) — the same as re-encrypting from scratch.

## See also

- [`container.md`](container.md) — the base format's byte layout and
  evolution policy this feature extends.
- `crates/fqxv-crypt/src/lib.rs` — the crate implementing the scheme above.
- `crates/fqxv/src/container/format.rs` — the on-disk wiring
  (`EXT_TAG_ENCRYPTION`, `EncryptionHeader`, `setup_encryption`/
  `open_encryption`, `footer_crc_tail`, `Footer::body_bytes`).
