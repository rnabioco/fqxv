//! On-disk framing: header, footer/row-group index, and low-level frame IO.

use super::*;

/// Raw-sequence byte budget per row group. A group is cut at whichever comes
/// first — `block_reads` reads or this many raw sequence bytes — so long-read
/// (nanopore-style) data does not collapse into one enormous row group that
/// destroys parallelism and random-access granularity and could overflow the
/// `u32` per-stream compressed length. For fixed short reads the read count is
/// the binding limit and this never triggers.
pub(crate) const MAX_BLOCK_SEQ_BYTES: usize = 256 << 20;
/// Fixed header prefix, byte offsets within it, up to and including the 2-byte
/// extension-length field. Layout:
///
/// ```text
/// [0..4]   magic "FQXV"
/// [4]      version major        -- reader refuses a differing major
/// [5]      version minor        -- tolerated within a major; informational
/// [6..14]  required_features    -- u64 LE; a set bit outside KNOWN_FEATURES is
///                                  refused ([`Error::UnsupportedFeature`])
/// [14]     sequence context order (k)
/// [15]     quality-binning tag
/// [16]     flags
/// [17]     group size G
/// [18]     platform tag
/// [19..21] ext_len              -- u16 LE; bytes of the TLV extension region
/// ```
///
/// The platform tag has its own byte rather than sharing the flags byte. It used
/// to occupy flags bits 5-7, which collided with [`FLAG_GLOBAL_REFERENCE`]
/// (0x20 == bit 5): `Platform::Illumina`'s code is 1, so its bits were exactly
/// the reference flag. An Illumina archive in the global-reorder layout that did
/// not adopt a reference therefore still advertised one and failed to decode.
/// Six flags plus a 3-bit platform tag do not fit in one byte, so the tag moved
/// out.
pub(crate) const HEADER_PREFIX_LEN: usize = 21;
/// Byte offset of the quality-binning tag within the header (see the layout
/// above). Exposed so tests that poke at a raw header field track the layout by
/// name instead of a bare literal that silently rots when the field shifts.
#[cfg(test)]
pub(crate) const HDR_OFF_BINNING: usize = 15;
/// Byte offset of the flags byte within the header.
#[cfg(test)]
pub(crate) const HDR_OFF_FLAGS: usize = 16;
/// Header length for an archive with an empty extension region. An archive that
/// records member labels appends a TLV and is longer, so readers must use
/// [`Header::header_len`] (not this constant) for any seek/scan start offset.
/// Blocks begin right after the header, so this is also the ext-empty block-region
/// start offset.
pub(crate) const HEADER_LEN: usize = HEADER_PREFIX_LEN + CRC_LEN;
/// A header extension record is `[1 tag][2 len LE][len bytes]`. The tag's high bit
/// marks a *critical* record: a reader that doesn't recognize a critical tag must
/// refuse the archive ([`Error::UnsupportedExtension`]) rather than skip it; an
/// unknown non-critical tag is skipped. The region exists so a later minor can add
/// skippable header fields without a major bump.
pub(crate) const EXT_CRITICAL_BIT: u8 = 0x80;
/// Per-member slot labels. Payload is `[1 count]` then `count`
/// records of `[1 len][len bytes UTF-8]`; `count` equals the header's group size.
///
/// **Non-critical on purpose.** The labels only affect what `decompress_split`
/// *names* its outputs — no decoded byte depends on them — so a reader that
/// predates this tag skips it and produces the same reads under positional names.
/// Making it critical would refuse archives it can decode perfectly.
pub(crate) const EXT_TAG_MEMBER_LABELS: u8 = 0x01;
/// Longest single member label accepted, on both write and read. Labels are short
/// slot tokens (`"R1"`, `"I1"`, `"2"`); the cap bounds the header and keeps a
/// corrupt length from claiming the rest of the extension region.
pub(crate) const MAX_MEMBER_LABEL_LEN: usize = 15;
/// Passphrase-encryption parameters (see `fqxv_crypt` and `docs/design/encryption.md`).
/// Payload is 42 bytes: `[1 crypt_version][16 salt][16 nonce_id][4 argon2_m_cost_kib
/// LE][4 argon2_t_cost LE][1 argon2_p_cost]`.
///
/// **Critical on purpose**, unlike the member-label tag: this is header-shaped,
/// load-bearing metadata a reader must not guess — without it, no block can be
/// decrypted at all. The accompanying [`crate::feature::ENCRYPTED`] bit is the
/// capability gate; this tag is the metadata that travels with it (the second
/// worked example of `docs/design/container.md`'s evolution policy, alongside
/// `GLOBAL_REFERENCE`).
pub(crate) const EXT_TAG_ENCRYPTION: u8 = EXT_CRITICAL_BIT | 0x01;
/// Where the archive's quality table is and which table it is
/// ([`crate::feature::STATIC_QUALITY`]). Payload is 12 bytes: `[4 table length LE]
/// [8 xxh3-64 of the table bytes LE]`. The two table frames follow the header, each
/// `[4 "FQXT"][4 CRC-32C][table bytes]`.
///
/// Critical, and in the header, for one reason each. A reader that does not know the
/// frames are there would take them for the first block. And the header is checked
/// before anything else is read, so with the length here a damaged frame cannot
/// mislead a streaming reader about where the other copy, or the first block, starts.
pub(crate) const EXT_TAG_QUALITY_TABLE: u8 = EXT_CRITICAL_BIT | 0x02;
/// On-disk length of the [`EXT_TAG_QUALITY_TABLE`] payload.
pub(crate) const QUALITY_TABLE_EXT_LEN: usize = 4 + DIGEST_LEN;
/// The whole [`EXT_TAG_QUALITY_TABLE`] record, with its `[tag][len]` prefix.
pub(crate) const QUALITY_TABLE_EXT_BYTES: usize = 3 + QUALITY_TABLE_EXT_LEN;
/// The only `crypt_version` this build writes or reads: ChaCha20-Poly1305 +
/// Argon2id (see `fqxv_crypt::ArchiveCipher`). A future scheme change adds a new
/// value here rather than reusing this one, so an old build refuses cleanly
/// ([`crate::Error::UnsupportedEncryptionVersion`]) instead of misinterpreting
/// bytes sealed under a different construction.
pub(crate) const CRYPT_VERSION_V1: u8 = 1;
/// On-disk length of the [`EXT_TAG_ENCRYPTION`] payload (excluding the `[tag][len]`
/// TLV prefix).
pub(crate) const ENCRYPTION_EXT_LEN: usize =
    1 + fqxv_crypt::SALT_LEN + fqxv_crypt::NONCE_ID_LEN + 4 + 4 + 1;
/// Bytes of CRC-32C appended after a frame's length field (plain block frames)
/// or after a `[u32 len]` framed slice (reorder layout).
pub(crate) const CRC_LEN: usize = 4;
/// Bytes of one xxh3-64 digest. Also the width of the reorder layout's single
/// `output_digest`.
pub(crate) const DIGEST_LEN: usize = 8;
/// Bytes of the three per-stream content digests (names, sequence, quality)
/// prepended to each plain block payload — an end-to-end round-trip check over the
/// block's *decoded* content, one digest per stream so a mismatch localizes which
/// stream a codec round-tripped wrong. Distinct from the frame CRC (which only
/// covers stored/compressed bytes). See [`stream_digests`].
pub(crate) const STREAM_DIGESTS_LEN: usize = 3 * DIGEST_LEN;
/// Upper bound on a single block payload's declared length. A block holds at most
/// `block_reads` reads and `MAX_BLOCK_SEQ_BYTES` of raw sequence, and the three
/// compressed streams are each smaller than their raw input in the common case,
/// so a real payload is comfortably under this. It exists only so a corrupted
/// length field can't drive a multi-exabyte allocation before the CRC is even
/// checked; anything larger is rejected as malformed.
pub(crate) const MAX_BLOCK_PAYLOAD: u64 = (MAX_BLOCK_SEQ_BYTES as u64) * 8;
/// Magic at the very end of a v1 archive, just after the `[8] footer_offset`
/// back-pointer, so a reader can confirm it found a real footer.
pub(crate) const FOOTER_MAGIC: [u8; 4] = *b"FQXF";
/// Bytes in the fixed EOF trailer: `[8] footer_offset` + `[4] FOOTER_MAGIC`.
pub(crate) const TRAILER_LEN: usize = 12;
/// Per-block sync marker at the head of every block frame (`[4] BLOCK_MAGIC
/// [8] len [4] crc [payload]`). Recovery scans for it to resynchronize to a block
/// boundary, so a corrupt length prefix or a lost footer no longer strands the
/// blocks that follow it (see [`decompress_recover`](super::decompress_recover)).
pub(crate) const BLOCK_MAGIC: [u8; 4] = *b"FQXB";
/// Frame overhead before a block payload: `BLOCK_MAGIC + [8] len + [4] crc`.
pub(crate) const FRAME_HEAD_LEN: usize = BLOCK_MAGIC.len() + 8 + CRC_LEN;

/// The payload length and CRC in the head of a block frame, as they are stored. `None`
/// if it does not start with the marker, or is cut short.
pub(crate) fn parse_frame_head(head: &[u8]) -> Option<(u64, u32)> {
    let mut c = Cursor::new(head.strip_prefix(&BLOCK_MAGIC)?);
    Some((c.u64().ok()?, c.u32().ok()?))
}

pub(crate) const FLAG_PLUS_NORMALIZED: u8 = 0x01;
pub(crate) const FLAG_REORDERED: u8 = 0x02;
pub(crate) const FLAG_KEEP_ORDER: u8 = 0x04;
/// Whole-file, globally-clustered reorder layout (see `compress_reordered_whole`)
/// as opposed to the older per-block reorder blocks.
pub(crate) const FLAG_GLOBAL_REORDER: u8 = 0x08;
/// Names are regenerated from a stored counter template, not coded per read
/// (reorder-lossy: reads are renumbered). Set only in the discard-order layout.
pub(crate) const FLAG_REGEN_NAMES: u8 = 0x10;
/// The whole-file reorder layout carries a shared frozen global reference frame
/// (SPRING-style), and one or more sequence blocks are version-4 positions on it
/// (see `fqxv_reorder::GlobalReference`). Only set within a `FLAG_GLOBAL_REORDER`
/// archive, and only when the reference nets a whole-file byte win over the
/// block-local (v2/v3) codecs; otherwise no reference frame is written.
pub(crate) const FLAG_GLOBAL_REFERENCE: u8 = 0x20;
// Bits 0x40 and 0x80 are free: the platform tag that used to occupy bits 5-7
// now has its own header byte (see `HEADER_PREFIX_LEN`).

/// The union of every flag bit this build understands.
///
/// A flag changes how the archive is laid out or how its bytes are to be read, and
/// every existing flag is consulted somewhere in decode. An unknown bit therefore
/// means the writer intended something this reader will not do — so refuse rather
/// than ignore it, the same way [`crate::KNOWN_FEATURES`] gates the feature word.
/// Without this, a future bit whose meaning is purely semantic (say, "the original
/// `+` line is stored") would be silently dropped and the archive decoded under
/// the old interpretation, with every CRC and content digest still matching.
///
/// The two mechanisms are not redundant: `required_features` is the right place
/// for a capability a reader must *have*, while this is a backstop for the bits
/// that sit next to the ones a reader already acts on. A new flag should normally
/// come with a feature bit as well; this makes forgetting that fail closed.
pub(crate) const KNOWN_FLAGS: u8 = FLAG_PLUS_NORMALIZED
    | FLAG_REORDERED
    | FLAG_KEEP_ORDER
    | FLAG_GLOBAL_REORDER
    | FLAG_REGEN_NAMES
    | FLAG_GLOBAL_REFERENCE;

/// Write the fixed header prefix (see [`HEADER_PREFIX_LEN`]), then the extension
/// region `ext`, then a CRC-32C over prefix+extension — so a flipped
/// header byte is caught on read instead of silently altering decode. Shared by
/// the plain ([`write_header`]) and reorder (`encode_reordered`) layouts, which
/// differ only in their `flags`.
///
/// `required_features` is the coarse, intent-level capability word: set a bit
/// here only for a capability a reader must possess to decode the archive *at
/// all* and that is knowable before the blocks are written (e.g. a whole-file
/// global reference frame). Fine-grained "this one block used codec X" is carried
/// by the per-stream method byte and surfaces as an [`Error::UnsupportedMethod`]
/// on decode, not here. Pass 0 when the archive requires nothing beyond the base
/// format for its major.
/// Encode the member-label extension record, or an empty region when there is
/// nothing to record. Returns the *whole* TLV (`[tag][len][payload]`) ready to
/// concatenate into the extension region.
///
/// Labels are dropped rather than rejected when they don't describe the archive
/// (wrong count, over-long, or empty): they are descriptive metadata, and an
/// archive without them is valid and decodes identically, so a bad label set must
/// never be the reason a compress fails.
pub(crate) fn encode_member_labels(labels: &[String], group_size: u8) -> Vec<u8> {
    if labels.is_empty() || labels.len() != group_size.max(1) as usize {
        return Vec::new();
    }
    if labels
        .iter()
        .any(|l| l.is_empty() || l.len() > MAX_MEMBER_LABEL_LEN)
    {
        return Vec::new();
    }
    let mut payload = Vec::with_capacity(1 + labels.iter().map(|l| 1 + l.len()).sum::<usize>());
    payload.push(labels.len() as u8);
    for l in labels {
        payload.push(l.len() as u8);
        payload.extend_from_slice(l.as_bytes());
    }
    let mut out = Vec::with_capacity(3 + payload.len());
    out.push(EXT_TAG_MEMBER_LABELS);
    out.extend_from_slice(&(payload.len() as u16).to_le_bytes());
    out.extend_from_slice(&payload);
    out
}

/// Encryption parameters read from (or written to) the [`EXT_TAG_ENCRYPTION`]
/// header extension: the Argon2id salt and per-archive AEAD nonce identifier
/// (both random, drawn once per `compress`), plus the KDF cost parameters —
/// stored on disk, not baked into a build, so a later release can raise the
/// default without breaking an archive already written (decode always uses
/// whatever was recorded).
#[derive(Debug)]
pub(crate) struct EncryptionHeader {
    pub(crate) salt: [u8; fqxv_crypt::SALT_LEN],
    pub(crate) nonce_id: [u8; fqxv_crypt::NONCE_ID_LEN],
    pub(crate) kdf: fqxv_crypt::KdfParams,
}

/// Encode the [`EXT_TAG_ENCRYPTION`] extension record. Returns the whole TLV
/// (`[tag][len][payload]`), ready to concatenate into the extension region.
pub(crate) fn encode_encryption_ext(enc: &EncryptionHeader) -> Vec<u8> {
    let mut out = Vec::with_capacity(3 + ENCRYPTION_EXT_LEN);
    out.push(EXT_TAG_ENCRYPTION);
    out.extend_from_slice(&(ENCRYPTION_EXT_LEN as u16).to_le_bytes());
    out.push(CRYPT_VERSION_V1);
    out.extend_from_slice(&enc.salt);
    out.extend_from_slice(&enc.nonce_id);
    out.extend_from_slice(&enc.kdf.m_cost_kib.to_le_bytes());
    out.extend_from_slice(&enc.kdf.t_cost.to_le_bytes());
    out.push(enc.kdf.p_cost);
    out
}

/// Decode an [`EXT_TAG_ENCRYPTION`] payload (already length-checked by the
/// caller's TLV walk). Unlike [`decode_member_labels`], a malformed payload here
/// is fatal ([`Error::Malformed`]), not a silent degrade: this tag is critical,
/// load-bearing metadata, and a corrupt or truncated record means no block in
/// the archive can be decrypted — there is no safe fallback to decode "without"
/// it the way there is for descriptive member labels.
fn decode_encryption_ext(payload: &[u8]) -> Result<EncryptionHeader> {
    if payload.len() != ENCRYPTION_EXT_LEN {
        return Err(Error::Malformed(
            "encryption header extension has the wrong length",
        ));
    }
    let version = payload[0];
    if version != CRYPT_VERSION_V1 {
        return Err(Error::UnsupportedEncryptionVersion(version));
    }
    let mut salt = [0u8; fqxv_crypt::SALT_LEN];
    salt.copy_from_slice(&payload[1..1 + fqxv_crypt::SALT_LEN]);
    let mut off = 1 + fqxv_crypt::SALT_LEN;
    let mut nonce_id = [0u8; fqxv_crypt::NONCE_ID_LEN];
    nonce_id.copy_from_slice(&payload[off..off + fqxv_crypt::NONCE_ID_LEN]);
    off += fqxv_crypt::NONCE_ID_LEN;
    let m_cost_kib = u32::from_le_bytes(payload[off..off + 4].try_into().unwrap());
    off += 4;
    let t_cost = u32::from_le_bytes(payload[off..off + 4].try_into().unwrap());
    off += 4;
    let p_cost = payload[off];
    Ok(EncryptionHeader {
        salt,
        nonce_id,
        kdf: fqxv_crypt::KdfParams {
            m_cost_kib,
            t_cost,
            p_cost,
        },
    })
}

/// Derive a fresh per-archive key and its header metadata: draw a random salt +
/// `nonce_id` (32 bytes, one `getrandom` call), derive the key via Argon2id under
/// `kdf`, and bind both into an [`fqxv_crypt::ArchiveCipher`]. Called once per
/// `compress` invocation when [`Params::encrypt`] is set — never per block, so
/// this sits outside the per-block `rayon` hot path (the KDF cost is paid once,
/// up front). `salt`/`nonce_id` are fresh every call, even for an identical
/// passphrase and input, so two archives of identical content never produce
/// comparable ciphertext (see the `fqxv_crypt` crate docs).
pub(crate) fn setup_encryption(
    passphrase: &[u8],
    kdf: fqxv_crypt::KdfParams,
) -> Result<(fqxv_crypt::ArchiveCipher, EncryptionHeader)> {
    let material = fqxv_crypt::random_bytes32()?;
    let salt: [u8; fqxv_crypt::SALT_LEN] = material[..fqxv_crypt::SALT_LEN].try_into().unwrap();
    let nonce_id: [u8; fqxv_crypt::NONCE_ID_LEN] =
        material[fqxv_crypt::SALT_LEN..].try_into().unwrap();
    let pass = fqxv_crypt::Passphrase::from(passphrase.to_vec());
    let key = fqxv_crypt::derive_key(&pass, &salt, kdf)?;
    let cipher = fqxv_crypt::ArchiveCipher::new(key, nonce_id);
    Ok((
        cipher,
        EncryptionHeader {
            salt,
            nonce_id,
            kdf,
        },
    ))
}

/// Rebuild an [`fqxv_crypt::ArchiveCipher`] on the decode side from a passphrase
/// and the archive's own recorded [`EncryptionHeader`].
pub(crate) fn open_encryption(
    passphrase: &[u8],
    enc: &EncryptionHeader,
) -> Result<fqxv_crypt::ArchiveCipher> {
    let pass = fqxv_crypt::Passphrase::from(passphrase.to_vec());
    let key = fqxv_crypt::derive_key(&pass, &enc.salt, enc.kdf)?;
    Ok(fqxv_crypt::ArchiveCipher::new(key, enc.nonce_id))
}

/// Encode the [`EXT_TAG_QUALITY_TABLE`] extension record, as a whole TLV.
pub(crate) fn encode_quality_table_ext(table: &QualityTable) -> Vec<u8> {
    let mut out = Vec::with_capacity(QUALITY_TABLE_EXT_BYTES);
    out.push(EXT_TAG_QUALITY_TABLE);
    out.extend_from_slice(&(QUALITY_TABLE_EXT_LEN as u16).to_le_bytes());
    out.extend_from_slice(&(table.bytes().len() as u32).to_le_bytes());
    out.extend_from_slice(&table.stored_digest().to_le_bytes());
    out
}

/// Decode an [`EXT_TAG_QUALITY_TABLE`] payload. Like the encryption record, a
/// malformed one is fatal: without it the frames after the header cannot be told
/// from blocks.
fn decode_quality_table_ext(payload: &[u8]) -> Result<QualityTableHeader> {
    let mut c = Cursor::new(payload);
    let h = QualityTableHeader {
        len: c.u32()?,
        digest: c.u64()?,
    };
    if !c.rest().is_empty() || h.len as usize > MAX_STORED_TABLE {
        return Err(Error::Malformed(
            "quality table header extension has the wrong length",
        ));
    }
    Ok(h)
}

/// The header prefix's variable fields, gathered so the writer takes a record
/// rather than six positional `u8`s that are trivial to transpose at a call site.
pub(crate) struct HeaderPrefix {
    pub(crate) seq_order: u8,
    pub(crate) binning: u8,
    pub(crate) flags: u8,
    pub(crate) group_size: u8,
    pub(crate) platform: Platform,
    /// Coarse capability word; see [`write_header_prefix`].
    pub(crate) required_features: u64,
}

pub(crate) fn write_header_prefix<W: Write>(
    w: &mut W,
    h: &HeaderPrefix,
    ext: &[u8],
) -> Result<u64> {
    // The extension region is empty unless a caller supplied TLV records; readers
    // must use `Header::header_len` rather than HEADER_LEN once it is non-empty.
    let mut hdr = Vec::with_capacity(HEADER_PREFIX_LEN + ext.len());
    hdr.extend_from_slice(&MAGIC);
    hdr.push(FORMAT_MAJOR);
    hdr.push(FORMAT_MINOR);
    hdr.extend_from_slice(&h.required_features.to_le_bytes());
    hdr.push(h.seq_order);
    hdr.push(h.binning);
    hdr.push(h.flags);
    hdr.push(h.group_size);
    hdr.push(h.platform.to_code());
    hdr.extend_from_slice(&(ext.len() as u16).to_le_bytes());
    hdr.extend_from_slice(ext);
    debug_assert_eq!(hdr.len(), HEADER_PREFIX_LEN + ext.len());
    w.write_all(&hdr)?;
    w.write_all(&crc32c(&hdr).to_le_bytes())?;
    // The caller needs the *actual* length: with a non-empty extension region the
    // header is longer than HEADER_LEN, and every block offset recorded in the
    // footer is measured from the end of it.
    Ok((hdr.len() + CRC_LEN) as u64)
}

/// The [`crate::feature::QUALITY_CTXMIX`] bit, when a block will hold that mode.
pub(crate) fn quality_feature(quality_ctxmix: bool) -> u64 {
    if quality_ctxmix {
        crate::feature::QUALITY_CTXMIX
    } else {
        0
    }
}

/// Write the container header of a layout that ends in a footer. `features` are the
/// layout's own feature bits. `encryption`, when present, ORs
/// [`crate::feature::ENCRYPTED`] into `required_features` and appends its
/// [`EXT_TAG_ENCRYPTION`] record — see [`setup_encryption`]. `table`, when present,
/// ORs [`crate::feature::STATIC_QUALITY`] in and appends its
/// [`EXT_TAG_QUALITY_TABLE`] record; the caller writes the table's frames next.
pub(crate) fn write_header<W: Write>(
    w: &mut W,
    params: &Params,
    group_size: u8,
    platform: Platform,
    encryption: Option<&EncryptionHeader>,
    features: u64,
    table: Option<&QualityTable>,
) -> Result<u64> {
    // The clustered layouts write their own header.
    debug_assert!(!params.reorder || features & crate::feature::UNORDERED != 0);
    // The plain layout needs nothing beyond the base format for its major (unless
    // encrypted): most per-block codec choices (e.g. the long-read overlap codec) are
    // recorded by the sequence stream's method byte and rejected per block on
    // decode, not gated here. The graph coder is, wherever a block may be offered it.
    let mut ext = params.descriptive_ext(group_size);
    let mut required_features = features | params.names_feature() | params.lens_feature();
    if graph_wanted(platform, params) {
        required_features |= crate::feature::SEQUENCE_GRAPH;
    }
    if let Some(enc) = encryption {
        required_features |= crate::feature::ENCRYPTED;
        ext.extend_from_slice(&encode_encryption_ext(enc));
    }
    if let Some(table) = table {
        required_features |= crate::feature::STATIC_QUALITY;
        if table.is_matched() {
            required_features |= crate::feature::QUALITY_MATCH;
        }
        ext.extend_from_slice(&encode_quality_table_ext(table));
    }
    let mut flags = FLAG_PLUS_NORMALIZED;
    if features & crate::feature::GLOBAL_REFERENCE != 0 {
        flags |= FLAG_GLOBAL_REFERENCE;
    }
    write_header_prefix(
        w,
        &HeaderPrefix {
            seq_order: params.seq_order,
            binning: binning_tag(params.quality_binning),
            flags,
            group_size,
            platform,
            required_features,
        },
        &ext,
    )
}

/// Absolute on-disk location of one coded stream (names, sequence, or quality)
/// within a block, recorded in the footer index so a remote client can fetch and
/// verify a single stream without reading the whole block.
///
/// `offset` is the absolute byte offset of the stream's *coded* bytes (past the
/// block frame head, the three content digests, `n_reads`, and this stream's length
/// prefix); `len` is that coded length; `crc` is CRC-32C of exactly those `len`
/// bytes. The block's content digests cover the *decoded* streams and so cannot be
/// checked on a projected fetch of *coded* bytes — this per-stream CRC is the
/// substitute that keeps a single-stream read verifiable.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct StreamLoc {
    pub(crate) offset: u64,
    pub(crate) len: u32,
    pub(crate) crc: u32,
}

/// Bytes the grouped layout adds to the footer, between the row groups and
/// `total_reads`: `[4 "FQXO"][8 off][4 len][4 crc]`, locating the read-order frame's
/// contents. Besides letting an index reader fetch the order, it makes the footer a
/// size that builds without [`crate::feature::GROUPED`] refuse, which matters to
/// [`Index::from_suffix`]: it never sees the header. The magic tells it apart from the
/// tag an encrypted footer carries.
pub(crate) const FOOTER_ORDER_BYTES: usize = 20;
const FOOTER_ORDER_MAGIC: [u8; 4] = *b"FQXO";

/// What the shared-reference layout adds to the footer, in the same place and for the
/// same two reasons: `[4 "FQXS"][4 frame count]`, then for each reference frame
/// `[8 offset][8 length][4 crc][1 kind]`.
const FOOTER_FRAMES_MAGIC: [u8; 4] = *b"FQXS";
const FOOTER_FRAMES_HEAD: usize = 8;
pub(crate) const FOOTER_FRAME_BYTES: usize = 21;

/// Where one reference frame is ([`crate::feature::SHARED_REFERENCE`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FrameLoc {
    /// Absolute offset of the frame's marker.
    pub(crate) offset: u64,
    /// Length and CRC-32C of its payload.
    pub(crate) len: u64,
    pub(crate) crc: u32,
    /// Its [`FrameKind`], as stored.
    pub(crate) kind: u8,
}

/// Bytes an archive with a quality table adds to the footer, in the same place and
/// for the same two reasons: `[4 "FQXQ"][8 off][4 len][4 crc]`, locating the table
/// bytes of the first frame. The second copy's are `len + 8` bytes further on.
pub(crate) const FOOTER_TABLE_BYTES: usize = 20;
pub(crate) const FOOTER_TABLE_MAGIC: [u8; 4] = *b"FQXQ";

/// Per-group footer bytes: `[8 off][4 read_count]` plus a `[8 off][4 len][4 crc]`
/// triple for each of the three streams (names, sequence, quality).
pub(crate) const FOOTER_GROUP_BYTES: usize = 12 + 3 * 16;

/// Row-group index accumulated as blocks are written, serialized into the v1
/// footer. `offset` tracks the current byte position from the start of the file,
/// so each entry records where its row group's frame marker begins. `streams` is
/// parallel to `entries`: `streams[i]` locates group `i`'s three coded streams.
pub(crate) struct FooterIndex {
    pub(crate) entries: Vec<(u64, u32)>,
    pub(crate) streams: Vec<[StreamLoc; 3]>,
    pub(crate) offset: u64,
    /// The read-order frame's contents, for the grouped layout.
    pub(crate) order: Option<StreamLoc>,
    /// The reference frames, for the shared-reference layout.
    pub(crate) frames: Option<Vec<FrameLoc>>,
    /// The first table frame's contents, for an archive with a quality table.
    pub(crate) quality_table: Option<StreamLoc>,
}

impl FooterIndex {
    /// Like [`FooterIndex::new`] but with the first block at an explicit offset —
    /// used by the shared-reference plain layout (issue #168), where a whole-file
    /// reference frame sits between the header and the first block, so block
    /// offsets recorded in the footer must start past it.
    pub(crate) fn new_at(offset: u64) -> Self {
        FooterIndex {
            entries: Vec::new(),
            streams: Vec::new(),
            offset,
            order: None,
            frames: None,
            quality_table: None,
        }
    }
}

/// Close the block region and append the footer + EOF trailer, returning the
/// number of bytes written (terminator + footer + trailer).
///
/// A zero-length block terminates the region so a streaming, non-seekable
/// decoder stops before the footer; seekable readers ([`inspect`], random
/// access) instead seek to the footer via the trailer's back-pointer. The footer
/// carries two checksums: `whole_file_crc` (the running CRC of every byte written
/// so far, read from the [`CrcWriter`] tee) and `footer_crc` (over the footer
/// body itself), so a reader can both trust the index and detect archive-wide
/// corruption.
///
/// `cipher` is `Some` for an encrypted archive: an extra 16-byte
/// [`fqxv_crypt::ArchiveCipher::mac_footer`] tag is appended between
/// `whole_file_crc` and `footer_crc`, authenticating the whole footer body
/// (including the read/block counts) — this is what lets a reader with the
/// passphrase detect a tail-truncation attack that drops only the trailing
/// blocks behind a forged terminator+footer (position-bound block AAD alone
/// catches only *interior* reordering/truncation; see `docs/design/encryption.md`).
/// A copy of `header`, the bytes at the start of the archive, and `metadata`, if any, go
/// between the terminator and the footer.
/// `footer_crc` covers the tag too, so the tag's own bytes stay bit-rot-protected
/// exactly like the rest of the body.
pub(crate) fn write_footer<W: Write>(
    w: &mut CrcWriter<W>,
    index: &FooterIndex,
    total_reads: u64,
    header: &[u8],
    metadata: Option<&MetadataSource>,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<u64> {
    // Zero-length terminator block — a full frame (marker + `len == 0`) so the
    // scan-based recovery treats it like any other boundary. Fed through the tee.
    w.write_all(&BLOCK_MAGIC)?;
    w.write_all(&0u64.to_le_bytes())?;
    // Past the terminator, where only a reader that looks for them will see them.
    let header_copy = header_copy_section(header);
    w.write_all(&header_copy)?;
    let metadata = metadata_section(metadata, cipher)?;
    w.write_all(&metadata)?;
    let before_footer = (BLOCK_MAGIC.len() + 8 + header_copy.len() + metadata.len()) as u64;
    let footer_offset = index.offset + before_footer;

    if index
        .frames
        .as_ref()
        .is_some_and(|f| u32::try_from(f.len()).is_err())
    {
        return Err(Error::Malformed("too many reference frames"));
    }
    let mut body = footer_body(
        &index.entries,
        &index.streams,
        index.order,
        index.frames.as_deref(),
        index.quality_table,
        total_reads,
    );
    // Feed the body-so-far through the tee; the tee's CRC is now the digest of
    // everything preceding the whole_file_crc field — exactly what it records.
    w.write_all(&body)?;
    let whole_file_crc = w.crc();
    body.extend_from_slice(&whole_file_crc.to_le_bytes());
    let footer_tag = cipher.map(|c| c.mac_footer(&body));
    if let Some(tag) = &footer_tag {
        body.extend_from_slice(tag);
    }
    // footer_crc covers the footer body (and the tag, if present) up to but not
    // including itself.
    let footer_crc = crc32c(&body);
    w.write_all(&whole_file_crc.to_le_bytes())?;
    if let Some(tag) = &footer_tag {
        w.write_all(tag)?;
    }
    w.write_all(&footer_crc.to_le_bytes())?;

    w.write_all(&footer_offset.to_le_bytes())?;
    w.write_all(&FOOTER_MAGIC)?;
    // body = n_groups..whole_file_crc[..tag]; +CRC_LEN footer_crc.
    Ok(before_footer + body.len() as u64 + CRC_LEN as u64 + TRAILER_LEN as u64)
}

/// The footer from its start through `total_reads`.
fn footer_body(
    groups: &[(u64, u32)],
    streams: &[[StreamLoc; 3]],
    order: Option<StreamLoc>,
    frames: Option<&[FrameLoc]>,
    quality_table: Option<StreamLoc>,
    total_reads: u64,
) -> Vec<u8> {
    let mut body =
        Vec::with_capacity(4 + groups.len() * FOOTER_GROUP_BYTES + 8 + footer_crc_tail(true));
    body.extend_from_slice(&(groups.len() as u32).to_le_bytes());
    for (&(off, read_count), streams) in groups.iter().zip(streams) {
        body.extend_from_slice(&off.to_le_bytes());
        body.extend_from_slice(&read_count.to_le_bytes());
        for s in streams {
            body.extend_from_slice(&s.offset.to_le_bytes());
            body.extend_from_slice(&s.len.to_le_bytes());
            body.extend_from_slice(&s.crc.to_le_bytes());
        }
    }
    push_extra_locs(&mut body, order, frames, quality_table);
    body.extend_from_slice(&total_reads.to_le_bytes());
    body
}

/// The part of the footer that only the grouped layout, the shared-reference layout
/// and an archive with a quality table have. The table's comes first, and may stand
/// before the shared reference's or alone.
fn push_extra_locs(
    body: &mut Vec<u8>,
    order: Option<StreamLoc>,
    frames: Option<&[FrameLoc]>,
    quality_table: Option<StreamLoc>,
) {
    if let Some(t) = quality_table {
        body.extend_from_slice(&FOOTER_TABLE_MAGIC);
        body.extend_from_slice(&t.offset.to_le_bytes());
        body.extend_from_slice(&t.len.to_le_bytes());
        body.extend_from_slice(&t.crc.to_le_bytes());
    }
    if let Some(o) = order {
        body.extend_from_slice(&FOOTER_ORDER_MAGIC);
        body.extend_from_slice(&o.offset.to_le_bytes());
        body.extend_from_slice(&o.len.to_le_bytes());
        body.extend_from_slice(&o.crc.to_le_bytes());
    }
    if let Some(frames) = frames {
        body.extend_from_slice(&FOOTER_FRAMES_MAGIC);
        body.extend_from_slice(&(frames.len() as u32).to_le_bytes());
        for f in frames {
            body.extend_from_slice(&f.offset.to_le_bytes());
            body.extend_from_slice(&f.len.to_le_bytes());
            body.extend_from_slice(&f.crc.to_le_bytes());
            body.push(f.kind);
        }
    }
}

/// Write `[u32 len][u32 crc32c][bytes]`.
pub(crate) fn write_framed<W: Write>(w: &mut W, bytes: &[u8]) -> Result<()> {
    // The reorder layout frames have no raw-byte budget, so guard the u32 length
    // cast explicitly: a >4 GiB frame must error, not silently truncate.
    let len = u32::try_from(bytes.len())
        .map_err(|_| Error::Malformed("framed slice exceeds u32 length"))?;
    w.write_all(&len.to_le_bytes())?;
    w.write_all(&crc32c(bytes).to_le_bytes())?;
    w.write_all(bytes)?;
    Ok(())
}

/// Read the plain layout's whole-file reference frame if the header's
/// `FLAG_GLOBAL_REFERENCE` bit is set (issue #168). The frame is a single
/// [`write_framed`] slice immediately after the header, before the first block; a
/// reader positioned just past the header consumes it here and threads the decoded
/// [`fqxv_lroverlap::Reference`] into every block's sequence decode. Returns `None`
/// when the bit is clear (no frame is present). A corrupt frame fails closed.
///
/// `cipher` is `Some` for an encrypted archive (the frame carries real assembled
/// sequence, so it is sealed whenever [`crate::feature::ENCRYPTED`] is set); the
/// frame's bytes are opened before decoding.
pub(crate) fn read_reference_frame<R: Read>(
    r: &mut R,
    flags: u8,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Option<fqxv_lroverlap::Reference>> {
    if flags & FLAG_GLOBAL_REFERENCE == 0 {
        return Ok(None);
    }
    let bytes = read_framed(r, "plain-layout global reference")?;
    let bytes = match cipher {
        Some(c) => c.open_reference_frame(&bytes)?,
        None => bytes,
    };
    Ok(Some(fqxv_lroverlap::Reference::decode(&bytes)?))
}

/// Read a `[u32 len][u32 crc32c][bytes]` frame, guarding the length allocation and
/// verifying the CRC. `what` names the frame in any corruption error.
pub(crate) fn read_framed<R: Read>(r: &mut R, what: &str) -> Result<Vec<u8>> {
    let mut lb = [0u8; 4];
    r.read_exact(&mut lb)?;
    let len = u32::from_le_bytes(lb) as u64;
    // Cap the declared length like `read_block` does. `read_framed` drives every
    // section of the reorder decode path (flip bitmap, permutation, template,
    // global reference, per-block frames), all reached before any content check,
    // so an uncapped u32 `len` let a ~30-byte archive claim ~4 GB (#142).
    if len > MAX_BLOCK_PAYLOAD {
        return Err(Error::Malformed("framed slice length exceeds the maximum"));
    }
    let len = len as usize;
    let mut cb = [0u8; CRC_LEN];
    r.read_exact(&mut cb)?;
    let expected = u32::from_le_bytes(cb);
    // Read incrementally rather than `resize(len, 0)` + `read_exact`: a truncated
    // stream that claims the maximum length then allocates only what is actually
    // present, not the full claim zero-filled up front. `take` bounds the read so
    // the CRC still guards the payload, and a short read surfaces as `Truncated`.
    let mut buf = Vec::new();
    let got = r.by_ref().take(len as u64).read_to_end(&mut buf)?;
    if got != len {
        return Err(Error::Truncated);
    }
    if !crc_holds(crc32c(&buf), expected) {
        return Err(Error::Corrupt {
            what: what.to_string(),
        });
    }
    Ok(buf)
}

// --- header / block framing --------------------------------------------------

#[derive(Debug)]
pub(crate) struct Header {
    /// On-disk format major/minor. `major` always equals [`FORMAT_MAJOR`] for a
    /// readable archive (a differing major is refused); `minor` may be newer than
    /// this build's ([`FORMAT_MINOR`]) — additions within a major are tolerated.
    pub(crate) major: u8,
    pub(crate) minor: u8,
    /// Coarse capability word ([`crate::feature`]); every set bit is within
    /// [`crate::KNOWN_FEATURES`] for a readable archive (unknown bits are refused).
    pub(crate) required_features: u64,
    pub(crate) seq_order: u8,
    pub(crate) quality_binning: u8,
    pub(crate) flags: u8,
    pub(crate) group_size: u8,
    /// Sequencing platform tag ([`Platform::to_code`]) — its own byte, never
    /// packed into `flags` (see [`HEADER_PREFIX_LEN`]).
    pub(crate) platform: u8,
    /// Actual on-disk header length in bytes: prefix + extension region + CRC.
    /// Equals [`HEADER_LEN`] for a 1.0-written archive (empty extension region);
    /// larger if a later minor appended TLV records. Any seek/scan that starts at
    /// the block region must use this, not the [`HEADER_LEN`] constant.
    pub(crate) header_len: u64,
    /// Per-member slot labels from the [`EXT_TAG_MEMBER_LABELS`] record, one per
    /// interleaved member. Empty when the archive records none (every 1.0 archive,
    /// and any input whose slots weren't identifiable), in which case consumers
    /// fall back to positional naming.
    pub(crate) member_labels: Vec<String>,
    /// Passphrase-encryption parameters from the [`EXT_TAG_ENCRYPTION`] record,
    /// present iff [`crate::feature::ENCRYPTED`] is set (`read_header` refuses any
    /// archive where the two disagree).
    pub(crate) encryption: Option<EncryptionHeader>,
    /// The quality table's length and digest from the [`EXT_TAG_QUALITY_TABLE`]
    /// record, present iff [`crate::feature::STATIC_QUALITY`] is set (`read_header`
    /// refuses any archive where the two disagree). Its two frames follow the header.
    pub(crate) quality_table: Option<QualityTableHeader>,
    /// Whether there is a metadata section ([`EXT_TAG_METADATA`]) at the end.
    pub(crate) has_metadata: bool,
}

impl Header {
    /// Whether this is the grouped layout ([`crate::feature::GROUPED`]).
    pub(crate) fn is_grouped(&self) -> bool {
        self.required_features & crate::feature::GROUPED != 0
    }

    /// Whether reference frames sit between the blocks
    /// ([`crate::feature::SHARED_REFERENCE`]).
    pub(crate) fn is_shared(&self) -> bool {
        self.required_features & crate::feature::SHARED_REFERENCE != 0
    }

    /// Whether the spots are in another order than the original one, under other names
    /// ([`crate::feature::UNORDERED`]).
    pub(crate) fn is_unordered(&self) -> bool {
        self.required_features & crate::feature::UNORDERED != 0
    }

    /// Where the frames that follow the header end: the header's own length, plus
    /// the quality table's two frames if the archive has them.
    pub(crate) fn frames_end(&self) -> u64 {
        self.header_len + self.quality_table.map_or(0, |t| t.frames_len())
    }
}

pub(crate) fn read_header<R: Read>(r: &mut R) -> Result<Header> {
    let mut prefix = [0u8; HEADER_PREFIX_LEN];
    // A file too short to even hold the fixed header prefix (empty, a stray byte, a
    // badly truncated download) surfaces `read_exact`'s raw "failed to fill whole
    // buffer" otherwise — map it to the clear `Truncated` message the rest of the
    // decode path uses, keeping the corruption diagnostics consistent.
    r.read_exact(&mut prefix).map_err(|e| {
        if e.kind() == std::io::ErrorKind::UnexpectedEof {
            Error::Truncated
        } else {
            Error::Io(e)
        }
    })?;
    if prefix[..4] != MAGIC {
        return Err(Error::BadMagic);
    }
    let major = prefix[4];
    let minor = prefix[5];
    // Refuse a wire-incompatible major before anything else, so a genuinely
    // foreign or future-major file reports that (most useful) error rather than a
    // CRC mismatch. A newer minor within our major is tolerated — its additions
    // ride in the skippable extension region and per-block method bytes.
    if major != FORMAT_MAJOR {
        return Err(Error::UnsupportedVersion { major, minor });
    }
    let required_features = u64::from_le_bytes(prefix[6..14].try_into().unwrap());
    // A required capability this build doesn't have means the archive cannot be
    // decoded — refuse cleanly, naming the unknown bits, rather than mis-reading a
    // stream produced by a codec/mode we lack.
    let unknown = required_features & !KNOWN_FEATURES;
    if unknown != 0 {
        return Err(Error::UnsupportedFeature(unknown));
    }
    let ext_len = u16::from_le_bytes([prefix[19], prefix[20]]) as usize;

    // The extension region is bounded by a u16 so this can't over-allocate.
    let mut ext = vec![0u8; ext_len];
    r.read_exact(&mut ext)?;
    let mut crcb = [0u8; CRC_LEN];
    r.read_exact(&mut crcb)?;

    // Verify the header CRC (over prefix + extension) only after magic/version/
    // features, so those errors win over a CRC mismatch. Within a compatible
    // header a flipped field byte is caught here before it can silently change
    // decode (group size, flags, the lossy binning tag, a feature bit).
    let mut covered = Vec::with_capacity(HEADER_PREFIX_LEN + ext.len());
    covered.extend_from_slice(&prefix);
    covered.extend_from_slice(&ext);
    if !crc_holds(crc32c(&covered), u32::from_le_bytes(crcb)) {
        return Err(Error::Corrupt {
            what: "header".to_string(),
        });
    }
    // Now that the CRC has ruled out bit-rot, an unknown flag bit is a deliberate
    // signal from a newer writer rather than a flipped byte — refuse it, since
    // every flag we do know changes how the archive is read (see `KNOWN_FLAGS`).
    let unknown_flags = prefix[16] & !KNOWN_FLAGS;
    if unknown_flags != 0 {
        return Err(Error::UnsupportedFlags(unknown_flags));
    }
    // Walk the TLV records: an unknown *critical* tag is fatal; unknown
    // non-critical tags are skipped. Known tags are decoded here.
    let group_size = prefix[17].max(1);
    let extensions = check_header_extensions(&ext, group_size)?;

    // The feature bit is the capability gate (an old reader refuses it above,
    // before the CRC or extension region are even parsed on that build); this
    // tag is the accompanying metadata. A well-formed archive from this scheme
    // always sets both together, so disagreement is a structural error, not
    // something to silently tolerate (e.g. a build that forgot to set the bit,
    // or a hand-edited/fuzzed header).
    if (required_features & crate::feature::ENCRYPTED != 0) != extensions.encryption.is_some() {
        return Err(Error::Malformed(
            "encryption feature bit and header extension disagree",
        ));
    }

    // Grouping is defined only for the plain single-end layout, encrypted or not. A
    // writer that combines it with anything else is newer than this build.
    let any_names = crate::feature::COMPACT_NAMES | crate::feature::NAME_UNITS;
    let beside_grouping = crate::feature::QUALITY_CTXMIX
        | crate::feature::SEQUENCE_GRAPH
        | crate::feature::ENCRYPTED
        | crate::feature::CODED_LENS
        | any_names;
    if required_features & crate::feature::GROUPED != 0
        && (required_features & !beside_grouping != crate::feature::GROUPED
            || prefix[16] != FLAG_PLUS_NORMALIZED
            || group_size != 1)
    {
        return Err(Error::UnsupportedFeature(required_features));
    }
    // Likewise a shared reference, for spots of up to four reads, encrypted or not, with
    // or without a quality table, with names in any form, and with its spots in their
    // order or not.
    let beside_shared = crate::feature::ENCRYPTED
        | crate::feature::STATIC_QUALITY
        | any_names
        | crate::feature::UNORDERED
        | crate::feature::QUALITY_MATCH
        | crate::feature::READ_TAILS
        | crate::feature::CODED_LENS;
    if required_features & crate::feature::SHARED_REFERENCE != 0
        && (required_features & !beside_shared != crate::feature::SHARED_REFERENCE
            || prefix[16] != FLAG_PLUS_NORMALIZED
            || usize::from(group_size) > fqxv_shortref::MAX_GROUP)
    {
        return Err(Error::UnsupportedFeature(required_features));
    }

    let within_shared = crate::feature::UNORDERED | crate::feature::READ_TAILS;
    if required_features & within_shared != 0
        && required_features & crate::feature::SHARED_REFERENCE == 0
    {
        return Err(Error::UnsupportedFeature(required_features));
    }

    // Matches are to the shared reference, and what is coded beside them is coded from the
    // table.
    let matching = crate::feature::SHARED_REFERENCE | crate::feature::STATIC_QUALITY;
    if required_features & crate::feature::QUALITY_MATCH != 0
        && required_features & matching != matching
    {
        return Err(Error::UnsupportedFeature(required_features));
    }

    // As for encryption: the bit is the gate and the record is what it needs.
    let has_table = required_features & crate::feature::STATIC_QUALITY != 0;
    if has_table != extensions.quality_table.is_some() {
        return Err(Error::Malformed(
            "static-quality feature bit and header extension disagree",
        ));
    }
    // A quality table is defined for one or two reads per spot, without grouping or a
    // long-read reference. The clustered layout may have its own reference beside it,
    // and the plain one encryption, and either the short-read shared reference or
    // blocks of long reads in quality mode 7. A writer that combines the table with
    // anything else is newer than this build. Names may be in any form.
    if has_table {
        let any_form = any_names | crate::feature::CODED_LENS;
        let others = required_features & !(crate::feature::STATIC_QUALITY | any_form);
        let layout_ok = if prefix[16] & FLAG_GLOBAL_REORDER != 0 {
            others & !crate::feature::GLOBAL_REFERENCE == 0
        } else {
            let beside_table = crate::feature::QUALITY_CTXMIX
                | crate::feature::SEQUENCE_GRAPH
                | crate::feature::ENCRYPTED
                | crate::feature::SHARED_REFERENCE
                | crate::feature::UNORDERED
                | crate::feature::QUALITY_MATCH
                | crate::feature::READ_TAILS;
            others & !beside_table == 0 && prefix[16] == FLAG_PLUS_NORMALIZED
        };
        if !layout_ok || usize::from(group_size) > MAX_STATIC_GROUP {
            return Err(Error::UnsupportedFeature(required_features));
        }
    }

    Ok(Header {
        major,
        minor,
        required_features,
        seq_order: prefix[14],
        quality_binning: prefix[15],
        flags: prefix[16],
        group_size,
        platform: prefix[18],
        header_len: (HEADER_PREFIX_LEN + ext_len + CRC_LEN) as u64,
        member_labels: extensions.member_labels,
        encryption: extensions.encryption,
        quality_table: extensions.quality_table,
        has_metadata: extensions.has_metadata,
    })
}

/// Decode an [`EXT_TAG_MEMBER_LABELS`] payload. Returns no labels for any payload
/// that doesn't describe this archive — wrong count for the group size, a length
/// that overruns the record, an over-long label, or non-UTF-8. The labels are
/// descriptive only, so a malformed record degrades to positional naming instead
/// of failing a decode that would otherwise succeed; the header CRC has already
/// ruled out bit-rot by this point, so this is about forward compatibility with a
/// writer that encodes them differently, not corruption.
fn decode_member_labels(payload: &[u8], group_size: u8) -> Vec<String> {
    let Some((&count, mut rest)) = payload.split_first() else {
        return Vec::new();
    };
    if count as usize != group_size.max(1) as usize {
        return Vec::new();
    }
    let mut labels = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let Some((&len, tail)) = rest.split_first() else {
            return Vec::new();
        };
        let len = len as usize;
        if len == 0 || len > MAX_MEMBER_LABEL_LEN || len > tail.len() {
            return Vec::new();
        }
        match std::str::from_utf8(&tail[..len]) {
            Ok(s) => labels.push(s.to_string()),
            Err(_) => return Vec::new(),
        }
        rest = &tail[len..];
    }
    labels
}

/// Parsed contents of the header's TLV extension region: every tag this build
/// recognizes, decoded once so [`read_header`] doesn't re-walk the region per
/// field.
pub(crate) struct HeaderExtensions {
    pub(crate) member_labels: Vec<String>,
    pub(crate) encryption: Option<EncryptionHeader>,
    pub(crate) quality_table: Option<QualityTableHeader>,
    pub(crate) has_metadata: bool,
}

/// Walk the header extension region's `[1 tag][2 len][len bytes]` records,
/// decoding every tag this build recognizes. An unknown *critical* tag (high bit
/// set, [`EXT_CRITICAL_BIT`]) is refused, and an unknown non-critical tag is
/// skipped. A record that overruns the region is malformed.
fn check_header_extensions(mut ext: &[u8], group_size: u8) -> Result<HeaderExtensions> {
    let mut member_labels = Vec::new();
    let mut encryption = None;
    let mut quality_table = None;
    let mut has_metadata = false;
    while !ext.is_empty() {
        if ext.len() < 3 {
            return Err(Error::Malformed("truncated header extension record"));
        }
        let tag = ext[0];
        let len = u16::from_le_bytes([ext[1], ext[2]]) as usize;
        let end = 3 + len;
        if end > ext.len() {
            return Err(Error::Malformed("header extension record overruns region"));
        }
        if tag == EXT_TAG_MEMBER_LABELS {
            member_labels = decode_member_labels(&ext[3..end], group_size);
        } else if tag == EXT_TAG_ENCRYPTION {
            encryption = Some(decode_encryption_ext(&ext[3..end])?);
        } else if tag == EXT_TAG_QUALITY_TABLE {
            quality_table = Some(decode_quality_table_ext(&ext[3..end])?);
        } else if tag == EXT_TAG_METADATA {
            has_metadata = true;
        } else if tag & EXT_CRITICAL_BIT != 0 {
            return Err(Error::UnsupportedExtension(tag));
        }
        ext = &ext[end..];
    }
    Ok(HeaderExtensions {
        member_labels,
        encryption,
        quality_table,
        has_metadata,
    })
}

/// The footer index: per row group `(byte_offset, read_count)`, the total read
/// count, and the whole-archive CRC-32C, located via the EOF trailer's
/// back-pointer. Only the plain and per-block-reorder layouts carry a footer (the
/// globally-clustered layout is self-describing — see the module docs).
///
/// On-disk body (at `footer_offset`, i.e. just past the terminator):
/// `[4 n_groups] ([8 off][4 read_count] ([8 s_off][4 s_len][4 s_crc])×3)*
///  [8 total_reads] [4 whole_file_crc] [4 footer_crc]`.
/// Each row group records its block offset and read count, then a
/// `(offset, len, crc32c)` triple locating each of its three coded streams
/// (names, sequence, quality) for remote column projection. `footer_crc` covers
/// the body up to (not including) itself, so the index can be trusted without
/// rereading the whole archive; `whole_file_crc` covers every byte from the header
/// through `total_reads` and is checked only by the whole-archive verify/recover
/// path.
#[derive(Debug)]
pub(crate) struct Footer {
    /// `(byte offset of the row group's frame marker, its read count)`.
    pub(crate) groups: Vec<(u64, u32)>,
    /// Parallel to `groups`: `stream_locs[i]` locates group `i`'s three coded
    /// streams (names, sequence, quality) for single-stream projection.
    pub(crate) stream_locs: Vec<[StreamLoc; 3]>,
    /// The read-order frame's contents; present iff the layout is grouped.
    pub(crate) order: Option<StreamLoc>,
    /// The reference frames in file order; present iff the layout has them.
    pub(crate) frames: Option<Vec<FrameLoc>>,
    /// The first table frame's contents; present iff the archive has a quality table.
    pub(crate) quality_table: Option<StreamLoc>,
    pub(crate) total_reads: u64,
    /// CRC-32C of the archive from byte 0 through the `total_reads` field.
    pub(crate) whole_file_crc: u32,
    /// Where the footer starts, just past the metadata section if there is one.
    pub(crate) start: u64,
    /// Number of leading bytes that `whole_file_crc` covers (the offset of the
    /// `whole_file_crc` field itself), so a verifier can re-hash exactly that
    /// prefix.
    pub(crate) covered_len: u64,
    /// The footer-authentication tag ([`write_footer`]'s `cipher` parameter),
    /// present iff the archive is encrypted. Verify with
    /// [`fqxv_crypt::ArchiveCipher::verify_footer`] against [`Footer::body_bytes`]
    /// — checking it (which needs the passphrase) proves both that the
    /// passphrase is right and that no block was dropped from the archive's
    /// tail; skipping it (no passphrase supplied) still leaves every other
    /// check in this struct intact.
    pub(crate) footer_tag: Option<[u8; fqxv_crypt::TAG_LEN]>,
}

impl Footer {
    /// Where row group `i` starts, and where it must have ended: at the next one, or the
    /// footer.
    pub(crate) fn block_bounds(&self, i: usize) -> (u64, u64) {
        let end = self.groups.get(i + 1).map_or(self.start, |g| g.0);
        (self.groups[i].0, end)
    }

    /// Reconstruct the exact footer-body bytes [`write_footer`] fed to
    /// [`fqxv_crypt::ArchiveCipher::mac_footer`] (`n_groups .. whole_file_crc`,
    /// inclusive) from this struct's already-parsed fields, for
    /// [`fqxv_crypt::ArchiveCipher::verify_footer`]. Byte-identical to the
    /// original: both come from [`footer_body`], and [`parse_footer_body`] parses
    /// exactly this shape.
    pub(crate) fn body_bytes(&self) -> Vec<u8> {
        let mut body = footer_body(
            &self.groups,
            &self.stream_locs,
            self.order,
            self.frames.as_deref(),
            self.quality_table,
            self.total_reads,
        );
        body.extend_from_slice(&self.whole_file_crc.to_le_bytes());
        body
    }
}

/// Bytes appended to the footer body after `total_reads`: `[4 whole_file_crc]
/// [4 footer_crc]`.
pub(crate) const FOOTER_CRC_TAIL: usize = 8;

/// [`FOOTER_CRC_TAIL`], widened by the 16-byte [`fqxv_crypt::TAG_LEN`]
/// footer-authentication tag when `encrypted` — see [`write_footer`].
pub(crate) fn footer_crc_tail(encrypted: bool) -> usize {
    FOOTER_CRC_TAIL + if encrypted { fqxv_crypt::TAG_LEN } else { 0 }
}

/// Where the footer starts, from the trailer of an archive of `file_len` bytes.
pub(crate) fn parse_trailer(trailer: &[u8], file_len: u64, encrypted: bool) -> Result<u64> {
    if trailer[8..] != FOOTER_MAGIC {
        return Err(Error::Malformed("missing footer trailer magic"));
    }
    let footer_offset = u64::from_le_bytes(trailer[..8].try_into().unwrap());
    // Body must hold at least n_groups(4) + total_reads(8) + the crc tail.
    if footer_offset < HEADER_LEN as u64
        // Subtracted, not added: the offset is any 64-bit value the file holds.
        || (file_len - TRAILER_LEN as u64)
            .checked_sub(footer_offset)
            .is_none_or(|room| room < 4 + 8 + footer_crc_tail(encrypted) as u64)
    {
        return Err(Error::Malformed("footer offset out of range"));
    }
    Ok(footer_offset)
}

/// Read the footer by seeking to the EOF trailer and following its back-pointer,
/// then verify the footer's own CRC before trusting any offset in it. `header` says
/// which shape to expect: encryption widens the tail ([`footer_crc_tail`]) and
/// grouping adds [`FOOTER_ORDER_BYTES`].
pub(crate) fn read_footer<R: Read + Seek>(r: &mut R, header: &Header) -> Result<Footer> {
    let encrypted = header.encryption.is_some();
    let end = r.seek(SeekFrom::End(0))?;
    if end < (HEADER_LEN + TRAILER_LEN) as u64 {
        return Err(Error::Truncated);
    }
    let mut trailer = [0u8; TRAILER_LEN];
    r.seek(SeekFrom::End(-(TRAILER_LEN as i64)))?;
    r.read_exact(&mut trailer)?;
    let footer_offset = parse_trailer(&trailer, end, encrypted)?;
    let body_end = end - TRAILER_LEN as u64;
    // Read the whole footer body in one shot, then parse and CRC-check it from
    // memory — cheaper and simpler than incremental reads, and lets the CRC guard
    // the index before any offset is dereferenced.
    let body_len = (body_end - footer_offset) as usize;
    let mut body = Vec::new();
    body.try_reserve_exact(body_len)
        .map_err(|_| Error::Malformed("footer too large to allocate"))?;
    body.resize(body_len, 0);
    r.seek(SeekFrom::Start(footer_offset))?;
    r.read_exact(&mut body)?;
    let footer = parse_footer_body(&body, footer_offset, encrypted)?;
    if footer.order.is_some() != header.is_grouped() {
        return Err(Error::Malformed(
            "footer and header disagree about read grouping",
        ));
    }
    if footer.frames.is_some() != header.is_shared() {
        return Err(Error::Malformed(
            "footer and header disagree about the shared reference",
        ));
    }
    // The header says where the table frames are; the footer must say the same.
    let table_at = |t: &QualityTableHeader| (header.header_len + TABLE_FRAME_HEAD as u64, t.len);
    if footer.quality_table.map(|t| (t.offset, t.len))
        != header.quality_table.as_ref().map(table_at)
    {
        return Err(Error::Malformed(
            "footer and header disagree about the quality table",
        ));
    }
    Ok(footer)
}

/// Parse and CRC-check a footer body already in memory. `body` is the bytes from
/// `footer_offset` up to (not including) the EOF trailer — the `[4 n_groups] …
/// [8 total_reads] [4 whole_file_crc] [4 footer_crc]` region. Shared by
/// `read_footer` (seek-based) and the IO-free suffix parser in `random_access`,
/// so both apply exactly the same validation before any offset is trusted.
pub(crate) fn parse_footer_body(
    body: &[u8],
    footer_offset: u64,
    encrypted: bool,
) -> Result<Footer> {
    let body_len = body.len();
    if body_len < 4 + 8 + footer_crc_tail(encrypted) {
        return Err(Error::Malformed("footer body too short"));
    }
    let (covered, footer_crc_bytes) = body.split_at(body_len - CRC_LEN);
    let footer_crc = u32::from_le_bytes(footer_crc_bytes.try_into().unwrap());
    if !crc_holds(crc32c(covered), footer_crc) {
        return Err(Error::Corrupt {
            what: "footer".to_string(),
        });
    }
    // Split off the trailing footer-authentication tag (present iff `encrypted`)
    // before walking the row groups — it sits between `whole_file_crc` and
    // `footer_crc`, covered by the CRC check above but not part of the row-group
    // stride below.
    let (covered, footer_tag) = if encrypted {
        let (rest, tag_bytes) = covered.split_at(covered.len() - fqxv_crypt::TAG_LEN);
        (rest, Some(tag_bytes.try_into().unwrap()))
    } else {
        (covered, None)
    };

    let mut c = Cursor::new(covered);
    let n_groups = c.u32()? as usize;
    // `covered` = [4 n_groups][FOOTER_GROUP_BYTES*n_groups][8 total_reads][4
    // whole_file_crc]. Require that length *exactly*, not merely that it is large
    // enough: the per-group record size is a compile-time constant carried nowhere
    // on disk, so a footer whose real stride differs — a newer writer that added a
    // fourth per-group stream, say — would otherwise CRC-check fine and then be
    // walked at the wrong stride, yielding offsets that can pass the range checks
    // below and be reported as fact. An exact size turns that into one honest error
    // here instead of a plausible-looking wrong index. It also bounds the
    // allocation independently of the CRC.
    //
    // Consequence, and it is deliberate: the footer cannot grow within format
    // major 1. Any change to its shape must set a `required_features` bit so an
    // older reader refuses at the header, long before it seeks here.
    // The other shapes, of the grouped layout, of the shared-reference layout and of an
    // archive with a quality table, with the shared reference or without, each have one.
    let expected = 4 + FOOTER_GROUP_BYTES * n_groups + 8 + CRC_LEN;
    let at_extra = 4 + FOOTER_GROUP_BYTES * n_groups;
    let extra = covered.len().saturating_sub(expected);
    let extra = covered.get(at_extra..at_extra + extra).unwrap_or(&[]);
    // What each part takes, if it is there. The table's comes before the frame list.
    let tabled = extra.len() >= FOOTER_TABLE_BYTES && extra.starts_with(&FOOTER_TABLE_MAGIC);
    let table_len = if tabled { FOOTER_TABLE_BYTES } else { 0 };
    let grouped = extra.len() == FOOTER_ORDER_BYTES && extra.starts_with(&FOOTER_ORDER_MAGIC);
    let order_len = if grouped { FOOTER_ORDER_BYTES } else { 0 };
    let frames_len = extra[table_len..]
        .strip_prefix(&FOOTER_FRAMES_MAGIC)
        .and_then(|b| b.first_chunk())
        .map(|&n| FOOTER_FRAMES_HEAD + FOOTER_FRAME_BYTES * u32::from_le_bytes(n) as usize);
    let shared = frames_len.is_some();
    if covered.len() != expected + table_len + order_len + frames_len.unwrap_or(0) {
        return Err(Error::Malformed(
            "footer size does not match its row-group count",
        ));
    }
    let mut groups = Vec::with_capacity(n_groups);
    let mut stream_locs = Vec::with_capacity(n_groups);
    for _ in 0..n_groups {
        let off = u64::from_le_bytes(c.take(8)?.try_into().unwrap());
        let rc = u32::from_le_bytes(c.take(4)?.try_into().unwrap());
        if off < HEADER_LEN as u64 || off >= footer_offset {
            return Err(Error::Malformed("footer row-group offset out of range"));
        }
        // Blocks are listed as they were written. Else a small footer could have one
        // block decoded once for each time it is named.
        if groups.last().is_some_and(|&(before, _)| off <= before) {
            return Err(Error::Malformed("footer row groups out of order"));
        }
        let mut streams = [StreamLoc::default(); 3];
        for s in &mut streams {
            let s_off = u64::from_le_bytes(c.take(8)?.try_into().unwrap());
            let s_len = u32::from_le_bytes(c.take(4)?.try_into().unwrap());
            let s_crc = u32::from_le_bytes(c.take(4)?.try_into().unwrap());
            // A stream lives inside its block, which starts at `off` and ends
            // before the footer; reject an index that points a stream outside the
            // block region before any caller dereferences it over the wire.
            let end = s_off
                .checked_add(u64::from(s_len))
                .ok_or(Error::Malformed("footer stream offset overflow"))?;
            if s_off < off || end > footer_offset {
                return Err(Error::Malformed("footer stream location out of range"));
            }
            *s = StreamLoc {
                offset: s_off,
                len: s_len,
                crc: s_crc,
            };
        }
        groups.push((off, rc));
        stream_locs.push(streams);
    }
    let quality_table = if tabled {
        c.take(FOOTER_TABLE_MAGIC.len())?;
        let loc = StreamLoc {
            offset: c.u64()?,
            len: c.u32()?,
            crc: c.u32()?,
        };
        // Both copies lie between the header and the footer.
        let end = (u64::from(loc.len) * 2 + TABLE_FRAME_HEAD as u64).checked_add(loc.offset);
        if loc.offset < (HEADER_LEN + TABLE_FRAME_HEAD) as u64
            || loc.len as usize > MAX_STORED_TABLE
            || end.is_none_or(|e| e > footer_offset)
        {
            return Err(Error::Malformed(
                "footer quality-table location out of range",
            ));
        }
        Some(loc)
    } else {
        None
    };
    let order = if grouped {
        c.take(FOOTER_ORDER_MAGIC.len())?;
        let loc = StreamLoc {
            offset: c.u64()?,
            len: c.u32()?,
            crc: c.u32()?,
        };
        let end = loc.offset.checked_add(u64::from(loc.len));
        if loc.offset < HEADER_LEN as u64 || end.is_none_or(|e| e > footer_offset) {
            return Err(Error::Malformed("footer read-order location out of range"));
        }
        Some(loc)
    } else {
        None
    };
    let frames = if shared {
        c.take(FOOTER_FRAMES_MAGIC.len())?;
        let n = c.u32()? as usize;
        let mut frames = Vec::with_capacity(n);
        let mut frames_end = HEADER_LEN as u64;
        for _ in 0..n {
            let f = FrameLoc {
                offset: c.u64()?,
                len: c.u64()?,
                crc: c.u32()?,
                kind: c.u8()?,
            };
            let end = f
                .len
                .checked_add(FRAME_HEAD as u64)
                .and_then(|n| n.checked_add(f.offset))
                .filter(|&e| e <= footer_offset);
            // In file order, as the row groups are, and apart.
            let Some(end) = end.filter(|_| f.offset >= frames_end) else {
                return Err(Error::Malformed(
                    "footer reference-frame location out of range",
                ));
            };
            frames_end = end;
            frames.push(f);
        }
        Some(frames)
    } else {
        None
    };
    let total_reads = u64::from_le_bytes(c.take(8)?.try_into().unwrap());
    let whole_file_crc = c.u32()?;
    // whole_file_crc covers everything up to its own field: the archive prefix
    // plus the footer body through total_reads. Stripping the same tail
    // (whole_file_crc + tag, if any + footer_crc) lands at that field's start
    // regardless of whether a footer tag follows it.
    let covered_len = footer_offset + (body_len - footer_crc_tail(encrypted)) as u64;
    Ok(Footer {
        groups,
        stream_locs,
        order,
        frames,
        quality_table,
        start: footer_offset,
        total_reads,
        whole_file_crc,
        covered_len,
        footer_tag,
    })
}

/// Read a little-endian `u32` from `r`.
pub(crate) fn read_u32<R: Read>(r: &mut R) -> Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

/// Resolve the effective worker count: 0 means "all available cores", and any
/// explicit request is clamped to what physically exists so we never
/// over-subscribe.
pub(crate) fn resolve_threads(threads: usize) -> usize {
    let available = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    if threads == 0 {
        available
    } else {
        threads.min(available)
    }
    .max(1)
}

pub(crate) fn build_pool(threads: usize) -> Result<rayon::ThreadPool> {
    build_pool_within(threads, None)
}

/// [`build_pool`] for a caller that may have been given a memory budget
/// ([`Params::memory`], [`DecodeOptions::memory`]). The threads of the pool share the
/// memory there is for copies of quality models ([`Budget::copy_room`]).
pub(crate) fn build_pool_within(threads: usize, memory: Option<u64>) -> Result<rayon::ThreadPool> {
    let room = fqxv_fqzcomp::CopyRoom::new(Budget::new(memory).copy_room());
    rayon::ThreadPoolBuilder::new()
        .num_threads(resolve_threads(threads))
        .start_handler(move |_| std::sync::Arc::clone(&room).install())
        .build()
        .map_err(|e| Error::Io(io::Error::other(e.to_string())))
}

pub(crate) fn binning_tag(b: QualityBinning) -> u8 {
    match b {
        QualityBinning::Lossless => 0,
        QualityBinning::Bin8 => 1,
        QualityBinning::Bin4 => 2,
        QualityBinning::Bin2 => 3,
        QualityBinning::BinOnt => 4,
        QualityBinning::BinHifi => 5,
    }
}

/// Shared byte cursor specialized to this crate's [`Error`].
///
/// The container reads fixed-width little-endian fields and length-prefixed
/// slices; every out-of-bounds read maps to [`Error::Truncated`].
pub(crate) type Cursor<'a> = fqxv_bytes::Reader<'a, Error>;

impl fqxv_bytes::ReaderError for Error {
    fn truncated() -> Self {
        Error::Truncated
    }
    fn bad_varint() -> Self {
        Error::Truncated
    }
    fn oversized() -> Self {
        Error::Truncated
    }
}

#[cfg(test)]
mod header_tests {
    use super::*;
    use std::io::Cursor;

    /// Build a header with arbitrary major/minor/features/extension bytes and a
    /// correct trailing CRC — the low-level mirror of [`write_header_prefix`] used
    /// to forge headers a current encoder would never emit.
    fn forge(major: u8, minor: u8, features: u64, ext: &[u8]) -> Vec<u8> {
        let mut hdr = Vec::new();
        hdr.extend_from_slice(&MAGIC);
        hdr.push(major);
        hdr.push(minor);
        hdr.extend_from_slice(&features.to_le_bytes());
        hdr.push(3); // seq_order
        hdr.push(0); // binning
        hdr.push(FLAG_PLUS_NORMALIZED);
        hdr.push(2); // group_size
        hdr.push(1); // platform (Illumina)
        hdr.extend_from_slice(&(ext.len() as u16).to_le_bytes());
        hdr.extend_from_slice(ext);
        hdr.extend_from_slice(&crc32c(&hdr).to_le_bytes());
        hdr
    }

    #[test]
    fn roundtrips_current_version() {
        let mut buf = Vec::new();
        write_header_prefix(
            &mut buf,
            &HeaderPrefix {
                seq_order: 3,
                binning: 0,
                flags: FLAG_PLUS_NORMALIZED,
                group_size: 2,
                platform: Platform::Illumina,
                required_features: 0,
            },
            &[],
        )
        .unwrap();
        assert_eq!(buf.len(), HEADER_LEN, "an ext-empty header is HEADER_LEN");
        let h = read_header(&mut Cursor::new(&buf)).unwrap();
        assert_eq!((h.major, h.minor), (FORMAT_MAJOR, FORMAT_MINOR));
        assert_eq!(h.seq_order, 3);
        assert_eq!(h.group_size, 2);
        assert_eq!(h.platform, 1);
        assert_eq!(h.required_features, 0);
        assert_eq!(h.header_len, HEADER_LEN as u64);
    }

    #[test]
    fn refuses_foreign_major() {
        let buf = forge(FORMAT_MAJOR + 1, 0, 0, &[]);
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::UnsupportedVersion { major, .. }) if major == FORMAT_MAJOR + 1
        ));
    }

    #[test]
    fn tolerates_newer_minor() {
        // A newer minor within our major must read: additions are additive.
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR + 7, 0, &[]);
        let h = read_header(&mut Cursor::new(&buf)).unwrap();
        assert_eq!(h.minor, FORMAT_MINOR + 7);
    }

    #[test]
    fn refuses_unknown_required_feature() {
        let unknown = 1u64 << 40; // outside KNOWN_FEATURES
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, unknown, &[]);
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::UnsupportedFeature(bits)) if bits == unknown
        ));
    }

    #[test]
    fn skips_unknown_noncritical_extension() {
        // tag 0x7f (critical bit clear, not a tag this build knows) — stands in for
        // a later minor's field. Must be a tag we do NOT define, or this would be
        // testing the decode path instead of the skip path.
        let ext = [0x7f, 0x02, 0x00, 0xaa, 0xbb];
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, 0, &ext);
        let h = read_header(&mut Cursor::new(&buf)).unwrap();
        // Block region starts past the extension region, not at the const.
        assert_eq!(
            h.header_len,
            (HEADER_PREFIX_LEN + ext.len() + CRC_LEN) as u64
        );
    }

    #[test]
    fn reads_member_labels_from_the_extension_region() {
        let ext = encode_member_labels(&["2".to_string(), "4".to_string()], 2);
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, 0, &ext);
        let h = read_header(&mut Cursor::new(&buf)).unwrap();
        assert_eq!(h.member_labels, vec!["2", "4"]);
        assert_eq!(
            h.header_len,
            (HEADER_PREFIX_LEN + ext.len() + CRC_LEN) as u64
        );
    }

    /// A malformed label payload degrades to "no labels" and still decodes. The
    /// record is descriptive, so it must never be the reason a readable archive is
    /// refused — the header CRC has already ruled out bit-rot by this point.
    #[test]
    fn malformed_member_labels_degrade_to_none() {
        for payload in [
            vec![9u8, 1, b'a'],          // count disagrees with group_size 2
            vec![2u8, 40, b'a'],         // label length overruns the record
            vec![2u8, 1, 0xff, 1, b'b'], // not UTF-8
        ] {
            let mut ext = vec![EXT_TAG_MEMBER_LABELS];
            ext.extend_from_slice(&(payload.len() as u16).to_le_bytes());
            ext.extend_from_slice(&payload);
            let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, 0, &ext);
            let h = read_header(&mut Cursor::new(&buf)).expect("still decodes");
            assert!(h.member_labels.is_empty(), "payload={payload:?}");
        }
    }

    #[test]
    fn refuses_unknown_critical_extension() {
        // 0xff: critical bit set, but not a tag this build defines (0x81 is
        // EXT_TAG_ENCRYPTION, 0x82 EXT_TAG_QUALITY_TABLE) — stands in for a later
        // minor's critical field.
        let ext = [EXT_CRITICAL_BIT | 0x7f, 0x00, 0x00];
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, 0, &ext);
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::UnsupportedExtension(tag)) if tag == EXT_CRITICAL_BIT | 0x7f
        ));
    }

    #[test]
    fn catches_flipped_header_byte() {
        let mut buf = forge(FORMAT_MAJOR, FORMAT_MINOR, 0, &[]);
        buf[16] ^= 0xff; // flip the flags byte; CRC no longer matches
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::Corrupt { .. })
        ));
    }

    // #142: a framed length is attacker-controlled and drives the whole reorder
    // decode path. It must be capped and read incrementally, so a tiny truncated
    // frame claiming a huge length errors without allocating the claim.
    #[test]
    fn read_framed_rejects_over_cap_length() {
        let mut buf = Vec::new();
        buf.extend_from_slice(&u32::MAX.to_le_bytes()); // len ~4 GB > MAX_BLOCK_PAYLOAD
        buf.extend_from_slice(&0u32.to_le_bytes()); // crc placeholder
        // No payload. Must reject on the length cap, not resize(4 GB).
        assert!(matches!(
            read_framed(&mut Cursor::new(&buf), "frame"),
            Err(Error::Malformed(_))
        ));
    }

    #[test]
    fn read_framed_truncated_body_is_truncated_not_alloc() {
        // Largest allowed length, but the body is short: `Truncated`, and only the
        // bytes actually present are read (no full-claim zero-fill).
        let mut buf = Vec::new();
        buf.extend_from_slice(&(MAX_BLOCK_PAYLOAD as u32).to_le_bytes());
        buf.extend_from_slice(&0u32.to_le_bytes());
        buf.extend_from_slice(b"only a few bytes");
        assert!(matches!(
            read_framed(&mut Cursor::new(&buf), "frame"),
            Err(Error::Truncated)
        ));
    }

    #[test]
    fn read_framed_roundtrips_a_valid_frame() {
        let payload = b"a legitimate framed payload";
        let mut buf = Vec::new();
        write_framed(&mut buf, payload).unwrap();
        let got = read_framed(&mut Cursor::new(&buf), "frame").unwrap();
        assert_eq!(got, payload);
    }

    fn sample_encryption_header() -> EncryptionHeader {
        EncryptionHeader {
            salt: [7u8; fqxv_crypt::SALT_LEN],
            nonce_id: [9u8; fqxv_crypt::NONCE_ID_LEN],
            kdf: fqxv_crypt::KdfParams::DEFAULT,
        }
    }

    #[test]
    fn encrypted_header_roundtrips() {
        let enc = sample_encryption_header();
        let ext = encode_encryption_ext(&enc);
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, crate::feature::ENCRYPTED, &ext);
        let h = read_header(&mut Cursor::new(&buf)).unwrap();
        let got = h.encryption.expect("encryption extension must be parsed");
        assert_eq!(got.salt, enc.salt);
        assert_eq!(got.nonce_id, enc.nonce_id);
        assert_eq!(got.kdf.m_cost_kib, enc.kdf.m_cost_kib);
        assert_eq!(got.kdf.t_cost, enc.kdf.t_cost);
        assert_eq!(got.kdf.p_cost, enc.kdf.p_cost);
    }

    #[test]
    fn refuses_unrecognized_crypt_version() {
        let mut ext = encode_encryption_ext(&sample_encryption_header());
        // Byte 3 is the payload's leading crypt_version field (tag[1] + len[2]
        // precede it) — corrupt it to a value this build doesn't implement.
        ext[3] = 0xEE;
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, crate::feature::ENCRYPTED, &ext);
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::UnsupportedEncryptionVersion(0xEE))
        ));
    }

    #[test]
    fn refuses_encryption_feature_bit_without_extension() {
        // Feature bit set, but no 0x81 extension record present.
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, crate::feature::ENCRYPTED, &[]);
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::Malformed(_))
        ));
    }

    #[test]
    fn refuses_encryption_extension_without_feature_bit() {
        // 0x81 extension present, but the feature bit is clear.
        let ext = encode_encryption_ext(&sample_encryption_header());
        let buf = forge(FORMAT_MAJOR, FORMAT_MINOR, 0, &ext);
        assert!(matches!(
            read_header(&mut Cursor::new(&buf)),
            Err(Error::Malformed(_))
        ));
    }
}
