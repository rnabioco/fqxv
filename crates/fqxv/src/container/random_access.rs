//! Remote / parallel random access: an IO-free row-group index and per-stream
//! decoders for column projection over an `.fqxv` archive.
//!
//! The container is already Parquet-shaped for this: blocks are independently
//! decodable and individually CRC'd, and the footer row-group index plus the EOF
//! trailer back-pointer let a client fetch the tail, parse the index, and issue
//! parallel range requests for exactly the blocks — or, since v3, the individual
//! streams — it wants. This module exposes that surface without any IO of its own,
//! so a caller drives fetching however it likes (a local `File`, `object_store`,
//! async HTTP, …):
//!
//! - [`Index`] parses the footer, either by seeking a reader ([`Index::read`]) or
//!   from a fetched suffix buffer ([`Index::from_suffix`]).
//! - [`Index::byte_ranges`] turns `(groups, stream)` into the exact byte ranges to
//!   `GET`, and [`Index::verify_stream`] checks a fetched stream against its CRC.
//! - [`decode_names`] / [`decode_sequence`] / [`decode_quality`] decode a single
//!   fetched stream; [`decode_block_contents`] decodes a whole fetched block
//!   payload.
//! - [`SequenceReader`] decodes sequence that needs the archive's shared reference
//!   ([`Index::needs_reference`]).
//!
//! Only the plain layout carries this index. The globally-clustered reorder
//! layout is self-describing and has no footer, so [`Index::read`] rejects it
//! (its streams are mutually dependent and cannot be projected).

use super::*;
use std::ops::Range;

/// One of the three per-read streams every block splits into. Their on-disk order
/// within a block payload is names, then sequence, then quality.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Stream {
    /// Read names and descriptions (fqxv-tokenizer). Typically <1% of the archive,
    /// so a client that only needs read IDs can fetch ~100× less than the whole.
    Names,
    /// Sequence bases (fqxv-seq) — the stream a k-mer screen or classifier wants.
    Sequence,
    /// Quality scores (fqxv-fqzcomp).
    Quality,
}

impl Stream {
    /// The three streams in on-disk order.
    pub const ALL: [Stream; 3] = [Stream::Names, Stream::Sequence, Stream::Quality];

    fn idx(self) -> usize {
        match self {
            Stream::Names => 0,
            Stream::Sequence => 1,
            Stream::Quality => 2,
        }
    }
}

/// On-disk location of one row group and its three coded streams.
#[derive(Debug, Clone, Copy)]
pub struct GroupLoc {
    /// Absolute byte offset of the block's frame marker (the start of
    /// `[4 BLOCK_MAGIC][8 len][4 crc][payload]`).
    pub block_offset: u64,
    /// Reads in this group.
    pub read_count: u32,
    streams: [StreamLoc; 3],
}

impl GroupLoc {
    /// Byte range of one coded stream's bytes within the archive — what to `GET`.
    pub fn stream_range(&self, stream: Stream) -> Range<u64> {
        let s = self.streams[stream.idx()];
        s.offset..s.offset + u64::from(s.len)
    }

    /// CRC-32C of one coded stream, for verifying a fetched projection.
    pub fn stream_crc(&self, stream: Stream) -> u32 {
        self.streams[stream.idx()].crc
    }
}

/// A parsed footer row-group index: enough to issue range requests for specific
/// blocks or streams and verify what comes back, with no decoding.
#[derive(Debug, Clone)]
pub struct Index {
    groups: Vec<GroupLoc>,
    order: Option<StreamLoc>,
    /// The frames of a shared reference.
    frames: Option<Vec<FrameLoc>>,
    quality_table: Option<StreamLoc>,
    /// The header's group size. `None` from [`Index::from_suffix`], which reads
    /// the archive's tail and never sees the header.
    reads_per_spot: Option<u8>,
    total_reads: u64,
    whole_file_crc: u32,
}

/// Result of [`Index::from_suffix`]: either the parsed index, or a request for a
/// longer tail. A client fetches a modest suffix (say `Range: bytes=-65536`),
/// calls `from_suffix`, and on [`SuffixParse::NeedAtLeast`] refetches that many
/// trailing bytes — at most one extra round trip, since the second length is
/// exact.
#[derive(Debug, Clone)]
pub enum SuffixParse {
    /// The suffix reached the footer; here is the parsed index.
    Parsed(Index),
    /// The suffix was too short. Refetch at least this many trailing bytes
    /// (`Range: bytes=-N`) and call [`Index::from_suffix`] again.
    NeedAtLeast(u64),
}

impl Index {
    /// Minimum trailing bytes that could contain the footer trailer. A first
    /// suffix fetch should be at least this large; bigger (e.g. 64 KiB) usually
    /// captures the whole footer in one round trip.
    pub const MIN_SUFFIX: usize = TRAILER_LEN;

    /// Parse the index by seeking the reader to its footer (via the EOF trailer's
    /// back-pointer) and validating the footer CRC. Works on any seekable source —
    /// a local `File`, or an in-memory `Cursor` over a fully-fetched archive.
    ///
    /// Returns [`Error::Malformed`] for the footer-less globally-clustered reorder
    /// layout, whose streams cannot be projected, and
    /// [`Error::EncryptedArchiveNotSupported`] for an encrypted archive: whole-block
    /// encryption means a single stream can't be decrypted without its whole
    /// block, so the footer's per-stream offsets (all three pointing at the same
    /// ciphertext, see `block::write_block`) would be actively misleading to
    /// expose as a projection. Decode the whole archive with a passphrase instead.
    pub fn read<R: Read + Seek>(mut reader: R) -> Result<Index> {
        let header = read_header(&mut reader)?;
        if header.flags & FLAG_GLOBAL_REORDER != 0 {
            return Err(Error::Malformed(
                "reorder layout has no row-group index; random access is unsupported",
            ));
        }
        if header.encryption.is_some() {
            return Err(Error::EncryptedArchiveNotSupported);
        }
        let mut index = Index::from_footer(read_footer(&mut reader, &header)?)?;
        index.reads_per_spot = Some(header.group_size);
        Ok(index)
    }

    /// Parse the index from a buffer holding the archive's *tail*, IO-free.
    ///
    /// `suffix` must be the final `suffix.len()` bytes of the archive (i.e.
    /// `archive[file_len - suffix.len() .. file_len]`) — the body of a
    /// `Range: bytes=-N` request — and `file_len` the archive's total size. If the
    /// suffix does not reach back to the footer start, returns
    /// [`SuffixParse::NeedAtLeast`] with the exact tail length to refetch.
    ///
    /// Returns [`Error::EncryptedArchiveNotSupported`] for an encrypted archive, as
    /// [`Index::read`] does. This never reads the header, so it tells one by its footer:
    /// the CRC holds and the footer has a known shape once the 16-byte authentication
    /// tag of an encrypted archive is taken out.
    pub fn from_suffix(suffix: &[u8], file_len: u64) -> Result<SuffixParse> {
        if suffix.len() as u64 > file_len {
            return Err(Error::Malformed("suffix longer than the archive"));
        }
        if suffix.len() < TRAILER_LEN {
            return Ok(SuffixParse::NeedAtLeast(TRAILER_LEN as u64));
        }
        let trailer = &suffix[suffix.len() - TRAILER_LEN..];
        let footer_offset = parse_trailer(trailer, file_len, false)?;
        let body_end = file_len - TRAILER_LEN as u64;
        // Bytes of the archive this suffix covers begin at this absolute offset.
        let suffix_start = file_len - suffix.len() as u64;
        if footer_offset < suffix_start {
            // Need the tail to reach back to (and include) the footer body.
            return Ok(SuffixParse::NeedAtLeast(file_len - footer_offset));
        }
        let start = (footer_offset - suffix_start) as usize;
        let end = (body_end - suffix_start) as usize;
        let body = &suffix[start..end];
        let footer = parse_footer_body(body, footer_offset, false).map_err(|e| {
            if matches!(e, Error::Malformed(_))
                && parse_footer_body(body, footer_offset, true).is_ok()
            {
                Error::EncryptedArchiveNotSupported
            } else {
                e
            }
        })?;
        Ok(SuffixParse::Parsed(Index::from_footer(footer)?))
    }

    fn from_footer(footer: Footer) -> Result<Index> {
        let groups = footer
            .groups
            .iter()
            .zip(&footer.stream_locs)
            .map(|(&(block_offset, read_count), &streams)| GroupLoc {
                block_offset,
                read_count,
                streams,
            })
            .collect();
        Ok(Index {
            groups,
            order: footer.order,
            frames: footer.frames,
            quality_table: footer.quality_table,
            reads_per_spot: None,
            total_reads: footer.total_reads,
            whole_file_crc: footer.whole_file_crc,
        })
    }

    /// Where the read order is stored, for an archive whose row groups hold
    /// overlapping reads instead of consecutive ones (long reads, by the CLI's default).
    /// Fetch it, check it with [`Index::verify_read_order`] and pass it to
    /// [`decode_read_order`]. `None` means the reads are in original order as they
    /// stand, group after group.
    pub fn read_order_range(&self) -> Option<Range<u64>> {
        self.order.map(|o| o.offset..o.offset + u64::from(o.len))
    }

    /// Verify the bytes fetched for [`Index::read_order_range`].
    pub fn verify_read_order(&self, coded: &[u8]) -> Result<()> {
        if self.order.is_some_and(|o| !crc_holds(crc32c(coded), o.crc)) {
            return Err(Error::Corrupt {
                what: "read order".to_string(),
            });
        }
        Ok(())
    }

    /// Whether sequence is coded against a reference that the archive stores between its
    /// row groups ([`crate::feature::SHARED_REFERENCE`]). It takes a [`SequenceReader`] to
    /// decode then. Names and quality are read as in any other archive, and quality that
    /// [needs the sequence](quality_needs_sequence) takes what that reader returns.
    pub fn needs_reference(&self) -> bool {
        self.frames.is_some()
    }

    pub(crate) fn frames(&self) -> &[FrameLoc] {
        self.frames.as_deref().unwrap_or(&[])
    }

    /// Where the two copies of the quality table are, for an archive whose quality
    /// streams may be coded from one ([`quality_needs_table`]). Fetch the first and
    /// read it with [`Index::decode_quality_table`], and fall back to the second if
    /// that fails. `None` means the archive has no table and no such stream.
    pub fn quality_table_ranges(&self) -> Option<[Range<u64>; 2]> {
        self.quality_table.map(|t| {
            let second = t.offset + u64::from(t.len) + TABLE_FRAME_HEAD as u64;
            [
                t.offset..t.offset + u64::from(t.len),
                second..second + u64::from(t.len),
            ]
        })
    }

    /// Verify the bytes fetched for either of [`Index::quality_table_ranges`]. An
    /// archive without a table has no such bytes, so there it is an error.
    pub fn verify_quality_table(&self, bytes: &[u8]) -> Result<()> {
        let table = self
            .quality_table
            .ok_or(Error::Malformed("the archive has no quality table"))?;
        if !crc_holds(crc32c(bytes), table.crc) {
            return Err(Error::Corrupt {
                what: "quality table".to_string(),
            });
        }
        Ok(())
    }

    /// Read the quality table from the bytes fetched for either of
    /// [`Index::quality_table_ranges`], after checking them as
    /// [`Index::verify_quality_table`] does.
    ///
    /// The table remembers the archive's reads per spot, and a quality stream that
    /// names another number is then refused ([`decode_quality_with_table`]). An index
    /// from [`Index::from_suffix`] has not seen the header, which is where that
    /// number is: there the stream's own byte is taken, under the CRC-32C that
    /// [`Index::verify_stream`] checks.
    pub fn decode_quality_table(&self, bytes: &[u8]) -> Result<QualityTable> {
        self.verify_quality_table(bytes)?;
        let table = QualityTable::from_bytes(bytes)?;
        Ok(match self.reads_per_spot {
            Some(group) => table.for_group(group),
            None => table,
        })
    }

    /// The row groups, in archive order.
    pub fn groups(&self) -> &[GroupLoc] {
        &self.groups
    }

    /// Total reads across every group.
    pub fn total_reads(&self) -> u64 {
        self.total_reads
    }

    /// The archive's stored whole-file CRC-32C (a stable on-disk fingerprint).
    pub fn whole_file_crc(&self) -> u32 {
        self.whole_file_crc
    }

    /// Byte ranges to fetch for `stream` across the given row groups, in the order
    /// requested — one `GET` per range, then [`Index::verify_stream`] and a
    /// `decode_*` on each. Errors if any index is out of range.
    pub fn byte_ranges(&self, groups: &[usize], stream: Stream) -> Result<Vec<Range<u64>>> {
        groups
            .iter()
            .map(|&g| {
                self.groups
                    .get(g)
                    .map(|loc| loc.stream_range(stream))
                    .ok_or(Error::Malformed("row-group index out of range"))
            })
            .collect()
    }

    /// Verify a fetched coded stream against the index's CRC-32C, erroring if it
    /// was corrupted in transit or storage. Call before decoding a projection —
    /// the block's joint content digest cannot cover a single fetched stream, so
    /// this is the integrity check for projected reads.
    pub fn verify_stream(&self, group: usize, stream: Stream, coded: &[u8]) -> Result<()> {
        let loc = self
            .groups
            .get(group)
            .ok_or(Error::Malformed("row-group index out of range"))?;
        if !crc_holds(crc32c(coded), loc.stream_crc(stream)) {
            return Err(Error::Corrupt {
                what: format!("row group {group} {stream:?} stream"),
            });
        }
        Ok(())
    }
}

/// Decode a projected **names** stream into per-read name/description bytes. Verify
/// it against [`Index::verify_stream`] first.
pub fn decode_names(coded: &[u8]) -> Result<Vec<Vec<u8>>> {
    Ok(fqxv_tokenizer::decode(coded)?)
}

/// Decode a projected **sequence** stream into `(per-read lengths, concatenated
/// bases)`. Slice read `i` out with the lengths' running sum. The stream carries
/// a leading codec-method byte (order-k or long-read overlap).
pub fn decode_sequence(coded: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
    // Projection has no access to the archive's whole-file reference frame, so a
    // shared-reference sequence stream (issue #168) cannot be decoded stand-alone
    // and fails closed here (`Error::Malformed`). Order-k and self-contained
    // overlap streams project as before.
    super::block::decode_sequence_stream(coded, None)
}

/// Decode a projected **quality** stream into `(per-read lengths, concatenated
/// quality)`. The lengths match the sequence stream's.
///
/// Long-read archives condition quality on the sequence, so their quality streams
/// cannot be projected alone, and neither can a stream that stores no read lengths —
/// [`quality_needs_sequence`] reports both, and [`decode_quality_with_lens`] decodes
/// them given the block's decoded sequence. This
/// function errors cleanly (never panics) on such a stream.
pub fn decode_quality(coded: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
    refuse_static(coded)?;
    refuse_elsewhere(coded)?;
    Ok(decode_block_quality(coded, &[], None)?)
}

/// A stream that stores no read lengths says so, instead of failing as damaged.
fn refuse_elsewhere(coded: &[u8]) -> Result<()> {
    if fqxv_fqzcomp::lens_elsewhere(coded) {
        return Err(Error::Malformed(
            "this quality stream stores no read lengths; decode it with \
             decode_quality_with_lens",
        ));
    }
    Ok(())
}

/// A stream coded from the quality table says so, instead of failing as some
/// unknown version of the adaptive coder's stream.
fn refuse_static(coded: &[u8]) -> Result<()> {
    if is_static(coded) {
        return Err(Error::Malformed(
            "this quality stream is coded from the archive's quality table; \
             decode it with decode_quality_with_table",
        ));
    }
    Ok(())
}

/// Whether a projected quality stream takes its block's decoded sequence, for its
/// bases or for its read lengths, and so must be decoded with
/// [`decode_quality_with_lens`] rather than [`decode_quality`].
pub fn quality_needs_sequence(coded: &[u8]) -> bool {
    is_static(coded) || fqxv_fqzcomp::needs_sequence(coded)
}

/// Whether a projected quality stream was coded from the archive's quality table
/// ([`crate::feature::STATIC_QUALITY`]) and so must be decoded with
/// [`decode_quality_with_table`]. Such a stream also reports
/// [`quality_needs_sequence`].
pub fn quality_needs_table(coded: &[u8]) -> bool {
    is_static(coded)
}

/// Whether a projected quality stream was coded beside where the reads match the archive's
/// shared reference ([`crate::feature::QUALITY_MATCH`]). Only a [`crate::SequenceReader`]
/// can decode it. Such a stream also reports [`quality_needs_table`].
pub fn quality_needs_matches(coded: &[u8]) -> bool {
    is_matched(coded)
}

/// Decode a projected **quality** stream given the archive's quality table and the
/// block's decoded sequence stream: `lens` and `seq` as [`decode_sequence`] returns
/// them. Takes any quality stream; only one that [`quality_needs_table`] uses the
/// table. One coded from another table than `table` is an error, and so is one whose
/// reads-per-spot byte is not the archive's ([`Index::decode_quality_table`]). One that
/// [`quality_needs_matches`] is refused.
pub fn decode_quality_with_table(
    coded: &[u8],
    lens: &[u32],
    seq: &[u8],
    table: &QualityTable,
) -> Result<(Vec<u32>, Vec<u8>)> {
    if is_matched(coded) {
        return Err(Error::Malformed(
            "this quality stream is coded beside matches to the shared reference; \
             decode it with SequenceReader::quality",
        ));
    }
    if is_static(coded) {
        return Ok((lens.to_vec(), decode_static(coded, Some(table), lens, seq)?));
    }
    Ok(decode_block_quality(coded, seq, Some(lens))?)
}

/// Decode a projected **quality** stream that was coded against its sequence
/// (see [`quality_needs_sequence`]), given the block's decoded bases (from
/// [`decode_sequence`], same order and per-read lengths). For a sequence-blind
/// stream `seq` is ignored, so this is always safe to call.
pub fn decode_quality_with_seq(coded: &[u8], seq: &[u8]) -> Result<(Vec<u32>, Vec<u8>)> {
    refuse_static(coded)?;
    refuse_elsewhere(coded)?;
    Ok(decode_block_quality(coded, seq, None)?)
}

/// [`decode_quality_with_seq`] given the read lengths of the sequence stream too
/// (`lens` and `seq` as [`decode_sequence`] returns them), which a stream that
/// stores none needs ([`crate::feature::CODED_LENS`]). Takes any quality stream
/// that does not [need the quality table](quality_needs_table).
pub fn decode_quality_with_lens(
    coded: &[u8],
    lens: &[u32],
    seq: &[u8],
) -> Result<(Vec<u32>, Vec<u8>)> {
    refuse_static(coded)?;
    Ok(decode_block_quality(coded, seq, Some(lens))?)
}

/// Decoded contents of one block: parallel per-read names and lengths, plus the
/// concatenated sequence and quality (slice each read out with the lengths).
#[derive(Debug, Clone)]
pub struct BlockContents {
    /// Per-read name/description bytes.
    pub names: Vec<Vec<u8>>,
    /// Per-read sequence (and quality) lengths.
    pub lengths: Vec<u32>,
    /// Concatenated sequence bases across the block.
    pub sequence: Vec<u8>,
    /// Concatenated quality scores across the block.
    pub quality: Vec<u8>,
}

/// Decode a whole fetched block **payload** — the bytes after the frame head
/// (`[4 BLOCK_MAGIC][8 len][4 crc]`), i.e. what remains once a fetched block frame
/// has been CRC-checked. Runs the same IO-free decoder and end-to-end content
/// digest check as streaming decompression, for a client that fetched an entire
/// block rather than one stream.
pub fn decode_block_contents(payload: &[u8]) -> Result<BlockContents> {
    decode_block_contents_with_table(payload, None)
}

/// [`decode_block_contents`] for an archive with a quality table
/// ([`Index::quality_table_ranges`]). Without the table, a block whose quality was
/// coded from it fails closed.
pub fn decode_block_contents_with_table(
    payload: &[u8],
    table: Option<&QualityTable>,
) -> Result<BlockContents> {
    // As with [`decode_sequence`], a shared-reference block (issue #168) needs the
    // archive's reference frame, which a projected block payload does not carry, so
    // it fails closed. Order-k / self-contained overlap blocks decode as before.
    Ok(decode_block_parts(payload, Shared::new(None, table))?.into())
}

impl From<BlockParts> for BlockContents {
    fn from((_n, names, lengths, sequence, quality): BlockParts) -> Self {
        BlockContents {
            names,
            lengths,
            sequence,
            quality,
        }
    }
}
