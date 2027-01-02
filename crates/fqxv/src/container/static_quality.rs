//! Static-table quality ([`crate::feature::STATIC_QUALITY`]): the archive's quality
//! table, its two frames, and the quality stream of a block coded from it.
//!
//! The table is fitted once, before the header is written, and every block's quality
//! is then coded twice: by `fqxv-fqzcomp` as always, and from the table. The smaller
//! stream is kept, so a block the table does not suit costs what it costs today, and
//! the table is only written when the first block's saving pays for it. An archive
//! made with [`Params::static_quality`] is therefore never larger than one made
//! without. `docs/design/static-quality.md` has the design and the measurements.
//!
//! The shared-reference writer has more to go on than the first block, because it holds
//! a whole chunk before it writes the header: see [`TableGate`].

use super::*;
use fqxv_qtable::{Reads, Table};
use fqxv_shortref::Matches;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;
use tracing::debug;

/// Nanoseconds the adaptive coder and the table coder have spent on blocks that
/// were coded both ways, summed over threads, and how many blocks that was. Only
/// for the `-vv` log line of [`log_quality_coders`]: nothing depends on them.
static CODER_NANOS: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];

/// Run `f`, adding the time it takes to `CODER_NANOS[slot]`.
fn timed<T>(slot: usize, f: impl FnOnce() -> T) -> T {
    let started = Instant::now();
    let out = f();
    CODER_NANOS[slot].fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
    out
}

/// Log, at debug level, what coding quality twice has cost since the last call.
pub(crate) fn log_quality_coders() {
    let [fqz, table, blocks] = [0, 1, 2].map(|i| CODER_NANOS[i].swap(0, Ordering::Relaxed));
    if blocks > 0 {
        debug!(
            blocks,
            adaptive_cpu_ms = fqz / 1_000_000,
            table_cpu_ms = table / 1_000_000,
            "quality coded both ways"
        );
    }
}

/// First byte of a quality stream coded from the archive's table. Every other
/// quality stream is `fqxv-fqzcomp`'s, which opens with its format version, 2.
pub(crate) const QUAL_METHOD_STATIC: u8 = 0x40;
/// First byte of one coded from the table beside where the reads match the shared
/// reference ([`crate::feature::QUALITY_MATCH`]). The rest is laid out the same.
pub(crate) const QUAL_METHOD_MATCHED: u8 = 0x41;
/// `[1 method][8 table digest][1 reads per spot]`, ahead of the coded qualities.
const STATIC_HEAD_LEN: usize = 1 + DIGEST_LEN + 1;
/// Marker at the head of each table frame.
pub(crate) const TABLE_MAGIC: [u8; 4] = *b"FQXT";
/// `[4 marker][4 CRC-32C]`, ahead of each copy of the table.
pub(crate) const TABLE_FRAME_HEAD: usize = TABLE_MAGIC.len() + CRC_LEN;
/// Copies of the table an archive stores, back to back.
pub(crate) const TABLE_COPIES: usize = 2;
/// Longest a table can be as stored: sealed ([`MAX_TABLE_BYTES`] otherwise).
pub(crate) const MAX_STORED_TABLE: usize = MAX_TABLE_BYTES + fqxv_crypt::TAG_LEN;
/// Longest a table's byte form can be: four values and every row stored.
pub(crate) const MAX_TABLE_BYTES: usize = 5 + fqxv_qtable::ROWS.div_ceil(8) + 3 * fqxv_qtable::ROWS;
/// Most reads per spot the coder takes. A wider archive keeps today's coder.
pub(crate) const MAX_STATIC_GROUP: usize = 2;
/// Spots of a buffered input the table is fitted to, evenly spaced through it. The
/// same number `Table::fit` takes from a block it is handed whole.
const SAMPLE_SPOTS: usize = 80_000;

/// The table an archive's qualities are coded from, as read from one of its frames.
/// Fetch a frame with [`Index::quality_table_ranges`] and read it with
/// [`Index::decode_quality_table`].
#[derive(Clone)]
pub struct QualityTable {
    table: Table,
    /// The table as stored: its byte form, of which a table has only one, or that
    /// sealed in an encrypted archive.
    bytes: Vec<u8>,
    /// xxh3-64 of the byte form, never of the sealed one: what every block coded from
    /// the table names. The header names the stored bytes instead
    /// ([`QualityTable::stored_digest`]), so that it can be checked without the
    /// passphrase and tells nothing about the table.
    digest: u64,
    /// Reads per spot of the archive the table belongs to, where that is known: a
    /// stream coded from the table must name the same number. It is the header's
    /// group size, so only a table read through an [`Index`] that was parsed from
    /// the archive's tail alone, which never saw the header, lacks it.
    group: Option<u8>,
    /// Whether it was fitted by [`fit_matched`]. Only a writer knows: a stream says for
    /// itself how it was coded.
    matched: bool,
}

impl std::fmt::Debug for QualityTable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("QualityTable")
            .field("values", &self.table.values())
            .field("bytes", &self.bytes.len())
            .field("digest", &format_args!("{:016x}", self.digest))
            .field("reads_per_spot", &self.group)
            .finish()
    }
}

impl QualityTable {
    fn new(table: Table) -> Self {
        let bytes = table.to_bytes();
        let digest = xxhash_rust::xxh3::xxh3_64(&bytes);
        QualityTable {
            table,
            bytes,
            digest,
            group: None,
            matched: false,
        }
    }

    /// The same table, for an archive of `group` reads per spot.
    pub(crate) fn for_group(mut self, group: u8) -> Self {
        self.group = Some(group);
        self
    }

    /// The same table as an encrypted archive stores it.
    pub(crate) fn sealed(mut self, cipher: &fqxv_crypt::ArchiveCipher) -> Self {
        self.bytes = cipher.seal_quality_table(&self.table.to_bytes());
        self
    }

    /// Read a table from its byte form.
    pub(crate) fn from_bytes(bytes: &[u8]) -> Result<Self> {
        Ok(QualityTable {
            table: Table::from_bytes(bytes)?,
            bytes: bytes.to_vec(),
            digest: xxhash_rust::xxh3::xxh3_64(bytes),
            group: None,
            matched: false,
        })
    }

    /// Whether the table is for [`Self::encode_matched`].
    pub(crate) fn is_matched(&self) -> bool {
        self.matched
    }

    /// The table as stored.
    pub(crate) fn bytes(&self) -> &[u8] {
        &self.bytes
    }

    /// What ties the header to the stored bytes.
    pub(crate) fn stored_digest(&self) -> u64 {
        xxhash_rust::xxh3::xxh3_64(&self.bytes)
    }

    /// Bytes both frames take in an archive.
    pub(crate) fn frames_len(&self) -> usize {
        TABLE_COPIES * (TABLE_FRAME_HEAD + self.bytes.len())
    }

    /// Everything the table adds to a plain-layout archive: the frames, the header
    /// record and its copy, and the footer entry.
    pub(crate) fn overhead(&self) -> usize {
        self.frames_len() + 2 * QUALITY_TABLE_EXT_BYTES + FOOTER_TABLE_BYTES
    }

    /// What it adds to a clustered-layout archive, which has no footer.
    pub(crate) fn overhead_clustered(&self) -> usize {
        self.frames_len() + QUALITY_TABLE_EXT_BYTES
    }

    /// Write both frames.
    pub(crate) fn write_frames<W: Write>(&self, w: &mut W) -> Result<()> {
        let crc = crc32c(&self.bytes).to_le_bytes();
        for _ in 0..TABLE_COPIES {
            w.write_all(&TABLE_MAGIC)?;
            w.write_all(&crc)?;
            w.write_all(&self.bytes)?;
        }
        Ok(())
    }

    /// The footer's entry for frames that start at `offset`.
    pub(crate) fn loc(&self, offset: u64) -> StreamLoc {
        StreamLoc {
            offset: offset + TABLE_FRAME_HEAD as u64,
            len: self.bytes.len() as u32,
            crc: crc32c(&self.bytes),
        }
    }

    /// Code a block's qualities from the table: `quals` after binning, with the
    /// bases and lengths of the same reads. `None` if the block holds a quality the
    /// table has no role for, or is not whole spots of `group` reads.
    pub(crate) fn encode(
        &self,
        lens: &[u32],
        bases: &[u8],
        quals: &[u8],
        group: usize,
    ) -> Result<Option<Vec<u8>>> {
        self.encode_any(lens, bases, quals, group, None)
    }

    /// [`Self::encode`] beside where the reads match the shared reference, for a table from
    /// [`fit_matched`]: `bases` are [masked](mask), and `classes` is
    /// [`Matches::classes`].
    pub(crate) fn encode_matched(
        &self,
        lens: &[u32],
        bases: &[u8],
        quals: &[u8],
        group: usize,
        classes: &[u8],
    ) -> Result<Option<Vec<u8>>> {
        self.encode_any(lens, bases, quals, group, Some(classes))
    }

    fn encode_any(
        &self,
        lens: &[u32],
        bases: &[u8],
        quals: &[u8],
        group: usize,
        classes: Option<&[u8]>,
    ) -> Result<Option<Vec<u8>>> {
        debug_assert_eq!(self.matched, classes.is_some());
        if !lens.len().is_multiple_of(group) {
            return Ok(None);
        }
        let reads = Reads {
            quals,
            bases,
            lens,
            group,
        };
        let coded = match classes {
            Some(c) => fqxv_qtable::encode_classed(&self.table, &reads, c),
            None => fqxv_qtable::encode(&self.table, &reads),
        };
        let coded = match coded {
            Ok(c) => c,
            Err(fqxv_qtable::Error::UnknownValue(_)) => return Ok(None),
            Err(e) => return Err(e.into()),
        };
        let mut out = Vec::with_capacity(STATIC_HEAD_LEN + coded.len());
        out.push(match classes {
            Some(_) => QUAL_METHOD_MATCHED,
            None => QUAL_METHOD_STATIC,
        });
        out.extend_from_slice(&self.digest.to_le_bytes());
        out.push(group as u8);
        out.extend_from_slice(&coded);
        Ok(Some(out))
    }
}

/// Whether a quality stream was coded from the archive's table, and so needs it, the
/// block's read lengths and its bases to decode.
pub(crate) fn is_static(coded: &[u8]) -> bool {
    matches!(
        coded.first(),
        Some(&(QUAL_METHOD_STATIC | QUAL_METHOD_MATCHED))
    )
}

/// Whether it was also coded beside where the reads match the shared reference, and so
/// needs that too ([`decode_beside`]).
pub(crate) fn is_matched(coded: &[u8]) -> bool {
    coded.first() == Some(&QUAL_METHOD_MATCHED)
}

/// Put N for the bases that are not the reference's, which is how a table fitted by
/// [`fit_matched`] sees them. Returns what they were.
pub(crate) fn mask(bases: &mut [u8], matches: &Matches) -> Vec<u8> {
    let own = matches.mismatches.iter().map(|&p| {
        let b = bases.get_mut(p as usize);
        b.map_or(b'N', |b| std::mem::replace(b, b'N'))
    });
    own.collect()
}

/// [`decode_static`] for a block whose sequence is coded against the shared reference.
/// `matches` says where its reads match it, and is only looked at if the stream
/// [needs it](is_matched). Leaves `bases` as they are.
pub(crate) fn decode_beside(
    coded: &[u8],
    table: Option<&QualityTable>,
    lens: &[u32],
    bases: &mut [u8],
    matches: &Matches,
) -> Result<Vec<u8>> {
    if !is_matched(coded) {
        return decode_static(coded, table, lens, bases);
    }
    let own = mask(bases, matches);
    let quals = decode_any(coded, table, lens, bases, Some(&matches.classes));
    for (&p, b) in matches.mismatches.iter().zip(own) {
        if let Some(to) = bases.get_mut(p as usize) {
            *to = b;
        }
    }
    quals
}

/// Decode a quality stream coded from `table` ([`is_static`]), given the lengths and
/// bases of the block's reads.
///
/// A block names the table it was coded from, so one decoded against any other table
/// is an error here, before a quality is produced. `table` is `None` when the archive
/// has no table: such a block cannot be decoded at all. The stream's reads-per-spot
/// byte has to be the archive's group size, which the table carries from the header.
///
/// If the stream is one that depends on matches, the sequence is taken to be stored
/// without the reference: no read is on it. [`decode_beside`] is for the others.
pub(crate) fn decode_static(
    coded: &[u8],
    table: Option<&QualityTable>,
    lens: &[u32],
    bases: &[u8],
) -> Result<Vec<u8>> {
    let off = is_matched(coded).then(|| Matches::none(lens.len()));
    decode_any(
        coded,
        table,
        lens,
        bases,
        off.as_ref().map(|m| &m.classes[..]),
    )
}

fn decode_any(
    coded: &[u8],
    table: Option<&QualityTable>,
    lens: &[u32],
    bases: &[u8],
    classes: Option<&[u8]>,
) -> Result<Vec<u8>> {
    let mut c = Cursor::new(coded);
    c.u8()?;
    if !is_static(coded) {
        return Err(Error::Malformed("not a static-table quality stream"));
    }
    let digest = c.u64()?;
    let group = usize::from(c.u8()?);
    let table = table.ok_or(Error::Malformed(
        "static-table quality block but no quality table in the archive",
    ))?;
    if digest != table.digest {
        return Err(Error::Corrupt {
            what: "block quality (coded from another quality table)".to_string(),
        });
    }
    if table.group.is_some_and(|g| usize::from(g) != group) {
        return Err(Error::Malformed(
            "static-table quality stream's reads per spot differ from the archive's",
        ));
    }
    let (table, coded) = (&table.table, c.rest());
    Ok(match classes {
        Some(c) => fqxv_qtable::decode_classed(table, coded, bases, lens, group, c),
        None => fqxv_qtable::decode(table, coded, bases, lens, group),
    }?)
}

/// The table's place in a header: its length and digest, both of the bytes as stored
/// ([`EXT_TAG_QUALITY_TABLE`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct QualityTableHeader {
    pub(crate) len: u32,
    pub(crate) digest: u64,
}

impl QualityTableHeader {
    /// Bytes the two frames take.
    pub(crate) fn frames_len(&self) -> u64 {
        (TABLE_COPIES * (TABLE_FRAME_HEAD + self.len as usize)) as u64
    }
}

/// Read the table frames that follow the header of an archive with
/// [`crate::feature::STATIC_QUALITY`], and return the table of the first intact copy.
/// `None` without the feature bit, where there are no frames.
///
/// A copy is intact when its marker, its CRC-32C and the header's digest all agree
/// with its bytes. Both copies are always read, so the
/// reader ends up past them whichever is used. With no intact copy the archive's
/// static-table quality cannot be decoded, and this is an error. `cipher` opens the
/// table of an encrypted archive.
pub(crate) fn read_quality_table<R: Read>(
    r: &mut R,
    header: &Header,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Option<QualityTable>> {
    let Some(h) = header.quality_table else {
        return Ok(None);
    };
    let (stored, _) = read_table_frames(r, &h)?;
    let stored = stored.ok_or(Error::Corrupt {
        what: "quality table (both copies)".to_string(),
    })?;
    let table = match cipher {
        Some(c) => QualityTable::from_bytes(&c.open_quality_table(&stored)?)?,
        None => QualityTable::from_bytes(&stored)?,
    };
    Ok(Some(table.for_group(header.group_size)))
}

/// Read both table frames: the contents of the first intact one, and how many are
/// intact.
fn read_table_frames<R: Read>(
    r: &mut R,
    h: &QualityTableHeader,
) -> Result<(Option<Vec<u8>>, usize)> {
    let mut frame = vec![0u8; TABLE_FRAME_HEAD + h.len as usize];
    let (mut table, mut intact) = (None, 0);
    for _ in 0..TABLE_COPIES {
        r.read_exact(&mut frame).map_err(|e| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                Error::Truncated
            } else {
                Error::Io(e)
            }
        })?;
        if let Some(t) = check_table_frame(&frame, h) {
            intact += 1;
            table.get_or_insert_with(|| t.to_vec());
        }
    }
    Ok((table, intact))
}

/// How many of an archive's table frames are intact, for `verify`: an archive that
/// decodes from its second copy is still a damaged one. `None` without a table.
pub(crate) fn intact_table_copies<R: Read + Seek>(
    r: &mut R,
    header: &Header,
) -> Result<Option<usize>> {
    let Some(h) = header.quality_table else {
        return Ok(None);
    };
    r.seek(SeekFrom::Start(header.header_len))?;
    Ok(Some(read_table_frames(r, &h)?.1))
}

/// The table in one frame, as stored, if the frame is intact: its marker, its CRC-32C
/// over the table's bytes, and the header's digest of them each have to hold.
pub(crate) fn check_table_frame<'a>(frame: &'a [u8], h: &QualityTableHeader) -> Option<&'a [u8]> {
    let (head, bytes) = frame.split_at(TABLE_FRAME_HEAD);
    let (magic, crc) = head.split_at(TABLE_MAGIC.len());
    let crc = u32::from_le_bytes(crc.try_into().expect("4 bytes"));
    if magic != TABLE_MAGIC || !crc_holds(crc32c(bytes), crc) {
        return None;
    }
    (xxhash_rust::xxh3::xxh3_64(bytes) == h.digest).then_some(bytes)
}

/// Whether `params` asks for static-table quality and the archive can carry it: it
/// is not combined with more than two reads per spot.
pub(crate) fn static_wanted(params: &Params, group: usize) -> bool {
    params.static_quality && (1..=MAX_STATIC_GROUP).contains(&group)
}

/// Fit a table to reads, which are whole spots of `group`. `None` if the coder does
/// not apply to them: long reads, or more than four quality values after binning.
/// Runs on the current `rayon` pool, and gives the same table at any thread count.
pub(crate) fn fit(
    lens: &[u32],
    bases: &[u8],
    quals: &[u8],
    group: usize,
    binning: QualityBinning,
) -> Result<Option<QualityTable>> {
    if lens.is_empty() || !lens.len().is_multiple_of(group) || is_long_read(lens) {
        return Ok(None);
    }
    let quals = apply_binning(quals, binning);
    let reads = Reads {
        quals: &quals,
        bases,
        lens,
        group,
    };
    match Table::fit(&reads) {
        Ok(table) => Ok(Some(QualityTable::new(table).for_group(group as u8))),
        Err(fqxv_qtable::Error::TooManyValues) => Ok(None),
        Err(e) => Err(e.into()),
    }
}

/// Fit a table to reads and where they match the shared reference. `bases` are
/// [masked](mask), `quals` binned, and `classes` is [`Matches::classes`]. Otherwise as
/// [`fit`].
pub(crate) fn fit_matched(
    lens: &[u32],
    bases: &[u8],
    quals: &[u8],
    group: usize,
    classes: &[u8],
) -> Result<Option<QualityTable>> {
    let reads = Reads {
        quals,
        bases,
        lens,
        group,
    };
    match Table::fit_classed(&reads, classes) {
        Ok(table) => Ok(Some(QualityTable {
            matched: true,
            ..QualityTable::new(table).for_group(group as u8)
        })),
        Err(fqxv_qtable::Error::TooManyValues) => Ok(None),
        Err(e) => Err(e.into()),
    }
}

/// Fit a table to a block: `Table::fit` takes an even sample of its spots. This is
/// what a streaming compressor has when the header is due, its first block.
pub(crate) fn fit_block(
    b: &RawBlock,
    group: usize,
    binning: QualityBinning,
) -> Result<Option<QualityTable>> {
    fit(&b.lens, &b.seq, &b.qual, group, binning)
}

/// Fit a table to an even sample of a whole buffered input of `n_reads` reads.
pub(crate) fn fit_buffered(
    source: &BlockSource<'_>,
    n_reads: usize,
    group: usize,
    binning: QualityBinning,
) -> Result<Option<QualityTable>> {
    let spots = n_reads / group;
    let take = SAMPLE_SPOTS.min(spots);
    let mut sample = RawBlock::default();
    for i in 0..take {
        // The spacing `Table::fit` uses, in 128 bits for the same reason.
        let spot = (i as u128 * spots as u128 / take as u128) as usize;
        let b = source.build(spot * group, (spot + 1) * group)?;
        sample.lens.extend_from_slice(&b.lens);
        sample.seq.extend_from_slice(&b.seq);
        sample.qual.extend_from_slice(&b.qual);
    }
    fit(&sample.lens, &sample.seq, &sample.qual, group, binning)
}

/// How a block builder codes its quality stream.
#[derive(Clone, Copy, Default)]
pub(crate) struct QualityPlan<'a> {
    /// The archive's table and its reads per spot, when it has a table.
    pub(crate) table: Option<(&'a QualityTable, usize)>,
    /// This block's quality stream, when it has been coded already.
    pub(crate) precoded: Option<&'a [u8]>,
    /// Whether the header announces quality mode 7
    /// ([`crate::feature::QUALITY_CTXMIX`]), which decides how the adaptive coder
    /// codes long reads.
    pub(crate) ctxmix: bool,
}

impl QualityPlan<'_> {
    /// The adaptive coder alone, as an archive without a quality table has it.
    pub(crate) fn adaptive(ctxmix: bool) -> Self {
        QualityPlan {
            ctxmix,
            ..QualityPlan::default()
        }
    }

    /// Code `b`'s quality: with `fqz`, today's coder, and from the table if there is
    /// one, keeping the smaller. A tie keeps today's.
    pub(crate) fn code(
        self,
        b: &RawBlock,
        binning: QualityBinning,
        fqz: impl FnOnce() -> std::result::Result<Vec<u8>, fqxv_fqzcomp::Error> + Send,
    ) -> Result<Vec<u8>> {
        if let Some(q) = self.precoded {
            return Ok(q.to_vec());
        }
        let Some((table, group)) = self.table else {
            return Ok(fqz()?);
        };
        CODER_NANOS[2].fetch_add(1, Ordering::Relaxed);
        let (fqz, coded) = rayon::join(
            || timed(0, fqz),
            || {
                timed(1, || {
                    code_static(table, &b.lens, &b.seq, &b.qual, group, binning)
                })
            },
        );
        let fqz = fqz?;
        Ok(match coded? {
            Some(c) => keep_smaller(c, fqz),
            None => fqz,
        })
    }
}

fn code_static(
    table: &QualityTable,
    lens: &[u32],
    bases: &[u8],
    quals: &[u8],
    group: usize,
    binning: QualityBinning,
) -> Result<Option<Vec<u8>>> {
    if is_long_read(lens) {
        return Ok(None);
    }
    table.encode(lens, bases, &apply_binning(quals, binning), group)
}

/// The quality stream of a short-read block from today's coder.
pub(crate) fn code_adaptive(
    lens: &[u32],
    quals: &[u8],
    binning: QualityBinning,
    coded_lens: Option<u8>,
) -> Result<Vec<u8>> {
    let coded = timed(0, || fqxv_fqzcomp::encode(lens, quals, binning))?;
    Ok(lens_left_out(coded, lens, coded_lens))
}

/// The quality stream of a block from the archive's table, if it has one.
pub(crate) fn code_from_table(
    table: &QualityTable,
    lens: &[u32],
    bases: &[u8],
    quals: &[u8],
    group: usize,
    binning: QualityBinning,
) -> Result<Option<Vec<u8>>> {
    CODER_NANOS[2].fetch_add(1, Ordering::Relaxed);
    timed(1, || code_static(table, lens, bases, quals, group, binning))
}

/// A block's quality stream, and today's coder's where that is not the same one.
#[derive(Default)]
pub(crate) struct EitherQuality {
    pub(crate) coded: Vec<u8>,
    /// Set if `coded` is from a table: what the block has without the table.
    pub(crate) adaptive: Option<Vec<u8>>,
    /// How long that is, also once it is gone.
    pub(crate) adaptive_len: usize,
    /// What the table gave where that is not smaller. A table that knows more may yet be
    /// ([`Recoder`]), and this is quicker to decode.
    pub(crate) passed_over: Option<Vec<u8>>,
}

/// How [`code_either`] codes a block.
#[derive(Clone, Copy)]
pub(crate) struct EitherWay<'a> {
    pub(crate) table: Option<&'a QualityTable>,
    /// Reads in a spot.
    pub(crate) group: usize,
    /// [`Params::coded_lens`], for the adaptive stream.
    pub(crate) coded_lens: Option<u8>,
    /// Both ways side by side. For few blocks: many keep every thread busy as it is, and
    /// then a thread that waits for one takes up another.
    pub(crate) at_once: bool,
}

impl EitherQuality {
    /// The smaller is the block's, and a tie keeps today's.
    pub(crate) fn new(adaptive: Vec<u8>, from_table: Option<Vec<u8>>) -> Self {
        match from_table {
            Some(coded) if coded.len() < adaptive.len() => EitherQuality {
                coded,
                adaptive_len: adaptive.len(),
                adaptive: Some(adaptive),
                passed_over: None,
            },
            passed_over => EitherQuality {
                adaptive_len: adaptive.len(),
                coded: adaptive,
                adaptive: None,
                passed_over,
            },
        }
    }
}

/// Code a block's quality with today's coder, and from the table if there is one.
pub(crate) fn code_either(
    b: &RawBlock,
    how: &EitherWay<'_>,
    binning: QualityBinning,
) -> Result<EitherQuality> {
    let adaptive = || code_adaptive(&b.lens, &b.qual, binning, how.coded_lens);
    let Some(table) = how.table else {
        return Ok(EitherQuality::new(adaptive()?, None));
    };
    let from_table = || code_from_table(table, &b.lens, &b.seq, &b.qual, how.group, binning);
    let (adaptive, coded) = match how.at_once {
        true => rayon::join(adaptive, from_table),
        false => (adaptive(), from_table()),
    };
    Ok(EitherQuality::new(adaptive?, coded?))
}

/// Decides whether a shared-reference archive gets its quality table: once the blocks of
/// the first chunk have together saved more than the table adds. The header is not due
/// before that chunk is complete, so unlike [`adopt_table`] this need not have the first
/// block pay for the table alone. Later blocks keep the smaller stream each, so the
/// archive is never larger than without the table.
///
/// Blocks pass through in file order, so the decision is the same on any number of
/// threads.
pub(crate) struct TableGate {
    /// What the table adds to the archive. `None` once there is nothing to decide.
    overhead: Option<u64>,
    saved: u64,
    /// Whether the table is in the archive, once that is certain.
    kept: bool,
}

impl TableGate {
    /// For `table`, which is to be sealed if `encrypted`.
    pub(crate) fn new(table: Option<&QualityTable>, encrypted: bool) -> Self {
        let seals = if encrypted {
            TABLE_COPIES * fqxv_crypt::TAG_LEN
        } else {
            0
        };
        TableGate {
            overhead: table.map(|t| (t.overhead() + seals) as u64),
            saved: 0,
            kept: false,
        }
    }

    /// Take the next block into account. It holds both streams only as long as either
    /// may be needed.
    pub(crate) fn pass(&mut self, q: &mut EitherQuality) {
        if let (Some(overhead), Some(adaptive)) = (self.overhead, &q.adaptive) {
            self.saved += (adaptive.len() - q.coded.len()) as u64;
            if self.saved > overhead {
                self.overhead = None;
                self.kept = true;
            }
        }
        if self.overhead.is_none() {
            self.settle(q);
        }
    }

    /// The first chunk is complete: whether the archive gets the table. Its
    /// blocks are to be [settled](Self::settle) then. If there is no table, they and any
    /// that pass later go back to today's coder.
    pub(crate) fn close(&mut self) -> bool {
        debug!(
            saved = self.saved,
            overhead = self.overhead,
            kept = self.kept,
            "quality table weighed against the first chunk"
        );
        self.overhead = None;
        self.kept
    }

    /// Settle a block that passed before the first chunk was complete.
    pub(crate) fn settle(&self, q: &mut EitherQuality) {
        if let Some(adaptive) = q.adaptive.take()
            && !self.kept
        {
            q.coded = adaptive;
        }
    }
}

/// What [`adopt_table`] decided, and the first block's quality stream, which it had
/// to code to decide.
pub(crate) struct FirstQuality {
    /// The table, if the archive gets one.
    pub(crate) table: Option<QualityTable>,
    /// The first block's quality: coded from the table if the archive gets it, and
    /// today's stream if not, so that neither is coded a second time.
    pub(crate) coded: Vec<u8>,
}

/// Decide whether an archive whose first block is `first` gets `table`: only if that
/// block's quality coded from it is smaller than `fqz`'s stream by more than the
/// table adds to the archive. `None` if there was no table to decide on, and nothing
/// was coded.
///
/// Later blocks keep the smaller stream each, so with the table paid for by the
/// first block the archive cannot come out larger than it would without.
pub(crate) fn adopt_table(
    table: Option<QualityTable>,
    first: &RawBlock,
    group: usize,
    binning: QualityBinning,
    fqz: impl FnOnce() -> std::result::Result<Vec<u8>, fqxv_fqzcomp::Error> + Send,
) -> Result<Option<FirstQuality>> {
    let Some(table) = table else {
        return Ok(None);
    };
    CODER_NANOS[2].fetch_add(1, Ordering::Relaxed);
    let (fqz, coded) = rayon::join(
        || timed(0, fqz),
        || {
            timed(1, || {
                code_static(&table, &first.lens, &first.seq, &first.qual, group, binning)
            })
        },
    );
    let (fqz, coded) = (fqz?, coded?);
    let from_table = coded.as_ref().map_or(0, Vec::len);
    let adopted = coded.filter(|c| adopt_over(c.len(), table.overhead(), fqz.len()));
    debug!(
        adaptive = fqz.len(),
        table = from_table,
        overhead = table.overhead(),
        adopted = adopted.is_some(),
        "first block's quality, both ways"
    );
    Ok(Some(match adopted {
        Some(coded) => FirstQuality {
            table: Some(table),
            coded,
        },
        None => FirstQuality {
            table: None,
            coded: fqz,
        },
    }))
}

/// Fit a table to an even sample of the buffered reads the clustered layout holds.
pub(crate) fn fit_all(
    all: &RawBlock,
    offs: &[usize],
    group: usize,
    binning: QualityBinning,
) -> Result<Option<QualityTable>> {
    let source = BlockSource::Buffered { all, offs };
    fit_buffered(&source, all.n_reads(), group, binning)
}

/// Decode the quality blocks of the clustered layout, in the order they are stored:
/// each block's read lengths and qualities.
///
/// A block coded from the table needs its reads' lengths and bases, which that
/// layout keeps elsewhere: `cl_reads` are all the reads in clustered order, as stored
/// (so reverse-complemented where `flip` says), and block `j` of the qualities holds
/// as many reads as block `j` of the sequence, `block_reads[j]`. With `keep_order`
/// the qualities are in original order and `perm_c` says which clustered read each
/// is; without it they are in clustered order, reversed for a flipped read to lie
/// along the stored bases, which is how this returns them too. A table-coded block
/// was coded in the read's own orientation either way.
#[allow(clippy::too_many_arguments)]
pub(crate) fn decode_clustered_quality(
    pool: &rayon::ThreadPool,
    payloads: &[Vec<u8>],
    table: Option<&QualityTable>,
    cl_reads: &[Vec<u8>],
    block_reads: &[usize],
    flip: &[u8],
    perm_c: &[u8],
    keep_order: bool,
) -> Result<Vec<(Vec<u32>, Vec<u8>)>> {
    use rayon::prelude::*;
    if !payloads.iter().any(|p| is_static(p)) {
        return pool.install(|| {
            payloads
                .par_iter()
                .map(|p| Ok(decode_block_quality(p, &[], None)?))
                .collect()
        });
    }
    let n = cl_reads.len();
    if block_reads.len() != payloads.len() || block_reads.iter().sum::<usize>() != n {
        return Err(Error::Malformed("reordered stream length disagreement"));
    }
    // A read's direction decides which bases its qualities were coded beside, so
    // every read needs its bit: one bit a read, as the writer stores them.
    if flip.len() != n.div_ceil(8) {
        return Err(Error::Malformed("reordered stream length disagreement"));
    }
    // Which clustered read each read of the quality order is.
    let source: Option<Vec<u32>> = if keep_order {
        let mut source = vec![u32::MAX; n];
        for (j, &dest) in decode_permutation(perm_c, n)?.iter().enumerate() {
            *source
                .get_mut(dest as usize)
                .ok_or(Error::Malformed("permutation out of range"))? = j as u32;
        }
        if source.contains(&u32::MAX) {
            return Err(Error::Malformed("permutation out of range"));
        }
        Some(source)
    } else {
        None
    };
    let mut starts = Vec::with_capacity(block_reads.len());
    let mut at = 0usize;
    for &b in block_reads {
        starts.push(at);
        at += b;
    }
    pool.install(|| {
        payloads
            .par_iter()
            .enumerate()
            .map(|(b, p)| {
                if !is_static(p) {
                    return Ok(decode_block_quality(p, &[], None)?);
                }
                let range = starts[b]..starts[b] + block_reads[b];
                let mut lens = Vec::with_capacity(range.len());
                let mut bases = Vec::new();
                let mut flipped = Vec::with_capacity(range.len());
                for k in range {
                    let j = source.as_ref().map_or(k, |s| s[k] as usize);
                    let read = &cl_reads[j];
                    lens.push(read.len() as u32);
                    flipped.push(flip_bit(flip, j));
                    if flip_bit(flip, j) {
                        bases.extend_from_slice(&fqxv_reorder::revcomp(read));
                    } else {
                        bases.extend_from_slice(read);
                    }
                }
                let mut quals = decode_static(p, table, &lens, &bases)?;
                if !keep_order {
                    let mut rest = &mut quals[..];
                    for (&l, &f) in lens.iter().zip(&flipped) {
                        let (q, tail) = rest.split_at_mut(l as usize);
                        if f {
                            q.reverse();
                        }
                        rest = tail;
                    }
                }
                Ok((lens, quals))
            })
            .collect()
    })
}
