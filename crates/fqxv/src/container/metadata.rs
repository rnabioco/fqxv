//! What an archive says about where it came from: its source files, and whatever JSON
//! the user wants to keep with it.
//!
//! None of it is needed to decode, so nothing here may make an archive unreadable. It
//! is one section at the end of the archive, because checksums of the input are known
//! only once all of it has been read, and the output may be a pipe. In the layouts with
//! a footer the section stands between the terminator frame and the footer, where a
//! streaming reader has stopped and a seeking one jumps past it. In the clustered
//! layout, which has no footer, it is the last thing in the file. Readers that predate
//! it therefore decode such archives as they always did. The header announces it with
//! the non-critical record [`EXT_TAG_METADATA`], so that a damaged section is told from
//! one that was never written.
//!
//! ```text
//! [4] "FQXM"
//! [ ] body, sealed if ENCRYPTED:
//!       [1] how the records are coded (0 as they are, 1 LZMA)
//!       [4] length of the records (LE)
//!       [ ] the records
//! [4] CRC-32C of everything above (LE)
//! [4] length of the whole section (LE)
//! [4] "FQXM"
//! ```
//!
//! A record is `[1 tag][4 length LE][bytes]`, and so is each field of a source file.
//! Readers skip tags they do not know, at either level.

use super::*;
use std::sync::Arc;

/// Header record saying that the archive has a metadata section. It has no payload.
///
/// Not critical: a reader that does not know it decodes the same reads.
pub(crate) const EXT_TAG_METADATA: u8 = 0x02;

const MAGIC_METADATA: [u8; 4] = *b"FQXM";
/// What follows the body: CRC, length and the marker again.
const TAIL_LEN: usize = CRC_LEN + 4 + MAGIC_METADATA.len();
/// Bytes of a body before its records.
const BODY_HEAD: usize = 5;
/// Most bytes the records may take before compression. It bounds what a damaged or
/// hostile section can make a reader allocate.
const MAX_RECORDS: usize = 16 << 20;
/// Longest a section can be: its records may be stored as they are.
const MAX_SECTION: usize =
    MAX_RECORDS + BODY_HEAD + fqxv_crypt::TAG_LEN + MAGIC_METADATA.len() + TAIL_LEN;

const CODED_RAW: u8 = 0;
const CODED_LZMA: u8 = 1;

/// Records of the section. A source file is one record, and they are in input order.
const TAG_SOURCE: u8 = 1;
const TAG_USER: u8 = 2;
/// Fields of a source file.
const FIELD_NAME: u8 = 1;
const FIELD_FILE: u8 = 2;
const FIELD_TEXT: u8 = 3;
const FIELD_EXACT: u8 = 4;
const FIELD_RECIPE: u8 = 5;

/// Size and MD5 of a file or stream.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Checksum {
    /// Number of bytes.
    pub bytes: u64,
    /// Their MD5.
    pub md5: [u8; 16],
}

impl Checksum {
    /// The MD5 as `md5sum` prints it.
    pub fn md5_hex(&self) -> String {
        self.md5.iter().map(|b| format!("{b:02x}")).collect()
    }
}

/// One of the files an archive was made from. Everything is optional: a stream has no
/// name, and the caller may leave out what should not be recorded.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SourceFile {
    /// Its name, without the directory.
    pub name: Option<String>,
    /// The file as it was given, gzipped or not.
    pub file: Option<Checksum>,
    /// The FASTQ in it. The same as `file` if it was not compressed.
    pub text: Option<Checksum>,
    /// Whether that FASTQ is written just as fqxv writes it: Unix line ends, one at the
    /// end of the file, and nothing after the `+`. Only then can decompressing give back
    /// `text`, and only if qualities, names and read order were kept.
    pub exact: bool,
    /// How to make the file from its text, if it was compressed. Bytes that the caller
    /// understands, such as a `fqxv_deflate::Recipe`; this crate only keeps them. The
    /// first one names the format, 1 being gzip.
    pub recipe: Option<Vec<u8>>,
}

/// What an archive records about its origin. See [`Params::metadata`] and
/// [`read_metadata`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Metadata {
    /// The files it was made from, in the order given.
    pub sources: Vec<SourceFile>,
    /// The user's own metadata, as given. Meant to be JSON, which is for the caller to
    /// check: this crate keeps the text and does not read it.
    pub user: Option<String>,
}

/// Supplies [`Params::metadata`] once the whole input has been read.
///
/// It may be asked more than once, because some inputs are archived in two ways to keep
/// the smaller, and has to give the same answer every time.
#[derive(Clone)]
pub struct MetadataSource(Arc<dyn Fn() -> Metadata + Send + Sync>);

impl MetadataSource {
    /// Ask `f` when the metadata is to be written.
    pub fn new(f: impl Fn() -> Metadata + Send + Sync + 'static) -> Self {
        MetadataSource(Arc::new(f))
    }
}

impl From<Metadata> for MetadataSource {
    fn from(m: Metadata) -> Self {
        MetadataSource::new(move || m.clone())
    }
}

impl std::fmt::Debug for MetadataSource {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("MetadataSource")
    }
}

impl Params {
    /// The header records that only describe: slot labels, and whether there will be a
    /// metadata section.
    pub(crate) fn descriptive_ext(&self, group_size: u8) -> Vec<u8> {
        let mut ext = encode_member_labels(&self.member_labels, group_size);
        if self.metadata.is_some() {
            ext.extend_from_slice(&[EXT_TAG_METADATA, 0, 0]);
        }
        ext
    }
}

/// The metadata section, or nothing if there is to be none.
pub(crate) fn metadata_section(
    source: Option<&MetadataSource>,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
) -> Result<Vec<u8>> {
    match source {
        Some(source) => encode_section(&(source.0)(), cipher),
        None => Ok(Vec::new()),
    }
}

fn push_record(out: &mut Vec<u8>, tag: u8, bytes: &[u8]) -> Result<()> {
    let len = u32::try_from(bytes.len()).map_err(|_| TOO_LARGE)?;
    out.push(tag);
    out.extend_from_slice(&len.to_le_bytes());
    out.extend_from_slice(bytes);
    Ok(())
}

const TOO_LARGE: Error = Error::Malformed("metadata is limited to 16 MiB");

/// Call `f` with each record in `bytes`.
fn each_record(bytes: &[u8], mut f: impl FnMut(u8, &[u8]) -> Result<()>) -> Result<()> {
    let mut c = Cursor::new(bytes);
    while !c.rest().is_empty() {
        let tag = c.u8()?;
        let len = c.u32()? as usize;
        f(tag, c.take(len)?)?;
    }
    Ok(())
}

fn checksum_bytes(c: &Checksum) -> [u8; 24] {
    let mut b = [0; 24];
    b[..8].copy_from_slice(&c.bytes.to_le_bytes());
    b[8..].copy_from_slice(&c.md5);
    b
}

fn read_checksum(b: &[u8]) -> Result<Checksum> {
    let b: &[u8; 24] = b
        .try_into()
        .map_err(|_| Error::Malformed("metadata checksum has the wrong length"))?;
    Ok(Checksum {
        bytes: u64::from_le_bytes(b[..8].try_into().expect("8 bytes")),
        md5: b[8..].try_into().expect("16 bytes"),
    })
}

fn read_text(b: &[u8]) -> Result<String> {
    let text = std::str::from_utf8(b).map_err(|_| Error::Malformed("metadata is not UTF-8"))?;
    Ok(text.to_string())
}

fn encode_records(m: &Metadata) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    for s in &m.sources {
        let mut fields = Vec::new();
        if let Some(name) = &s.name {
            push_record(&mut fields, FIELD_NAME, name.as_bytes())?;
        }
        if let Some(c) = &s.file {
            push_record(&mut fields, FIELD_FILE, &checksum_bytes(c))?;
        }
        if let Some(c) = &s.text {
            push_record(&mut fields, FIELD_TEXT, &checksum_bytes(c))?;
        }
        if s.exact {
            push_record(&mut fields, FIELD_EXACT, &[])?;
        }
        if let Some(recipe) = &s.recipe {
            push_record(&mut fields, FIELD_RECIPE, recipe)?;
        }
        push_record(&mut out, TAG_SOURCE, &fields)?;
    }
    if let Some(user) = &m.user {
        push_record(&mut out, TAG_USER, user.as_bytes())?;
    }
    Ok(out)
}

fn decode_records(bytes: &[u8]) -> Result<Metadata> {
    let mut m = Metadata::default();
    each_record(bytes, |tag, bytes| {
        match tag {
            TAG_SOURCE => {
                let mut s = SourceFile::default();
                each_record(bytes, |field, b| {
                    match field {
                        FIELD_NAME => s.name = Some(read_text(b)?),
                        FIELD_FILE => s.file = Some(read_checksum(b)?),
                        FIELD_TEXT => s.text = Some(read_checksum(b)?),
                        FIELD_EXACT => s.exact = true,
                        FIELD_RECIPE => s.recipe = Some(b.to_vec()),
                        _ => {}
                    }
                    Ok(())
                })?;
                m.sources.push(s);
            }
            TAG_USER => m.user = Some(read_text(bytes)?),
            _ => {}
        }
        Ok(())
    })?;
    Ok(m)
}

fn encode_section(m: &Metadata, cipher: Option<&fqxv_crypt::ArchiveCipher>) -> Result<Vec<u8>> {
    let records = encode_records(m)?;
    if records.len() > MAX_RECORDS {
        return Err(TOO_LARGE);
    }
    let lzma = fqxv_seq::lzma::encode_raw(&records);
    let (how, coded) = match lzma.len() < records.len() {
        true => (CODED_LZMA, &lzma),
        false => (CODED_RAW, &records),
    };
    let mut body = Vec::with_capacity(BODY_HEAD + coded.len());
    body.push(how);
    body.extend_from_slice(&(records.len() as u32).to_le_bytes());
    body.extend_from_slice(coded);
    if let Some(c) = cipher {
        body = c.seal_metadata(&body);
    }
    let mut out = Vec::with_capacity(MAGIC_METADATA.len() + body.len() + TAIL_LEN);
    out.extend_from_slice(&MAGIC_METADATA);
    out.extend_from_slice(&body);
    let crc = crc32c(&out);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&((out.len() + 8) as u32).to_le_bytes());
    out.extend_from_slice(&MAGIC_METADATA);
    Ok(out)
}

fn decode_body(body: &[u8]) -> Result<Metadata> {
    let mut c = Cursor::new(body);
    let how = c.u8()?;
    let len = c.u32()? as usize;
    if len > MAX_RECORDS {
        return Err(TOO_LARGE);
    }
    match how {
        CODED_RAW if c.rest().len() == len => decode_records(c.rest()),
        CODED_RAW => Err(Error::Malformed("metadata has the wrong length")),
        CODED_LZMA => decode_records(&fqxv_seq::lzma::decode_raw(c.rest(), len)?),
        method => Err(Error::UnsupportedMethod {
            stream: "metadata",
            method,
        }),
    }
}

/// Read the section that `header` announces and check its CRC, giving the body as it is
/// stored. `None` if it announces none.
pub(crate) fn read_metadata_body<R: Read + Seek>(
    r: &mut R,
    header: &Header,
) -> Result<Option<Vec<u8>>> {
    if !header.has_metadata {
        return Ok(None);
    }
    let bad = || Error::Corrupt {
        what: "source metadata".to_string(),
    };
    let end = match header.flags & FLAG_GLOBAL_REORDER != 0 {
        true => r.seek(SeekFrom::End(0))?,
        false => read_footer(r, header)?.start,
    };
    let room = end.saturating_sub(header.header_len);
    if room < (MAGIC_METADATA.len() + TAIL_LEN) as u64 {
        return Err(bad());
    }
    let mut tail = [0; 8];
    r.seek(SeekFrom::Start(end - 8))?;
    r.read_exact(&mut tail)?;
    let len = u32::from_le_bytes(tail[..4].try_into().expect("4 bytes")) as usize;
    if tail[4..] != MAGIC_METADATA
        || !(MAGIC_METADATA.len() + TAIL_LEN..=MAX_SECTION).contains(&len)
        || len as u64 > room
    {
        return Err(bad());
    }
    let mut section = vec![0; len];
    r.seek(SeekFrom::Start(end - len as u64))?;
    r.read_exact(&mut section)?;
    section.truncate(len - 8);
    let crc = section.split_off(section.len() - CRC_LEN);
    if !section.starts_with(&MAGIC_METADATA) || crc32c(&section).to_le_bytes() != crc[..] {
        return Err(bad());
    }
    section.drain(..MAGIC_METADATA.len());
    Ok(Some(section))
}

/// Read what an archive records about its origin ([`Params::metadata`]), or `None` if it
/// records nothing. Costs a few small reads, whatever the size of the archive.
///
/// An encrypted archive needs [`DecodeOptions::password`]. An error here says nothing
/// about the reads, which can be decoded without the metadata.
pub fn read_metadata<R: Read + Seek>(
    reader: R,
    opts: impl Into<DecodeOptions>,
) -> Result<Option<Metadata>> {
    let mut r = BufReader::new(reader);
    let header = read_header(&mut r)?;
    let Some(body) = read_metadata_body(&mut r, &header)? else {
        return Ok(None);
    };
    let body = match cipher_for_header(&header, &opts.into())? {
        Some(c) => c.open_metadata(&body)?,
        None => body,
    };
    decode_body(&body).map(Some)
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn sample() -> Metadata {
        Metadata {
            sources: vec![
                SourceFile {
                    name: Some("a_R1.fastq.gz".into()),
                    file: Some(Checksum {
                        bytes: 5,
                        md5: [7; 16],
                    }),
                    text: Some(Checksum {
                        bytes: u64::MAX,
                        md5: *b"0123456789abcdef",
                    }),
                    exact: true,
                    recipe: Some(vec![1, 0, 255]),
                },
                SourceFile::default(),
            ],
            user: Some(r#"{"sample": "é", "n": 1.50}"#.into()),
        }
    }

    fn body_of(section: &[u8]) -> &[u8] {
        &section[4..section.len() - TAIL_LEN]
    }

    #[test]
    fn sections_round_trip() {
        for m in [Metadata::default(), sample()] {
            let section = encode_section(&m, None).unwrap();
            assert_eq!(decode_body(body_of(&section)).unwrap(), m);
        }
        let long = Metadata {
            user: Some("[1, 2, 3]".repeat(1000)),
            ..sample()
        };
        let section = encode_section(&long, None).unwrap();
        assert!(section.len() < 500, "{}", section.len());
        assert_eq!(decode_body(body_of(&section)).unwrap(), long);
        assert_eq!(
            sample().sources[0].text.unwrap().md5_hex(),
            "30313233343536373839616263646566"
        );
    }

    #[test]
    fn unknown_records_and_fields_are_skipped() {
        let mut fields = Vec::new();
        push_record(&mut fields, 200, b"later").unwrap();
        push_record(&mut fields, FIELD_NAME, b"x").unwrap();
        let mut records = Vec::new();
        push_record(&mut records, 77, b"later").unwrap();
        push_record(&mut records, TAG_SOURCE, &fields).unwrap();
        let m = decode_records(&records).unwrap();
        assert_eq!(m.sources.len(), 1);
        assert_eq!(m.sources[0].name.as_deref(), Some("x"));
    }

    #[test]
    fn too_much_is_refused() {
        let m = Metadata {
            user: Some("x".repeat(MAX_RECORDS)),
            ..Metadata::default()
        };
        assert!(encode_section(&m, None).is_err());
        let mut bomb = vec![CODED_LZMA];
        bomb.extend_from_slice(&u32::MAX.to_le_bytes());
        assert!(decode_body(&bomb).is_err());
    }

    proptest! {
        #[test]
        fn any_body_is_read_or_refused(body in proptest::collection::vec(any::<u8>(), 0..200)) {
            let _ = decode_body(&body);
            let _ = decode_records(&body);
        }
    }
}
