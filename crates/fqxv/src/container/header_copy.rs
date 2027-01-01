//! The second copy of the header, for recovery when the first is damaged.
//!
//! The layouts that end in a footer write it after the terminator frame, ahead of the
//! metadata section and the footer:
//!
//! ```text
//! [4] "FQXH"
//! [ ] the header, as it is at the start of the archive, its CRC included
//! [4] CRC-32C of everything above (LE)
//! [4] length of the whole section (LE)
//! [4] "FQXH"
//! ```
//!
//! Nothing needs it to decode, and releases that predate it skip it: a streaming reader
//! has stopped at the terminator, and a seeking one jumps to the footer.
//!
//! It is no more trusted than the header itself. Neither is authenticated: what protects
//! an encrypted archive is that its blocks and footer do not open under a wrong header.

use super::*;

const MAGIC_HEADER: [u8; 4] = *b"FQXH";
/// What follows the header: CRC, length and the marker again.
const TAIL_LEN: usize = CRC_LEN + 4 + MAGIC_HEADER.len();
/// Shortest and longest the section can be.
const MIN_COPY: usize = MAGIC_HEADER.len() + HEADER_LEN + TAIL_LEN;
pub(crate) const MAX_HEADER_COPY: usize = MIN_COPY + u16::MAX as usize;
/// How far from the end of an archive the copy is looked for. Only the metadata and the
/// footer come after it.
const REACH: u64 = (metadata::MAX_SECTION + (16 << 20)) as u64;
/// Most candidates whose CRC is computed. A file made of markers would otherwise have
/// 64 KiB summed for every few bytes of it.
const MAX_TRIES: usize = 16;

/// The section that holds a copy of `header`.
pub(crate) fn header_copy_section(header: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(MAGIC_HEADER.len() + header.len() + TAIL_LEN);
    out.extend_from_slice(&MAGIC_HEADER);
    out.extend_from_slice(header);
    let crc = crc32c(&out);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&((out.len() + 8) as u32).to_le_bytes());
    out.extend_from_slice(&MAGIC_HEADER);
    out
}

/// The header in the last whole copy in `tail`, the end of an archive. `tries` is how
/// many CRCs may still be computed.
fn find_in(tail: &[u8], tries: &mut usize) -> Option<Header> {
    for end in (MIN_COPY..=tail.len()).rev() {
        if *tries == 0 {
            break;
        }
        let head = &tail[..end];
        if !head.ends_with(&MAGIC_HEADER) {
            continue;
        }
        let len = u32::from_le_bytes(*head[..end - 4].last_chunk()?) as usize;
        if !(MIN_COPY..=MAX_HEADER_COPY.min(end)).contains(&len) {
            continue;
        }
        let section = &head[end - len..end - 8];
        if !section.starts_with(&MAGIC_HEADER) {
            continue;
        }
        *tries -= 1;
        let (covered, crc) = section.split_last_chunk::<CRC_LEN>()?;
        if !crc_holds(crc32c(covered), u32::from_le_bytes(*crc)) {
            continue;
        }
        let mut bytes = &covered[MAGIC_HEADER.len()..];
        let stored = bytes.len() as u64;
        match read_header(&mut bytes) {
            Ok(header) if header.header_len == stored => return Some(header),
            _ => {}
        }
    }
    None
}

/// Look for the copy at the end of `r`.
fn find_header_copy<R: Read + Seek>(r: &mut R) -> Result<Option<Header>> {
    let len = r.seek(SeekFrom::End(0))?;
    let mut tries = MAX_TRIES;
    // Most often the footer and the metadata are short.
    for reach in [64 << 10, REACH] {
        let reach = reach.min(len);
        r.seek(SeekFrom::Start(len - reach))?;
        let mut tail = Vec::new();
        r.by_ref().take(reach).read_to_end(&mut tail)?;
        if let Some(header) = find_in(&tail, &mut tries) {
            return Ok(Some(header));
        }
        if reach == len {
            break;
        }
    }
    Ok(None)
}

/// [`read_header`] from the start of `r`, or, if that fails, the header in the copy near
/// the end. The flag says that it is from the copy. Where there is no whole copy, the
/// error is that of the first header.
pub(crate) fn read_header_or_copy<R: Read + Seek>(r: &mut R) -> Result<(Header, bool)> {
    r.seek(SeekFrom::Start(0))?;
    match read_header(r) {
        Ok(header) => Ok((header, false)),
        // The disk failing says nothing about the header.
        Err(Error::Io(e)) if e.kind() != io::ErrorKind::UnexpectedEof => Err(Error::Io(e)),
        Err(primary) => match find_header_copy(r)? {
            Some(header) => Ok((header, true)),
            None => Err(primary),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor as IoCursor;

    fn fastq(reads: usize) -> Vec<u8> {
        let mut out = Vec::new();
        for i in 0..reads {
            let seq: String = (0..60)
                .map(|j| b"ACGT"[(i * 7 + j * j) % 4] as char)
                .collect();
            out.extend_from_slice(format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(60)).as_bytes());
        }
        out
    }

    fn pack(input: &[u8], params: Params) -> Vec<u8> {
        let mut out = Vec::new();
        compress(input, &mut out, params).unwrap();
        out
    }

    fn with_metadata(encrypt: bool) -> Params {
        let metadata = Metadata {
            user: Some("{\"sample\": 1}".into()),
            ..Metadata::default()
        };
        Params {
            metadata: Some(metadata.into()),
            encrypt: encrypt.then(|| EncryptSpec {
                passphrase: b"pass".to_vec(),
                kdf: fqxv_crypt::KdfParams {
                    m_cost_kib: 64,
                    t_cost: 1,
                    p_cost: 1,
                },
            }),
            ..Params::default()
        }
    }

    fn recover(archive: &[u8], password: Option<&str>) -> Result<Vec<u8>> {
        let opts = DecodeOptions {
            threads: 1,
            password: password.map(|p| p.as_bytes().to_vec()),
            ..DecodeOptions::default()
        };
        let mut out = Vec::new();
        decompress_recover(IoCursor::new(archive), &mut out, opts)?;
        Ok(out)
    }

    fn header_len(archive: &[u8]) -> usize {
        read_header(&mut &archive[..]).unwrap().header_len as usize
    }

    /// Where the copy is: once, after the terminator.
    fn copy_at(archive: &[u8]) -> usize {
        let mut at = archive
            .windows(4)
            .enumerate()
            .filter(|(_, w)| w == &MAGIC_HEADER)
            .map(|(i, _)| i);
        let first = at.next().expect("a header copy");
        assert_eq!(at.count(), 1);
        first
    }

    #[test]
    fn the_copy_is_the_header_and_stands_before_the_metadata() {
        let archive = pack(&fastq(50), with_metadata(false));
        let h = header_len(&archive);
        let at = copy_at(&archive);
        assert_eq!(archive[at - 12..at - 8], BLOCK_MAGIC);
        assert_eq!(archive[at - 8..at], [0; 8]);
        let section = header_copy_section(&archive[..h]);
        assert_eq!(section.len(), h + 16);
        assert_eq!(archive[at..at + section.len()], section);
        assert_eq!(&archive[at + section.len()..][..4], b"FQXM");
    }

    #[test]
    fn any_damaged_header_bit_is_recovered_from() {
        let input = fastq(50);
        let archive = pack(&input, with_metadata(false));
        for bit in 0..header_len(&archive) * 8 {
            let mut bad = archive.clone();
            bad[bit / 8] ^= 1 << (bit % 8);
            assert!(recover(&bad, None).unwrap() == input, "bit {bit}");
            assert!(decompress(&bad[..], io::sink(), 1).is_err());
        }
        let mut bad = archive.clone();
        bad[..header_len(&archive)].fill(0);
        assert!(recover(&bad, None).unwrap() == input);
        assert_eq!(peek_recover(IoCursor::new(&bad)).unwrap().group_size, 1);
        // The tail may be damaged as well, as long as the copy is whole.
        let at = copy_at(&archive);
        bad.truncate(at + header_len(&archive) + 16);
        assert!(recover(&bad, None).unwrap() == input);
    }

    #[test]
    fn with_both_damaged_the_first_headers_error_stands() {
        let archive = pack(&fastq(50), with_metadata(false));
        let mut bad = archive.clone();
        bad[0] ^= 1;
        bad[copy_at(&archive) + 4] ^= 1;
        assert!(matches!(recover(&bad, None), Err(Error::BadMagic)));
        // An archive from before there was a copy.
        let old = [&archive[..copy_at(&archive)], &[0; 16][..]].concat();
        let mut bad = old.clone();
        bad[15] ^= 1;
        assert!(matches!(recover(&bad, None), Err(Error::Corrupt { .. })));
    }

    #[test]
    fn an_encrypted_archive_still_needs_its_passphrase() {
        let input = fastq(50);
        let mut archive = pack(&input, with_metadata(true));
        archive[0] ^= 1;
        assert!(recover(&archive, Some("pass")).unwrap() == input);
        assert!(matches!(
            recover(&archive, None),
            Err(Error::PasswordRequired)
        ));
        assert!(recover(&archive, Some("other")).is_err());
    }

    #[test]
    fn markers_do_not_make_for_unbounded_work() {
        // Sections that pass every check but the CRC, each as long as can be.
        let mut bytes = vec![0; MAX_HEADER_COPY];
        for _ in 0..4 * MAX_TRIES {
            let at = bytes.len();
            bytes.extend_from_slice(&[0; 8]);
            bytes[at..at + 4].copy_from_slice(&(MAX_HEADER_COPY as u32).to_le_bytes());
            bytes[at + 4..].copy_from_slice(&MAGIC_HEADER);
            let start = at + 8 - MAX_HEADER_COPY;
            bytes[start..start + 4].copy_from_slice(&MAGIC_HEADER);
        }
        let mut tries = MAX_TRIES;
        assert!(find_in(&bytes, &mut tries).is_none());
        assert_eq!(tries, 0);
    }
}
