//! Checking that a streaming decode saw the whole archive.
//!
//! Blocks carry no ordinal, so one that is missing or repeated is told only by the
//! footer, which stands past the terminator that ends the blocks.

use super::*;

/// Most bytes of reference-frame entries to expect in a footer: millions of frames.
const MAX_FRAME_ENTRIES: u64 = 64 << 20;

/// A reader that knows how far into the archive it is.
#[derive(Debug)]
pub(crate) struct Counted<R> {
    inner: R,
    pos: u64,
}

impl<R> Counted<R> {
    /// Count from the start of the archive.
    pub(crate) fn new(inner: R) -> Self {
        Counted { inner, pos: 0 }
    }
}

impl<R: Read> Read for Counted<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.pos += n as u64;
        Ok(n)
    }
}

/// Read what follows the terminator, to the end of the input, and check the footer
/// there against what was decoded: `reads` is the number of reads of each block. Its
/// authentication tag is checked too, under `cipher`.
pub(crate) fn check_end<R: Read>(
    r: &mut Counted<R>,
    cipher: Option<&fqxv_crypt::ArchiveCipher>,
    reads: &[u64],
) -> Result<()> {
    const DIFFERS: Error = Error::Malformed(
        "the footer does not match the blocks: the archive has data missing, repeated or added",
    );
    // The header copy, the metadata section, the footer and the trailer. Bounded, so that endless input
    // behind a terminator is not all held.
    let sections = MAX_HEADER_COPY + metadata::MAX_SECTION;
    let cap =
        (sections + FOOTER_GROUP_BYTES * reads.len() + TRAILER_LEN) as u64 + MAX_FRAME_ENTRIES;
    let start = r.pos;
    let mut rest = Vec::new();
    r.take(cap + 1).read_to_end(&mut rest)?;
    if rest.len() as u64 > cap {
        return Err(DIFFERS);
    }
    let Some((body, trailer)) = rest.split_last_chunk::<TRAILER_LEN>() else {
        return Err(Error::Truncated);
    };
    if trailer[8..] != FOOTER_MAGIC {
        return Err(Error::Truncated);
    }
    // The trailer says where the footer starts, which is where it was written only if
    // as many bytes came before it.
    let offset =
        parse_trailer(trailer, start + rest.len() as u64, cipher.is_some()).map_err(|_| DIFFERS)?;
    let at = offset.checked_sub(start).ok_or(DIFFERS)?;
    let footer = parse_footer_body(&body[at as usize..], offset, cipher.is_some())?;
    if let Some(c) = cipher {
        verify_footer_tag(c, &footer)?;
    }
    let listed = footer.groups.iter().map(|&(_, n)| u64::from(n));
    if !listed.eq(reads.iter().copied()) || footer.total_reads != reads.iter().sum::<u64>() {
        return Err(DIFFERS);
    }
    Ok(())
}
