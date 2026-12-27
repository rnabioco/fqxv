//! The gzip format around deflate streams.

use std::io::{self, BufRead, Read};

use flate2::{Crc, Decompress, FlushDecompress, Status};

const EXTRA: u8 = 4;
const NAME: u8 = 8;
const COMMENT: u8 = 16;
const HEADER_CRC: u8 = 2;
/// CRC and length at the end of a member.
pub(crate) const TRAILER: usize = 8;
/// Longest header to make sense of.
const MAX_HEADER: usize = 1 << 17;

/// Length of the member header at the start of `b`. `None` if it is not a header, or not
/// all of it.
pub(crate) fn header_len(b: &[u8]) -> Option<usize> {
    if b.len() < 10 || b[..3] != [0x1f, 0x8b, 8] {
        return None;
    }
    let flags = b[3];
    let mut at = 10;
    if flags & EXTRA != 0 {
        at += 2 + usize::from(u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?));
    }
    for text in [NAME, COMMENT] {
        if flags & text != 0 {
            at += memchr::memchr(0, b.get(at..)?)? + 1;
        }
    }
    if flags & HEADER_CRC != 0 {
        at += 2;
    }
    (at <= b.len()).then_some(at)
}

/// Whether the header holds a file name or comment.
pub(crate) fn has_text(header: &[u8]) -> bool {
    header[3] & (NAME | COMMENT) != 0
}

/// Where a header has the size of its member, as BGZF headers do.
pub(crate) fn size_field(header: &[u8]) -> Option<usize> {
    if header[3] & EXTRA == 0 {
        return None;
    }
    let end = 12 + usize::from(u16::from_le_bytes([header[10], header[11]]));
    let mut at = 12;
    while at + 4 <= end {
        let len = usize::from(u16::from_le_bytes([header[at + 2], header[at + 3]]));
        if header[at..at + 2] == *b"BC" && len == 2 && at + 6 <= end {
            return Some(at + 4);
        }
        at += 4 + len;
    }
    None
}

/// The size of the BGZF member that `header` begins.
pub(crate) fn member_size(header: &[u8]) -> Option<usize> {
    let at = size_field(header)?;
    Some(usize::from(u16::from_le_bytes([header[at], header[at + 1]])) + 1)
}

/// One member of a gzip file. Most files have one, BGZF files one per 64 KiB.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Member {
    /// Its header, with the size that a BGZF header has set to 0.
    pub(crate) header: Vec<u8>,
    /// Bytes of text.
    pub(crate) len: u64,
}

impl Member {
    fn new(header: &[u8], len: u64) -> Self {
        let mut header = header.to_vec();
        if let Some(at) = size_field(&header) {
            header[at..at + 2].fill(0);
        }
        Member { header, len }
    }
}

/// Finds the members of a BGZF file in its bytes, without decompressing them.
#[derive(Debug, Default)]
pub struct BgzfMembers {
    rest: Vec<u8>,
    failed: bool,
}

impl BgzfMembers {
    /// Go through the next bytes and pass each member that is complete to `found`.
    pub fn read(&mut self, bytes: &[u8], mut found: impl FnMut(Member)) {
        if self.failed {
            return;
        }
        self.rest.extend_from_slice(bytes);
        let mut at = 0;
        while let Some(len) = header_len(&self.rest[at..]) {
            let member = &self.rest[at..];
            let Some(size) = member_size(&member[..len]).filter(|s| *s >= len + TRAILER) else {
                self.failed = true;
                return;
            };
            let Some(member) = member.get(..size) else {
                break;
            };
            let text = u32::from_le_bytes(member[size - 4..].try_into().expect("4 bytes"));
            found(Member::new(&member[..len], text.into()));
            at += size;
        }
        self.rest.drain(..at);
        self.failed = self.rest.len() > 2 * MAX_HEADER;
    }

    /// Whether everything read was BGZF, to the last byte.
    #[must_use]
    pub fn is_complete(&self) -> bool {
        !self.failed && self.rest.is_empty()
    }
}

/// Decompresses a gzip file and tells of its members.
///
/// Bytes after the last member that do not begin another are an error.
pub struct GzipReader<R, F> {
    inner: R,
    inflate: Decompress,
    /// The header of the current member.
    header: Vec<u8>,
    crc: Crc,
    len: u64,
    state: State,
    found: F,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    /// Before a header. The first has to be there.
    Start {
        first: bool,
    },
    Body,
    Done,
}

impl<R, F> std::fmt::Debug for GzipReader<R, F> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("GzipReader")
            .field("state", &self.state)
            .finish_non_exhaustive()
    }
}

fn invalid(what: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, what)
}

impl<R: BufRead, F: FnMut(Member)> GzipReader<R, F> {
    /// `found` is called with each member at its end.
    pub fn new(inner: R, found: F) -> Self {
        GzipReader {
            inner,
            inflate: Decompress::new(false),
            header: Vec::new(),
            crc: Crc::new(),
            len: 0,
            state: State::Start { first: true },
            found,
        }
    }

    /// Read a header. `false` if there is no further member.
    fn read_header(&mut self, first: bool) -> io::Result<bool> {
        self.header.clear();
        // A byte at a time from the buffer: headers are short, and nothing past the end
        // of this one may be taken.
        loop {
            let Some(&b) = self.inner.fill_buf()?.first() else {
                return match (first || !self.header.is_empty(), self.header.len()) {
                    (false, _) => Ok(false),
                    _ => Err(io::ErrorKind::UnexpectedEof.into()),
                };
            };
            let n = self.header.len();
            if n < 3 && b != [0x1f, 0x8b, 8][n] {
                return Err(invalid("invalid gzip header"));
            }
            self.header.push(b);
            self.inner.consume(1);
            if header_len(&self.header).is_some() {
                return Ok(true);
            }
            if n > MAX_HEADER {
                return Err(invalid("gzip header is too long"));
            }
        }
    }
}

impl<R: BufRead, F: FnMut(Member)> Read for GzipReader<R, F> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        loop {
            match self.state {
                State::Done => return Ok(0),
                State::Start { first } => {
                    self.state = match self.read_header(first)? {
                        true => State::Body,
                        false => State::Done,
                    };
                    self.inflate.reset(false);
                    self.crc = Crc::new();
                    self.len = 0;
                }
                State::Body => {
                    let input = self.inner.fill_buf()?;
                    let ended = input.is_empty();
                    let (i, o) = (self.inflate.total_in(), self.inflate.total_out());
                    let status = self
                        .inflate
                        .decompress(input, out, FlushDecompress::None)
                        .map_err(|_| invalid("corrupt deflate stream"))?;
                    self.inner.consume((self.inflate.total_in() - i) as usize);
                    let n = (self.inflate.total_out() - o) as usize;
                    self.crc.update(&out[..n]);
                    self.len += n as u64;
                    if status == Status::StreamEnd {
                        let mut trailer = [0; TRAILER];
                        self.inner.read_exact(&mut trailer)?;
                        let mut expected = self.crc.sum().to_le_bytes().to_vec();
                        expected.extend_from_slice(&(self.len as u32).to_le_bytes());
                        if trailer[..] != expected {
                            return Err(invalid(
                                "corrupt gzip stream does not have a matching checksum",
                            ));
                        }
                        (self.found)(Member::new(&self.header, self.len));
                        self.state = State::Start { first: false };
                    } else if n == 0 && ended {
                        return Err(io::ErrorKind::UnexpectedEof.into());
                    }
                    if n > 0 {
                        return Ok(n);
                    }
                }
            }
        }
    }
}
