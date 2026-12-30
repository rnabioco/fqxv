//! Watching the input for Q93 (`~`), which PacBio HiFi uses as a marker and only the
//! `hifi` quality table keeps.

use std::io::{self, Read};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

/// Q93 in Phred+33.
const Q93: u8 = b'~';

/// A reader of FASTQ that passes it through, and sets `found` if a quality line holds
/// Q93. It sees the bytes on their way to the compressor, so a pipe is not read twice.
pub(crate) struct Q93Watch<R> {
    inner: R,
    /// Where the next byte is in its record of four lines; 3 is the quality line.
    line: u8,
    /// Shared by the inputs of one archive.
    found: Arc<AtomicBool>,
}

impl<R: Read> Q93Watch<R> {
    pub(crate) fn new(inner: R, found: Arc<AtomicBool>) -> Self {
        Self {
            inner,
            line: 0,
            found,
        }
    }

    fn scan(&mut self, mut bytes: &[u8]) {
        while !bytes.is_empty() && !self.found.load(Ordering::Relaxed) {
            let end = memchr::memchr(b'\n', bytes);
            let part = &bytes[..end.unwrap_or(bytes.len())];
            if self.line == 3 && memchr::memchr(Q93, part).is_some() {
                self.found.store(true, Ordering::Relaxed);
            }
            let Some(end) = end else { break };
            self.line = (self.line + 1) % 4;
            bytes = &bytes[end + 1..];
        }
    }
}

impl<R: Read> Read for Q93Watch<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.scan(&buf[..n]);
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Whether Q93 is found in `text`, read `step` bytes at a time.
    fn found(text: &[u8], step: usize) -> bool {
        let found = Arc::new(AtomicBool::new(false));
        let mut reader = Q93Watch::new(text, Arc::clone(&found));
        let mut buf = vec![0; step];
        while reader.read(&mut buf).unwrap() > 0 {}
        found.load(Ordering::Relaxed)
    }

    #[test]
    fn only_quality_lines_count_however_reads_fall() {
        for step in [1, 2, 3, 7, 1024] {
            assert!(!found(b"@a~\nACGT\n+~\nIIII\n@b ~\nAC\n+\nII\n", step));
            assert!(found(b"@a\nACGT\n+\nIIII\n@b\nAC\n+\nI~\n", step));
            assert!(found(b"@a\r\nAC\r\n+\r\n~I\r\n", step));
            assert!(found(b"@a\nAC\n+\nI~", step));
        }
    }
}
