//! Bytes written once and read back at random: in memory while they are few, in an
//! unnamed temporary file once they are not.

use super::*;
use std::path::PathBuf;
use tracing::debug;

/// Where data that has to be held between two passes goes. Grouped long-read
/// archives need this on both sides: compressing one reads the whole input before
/// the first block can be written, and restoring the original read order needs
/// every block before the first read can be.
#[derive(Debug, Clone)]
pub struct SpoolOptions {
    /// Bytes to hold in memory before moving to a temporary file.
    pub memory: usize,
    /// Directory for that file, which needs about as much space as the FASTQ text.
    /// `None` uses [`std::env::temp_dir`] (`$TMPDIR` on Unix).
    pub dir: Option<PathBuf>,
}

impl Default for SpoolOptions {
    fn default() -> Self {
        SpoolOptions {
            memory: 2 << 30,
            dir: None,
        }
    }
}

/// The writing half of a [`Spool`].
pub(crate) struct SpoolWriter {
    opts: SpoolOptions,
    /// Encrypt what goes to the file.
    sealed: bool,
    mem: Vec<u8>,
    file: Option<SpoolFile>,
    len: u64,
}

/// Plaintext bytes sealed at a time. Reading any of them back opens the whole chunk.
const CHUNK: usize = 64 << 10;
/// The same, as stored.
const SEALED_CHUNK: usize = CHUNK + fqxv_crypt::TAG_LEN;

enum SpoolFile {
    Plain(BufWriter<File>),
    Sealed {
        w: BufWriter<File>,
        cipher: fqxv_crypt::SpoolCipher,
        /// Chunks sealed so far.
        chunks: u64,
        /// The start of the next one.
        next: Vec<u8>,
    },
}

impl SpoolFile {
    fn write_all(&mut self, mut buf: &[u8]) -> io::Result<()> {
        let (w, cipher, chunks, next) = match self {
            SpoolFile::Plain(w) => return w.write_all(buf),
            SpoolFile::Sealed {
                w,
                cipher,
                chunks,
                next,
            } => (w, cipher, chunks, next),
        };
        while !buf.is_empty() {
            let (head, rest) = buf.split_at(buf.len().min(CHUNK - next.len()));
            next.extend_from_slice(head);
            buf = rest;
            if next.len() == CHUNK {
                w.write_all(&cipher.seal_chunk(*chunks, next))?;
                *chunks += 1;
                next.clear();
            }
        }
        Ok(())
    }
}

impl SpoolWriter {
    pub(crate) fn new(opts: &SpoolOptions) -> Self {
        SpoolWriter {
            opts: opts.clone(),
            sealed: false,
            mem: Vec::new(),
            file: None,
            len: 0,
        }
    }

    /// Like [`SpoolWriter::new`], but if the bytes have to go to a file they are
    /// encrypted there, under a key that exists only in this process. For the plaintext
    /// of an encrypted archive: a temporary file's contents can outlive it on the disk.
    pub(crate) fn sealed(opts: &SpoolOptions) -> Self {
        SpoolWriter {
            sealed: true,
            ..SpoolWriter::new(opts)
        }
    }

    /// Bytes written so far.
    pub(crate) fn len(&self) -> u64 {
        self.len
    }

    fn spill(&mut self) -> io::Result<()> {
        let dir = self.opts.dir.clone().unwrap_or_else(std::env::temp_dir);
        // Unnamed: the space is returned however the process ends.
        let file = tempfile::tempfile_in(&dir).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("cannot create a temporary file in {}: {e}", dir.display()),
            )
        })?;
        debug!(dir = %dir.display(), sealed = self.sealed, "spooling to a temporary file");
        let w = BufWriter::with_capacity(1 << 20, file);
        let mut file = if self.sealed {
            SpoolFile::Sealed {
                w,
                cipher: fqxv_crypt::SpoolCipher::new().map_err(io::Error::other)?,
                chunks: 0,
                next: Vec::with_capacity(CHUNK),
            }
        } else {
            SpoolFile::Plain(w)
        };
        file.write_all(&std::mem::take(&mut self.mem))?;
        self.file = Some(file);
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<Spool> {
        Ok(match self.file.take() {
            Some(SpoolFile::Plain(w)) => Spool::File(w.into_inner().map_err(|e| e.into_error())?),
            Some(SpoolFile::Sealed {
                mut w,
                cipher,
                chunks,
                next,
            }) => {
                if !next.is_empty() {
                    w.write_all(&cipher.seal_chunk(chunks, &next))?;
                }
                Spool::Sealed {
                    file: w.into_inner().map_err(|e| e.into_error())?,
                    cipher,
                    len: self.len,
                }
            }
            None => Spool::Memory(self.mem),
        })
    }
}

impl Write for SpoolWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.file.is_none() && self.mem.len() + buf.len() > self.opts.memory {
            self.spill()?;
        }
        match &mut self.file {
            Some(f) => f.write_all(buf).map_err(|e| {
                io::Error::new(e.kind(), format!("writing the temporary file failed: {e}"))
            })?,
            None => self.mem.extend_from_slice(buf),
        }
        self.len += buf.len() as u64;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Finished spooled bytes, readable at any offset from any thread.
pub(crate) enum Spool {
    Memory(Vec<u8>),
    File(File),
    /// A file of chunks of [`SEALED_CHUNK`] bytes, the last one shorter.
    Sealed {
        file: File,
        cipher: fqxv_crypt::SpoolCipher,
        /// Bytes of plaintext.
        len: u64,
    },
}

impl Spool {
    /// Append the `len` bytes at `off` to `out`.
    pub(crate) fn read_into(&self, off: u64, len: usize, out: &mut Vec<u8>) -> Result<()> {
        match self {
            Spool::Memory(m) => {
                let s = usize::try_from(off)
                    .ok()
                    .and_then(|o| m.get(o..o.checked_add(len)?))
                    .ok_or(Error::Truncated)?;
                out.extend_from_slice(s);
            }
            Spool::File(f) => {
                let at = out.len();
                out.resize(at + len, 0);
                read_exact_at(f, &mut out[at..], off)?;
            }
            Spool::Sealed {
                file,
                cipher,
                len: total,
            } => {
                let end = off
                    .checked_add(len as u64)
                    .filter(|end| end <= total)
                    .ok_or(Error::Truncated)?;
                let mut at = off;
                let mut sealed = Vec::new();
                while at < end {
                    let i = at / CHUNK as u64;
                    let start = i * CHUNK as u64;
                    let n = (total - start).min(CHUNK as u64) as usize;
                    sealed.resize(n + fqxv_crypt::TAG_LEN, 0);
                    read_exact_at(file, &mut sealed, i * SEALED_CHUNK as u64)?;
                    let chunk = cipher.open_chunk(i, &sealed)?;
                    let stop = (end - start).min(n as u64);
                    out.extend_from_slice(&chunk[(at - start) as usize..stop as usize]);
                    at = start + stop;
                }
            }
        }
        Ok(())
    }

    /// Every byte as one slice, borrowed if they are in memory already.
    pub(crate) fn bytes(&self) -> Result<Cow<'_, [u8]>> {
        Ok(match self {
            Spool::Memory(m) => Cow::Borrowed(m),
            Spool::File(_) | Spool::Sealed { .. } => {
                let len = match self {
                    Spool::File(f) => f.metadata()?.len(),
                    Spool::Sealed { len, .. } => *len,
                    Spool::Memory(m) => m.len() as u64,
                };
                let len = usize::try_from(len).map_err(|_| Error::Truncated)?;
                let mut out = Vec::with_capacity(len);
                self.read_into(0, len, &mut out)?;
                Cow::Owned(out)
            }
        })
    }

    /// Every byte, as one slice in memory.
    pub(crate) fn into_memory(self) -> Result<Vec<u8>> {
        match self {
            Spool::Memory(m) => Ok(m),
            Spool::File(mut f) => {
                let mut out = Vec::new();
                f.seek(SeekFrom::Start(0))?;
                f.read_to_end(&mut out)?;
                Ok(out)
            }
            Spool::Sealed { len, .. } => {
                let len = usize::try_from(len).map_err(|_| Error::Truncated)?;
                let mut out = Vec::with_capacity(len);
                self.read_into(0, len, &mut out)?;
                Ok(out)
            }
        }
    }

    /// Copy every byte to `w`.
    pub(crate) fn copy_to<W: Write>(self, w: &mut W) -> Result<()> {
        match self {
            Spool::Memory(m) => w.write_all(&m)?,
            Spool::File(mut f) => {
                f.seek(SeekFrom::Start(0))?;
                io::copy(&mut f, w)?;
            }
            Spool::Sealed { len, .. } => {
                let mut buf = Vec::new();
                for at in (0..len).step_by(CHUNK) {
                    buf.clear();
                    self.read_into(at, (len - at).min(CHUNK as u64) as usize, &mut buf)?;
                    w.write_all(&buf)?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(unix)]
fn read_exact_at(f: &File, buf: &mut [u8], off: u64) -> io::Result<()> {
    std::os::unix::fs::FileExt::read_exact_at(f, buf, off)
}

/// Without positioned reads the file cursor is shared, so take turns.
#[cfg(not(unix))]
fn read_exact_at(mut f: &File, buf: &mut [u8], off: u64) -> io::Result<()> {
    static CURSOR: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _turn = CURSOR
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    f.seek(SeekFrom::Start(off))?;
    f.read_exact(buf)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_back_the_same_from_memory_and_from_a_file() {
        let data: Vec<u8> = (0..10_000u32).flat_map(u32::to_le_bytes).collect();
        for memory in [0, 1_000, 1 << 20] {
            let mut w = SpoolWriter::new(&SpoolOptions { memory, dir: None });
            for part in data.chunks(777) {
                w.write_all(part).unwrap();
            }
            assert_eq!(w.len(), data.len() as u64);
            let s = w.finish().unwrap();
            assert_eq!(matches!(s, Spool::File(_)), memory < data.len());
            let mut out = vec![9];
            s.read_into(1_234, 5_000, &mut out).unwrap();
            assert_eq!(out[1..], data[1_234..6_234]);
            assert!(s.read_into(39_999, 2, &mut out).is_err());
            let mut copy = Vec::new();
            s.copy_to(&mut copy).unwrap();
            assert_eq!(copy, data);
        }
    }

    #[test]
    fn a_sealed_file_reads_back_and_holds_no_plaintext() {
        // Sizes around a chunk's end, and one with a short last chunk.
        for len in [0, 1, CHUNK - 1, CHUNK, CHUNK + 1, 3 * CHUNK + 17] {
            let data: Vec<u8> = (0..len as u32)
                .map(|i| (i.wrapping_mul(i) % 251) as u8)
                .collect();
            let write = |memory| {
                let mut w = SpoolWriter::sealed(&SpoolOptions { memory, dir: None });
                for part in data.chunks(40_001) {
                    w.write_all(part).unwrap();
                }
                assert_eq!(w.len(), len as u64);
                w.finish().unwrap()
            };
            // Nothing is encrypted while it stays in memory.
            assert!(matches!(write(usize::MAX), Spool::Memory(_)));
            // Part of it starts out in memory.
            for memory in [0, 50_000] {
                let s = write(memory);
                if len <= memory {
                    continue;
                }
                let Spool::Sealed { file, .. } = &s else {
                    panic!("{len} bytes are over the limit");
                };
                let mut raw = vec![0; file.metadata().unwrap().len() as usize];
                read_exact_at(file, &mut raw, 0).unwrap();
                assert_eq!(raw.len(), len + len.div_ceil(CHUNK) * fqxv_crypt::TAG_LEN);
                for part in data.as_chunks::<16>().0.iter().step_by(97) {
                    assert!(!raw.windows(16).any(|w| w == part));
                }
                for (from, to) in [(0, len), (len / 2, len), (len / 3, len / 3 + 1)] {
                    let mut out = vec![9];
                    s.read_into(from as u64, to - from, &mut out).unwrap();
                    assert_eq!(out[1..], data[from..to]);
                }
                assert!(s.read_into(len as u64, 1, &mut Vec::new()).is_err());
                let mut copy = Vec::new();
                s.copy_to(&mut copy).unwrap();
                assert!(copy == data);
                assert!(write(memory).bytes().unwrap()[..] == data[..]);
                assert!(write(memory).into_memory().unwrap() == data);
            }
        }
    }

    #[test]
    fn an_unusable_directory_is_named_in_the_error() {
        let mut w = SpoolWriter::new(&SpoolOptions {
            memory: 0,
            dir: Some("/no/such/dir".into()),
        });
        let e = w.write_all(b"x").unwrap_err().to_string();
        assert!(e.contains("/no/such/dir"), "{e}");
    }
}
