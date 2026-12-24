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
    mem: Vec<u8>,
    file: Option<BufWriter<File>>,
    len: u64,
}

impl SpoolWriter {
    pub(crate) fn new(opts: &SpoolOptions) -> Self {
        SpoolWriter {
            opts: opts.clone(),
            mem: Vec::new(),
            file: None,
            len: 0,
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
        debug!(dir = %dir.display(), "spooling to a temporary file");
        let mut w = BufWriter::with_capacity(1 << 20, file);
        w.write_all(&std::mem::take(&mut self.mem))?;
        self.file = Some(w);
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<Spool> {
        Ok(match self.file.take() {
            Some(w) => Spool::File(w.into_inner().map_err(|e| e.into_error())?),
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
        }
        Ok(())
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
    fn an_unusable_directory_is_named_in_the_error() {
        let mut w = SpoolWriter::new(&SpoolOptions {
            memory: 0,
            dir: Some("/no/such/dir".into()),
        });
        let e = w.write_all(b"x").unwrap_err().to_string();
        assert!(e.contains("/no/such/dir"), "{e}");
    }
}
