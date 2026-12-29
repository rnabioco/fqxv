//! What the version 2, 3 and 4 block layouts have in common: the framing, the
//! streams every placed read is coded into, and the bounds checks on both.
//!
//! A block is a version byte, the read count, and length-prefixed streams: `ops`,
//! the contig ids (versions 3 and 4 only), `offdelta`, `slen`, `nmis`, `pos`,
//! `subs`, and then the version's own streams for the bases no contig supplies.

use super::*;

/// The version-2 layout, whose single contig needs no contig ids.
pub(crate) const V2: u8 = 2;
/// The literal-rescue layout.
pub(crate) const V3: u8 = 3;
/// The global-reference layout.
pub(crate) const V4: u8 = 4;

/// The shared streams of a block being encoded.
#[derive(Default)]
pub(crate) struct BlockWriter {
    pub(crate) ops: Vec<u8>,
    /// Varint contig ids, in whatever form the version codes them.
    pub(crate) contigs: Vec<u8>,
    offdelta: Vec<u8>,
    slen: Vec<u8>,
    nmis: Vec<u8>,
    pos: Vec<u8>,
    subs: Vec<u8>,
}

impl BlockWriter {
    /// Add read `cur`, placed `off_delta` past the previous offset on its contig and
    /// differing from it at the ascending positions `mism`. Left to itself the compiler
    /// keeps this out of line, which costs the encoders about 5%.
    #[inline(always)]
    pub(crate) fn placed(&mut self, off_delta: i64, cur: &[u8], mism: &[usize]) {
        self.ops.push(OP_CONTIG);
        write_varint(&mut self.offdelta, zigzag(off_delta));
        write_varint(&mut self.slen, cur.len() as u64);
        write_varint(&mut self.nmis, mism.len() as u64);
        self.subs.extend(mism.iter().map(|&m| cur[m]));
        let mut last = 0usize;
        for &m in mism {
            write_varint(&mut self.pos, (m - last) as u64);
            last = m;
        }
    }

    /// Entropy-code the shared streams and frame the block. `rest` holds the
    /// version's own streams, already coded.
    pub(crate) fn finish(self, version: u8, n_reads: usize, rest: &[Vec<u8>]) -> Result<Vec<u8>> {
        use fqxv_rans::{Order, encode};
        let mut out = vec![version];
        write_varint(&mut out, n_reads as u64);
        let mut put = |s: &[u8]| {
            write_varint(&mut out, s.len() as u64);
            out.extend_from_slice(s);
        };
        put(&encode(&self.ops, Order::One)?);
        if version != V2 {
            put(&encode(&self.contigs, Order::Zero)?);
        }
        for s in [&self.offdelta, &self.slen, &self.nmis, &self.pos] {
            put(&encode(s, Order::Zero)?);
        }
        put(&encode(&self.subs, Order::One)?);
        for s in rest {
            put(s);
        }
        Ok(out)
    }
}

/// A decoded stream of varints, read front to back.
pub(crate) struct Varints {
    buf: Vec<u8>,
    at: usize,
}

impl Varints {
    fn new(buf: Vec<u8>) -> Self {
        Self { buf, at: 0 }
    }

    pub(crate) fn next(&mut self) -> Result<u64> {
        fqxv_bytes::read_varint(&self.buf, &mut self.at).ok_or_else(Error::bad_varint)
    }
}

/// A decoded stream of bases, taken front to back.
pub(crate) struct Bases {
    seq: Vec<u8>,
    at: usize,
    /// The error for a block that asks for more than there are.
    underrun: &'static str,
}

impl Bases {
    pub(crate) fn new(seq: Vec<u8>, underrun: &'static str) -> Self {
        Self {
            seq,
            at: 0,
            underrun,
        }
    }

    fn take(&mut self, n: usize) -> Result<&[u8]> {
        let start = self.at;
        let s = self.seq.get(start..start + n);
        self.at += n;
        s.ok_or(Error::Malformed(self.underrun))
    }
}

/// The literal reads of a version 2 or 3 block.
pub(crate) struct Literals {
    lens: std::vec::IntoIter<u32>,
    bases: Bases,
}

impl Literals {
    pub(crate) fn decode(src: &[u8]) -> Result<Self> {
        let (lens, seq) = fqxv_seq::decode(src)?;
        Ok(Self {
            lens: lens.into_iter(),
            bases: Bases::new(seq, "lit data underrun"),
        })
    }

    pub(crate) fn next(&mut self) -> Result<Vec<u8>> {
        let len = self.lens.next();
        let len = len.ok_or(Error::Malformed("lit len underrun"))?;
        Ok(self.bases.take(len as usize)?.to_vec())
    }
}

/// The shared streams of a block being decoded, and the reads rebuilt so far.
pub(crate) struct BlockReader {
    /// Reads in the block.
    pub(crate) n: usize,
    ops: Vec<u8>,
    /// Contig ids; empty in a version-2 block.
    pub(crate) contigs: Varints,
    offdelta: Varints,
    slen: Varints,
    nmis: Varints,
    pos: Varints,
    subs: Bases,
    pub(crate) reads: Vec<Vec<u8>>,
    /// Bases in `reads`, bounded in [`Self::push`].
    out_bases: usize,
}

impl BlockReader {
    /// Check the version, decode the shared streams, and return them with the
    /// version's own `N` streams still coded.
    pub(crate) fn new<const N: usize>(src: &[u8], version: u8) -> Result<(Self, [&[u8]; N])> {
        use fqxv_rans::decode_bounded;
        let mut r = Cursor::new(src);
        if r.u8()? != version {
            return Err(Error::Malformed("unsupported version"));
        }
        let n = check_n(r.varint()? as usize)?;
        // Borrow every stream in the order the encoder wrote them, then decode in an
        // order that lets each bound the next. `take_stream` borrows from `src`, not
        // from the cursor, so the two orders need not agree.
        let s_ops = r.take_stream()?;
        let s_contigs = if version == V2 {
            None
        } else {
            Some(r.take_stream()?)
        };
        let s_offdelta = r.take_stream()?;
        let s_slen = r.take_stream()?;
        let s_nmis = r.take_stream()?;
        let s_pos = r.take_stream()?;
        let s_subs = r.take_stream()?;
        let mut rest: [&[u8]; N] = [&[]; N];
        for s in &mut rest {
            *s = r.take_stream()?;
        }

        let per_read = |s| decode_bounded(s, per_read_varints(n)).map(Varints::new);
        let ops = decode_bounded(s_ops, n)?; // exactly one op per read
        let contigs = match s_contigs {
            Some(s) => per_read(s)?,
            None => Varints::new(Vec::new()),
        };
        let offdelta = per_read(s_offdelta)?;
        let slen = per_read(s_slen)?;
        let nmis = per_read(s_nmis)?;
        // `subs` is one byte per mismatch, so decoding it first SIZES `pos`, which is
        // one varint per mismatch. That is a real bound rather than a guess.
        let subs = decode_bounded(s_subs, MAX_DECODED_BASES)?;
        let pos = decode_bounded(s_pos, subs.len().saturating_mul(10))?;
        let block = Self {
            n,
            ops,
            contigs,
            offdelta,
            slen,
            nmis,
            pos: Varints::new(pos),
            subs: Bases::new(subs, "subs underrun"),
            reads: Vec::with_capacity(n.min(1 << 22)),
            out_bases: 0,
        };
        Ok((block, rest))
    }

    /// The op of read `i`.
    pub(crate) fn op(&self, i: usize) -> Result<u8> {
        let op = self.ops.get(i).copied();
        op.ok_or(Error::Malformed("op underrun"))
    }

    /// The next placement offset, coded against `prev`.
    pub(crate) fn offset(&mut self, prev: usize) -> Result<usize> {
        (prev as i64)
            .checked_add(unzigzag(self.offdelta.next()?))
            .and_then(|off| usize::try_from(off).ok())
            .ok_or(Error::Malformed("bad contig offset"))
    }

    /// Rebuild the next placed read from `contig[off..]`, whose bases `base` gives:
    /// copy the overlap, patch the mismatches, and fill what lies past the contig
    /// from `tail`. Returns the read and the length of the overlap.
    pub(crate) fn placed<T>(
        &mut self,
        contig: &[T],
        base: impl Fn(&T) -> u8,
        off: usize,
        tail: &mut Bases,
    ) -> Result<(Vec<u8>, usize)> {
        let refr = contig.get(off..);
        let refr = refr.ok_or(Error::Malformed("contig offset past reference"))?;
        let mut read = alloc_read(self.slen.next()? as usize)?;
        let overlap = read.len().min(refr.len());
        for (slot, col) in read.iter_mut().zip(refr) {
            *slot = base(col);
        }
        let mut p = 0usize;
        for _ in 0..self.nmis.next()? {
            let step = self.pos.next()? as usize;
            let b = self.subs.take(1)?[0];
            p = p
                .checked_add(step)
                .filter(|&p| p < read.len())
                .ok_or(Error::Malformed("mismatch position out of range"))?;
            read[p] = b;
        }
        let novel = &mut read[overlap..];
        novel.copy_from_slice(tail.take(novel.len())?);
        Ok((read, overlap))
    }

    /// Append a rebuilt read.
    ///
    /// MATCH clones and CONTIG copies can expand a few KB of coded streams into
    /// unbounded output. Each per-read length is already capped (`alloc_read`, the
    /// literal streams), but the aggregate is not — bound it against the same
    /// per-block ceiling the rANS streams use. Reorder is a short-read layout
    /// written at <= `REORDER_BLOCK_READS` reads/block (~128 MiB honest max, half
    /// this ceiling), so only an amplification bomb trips it.
    pub(crate) fn push(&mut self, read: Vec<u8>) -> Result<()> {
        self.out_bases = self
            .out_bases
            .checked_add(read.len())
            .filter(|&t| t <= MAX_DECODED_BASES)
            .ok_or(Error::Malformed(
                "reconstructed output exceeds decode limit",
            ))?;
        self.reads.push(read);
        Ok(())
    }

    /// Append a copy of the previous read (`OP_MATCH`).
    pub(crate) fn repeat(&mut self) -> Result<()> {
        let prev = self.reads.last();
        let prev = prev.ok_or(Error::Malformed("MATCH with no previous"))?;
        self.push(prev.clone())
    }
}

/// Allocate a `len`-byte read buffer fallibly. `len` is a per-read length decoded
/// from an untrusted stream, so a corrupt value must error rather than abort the
/// process on a huge infallible allocation.
pub(crate) fn alloc_read(len: usize) -> Result<Vec<u8>> {
    // Reorder is a short-read layout (mean length <= `REORDER_MAX_MEAN_LEN`), so a
    // single read this large is a corrupt length, not real data. Reject it before
    // allocating — a bomb declaring a multi-GB read would otherwise reserve (and
    // fill) that much before any downstream check.
    const MAX_READ_LEN: usize = 1 << 24; // 16 MiB — far above any real read
    if len > MAX_READ_LEN {
        return Err(Error::Malformed("read length implausibly large"));
    }
    let mut read = Vec::new();
    read.try_reserve_exact(len)
        .map_err(|_| Error::Malformed("read length too large to allocate"))?;
    read.resize(len, 0);
    Ok(read)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Offsets and mismatch positions are sums of stored steps, which could overflow.
    #[test]
    fn steps_that_overflow_are_refused() {
        let mut w = BlockWriter::default();
        write_varint(&mut w.offdelta, zigzag(i64::MAX));
        write_varint(&mut w.slen, 4);
        write_varint(&mut w.nmis, 2);
        write_varint(&mut w.pos, 2);
        write_varint(&mut w.pos, u64::MAX);
        w.subs.extend_from_slice(b"AC");
        let src = w.finish(V2, 1, &[]).unwrap();
        let (mut block, []) = BlockReader::new(&src, V2).unwrap();
        assert!(matches!(
            block.offset(1),
            Err(Error::Malformed("bad contig offset"))
        ));
        let mut tail = Bases::new(Vec::new(), "tail underrun");
        assert!(matches!(
            block.placed(b"GGGG", |&b| b, 0, &mut tail),
            Err(Error::Malformed("mismatch position out of range"))
        ));
    }
}
