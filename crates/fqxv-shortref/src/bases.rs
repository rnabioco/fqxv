//! Coding bases that nothing predicts but the ones before them.

use fqxv_bytes::write_varint;
use rayon::prelude::*;

use crate::packed::PackedSeq;
use crate::{ByteReader, Error, Result};

/// Bases per independently coded part. Large enough to train the model.
pub(crate) const PART: usize = 1 << 26;
/// Parts coded at once. Each has a 256 MB table, so this bounds memory.
pub(crate) const PARTS_AT_ONCE: usize = 16;
/// Parts of one stream decoded at once.
const PARTS_DECODED_AT_ONCE: usize = 32;

/// Context orders of the model. Little of this sequence repeats, so a model of high order
/// is never trained: with orders 11 and 16 the novel bases of an RNA-seq run took 2.15 bits
/// each, and take 1.92 with these.
const ORDERS: (usize, usize) = (6, 14);
/// Orders that do better on the reads of a small genome, which do repeat. Tried only on
/// parts of up to [`SMALL_PART`], where that takes little time.
const REPEATS: (usize, usize) = (11, 16);
/// log2 of the table for the longer order.
const HASH_BITS: u32 = 24;
/// Bases in a part that is coded both ways.
const SMALL_PART: usize = 1 << 24;

fn encode_part(bases: &[u8]) -> fqxv_seq::Result<Vec<u8>> {
    let code = |(order, longer)| {
        fqxv_seq::encode_hashed(&[bases.len() as u32], bases, order, longer, HASH_BITS)
    };
    let coded = code(ORDERS)?;
    if bases.len() > SMALL_PART {
        return Ok(coded);
    }
    let other = code(REPEATS)?;
    Ok(if other.len() < coded.len() {
        other
    } else {
        coded
    })
}

/// Append `bases` to `out`, in parts. Every call but the last of a stream must pass a
/// multiple of [`PART`] bases.
pub(crate) fn encode_parts(bases: &[u8], out: &mut Vec<u8>) -> Result<()> {
    for group in bases.chunks(PART * PARTS_AT_ONCE) {
        let parts: Vec<_> = group.par_chunks(PART).map(encode_part).collect();
        for p in parts {
            let p = p.map_err(|_| Error::Input("bases could not be coded"))?;
            write_varint(out, p.len() as u64);
            out.extend_from_slice(&p);
        }
    }
    Ok(())
}

/// Decode `n` bases written by [`encode_parts`].
pub(crate) fn decode_parts(r: &mut ByteReader<'_>, n: usize) -> Result<PackedSeq> {
    let mut out = PackedSeq::new();
    while out.len() < n {
        let mut group = Vec::new();
        let mut left = n - out.len();
        while left > 0 && group.len() < PARTS_DECODED_AT_ONCE {
            let want = left.min(PART);
            group.push((r.take_stream()?, want));
            left -= want;
        }
        let parts: Vec<Result<PackedSeq>> = group
            .into_par_iter()
            .map(|(src, want)| {
                let (_, bases) = fqxv_seq::decode_bounded(src, 1, want)
                    .map_err(|_| Error::Malformed("bad base stream"))?;
                if bases.len() != want {
                    return Err(Error::Malformed("base stream is too short"));
                }
                Ok(PackedSeq::from_bases(&bases))
            })
            .collect();
        for p in parts {
            let p = p?;
            out.extend_from(&p, 0, p.len());
        }
    }
    Ok(out)
}
