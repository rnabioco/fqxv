//! Coding bases that nothing predicts but the ones before them.

use fqxv_bytes::write_varint;
use rayon::prelude::*;

use crate::packed::PackedSeq;
use crate::{ByteReader, Error, Result};

/// Bases per independently coded part. Large enough to train the high-order model.
pub(crate) const PART: usize = 1 << 26;
/// Parts coded at once. Each has a 256 MB table, so this bounds memory.
pub(crate) const PARTS_AT_ONCE: usize = 16;
/// Parts of one stream decoded at once.
const PARTS_DECODED_AT_ONCE: usize = 32;

/// Context orders of the model, and log2 of its table for the longer one.
const ORDER: usize = 11;
const HASH_ORDER: usize = 16;
const HASH_BITS: u32 = 24;

/// Append `bases` to `out`, in parts. Every call but the last of a stream must pass a
/// multiple of [`PART`] bases.
pub(crate) fn encode_parts(bases: &[u8], out: &mut Vec<u8>) -> Result<()> {
    for group in bases.chunks(PART * PARTS_AT_ONCE) {
        let parts: Vec<_> = group
            .par_chunks(PART)
            .map(|p| fqxv_seq::encode_hashed(&[p.len() as u32], p, ORDER, HASH_ORDER, HASH_BITS))
            .collect();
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
