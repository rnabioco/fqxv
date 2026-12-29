//! Coding bases that nothing predicts but the ones before them.

use fqxv_bytes::write_varint;
use rayon::prelude::*;

use crate::packed::PackedSeq;
use crate::{ByteReader, Error, Result};

/// Most bases in an independently coded part. Large enough to train the high-order model.
pub(crate) const PART: usize = 1 << 26;
/// Fewest, except in the last part.
const SMALLEST_PART: usize = 1 << 24;
/// Parts to cut a stream into where that makes none too small. A part decodes on one
/// thread, and nothing that needs the reference can start before the last is done.
const PARTS: usize = 16;
/// Parts coded at once. Each has a 256 MB table, so this bounds memory.
pub(crate) const PARTS_AT_ONCE: usize = 16;
/// Parts of one stream decoded at once.
const PARTS_DECODED_AT_ONCE: usize = 32;

/// Context orders of the model. Little of this sequence repeats, so a model of high order
/// is never trained: with orders 11 and 16 the novel bases of an RNA-seq run took 2.15 bits
/// each, and take 1.92 with these.
const ORDERS: (usize, usize) = (6, 14);
/// Orders that do better on the reads of a small genome, which do repeat. Tried only on
/// parts of up to [`SMALLEST_PART`], where that takes little time.
const REPEATS: (usize, usize) = (11, 16);
/// log2 of the table for the longer order.
const HASH_BITS: u32 = 24;

/// Bases in each part but the last of a stream of `total`.
fn part_len(total: usize) -> usize {
    total.div_ceil(PARTS).clamp(SMALLEST_PART, PART)
}

fn encode_part(bases: &[u8]) -> fqxv_seq::Result<Vec<u8>> {
    let code = |(order, longer)| {
        fqxv_seq::encode_hashed(&[bases.len() as u32], bases, order, longer, HASH_BITS)
    };
    if bases.len() > SMALLEST_PART {
        return code(ORDERS);
    }
    let (coded, other) = rayon::join(|| code(ORDERS), || code(REPEATS));
    let (coded, other) = (coded?, other?);
    Ok(if other.len() < coded.len() {
        other
    } else {
        coded
    })
}

/// Append `bases`, all or some of a stream of `total`, to `out`, in parts. Every call but
/// the last of a stream must pass a multiple of [`PART`] bases, and only a stream of
/// `PART * PARTS_AT_ONCE` or more may take more than one.
pub(crate) fn encode_parts(bases: &[u8], total: usize, out: &mut Vec<u8>) -> Result<()> {
    let len = part_len(total);
    for group in bases.chunks(len * PARTS_AT_ONCE) {
        let parts: Vec<_> = group.par_chunks(len).map(encode_part).collect();
        for p in parts {
            let p = p.map_err(|_| Error::Input("bases could not be coded"))?;
            write_varint(out, p.len() as u64);
            out.extend_from_slice(&p);
        }
    }
    Ok(())
}

/// Decode `n` bases written by [`encode_parts`]. Each part states its length, so the
/// choice of [`part_len`] is the encoder's alone.
pub(crate) fn decode_parts(r: &mut ByteReader<'_>, n: usize) -> Result<PackedSeq> {
    const BAD: Error = Error::Malformed("bad base stream");
    let mut out = PackedSeq::new();
    while out.len() < n {
        let mut group = Vec::new();
        let mut left = n - out.len();
        while left > 0 && group.len() < PARTS_DECODED_AT_ONCE {
            let src = r.take_stream()?;
            let len = fqxv_seq::stated_bases(src).map_err(|_| BAD)?;
            if len == 0 || len > left.min(PART) {
                return Err(BAD);
            }
            group.push((src, len));
            left -= len;
        }
        let parts: Vec<Result<PackedSeq>> = group
            .into_par_iter()
            .map(|(src, len)| {
                let (_, bases) = fqxv_seq::decode_bounded(src, 1, len).map_err(|_| BAD)?;
                if bases.len() != len {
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

#[cfg(test)]
mod tests {
    use super::*;

    fn stream(parts: &[&[u8]]) -> Vec<u8> {
        let mut out = Vec::new();
        for p in parts {
            let coded = fqxv_seq::encode(&[p.len() as u32], p, 4).unwrap();
            write_varint(&mut out, coded.len() as u64);
            out.extend_from_slice(&coded);
        }
        out
    }

    #[test]
    fn parts_are_few_and_not_small() {
        assert_eq!(part_len(0), SMALLEST_PART);
        assert_eq!(part_len(SMALLEST_PART * PARTS), SMALLEST_PART);
        assert_eq!(part_len(SMALLEST_PART * PARTS * 2), SMALLEST_PART * 2);
        // What more than one call takes.
        assert_eq!(part_len(PART * PARTS_AT_ONCE), PART);
        assert_eq!(part_len(usize::MAX), PART);
    }

    #[test]
    fn parts_of_any_length_decode() {
        let bases: Vec<u8> = (0..5000usize).map(|i| b"ACGT"[i * i % 7 % 4]).collect();
        for cuts in [&[][..], &[1], &[2500], &[10, 11, 4000]] {
            let mut parts = Vec::new();
            let mut from = 0;
            for &c in cuts.iter().chain(&[bases.len()]) {
                parts.push(&bases[from..c]);
                from = c;
            }
            let src = stream(&parts);
            let got = decode_parts(&mut ByteReader::new(&src), bases.len()).unwrap();
            assert_eq!(got, PackedSeq::from_bases(&bases));
            // More bases than expected, or fewer.
            assert!(decode_parts(&mut ByteReader::new(&src), bases.len() - 1).is_err());
            assert!(decode_parts(&mut ByteReader::new(&src), bases.len() + 1).is_err());
        }
        // A part of nothing would never end.
        assert!(decode_parts(&mut ByteReader::new(&stream(&[b"", b"A"])), 1).is_err());
    }
}
