//! Qualities held in little memory while they wait to be coded.

use super::Result;
use std::ops::Range;

/// Bytes, stored two, four or eight to a byte if there are few enough distinct ones. Any
/// part of them can be read.
#[derive(Debug)]
pub(crate) struct PackedQuality {
    /// The bytes there are, in order.
    values: Vec<u8>,
    /// Bits each takes: 1, 2, 4 or 8.
    bits: usize,
    packed: Vec<u8>,
    len: usize,
}

impl PackedQuality {
    pub(crate) fn new(qual: &[u8]) -> Self {
        let mut code = [0u8; 256];
        for &q in qual {
            code[usize::from(q)] = 1;
        }
        let values: Vec<u8> = (0..=255).filter(|&q| code[usize::from(q)] == 1).collect();
        for (i, &q) in values.iter().enumerate() {
            code[usize::from(q)] = i as u8;
        }
        let bits = match values.len() {
            0..=2 => 1,
            3..=4 => 2,
            5..=16 => 4,
            _ => 8,
        };
        let byte = |some: &[u8]| {
            let codes = some.iter().enumerate();
            codes.fold(0, |b, (i, &q)| b | code[usize::from(q)] << (i * bits))
        };
        PackedQuality {
            packed: qual.chunks(8 / bits).map(byte).collect(),
            values,
            bits,
            len: qual.len(),
        }
    }

    /// Append those at `at` to `out`.
    pub(crate) fn extend_into(&self, at: Range<usize>, out: &mut Vec<u8>) {
        debug_assert!(at.end <= self.len);
        let per_byte = 8 / self.bits;
        let mask = u8::MAX >> (8 - self.bits);
        out.extend(at.map(|i| {
            let b = self.packed[i / per_byte] >> (i % per_byte * self.bits);
            self.values[usize::from(b & mask)]
        }));
    }
}

/// [`PackedQuality`], coded as well. Qualities repeat so much that this takes a third of
/// the space.
#[derive(Debug)]
pub(crate) struct HeldQuality {
    /// Without what is packed.
    head: PackedQuality,
    coded: Vec<u8>,
}

impl HeldQuality {
    pub(crate) fn new(qual: &[u8]) -> Result<Self> {
        let mut head = PackedQuality::new(qual);
        let coded = fqxv_rans::encode(&std::mem::take(&mut head.packed), fqxv_rans::Order::Zero)?;
        Ok(HeldQuality { head, coded })
    }

    /// About how many bytes this takes. The same qualities give the same number anywhere.
    pub(crate) fn size(&self) -> usize {
        self.coded.len()
    }

    pub(crate) fn open(self) -> Result<PackedQuality> {
        Ok(PackedQuality {
            packed: fqxv_rans::decode(&self.coded)?,
            ..self.head
        })
    }

    pub(crate) fn into_vec(self) -> Result<Vec<u8>> {
        let open = self.open()?;
        let mut out = Vec::with_capacity(open.len);
        open.extend_into(0..open.len, &mut out);
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn any_part_comes_back(
            kinds in 1usize..=256,
            picks in proptest::collection::vec(any::<prop::sample::Index>(), 0..700),
            ends in any::<[prop::sample::Index; 2]>(),
        ) {
            // Spread out, so that values are not their own codes.
            let qual: Vec<u8> = picks.iter().map(|p| (p.index(kinds) * 37 + 33) as u8).collect();
            let packed = HeldQuality::new(&qual).unwrap().open().unwrap();
            let mut ends = ends.map(|e| e.index(qual.len() + 1));
            ends.sort_unstable();
            let mut part = b"before".to_vec();
            packed.extend_into(ends[0]..ends[1], &mut part);
            prop_assert_eq!(&part[..6], b"before");
            prop_assert_eq!(&part[6..], &qual[ends[0]..ends[1]]);
            prop_assert_eq!(HeldQuality::new(&qual).unwrap().into_vec().unwrap(), qual);
        }
    }

    #[test]
    fn few_values_take_few_bits() {
        let of = |kinds: usize| {
            let qual: Vec<u8> = (0..6400).map(|i| 33 + (i % kinds) as u8).collect();
            PackedQuality::new(&qual).packed.len()
        };
        assert_eq!([1, 2, 3, 4].map(of), [800, 800, 1600, 1600]);
        assert_eq!([5, 16, 17, 40].map(of), [3200, 3200, 6400, 6400]);
        assert_eq!(PackedQuality::new(&[]).packed.len(), 0);
        // Mostly one value, as in reality.
        let qual: Vec<u8> = (0..64_000)
            .map(|i| if i % 10 == 0 { b':' } else { b'F' })
            .collect();
        assert!(HeldQuality::new(&qual).unwrap().size() < 64_000 / 8);
    }
}
