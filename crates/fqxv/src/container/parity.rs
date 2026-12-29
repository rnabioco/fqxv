//! Parity of a reference frame, which rebuilds a short damaged run of its payload.
//!
//! The payload is cut into [`SEGMENTS`] segments of equal length, to within a byte. After
//! it come the XOR of the even segments, the XOR of the odd ones, and the CRC-32C of
//! every segment:
//!
//! ```text
//! [p] even parity  [p] odd parity  [64 x 4] CRC-32C of each segment (LE)
//! ```
//!
//! where `p` is a 64th of the payload, rounded up; a segment one byte shorter counts as
//! ending in a zero. The checksums say which segments are damaged, and one of each half
//! can be rebuilt. A run no longer than the shortest segment touches at most two
//! neighbours, which are in different halves. The order matters where such a run crosses
//! the payload's end: it can only reach the last segment, which is odd, and the parity of
//! the even ones, which is then not needed.
//!
//! In an encrypted archive all of this is over the sealed payload, so that repairing it
//! takes no passphrase and the parity reveals nothing.

use super::*;

/// Segments a payload is cut into.
const SEGMENTS: usize = 64;

/// Bytes of parity for a payload of `len` bytes.
pub(crate) fn parity_len(len: u64) -> u64 {
    2 * len.div_ceil(SEGMENTS as u64) + 4 * SEGMENTS as u64
}

/// Where segment `i` of a payload of `len` bytes starts. `i` may be [`SEGMENTS`].
fn start(len: usize, i: usize) -> usize {
    (len as u128 * i as u128 / SEGMENTS as u128) as usize
}

fn xor_into(acc: &mut [u8], bytes: &[u8]) {
    for (a, b) in acc.iter_mut().zip(bytes) {
        *a ^= b;
    }
}

/// The parity of the payload that `head` and `body` make up, and the payload's CRC-32C.
pub(crate) fn parity_of(head: &[u8], body: &[u8]) -> (Vec<u8>, u32) {
    let len = head.len() + body.len();
    let p = len.div_ceil(SEGMENTS);
    let mut out = vec![0u8; 2 * p];
    let mut whole = crc32c(&[]);
    for i in 0..SEGMENTS {
        let (from, to) = (start(len, i), start(len, i + 1));
        let acc = &mut out[(i % 2) * p..][..p];
        // The part of the segment in `head`, then the part in `body`.
        let cut = head.len().clamp(from, to);
        let a = &head[from.min(head.len())..cut.min(head.len())];
        let b = &body[cut.saturating_sub(head.len())..to.saturating_sub(head.len())];
        xor_into(acc, a);
        xor_into(&mut acc[a.len()..], b);
        let mut h = Hasher::new();
        h.update(a);
        h.update(b);
        let crc = h.finalize();
        whole = crc32c_combine(whole, crc, (to - from) as u64);
        out.extend_from_slice(&crc.to_le_bytes());
    }
    (out, whole)
}

/// Rebuild the damaged segments of `payload`, whose CRC-32C should be `crc`. Returns
/// whether it is whole now. If not, it is of no use.
pub(crate) fn repair(payload: &mut [u8], parity: &[u8], crc: u32) -> bool {
    // Before the segments' checksums, which may themselves be what is damaged.
    if crc_holds(crc32c(payload), crc) {
        return true;
    }
    let len = payload.len();
    if parity.len() as u64 != parity_len(len as u64) {
        return false;
    }
    let p = len.div_ceil(SEGMENTS);
    let (sums, table) = parity.split_at(2 * p);
    for half in 0..2 {
        let segments = || (half..SEGMENTS).step_by(2);
        let mut bad = segments().filter(|&i| {
            let stored = table[4 * i..4 * i + 4].try_into().expect("4 bytes");
            let own = crc32c(&payload[start(len, i)..start(len, i + 1)]);
            !crc_holds(own, u32::from_le_bytes(stored))
        });
        let Some(lost) = bad.next() else { continue };
        if bad.next().is_some() {
            return false;
        }
        let mut acc = sums[half * p..][..p].to_vec();
        for i in segments().filter(|&i| i != lost) {
            xor_into(&mut acc, &payload[start(len, i)..start(len, i + 1)]);
        }
        let own = &mut payload[start(len, lost)..start(len, lost + 1)];
        own.copy_from_slice(&acc[..own.len()]);
    }
    crc_holds(crc32c(payload), crc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn a_run_as_long_as_a_segment_is_rebuilt(
            payload in proptest::collection::vec(any::<u8>(), 1..3000),
            cut in any::<prop::sample::Index>(),
            at in any::<prop::sample::Index>(),
            noise in 1..=255u8,
        ) {
            let cut = cut.index(payload.len() + 1);
            let (parity, crc) = parity_of(&payload[..cut], &payload[cut..]);
            prop_assert_eq!(crc, crc32c(&payload));
            prop_assert_eq!(parity.len() as u64, parity_len(payload.len() as u64));
            // Anywhere in the payload or the parity, or across the two.
            let mut disk = [&payload[..], &parity].concat();
            let run = payload.len() / SEGMENTS;
            let at = at.index(disk.len() - run + 1);
            for b in &mut disk[at..at + run] {
                *b ^= noise;
            }
            let (got, parity) = disk.split_at_mut(payload.len());
            prop_assert!(repair(got, parity, crc));
            prop_assert_eq!(&got[..], &payload[..]);
        }

        #[test]
        fn a_repair_is_right_or_refused(
            payload in proptest::collection::vec(any::<u8>(), 0..1000),
            hits in proptest::collection::vec((any::<prop::sample::Index>(), any::<u8>()), 0..6),
        ) {
            let (parity, crc) = parity_of(&payload, &[]);
            let mut disk = [&payload[..], &parity].concat();
            for (at, x) in hits {
                let n = disk.len();
                disk[at.index(n)] ^= x;
            }
            let (got, parity) = disk.split_at_mut(payload.len());
            if repair(got, parity, crc) {
                prop_assert_eq!(&got[..], &payload[..]);
            }
        }
    }

    #[test]
    fn two_segments_of_one_half_are_too_many() {
        let payload: Vec<u8> = (0..6400u32).map(|i| (i * 7) as u8).collect();
        let (parity, crc) = parity_of(&payload, &[]);
        let hit = |segments: &[usize]| {
            let mut bad = payload.clone();
            for s in segments {
                bad[100 * s + 5] ^= 1;
            }
            repair(&mut bad, &parity, crc) && bad == payload
        };
        assert!(hit(&[]) && hit(&[3]) && hit(&[3, 40]));
        assert!(!hit(&[3, 41]));
        let mut bad = payload.clone();
        bad[0] ^= 1;
        assert!(!repair(&mut bad, &parity[1..], crc));
    }
}
