//! A stable radix sort of packed `u128` keys on their upper half.
//!
//! The overlap search groups a query's whole anchor set once per read
//! ([`find_overlaps`](crate::find_overlaps)), and at high coverage that set is large.
//! An anchor's key packs `(target, strand)` into the upper 64 bits and `(tpos, qpos)`
//! into the lower, so ordering by the upper half alone gathers the groups. That is a
//! fraction of the passes the whole key takes, and because it is stable each group keeps
//! the order its anchors were found in, which on a colinear overlap is already the order
//! the chainer wants.
//!
//! minimap2 radix-sorts throughout (`radix_sort_128x`); this is the same idea,
//! written clean-room for one packed-`u128` key.

use std::cell::RefCell;

thread_local! {
    /// Double-buffer scratch reused across calls, so a per-read sort does not
    /// allocate. Cleared and resized per call — never carries state between
    /// sorts, so the result stays a pure function of the input.
    static RADIX_SCRATCH: RefCell<Vec<u128>> = const { RefCell::new(Vec::new()) };
}

/// Sort `v` by the upper 64 bits of each key, keeping the order of keys that agree there.
///
/// Bytes that are the same in every key are not swept, so the number of passes follows
/// the range of the keys, not their width.
pub(crate) fn group_by_high(v: &mut [u128]) {
    // Below this the counting passes cost more than a comparison sort.
    if v.len() < 128 {
        v.sort_by_key(|x| x >> 64);
        return;
    }
    let first = v[0];
    let varies = v.iter().fold(0, |acc, &x| acc | (x ^ first));

    RADIX_SCRATCH.with(|cell| {
        let tmp = &mut *cell.borrow_mut();
        tmp.clear();
        tmp.resize(v.len(), 0);
        let (mut src, mut dst) = (&mut *v, &mut tmp[..]);
        let mut swapped = false;
        for shift in (64..128).step_by(8) {
            if (varies >> shift) & 0xff == 0 {
                continue;
            }
            let mut starts = [0usize; 256];
            for &x in src.iter() {
                starts[((x >> shift) & 0xff) as usize] += 1;
            }
            let mut sum = 0;
            for s in &mut starts {
                sum += std::mem::replace(s, sum);
            }
            for &x in src.iter() {
                let d = ((x >> shift) & 0xff) as usize;
                dst[starts[d]] = x;
                starts[d] += 1;
            }
            std::mem::swap(&mut src, &mut dst);
            swapped = !swapped;
        }
        // After an odd number of passes the result is in the scratch buffer.
        if swapped {
            dst.copy_from_slice(src);
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        /// The order of a stable comparison sort, on both sides of the small-input
        /// fallback, for keys of any shape and for keys shaped like packed anchors.
        #[test]
        fn matches_a_stable_comparison_sort(
            any_keys in proptest::collection::vec(any::<u128>(), 0..600),
            anchors in proptest::collection::vec((0u64..5000, any::<u64>()), 0..600),
        ) {
            let anchors = anchors.iter().map(|&(h, l)| (u128::from(h) << 64) | u128::from(l));
            for mut v in [any_keys, anchors.collect()] {
                let mut expect = v.clone();
                expect.sort_by_key(|x| x >> 64);
                group_by_high(&mut v);
                prop_assert_eq!(v, expect);
            }
        }
    }

    #[test]
    fn equal_groups_keep_their_order() {
        let v: Vec<u128> = (0..500).map(|i| (7 << 64) | (499 - i)).collect();
        let mut got = v.clone();
        group_by_high(&mut got);
        assert_eq!(got, v);
    }
}
