#![no_main]
//! Fuzz the read-length arrays in their coded forms.

use fqxv_bytes::{Reader, ReaderError};
use libfuzzer_sys::fuzz_target;

struct Bad;

impl ReaderError for Bad {
    fn truncated() -> Self {
        Bad
    }
    fn bad_varint() -> Self {
        Bad
    }
    fn oversized() -> Self {
        Bad
    }
}

fuzz_target!(|data: &[u8]| {
    // Bounded as the codecs bound it.
    let given = [3, 1, 4, 1, 5];
    let _ = fqxv_range::lens::read(&mut Reader::<Bad>::new(data), 1 << 20, Some(&given));
    let _ = fqxv_range::lens::total(&mut Reader::<Bad>::new(data));
});
