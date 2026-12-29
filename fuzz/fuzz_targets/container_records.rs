#![no_main]
//! Fuzz the container's record readers: with no stream selected, with a selection taken
//! from the input (serially and through the parallel visitor), and split into mates. Each
//! must return `Ok`/`Err` on any input, never panic or abort, and those that succeed must
//! agree on the read count.
//!
//! One selection an input, because all eight would decode it some sixteen times. Seed it
//! as `container`, from which it is apart so that neither slows the other.

use fqxv::StreamSelection;
use libfuzzer_sys::fuzz_target;
use std::io::{Cursor, sink};

fuzz_target!(|data: &[u8]| {
    let opts = fqxv::DecodeOptions {
        threads: 1,
        // A few bytes can state a repetitive reference of any length.
        max_reference: Some(1 << 22),
        ..Default::default()
    };
    let Ok(info) = fqxv::peek(data) else {
        return;
    };
    let mut reads = None;
    let mut agree = |got: u64, what: &str| {
        let first = *reads.get_or_insert(got);
        assert_eq!(got, first, "{what}");
    };
    let bits = data.iter().fold(0u8, |sum, b| sum.wrapping_add(*b));
    let sel = StreamSelection {
        names: bits & 1 != 0,
        sequence: bits & 2 != 0,
        quality: bits & 4 != 0,
    };
    for sel in [StreamSelection::NONE, sel] {
        let mut seen = 0;
        let count = |_: fqxv::Record| seen += 1;
        if fqxv::decompress_records_select(data, opts.clone(), sel, count).is_ok() {
            agree(seen, "serial");
        }
    }
    let visit = |n: &mut u64, _: u64, _: fqxv::RecordRef<'_>| {
        *n += 1;
        Ok(())
    };
    let add = |a, b| a + b;
    let par = fqxv::decompress_records_par_select(data, opts.clone(), sel, || 0, visit, add);
    if let Ok((n, _)) = par {
        agree(n, "parallel");
    }
    let mut mates: Vec<_> = (0..info.group_size).map(|_| sink()).collect();
    if let Ok(stats) = fqxv::decompress_split(Cursor::new(data), &mut mates, opts) {
        agree(stats.reads, "split");
    }
});
