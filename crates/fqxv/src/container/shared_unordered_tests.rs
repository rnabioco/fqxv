//! Tests of the shared reference without the order of the spots.

use super::shared_static_tests as statics;
use super::shared_tests as shared;
use super::shared_tests::{Rng, interleaved, is_shared};
use super::*;
use std::io::Cursor as IoCursor;

/// What `--order shuffle` sets.
fn shuffled(p: Params) -> Params {
    Params {
        reorder: true,
        rescue: true,
        regenerate_names: true,
        ..p
    }
}

/// As [`shared::pack`], without its look at [`Stats::out_bytes`], which is a little off
/// for the clustered layout.
fn pack(files: &[Vec<u8>], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    let readers = files.iter();
    let readers = readers.map(|f| Box::new(&f[..]) as Box<dyn Read + Send>);
    compress_multi(readers.collect(), &mut out, params).unwrap();
    out
}

fn records(archive: &[u8], threads: usize) -> Vec<Record> {
    let mut out = Vec::new();
    decompress_records_select(archive, threads, StreamSelection::ALL, |r| out.push(r)).unwrap();
    out
}

/// Bases and qualities of each spot's reads, sorted.
fn spots(fastq: &[u8], g: usize) -> Vec<Vec<(&[u8], &[u8])>> {
    let lines: Vec<&[u8]> = fastq.split(|&b| b == b'\n').collect();
    let reads: Vec<_> = lines
        .as_chunks::<4>()
        .0
        .iter()
        .map(|r| (r[1], r[3]))
        .collect();
    let mut spots: Vec<_> = reads.chunks_exact(g).map(<[_]>::to_vec).collect();
    spots.sort_unstable();
    spots
}

fn unpack(archive: &[u8], threads: usize) -> Vec<u8> {
    let mut out = Vec::new();
    decompress(archive, &mut out, threads).unwrap();
    out
}

fn info(archive: &[u8]) -> Info {
    inspect(IoCursor::new(archive)).unwrap()
}

#[test]
fn keeps_every_spot_whole_and_numbers_them() {
    for g in 1..=4 {
        let input = shared::files(g, 4000, 20 + g as u64);
        let whole = interleaved(&input);
        let archive = pack(&input, shuffled(shared::params()));
        let i = info(&archive);
        assert!(i.shared_reference && i.reordered && i.regenerated_names);
        assert!(!i.keep_order);
        assert_eq!(i.reads, 4000 * g as u64);
        assert!(archive.len() < pack(&input, shared::params()).len());

        let out = unpack(&archive, 3);
        assert!(out != whole);
        assert!(spots(&out, g) == spots(&whole, g), "group {g}");
        // The names counted from 0, so they still do, over several chunks.
        for (n, r) in records(&archive, 2).iter().enumerate() {
            let name = format!("r:{} {}:N:0", n / g, n % g + 1);
            assert_eq!(r.name, name.as_bytes());
        }
        let mut split = vec![Vec::new(); g];
        decompress_split(&archive[..], &mut split, 2).unwrap();
        assert!(interleaved(&split) == out);

        // The same from a stream that is already interleaved.
        let mut one = Vec::new();
        let params = shuffled(shared::params());
        compress_interleaved(&whole[..], &mut one, params, g as u8).unwrap();
        assert!(one == archive);
    }
}

#[test]
fn the_same_bytes_at_any_thread_count() {
    let few = shared::files(1, 5000, 31);
    let table = statics::files(2, 14_000, 32, 0..0);
    // Nothing overlaps, so both fall back.
    let mut r = Rng(33);
    let scattered = |r: &mut Rng| {
        let read = |i| {
            let s = String::from_utf8(r.bases(100)).unwrap();
            format!("@s:{i}\n{s}\n+\n{}\n", "I".repeat(100))
        };
        (0..3000).map(read).collect::<String>().into_bytes()
    };
    let alone = vec![scattered(&mut r)];
    let pairs = vec![scattered(&mut r), scattered(&mut r)];
    for (input, params, uses) in [
        (few, shared::params(), true),
        (table, statics::params(2), true),
        (alone, shared::params(), false),
        (pairs, shared::params(), false),
    ] {
        let with = |threads| {
            let params = Params {
                threads,
                ..shuffled(params.clone())
            };
            pack(&input, params)
        };
        let one = with(1);
        assert_eq!(is_shared(&one), uses);
        for threads in [2, 3, 8, 32] {
            assert!(with(threads) == one, "{threads} threads");
        }
        let g = input.len();
        assert!(spots(&unpack(&one, 2), g) == spots(&interleaved(&input), g));
    }
}

/// Spots keep order and names where the reference does not pay, as they do by default.
#[test]
fn pairs_it_does_not_help_get_the_plain_layout() {
    let mut r = Rng(41);
    let mut file = || {
        let read = |i| {
            let s = String::from_utf8(r.bases(100)).unwrap();
            format!("@s:{i}\n{s}\n+\n{}\n", "I".repeat(100))
        };
        (0..4000).map(read).collect::<String>().into_bytes()
    };
    let input = [file(), file()];
    let archive = pack(&input, shuffled(shared::params()));
    assert!(archive == pack(&input, shared::params()));
    assert!(unpack(&archive, 2) == interleaved(&input));
}

#[test]
fn order_and_names_are_kept_unless_asked() {
    let input = shared::files(2, 3000, 42);
    let plain = pack(&input, shared::params());
    assert!(is_shared(&plain));
    // Allowing any order does not drop it, alone or in pairs: names would cost more.
    let any = |p| Params {
        reorder: true,
        rescue: true,
        ..p
    };
    assert!(pack(&input, any(shared::params())) == plain);
    let one = &input[..1];
    assert!(pack(one, any(shared::params())) == pack(one, shared::params()));
    let kept = Params {
        keep_order: true,
        ..shuffled(shared::params())
    };
    assert!(pack(one, kept.clone()) == pack(one, shared::params()));
    assert!(pack(&input, kept) == plain);
}

/// As from a single-cell run: a barcode read, a cDNA read and two index reads.
#[test]
fn spots_of_unlike_reads_stay_whole() {
    let mut r = Rng(50);
    let genome = r.bases(20_000);
    let mut files = vec![String::new(); 4];
    for i in 0..5000 {
        let at = r.below(genome.len() - 90);
        let cdna = genome[at..at + 90].to_vec();
        let spot = [r.bases(28), cdna, r.bases(10), r.bases(10)];
        for (j, (f, s)) in files.iter_mut().zip(spot).enumerate() {
            let q: String = s.iter().map(|_| ['F', ':'][r.below(2)]).collect();
            let s = String::from_utf8(s).unwrap();
            // Coordinates, so that names do not count.
            let (x, y) = (r.below(30_000), i / 7);
            f.push_str(&format!("@A:1:{y}:{x} {}:N:0\n{s}\n+\n{q}\n", j + 1));
        }
    }
    let input: Vec<_> = files.into_iter().map(String::into_bytes).collect();
    let archive = pack(&input, shuffled(shared::params()));
    assert!(is_shared(&archive) && !info(&archive).keep_order);
    assert!(spots(&unpack(&archive, 3), 4) == spots(&interleaved(&input), 4));
    // The reads of a spot share its number.
    for (n, r) in records(&archive, 2).iter().enumerate() {
        assert_eq!(r.name, (n / 4 + 1).to_string().as_bytes());
    }
}

#[test]
fn every_entry_point_takes_it() {
    let input = shared::files(1, 4000, 43);
    let params = || shuffled(shared::params());
    let archive = pack(&input, params());
    assert!(!info(&archive).keep_order);
    let (mut a, mut b) = (Vec::new(), Vec::new());
    compress(&input[0][..], &mut a, params()).unwrap();
    compress_auto(&input[0][..], &mut b, params()).unwrap();
    assert!(a == archive);
    assert!(spots(&unpack(&b, 2), 1) == spots(&input[0], 1));
    assert!(!info(&b).keep_order);
}

/// Names that stop counting, in the first chunk or a later one, give way to numbers.
#[test]
fn names_that_do_not_count_become_numbers() {
    for (from, kept) in [(0, 0), (700, 0), (3600, 3500)] {
        let input = shared::files(1, 5000, 44);
        let mut seen = 0;
        let lines = input[0].split_inclusive(|&b| b == b'\n').enumerate();
        let input: Vec<u8> = lines
            .flat_map(|(i, l)| {
                if i % 4 != 0 {
                    return l.to_vec();
                }
                seen += 1;
                // From here on every number comes twice.
                let n = if seen > from { seen / 2 } else { seen };
                format!("@x.{n}\n").into_bytes()
            })
            .collect();
        let archive = pack(&[input], shuffled(shared::params()));
        assert!(!info(&archive).keep_order);
        for (i, r) in records(&archive, 2).iter().enumerate() {
            let n = i + 1;
            let want = if i < kept {
                format!("x.{n}")
            } else {
                n.to_string()
            };
            assert_eq!(r.name, want.as_bytes(), "from {from}");
        }
    }
}

#[test]
fn a_quality_table_goes_with_it() {
    for g in [1, 2] {
        let input = statics::files(g, 28_000 / g, 45, 0..0);
        let archive = pack(&input, shuffled(statics::params(g)));
        let i = info(&archive);
        assert!(i.shared_reference && i.static_quality && !i.keep_order);
        assert_eq!(i.static_quality_blocks, i.blocks);
        let out = unpack(&archive, 2);
        assert!(spots(&out, g) == spots(&interleaved(&input), g));

        verify(IoCursor::new(&archive[..]), 2).unwrap();
        verify_roundtrip(IoCursor::new(&archive[..]), 2).unwrap();
        let mut rec = Vec::new();
        let r = decompress_recover(IoCursor::new(&archive[..]), &mut rec, 2).unwrap();
        assert!(r.blocks_skipped == 0 && rec == out);
    }
}

#[test]
fn reads_too_short_to_place_are_clustered() {
    let mut r = Rng(46);
    let kinds: Vec<Vec<u8>> = (0..50).map(|_| r.bases(22)).collect();
    let read = |i| {
        let s = std::str::from_utf8(&kinds[r.below(50)]).unwrap();
        format!("@m.{i}\n{s}\n+\n{}\n", "I".repeat(22))
    };
    let input = (0..5000).map(read).collect::<String>().into_bytes();
    let params = shuffled(shared::params());
    let clustered = Params {
        shared_reference: None,
        ..params.clone()
    };
    let archive = pack(std::slice::from_ref(&input), params);
    assert!(archive == pack(std::slice::from_ref(&input), clustered));
    assert!(spots(&unpack(&archive, 2), 1) == spots(&input, 1));
}

#[test]
fn the_bit_needs_the_reference() {
    let archive = pack(&shared::files(1, 2500, 47), shuffled(shared::params()));
    assert_eq!(archive[6], 0x88);
    // Numbered names never take the compact form, nor its bit.
    let compact = Params {
        compact_names: Some(true),
        ..shuffled(shared::params())
    };
    assert!(pack(&shared::files(1, 2500, 47), compact) == archive);
    for bits in [0x80, 0x81, 0x8c] {
        let mut bad = archive.clone();
        bad[6] = bits;
        let crc = crc32c(&bad[..HEADER_PREFIX_LEN]);
        bad[HEADER_PREFIX_LEN..HEADER_LEN].copy_from_slice(&crc.to_le_bytes());
        let e = decompress(&bad[..], Vec::new(), 1).unwrap_err();
        assert!(e.to_string().contains("upgrade fqxv"), "{bits:#x}: {e}");
    }
}

#[test]
fn it_is_refused_with_encryption() {
    let params = Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"p".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..shuffled(shared::params())
    };
    let input = shared::files(1, 100, 48);
    let e = compress(&input[0][..], Vec::new(), params).unwrap_err();
    assert!(e.to_string().contains("not supported"), "{e}");
}

#[test]
fn errors_end_compression() {
    use super::tests::FailsAfter;
    let input = shared::files(1, 6000, 49).remove(0);
    let whole = pack(std::slice::from_ref(&input), shuffled(shared::params())).len();
    let mut cut = input.clone();
    cut.truncate(input.len() - 150);
    for threads in [1, 8] {
        let params = || Params {
            threads,
            ..shuffled(shared::params())
        };
        let run = |input: Vec<u8>, left: usize| {
            let (tx, rx) = std::sync::mpsc::channel();
            let params = params();
            std::thread::spawn(move || {
                let r = compress(&input[..], FailsAfter { left }, params);
                let _ = tx.send(r.map(|_| ()).map_err(|e| e.to_string()));
            });
            let r = rx.recv_timeout(std::time::Duration::from_secs(60));
            r.expect("no return").expect_err("it has to fail")
        };
        for left in [0, whole / 4, whole / 2, whole * 9 / 10] {
            let said = run(input.clone(), left);
            assert!(said.contains("no space left"), "{said}");
        }
        let said = run(cut.clone(), usize::MAX);
        assert!(!said.contains("compression stopped"), "{said}");
    }
}
