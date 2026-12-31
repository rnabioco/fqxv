//! Tests of the shared reference without the order of the spots.

use super::shared_static_tests as statics;
use super::shared_tests as shared;
use super::shared_tests::{Rng, interleaved, is_shared, pack};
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

/// [`shuffled`], with the reference built from `spots` spots before any is coded.
fn building_first(mut p: Params, spots: u64) -> Params {
    p.shared_reference.as_mut().unwrap().build_first_spots = spots;
    shuffled(p)
}

/// How many frames of a kind an archive has.
fn frames(archive: &[u8], kind: FrameKind) -> usize {
    let frames = shared::footer_of(archive).frames.unwrap();
    frames.iter().filter(|f| f.kind == kind as u8).count()
}

#[test]
fn a_reference_built_first_makes_it_smaller() {
    for g in 1..=4 {
        let input = shared::files(g, 6000, 60 + g as u64);
        let whole = interleaved(&input);
        let as_it_comes = pack(&input, shuffled(shared::params())).len();
        // From everything, and from about half: the rest are then coded as they come.
        for some in [u64::MAX, 2500] {
            let params = |threads| Params {
                threads,
                ..building_first(shared::params(), some)
            };
            let archive = pack(&input, params(2));
            assert!(archive.len() < as_it_comes, "group {g}, {some}");
            assert!(!info(&archive).keep_order);
            assert!(frames(&archive, FrameKind::Rewrite) <= usize::from(some == 2500));
            // What was held is coded in chunks of the first one's size, 1500 spots, which
            // blocks of three reads a spot do not divide.
            let chunks = if some == 2500 { 2 + 7 } else { 4 };
            assert!(g == 3 || frames(&archive, FrameKind::Extend) == chunks);
            for threads in [1, 7, 32] {
                assert!(
                    archive == pack(&input, params(threads)),
                    "{threads} threads"
                );
            }
            let out = unpack(&archive, 3);
            assert!(spots(&out, g) == spots(&whole, g), "group {g}, {some}");
            for (n, r) in records(&archive, 2).iter().enumerate() {
                let name = format!("r:{} {}:N:0", n / g, n % g + 1);
                assert_eq!(r.name, name.as_bytes());
            }
            verify_roundtrip(IoCursor::new(&archive[..]), 2).unwrap();
        }
        // The limit on memory ends it too.
        let mut p = building_first(shared::params(), u64::MAX);
        p.shared_reference.as_mut().unwrap().build_first_memory = 1;
        let archive = pack(&input, p);
        assert!(spots(&unpack(&archive, 2), g) == spots(&whole, g));
        assert!(archive != pack(&input, building_first(shared::params(), u64::MAX)));
    }
}

#[test]
fn one_chunk_is_coded_as_before() {
    let one = shared::files(2, 1500, 65);
    let archive = pack(&one, building_first(shared::params(), u64::MAX));
    assert!(is_shared(&archive));
    assert!(archive == pack(&one, shuffled(shared::params())));
    // One more block, and it is not.
    let more = shared::files(2, 1750, 65);
    let archive = pack(&more, building_first(shared::params(), u64::MAX));
    assert!(archive != pack(&more, shuffled(shared::params())));
    assert!(spots(&unpack(&archive, 2), 2) == spots(&interleaved(&more), 2));
}

#[test]
fn any_qualities_are_held() {
    for g in [1, 2] {
        // Four values, but for one block with a fifth, and coded from a table.
        let input = statics::files(g, 28_000 / g, 66, 16_100 / g..16_200 / g);
        let first = |threads| Params {
            threads,
            ..building_first(statics::params(g), 20_000 / g as u64)
        };
        let archive = pack(&input, first(2));
        let i = info(&archive);
        assert!(i.static_quality && i.static_quality_blocks > 0 && !i.keep_order);
        assert!(spots(&unpack(&archive, 2), g) == spots(&interleaved(&input), g));
        assert!(archive == pack(&input, first(1)) && archive == pack(&input, first(8)));

        // Forty, as from older instruments, most of them high.
        let mut r = Rng(67);
        let mut input = shared::files(g, 5000, 68);
        for f in &mut input {
            let mut line = 0;
            for b in f.iter_mut() {
                match *b {
                    b'\n' => line += 1,
                    _ if line % 4 == 3 && r.below(20) == 0 => *b = 34 + r.below(40) as u8,
                    _ => {}
                }
            }
        }
        let archive = pack(&input, building_first(statics::params(g), u64::MAX));
        assert!(!info(&archive).keep_order);
        let archive = [
            archive,
            pack(&input, building_first(shared::params(), u64::MAX)),
        ];
        assert_eq!(frames(&archive[1], FrameKind::Rewrite), 0);
        for a in archive {
            assert!(spots(&unpack(&a, 2), g) == spots(&interleaved(&input), g));
        }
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
    assert!(archive == pack(&input, building_first(shared::params(), u64::MAX)));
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
    // The reads of a spot share its number, and are told apart by their place in it.
    for (n, r) in records(&archive, 2).iter().enumerate() {
        assert_eq!(r.name, format!("{}/{}", n / 4 + 1, n % 4 + 1).as_bytes());
    }
}

#[test]
fn a_prefix_that_was_asked_for_names_the_reads() {
    let input = shared::files(2, 4000, 45);
    let params = Params {
        name_prefix: Some("GSM1".to_string()),
        ..shuffled(shared::params())
    };
    let archive = pack(&input, params);
    for (n, r) in records(&archive, 2).iter().enumerate() {
        assert_eq!(
            r.name,
            format!("GSM1.{}/{}", n / 2 + 1, n % 2 + 1).as_bytes()
        );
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
        let archive = pack(std::slice::from_ref(&input), shuffled(shared::params()));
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
        // Spots held together are named alike.
        let archive = pack(&[input], building_first(shared::params(), u64::MAX));
        for (i, r) in records(&archive, 2).iter().enumerate() {
            assert_eq!(r.name, (i + 1).to_string().as_bytes(), "from {from}");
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
    let whole = pack(
        std::slice::from_ref(&input),
        building_first(shared::params(), u64::MAX),
    )
    .len();
    let mut cut = input.clone();
    cut.truncate(input.len() - 150);
    for (threads, first) in [(1, 0), (8, 0), (1, 3000), (8, u64::MAX)] {
        let params = || Params {
            threads,
            ..building_first(shared::params(), first)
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

/// A file of few blocks is cut into more, for the sake of decoding, and one of many is not.
#[test]
fn few_large_blocks_are_split() {
    for g in 1..=3 {
        let input = shared::files(g, 1400, 70 + g as u64);
        let archive = |min_blocks, split_bases, threads| {
            let mut p = Params {
                threads,
                ..shuffled(shared::params())
            };
            let s = p.shared_reference.as_mut().unwrap();
            (s.min_blocks, s.split_bases) = (min_blocks, split_bases);
            pack(&input, p)
        };
        let as_read = archive(1, 1, 2);
        let own = info(&as_read).blocks;
        assert!(is_shared(&as_read) && own > 1);
        assert!(archive(own as usize, 1, 2) == as_read);
        // Too few bases for more blocks.
        assert!(archive(11, 1 << 26, 2) == as_read);

        let split = archive(11, 1, 2);
        assert_eq!(info(&split).blocks, 11);
        assert!(!info(&split).keep_order);
        assert!(archive(11, 1, 1) == split && archive(11, 1, 16) == split);
        assert!(spots(&unpack(&split, 3), g) == spots(&interleaved(&input), g));
        verify_roundtrip(IoCursor::new(&split[..]), 2).unwrap();
        // The same reads, in the same order.
        assert!(unpack(&split, 2) == unpack(&as_read, 2));
    }
}
