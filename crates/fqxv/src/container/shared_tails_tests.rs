//! Tests of short reads that run past their insert, into an adapter.

use super::shared_static_tests as statics;
use super::shared_tests::{
    Rng, files as untailed, fix_crc, interleaved, is_frame, join, pack, params, payload_of, pieces,
};
use super::*;
use fqxv_dna::revcomp;
use std::io::Cursor as IoCursor;
use std::ops::Range;

const TAILED: u64 = crate::feature::SHARED_REFERENCE | crate::feature::READ_TAILS;

const AFTER: [&[u8]; 2] = [
    b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACTTAGGCATCTCGTATGCCGTCTTCTGCTTG",
    b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
];

/// `g` files of reads, the first two of them the ends of inserts of up to 250 bases. The
/// others have an index each. Some lengths vary, some bases are unusual, and some inserts
/// are from nowhere. With `four`, qualities have four values that follow the bases.
fn files(g: usize, spots: usize, seed: u64, four: bool) -> Vec<Vec<u8>> {
    let mut r = Rng(seed);
    let genome = r.bases(30_000);
    let mut out = vec![Vec::new(); g];
    for i in 0..spots {
        let n = r.below(250);
        let at = r.below(genome.len() - n);
        let mut insert = genome[at..at + n].to_vec();
        if i % 40 == 0 {
            insert = r.bases(n);
        }
        for (j, f) in out.iter_mut().enumerate() {
            let mut s = match j {
                0 => [&insert, AFTER[0]].concat(),
                1 => [&revcomp(&insert), AFTER[1]].concat(),
                _ => b"ACGTTGCA".to_vec(),
            };
            let len = match (j, i % 9) {
                (0 | 1, 0) => r.below(100),
                (0 | 1, _) => 100,
                _ => 8,
            };
            s.resize(len, b'G');
            if i % 31 == 0 && len > 20 {
                s[5] = b'N';
                s[6] = b'.';
                s[10..15].make_ascii_lowercase();
            }
            if r.below(3) == 0 && len > 0 {
                s[r.below(len)] = b'A';
            }
            let q: Vec<u8> = s
                .iter()
                .map(|b| match b {
                    _ if !four => b"5?IIIIII"[r.below(8)],
                    b'C' => b':',
                    b'G' => b',',
                    b'N' => b'#',
                    _ => b'F',
                })
                .collect();
            f.extend_from_slice(format!("@r:{i} {}:N:0\n", j + 1).as_bytes());
            for part in [&s[..], b"\n+\n", &q, b"\n"] {
                f.extend_from_slice(part);
            }
        }
    }
    out
}

/// The same settings for readers that do not know of tails.
fn without(mut p: Params) -> Params {
    p.shared_reference.as_mut().unwrap().read_tails = false;
    p
}

fn building_first(mut p: Params, spots: u64) -> Params {
    p.shared_reference.as_mut().unwrap().build_first_spots = spots;
    p
}

fn shuffled(p: Params) -> Params {
    Params {
        reorder: true,
        rescue: true,
        regenerate_names: true,
        ..p
    }
}

fn features(archive: &[u8]) -> u64 {
    peek(archive).unwrap().required_features
}

fn unpack(archive: &[u8], opts: impl Into<DecodeOptions>) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    decompress(archive, &mut out, opts)?;
    Ok(out)
}

fn recover(archive: &[u8]) -> (Vec<u8>, Recovery) {
    let mut out = Vec::new();
    let rec = decompress_recover(IoCursor::new(archive), &mut out, 2).unwrap();
    (out, rec)
}

/// The records of a FASTQ stream.
fn records(fastq: &[u8]) -> Vec<Vec<u8>> {
    let lines: Vec<&[u8]> = fastq.split_inclusive(|&b| b == b'\n').collect();
    lines.chunks(4).map(<[&[u8]]>::concat).collect()
}

#[test]
fn round_trips_for_every_group_size() {
    for g in 1..=4 {
        let input = files(g, 4000, g as u64, false);
        let whole = interleaved(&input);
        for p in [params(), building_first(params(), 3000)] {
            let archive = pack(&input, p.clone());
            assert_eq!(features(&archive), TAILED, "group {g}");
            let old = pack(&input, without(p.clone()));
            assert_eq!(features(&old), crate::feature::SHARED_REFERENCE);
            assert!(archive.len() < old.len());
            assert!(unpack(&old, 2).unwrap() == whole);
            for threads in [1, 5] {
                assert!(unpack(&archive, threads).unwrap() == whole, "group {g}");
                let p = Params {
                    threads,
                    ..p.clone()
                };
                assert!(pack(&input, p) == archive);
            }
            let mut split = vec![Vec::new(); g];
            decompress_split(&archive[..], &mut split, 2).unwrap();
            assert!(split == input);
            let reads = verify_roundtrip(IoCursor::new(&archive), 2).unwrap();
            assert_eq!(reads, 4000 * g as u64);
        }
    }
}

#[test]
fn nothing_changes_where_nothing_is_found() {
    for g in 1..=3 {
        let input = untailed(g, 4000, 50 + g as u64);
        for p in [params(), shuffled(params())] {
            let archive = pack(&input, p.clone());
            assert_eq!(
                features(&archive) & TAILED,
                TAILED & !crate::feature::READ_TAILS
            );
            assert!(archive == pack(&input, without(p)));
        }
    }
}

#[test]
fn spots_can_lose_their_order() {
    for g in [1, 2, 3] {
        let input = files(g, 4000, 10 + g as u64, false);
        let archive = pack(&input, shuffled(params()));
        assert_eq!(features(&archive), TAILED | crate::feature::UNORDERED);
        assert!(archive.len() < pack(&input, without(shuffled(params()))).len());
        let first = shuffled(building_first(params(), 3000));
        for (p, archive) in [
            (shuffled(params()), &archive),
            (first.clone(), &pack(&input, first)),
        ] {
            for threads in [1, 7] {
                let p = Params {
                    threads,
                    ..p.clone()
                };
                assert!(pack(&input, p) == *archive);
            }
            // Bases and qualities of each spot.
            let spots = |fastq: &[u8]| {
                let lines: Vec<Vec<u8>> =
                    fastq.split(|&b| b == b'\n').map(<[u8]>::to_vec).collect();
                let reads = lines.as_chunks::<4>().0.iter();
                let reads: Vec<_> = reads.map(|r| [r[1].clone(), r[3].clone()]).collect();
                let mut spots: Vec<_> = reads.chunks(g).map(<[_]>::to_vec).collect();
                spots.sort_unstable();
                spots
            };
            assert!(spots(&unpack(archive, 3).unwrap()) == spots(&interleaved(&input)));
        }
    }
}

#[test]
fn qualities_go_by_the_mismatches_in_tails() {
    let input = files(2, 14_000, 20, true);
    let p = statics::params(2);
    let archive = pack(&input, p.clone());
    assert_ne!(features(&archive) & crate::feature::READ_TAILS, 0);
    assert_ne!(features(&archive) & crate::feature::STATIC_QUALITY, 0);
    for threads in [1, 4] {
        assert!(unpack(&archive, threads).unwrap() == interleaved(&input));
    }
    assert!(archive.len() < pack(&input, without(p)).len());
}

#[test]
fn row_groups_can_be_read_in_any_order() {
    let input = files(2, 4000, 21, false);
    let archive = pack(&input, params());
    assert_eq!(features(&archive), TAILED);
    let whole = interleaved(&input);
    let lines: Vec<&[u8]> = whole.split(|&b| b == b'\n').collect();
    let index = Index::read(IoCursor::new(&archive)).unwrap();
    let fetch = |r: Range<u64>| Ok(archive[r.start as usize..r.end as usize].to_vec());
    let groups = index.groups().len();
    let mut reader = SequenceReader::new(&archive[..], index, None).unwrap();
    for g in (0..groups).rev().chain([groups / 2, 0, groups - 1]) {
        let reads = lines[2000 * g..].as_chunks::<4>().0.iter().take(500);
        let seq: Vec<u8> = reads.clone().flat_map(|r| r[1]).copied().collect();
        let qual: Vec<u8> = reads.flat_map(|r| r[3]).copied().collect();
        assert!(reader.sequence(g, fetch).unwrap().1 == seq);
        let block = reader.block(g, fetch).unwrap();
        assert!((block.sequence, block.quality) == (seq, qual));
    }
}

#[test]
fn encrypted_archives_have_tails_too() {
    let input = files(2, 4000, 22, false);
    let secret = Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"correct horse".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..params()
    };
    let archive = pack(&input, secret);
    assert_eq!(features(&archive), TAILED | crate::feature::ENCRYPTED);
    let key = DecodeOptions {
        threads: 3,
        password: Some(b"correct horse".to_vec()),
        ..DecodeOptions::default()
    };
    assert!(unpack(&archive, key).unwrap() == interleaved(&input));
}

#[test]
fn recovery_never_writes_wrong_reads() {
    let input = files(2, 4000, 23, false);
    let whole = interleaved(&input);
    let archive = pack(&input, params());
    assert_eq!(features(&archive), TAILED);
    // With the footer and without it.
    for cut in [0, 5] {
        let (out, rec) = recover(&archive[..archive.len() - cut]);
        assert!(out == whole);
        assert_eq!((rec.blocks_skipped, rec.frames_lost), (0, 0));
    }
    let all: std::collections::HashSet<Vec<u8>> = records(&whole).into_iter().collect();
    let (head, mid, tail) = pieces(&archive);
    let mut r = Rng(24);
    let mut kept = 0;
    for i in 0..mid.len() {
        for whole_crc in [false, true] {
            let mut bad = mid.clone();
            let at = payload_of(&bad[i]);
            // Too much for the parity of a frame.
            for _ in 0..if is_frame(&bad[i]) { 60 } else { 1 } {
                bad[i][at.start + r.below(at.len())] ^= 1 << r.below(8);
            }
            if whole_crc {
                fix_crc(&mut bad[i]);
            }
            let bad = join(&head, &bad, &tail);
            let (out, _) = recover(&bad);
            let out = records(&out);
            assert!(out.iter().all(|r| all.contains(r)), "piece {i}");
            kept += out.len();
            // And without recovery it is an error, or the damage did not matter.
            assert!(unpack(&bad, 2).map_or(true, |o| o == whole), "piece {i}");
        }
    }
    assert!(kept > 0);
}

#[test]
fn the_bit_needs_a_reference_and_is_refused_by_older_readers() {
    let archive = pack(&files(2, 4000, 25, false), params());
    let h = read_header(&mut &archive[..]).unwrap();
    // What a release without the bit in `KNOWN_FEATURES` makes of it.
    assert_ne!(h.required_features & crate::feature::READ_TAILS, 0);
    let crc_at = h.header_len as usize - CRC_LEN;
    let with = |bits: u64| {
        let mut bad = archive.clone();
        bad[6..14].copy_from_slice(&bits.to_le_bytes());
        let crc = crc32c(&bad[..crc_at]);
        bad[crc_at..crc_at + CRC_LEN].copy_from_slice(&crc.to_le_bytes());
        read_header(&mut &bad[..])
    };
    assert!(with(TAILED).is_ok());
    for bits in [
        crate::feature::READ_TAILS,
        TAILED | crate::feature::GROUPED,
        TAILED | 1 << 63,
    ] {
        assert!(matches!(with(bits), Err(Error::UnsupportedFeature(_))));
    }
}
