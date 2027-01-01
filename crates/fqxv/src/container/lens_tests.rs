//! Tests of coded read lengths ([`crate::feature::CODED_LENS`]) in the container.

use super::shared_tests::{Rng, interleaved, pack, unpack};
use super::*;
use std::io::Cursor as IoCursor;

const BIT: u64 = crate::feature::CODED_LENS;

/// `g` files of `spots` reads cut from one genome, of lengths drawn from `lens`.
fn files(g: usize, spots: usize, lens: std::ops::Range<usize>, quals: &[u8]) -> Vec<Vec<u8>> {
    let mut r = Rng(11);
    let genome: Vec<u8> = (0..30_000).map(|_| b"ACGT"[r.below(4)]).collect();
    let mut out = vec![Vec::new(); g];
    for i in 0..spots {
        for (j, f) in out.iter_mut().enumerate() {
            let len = lens.start + r.below(lens.len().max(1));
            let at = r.below(genome.len() - len);
            let q: Vec<u8> = (0..len).map(|_| quals[r.below(quals.len())]).collect();
            f.extend_from_slice(format!("@r:{i} {}:N:0\n", j + 1).as_bytes());
            f.extend_from_slice(&genome[at..at + len]);
            f.extend_from_slice(b"\n+\n");
            f.extend_from_slice(&q);
            f.push(b'\n');
        }
    }
    out
}

const WIDE: &[u8] = b"!#,5:<FIJ";

fn header(archive: &[u8]) -> Header {
    read_header(&mut &archive[..]).expect("header")
}

fn params() -> Params {
    Params {
        // Enough that the first block alone shows the saving.
        block_reads: 6000,
        threads: 2,
        ..Params::default()
    }
}

fn with(coded_lens: u8, p: Params) -> Params {
    Params {
        coded_lens: Some(coded_lens),
        ..p
    }
}

/// The reads of an archive through each way of reading a part of it.
fn check_every_reader(a: &[u8], want: &[u8]) {
    assert_eq!(unpack(a).expect("decompress"), want);
    let fields: Vec<&[u8]> = want.split(|&b| b == b'\n').collect();
    let column = |i: usize| -> Vec<&[u8]> {
        fields
            .as_chunks::<4>()
            .0
            .iter()
            .map(|r| r[i])
            .collect::<Vec<_>>()
    };
    for (selection, i) in [
        (
            StreamSelection {
                names: false,
                sequence: false,
                quality: true,
            },
            3,
        ),
        (
            StreamSelection {
                names: false,
                sequence: true,
                quality: false,
            },
            1,
        ),
    ] {
        let mut got = Vec::new();
        decompress_records_select(a, DecodeOptions::default(), selection, |r| {
            got.push(if i == 3 { r.qual } else { r.seq });
        })
        .expect("select");
        assert_eq!(got, column(i));
    }
}

/// Quality and sequence of every row group, fetched on their own.
fn check_projection(a: &[u8], want: &[u8]) {
    let index = Index::read(IoCursor::new(a)).expect("index");
    let fetch = |r: std::ops::Range<u64>| Ok(a[r.start as usize..r.end as usize].to_vec());
    let mut reader = SequenceReader::new(IoCursor::new(a), index.clone(), None).expect("reader");
    let mut quals = Vec::new();
    for g in 0..index.groups().len() {
        let (lens, q) = reader.quality(g, fetch).expect("quality");
        assert_eq!(lens.iter().map(|&l| l as usize).sum::<usize>(), q.len());
        quals.extend(q);
    }
    let expected: Vec<u8> = want
        .split(|&b| b == b'\n')
        .collect::<Vec<_>>()
        .as_chunks::<4>()
        .0
        .iter()
        .flat_map(|r| r[3].to_vec())
        .collect();
    assert_eq!(quals, expected);
}

/// `p` with the lengths coded and not, and the coded archive, which has to be the
/// smaller, the same at any thread count and readable by every reader.
fn check(files: &[Vec<u8>], p: Params) -> Vec<u8> {
    let g = files.len() as u8;
    let plain = pack(files, with(0, p.clone()));
    assert_eq!(header(&plain).required_features & BIT, 0);
    let coded = pack(files, with(g, p.clone()));
    assert_ne!(header(&coded).required_features & BIT, 0);
    assert!(coded.len() < plain.len(), "{} {}", coded.len(), plain.len());
    let one = pack(
        files,
        with(
            g,
            Params {
                threads: 1,
                ..p.clone()
            },
        ),
    );
    assert_eq!(coded, one);
    // Left to itself, the writer comes to the same on this much input.
    let auto = pack(files, p);
    assert_eq!(auto, coded);
    coded
}

#[test]
fn short_reads_of_uneven_length() {
    for g in [1, 2] {
        let f = files(g, 8000, 18..40, WIDE);
        let a = check(&f, params());
        check_every_reader(&a, &interleaved(&f));
        check_projection(&a, &interleaved(&f));
    }
}

#[test]
fn a_quality_stream_without_lengths_asks_for_them() {
    let f = files(1, 8000, 18..40, WIDE);
    let a = pack(&f, params());
    let index = Index::read(IoCursor::new(&a[..])).expect("index");
    let stream = |s| {
        let r = index.groups()[0].stream_range(s);
        &a[r.start as usize..r.end as usize]
    };
    let (quality, sequence) = (stream(Stream::Quality), stream(Stream::Sequence));
    assert!(quality_needs_sequence(quality));
    assert!(decode_quality(quality).is_err());
    let (lens, bases) = decode_sequence(sequence).expect("sequence");
    assert!(decode_quality_with_seq(quality, &bases).is_err());
    assert!(decode_quality_with_lens(quality, &lens[1..], &bases).is_err());
    let (got, q) = decode_quality_with_lens(quality, &lens, &bases).expect("quality");
    assert_eq!((got, q.len()), (lens, bases.len()));
}

#[test]
fn equal_lengths_are_stored_as_before() {
    let f = files(1, 8000, 30..31, WIDE);
    let auto = pack(&f, params());
    assert_eq!(auto, pack(&f, with(0, params())));
    assert_eq!(header(&auto).required_features & BIT, 0);
}

#[test]
fn lengths_that_would_save_little_are_left_as_they_are() {
    // Too few reads to save the least that is worth a new reader, and long reads,
    // which save little a base.
    for f in [
        files(1, 100, 18..40, WIDE),
        files(1, 4000, 8000..12_000, WIDE),
    ] {
        let lens: Vec<u32> = f[0]
            .split(|&b| b == b'\n')
            .skip(1)
            .step_by(4)
            .map(|s| s.len() as u32)
            .collect();
        let mut p = params();
        p.settle_lens_of(&lens, &[], 1);
        assert_eq!(p.coded_lens, Some(0));
    }
}

#[test]
fn a_shared_reference() {
    for (g, quals) in [(1, WIDE), (2, WIDE), (2, &b"#,:F"[..])] {
        let f = files(g, 8000, 60..100, quals);
        let p = Params {
            static_quality: true,
            shared_reference: Some(SharedReference {
                first_chunk_spots: 12_000,
                chunk_spots: 6000,
                build_first_spots: 0,
                always: true,
                ..SharedReference::default()
            }),
            ..params()
        };
        // Quality from a table has no lengths to leave out, and the sequence codes
        // its own.
        if quals.len() == 4 {
            let a = pack(&f, p);
            assert_eq!(header(&a).required_features & BIT, 0);
            continue;
        }
        let a = check(&f, p);
        assert_ne!(
            header(&a).required_features & crate::feature::SHARED_REFERENCE,
            0
        );
        check_every_reader(&a, &interleaved(&f));
        check_projection(&a, &interleaved(&f));
    }
}

#[test]
fn reordered_reads_keep_their_lengths_in_the_quality_stream() {
    let f = files(1, 8000, 40..70, WIDE);
    for keep_order in [true, false] {
        let p = Params {
            reorder: true,
            keep_order,
            regenerate_names: !keep_order,
            ..params()
        };
        let plain = pack(&f, with(0, p.clone()));
        let coded = pack(&f, with(1, p));
        if header(&plain).flags & FLAG_GLOBAL_REORDER == 0 {
            continue;
        }
        assert_ne!(header(&coded).required_features & BIT, 0);
        assert!(coded.len() < plain.len());
        let sorted = |t: Vec<u8>| {
            let lines: Vec<&[u8]> = t.split(|&b| b == b'\n').collect();
            let mut reads: Vec<_> = lines
                .as_chunks::<4>()
                .0
                .iter()
                .map(|r| (r[1].to_vec(), r[3].to_vec()))
                .collect();
            reads.sort();
            reads
        };
        assert_eq!(sorted(unpack(&coded).unwrap()), sorted(f[0].clone()));
    }
}

#[test]
fn long_reads_and_an_encrypted_archive() {
    let f = files(1, 4000, 700..1300, WIDE);
    let long = Params {
        platform: Some(Platform::PacBio),
        block_reads: 3000,
        ..params()
    };
    let a = check(&f, long);
    check_every_reader(&a, &f[0]);

    let short = files(1, 8000, 18..40, WIDE);
    let sealed = Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"pass".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..params()
    };
    let a = pack(&short, sealed);
    assert_eq!(
        header(&a).required_features,
        crate::feature::ENCRYPTED | BIT
    );
    let opts = DecodeOptions {
        password: Some(b"pass".to_vec()),
        ..DecodeOptions::default()
    };
    let mut out = Vec::new();
    decompress(&a[..], &mut out, opts).expect("decompress");
    assert_eq!(out, short[0]);
}
