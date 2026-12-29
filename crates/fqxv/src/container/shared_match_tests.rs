//! Tests of quality coded beside matches to the shared reference.

use super::shared_static_tests::{self as tabled, params};
use super::shared_tests::{Rng, fix_crc, interleaved, is_frame, join, pack, payload_of, pieces};
use super::*;
use std::io::Cursor as IoCursor;
use std::ops::Range;

const MATCHED: u64 = crate::feature::SHARED_REFERENCE
    | crate::feature::STATIC_QUALITY
    | crate::feature::QUALITY_MATCH;

/// What a run of spots is like.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// Reads have errors, of poor quality, and are the poorer the more they have.
    Usual,
    /// Errors are of the best quality, and only they are.
    Reversed,
    /// Reads are easy without the reference, and too doubtful to enter it.
    Nowhere,
    /// Six errors a read, and a C is as good as the rest in the second half: something to learn,
    /// and much to know from the matches.
    Changed,
}

/// [`tabled::files`] with errors in the reads. Spots in `odd` are of that kind.
fn files(g: usize, spots: usize, seed: u64, odd: Range<usize>, kind: Kind) -> Vec<Vec<u8>> {
    let mut r = Rng(seed ^ 0x5ca1e);
    let mut files = tabled::files(g, spots, seed, 0..0);
    for f in &mut files {
        let mut lines: Vec<Vec<u8>> = f.split(|&b| b == b'\n').map(<[u8]>::to_vec).collect();
        for (i, rec) in lines.as_chunks_mut::<4>().0.iter_mut().enumerate() {
            let [_, seq, _, qual] = rec;
            let kind = if odd.contains(&i) { kind } else { Kind::Usual };
            if kind == Kind::Nowhere {
                *seq = (0..90).map(|_| b"AC"[r.below(2)]).collect();
                *qual = seq.iter().map(|b| b"F:"[usize::from(*b == b'C')]).collect();
                for _ in 0..6 {
                    qual[r.below(90)] = b'#';
                }
                continue;
            }
            let mut errors = [0, 0, 0, 0, 1, 1, 2, 3, 6][r.below(9)];
            if seq.len() < 50 {
                continue;
            }
            // Mostly good, since reads with many doubtful bases do not enter the reference.
            for (at, (q, b)) in qual.iter_mut().zip(seq.iter()).enumerate() {
                *q = match b {
                    _ if kind == Kind::Changed && at >= 50 => b'F',
                    b'C' => b':',
                    _ if kind == Kind::Reversed => b',',
                    _ if r.below(100) < errors => b'#',
                    _ => b'F',
                };
            }
            if kind == Kind::Changed {
                errors = 6;
            }
            for _ in 0..errors {
                let at = r.below(seq.len());
                seq[at] = match seq[at] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
                qual[at] = if kind == Kind::Reversed { b'F' } else { b'#' };
            }
        }
        *f = lines.join(&b'\n');
    }
    files
}

fn usual(g: usize, seed: u64) -> Vec<Vec<u8>> {
    files(g, 28_000 / g, seed, 0..0, Kind::Usual)
}

/// The same settings for a table that goes by the bases alone.
fn without(mut p: Params) -> Params {
    p.shared_reference.as_mut().unwrap().quality_matches = false;
    p
}

fn first(g: usize) -> Params {
    let mut p = params(g);
    let s = p.shared_reference.as_mut().unwrap();
    // The first chunk that is coded has to pay for the difference between two tables.
    (s.build_first_spots, s.chunk_spots) = (20_000 / g as u64, 12_000 / g);
    p
}

fn info(archive: &[u8]) -> Info {
    inspect(IoCursor::new(archive)).unwrap()
}

fn unpack(archive: &[u8], opts: impl Into<DecodeOptions>) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    decompress(archive, &mut out, opts)?;
    Ok(out)
}

/// Whether each block's qualities are coded beside its matches.
fn matched(archive: &[u8]) -> Vec<bool> {
    let index = Index::read(IoCursor::new(archive)).unwrap();
    let groups = index.groups().iter();
    let start = |g: &GroupLoc| g.stream_range(Stream::Quality).start as usize;
    groups
        .map(|g| quality_needs_matches(&archive[start(g)..]))
        .collect()
}

#[test]
fn round_trips_and_only_the_quality_changes() {
    for g in [1, 2] {
        let input = usual(g, 160 + g as u64);
        let whole = interleaved(&input);
        // The reference built as it is used, and before.
        for p in [params(g), first(g)] {
            let archive = pack(&input, p.clone());
            assert_eq!(info(&archive).required_features, MATCHED);
            assert_eq!(matched(&archive), [true; 7]);
            for threads in [1, 3, 8] {
                assert!(unpack(&archive, threads).unwrap() == whole);
                let p = Params {
                    threads,
                    ..p.clone()
                };
                assert!(pack(&input, p) == archive);
            }
            let old = pack(&input, without(p));
            assert_eq!(matched(&old), [false; 7]);
            assert!(unpack(&old, 2).unwrap() == whole);
            let (a, b) = (info(&archive), info(&old));
            assert_eq!((a.names_bytes, a.seq_bytes), (b.names_bytes, b.seq_bytes));
            assert_eq!(
                b.qual_bytes - a.qual_bytes,
                (old.len() - archive.len()) as u64
            );
            assert!(a.qual_bytes * 20 < b.qual_bytes * 19);
        }
    }
}

#[test]
fn every_reader_takes_it() {
    let input = usual(2, 163);
    let archive = pack(&input, params(2));
    let mut split = vec![Vec::new(); 2];
    decompress_split(&archive[..], &mut split, 3).unwrap();
    assert!(split == input);
    let mut full: Vec<Record> = Vec::new();
    decompress_records(&archive[..], 2, |r| full.push(r)).unwrap();
    for bits in 1..8u8 {
        let sel = StreamSelection {
            names: bits & 1 != 0,
            sequence: bits & 2 != 0,
            quality: bits & 4 != 0,
        };
        let mut some = Vec::new();
        decompress_records_select(&archive[..], 2, sel, |r| some.push(r)).unwrap();
        assert_eq!(some.len(), full.len());
        for (a, b) in some.iter().zip(&full) {
            assert!(a.seq == if sel.sequence { &b.seq[..] } else { &[] });
            assert!(a.qual == if sel.quality { &b.qual[..] } else { &[] });
        }
    }
    assert_eq!(
        verify_roundtrip(IoCursor::new(&archive), 2).unwrap(),
        28_000
    );
    for cut in [0, 5] {
        let mut out = Vec::new();
        let cut = IoCursor::new(&archive[..archive.len() - cut]);
        let rec = decompress_recover(cut, &mut out, 2).unwrap();
        assert!(out == interleaved(&input) && rec.blocks_skipped == 0);
    }
}

#[test]
fn row_groups_can_be_read_in_any_order() {
    // The fourth block is stored without the reference.
    let input = files(2, 14_000, 164, 6000..8000, Kind::Nowhere);
    let archive = pack(&input, params(2));
    let whole = interleaved(&input);
    let quals: Vec<&[u8]> = whole.split(|&b| b == b'\n').skip(3).step_by(4).collect();
    let index = Index::read(IoCursor::new(&archive)).unwrap();
    let fetch = |r: Range<u64>| Ok(archive[r.start as usize..r.end as usize].to_vec());
    let mut reader = SequenceReader::new(&archive[..], index.clone(), None).unwrap();
    let [table, _] = index.quality_table_ranges().unwrap();
    let table = index.decode_quality_table(&fetch(table).unwrap()).unwrap();
    for g in [6, 0, 3, 2, 5, 1, 4] {
        let want = quals[4000 * g..4000 * (g + 1)].concat();
        let (lens, quality) = reader.quality(g, fetch).unwrap();
        assert!(quality == want, "{g}");
        assert!(reader.block(g, fetch).unwrap().quality == want);
        let (seq_lens, seq) = reader.sequence(g, fetch).unwrap();
        assert!(lens == seq_lens);
        let all = reader.sequence_and_quality(g, fetch).unwrap();
        assert!(all == (lens.clone(), seq.clone(), want));
        let loc = index.groups()[g];
        let on = fetch(loc.stream_range(Stream::Sequence)).unwrap()[0] == SEQ_METHOD_SHARED;
        assert_eq!(on, g != 3);
        // Its reads count as being off the reference.
        assert!(matched(&archive)[g]);
        let coded = fetch(loc.stream_range(Stream::Quality)).unwrap();
        if quality_needs_matches(&coded) {
            assert!(quality_needs_table(&coded) && quality_needs_sequence(&coded));
            // Not without them, as its qualities would come out wrong.
            let e = decode_quality_with_table(&coded, &lens, &seq, &table).unwrap_err();
            assert!(e.to_string().contains("SequenceReader::quality"), "{e}");
            assert!(decode_quality(&coded).is_err());
        }
    }
    // As it reads quality coded in the older ways.
    for p in [
        without(params(2)),
        Params {
            static_quality: false,
            ..params(2)
        },
    ] {
        let archive = pack(&input, p);
        let index = Index::read(IoCursor::new(&archive)).unwrap();
        let fetch = |r: Range<u64>| Ok(archive[r.start as usize..r.end as usize].to_vec());
        let mut reader = SequenceReader::new(&archive[..], index, None).unwrap();
        for g in [4, 3] {
            let want = quals[4000 * g..4000 * (g + 1)].concat();
            assert!(reader.quality(g, fetch).unwrap().1 == want);
        }
    }
}

#[test]
fn a_block_it_does_not_suit_goes_without() {
    for kind in [Kind::Reversed, Kind::Nowhere] {
        // One block of the first chunk, or one of a later one.
        for odd in [2000..4000, 8000..10_000] {
            let input = files(2, 14_000, 165, odd.clone(), kind);
            let archive = pack(&input, params(2));
            assert!(unpack(&archive, 3).unwrap() == interleaved(&input));
            let plain = Params {
                static_quality: false,
                ..params(2)
            };
            assert!(archive.len() < pack(&input, plain).len());
            let own = matched(&archive);
            if odd.start >= 6000 {
                let odd = odd.start / 2000;
                assert!((0..7).all(|i| own[i] || i == odd), "{own:?}");
                assert_eq!(own[odd], kind == Kind::Nowhere);
            }
        }
    }
}

/// The table that goes by the bases loses to the adaptive coder on one block, and the one
/// that goes by the matches does not.
#[test]
fn a_block_can_come_back_to_the_table() {
    let input = files(2, 14_000, 171, 8000..10_000, Kind::Changed);
    let from_table = |archive: &[u8]| -> Vec<bool> {
        let index = Index::read(IoCursor::new(archive)).unwrap();
        let start = |g: &GroupLoc| g.stream_range(Stream::Quality).start as usize;
        let groups = index.groups().iter();
        groups.map(|g| is_static(&archive[start(g)..])).collect()
    };
    let plain = pack(&input, without(params(2)));
    assert_eq!(from_table(&plain), [0, 1, 2, 3, 4, 5, 6].map(|i| i != 4));
    let archive = pack(&input, params(2));
    assert_eq!(matched(&archive), [true; 7]);
    assert!(archive.len() < plain.len());
    assert!(unpack(&archive, 3).unwrap() == interleaved(&input));
}

#[test]
fn a_table_that_does_not_pay_changes_nothing() {
    // Errors as good as anything else.
    let mut input = usual(2, 166);
    for f in &mut input {
        let mut lines: Vec<Vec<u8>> = f.split(|&b| b == b'\n').map(<[u8]>::to_vec).collect();
        for [_, seq, _, qual] in lines.as_chunks_mut::<4>().0 {
            let values = seq.iter().zip(&mut *qual);
            values.for_each(|(b, q)| *q = if *b == b'C' { b':' } else { b'F' });
        }
        *f = lines.join(&b'\n');
    }
    let archive = pack(&input, params(2));
    assert!(info(&archive).static_quality);
    assert!(archive == pack(&input, without(params(2))));
}

#[test]
fn binned_qualities_stay_binned() {
    let input = files(2, 14_000, 167, 8000..10_000, Kind::Reversed);
    let binned = |p: Params| Params {
        quality_binning: QualityBinning::Bin4,
        ..p
    };
    let archive = pack(&input, binned(params(2)));
    assert_eq!(info(&archive).required_features, MATCHED);
    let out = unpack(&archive, 2).unwrap();
    assert!(out == unpack(&pack(&input, binned(without(params(2)))), 2).unwrap());
    // Coding a block again, as is done for the one that the table does not suit.
    for bin in [
        QualityBinning::Bin8,
        QualityBinning::Bin4,
        QualityBinning::Bin2,
        QualityBinning::BinOnt,
        QualityBinning::BinHifi,
    ] {
        for q in 33..=126 {
            assert_eq!(bin.apply(bin.apply(q)), bin.apply(q));
        }
    }
}

#[test]
fn encrypted_archives_have_it_too() {
    let input = usual(2, 168);
    let secret = Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"correct horse".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..params(2)
    };
    let archive = pack(&input, secret);
    let bits = MATCHED | crate::feature::ENCRYPTED;
    assert_eq!(peek(&archive[..]).unwrap().required_features, bits);
    let key = DecodeOptions {
        threads: 3,
        password: Some(b"correct horse".to_vec()),
        ..DecodeOptions::default()
    };
    assert!(unpack(&archive, key).unwrap() == interleaved(&input));
}

#[test]
fn damage_past_the_checksums_is_an_error() {
    let input = usual(2, 169);
    let whole = interleaved(&input);
    let archive = pack(&input, params(2));
    let (head, mid, tail) = pieces(&archive);
    let i = mid.iter().position(|p| !is_frame(p)).unwrap();
    let block = payload_of(&mid[i]);
    let (sequence, quality) = {
        let view = BlockView::parse(&mid[i][block.clone()]).unwrap();
        assert!(is_matched(view.qual));
        let within = |stream: &[u8]| {
            let start = stream.as_ptr() as usize - mid[i].as_ptr() as usize;
            start..start + stream.len()
        };
        (within(view.seq), within(view.qual))
    };
    let mut r = Rng(170);
    let mut places: Vec<usize> = (quality.start..quality.start + 12).collect();
    places.extend((0..25).map(|_| quality.start + r.below(quality.len())));
    // And the sequence it is coded beside.
    places.extend((0..15).map(|_| sequence.start + r.below(sequence.len())));
    for at in places {
        for x in [1, 0xff] {
            let mut bad = mid.clone();
            bad[i][at] ^= x;
            fix_crc(&mut bad[i]);
            let got = unpack(&join(&head, &bad, &tail), 2);
            // Never other reads. A coder's last bytes may not matter.
            assert!(got.map_or(true, |g| g == whole), "{at}, {x}");
        }
    }
    // Called a stream that goes by the bases alone.
    let mut bad = mid.clone();
    bad[i][quality.start] = QUAL_METHOD_STATIC;
    fix_crc(&mut bad[i]);
    let e = unpack(&join(&head, &bad, &tail), 2).unwrap_err();
    assert!(!e.to_string().contains("upgrade"), "{e}");
}

#[test]
fn the_bit_needs_a_table_and_a_reference() {
    let archive = pack(&usual(2, 171), params(2));
    let h = read_header(&mut &archive[..]).unwrap();
    let crc_at = h.header_len as usize - CRC_LEN;
    let with = |bits: u64| {
        let mut bad = archive.clone();
        bad[6..14].copy_from_slice(&bits.to_le_bytes());
        let crc = crc32c(&bad[..crc_at]);
        bad[crc_at..crc_at + CRC_LEN].copy_from_slice(&crc.to_le_bytes());
        read_header(&mut &bad[..])
    };
    assert!(with(MATCHED).is_ok());
    for lacking in [
        crate::feature::SHARED_REFERENCE,
        crate::feature::STATIC_QUALITY,
        crate::feature::SHARED_REFERENCE | crate::feature::STATIC_QUALITY,
    ] {
        assert!(matches!(
            with(MATCHED & !lacking),
            Err(Error::UnsupportedFeature(_))
        ));
    }
}
