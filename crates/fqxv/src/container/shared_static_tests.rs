//! Tests of the quality table together with the shared reference.

use super::shared_tests as shared;
use super::shared_tests::{Rng, interleaved, is_shared, pack, unpack};
use super::*;
use std::io::Cursor as IoCursor;

/// Blocks of 4000 reads, in chunks of three, so that the reference is extended and
/// rewritten, and a table pays within the first chunk.
pub(super) fn params(g: usize) -> Params {
    Params {
        block_reads: 4000,
        static_quality: true,
        shared_reference: Some(SharedReference {
            first_chunk_spots: 12_000 / g,
            chunk_spots: 4000 / g,
            rewrite_after: vec![16_000 / g as u64],
            build_first_spots: 0,
            ..SharedReference::default()
        }),
        ..shared::params()
    }
}

fn without(p: Params) -> Params {
    Params {
        static_quality: false,
        ..p
    }
}

/// `g` files of reads from one genome, whose qualities take four values and follow the
/// bases, as the adaptive coder cannot see. Lengths vary, some bases are unusual, some
/// reads are from nowhere, and spots in `wide` have a fifth value.
pub(super) fn files(
    g: usize,
    spots: usize,
    seed: u64,
    wide: std::ops::Range<usize>,
) -> Vec<Vec<u8>> {
    let mut r = Rng(seed);
    let genome = r.bases(30_000);
    let mut out = vec![Vec::new(); g];
    for i in 0..spots {
        for (j, f) in out.iter_mut().enumerate() {
            let len = match i % 11 {
                0 => r.below(100),
                1 if i % 5 == 0 => 0,
                _ => 100,
            };
            let at = r.below(genome.len() - 100);
            let mut s = genome[at..at + len].to_vec();
            if i % 40 == 0 {
                s = r.bases(len);
            }
            if i % 31 == 0 && len > 20 {
                s[5] = b'N';
                s[10..15].make_ascii_lowercase();
            }
            let mut q: Vec<u8> = s
                .iter()
                .map(|b| match b.to_ascii_uppercase() {
                    b'C' => b':',
                    b'G' => b',',
                    b'N' => b'#',
                    _ => b'F',
                })
                .collect();
            for v in &mut q {
                if r.below(20) == 0 {
                    *v = b"F:,#"[r.below(4)];
                }
            }
            if wide.contains(&i) && len > 2 {
                q[0] = b'I';
            }
            f.extend_from_slice(format!("@r:{i} {}:N:0\n", j + 1).as_bytes());
            f.extend_from_slice(&s);
            f.extend_from_slice(b"\n+\n");
            f.extend_from_slice(&q);
            f.push(b'\n');
        }
    }
    out
}

fn info(archive: &[u8]) -> Info {
    inspect(IoCursor::new(archive)).unwrap()
}

/// Pairs, and an archive of them with a table that every block uses.
fn both(seed: u64) -> (Vec<Vec<u8>>, Vec<u8>) {
    let input = files(2, 14_000, seed, 0..0);
    let archive = pack(&input, params(2));
    let i = info(&archive);
    assert!(i.shared_reference && i.static_quality);
    assert_eq!((i.blocks, i.static_quality_blocks), (7, 7));
    (input, archive)
}

/// The archive with both copies of the table, or only the first, damaged.
fn table_damaged(archive: &[u8], copies: usize) -> Vec<u8> {
    let h = read_header(&mut &archive[..]).unwrap();
    let len = h.quality_table.unwrap().len as usize;
    let mut bad = archive.to_vec();
    for i in 0..copies {
        bad[h.header_len as usize + i * (TABLE_FRAME_HEAD + len) + TABLE_FRAME_HEAD + 9] ^= 0xff;
    }
    bad
}

fn recover(archive: &[u8], opts: impl Into<DecodeOptions>) -> (Vec<u8>, Recovery) {
    let mut out = Vec::new();
    let rec = decompress_recover(IoCursor::new(archive), &mut out, opts).unwrap();
    (out, rec)
}

#[test]
fn round_trips_through_every_reader() {
    for g in [1, 2] {
        let input = files(g, 28_000 / g, 60 + g as u64, 0..0);
        let whole = interleaved(&input);
        let archive = pack(&input, params(g));
        let bits = crate::feature::SHARED_REFERENCE | crate::feature::STATIC_QUALITY;
        assert_eq!(peek(&archive[..]).unwrap().required_features, bits);
        assert_eq!(info(&archive).static_quality_blocks, 7);
        for threads in [1, 2, 7] {
            let mut out = Vec::new();
            decompress(&archive[..], &mut out, threads).unwrap();
            assert!(out == whole);
        }
        let mut split = vec![Vec::new(); g];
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
                // What was only decoded for the quality is not handed over.
                assert!(a.name == if sel.names { &b.name[..] } else { &[] });
                assert!(a.seq == if sel.sequence { &b.seq[..] } else { &[] });
                assert!(a.qual == if sel.quality { &b.qual[..] } else { &[] });
            }
        }
        let n = std::sync::atomic::AtomicU64::new(0);
        decompress_records_par(
            &archive[..],
            3,
            || (),
            |(), i, r| {
                assert!(r.to_record() == full[i as usize]);
                n.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                Ok(())
            },
            |(), ()| (),
        )
        .unwrap();
        assert_eq!(n.into_inner(), full.len() as u64);
        let reads = full.len() as u64;
        assert_eq!(verify_roundtrip(IoCursor::new(&archive), 2).unwrap(), reads);
        // Without the footer, the same blocks are counted.
        let (cut, whole) = (info(&archive[..archive.len() - 5]), info(&archive));
        assert_eq!(cut.static_quality_blocks, whole.static_quality_blocks);
        assert_eq!(cut.reference_bytes, whole.reference_bytes);
    }
}

#[test]
fn only_the_quality_changes() {
    let input = files(2, 14_000, 63, 0..0);
    let (plain, tabled) = (pack(&input, without(params(2))), pack(&input, params(2)));
    let (p, t) = (info(&plain), info(&tabled));
    assert_eq!((p.names_bytes, p.seq_bytes), (t.names_bytes, t.seq_bytes));
    assert_eq!(
        plain.len() - tabled.len(),
        (p.qual_bytes - t.qual_bytes) as usize - 2 * QUALITY_TABLE_EXT_BYTES - FOOTER_TABLE_BYTES
    );
}

#[test]
fn a_reference_built_first_leaves_the_quality_alone() {
    for g in [1, 2] {
        // One block has a fifth value, so not every block uses the table.
        let input = files(g, 28_000 / g, 90 + g as u64, 16_100 / g..16_200 / g);
        let first = |threads, static_quality| {
            let mut p = params(g);
            p.shared_reference.as_mut().unwrap().build_first_spots = 20_000 / g as u64;
            Params {
                threads,
                static_quality,
                ..p
            }
        };
        let archive = pack(&input, first(2, true));
        assert!(unpack(&archive).unwrap() == interleaved(&input));
        for threads in [1, 7] {
            assert!(archive == pack(&input, first(threads, true)));
        }
        let (a, b) = (info(&archive), info(&pack(&input, params(g))));
        assert!(a.shared_reference && a.static_quality);
        assert_eq!((a.blocks, a.static_quality_blocks), (7, 6));
        assert_eq!(
            (a.names_bytes, a.qual_bytes, a.static_quality_blocks),
            (b.names_bytes, b.qual_bytes, b.static_quality_blocks)
        );
        assert_ne!(a.seq_bytes, b.seq_bytes);
        let c = info(&pack(&input, first(2, false)));
        assert_eq!(a.seq_bytes, c.seq_bytes);
    }
}

#[test]
fn the_same_bytes_at_any_thread_count() {
    // One block has a fifth value, and the last blocks have it too.
    for wide in [4000..5000, 12_000..14_000] {
        let input = files(2, 14_000, 64, wide);
        let with = |threads| {
            let p = Params {
                threads,
                ..params(2)
            };
            pack(&input, p)
        };
        let one = with(1);
        assert!(is_shared(&one) && info(&one).static_quality);
        assert!(info(&one).static_quality_blocks < 7);
        assert!(one == with(3) && one == with(8));
        assert!(unpack(&one).unwrap() == interleaved(&input));
    }
}

#[test]
fn a_table_that_does_not_pay_changes_nothing() {
    // Too few reads; five values from the start; qualities that follow nothing; three
    // reads a spot.
    let inputs = [
        files(2, 600, 65, 0..0),
        files(2, 14_000, 66, 0..14_000),
        shared::files(2, 7000, 67),
        files(3, 6000, 68, 0..0),
    ];
    for (i, input) in inputs.iter().enumerate() {
        for threads in [1, 6] {
            let p = Params {
                threads,
                ..params(2)
            };
            let archive = pack(input, p.clone());
            assert!(is_shared(&archive), "input {i}");
            assert!(archive == pack(input, without(p)), "input {i}");
        }
    }
}

#[test]
fn the_first_chunk_pays_for_the_table_together() {
    // A block of 1000 reads saves less than the table costs, so the plain layout does
    // without. The twelve of a chunk save more.
    let input = files(2, 14_000, 69, 0..0);
    let small = Params {
        block_reads: 1000,
        ..params(2)
    };
    let plain = Params {
        shared_reference: None,
        ..small.clone()
    };
    assert!(!info(&pack(&input, plain)).static_quality);
    let archive = pack(&input, small.clone());
    let i = info(&archive);
    assert!(i.static_quality && i.static_quality_blocks == i.blocks);
    assert!(archive.len() < pack(&input, without(small)).len());
    assert!(unpack(&archive).unwrap() == interleaved(&input));
}

#[test]
fn the_table_is_kept_without_the_reference() {
    // Reads with nothing in common: the plain layout, and still a table.
    let mut r = Rng(70);
    let mut input = files(1, 24_000, 70, 0..0);
    let mut lines: Vec<Vec<u8>> = input[0]
        .split(|&b| b == b'\n')
        .map(<[u8]>::to_vec)
        .collect();
    for rec in lines.as_chunks_mut::<4>().0 {
        rec[1] = r.bases(rec[1].len());
        rec[3] = rec[1]
            .iter()
            .map(|b| {
                if *b == b'C' {
                    b':'
                } else {
                    b"FFFFFF#,"[r.below(8)]
                }
            })
            .collect();
    }
    input[0] = lines.join(&b'\n');
    let archive = pack(&input, params(1));
    let i = info(&archive);
    assert!(!i.shared_reference && i.static_quality);
    assert!(archive.len() < pack(&input, without(params(1))).len());
    assert!(unpack(&archive).unwrap() == input[0]);
}

#[test]
fn the_gate_adds_up_blocks_and_settles_them() {
    let raw = buffer_records(&interleaved(&files(2, 6000, 71, 0..0))[..]).unwrap();
    let table = fit_block(&raw, 2, QualityBinning::Lossless)
        .unwrap()
        .unwrap();
    let overhead = table.overhead();
    let block = |saves: usize| EitherQuality {
        coded: vec![1; 10],
        adaptive: Some(vec![2; 10 + saves]),
        adaptive_len: 10 + saves,
        passed_over: None,
    };
    // A tie does not pay, sealed or not.
    for (encrypted, seals) in [(false, 0), (true, TABLE_COPIES * fqxv_crypt::TAG_LEN)] {
        let mut gate = TableGate::new(Some(&table), encrypted);
        let mut a = block(overhead - 5);
        gate.pass(&mut a);
        let mut b = block(5 + seals);
        gate.pass(&mut b);
        assert!(!gate.close());
        gate.settle(&mut a);
        assert!(a.coded[0] == 2 && a.adaptive.is_none());
        let mut later = block(1 << 20);
        gate.pass(&mut later);
        assert_eq!(later.coded[0], 2);

        let mut gate = TableGate::new(Some(&table), encrypted);
        let mut a = block(overhead - 5);
        gate.pass(&mut a);
        assert!(a.adaptive.is_some());
        let mut b = block(6 + seals);
        gate.pass(&mut b);
        assert!(b.adaptive.is_none());
        assert!(gate.close());
        gate.settle(&mut a);
        assert!(a.coded[0] == 1 && a.adaptive.is_none());
        let mut later = block(1);
        gate.pass(&mut later);
        assert!(later.coded[0] == 1 && later.adaptive.is_none());
    }
}

#[test]
fn encryption_seals_the_table_too() {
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
    let key = |password: &[u8]| DecodeOptions {
        threads: 3,
        password: Some(password.to_vec()),
        ..DecodeOptions::default()
    };
    let (input, open) = both(72);
    let whole = interleaved(&input);
    let archive = pack(&input, secret);
    assert_eq!(archive[6], 0x2a);
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, key(b"correct horse")).unwrap();
    assert!(out == whole);
    assert!(decompress(&archive[..], io::sink(), key(b"wrong")).is_err());
    assert!(decompress(&archive[..], io::sink(), 1).is_err());
    let cursor = || IoCursor::new(&archive);
    verify(cursor(), key(b"correct horse")).unwrap();
    assert_eq!(
        verify_roundtrip(cursor(), key(b"correct horse")).unwrap(),
        28_000
    );
    let i = info(&archive);
    assert!(i.static_quality && i.encrypted && i.qual_bytes == 0);
    let cut = info(&archive[..archive.len() - 5]);
    assert_eq!(cut.encrypted_bytes, i.encrypted_bytes);
    // The table is not legible: neither its bytes nor a digest of them.
    let table = |a: &[u8]| {
        let h = read_header(&mut &a[..]).unwrap();
        let at = h.header_len as usize + TABLE_FRAME_HEAD;
        let t = h.quality_table.unwrap();
        (a[at..at + t.len as usize].to_vec(), t.digest)
    };
    let ((sealed, digest), (bytes, open_digest)) = (table(&archive), table(&open));
    assert_eq!(sealed.len(), bytes.len() + fqxv_crypt::TAG_LEN);
    assert_ne!(digest, open_digest);
    assert!(sealed[..32] != bytes[..32]);
    // One damaged copy costs nothing; two cost every block coded from it.
    let bad = table_damaged(&archive, 1);
    assert!(verify(IoCursor::new(&bad), 1).is_err());
    let mut out = Vec::new();
    decompress(&bad[..], &mut out, key(b"correct horse")).unwrap();
    assert!(out == whole);
    let (got, rec) = recover(&archive, key(b"correct horse"));
    assert!(got == whole && rec.blocks_skipped == 0);
    let (got, rec) = recover(&table_damaged(&archive, 2), key(b"correct horse"));
    assert!(got.is_empty() && rec.blocks_skipped == 7);
}

#[test]
fn recovery_reads_what_is_left() {
    // The third block has a fifth value.
    let input = files(2, 14_000, 73, 4000..6000);
    let whole = interleaved(&input);
    let archive = pack(&input, params(2));
    assert_eq!(info(&archive).static_quality_blocks, 6);
    let lines: Vec<&[u8]> = whole.split_inclusive(|&b| b == b'\n').collect();
    let reads = |r: std::ops::Range<usize>| lines[4 * r.start..4 * r.end].concat();
    for cut in [0, 5] {
        let end = archive.len() - cut;
        // Undamaged, or with one copy of the table left.
        for copies in [0, 1] {
            let (got, rec) = recover(&table_damaged(&archive, copies)[..end], 2);
            assert!(got == whole);
            assert_eq!((rec.blocks_skipped, rec.frames_lost), (0, 0));
        }
        // Without the table, the block that does not use it.
        let bad = table_damaged(&archive, 2);
        assert!(unpack(&bad).is_err());
        let (got, rec) = recover(&bad[..end], 2);
        assert!(got == reads(8000..12_000));
        assert_eq!((rec.blocks_recovered, rec.blocks_skipped), (1, 6));
    }
    // Without the last chunk's reference, all but its block. The table does not matter.
    let last = shared::footer_of(&archive).frames.unwrap();
    let last = last.iter().rfind(|f| f.kind == 1).unwrap();
    let mut bad = archive.clone();
    let at = last.offset as usize + FRAME_HEAD;
    bad[at..at + last.len as usize].fill(0x5a);
    let (got, rec) = recover(&bad, 2);
    assert!(got == reads(0..24_000));
    assert_eq!((rec.blocks_skipped, rec.frames_lost), (1, 1));
}

#[test]
fn verification_names_the_table() {
    let (_, archive) = both(74);
    let dir = tempfile::tempdir().unwrap();
    for copies in 0..3 {
        let path = dir.path().join("a.fqxv");
        std::fs::write(&path, table_damaged(&archive, copies)).unwrap();
        let open = || File::open(&path).unwrap();
        for quick in [true, false] {
            let report = verify_report(&open(), quick, 2).unwrap();
            let check = report.checks.iter().find(|c| c.name == "quality table");
            assert_eq!(check.unwrap().ok, copies == 0);
            assert_eq!(report.passed(), copies == 0);
        }
        assert_eq!(verify_quick(&open(), 2).is_ok(), copies == 0);
    }
}

#[test]
fn row_groups_can_be_read_in_any_order() {
    // Two reads short of a full third block, whose values the table cannot code.
    let input = files(2, 14_000, 75, 4000..6000);
    let archive = pack(&input, params(2));
    let whole = interleaved(&input);
    let quals: Vec<&[u8]> = whole.split(|&b| b == b'\n').skip(3).step_by(4).collect();
    let index = Index::read(IoCursor::new(&archive)).unwrap();
    assert!(index.needs_reference() && index.quality_table_ranges().is_some());
    let len = archive.len() as u64;
    let SuffixParse::Parsed(tail) = Index::from_suffix(&archive, len).unwrap() else {
        panic!("the suffix is the whole archive");
    };
    let one = table_damaged(&archive, 1);
    let none = table_damaged(&archive, 2);
    fn fetch(a: &[u8]) -> impl FnMut(std::ops::Range<u64>) -> io::Result<Vec<u8>> + '_ {
        |r| Ok(a[r.start as usize..r.end as usize].to_vec())
    }
    for (a, index) in [(&archive, &index), (&archive, &tail), (&one, &index)] {
        let mut reader = SequenceReader::new(&a[..], index.clone(), None).unwrap();
        for g in [6, 0, 2, 3, 5, 1, 4] {
            let block = reader.block(g, fetch(a)).unwrap();
            assert!(block.quality == quals[4000 * g..4000 * (g + 1)].concat());
            // The quality column alone, with what the reader returns.
            let loc = index.groups()[g];
            let coded = fetch(a)(loc.stream_range(Stream::Quality)).unwrap();
            assert_eq!(quality_needs_table(&coded), g != 2);
            if g != 2 {
                assert!(quality_needs_sequence(&coded));
                let [_, second] = index.quality_table_ranges().unwrap();
                let table = index
                    .decode_quality_table(&fetch(a)(second).unwrap())
                    .unwrap();
                let (lens, seq) = reader.sequence(g, fetch(a)).unwrap();
                let (_, q) = decode_quality_with_table(&coded, &lens, &seq, &table).unwrap();
                assert!(q == block.quality);
            }
        }
    }
    let mut reader = SequenceReader::new(&none[..], index, None).unwrap();
    assert!(reader.block(2, fetch(&none)).is_ok());
    assert!(reader.block(3, fetch(&none)).is_err());
    assert!(reader.sequence(3, fetch(&none)).is_ok());
}

#[test]
fn the_footer_lists_both_and_nothing_else() {
    let (_, archive) = both(76);
    let end = archive.len() - TRAILER_LEN;
    let at = u64::from_le_bytes(archive[end..end + 8].try_into().unwrap());
    let body = &archive[at as usize..end];
    let footer = parse_footer_body(body, at, false).unwrap();
    assert!(footer.quality_table.is_some() && footer.frames.is_some());
    assert_eq!(footer.body_bytes(), body[..body.len() - CRC_LEN]);
    // Every other size is refused, also with a checksum that holds.
    let entry = 4 + 7 * FOOTER_GROUP_BYTES;
    type Edit<'a> = &'a dyn Fn(&mut Vec<u8>);
    let edits: [Edit; 3] = [
        &|b| b.insert(entry + FOOTER_TABLE_BYTES, 0),
        &|b| b[entry + FOOTER_TABLE_BYTES + 4] += 1,
        &|b| drop(b.drain(entry..entry + 4)),
    ];
    for edit in edits {
        let mut b = body[..body.len() - CRC_LEN].to_vec();
        edit(&mut b);
        let crc = crc32c(&b);
        b.extend_from_slice(&crc.to_le_bytes());
        assert!(matches!(
            parse_footer_body(&b, at, false),
            Err(Error::Malformed(_))
        ));
    }
}
