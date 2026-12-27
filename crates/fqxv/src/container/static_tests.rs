//! Tests of static-table quality in the container.

use super::*;
use proptest::prelude::*;
use std::io::Cursor as IoCursor;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn params() -> Params {
    Params {
        block_reads: 8000,
        threads: 2,
        static_quality: true,
        ..Params::default()
    }
}

/// What the reads of a test input are like.
#[derive(Clone)]
struct Shape {
    /// Reads per spot, one file each.
    g: usize,
    spots: usize,
    seed: u64,
    /// Spots whose qualities take a fifth and a sixth value, which the coder cannot
    /// take.
    wide: std::ops::Range<usize>,
    /// Names with nothing in common, so that keeping the original order buys a
    /// reordering compressor nothing.
    random_names: bool,
}

impl Shape {
    fn new(g: usize, spots: usize) -> Self {
        Shape {
            g,
            spots,
            seed: 7,
            wide: 0..0,
            random_names: false,
        }
    }
}

/// `g` files of reads whose qualities take four values and follow the bases, which
/// the adaptive coder cannot see and the table can: a table then pays for itself
/// within a few thousand reads. Lengths vary and some are zero, some bases are
/// unusual, and read 2 is noisier than read 1.
fn files(shape: Shape) -> Vec<Vec<u8>> {
    let mut r = Rng(shape.seed);
    let mut out = vec![Vec::new(); shape.g];
    for i in 0..shape.spots {
        for (j, f) in out.iter_mut().enumerate() {
            let len = match i % 11 {
                0 => r.below(100),
                1 if i % 5 == 0 => 0,
                _ => 100,
            };
            let mut s: Vec<u8> = (0..len).map(|_| b"ACGT"[r.below(4)]).collect();
            if i % 31 == 0 && len > 20 {
                s[5] = b'N';
                s[10..15].make_ascii_lowercase();
            }
            let mut q: Vec<u8> = s
                .iter()
                .map(|&b| match b {
                    b'A' | b'a' => b'F',
                    b'C' | b'c' => b':',
                    b'G' | b'g' => b',',
                    b'T' | b't' => b'F',
                    _ => b'#',
                })
                .collect();
            for v in &mut q {
                if r.below(20 - 8 * j) == 0 {
                    *v = b"F:,#"[r.below(4)];
                }
            }
            if shape.wide.contains(&i) && len > 2 {
                q[0] = b'I';
                q[1] = b'5';
            }
            if shape.random_names {
                f.extend_from_slice(format!("@{:016x}\n", r.next()).as_bytes());
            } else {
                f.extend_from_slice(format!("@r:{i} {}:N:0\n", j + 1).as_bytes());
            }
            f.extend_from_slice(&s);
            f.extend_from_slice(b"\n+\n");
            f.extend_from_slice(&q);
            f.push(b'\n');
        }
    }
    out
}

fn interleaved(files: &[Vec<u8>]) -> Vec<u8> {
    let records: Vec<Vec<&[u8]>> = files
        .iter()
        .map(|f| f.split_inclusive(|&b| b == b'\n').collect())
        .collect();
    (0..records[0].len() / 4)
        .flat_map(|i| records.iter().flat_map(move |f| &f[4 * i..4 * i + 4]))
        .flat_map(|l| l.iter().copied())
        .collect()
}

/// Compress one file per read of the spot: the streaming path.
fn pack(files: &[Vec<u8>], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    let readers = files
        .iter()
        .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>)
        .collect();
    compress_multi(readers, &mut out, params).expect("compress");
    out
}

/// Compress interleaved reads from one stream: the buffered path, for `g > 1`.
fn pack_interleaved(files: &[Vec<u8>], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    compress_interleaved(&interleaved(files)[..], &mut out, params, files.len() as u8)
        .expect("compress");
    out
}

fn unpack(archive: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    decompress(archive, &mut out, 2)?;
    Ok(out)
}

fn info(archive: &[u8]) -> Info {
    inspect(IoCursor::new(archive)).expect("inspect")
}

fn header(archive: &[u8]) -> Header {
    read_header(&mut &archive[..]).expect("header")
}

/// Where the `i`th copy of the table starts, and how long the table is.
fn table_at(archive: &[u8], i: usize) -> (usize, usize) {
    let h = header(archive);
    let len = h.quality_table.expect("the archive has a table").len as usize;
    let at = h.header_len as usize + i * (TABLE_FRAME_HEAD + len) + TABLE_FRAME_HEAD;
    (at, len)
}

/// An archive with a table, whose blocks all use it, and the files it was made from.
fn tabled(g: usize) -> (Vec<Vec<u8>>, Vec<u8>) {
    let f = files(Shape::new(g, 12_000));
    let a = pack(&f, params());
    let i = info(&a);
    assert!(i.static_quality, "the table was not kept");
    assert_eq!(i.static_quality_blocks, i.blocks);
    (f, a)
}

#[test]
fn pairs_round_trip_through_every_reader() {
    let (f, a) = tabled(2);
    let want = interleaved(&f);
    assert_eq!(header(&a).required_features, crate::feature::STATIC_QUALITY);
    assert_eq!(unpack(&a).unwrap(), want);

    let mut split = vec![Vec::new(), Vec::new()];
    decompress_split(&a[..], &mut split, 2).unwrap();
    assert_eq!(split, f);

    let records: Vec<Record> = RecordReader::new(IoCursor::new(a.clone()), 2)
        .collect::<Result<_>>()
        .unwrap();
    let mut text = Vec::new();
    for r in &records {
        write_record(&mut text, &r.name, &r.seq, &r.qual);
    }
    assert_eq!(text, want);

    // Quality alone still needs the block's bases and lengths, unasked.
    let mut quals = Vec::new();
    decompress_records_select(
        &a[..],
        2,
        StreamSelection {
            names: false,
            sequence: false,
            quality: true,
        },
        |r| {
            assert!(r.name.is_empty() && r.seq.is_empty());
            quals.push(r.qual);
        },
    )
    .unwrap();
    let want_quals: Vec<Vec<u8>> = records.iter().map(|r| r.qual.clone()).collect();
    assert_eq!(quals, want_quals);

    let (bases, _) = decompress_records_par(
        &a[..],
        2,
        || 0u64,
        |n, _, r| {
            *n += r.qual.len() as u64;
            Ok(())
        },
        |a, b| a + b,
    )
    .unwrap();
    assert_eq!(
        bases,
        want_quals.iter().map(|q| q.len() as u64).sum::<u64>()
    );

    verify(IoCursor::new(&a), 2).unwrap();
    assert_eq!(
        verify_roundtrip(IoCursor::new(&a), 2).unwrap(),
        records.len() as u64
    );
    assert_eq!(
        expected_reads(IoCursor::new(&a)).unwrap(),
        Some(records.len() as u64)
    );
    let mut recovered = Vec::new();
    let rec = decompress_recover(IoCursor::new(&a), &mut recovered, 2).unwrap();
    assert_eq!((rec.blocks_skipped, recovered), (0, want));
}

#[test]
fn every_input_path_writes_a_table() {
    // Single-end, streamed; pairs from one stream, buffered and fitted to an even
    // sample; and the same through layout detection.
    let one = files(Shape::new(1, 12_000));
    let two = files(Shape::new(2, 12_000));
    let mut auto = Vec::new();
    compress_auto(&interleaved(&two)[..], &mut auto, params()).unwrap();
    let mut single = Vec::new();
    compress(&one[0][..], &mut single, params()).unwrap();
    for (archive, want) in [
        (pack(&one, params()), interleaved(&one)),
        (single, interleaved(&one)),
        (pack_interleaved(&two, params()), interleaved(&two)),
        (auto, interleaved(&two)),
    ] {
        let i = info(&archive);
        assert!(i.static_quality && i.static_quality_blocks == i.blocks);
        assert_eq!(unpack(&archive).unwrap(), want);
    }
}

#[test]
fn the_archive_shrinks_by_what_the_quality_saves() {
    for g in [1, 2] {
        let f = files(Shape::new(g, 12_000));
        let off = Params {
            static_quality: false,
            ..params()
        };
        let (plain, tabled) = (pack(&f, off.clone()), pack(&f, params()));
        assert!(tabled.len() < plain.len());
        // Nothing else changes size: the quality streams and the table's frames
        // (`qual_bytes` counts both), its header record and its footer entry.
        let (i, p) = (info(&tabled), info(&plain));
        assert_eq!((i.names_bytes, i.seq_bytes), (p.names_bytes, p.seq_bytes));
        assert_eq!(
            tabled.len() + (p.qual_bytes - i.qual_bytes) as usize,
            plain.len() + QUALITY_TABLE_EXT_BYTES + FOOTER_TABLE_BYTES
        );
        // The buffered writer too.
        if g == 2 {
            assert!(pack_interleaved(&f, params()).len() < pack_interleaved(&f, off).len());
        }
    }
}

#[test]
fn inputs_the_table_does_not_pay_for_are_written_as_before() {
    let off = |p: Params| Params {
        static_quality: false,
        ..p
    };
    // Empty; a few spots, where a table costs more than it saves; three reads a
    // spot; and more than four quality values from the start.
    let empty = vec![Vec::new()];
    let tiny = files(Shape::new(2, 40));
    let triple = files(Shape::new(3, 6000));
    let wide = files(Shape {
        wide: 0..6000,
        ..Shape::new(2, 6000)
    });
    for f in [&empty, &tiny, &triple, &wide] {
        let a = pack(f, params());
        assert_eq!(a, pack(f, off(params())));
        assert_eq!(unpack(&a).unwrap(), interleaved(f));
        if f.len() > 1 {
            let a = pack_interleaved(f, params());
            assert_eq!(a, pack_interleaved(f, off(params())));
        }
    }
}

#[test]
fn an_encrypted_archive_seals_its_table() {
    let f = files(Shape::new(2, 6000));
    let sealed = Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"pass".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 64,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..params()
    };
    let opts = |password: &[u8]| DecodeOptions {
        threads: 2,
        password: Some(password.to_vec()),
        ..DecodeOptions::default()
    };
    let (at, len) = table_at(&pack(&f, params()), 0);
    let open = pack(&f, params())[at..at + len].to_vec();
    for a in [pack(&f, sealed.clone()), pack_interleaved(&f, sealed)] {
        assert_eq!(
            header(&a).required_features,
            crate::feature::ENCRYPTED | crate::feature::STATIC_QUALITY
        );
        let mut out = Vec::new();
        decompress(&a[..], &mut out, opts(b"pass")).unwrap();
        assert_eq!(out, interleaved(&f));
        assert!(decompress(&a[..], io::sink(), opts(b"wrong")).is_err());
        assert!(decompress(&a[..], io::sink(), 2).is_err());
        // The stored bytes are not the table, and the header does not give it away.
        let (at, len) = table_at(&a, 0);
        assert!(len >= fqxv_crypt::TAG_LEN && QualityTable::from_bytes(&a[at..at + len]).is_err());
        let digest = header(&a).quality_table.unwrap().digest;
        assert_ne!(digest, xxhash_rust::xxh3::xxh3_64(&open));
        // One damaged copy shows without the passphrase, and does no harm.
        let mut bad = a.clone();
        bad[at + 7] ^= 1;
        assert!(verify(IoCursor::new(&bad), 1).is_err());
        let mut out = Vec::new();
        decompress(&bad[..], &mut out, opts(b"pass")).unwrap();
        assert_eq!(out, interleaved(&f));
    }
}

#[test]
fn blocks_the_table_cannot_code_keep_the_adaptive_coder() {
    // The third and fourth of six blocks hold qualities outside the table's four.
    let shape = Shape {
        wide: 8000..16_000,
        ..Shape::new(2, 24_000)
    };
    let f = files(shape);
    for a in [pack(&f, params()), pack_interleaved(&f, params())] {
        let i = info(&a);
        assert!(i.static_quality);
        assert_eq!((i.blocks, i.static_quality_blocks), (6, 4));
        assert_eq!(unpack(&a).unwrap(), interleaved(&f));
    }
}

#[test]
fn a_table_and_long_read_blocks_share_an_archive() {
    // Buffered input whose last block is long reads: the table codes the short
    // blocks, the adaptive coder codes that one in mode 7, and the header carries
    // both feature bits. A table for 600-base reads is several times the size of
    // one for 100-base reads, so the first block has to be large enough to pay
    // for it.
    let big = Params {
        block_reads: 16_000,
        ..params()
    };
    let mut f = files(Shape::new(2, 16_000));
    let mut r = Rng(5);
    for i in 0..4000 {
        for (j, f) in f.iter_mut().enumerate() {
            let s: Vec<u8> = (0..600).map(|_| b"ACGT"[r.below(4)]).collect();
            // Qualities that follow the bases as the short reads' do: the table is
            // fitted to a sample of the whole input, these reads included.
            let q: Vec<u8> = s
                .iter()
                .map(|&b| match (b, r.below(20)) {
                    (_, 0) => b'#',
                    (b'C', _) => b':',
                    (b'G', _) => b',',
                    _ => b'F',
                })
                .collect();
            f.extend_from_slice(format!("@long:{i} {}:N:0\n", j + 1).as_bytes());
            f.extend_from_slice(&s);
            f.extend_from_slice(b"\n+\n");
            f.extend_from_slice(&q);
            f.push(b'\n');
        }
    }
    let a = pack_interleaved(&f, big);
    assert_eq!(
        header(&a).required_features,
        crate::feature::STATIC_QUALITY | crate::feature::QUALITY_CTXMIX
    );
    let i = info(&a);
    assert_eq!((i.blocks, i.static_quality_blocks), (3, 2));
    assert_eq!(unpack(&a).unwrap(), interleaved(&f));
    // Streamed, the first block is short, so the header announces no mode 7 and
    // the long reads get the older modes.
    let a = pack(&f, params());
    assert_eq!(header(&a).required_features, crate::feature::STATIC_QUALITY);
    assert_eq!(unpack(&a).unwrap(), interleaved(&f));
}

#[test]
fn lossy_binning_is_applied_before_the_table() {
    // Six quality values in, at most four out of the four-level binning.
    let f = files(Shape {
        wide: 0..12_000,
        ..Shape::new(2, 12_000)
    });
    let binned = Params {
        quality_binning: QualityBinning::Bin4,
        ..params()
    };
    let a = pack(&f, binned.clone());
    let i = info(&a);
    assert!(i.static_quality && i.static_quality_blocks == i.blocks);
    let plain = pack(
        &f,
        Params {
            static_quality: false,
            ..binned
        },
    );
    assert_eq!(unpack(&a).unwrap(), unpack(&plain).unwrap());
}

#[test]
fn same_bytes_at_any_thread_count() {
    let f = files(Shape::new(2, 12_000));
    let at = |threads| {
        let p = Params {
            threads,
            ..params()
        };
        (pack(&f, p.clone()), pack_interleaved(&f, p))
    };
    let one = at(1);
    assert!(info(&one.0).static_quality && info(&one.1).static_quality);
    assert_eq!(one, at(3));
    assert_eq!(one, at(8));
}

/// The records of a FASTQ text, sorted if `sorted`.
fn records_of(fastq: &[u8], sorted: bool) -> Vec<Vec<u8>> {
    let lines: Vec<&[u8]> = fastq.split_inclusive(|&b| b == b'\n').collect();
    let mut records: Vec<Vec<u8>> = lines.chunks(4).map(|r| r.concat()).collect();
    if sorted {
        records.sort();
    }
    records
}

/// Force the clustered layout, which the never-worse gate would not pick for reads
/// that share nothing.
fn pack_clustered(f: &[Vec<u8>], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    let g = f.len() as u8;
    super::reorder::compress_clustered_forced(&interleaved(f)[..], &mut out, params, g)
        .expect("clustered compress");
    out
}

#[test]
fn the_clustered_layout_codes_from_the_table_in_both_orders() {
    for (g, keep_order) in [(1, false), (1, true), (2, true)] {
        let f = files(Shape {
            random_names: !keep_order,
            ..Shape::new(g, 12_000)
        });
        let p = Params {
            reorder: true,
            keep_order,
            ..params()
        };
        let a = pack_clustered(&f, p.clone());
        let h = header(&a);
        assert_ne!(h.flags & FLAG_GLOBAL_REORDER, 0);
        assert_eq!(h.flags & FLAG_KEEP_ORDER != 0, keep_order);
        let i = info(&a);
        assert!(
            i.static_quality && i.static_quality_blocks == i.blocks,
            "{i:?}"
        );
        let off = Params {
            static_quality: false,
            ..p.clone()
        };
        let plain = pack_clustered(&f, off);
        assert!(a.len() < plain.len());
        assert!(i.qual_bytes < info(&plain).qual_bytes);

        // Without the original order the reads come back clustered: the same set.
        let want = records_of(&interleaved(&f), !keep_order);
        assert_eq!(records_of(&unpack(&a).unwrap(), !keep_order), want);
        assert_eq!(unpack(&a).unwrap(), unpack(&plain).unwrap());
        verify(IoCursor::new(&a), 2).unwrap();
        if g == 2 {
            let mut split = vec![Vec::new(), Vec::new()];
            decompress_split(&a[..], &mut split, 2).unwrap();
            assert_eq!(split, f);
        }
        // Quality alone decodes the sequence for itself, and the parallel visitor
        // goes the same way.
        let only = StreamSelection {
            names: false,
            sequence: false,
            quality: true,
        };
        let mut quals = Vec::new();
        decompress_records_select(&a[..], 2, only, |r| quals.push(r.qual)).unwrap();
        let mut all = Vec::new();
        decompress_records(&a[..], 2, |r| all.push(r.qual)).unwrap();
        assert_eq!(quals, all);
        let (n, _) = decompress_records_par_select(
            &a[..],
            2,
            only,
            || 0usize,
            |n, _, r| {
                *n += r.qual.len();
                Ok(())
            },
            |a, b| a + b,
        )
        .unwrap();
        assert_eq!(n, all.iter().map(Vec::len).sum::<usize>());

        // Same bytes at any thread count, and a damaged table as in the plain layout.
        assert_eq!(a, pack_clustered(&f, Params { threads: 7, ..p }));
        let (at, len) = table_at(&a, 0);
        let mut bad = a.clone();
        bad[at + len / 2] ^= 4;
        assert_eq!(unpack(&bad).unwrap(), unpack(&a).unwrap());
        assert!(verify(IoCursor::new(&bad), 2).is_err());
        let (at, _) = table_at(&a, 1);
        bad[at + 3] ^= 4;
        assert!(unpack(&bad).is_err());
    }
}

#[test]
fn the_reorder_gate_round_trips_with_the_flag() {
    // Whichever layout the gate picks, the reads come back, and a clustered
    // archive too small to pay for a table is written as before.
    for g in [1, 2] {
        let f = files(Shape::new(g, 6000));
        for keep_order in [false, true] {
            let p = Params {
                reorder: true,
                keep_order,
                ..params()
            };
            let a = pack(&f, p);
            let sorted = header(&a).flags & (FLAG_KEEP_ORDER | FLAG_REORDERED) == FLAG_REORDERED;
            assert_eq!(
                records_of(&unpack(&a).unwrap(), sorted),
                records_of(&interleaved(&f), sorted)
            );
        }
    }
    let tiny = files(Shape::new(2, 40));
    let p = Params {
        reorder: true,
        ..params()
    };
    let off = Params {
        static_quality: false,
        ..p.clone()
    };
    assert_eq!(pack_clustered(&tiny, p), pack_clustered(&tiny, off));
}

#[test]
fn one_damaged_copy_of_the_table_is_survived() {
    let (f, a) = tabled(2);
    for copy in 0..TABLE_COPIES {
        let (at, len) = table_at(&a, copy);
        for off in [0, len / 2, len - 1] {
            let mut bad = a.clone();
            bad[at + off] ^= 0x10;
            assert_eq!(unpack(&bad).unwrap(), interleaved(&f), "copy {copy}");
            // It is still a damaged archive, and `verify` says so.
            assert!(verify(IoCursor::new(&bad), 2).is_err());
        }
        // The frame's marker and checksum count as the copy too.
        for off in [1, TABLE_MAGIC.len() + 1] {
            let mut bad = a.clone();
            bad[at - TABLE_FRAME_HEAD + off] ^= 0x10;
            assert_eq!(unpack(&bad).unwrap(), interleaved(&f));
            assert!(verify(IoCursor::new(&bad), 2).is_err(), "copy {copy}");
        }
    }
}

#[test]
fn a_table_damaged_in_both_copies_is_an_error() {
    let (_, a) = tabled(2);
    let mut bad = a.clone();
    for copy in 0..TABLE_COPIES {
        let (at, len) = table_at(&a, copy);
        bad[at + len / 3 + copy] ^= 1;
    }
    let err = unpack(&bad).unwrap_err();
    assert!(
        matches!(&err, Error::Corrupt { what } if what.contains("quality table")),
        "{err}"
    );
    let mut sink = Vec::new();
    assert!(decompress_split(&bad[..], &mut [&mut sink, &mut Vec::new()], 2).is_err());
    assert!(decompress_records(&bad[..], 2, |_| ()).is_err());
    // A truncated archive that ends inside the frames is no different.
    let (at, _) = table_at(&a, 1);
    assert!(matches!(unpack(&a[..at + 5]), Err(Error::Truncated)));
}

/// `archive` with the table frames of `donor`, and the header's record rewritten to
/// name them if `rename`.
fn with_table_of(archive: &[u8], donor: &[u8], rename: bool) -> Vec<u8> {
    let (h, d) = (header(archive), header(donor));
    let (hl, dl) = (h.header_len as usize, d.header_len as usize);
    let mut head = archive[..hl - CRC_LEN].to_vec();
    if rename {
        let t = d.quality_table.unwrap();
        // The table's record is the header's last: 4 bytes of length, 8 of digest.
        let at = head.len() - QUALITY_TABLE_EXT_LEN;
        head[at..at + 4].copy_from_slice(&t.len.to_le_bytes());
        head[at + 4..].copy_from_slice(&t.digest.to_le_bytes());
    }
    let crc = crc32c(&head);
    head.extend_from_slice(&crc.to_le_bytes());
    head.extend_from_slice(&donor[dl..d.frames_end() as usize]);
    head.extend_from_slice(&archive[h.frames_end() as usize..]);
    head
}

#[test]
fn another_files_table_is_an_error_not_wrong_qualities() {
    let (_, a) = tabled(2);
    let other = files(Shape {
        seed: 99,
        ..Shape::new(2, 12_000)
    });
    let b = pack(&other, params());
    assert_ne!(
        header(&a).quality_table.unwrap().digest,
        header(&b).quality_table.unwrap().digest
    );
    // The frames alone: sound in themselves, and not the table the header names.
    let err = unpack(&with_table_of(&a, &b, false)).unwrap_err();
    assert!(
        matches!(&err, Error::Corrupt { what } if what.contains("quality table (both copies)")),
        "{err}"
    );
    // The frames and the header's record: the table reads, and every block refuses
    // it, because each names the table it was coded from.
    let err = unpack(&with_table_of(&a, &b, true)).unwrap_err();
    assert!(
        matches!(&err, Error::Corrupt { what } if what.contains("another quality table")),
        "{err}"
    );
    // Recovery, which skips what it cannot decode, gives no read from such a block.
    let mut out = Vec::new();
    let forged = with_table_of(&a, &b, true);
    let rec = decompress_recover(IoCursor::new(&forged), &mut out, 2).unwrap();
    assert_eq!((rec.blocks_recovered, out.len()), (0, 0));
}

#[test]
fn a_block_that_claims_the_wrong_table_fails_its_checks() {
    // Past the name check: a block coded from one table, relabelled as coded from
    // another and decoded from that one. The coder's own end-of-stream checks or
    // the block's quality digest must stop it.
    let raw = |seed| {
        let f = files(Shape {
            seed,
            ..Shape::new(2, 2000)
        });
        buffer_records(&interleaved(&f)).unwrap()
    };
    let (b1, b2) = (raw(1), raw(2));
    let fit = |b: &RawBlock| fit_block(b, 2, QualityBinning::Lossless).unwrap().unwrap();
    let (t1, t2) = (fit(&b1), fit(&b2));
    let qual = t1.encode(&b1.lens, &b1.seq, &b1.qual, 2).unwrap().unwrap();
    let block = |qual: &[u8]| {
        let plan = QualityPlan {
            precoded: Some(qual),
            ..QualityPlan::default()
        };
        compress_block(
            &b1,
            &Params::default(),
            Platform::Illumina,
            Contenders::ALL,
            plan,
        )
        .unwrap()
    };
    let good = decode_block_parts(&block(&qual), Shared::new(None, Some(&t1))).unwrap();
    assert_eq!(good.4, b1.qual);
    assert!(decode_block_parts(&block(&qual), Shared::new(None, Some(&t2))).is_err());
    assert!(decode_block_parts(&block(&qual), Shared::default()).is_err());
    let mut relabelled = qual.clone();
    relabelled[1..1 + DIGEST_LEN].copy_from_slice(&t2.stored_digest().to_le_bytes());
    assert!(decode_block_parts(&block(&relabelled), Shared::new(None, Some(&t2))).is_err());
}

#[test]
fn recovery_keeps_the_blocks_that_need_no_table() {
    let shape = Shape {
        wide: 8000..16_000,
        ..Shape::new(2, 24_000)
    };
    let f = files(shape);
    let a = pack(&f, params());
    let mut bad = a.clone();
    for copy in 0..TABLE_COPIES {
        let (at, _) = table_at(&a, copy);
        bad[at + 9] ^= 0xff;
    }
    assert!(unpack(&bad).is_err());
    let mut out = Vec::new();
    let rec = decompress_recover(IoCursor::new(&bad), &mut out, 2).unwrap();
    assert_eq!((rec.blocks_recovered, rec.blocks_skipped), (2, 4));
    let whole = interleaved(&f);
    let lines: Vec<&[u8]> = whole.split_inclusive(|&b| b == b'\n').collect();
    assert_eq!(out, lines[4 * 16_000..4 * 32_000].concat());
    // With the footer gone as well, the scan finds the same blocks.
    let cut = bad.len() - 30;
    let mut out = Vec::new();
    let rec = decompress_recover(IoCursor::new(&bad[..cut]), &mut out, 2).unwrap();
    assert_eq!(rec.blocks_recovered, 2);
}

#[test]
fn projection_reads_quality_with_the_table() {
    let (f, a) = tabled(2);
    let index = Index::read(IoCursor::new(&a)).unwrap();
    let SuffixParse::Parsed(tail) =
        Index::from_suffix(&a[a.len() - 4096..], a.len() as u64).unwrap()
    else {
        panic!("the footer fits in 4 KiB");
    };
    let ranges = index.quality_table_ranges().unwrap();
    assert_eq!(tail.quality_table_ranges().unwrap(), ranges);
    let fetch = |r: &std::ops::Range<u64>| &a[r.start as usize..r.end as usize];
    assert_eq!(fetch(&ranges[0]), fetch(&ranges[1]));
    index.verify_quality_table(fetch(&ranges[1])).unwrap();
    assert!(index.verify_quality_table(&fetch(&ranges[0])[1..]).is_err());
    assert!(index.decode_quality_table(&fetch(&ranges[0])[1..]).is_err());
    let table = index.decode_quality_table(fetch(&ranges[0])).unwrap();
    // An archive without a table has no bytes to verify as one.
    let plain = pack(
        &f,
        Params {
            static_quality: false,
            ..params()
        },
    );
    let no_table = Index::read(IoCursor::new(&plain)).unwrap();
    assert!(no_table.quality_table_ranges().is_none());
    assert!(no_table.verify_quality_table(fetch(&ranges[0])).is_err());
    assert!(no_table.verify_quality_table(&[]).is_err());

    let mut quals = Vec::new();
    for g in index.groups() {
        let coded = fetch(&g.stream_range(Stream::Quality));
        assert!(quality_needs_table(coded) && quality_needs_sequence(coded));
        assert!(decode_quality(coded).is_err());
        assert!(decode_quality_with_seq(coded, &[]).is_err());
        let (lens, seq) = decode_sequence(fetch(&g.stream_range(Stream::Sequence))).unwrap();
        let (qlens, q) = decode_quality_with_table(coded, &lens, &seq, &table).unwrap();
        assert_eq!(qlens, lens);
        quals.extend(q);

        let frame = &a[g.block_offset as usize..];
        let len = u64::from_le_bytes(frame[4..12].try_into().unwrap()) as usize;
        let payload = &frame[FRAME_HEAD_LEN..FRAME_HEAD_LEN + len];
        assert!(decode_block_contents(payload).is_err());
        let block = decode_block_contents_with_table(payload, Some(&table)).unwrap();
        assert_eq!(block.lengths, lens);
    }
    let want: Vec<u8> = interleaved(&f)
        .split(|&b| b == b'\n')
        .skip(3)
        .step_by(4)
        .flatten()
        .copied()
        .collect();
    assert_eq!(quals, want);
}

#[test]
fn headers_that_do_not_add_up_are_refused() {
    let (_, a) = tabled(2);
    let h = header(&a);
    let reheaded = |edit: &dyn Fn(&mut Vec<u8>)| {
        let mut head = a[..h.header_len as usize - CRC_LEN].to_vec();
        edit(&mut head);
        let crc = crc32c(&head);
        head.extend_from_slice(&crc.to_le_bytes());
        read_header(&mut &head[..])
    };
    // The bit without its record, and the record without its bit.
    let bare = reheaded(&|h| {
        h.truncate(h.len() - QUALITY_TABLE_EXT_BYTES);
        h[19..21].copy_from_slice(&0u16.to_le_bytes());
    });
    assert!(matches!(bare, Err(Error::Malformed(_))));
    let unflagged = reheaded(&|h| h[6..14].copy_from_slice(&0u64.to_le_bytes()));
    assert!(matches!(unflagged, Err(Error::Malformed(_))));
    // Three reads a spot, or another feature beside it: a newer writer's.
    let wide = reheaded(&|h| h[17] = 3);
    assert!(matches!(wide, Err(Error::UnsupportedFeature(_))));
    let grouped = reheaded(&|h| h[6] |= crate::feature::GROUPED as u8);
    assert!(matches!(grouped, Err(Error::UnsupportedFeature(_))));
    // With the shared reference it is known, but not with mode 7 as well.
    let shared = |more: u64| reheaded(&|h| h[6] |= (crate::feature::SHARED_REFERENCE | more) as u8);
    assert!(shared(0).is_ok());
    let ctxmix = shared(crate::feature::QUALITY_CTXMIX);
    assert!(matches!(ctxmix, Err(Error::UnsupportedFeature(_))));
    // A table longer than any table.
    let long = reheaded(&|h| {
        let at = h.len() - QUALITY_TABLE_EXT_LEN;
        h[at..at + 4].copy_from_slice(&(MAX_STORED_TABLE as u32 + 1).to_le_bytes());
    });
    assert!(matches!(long, Err(Error::Malformed(_))));
    // The release before this one knew two feature bits, and refuses the third.
    assert_eq!(h.required_features & 0b11, 0);
}

/// A table fitted to `spots` generated spots of `g` reads, and those reads.
fn fitted(g: usize, spots: usize, seed: u64) -> (RawBlock, QualityTable) {
    let f = files(Shape {
        seed,
        ..Shape::new(g, spots)
    });
    let b = buffer_records(&interleaved(&f)).unwrap();
    let t = fit_block(&b, g, QualityBinning::Lossless).unwrap().unwrap();
    (b, t)
}

/// A block of `b` as the container writes it, with `qual` as its quality stream.
fn block_with(b: &RawBlock, qual: &[u8]) -> Vec<u8> {
    let plan = QualityPlan {
        precoded: Some(qual),
        ..QualityPlan::default()
    };
    compress_block(
        b,
        &Params::default(),
        Platform::Illumina,
        Contenders::ALL,
        plan,
    )
    .unwrap()
}

#[test]
fn a_table_frame_has_to_pass_each_of_its_checks() {
    let ((_, t), (_, other)) = (fitted(2, 2000, 1), fitted(2, 2000, 2));
    assert_ne!(t.stored_digest(), other.stored_digest());
    let frame = |t: &QualityTable, crc: u32| {
        let mut f = TABLE_MAGIC.to_vec();
        f.extend_from_slice(&crc.to_le_bytes());
        f.extend_from_slice(t.bytes());
        f
    };
    let named = |len: &QualityTable, digest: &QualityTable| QualityTableHeader {
        len: len.bytes().len() as u32,
        digest: digest.stored_digest(),
    };
    let good = frame(&t, crc32c(t.bytes()));
    let read = check_table_frame(&good, &named(&t, &t)).expect("an intact frame");
    assert_eq!(read, t.bytes());
    // The checksum alone: these are the bytes the header names, under a CRC that is
    // not theirs.
    let bad_crc = frame(&t, crc32c(t.bytes()) ^ 1);
    assert!(check_table_frame(&bad_crc, &named(&t, &t)).is_none());
    // The digest alone: a frame that is sound in itself, of a table the header does
    // not name.
    let sound = frame(&other, crc32c(other.bytes()));
    assert!(check_table_frame(&sound, &named(&other, &other)).is_some());
    assert!(check_table_frame(&sound, &named(&other, &t)).is_none());
    // The marker alone.
    let mut bad_marker = good.clone();
    bad_marker[0] ^= 1;
    assert!(check_table_frame(&bad_marker, &named(&t, &t)).is_none());
}

#[test]
fn the_footer_has_to_agree_with_the_header_about_the_table() {
    let (_, a) = tabled(2);
    let h = header(&a);
    let end = a.len() - TRAILER_LEN;
    let footer_at = u64::from_le_bytes(a[end..end + 8].try_into().unwrap()) as usize;
    let groups = u32::from_le_bytes(a[footer_at..footer_at + 4].try_into().unwrap()) as usize;
    let entry = footer_at + 4 + FOOTER_GROUP_BYTES * groups;
    assert_eq!(a[entry..entry + 4], FOOTER_TABLE_MAGIC);
    let footer = read_footer(&mut IoCursor::new(&a), &h).expect("the footer as written");
    // Written back out, the footer is the bytes it was read from, table entry included.
    assert_eq!(footer.body_bytes(), a[footer_at..end - CRC_LEN]);
    // Each with the footer's own checksum made right again, so that only the
    // comparison with the header is left to refuse it.
    type Edit<'a> = &'a dyn Fn(&mut Vec<u8>);
    let edits: [Edit; 3] = [
        &|bad| bad[entry + 4] ^= 1,  // the table's offset
        &|bad| bad[entry + 12] ^= 1, // its length
        &|bad| drop(bad.drain(entry..entry + FOOTER_TABLE_BYTES)), // no entry at all
    ];
    for (i, edit) in edits.iter().enumerate() {
        let mut bad = a.clone();
        edit(&mut bad);
        let end = bad.len() - TRAILER_LEN;
        let crc = crc32c(&bad[footer_at..end - CRC_LEN]);
        bad[end - CRC_LEN..end].copy_from_slice(&crc.to_le_bytes());
        let err = read_footer(&mut IoCursor::new(&bad), &h).unwrap_err();
        assert!(
            matches!(&err, Error::Malformed(m) if m.contains("disagree about the quality table")),
            "edit {i}: {err}"
        );
        assert!(Index::read(IoCursor::new(&bad)).is_err(), "edit {i}");
        assert!(verify(IoCursor::new(&bad), 2).is_err(), "edit {i}");
    }
}

#[test]
fn the_quick_check_wants_both_copies_of_the_table() {
    let (_, a) = tabled(2);
    let dir = tempfile::tempdir().unwrap();
    let quick = |bytes: &[u8]| {
        let path = dir.path().join("a.fqxv");
        std::fs::write(&path, bytes).unwrap();
        verify_quick(&std::fs::File::open(&path).unwrap(), 2)
    };
    quick(&a).expect("an intact archive");
    for copy in 0..TABLE_COPIES {
        let (at, len) = table_at(&a, copy);
        // The table's bytes, then the frame's checksum.
        for pos in [at + len / 2, at - 2] {
            let mut bad = a.clone();
            bad[pos] ^= 4;
            let err = quick(&bad).unwrap_err();
            assert!(
                matches!(&err, Error::Corrupt { what } if what.contains("quality table")),
                "copy {copy}: {err}"
            );
        }
    }
}

#[test]
fn a_block_keeps_the_table_stream_only_if_it_is_smaller() {
    let (b, t) = fitted(2, 1500, 7);
    let from_table = t.encode(&b.lens, &b.seq, &b.qual, 2).unwrap().unwrap();
    let n = from_table.len();
    // A stand-in for today's stream, of a chosen length.
    let adaptive = |len: usize| vec![2u8; len];
    let plan = QualityPlan {
        table: Some((&t, 2)),
        ..QualityPlan::default()
    };
    let kept = |len: usize| {
        plan.code(&b, QualityBinning::Lossless, || Ok(adaptive(len)))
            .unwrap()
    };
    assert_eq!(kept(n + 1), from_table, "one byte smaller: the table's");
    assert_eq!(kept(n), adaptive(n), "a tie keeps today's");
    assert_eq!(
        kept(n - 1),
        adaptive(n - 1),
        "one byte larger keeps today's"
    );

    // The archive's decision: the first block has to save more than the table costs,
    // and either way its stream comes back, coded once.
    let cost = t.overhead();
    let decided = |len: usize| {
        adopt_table(Some(t.clone()), &b, 2, QualityBinning::Lossless, || {
            Ok(adaptive(len))
        })
        .unwrap()
        .expect("a table to decide on")
    };
    let d = decided(n + cost + 1);
    assert!(d.table.is_some() && d.coded == from_table);
    let d = decided(n + cost);
    assert!(d.table.is_none() && d.coded == adaptive(n + cost));
    let none = adopt_table(None, &b, 2, QualityBinning::Lossless, || Ok(adaptive(1)));
    assert!(none.unwrap().is_none());
}

#[test]
fn a_stream_that_lies_about_itself_is_refused() {
    for g in [1usize, 2] {
        let (b, t) = fitted(g, 1500, 5);
        let qual = t.encode(&b.lens, &b.seq, &b.qual, g).unwrap().unwrap();
        let shared = Shared::new(None, Some(&t));
        let whole = |qual: &[u8]| decode_block_parts(&block_with(&b, qual), shared);
        assert_eq!(whole(&qual).unwrap().4, b.qual);
        // The reads-per-spot byte has to be the archive's, which the table carries
        // from the header. A table read without the header cannot say, and the
        // coder's own checks are what is left.
        let bare = QualityTable::from_bytes(t.bytes()).unwrap();
        let per_spot = |e: Error| matches!(e, Error::Malformed(m) if m.contains("reads per spot"));
        for lie in [0u8, 1, 2, 3, 16, 255] {
            if usize::from(lie) == g {
                continue;
            }
            let mut q = qual.clone();
            q[1 + DIGEST_LEN] = lie;
            assert!(per_spot(whole(&q).unwrap_err()), "g={g} lie={lie}");
            let alone = decode_quality_with_table(&q, &b.lens, &b.seq, &t);
            assert!(per_spot(alone.unwrap_err()), "g={g} lie={lie}");
            assert!(decode_quality_with_table(&q, &b.lens, &b.seq, &bare).is_err());
        }
        // The method byte turned into the adaptive coder's, and the reverse.
        let mut q = qual.clone();
        q[0] = 2;
        assert!(whole(&q).is_err());
        let fqz = fqz_quality(&b, &Params::default(), Platform::Illumina, false).unwrap();
        assert_eq!(whole(&fqz).unwrap().4, b.qual);
        let mut q = fqz.clone();
        q[0] = QUAL_METHOD_STATIC;
        assert!(whole(&q).is_err());
        // A stream cut inside its head, or just past it.
        for cut in 1..=12 {
            assert!(whole(&qual[..cut]).is_err(), "cut {cut}");
            assert!(decode_quality_with_table(&qual[..cut], &b.lens, &b.seq, &t).is_err());
        }
    }
}

#[test]
fn every_reader_checks_reads_per_spot_against_the_header() {
    // A paired archive whose header is made to say one read a spot. Its streams
    // still say two, and would decode to the right qualities if nothing compared.
    let reheaded = |a: &[u8]| {
        let h = header(a);
        let mut bad = a[..h.header_len as usize - CRC_LEN].to_vec();
        assert_eq!(bad[17], 2);
        bad[17] = 1;
        let crc = crc32c(&bad);
        bad.extend_from_slice(&crc.to_le_bytes());
        bad.extend_from_slice(&a[h.header_len as usize..]);
        bad
    };
    let (f, a) = tabled(2);
    let bad = reheaded(&a);
    assert_eq!(header(&bad).group_size, 1);
    let err = unpack(&bad).unwrap_err();
    assert!(
        matches!(&err, Error::Malformed(m) if m.contains("reads per spot")),
        "{err}"
    );
    assert!(decompress_records(&bad[..], 2, |_| ()).is_err());
    let only = StreamSelection {
        names: false,
        sequence: false,
        quality: true,
    };
    assert!(decompress_records_select(&bad[..], 2, only, |_| ()).is_err());
    let counted = decompress_records_par(
        &bad[..],
        2,
        || 0u64,
        |n, _, _| {
            *n += 1;
            Ok(())
        },
        |a, b| a + b,
    );
    assert!(counted.is_err());
    assert!(
        RecordReader::new(IoCursor::new(bad.clone()), 2)
            .collect::<Result<Vec<Record>>>()
            .is_err()
    );
    // `verify` alone checks this layout's bytes and decodes nothing, and a header
    // rewritten together with its own CRC leaves the whole-file CRC as it was. The
    // check that decodes is the one that sees it.
    assert!(verify_roundtrip(IoCursor::new(&bad), 2).is_err());
    let mut out = Vec::new();
    let rec = decompress_recover(IoCursor::new(&bad), &mut out, 2).unwrap();
    assert_eq!((rec.blocks_recovered, out.len()), (0, 0));
    // The projection API, when its index has read the header.
    let index = Index::read(IoCursor::new(&bad)).unwrap();
    let fetch = |r: std::ops::Range<u64>| &bad[r.start as usize..r.end as usize];
    let ranges = index.quality_table_ranges().unwrap();
    let table = index
        .decode_quality_table(fetch(ranges[0].clone()))
        .unwrap();
    let g = index.groups()[0];
    let (lens, seq) = decode_sequence(fetch(g.stream_range(Stream::Sequence))).unwrap();
    let coded = fetch(g.stream_range(Stream::Quality));
    assert!(decode_quality_with_table(coded, &lens, &seq, &table).is_err());
    // The clustered layout, in both orders.
    for keep_order in [true, false] {
        let p = Params {
            reorder: true,
            keep_order,
            ..params()
        };
        let a = pack_clustered(&f, p);
        assert!(info(&a).static_quality_blocks > 0);
        assert!(unpack(&a).is_ok());
        let bad = reheaded(&a);
        assert!(unpack(&bad).is_err(), "keep_order {keep_order}");
        assert!(decompress_records_select(&bad[..], 2, only, |_| ()).is_err());
    }
}

#[test]
fn a_read_longer_than_the_vector_coders_take_round_trips() {
    // 300 ordinary reads, so that the block is not a long-read block, and one of
    // 20,000 bases: past the 16,384 the vector coders stop at.
    let (mut b, _) = fitted(1, 300, 3);
    let mut r = Rng(17);
    let seq: Vec<u8> = (0..20_000).map(|_| b"ACGT"[r.below(4)]).collect();
    let qual: Vec<u8> = seq
        .iter()
        .map(|&c| match (c, r.below(20)) {
            (_, 0) => b'#',
            (b'C', _) => b':',
            (b'G', _) => b',',
            _ => b'F',
        })
        .collect();
    b.push_raw(b"long", &seq, &qual);
    let t = fit_block(&b, 1, QualityBinning::Lossless).unwrap().unwrap();
    let plan = QualityPlan {
        table: Some((&t, 1)),
        ..QualityPlan::default()
    };
    let coded = plan
        .code(&b, QualityBinning::Lossless, || {
            fqz_quality(&b, &Params::default(), Platform::Illumina, false)
        })
        .unwrap();
    assert!(is_static(&coded), "the table's stream was not the smaller");
    let got = decode_block_parts(&block_with(&b, &coded), Shared::new(None, Some(&t))).unwrap();
    assert_eq!((got.2, got.3, got.4), (b.lens, b.seq, b.qual));
}

#[test]
fn clustered_quality_refuses_neighbours_that_do_not_fit() {
    let (b, t) = fitted(1, 3000, 4);
    let mut reads: Vec<Vec<u8>> = Vec::new();
    let mut at = 0;
    for &l in &b.lens {
        reads.push(b.seq[at..at + l as usize].to_vec());
        at += l as usize;
    }
    let q = t.encode(&b.lens, &b.seq, &b.qual, 1).unwrap().unwrap();
    let pool = build_pool(2).unwrap();
    let n = reads.len();
    let unflipped = vec![0u8; n.div_ceil(8)];
    type Out = Result<Vec<(Vec<u32>, Vec<u8>)>>;
    let run = |payloads: &[Vec<u8>],
               table: Option<&QualityTable>,
               reads: &[Vec<u8>],
               block_reads: &[usize],
               flip: &[u8],
               perm: &[u8],
               keep: bool|
     -> Out {
        decode_clustered_quality(&pool, payloads, table, reads, block_reads, flip, perm, keep)
    };
    let one = [q.clone()];
    let good = run(&one, Some(&t), &reads, &[n], &unflipped, &[], false).unwrap();
    assert_eq!(good[0].1, b.qual);

    let flipped = vec![0xffu8; n.div_ceil(8)];
    let mut shorter = reads.clone();
    shorter.pop();
    let mut longer = reads.clone();
    longer[7].push(b'A');
    let empties = vec![Vec::new(); n];
    let two = [q.clone(), Vec::new()];
    let cut = [q[..10].to_vec()];
    let cases: Vec<(&str, Out)> = vec![
        (
            "two block counts for one payload",
            run(&one, Some(&t), &reads, &[n - 1, 1], &unflipped, &[], false),
        ),
        (
            "a block count past the reads",
            run(&one, Some(&t), &reads, &[n + 1], &unflipped, &[], false),
        ),
        (
            "no flip bitmap",
            run(&one, Some(&t), &reads, &[n], &[], &[], false),
        ),
        (
            "a flip bitmap a byte short",
            run(&one, Some(&t), &reads, &[n], &unflipped[1..], &[], false),
        ),
        (
            "every read flipped",
            run(&one, Some(&t), &reads, &[n], &flipped, &[], false),
        ),
        (
            "one read missing",
            run(
                &one,
                Some(&t),
                &shorter,
                &[n - 1],
                &unflipped[..(n - 1).div_ceil(8)],
                &[],
                false,
            ),
        ),
        (
            "one read a base longer",
            run(&one, Some(&t), &longer, &[n], &unflipped, &[], false),
        ),
        (
            "all reads empty",
            run(&one, Some(&t), &empties, &[n], &unflipped, &[], false),
        ),
        ("no reads", run(&one, Some(&t), &[], &[0], &[], &[], false)),
        (
            "original order, no permutation",
            run(&one, Some(&t), &reads, &[n], &unflipped, &[], true),
        ),
        (
            "original order, a permutation that is not one",
            run(
                &one,
                Some(&t),
                &reads,
                &[n],
                &unflipped,
                &[1, 2, 3, 4, 5, 6, 7, 8, 9],
                true,
            ),
        ),
        (
            "no table",
            run(&one, None, &reads, &[n], &unflipped, &[], false),
        ),
        (
            "a stream cut to its head",
            run(&cut, Some(&t), &reads, &[n], &unflipped, &[], false),
        ),
        (
            "a second, empty payload",
            run(&two, Some(&t), &reads, &[n, 0], &unflipped, &[], false),
        ),
    ];
    for (what, out) in cases {
        assert!(out.is_err(), "{what}: decoded");
    }
}

#[test]
fn many_small_blocks_never_stall_the_streaming_compressor() {
    // One read a block and one or two workers: every channel of the pipeline is
    // full almost at once. The first block is not sent through one, so nothing
    // here depends on which thread gets going first.
    let f = files(Shape::new(1, 64));
    for threads in [1, 2] {
        for static_quality in [false, true] {
            let p = Params {
                block_reads: 1,
                threads,
                static_quality,
                ..Params::default()
            };
            let first = pack(&f, p.clone());
            assert_eq!(unpack(&first).unwrap(), f[0]);
            for _ in 0..20 {
                assert_eq!(pack(&f, p.clone()), first);
            }
        }
    }
}

#[allow(clippy::type_complexity)]
fn spots_strategy() -> impl Strategy<Value = (usize, Vec<(Vec<u8>, Vec<u8>)>)> {
    (1..=2usize, 0..30usize, 1..=4usize).prop_flat_map(|(group, spots, nvals)| {
        let q = prop::sample::select(b"F:,#"[..nvals].to_vec());
        let read = (0..60usize).prop_flat_map(move |len| {
            (
                prop::collection::vec(q.clone(), len),
                prop::collection::vec(prop::sample::select(b"ACGTNacgt.".to_vec()), len),
            )
        });
        (Just(group), prop::collection::vec(read, spots * group))
    })
}

proptest! {
    /// Any small block: one or two reads a spot, any lengths including zero, one to
    /// four quality values. A block as the container writes it, with its quality
    /// coded from a table whichever coder would have won.
    #[test]
    fn any_block_round_trips_from_its_table((group, reads) in spots_strategy()) {
        let mut b = RawBlock::default();
        for (i, (q, s)) in reads.iter().enumerate() {
            b.push_raw(format!("r{i}").as_bytes(), s, q);
        }
        let Some(table) = fit_block(&b, group, QualityBinning::Lossless).unwrap() else {
            prop_assert!(b.n_reads() == 0);
            return Ok(());
        };
        let table = QualityTable::from_bytes(table.bytes()).unwrap();
        let qual = table.encode(&b.lens, &b.seq, &b.qual, group).unwrap().unwrap();
        let plan = QualityPlan { precoded: Some(&qual), ..QualityPlan::default() };
        let payload =
            compress_block(&b, &Params::default(), Platform::Illumina, Contenders::ALL, plan)
                .unwrap();
        let shared = Shared::new(None, Some(&table));
        let (n, _, lens, seq, got) = decode_block_parts(&payload, shared).unwrap();
        prop_assert_eq!((n, lens, seq, got), (b.n_reads(), b.lens.clone(), b.seq.clone(), b.qual.clone()));
        // Quality alone, and a damaged stream: an error or the same qualities.
        let only = StreamSelection { names: false, sequence: false, quality: true };
        prop_assert_eq!(decode_block_parts_select(&payload, shared, only).unwrap().4, b.qual.clone());
    }

    /// Whole small inputs through the public entry points, flag on: the reads come
    /// back, and nothing is larger than without the flag.
    #[test]
    fn small_inputs_round_trip_and_are_never_larger((group, reads) in spots_strategy(), block_reads in 2..40usize) {
        let mut fs = vec![Vec::new(); group];
        for (i, (q, s)) in reads.iter().enumerate() {
            // `.` is a base only where a line cannot start with it; keep names apart.
            let f = &mut fs[i % group];
            f.extend_from_slice(format!("@r{} {}\n", i / group, i % group + 1).as_bytes());
            f.extend_from_slice(s);
            f.extend_from_slice(b"\n+\n");
            f.extend_from_slice(q);
            f.push(b'\n');
        }
        let p = Params { block_reads, ..params() };
        let off = Params { static_quality: false, ..p.clone() };
        let a = pack(&fs, p);
        prop_assert!(a.len() <= pack(&fs, off).len());
        prop_assert_eq!(unpack(&a).unwrap(), interleaved(&fs));
    }
}
