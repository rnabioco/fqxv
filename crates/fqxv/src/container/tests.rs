use super::shared_tests::footer_of;
use super::verify::verify_whole_file_crc;
use super::*;

const SAMPLE: &[u8] = b"\
@SRR1.1 INST:1:FC:1:1101:1000:2000 length=8\n\
ACGTACGT\n\
+SRR1.1 INST:1:FC:1:1101:1000:2000 length=8\n\
IIIIFFF#\n\
@SRR1.2 INST:1:FC:1:1101:1005:2050 length=8\n\
NNGGCCTA\n\
+\n\
###IIIFF\n";

pub(super) fn compress_bytes(input: &[u8], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    compress(input, &mut out, params).expect("compress");
    out
}

/// The records of four-line FASTQ text.
pub(super) fn parse_fastq(fastq: &[u8]) -> Vec<super::records::Record> {
    let mut recs = Vec::new();
    let mut lines = fastq.split(|&b| b == b'\n');
    while let Some(name) = lines.next() {
        if name.is_empty() {
            break; // trailing newline
        }
        let seq = lines.next().unwrap();
        let _plus = lines.next().unwrap();
        let qual = lines.next().unwrap();
        recs.push(super::records::Record {
            name: name[1..].to_vec(), // strip '@'
            seq: seq.to_vec(),
            qual: qual.to_vec(),
        });
    }
    recs
}

/// Force the single-end clustered reorder layout, bypassing the never-worse gate
/// (#196). Tests of the clustered layout's own machinery use small exact-duplicate
/// fixtures on which the gate legitimately picks the plain layout, so a gated
/// `compress` no longer yields a clustered archive; this restores one without
/// weakening the production gate.
fn compress_reorder_clustered(input: &[u8], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    super::reorder::compress_clustered_forced(input, &mut out, params, 1)
        .expect("clustered compress");
    out
}

/// `Stats::out_bytes` of the clustered layout is the length of the archive, with
/// the name-template frame empty (names stored) and not (names regenerated) (#437).
#[test]
fn reorder_out_bytes_is_the_archive_length() {
    let input = dup_rich_input('x');
    for (keep_order, regenerate_names) in [(true, false), (false, false), (false, true)] {
        let params = Params {
            reorder: true,
            keep_order,
            regenerate_names,
            ..Params::default()
        };
        let mut archive = Vec::new();
        let stats = super::reorder::compress_clustered_forced(&input[..], &mut archive, params, 1)
            .expect("clustered compress");
        assert_eq!(
            archive[HDR_OFF_FLAGS] & FLAG_REGEN_NAMES != 0,
            regenerate_names
        );
        assert_eq!(
            stats.out_bytes,
            archive.len() as u64,
            "keep_order={keep_order} regenerate_names={regenerate_names}"
        );
    }
}

/// `Stats::out_bytes` after decoding the clustered layout is the length of the FASTQ
/// written, to one output and split (#439).
#[test]
fn reorder_decode_out_bytes_is_the_fastq_length() {
    let input = dup_rich_input('x');
    for (keep_order, regenerate_names) in [(true, false), (false, false), (false, true)] {
        let params = Params {
            reorder: true,
            keep_order,
            regenerate_names,
            ..Params::default()
        };
        let archive = compress_reorder_clustered(&input, params);
        let mut out = Vec::new();
        let stats = decompress(&archive[..], &mut out, 1).unwrap();
        assert!(!out.is_empty());
        assert_eq!(
            stats.out_bytes,
            out.len() as u64,
            "keep_order={keep_order} regenerate_names={regenerate_names}"
        );
    }

    let mut paired = Vec::new();
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    super::reorder::compress_clustered_forced(&input[..], &mut paired, params, 2).unwrap();
    let mut whole = Vec::new();
    let stats = decompress(&paired[..], &mut whole, 1).unwrap();
    assert_eq!(stats.out_bytes, whole.len() as u64);
    let mut parts = [Vec::new(), Vec::new()];
    let stats = decompress_split(&paired[..], &mut parts, 1).unwrap();
    assert!(parts.iter().all(|p| !p.is_empty()));
    assert_eq!(stats.out_bytes, (parts[0].len() + parts[1].len()) as u64);
}

/// A keep-order archive never has a name template. One that does (only a crafted one)
/// has no names to emit, so every decoder must refuse it: they used to index the empty
/// name list, or hand out empty names (#439).
#[test]
fn keep_order_with_a_name_template_is_refused() {
    // Put a template in the empty template frame, which follows n and the flip and
    // permutation frames.
    let craft = |group_size: u8| {
        let params = Params {
            reorder: true,
            keep_order: true,
            ..Params::default()
        };
        let mut archive = Vec::new();
        let input = dup_rich_input('x');
        super::reorder::compress_clustered_forced(&input[..], &mut archive, params, group_size)
            .unwrap();
        let mut c = io::Cursor::new(&archive[..]);
        let header = read_header(&mut c).unwrap();
        assert_ne!(header.flags & FLAG_KEEP_ORDER, 0);
        c.set_position(header.header_len + 8);
        read_framed(&mut c, "flip").unwrap();
        read_framed(&mut c, "permutation").unwrap();
        let at = c.position() as usize;
        assert!(read_framed(&mut c, "template").unwrap().is_empty());
        let end = c.position() as usize;
        let mut frame = Vec::new();
        write_framed(
            &mut frame,
            &fqxv_tokenizer::NameTemplate::renumber().to_bytes(),
        )
        .unwrap();
        archive.splice(at..end, frame);
        archive
    };
    let refused = |what: &str, r: Result<()>| {
        assert!(matches!(r, Err(Error::Malformed(_))), "{what}: {r:?}");
    };

    for g in [1u8, 2] {
        let a = craft(g);
        let a = &a[..];
        refused("decompress", decompress(a, io::sink(), 1).map(drop));
        let mut parts = vec![Vec::new(); usize::from(g)];
        refused("split", decompress_split(a, &mut parts, 1).map(drop));
        refused("records", decompress_records(a, 1, |_| {}).map(drop));
        refused("verify", verify(io::Cursor::new(a), 1));
        for sel in [
            StreamSelection::ALL,
            StreamSelection::NAMES_ONLY,
            StreamSelection::SEQUENCE_ONLY,
            StreamSelection::QUALITY_ONLY,
        ] {
            refused(
                &format!("select {sel:?}"),
                decompress_records_select(a, 1, sel, |_| {}).map(drop),
            );
            refused(
                &format!("parallel select {sel:?}"),
                decompress_records_par_select(a, 1, sel, || (), |_, _, _| Ok(()), |_, _| ())
                    .map(drop),
            );
        }
    }
}

/// A truncated FASTQ must be an error in BOTH `--order` modes, not an abort in
/// one of them.
///
/// The reorder path derives its byte offsets from `lens` alone and then indexes
/// `seq`/`qual` with them, so a quality line cut short made every slice out of
/// bounds — and the release profile is `panic = "abort"`, so `--order any`
/// core-dumped on a file `--order preserve` rejected cleanly. Truncation is the
/// most ordinary corruption there is (an interrupted download, a broken pipe),
/// and the two modes disagreeing about whether a file is valid is the bug.
///
/// Asserts they agree, rather than merely that each returns something: an
/// `is_err()` on the reorder path alone would have passed while it aborted, since
/// an abort is not an `Err`.
#[test]
fn a_truncated_fastq_errors_in_both_order_modes() {
    // Last record's quality line is cut short: lens sum past the qual buffer.
    let truncated = b"@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n@r2\nTTGGCCAATTGG\n+\nFFF";

    let plain = compress(&truncated[..], &mut Vec::new(), Params::default());
    let reordered = compress(
        &truncated[..],
        &mut Vec::new(),
        Params {
            reorder: true,
            ..Params::default()
        },
    );

    assert!(plain.is_err(), "plain path must reject a truncated record");
    assert!(
        reordered.is_err(),
        "reorder path must reject it too — it used to abort here"
    );
    assert_eq!(
        plain.unwrap_err().to_string(),
        reordered.unwrap_err().to_string(),
        "both modes must reject the same input with the same message"
    );
}

/// A per-record sequence/quality length mismatch must be rejected at parse time,
/// even when a second record mis-compensates so the *block totals* match.
///
/// The block-level check only compares total quality bytes against the summed
/// read lengths, so `(seq 4, qual 2)` followed by `(seq 2, qual 4)` netted out and
/// slipped through — then decode sliced both streams with the same `lens` and
/// silently handed r1 two of r2's quality bytes. Worse, `--verify` re-derived its
/// digests from that same wrong `lens` and reported success. The fix rejects the
/// first mis-sized record up front; this asserts it does, in both order modes.
#[test]
fn compensating_seq_qual_mismatch_is_rejected() {
    // Totals are 6 seq / 6 qual, but neither record has seq_len == qual_len.
    let input = b"@r1\nAAAA\n+\nII\n@r2\nCC\n+\nGGGG\n";

    let plain = compress(&input[..], &mut Vec::new(), Params::default());
    let reordered = compress(
        &input[..],
        &mut Vec::new(),
        Params {
            reorder: true,
            ..Params::default()
        },
    );

    assert!(
        matches!(&plain, Err(Error::Input { input: 0, read: 1, error })
            if matches!(**error, Error::RecordLengthMismatch { seq: 4, qual: 2 })),
        "plain path must reject the first mis-sized record, got {plain:?}"
    );
    assert!(
        reordered.is_err(),
        "reorder path must reject it too, not silently misalign quality"
    );
}

#[test]
fn roundtrip_normalizes_plus() {
    let archive = compress_bytes(SAMPLE, Params::default());
    let mut fastq = Vec::new();
    decompress(&archive[..], &mut fastq, 1).expect("decompress");
    let expected = b"\
@SRR1.1 INST:1:FC:1:1101:1000:2000 length=8\n\
ACGTACGT\n\
+\n\
IIIIFFF#\n\
@SRR1.2 INST:1:FC:1:1101:1005:2050 length=8\n\
NNGGCCTA\n\
+\n\
###IIIFF\n";
    assert_eq!(fastq, expected);
}

/// #49: the raw definition line must round-trip byte-exactly — a trailing
/// separator or a tab must not be dropped or rewritten to a space.
const SEP_EDGE: &[u8] = b"\
@a:b:c:d \nACGTACGTACGT\n+\nIIIIIIIIIIII\n\
@id\tdesc\nTTGGCCAATTGG\n+\nFFFFFFFFFFFF\n\
@plain desc\nAACCGGTTAACC\n+\nJJJJJJJJJJJJ\n\
@bare\nACGTACGTACGT\n+\nKKKKKKKKKKKK\n";

#[test]
fn preserves_trailing_and_tab_separators_plain() {
    let archive = compress_bytes(SEP_EDGE, Params::default());
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(
        out, SEP_EDGE,
        "plain path must preserve headers byte-exactly"
    );
}

#[test]
fn preserves_trailing_and_tab_separators_reorder() {
    let archive = compress_bytes(
        SEP_EDGE,
        Params {
            reorder: true,
            ..Params::default()
        },
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    // Single-end reorder may change read order, so compare the record set.
    assert_eq!(
        record_set(&out),
        record_set(SEP_EDGE),
        "reorder path must preserve headers byte-exactly"
    );
}

#[test]
fn preserves_separators_multi_file() {
    let r1: &[u8] = b"@a:b \nACGT\n+\nIIII\n@c\td\nTTTT\n+\nFFFF\n";
    let r2: &[u8] = b"@a:b \nGGGG\n+\nJJJJ\n@c\td\nCCCC\n+\nKKKK\n";
    let readers: Vec<Box<dyn io::Read + Send>> = vec![Box::new(r1), Box::new(r2)];
    let mut archive = Vec::new();
    compress_multi(readers, &mut archive, Params::default()).unwrap();
    let (mut m1, mut m2) = (Vec::new(), Vec::new());
    decompress_split(&archive[..], &mut [&mut m1, &mut m2], 1).unwrap();
    assert_eq!(m1, r1, "mate 1 header not byte-exact");
    assert_eq!(m2, r2, "mate 2 header not byte-exact");
}

#[test]
fn classify_header_reads_platform_from_name_grammar() {
    // Illumina Casava 1.8 name + description.
    assert_eq!(
        classify_header(b"M01234:12:000-ABC:1:1101:1234:5678 1:N:0:ATCACG"),
        Platform::Illumina
    );
    // Older Illumina with #index/mate.
    assert_eq!(
        classify_header(b"HWUSI:2:3:4:5#ATCACG/1"),
        Platform::Illumina
    );
    // Nanopore: UUID name, and the runid= description tag alone.
    assert_eq!(
        classify_header(b"1a2b3c4d-5e6f-7a8b-9c0d-1e2f3a4b5c6d runid=x read=1 ch=100"),
        Platform::Nanopore
    );
    assert_eq!(
        classify_header(b"anything runid=deadbeef ch=42"),
        Platform::Nanopore
    );
    // PacBio movie/zmw/ccs.
    assert_eq!(
        classify_header(b"m64011_190228_190319/1001/ccs"),
        Platform::PacBio
    );
    // MGI/BGI V-prefixed flowcell.
    assert_eq!(
        classify_header(b"V300026399L1C001R0010000001/1"),
        Platform::MgiBgi
    );
    // Every mate suffix is dropped, not only `/1` and `/2` (#439).
    for m in 1..=4 {
        for (name, want) in [
            ("M01234:12:000-ABC:1:1101:1234:5678", Platform::Illumina),
            ("HWUSI:2:3:4:5", Platform::Illumina),
            ("HWUSI:2:3:4:5#ATCACG", Platform::Illumina),
            ("V300026399L1C001R0010000001", Platform::MgiBgi),
        ] {
            let name = format!("{name}/{m}");
            assert_eq!(classify_header(name.as_bytes()), want, "{name}");
        }
    }
    // `/0` and `/5` mark no mate.
    for m in [0, 5] {
        let name = format!("HWUSI:2:3:4:5/{m}");
        assert_eq!(classify_header(name.as_bytes()), Platform::Unknown);
    }
    // Bare names match nothing.
    assert_eq!(classify_header(b"read_42"), Platform::Unknown);
    assert_eq!(classify_header(b"SRR1.1"), Platform::Unknown);
}

#[test]
fn platform_is_detected_stored_and_reported() {
    let ont = b"\
@1a2b3c4d-5e6f-7a8b-9c0d-1e2f3a4b5c6d runid=x read=1 ch=100\n\
ACGTACGT\n+\nIIIIFFF#\n";
    let archive = compress_bytes(ont, Params::default());
    assert_eq!(
        inspect(std::io::Cursor::new(&archive)).unwrap().platform,
        Platform::Nanopore
    );
    // peek reads it from the header flags too.
    assert_eq!(peek(&archive[..]).unwrap().platform, Platform::Nanopore);
}

/// A file holding only the third or fourth member of each spot is recorded as
/// Illumina, as one holding only the first or second is (#439).
#[test]
fn illumina_is_detected_from_every_mate_suffix() {
    for m in 1..=4 {
        for reorder in [false, true] {
            let mut input = Vec::new();
            for i in 0..20 {
                input.extend_from_slice(
                    format!("@M01234:12:000-ABC:1:1101:{i}:2000/{m}\nACGTACGT\n+\nIIIIFFF#\n")
                        .as_bytes(),
                );
            }
            let params = Params {
                reorder,
                keep_order: true,
                ..Params::default()
            };
            let archive = compress_bytes(&input, params);
            assert_eq!(
                peek(&archive[..]).unwrap().platform,
                Platform::Illumina,
                "/{m} reorder={reorder}"
            );
            let mut out = Vec::new();
            decompress(&archive[..], &mut out, 1).unwrap();
            assert_eq!(out, input, "/{m} reorder={reorder}");
        }
    }
}

#[test]
fn platform_override_forces_recorded_value() {
    // Bare names would auto-detect Unknown; the override wins.
    let params = Params {
        platform: Some(Platform::PacBio),
        ..Params::default()
    };
    let archive = compress_bytes(SAMPLE, params);
    assert_eq!(
        inspect(std::io::Cursor::new(&archive)).unwrap().platform,
        Platform::PacBio
    );
}

#[test]
fn platform_survives_paired_and_reorder_paths() {
    // Paired input flows through compress_multi's streaming drive path.
    let mate = |m: &str| {
        format!("@M01234:12:000-ABC:1:1101:1000:2000 {m}:N:0:ATCACG\nACGT\n+\nIIII\n").into_bytes()
    };
    let (r1, r2) = (mate("1"), mate("2"));
    let mut archive = Vec::new();
    let readers: Vec<Box<dyn Read + Send>> =
        vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
    compress_multi(readers, &mut archive, Params::default()).unwrap();
    assert_eq!(peek(&archive[..]).unwrap().platform, Platform::Illumina);

    // Reorder (global-cluster) path stores it in its own header.
    let ont = b"\
@1a2b3c4d-5e6f-7a8b-9c0d-1e2f3a4b5c6d runid=x read=1 ch=100\n\
ACGTACGTACGT\n+\nIIIIFFF#IIII\n";
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let archive = compress_bytes(ont, params);
    assert_eq!(peek(&archive[..]).unwrap().platform, Platform::Nanopore);
}

#[test]
fn illumina_reorder_without_reference_roundtrips() {
    // Regression: the platform tag used to live in flags bits 5-7, where
    // `Platform::Illumina` (code 1) produced exactly 0x20 == FLAG_GLOBAL_REFERENCE.
    // An Illumina archive in the global-reorder layout that did not adopt a
    // reference (`use_reference` is false whenever the reference does not
    // strictly win — e.g. on non-redundant data like this) still advertised one,
    // and decode died on `Corrupt { what: "reorder global reference" }`. The tag
    // now has its own header byte; the platform must never imply a flag.
    let mut input = Vec::new();
    let mut state: u32 = 12345;
    for i in 0..64 {
        let mut seq = Vec::new();
        for _ in 0..60 {
            // Deterministic LCG: non-redundant bases so no reference wins.
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            seq.push(b"ACGT"[(state >> 16) as usize % 4]);
        }
        input.extend_from_slice(
            format!("@M01234:12:000-ABC:1:1101:{i}:2000 1:N:0:ATCACG\n").as_bytes(),
        );
        input.extend_from_slice(&seq);
        input.extend_from_slice(b"\n+\n");
        input.extend_from_slice(&[b'I'; 60]);
        input.push(b'\n');
    }
    // keep_order so the exact input is reconstructible; the global-reorder
    // layout (and thus the flags/platform header path) is exercised either way.
    let params = Params {
        reorder: true,
        keep_order: true,
        ..Params::default()
    };
    let archive = compress_bytes(&input, params);
    // The platform must survive, and the archive must decode.
    assert_eq!(peek(&archive[..]).unwrap().platform, Platform::Illumina);
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).expect("decompress Illumina+reorder archive");
    assert_eq!(out, input, "Illumina + reorder must round-trip");
}

fn make_reads(tag: &str, n: usize) -> Vec<u8> {
    let mut v = Vec::new();
    for i in 0..n {
        v.extend_from_slice(format!("@r.{i} {tag}\nACGT\n+\nIIII\n").as_bytes());
    }
    v
}

#[test]
fn content_stats_and_metadata() {
    // Two reads of different lengths with hand-countable content.
    let input = b"@r0 x\nACGTACGT\n+\nIIIIIIII\n@r1 x\nACGTN\n+\n!!!!!\n";
    let archive = compress_bytes(
        input,
        Params {
            threads: 1,
            ..Params::default()
        },
    );

    // Metadata is read from the header + footer without decoding.
    let info = inspect(io::Cursor::new(&archive)).unwrap();
    assert_eq!(
        info.format_version,
        (u16::from(FORMAT_MAJOR) << 8) | u16::from(FORMAT_MINOR)
    );
    assert!(info.whole_file_crc.is_some(), "plain layout stores the CRC");
    assert_eq!(info.reads, 2);

    // Content stats require a full decode.
    let cs = content_stats(&archive[..], 1).unwrap();
    assert_eq!(cs.reads, 2);
    assert_eq!(cs.bases, 13);
    assert_eq!((cs.min_len, cs.max_len), (5, 8));
    assert!(!cs.fixed_length());
    assert_eq!((cs.a, cs.c, cs.g, cs.t, cs.n, cs.other), (3, 3, 3, 3, 1, 0));
    assert_eq!(cs.gc_fraction(), Some(0.5));
    assert_eq!(cs.mean_len(), Some(6.5));
    // 'I' is Phred 40, '!' is Phred 0.
    assert_eq!(cs.qual_hist[40], 8);
    assert_eq!(cs.qual_hist[0], 5);
    assert_eq!(cs.qual_sum, 8 * 40);
    assert!((cs.mean_quality().unwrap() - 320.0 / 13.0).abs() < 1e-9);

    // Thread count must not change the summary (decode is deterministic).
    assert_eq!(content_stats(&archive[..], 4).unwrap(), cs);
}

#[test]
fn paired_roundtrip_splits() {
    let r1 = make_reads("a", 3);
    let r2 = make_reads("b", 3);
    let mut archive = Vec::new();
    let readers: Vec<Box<dyn Read + Send>> =
        vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
    let s = compress_multi(readers, &mut archive, Params::default()).unwrap();
    assert_eq!(s.reads, 6);
    assert_eq!(peek(&archive[..]).unwrap().group_size, 2);

    let (mut o1, mut o2) = (Vec::new(), Vec::new());
    {
        let mut outs: Vec<&mut Vec<u8>> = vec![&mut o1, &mut o2];
        decompress_split(&archive[..], &mut outs, 1).unwrap();
    }
    assert_eq!(o1, r1);
    assert_eq!(o2, r2);
}

#[test]
fn single_cell_four_way_roundtrip() {
    // 10x-style: R1, R2, I1, I2.
    let files: Vec<Vec<u8>> = ["R1", "R2", "I1", "I2"]
        .iter()
        .map(|t| make_reads(t, 5))
        .collect();
    let mut archive = Vec::new();
    let readers: Vec<Box<dyn Read + Send>> = files
        .iter()
        .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>)
        .collect();
    compress_multi(readers, &mut archive, Params::default()).unwrap();
    assert_eq!(peek(&archive[..]).unwrap().group_size, 4);

    let mut outs: Vec<Vec<u8>> = vec![Vec::new(); 4];
    decompress_split(&archive[..], &mut outs, 1).unwrap();
    assert_eq!(outs, files);
}

#[test]
fn paired_split_spans_multiple_blocks() {
    // De-interleaving is a block-local `i % g`, correct only because every block
    // starts on member 0. A single-block archive can't exercise that; force many
    // blocks with a tiny target so the split must re-anchor per block.
    let r1 = make_reads("a", 25);
    let r2 = make_reads("b", 25);
    let mut archive = Vec::new();
    let readers: Vec<Box<dyn Read + Send>> =
        vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
    compress_multi(
        readers,
        &mut archive,
        Params {
            block_reads: 4,
            ..Params::default()
        },
    )
    .unwrap();
    assert_eq!(peek(&archive[..]).unwrap().group_size, 2);
    assert!(
        inspect(io::Cursor::new(&archive[..])).unwrap().blocks > 1,
        "test must span multiple blocks to cover per-block member re-anchoring"
    );

    let (mut o1, mut o2) = (Vec::new(), Vec::new());
    {
        let mut outs: Vec<&mut Vec<u8>> = vec![&mut o1, &mut o2];
        decompress_split(&archive[..], &mut outs, 1).unwrap();
    }
    assert_eq!(o1, r1, "R1 must reassemble across block boundaries");
    assert_eq!(o2, r2, "R2 must reassemble across block boundaries");
}

#[test]
fn grouped_block_rejects_partial_spot() {
    // The whole-spots invariant (a block's read count is a multiple of g) is
    // enforced at encode but nowhere recorded on disk, so `split_fastq_of`
    // guards it: a block whose count is not a multiple of g would otherwise
    // silently misroute the trailing partial spot. Build a valid 3-read block
    // (a plain single-end archive) and feed it to the grouped splitter as g = 2.
    let archive = compress_bytes(&make_reads("x", 3), Params::default());
    let len_off = HEADER_LEN + BLOCK_MAGIC.len();
    let payload_len =
        u64::from_le_bytes(archive[len_off..len_off + 8].try_into().unwrap()) as usize;
    let start = HEADER_LEN + FRAME_HEAD_LEN;
    let payload = &archive[start..start + payload_len];

    // g that divides the count still decodes; g = 2 does not divide 3 and errors.
    let split = |g| {
        let parts = block::decode_block_parts(payload, Shared::default()).unwrap();
        split_fastq_of(parts, g, Vec::new)
    };
    assert!(split(1).is_ok());
    assert!(split(3).is_ok());
    let err = split(2).unwrap_err();
    assert!(
        matches!(err, Error::Malformed(_)),
        "partial-spot block must be rejected, got {err:?}"
    );
}

#[test]
fn grouped_archive_streams_interleaved() {
    let r1 = b"@r.1 a\nACGT\n+\nIIII\n";
    let r2 = b"@r.1 b\nGGGG\n+\n####\n";
    let mut archive = Vec::new();
    let readers: Vec<Box<dyn Read + Send>> =
        vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
    compress_multi(readers, &mut archive, Params::default()).unwrap();
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, b"@r.1 a\nACGT\n+\nIIII\n@r.1 b\nGGGG\n+\n####\n");
}

// Two paired spots, mates interleaved on one stream with /1 /2 names.
const INTERLEAVED: &[u8] = b"\
@s1/1\nAAAA\n+\nIIII\n\
@s1/2\nTTTT\n+\nFFFF\n\
@s2/1\nCCCC\n+\nIIII\n\
@s2/2\nGGGG\n+\nFFFF\n";

#[test]
fn interleaved_stream_forces_pairing_and_splits() {
    let mut archive = Vec::new();
    let s = compress_interleaved(INTERLEAVED, &mut archive, Params::default(), 2).unwrap();
    assert_eq!(s.reads, 4);
    assert_eq!(s.group_size, 2);
    assert_eq!(peek(&archive[..]).unwrap().group_size, 2);

    let (mut o1, mut o2) = (Vec::new(), Vec::new());
    {
        let mut outs: Vec<&mut Vec<u8>> = vec![&mut o1, &mut o2];
        decompress_split(&archive[..], &mut outs, 1).unwrap();
    }
    assert_eq!(o1, b"@s1/1\nAAAA\n+\nIIII\n@s2/1\nCCCC\n+\nIIII\n");
    assert_eq!(o2, b"@s1/2\nTTTT\n+\nFFFF\n@s2/2\nGGGG\n+\nFFFF\n");
}

#[test]
fn interleaved_odd_count_errors() {
    let mut truncated = INTERLEAVED.to_vec();
    truncated.extend_from_slice(b"@s3/1\nACGT\n+\nIIII\n"); // dangling mate
    let err = compress_interleaved(&truncated[..], &mut Vec::new(), Params::default(), 2);
    assert!(matches!(err, Err(Error::PartialSpot(2))));
}

#[test]
fn auto_detects_interleaved_pairing() {
    let mut archive = Vec::new();
    let s = compress_auto(INTERLEAVED, &mut archive, Params::default()).unwrap();
    assert_eq!(
        s.group_size, 2,
        "paired /1 /2 names should auto-detect as paired"
    );
    assert_eq!(peek(&archive[..]).unwrap().group_size, 2);
}

#[test]
fn auto_leaves_single_end_ungrouped() {
    // Distinct, unpaired names must not be mistaken for mates.
    let single = make_reads("x", 6);
    let mut archive = Vec::new();
    let s = compress_auto(&single[..], &mut archive, Params::default()).unwrap();
    assert_eq!(s.group_size, 1);

    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, single);
}

/// One interleaved stream in the defline format `fasterq-dump` and `sracha`
/// emit by default: every member of a spot repeats the spot's name and differs
/// only in `length=`. `slots` gives each member's read length.
fn sra_interleaved(run: &str, slots: &[usize], spots: usize) -> Vec<u8> {
    let mut v = Vec::new();
    for i in 1..=spots {
        for &len in slots {
            let seq = "ACGT".repeat(len.div_ceil(4));
            v.extend_from_slice(
                format!(
                    "@{run}.{i} length={len}\n{}\n+\n{}\n",
                    &seq[..len],
                    "I".repeat(len)
                )
                .as_bytes(),
            );
        }
    }
    v
}

/// The sequence-line length of every record in a decoded mate file.
fn record_lens(fastq: &[u8]) -> Vec<usize> {
    fastq
        .split(|&b| b == b'\n')
        .skip(1)
        .step_by(4)
        .map(<[u8]>::len)
        .collect()
}

/// Single-cell interleaving (3 and 4 members per spot) is inferred from the
/// names, and `--split` puts each slot back in its own file at its own length.
///
/// The old rule only ever compared records pairwise, so a 4-member spot sharing
/// one name — 10x R1/R2/I1/I2 out of `sracha get -Z --split interleaved
/// --include-technical` — looked like a mate pair at every offset and was
/// archived as *paired*. `--split` then wrote two files that each interleaved
/// two real slots at two different read lengths, silently: the shape
/// rnabioco/sracha-rs#84 reports against `sracha` itself.
#[test]
fn auto_detects_single_cell_interleaving() {
    for slots in [vec![26, 55, 8], vec![28, 91, 8, 8]] {
        let g = slots.len();
        let input = sra_interleaved("SRR9827735", &slots, 40);
        let mut archive = Vec::new();
        let s = compress_auto(&input[..], &mut archive, Params::default()).unwrap();
        assert_eq!(
            s.group_size, g as u8,
            "{slots:?} should detect as {g} members"
        );
        assert_eq!(peek(&archive[..]).unwrap().group_size, g as u8);

        let mut outs: Vec<Vec<u8>> = vec![Vec::new(); g];
        {
            let mut refs: Vec<&mut Vec<u8>> = outs.iter_mut().collect();
            decompress_split(&archive[..], &mut refs, 1).unwrap();
        }
        for (slot, out) in outs.iter().enumerate() {
            let lens = record_lens(out);
            assert_eq!(lens.len(), 40, "{slots:?} slot {slot} record count");
            assert!(
                lens.iter().all(|&l| l == slots[slot]),
                "{slots:?} slot {slot} should be all {}, got {lens:?}",
                slots[slot]
            );
        }
        let mut flat = Vec::new();
        decompress(&archive[..], &mut flat, 1).unwrap();
        assert_eq!(flat, input, "{slots:?} interleaved round-trip");
    }
}

/// `@RUN.5 5 length=150` — the second field is the *spot name*, repeated on both
/// mates. Reading its leading digit as a Casava mate number made both mates of
/// an interleaved SRA dump look like member 5; equal markers are not distinct
/// members, so pairing was vetoed and the stream archived single-end, leaving
/// `--split` unable to restore the mate files. This is the defline the CLI's own
/// `sracha get -Z … | fqxv compress -` example produces.
#[test]
fn auto_pairs_sra_numeric_spot_name_deflines() {
    let mut input = Vec::new();
    for i in 1..=20 {
        for _ in 0..2 {
            input.extend_from_slice(
                format!("@SRR2584863.{i} {i} length=4\nACGT\n+\nIIII\n").as_bytes(),
            );
        }
    }
    let mut archive = Vec::new();
    let s = compress_auto(&input[..], &mut archive, Params::default()).unwrap();
    assert_eq!(s.group_size, 2);
    let (mut m1, mut m2) = (Vec::new(), Vec::new());
    decompress_split(&archive[..], &mut [&mut m1, &mut m2], 1).unwrap();
    assert_eq!(record_lens(&m1).len(), 20);
    assert_eq!(record_lens(&m2).len(), 20);
}

/// The two conventions that genuinely mark a member still pair, and the `:` that
/// distinguishes a Casava mate field from a numeric spot name is required.
#[test]
fn explicit_mate_conventions_still_pair() {
    let mut casava = Vec::new();
    let mut slash = Vec::new();
    for i in 1..=20 {
        for m in 1..=2 {
            casava.extend_from_slice(
                format!("@INST:1:FC:1:1101:{i}:{i} {m}:N:0:ATCACG\nACGT\n+\nIIII\n").as_bytes(),
            );
            slash.extend_from_slice(format!("@SRR1.{i}/{m}\nACGT\n+\nIIII\n").as_bytes());
        }
    }
    for input in [casava, slash] {
        let mut archive = Vec::new();
        let s = compress_auto(&input[..], &mut archive, Params::default()).unwrap();
        assert_eq!(s.group_size, 2);
    }
}

/// Ambiguity falls back to single-end, which is always safe to archive: a spot
/// wider than any layout we infer, and members that repeat one marker instead of
/// each carrying a distinct one.
#[test]
fn ambiguous_layouts_stay_single_end() {
    let wide = sra_interleaved("SRR1", &[4; 6], 6);
    let mut repeated_marker = Vec::new();
    for i in 1..=20 {
        for _ in 0..2 {
            repeated_marker
                .extend_from_slice(format!("@x.{i} 1:N:0:A\nACGT\n+\nIIII\n").as_bytes());
        }
    }
    for input in [wide, repeated_marker] {
        let mut archive = Vec::new();
        let s = compress_auto(&input[..], &mut archive, Params::default()).unwrap();
        assert_eq!(s.group_size, 1);
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 1).unwrap();
        assert_eq!(out, input);
    }
}

/// A zero-length read inside a `G > 1` spot keeps its own slot on `--split`.
///
/// Normalized SRA runs carry spots like `READ_LEN = [0, 150]`
/// (rnabioco/sracha-rs#76). Member assignment is positional (`index % G`), so the
/// empty record has to be *emitted* into mate 1 rather than renumbering the
/// spot's remaining members up a slot.
#[test]
fn zero_length_read_in_a_grouped_spot_keeps_its_slot() {
    let (mut r1, mut r2) = (Vec::new(), Vec::new());
    for i in 1..=12 {
        let (seq, qual) = if i % 4 == 0 {
            ("", "")
        } else {
            ("ACGT", "IIII")
        };
        r1.extend_from_slice(
            format!(
                "@SRR18959644.{i} {i} length={}\n{seq}\n+\n{qual}\n",
                seq.len()
            )
            .as_bytes(),
        );
        r2.extend_from_slice(format!("@SRR18959644.{i} {i} length=4\nTTTT\n+\nFFFF\n").as_bytes());
    }
    for reorder in [false, true] {
        let readers: Vec<Box<dyn io::Read + Send>> = vec![Box::new(&r1[..]), Box::new(&r2[..])];
        let mut archive = Vec::new();
        compress_multi(
            readers,
            &mut archive,
            Params {
                reorder,
                ..Params::default()
            },
        )
        .unwrap();
        let (mut m1, mut m2) = (Vec::new(), Vec::new());
        decompress_split(&archive[..], &mut [&mut m1, &mut m2], 1).unwrap();
        assert_eq!(m1, r1, "reorder={reorder}: empty read must stay in mate 1");
        assert_eq!(m2, r2, "reorder={reorder}");
    }
}

/// SRA's 4na→text map is `.ACMGRSVTWYHKDBN`, so a converted FASTQ carries `.`
/// and the whole ambiguity set, not just `N` (rnabioco/sracha-rs#4). All of it,
/// plus lowercase, has to survive the container — the codecs route every
/// non-ACGT byte through an exception list, and only `N` is free.
#[test]
fn iupac_dot_and_lowercase_survive_the_container() {
    let alphabet: &[u8] = b".ACMGRSVTWYHKDBNacgtn";
    let mut input = Vec::new();
    for (i, w) in alphabet.windows(9).enumerate() {
        input.extend_from_slice(format!("@r.{i} {i} length=9\n").as_bytes());
        input.extend_from_slice(w);
        input.extend_from_slice(b"\n+\n!~!~!~!~!\n");
    }
    for reorder in [false, true] {
        let archive = compress_bytes(
            &input,
            Params {
                reorder,
                ..Params::default()
            },
        );
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 1).unwrap();
        assert_eq!(out, input, "reorder={reorder}");
    }
}

/// `spot_base` is what the desync guard compares across a spot's members, so it
/// has to agree with `mate_key` about where the spot name ends.
#[test]
fn spot_base_identifies_the_spot_across_conventions() {
    for (def, want) in [
        (&b"SRR1.5 5 length=150"[..], &b"SRR1.5"[..]),
        (b"SRR1.5/1", b"SRR1.5"),
        (b"SRR1.5/2 extra", b"SRR1.5"),
        (b"INST:1:FC\tdesc", b"INST:1:FC"),
        (b"plain", b"plain"),
        (b"", b""),
    ] {
        assert_eq!(spot_base(def), want, "{}", String::from_utf8_lossy(def));
    }
}

/// Member labels survive a round-trip and reach `peek`/`inspect`, for both the
/// plain and reorder layouts (each writes its own header).
#[test]
fn member_labels_roundtrip_through_the_header() {
    for reorder in [false, true] {
        let params = Params {
            reorder,
            member_labels: vec!["2".to_string(), "4".to_string()],
            ..Params::default()
        };
        let r1 = make_reads("a", 6);
        let r2 = make_reads("b", 6);
        let readers: Vec<Box<dyn Read + Send>> =
            vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
        let mut archive = Vec::new();
        compress_multi(readers, &mut archive, params).expect("compress");

        let info = peek(&archive[..]).expect("peek");
        assert_eq!(info.group_size, 2, "reorder={reorder}");
        assert_eq!(info.member_labels, vec!["2", "4"], "reorder={reorder}");

        // And the reads still split correctly alongside the labels.
        let mut outs: Vec<Vec<u8>> = vec![Vec::new(); 2];
        decompress_split(&archive[..], &mut outs, 1).unwrap();
        assert_eq!(outs, vec![r1, r2], "reorder={reorder}");
    }
}

/// No labels means an ext-empty header — byte-identical to what a 1.0 writer
/// produced — so the default path gains nothing on disk.
#[test]
fn no_member_labels_writes_an_ext_empty_header() {
    let archive = compress_bytes(SAMPLE, Params::default());
    let info = peek(&archive[..]).expect("peek");
    assert!(info.member_labels.is_empty());
    // [19..21] is ext_len; zero means no extension region was written.
    assert_eq!(u16::from_le_bytes([archive[19], archive[20]]), 0);
}

/// Labels that don't describe the archive are dropped rather than fatal: they are
/// descriptive metadata, so a bad set must never fail a compress that would
/// otherwise succeed. Count mismatch and an over-long label are both silently
/// ignored, leaving a valid unlabeled archive.
#[test]
fn mismatched_member_labels_are_dropped_not_fatal() {
    for labels in [
        vec!["only-one".to_string()],          // count != G
        vec!["x".repeat(64), "y".to_string()], // over-long
        vec![String::new(), "R2".to_string()], // empty label
    ] {
        let params = Params {
            member_labels: labels.clone(),
            ..Params::default()
        };
        let r1 = make_reads("a", 4);
        let r2 = make_reads("b", 4);
        let readers: Vec<Box<dyn Read + Send>> =
            vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
        let mut archive = Vec::new();
        compress_multi(readers, &mut archive, params).expect("compress");
        let info = peek(&archive[..]).expect("peek");
        assert!(info.member_labels.is_empty(), "labels={labels:?}");
        assert_eq!(info.group_size, 2);
    }
}

/// The streaming parser has to agree with the parallel one about what a record
/// is. A header line followed by EOF used to read back as a zero-length record,
/// so a truncated input was silently repaired into a valid archive; a garbage
/// third line was accepted for the same reason (only the seq/qual lengths were
/// compared). Both reach the streaming parser through `compress_multi`, which is
/// the multi-file path and does not go through `parse_chunk`.
#[test]
fn streaming_parser_rejects_malformed_records() {
    let good = b"@b1\nACGT\n+\nIIII\n@b2\nACGT\n+\nIIII\n".to_vec();
    for bad in [
        b"@a1\nACGT\n+\nIIII\n@a2\n".to_vec(), // truncated: header then EOF
        b"@a1\nACGT\nJUNK\nIIII\n".to_vec(),   // '+' separator replaced by garbage
    ] {
        let readers: Vec<Box<dyn Read + Send>> = vec![
            Box::new(&bad[..]) as Box<dyn Read + Send>,
            Box::new(&good[..]),
        ];
        let err = compress_multi(readers, &mut Vec::new(), Params::default());
        assert!(
            matches!(&err, Err(Error::Input { input: 0, error, .. })
                if matches!(**error, Error::InvalidFastq(_))),
            "expected an error, got {err:?}"
        );
    }
}

/// A trailing partial spot has to be rejected by *both* layouts. The plain path
/// caught it in `parse_chunks`, but the reorder path had no equivalent check on
/// the `compress_auto` entry point, so `--order any` on a mate-named stream with
/// an odd record count silently recorded `group_size = 2` over an un-spot-aligned
/// stream and split it into mismatched files.
#[test]
fn odd_record_count_rejected_by_both_layouts() {
    // 2 complete spots + 1 orphan, with mate names so detection promotes to G=2.
    let mut input = Vec::new();
    for i in 0..2 {
        input.extend_from_slice(format!("@sp.{i}/1\nACGT\n+\nIIII\n").as_bytes());
        input.extend_from_slice(format!("@sp.{i}/2\nACGT\n+\nIIII\n").as_bytes());
    }
    input.extend_from_slice(b"@sp.2/1\nACGT\n+\nIIII\n");

    for reorder in [false, true] {
        let params = Params {
            reorder,
            ..Params::default()
        };
        let err = compress_interleaved(&input[..], &mut Vec::new(), params, 2);
        assert!(
            matches!(err, Err(Error::PartialSpot(2))),
            "compress_interleaved reorder={reorder}: expected an error, got {err:?}"
        );
    }
}

/// A zero-length record whose trailing newline is absent (`@n\n\n+\n`) is still a
/// complete record — the '+' line is present, and both lengths are 0. `parse_chunk`
/// accepts it, so the streaming parser must too; the new '+' check keys off the
/// separator line rather than a trailing-byte count precisely so these two stay
/// aligned.
#[test]
fn streaming_parser_accepts_zero_length_record_at_eof() {
    let input = b"@r1\nACGT\n+\nIIII\n@r2\n\n+\n".to_vec();
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, Params::default()).expect("compress");
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, b"@r1\nACGT\n+\nIIII\n@r2\n\n+\n\n".to_vec());
}

#[test]
fn unequal_mate_counts_error() {
    let r1 = make_reads("a", 2);
    let r2 = make_reads("b", 1);
    let readers: Vec<Box<dyn Read + Send>> =
        vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
    let err = compress_multi(readers, &mut Vec::new(), Params::default());
    assert!(matches!(
        err,
        Err(Error::UnequalInputs {
            shortest: 1,
            reads: 1
        })
    ));
}

/// The other direction: member 0 is the *shortest*. Both interleaving loops end
/// on member 0's EOF, so without an explicit end-of-input check the surplus reads
/// in the longer members are silently dropped and the archive still reports
/// success. Ragged per-slot inputs are normal for runs whose read slots are empty
/// over part of the run, so this direction has to fail as loudly as the other.
#[test]
fn short_first_mate_errors_rather_than_truncating() {
    for reorder in [false, true] {
        let params = Params {
            reorder,
            ..Params::default()
        };
        let r1 = make_reads("a", 1);
        let r2 = make_reads("b", 2);
        let readers: Vec<Box<dyn Read + Send>> =
            vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
        let err = compress_multi(readers, &mut Vec::new(), params);
        assert!(
            matches!(
                err,
                Err(Error::UnequalInputs {
                    shortest: 0,
                    reads: 1
                })
            ),
            "reorder={reorder}: expected an error, got {err:?}"
        );
    }
}

/// An empty member 0 must not swallow non-empty later members either — that path
/// leaves the priming loop before a single spot is read.
#[test]
fn empty_first_mate_errors() {
    let r1 = make_reads("a", 0);
    let r2 = make_reads("b", 2);
    let readers: Vec<Box<dyn Read + Send>> =
        vec![Box::new(&r1[..]) as Box<dyn Read + Send>, Box::new(&r2[..])];
    let err = compress_multi(readers, &mut Vec::new(), Params::default());
    assert!(
        matches!(
            err,
            Err(Error::UnequalInputs {
                shortest: 0,
                reads: 0
            })
        ),
        "got {err:?}"
    );
}

/// Three inputs of differing fixed lengths — the 10x barcode/cDNA/sample-index
/// shape (26/55/8 bp). G=3 is neither auto-detected nor special-cased anywhere,
/// so it needs its own round-trip alongside the G=2 and G=4 cases.
#[test]
fn three_file_single_cell_roundtrip() {
    let files: Vec<Vec<u8>> = [(26usize, "bc"), (55, "cdna"), (8, "idx")]
        .iter()
        .map(|(len, tag)| {
            let mut buf = Vec::new();
            for i in 0..40 {
                let seq: String = std::iter::repeat_n('A', *len).collect();
                let qual: String = std::iter::repeat_n('I', *len).collect();
                buf.extend_from_slice(format!("@{tag}.{i}\n{seq}\n+\n{qual}\n").as_bytes());
            }
            buf
        })
        .collect();
    let readers: Vec<Box<dyn Read + Send>> = files
        .iter()
        .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>)
        .collect();
    let mut archive = Vec::new();
    let stats = compress_multi(readers, &mut archive, Params::default()).unwrap();
    assert_eq!(stats.group_size, 3);

    let mut outs: Vec<Vec<u8>> = vec![Vec::new(); 3];
    decompress_split(&archive[..], &mut outs, 1).unwrap();
    assert_eq!(outs, files);
}

/// A zero-length read (empty sequence and quality) is a real slot shape, not a
/// malformed record: runs store read slots that are empty for part of the run.
/// Every sequence path has to carry it through unchanged.
#[test]
fn zero_length_reads_roundtrip() {
    let mut input = Vec::new();
    for i in 0..40 {
        if i % 5 == 0 {
            input.extend_from_slice(format!("@r.{i}\n\n+\n\n").as_bytes());
        } else {
            let seq: String = std::iter::repeat_n('A', 60).collect();
            let qual: String = std::iter::repeat_n('I', 60).collect();
            input.extend_from_slice(format!("@r.{i}\n{seq}\n+\n{qual}\n").as_bytes());
        }
    }
    for reorder in [false, true] {
        let params = Params {
            reorder,
            ..Params::default()
        };
        let archive = compress_bytes(&input, params);
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 1).unwrap();
        assert_eq!(out, input, "reorder={reorder}");
    }
}

#[test]
fn split_count_mismatch_errors() {
    let archive = compress_bytes(SAMPLE, Params::default()); // group_size 1
    let mut outs: Vec<Vec<u8>> = vec![Vec::new(); 2];
    let err = decompress_split(&archive[..], &mut outs, 1);
    assert!(matches!(err, Err(Error::Malformed(_))));
}

#[test]
fn inspect_reports_streams() {
    let archive = compress_bytes(SAMPLE, Params::default());
    let info = inspect(io::Cursor::new(&archive[..])).expect("inspect");
    assert_eq!(info.reads, 2);
    assert_eq!(info.blocks, 1);
    assert_eq!(info.group_size, 1);
    assert!(info.plus_normalized);
    assert!(info.names_bytes > 0 && info.seq_bytes > 0 && info.qual_bytes > 0);
}

// Concatenate every Nth record line (line 4 = quality, line 2 = sequence)
// across a FASTQ byte stream, in order.
fn record_line(fastq: &[u8], which: usize) -> Vec<u8> {
    fastq
        .split(|&b| b == b'\n')
        .enumerate()
        .filter(|(i, l)| i % 4 == which && !l.is_empty())
        .flat_map(|(_, l)| l.iter().copied())
        .collect()
}

#[test]
fn lossy_binning_roundtrips_and_reports_tag() {
    for (bin, tag) in [
        (QualityBinning::Bin8, 1u8),
        (QualityBinning::Bin4, 2),
        (QualityBinning::Bin2, 3),
    ] {
        let params = Params {
            quality_binning: bin,
            ..Params::default()
        };
        let archive = compress_bytes(SAMPLE, params);

        // The header tag round-trips through inspect.
        assert_eq!(
            inspect(io::Cursor::new(&archive[..]))
                .expect("inspect")
                .quality_binning,
            tag,
            "info tag for {bin:?}"
        );

        let mut fastq = Vec::new();
        decompress(&archive[..], &mut fastq, 1).expect("decompress");

        // Lossy contract: recovered qualities equal the input qualities passed
        // through the same bin table; bases survive exactly.
        let want: Vec<u8> = record_line(SAMPLE, 3)
            .iter()
            .map(|&b| bin.apply(b))
            .collect();
        assert_eq!(record_line(&fastq, 3), want, "binned qualities for {bin:?}");
        assert_eq!(
            record_line(&fastq, 1),
            record_line(SAMPLE, 1),
            "bases must be exact for {bin:?}"
        );
    }
}

#[test]
fn reorder_with_lossy_binning_roundtrips() {
    // Regression: the reorder whole-output digest must be folded over the
    // *stored* (post-binning) quality, not the original input. Folding the
    // original made a `--order any --quality-bin` archive fail its own
    // output-digest check on decode — it recovered the data but returned
    // Err(Corrupt { "reorder output digest" }). Use quality that actually
    // shifts under binning so a digest-over-original would mismatch, and a
    // revcomp pair so clustering exercises the un-flip path.
    let a = b"ACGTTTGACCGATTGCAACGT";
    let ra = fqxv_reorder::revcomp(a);
    let ql: Vec<u8> = (0..a.len()).map(|i| b'!' + (i as u8 * 3 % 40)).collect();
    let read = |i: u32| -> Vec<u8> {
        let s = if i.is_multiple_of(2) {
            a.to_vec()
        } else {
            ra.clone()
        };
        let mut rec = format!("@read.{i}\n").into_bytes();
        rec.extend_from_slice(&s);
        rec.extend_from_slice(b"\n+\n");
        rec
    };
    let mut input = Vec::new();
    for i in 0..40u32 {
        let mut rec = read(i);
        rec.extend_from_slice(&ql);
        rec.push(b'\n');
        input.extend_from_slice(&rec);
    }
    for bin in [
        QualityBinning::Bin8,
        QualityBinning::Bin4,
        QualityBinning::Bin2,
    ] {
        let params = Params {
            reorder: true,
            quality_binning: bin,
            ..Params::default()
        };
        let archive = compress_reorder_clustered(&input, params);
        assert_eq!(
            archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
            FLAG_GLOBAL_REORDER
        );
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 1)
            .unwrap_or_else(|e| panic!("reorder + {bin:?} decode failed: {e:?}"));
        // Order-independent (reorder permutes reads): recovered records equal
        // the input with quality passed through the bin table.
        let binned: Vec<u8> = ql.iter().map(|&q| bin.apply(q)).collect();
        let mut want: Vec<Vec<u8>> = (0..40u32)
            .map(|i| {
                let mut rec = read(i);
                rec.extend_from_slice(&binned);
                rec
            })
            .collect();
        want.sort();
        assert_eq!(record_set(&out), want, "content for reorder + {bin:?}");
    }
}

#[test]
fn lossless_default_reports_zero_tag() {
    let archive = compress_bytes(SAMPLE, Params::default());
    assert_eq!(
        inspect(io::Cursor::new(&archive[..]))
            .unwrap()
            .quality_binning,
        0
    );
}

fn dup_rich_input(keep_order_marker: char) -> Vec<u8> {
    // Duplicate-rich single-end reads, including a reverse-complement pair so
    // clustering flips a read (exercises the un-flip path).
    let a = b"ACGTTTGACCGATTGCAACGT";
    let ra = fqxv_reorder::revcomp(a);
    let mut input = Vec::new();
    for i in 0..40u32 {
        let s = match i % 3 {
            0 => a.to_vec(),
            1 => ra.clone(),
            _ => b"TTTTGGGGCCCCAAAATTTTG".to_vec(),
        };
        input.extend_from_slice(format!("@read.{i} {keep_order_marker}\n").as_bytes());
        input.extend_from_slice(&s);
        input.extend_from_slice(format!("\n+\n{}\n", "I".repeat(s.len())).as_bytes());
    }
    input
}

fn record_set(fastq: &[u8]) -> Vec<Vec<u8>> {
    let lines: Vec<&[u8]> = fastq.split(|&b| b == b'\n').collect();
    let mut recs: Vec<Vec<u8>> = lines
        .chunks(4)
        .filter(|c| c.len() == 4)
        .map(|c| c.join(&b"\n"[..]))
        .collect();
    recs.sort();
    recs
}

#[test]
fn reorder_keep_order_is_byte_exact() {
    let input = dup_rich_input('d');
    let params = Params {
        reorder: true,
        keep_order: true,
        rescue: false,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, params).unwrap();
    assert_eq!(
        inspect(io::Cursor::new(&archive[..])).unwrap().group_size,
        1
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, input, "reorder --keep-order must be byte-exact");
}

#[test]
fn long_reads_skip_reorder() {
    // Requesting reorder on long-read data must auto-fall-back to the
    // non-reorder layout (smaller and far cheaper there): the global-reorder
    // flag stays clear, and the archive still round-trips byte-exact.
    let seq: Vec<u8> = (0..800u32).map(|i| b"ACGT"[(i * 7 % 4) as usize]).collect();
    let qual = vec![b'I'; seq.len()];
    let mut input = Vec::new();
    for i in 0..30u32 {
        write_record(&mut input, format!("read.{i}").as_bytes(), &seq, &qual);
    }
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, params).unwrap();
    assert_eq!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
        0,
        "reorder must be skipped (flag clear) for long-read data"
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, input, "long-read fallback must be byte-exact");
}

/// The leading sequence-stream method byte of the archive's first block
/// (`SEQ_METHOD_ORDERK` or `SEQ_METHOD_OVERLAP`). Parses the plain-layout frame
/// and block payload directly — the same offsets [`decode_block_parts`] uses — so
/// a test can assert *which* sequence codec the container kept, rather than
/// assuming it from the input shape.
fn first_block_seq_method(archive: &[u8]) -> u8 {
    // The shared-reference layout writes a framed reference (`[4 len][4 crc][bytes]`)
    // between the header and the first block, so skip it when present.
    let mut block_start = HEADER_LEN;
    if archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REFERENCE != 0 {
        let ref_len =
            u32::from_le_bytes(archive[HEADER_LEN..HEADER_LEN + 4].try_into().unwrap()) as usize;
        block_start += 4 + CRC_LEN + ref_len;
    }
    let len_off = block_start + BLOCK_MAGIC.len();
    let plen = u64::from_le_bytes(archive[len_off..len_off + 8].try_into().unwrap()) as usize;
    let payload = &archive[block_start + FRAME_HEAD_LEN..block_start + FRAME_HEAD_LEN + plen];
    // payload: [24 stream digests][4 n_reads][4 names_len][names][4 seq_len][seq…]
    let names_len = u32::from_le_bytes(payload[28..32].try_into().unwrap()) as usize;
    payload[32 + names_len + 4] // first byte of the seq stream is the method tag
}

#[test]
fn long_read_path_tries_overlap_but_keeps_order_k_roundtrip_and_determinism() {
    // 600 bp reads clear the long-read gate (`is_long_read`, mean > 500), so the
    // container tries every long-read candidate — overlap, order-k, raw LZMA — and
    // keeps the smaller. At this scale the assembly/consensus *overlap* codec loses
    // (it only beats the plain candidates at realistic multi-kb reads and high
    // depth); one of the plain candidates wins. This test guards the long-read
    // *selection* path: it round-trips byte-exact and is thread-count invariant.
    // The overlap *decode* dispatch is covered separately by
    // `container_decodes_overlap_tagged_sequence_stream`.
    let genome: Vec<u8> = (0..1500u32)
        .map(|i| b"ACGT"[((i.wrapping_mul(2_654_435_761) >> 13) & 3) as usize])
        .collect();
    let mut input = Vec::new();
    for i in 0..24u32 {
        let start = (i as usize * 37) % (genome.len() - 600);
        let mut s = genome[start..start + 600].to_vec();
        // A substitution the aligner must code, and an N, so the exception path
        // is exercised end to end through the container.
        s[100] = b"ACGT"[((i as usize) + 1) & 3];
        s[400] = b'N';
        let qual = vec![b'I'; s.len()];
        write_record(&mut input, format!("read.{i}").as_bytes(), &s, &qual);
    }

    let mut archives = Vec::new();
    for threads in [1usize, 4] {
        let params = Params {
            threads,
            ..Params::default()
        };
        let mut archive = Vec::new();
        compress(&input[..], &mut archive, params).unwrap();
        archives.push(archive);
    }
    let method = first_block_seq_method(&archives[0]);
    assert!(
        method == SEQ_METHOD_ORDERK || method == SEQ_METHOD_LZMA,
        "a plain candidate (order-k or LZMA) must win at this scale, not the \
         overlap codec; got method {method}"
    );
    assert_eq!(
        archives[0], archives[1],
        "long-read selection output must not vary by thread count"
    );
    let mut out = Vec::new();
    decompress(&archives[0][..], &mut out, 4).unwrap();
    assert_eq!(out, input, "long-read archive must round-trip byte-exact");
}

#[test]
fn container_decodes_overlap_tagged_sequence_stream() {
    // The container's sequence path dispatches on a leading method byte; the
    // overlap branch (`SEQ_METHOD_OVERLAP` -> `fqxv_lroverlap::decode`) is not
    // reached by the compress path on synthetic data, because order-k wins the
    // size race there. Cover that decode dispatch directly: build a genuine
    // overlap-coded stream, tag it, and round-trip it through the container's
    // `decode_sequence_stream`. Long reads tiling a genome so the codec forms
    // real overlaps and does substantive assembly/consensus work.
    let genome: Vec<u8> = (0..3000u32)
        .map(|i| b"ACGT"[((i.wrapping_mul(2_654_435_761) >> 13) & 3) as usize])
        .collect();
    let (read_len, step) = (1000usize, 100usize);
    let n = (genome.len() - read_len) / step;
    let mut lens = Vec::with_capacity(n);
    let mut seq = Vec::new();
    for i in 0..n {
        let mut s = genome[i * step..i * step + read_len].to_vec();
        s[50] = b"ACGT"[(i + 1) & 3]; // a substitution the aligner must code
        lens.push(s.len() as u32);
        seq.extend_from_slice(&s);
    }

    let coded = fqxv_lroverlap::encode(&lens, &seq, &fqxv_lroverlap::EncodeOpts::default())
        .expect("overlap encode");
    let mut stream = vec![SEQ_METHOD_OVERLAP];
    stream.extend_from_slice(&coded);

    let (dlens, dseq) = decode_sequence_stream(&stream, None).expect("overlap dispatch decode");
    assert_eq!(dlens, lens, "overlap decode must restore per-read lengths");
    assert_eq!(
        dseq, seq,
        "overlap decode must restore the bases byte-exact"
    );
}

#[test]
fn container_decodes_tile_tagged_sequence_stream() {
    // Cover the tiling decode dispatch (`SEQ_METHOD_TILE` ->
    // `fqxv_lroverlap::tile_decode`) directly: build a genuine tile-coded stream
    // over overlapping long reads (with an `N`, so the exception path runs end to
    // end), tag it, and round-trip it through the container's
    // `decode_sequence_stream`. The compress path selects tiling only on real ONT
    // data, so this exercises the dispatch arm without depending on that selection.
    let (lens, mut seq) = deep_longread_seq(120, 1000, 100, 3000, 200);
    seq[321] = b'N';
    let opts = fqxv_lroverlap::EncodeOpts::default();
    let coded = fqxv_lroverlap::tile_encode(&lens, &seq, &opts).expect("tile encode");
    let mut stream = vec![SEQ_METHOD_TILE];
    stream.extend_from_slice(&coded);

    let (dlens, dseq) = decode_sequence_stream(&stream, None).expect("tile dispatch decode");
    assert_eq!(dlens, lens, "tile decode must restore per-read lengths");
    assert_eq!(dseq, seq, "tile decode must restore the bases byte-exact");
}

#[test]
fn tile_candidate_is_never_worse_than_order_k_on_nanopore() {
    // Tiling is a Nanopore-gated, keep-the-smaller candidate: it can only shrink a
    // block, never grow it. Through the real selection path, the Nanopore stream
    // must (a) round-trip byte-exact — including the `N` exception path — and (b)
    // never exceed the order-k floor that `encode_sequence_stream` guarantees.
    let (lens, mut seq) = deep_longread_seq(200, 1200, 60, 3000, 150);
    seq[500] = b'N';
    let last = seq.len() - 7;
    seq[last] = b'N';
    let params = Params {
        seq_order: 0,
        ..Params::default()
    };
    let gated =
        encode_sequence_stream(&lens, &seq, &params, Platform::Nanopore, Contenders::ALL).unwrap();
    let order_k = order_k_stream(&lens, &seq, &params).unwrap();
    assert!(
        gated.len() <= order_k.len(),
        "the never-worse candidate set must not exceed the order-k floor ({} vs {})",
        gated.len(),
        order_k.len(),
    );
    let (dl, ds) = decode_sequence_stream(&gated, None).expect("decode nanopore stream");
    assert_eq!(
        (dl, ds),
        (lens, seq),
        "the Nanopore tiling path must be lossless"
    );
}

#[test]
fn match_model_block_wins_and_roundtrips_through_the_container() {
    // Overlaps on both strands with scattered errors, over several blocks.
    let input = both_strands(&deep_longread_fastq(300, 2000, 60, 40_000, 200));
    for platform in [Platform::PacBio, Platform::Nanopore, Platform::Unknown] {
        let mk = |threads| Params {
            threads,
            block_reads: 100,
            platform: Some(platform),
            ..Params::default()
        };
        let archive = compress_bytes(&input, mk(4));
        assert_eq!(
            first_block_seq_method(&archive),
            SEQ_METHOD_MATCH,
            "{platform:?}"
        );
        assert!(archive == compress_bytes(&input, mk(1)), "thread count");
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 4).expect("decompress");
        assert!(out == input, "{platform:?}: archive must round-trip");

        // The stream is self-contained, so it projects without the rest.
        let index = Index::read(io::Cursor::new(&archive)).expect("index");
        let r = index.groups()[1].stream_range(Stream::Sequence);
        let (lens, _) =
            decode_sequence(&archive[r.start as usize..r.end as usize]).expect("project");
        assert_eq!(lens.len(), 100);
    }
}

#[test]
fn graph_block_wins_and_roundtrips_through_the_container() {
    // Noisy overlaps on both strands, over several blocks.
    let input = both_strands(&deep_longread_fastq(300, 2000, 60, 40_000, 10));
    let mk = |threads, sequence_graph| Params {
        threads,
        block_reads: 100,
        platform: Some(Platform::Nanopore),
        sequence_graph,
        ..Params::default()
    };
    let archive = compress_bytes(&input, mk(4, true));
    assert_eq!(first_block_seq_method(&archive), SEQ_METHOD_GRAPH);
    let bit = crate::feature::SEQUENCE_GRAPH;
    assert_ne!(features_of(&archive) & bit, 0);
    assert!(
        archive == compress_bytes(&input, mk(1, true)),
        "thread count"
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 4).expect("decompress");
    assert!(out == input, "archive must round-trip");

    // Older releases can read what is written without it, and it is not for other reads.
    let without = compress_bytes(&input, mk(4, false));
    assert_ne!(first_block_seq_method(&without), SEQ_METHOD_GRAPH);
    assert_eq!(features_of(&without) & bit, 0);
    assert!(archive.len() < without.len());
    let pacbio = Params {
        platform: Some(Platform::PacBio),
        ..mk(4, true)
    };
    let pacbio = compress_bytes(&input, pacbio);
    assert_ne!(first_block_seq_method(&pacbio), SEQ_METHOD_GRAPH);
    assert_eq!(features_of(&pacbio) & bit, 0);
}

/// A file coded by the graph coder alone is one block if it fits one. Whether it is
/// coded so is for the reads to say (`graph_alone`): real Nanopore reads do, and these
/// do not, whose only errors are substitutions.
#[test]
fn graph_alone_puts_the_file_in_one_block() {
    let input = both_strands(&deep_longread_fastq(600, 2000, 60, 40_000, 10));
    let blocks = |archive: &[u8]| {
        let index = Index::read(io::Cursor::new(archive)).expect("index");
        index.groups().len()
    };
    let mk = |threads, sequence_graph, group_reads| Params {
        threads,
        // Small enough for the reads to be grouped into several blocks.
        block_seq_bytes: 200_000,
        platform: Some(Platform::Nanopore),
        sequence_graph,
        sequence_graph_alone: sequence_graph,
        group_reads,
        ..Params::default()
    };
    for grouped in [true, false] {
        let mut archive = Vec::new();
        compress_auto(&input[..], &mut archive, mk(4, true, grouped)).unwrap();
        assert_eq!(blocks(&archive), 1, "grouped: {grouped}");
        assert_eq!(first_block_seq_method(&archive), SEQ_METHOD_GRAPH);
        let mut one = Vec::new();
        compress_auto(&input[..], &mut one, mk(1, true, grouped)).unwrap();
        assert!(archive == one, "thread count, grouped: {grouped}");
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 3).expect("decompress");
        assert!(out == input, "grouped: {grouped}");

        // Without the graph coder the blocks are as small as was asked for.
        let mut without = Vec::new();
        compress_auto(&input[..], &mut without, mk(4, false, grouped)).unwrap();
        assert!(blocks(&without) > 1, "grouped: {grouped}");
        assert!(archive.len() < without.len());
    }
    // The stream of a file gets the same.
    let archive = compress_bytes(&input, mk(4, true, false));
    assert_eq!(blocks(&archive), 1);
    assert!(archive == compress_bytes(&input, mk(1, true, false)));
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 3).expect("decompress");
    assert!(out == input);
}

/// Reads that have nothing in common leave the graph coder no better than the others,
/// and then nothing changes: the blocks, and every candidate in them.
#[test]
fn graph_alone_needs_the_graph_to_be_far_ahead() {
    let input = deep_longread_fastq(300, 2000, 2000, 700_000, 10);
    let mk = |sequence_graph| Params {
        threads: 2,
        block_seq_bytes: 200_000,
        platform: Some(Platform::Nanopore),
        sequence_graph,
        ..Params::default()
    };
    let (lens, seq) = deep_longread_seq(300, 2000, 2000, 700_000, 10);
    let far = graph_alone(&lens, &seq, usize::MAX, &mk(true), Platform::Nanopore).unwrap();
    assert!(!far);
    let with = compress_bytes(&input, mk(true));
    let index = Index::read(io::Cursor::new(&with)).expect("index");
    assert!(index.groups().len() > 1);
    let mut out = Vec::new();
    decompress(&with[..], &mut out, 2).expect("decompress");
    assert!(out == input);
}

/// A block larger than any other platform's has more quality segments, so that it
/// decodes on as many threads as several smaller blocks would.
#[test]
fn quality_segments_grow_with_the_block() {
    let params = Params::default();
    let segments = |quals| {
        super::compress::quality_chunking_for(&params, Platform::Nanopore, quals)
            .expect("chunked")
            .segments
    };
    assert_eq!(segments(MAX_BLOCK_SEQ_BYTES), LONGREAD_QUALITY_CHUNKS);
    assert_eq!(segments(1 << 30), (1 << 30) / (24 << 20) + 2);
    let serial = Params {
        quality_chunks: 1,
        ..Params::default()
    };
    assert!(super::compress::quality_chunking_for(&serial, Platform::Nanopore, 1 << 30).is_none());
}

#[test]
fn graph_bit_is_set_only_for_long_reads_and_goes_with_other_layouts() {
    let bit = crate::feature::SEQUENCE_GRAPH;
    let long = both_strands(&deep_longread_fastq(300, 2000, 60, 40_000, 10));
    let short = both_strands(&deep_longread_fastq(600, 150, 60, 30_000, 100));
    let nanopore = Params {
        threads: 2,
        block_reads: 100,
        platform: Some(Platform::Nanopore),
        sequence_graph: true,
        ..Params::default()
    };
    let check = |input: &[u8], params: Params, set: bool, what: &str| {
        let mut archive = Vec::new();
        compress_auto(input, &mut archive, params.clone()).unwrap();
        assert_eq!(features_of(&archive) & bit != 0, set, "{what}, buffered");
        for archive in [archive, compress_bytes(input, params)] {
            let mut out = Vec::new();
            decompress(&archive[..], &mut out, 2).unwrap();
            assert!(out == input, "{what}");
        }
    };
    check(&long, nanopore.clone(), true, "long");
    check(&short, nanopore.clone(), false, "short");
    let grouped = Params {
        group_reads: true,
        ..nanopore.clone()
    };
    check(&long, grouped, true, "grouped");
    let shared = Params {
        shared_reference: Some(SharedReference::default()),
        static_quality: true,
        ..nanopore
    };
    check(&short, shared.clone(), false, "short, shared reference");
    check(&long, shared, true, "long, shared reference asked for");
}

#[test]
fn tile_wanted_includes_pacbio() {
    for p in [Platform::Nanopore, Platform::PacBio] {
        assert!(tile_wanted(p), "{p:?} must be offered the tiler");
    }
    for p in [Platform::Unknown, Platform::Illumina, Platform::MgiBgi] {
        assert!(!tile_wanted(p), "{p:?} must not pay for the tiler");
    }
}

#[test]
fn hifi_tiled_block_roundtrip() {
    // Leave the tiler only order-k to beat, so a PacBio archive really carries
    // method-4 blocks, and read it back through the unchanged decoder.
    // SAFETY: single-threaded test setup; nextest gives each test its own process.
    unsafe {
        std::env::set_var("FQXV_SEQ_NO_LZMA", "1");
        std::env::set_var("FQXV_SEQ_NO_OVERLAP", "1");
        std::env::set_var("FQXV_SEQ_NO_MATCH", "1");
    }
    let (lens, seq) = deep_longread_seq(120, 2000, 20, 4000, 300);
    let params = Params {
        seq_order: 0,
        ..Params::default()
    };
    let coded =
        encode_sequence_stream(&lens, &seq, &params, Platform::PacBio, Contenders::ALL).unwrap();
    assert_eq!(coded[0], SEQ_METHOD_TILE);
    let decoded = decode_sequence_stream(&coded, None).expect("decode tiled HiFi block");
    assert_eq!(decoded, (lens, seq));
}

#[test]
fn hifi_keep_smaller_never_worse() {
    // Offering the tiler can only shrink a PacBio block, at any error rate.
    let params = Params {
        seq_order: 0,
        ..Params::default()
    };
    for err_period in [1000u64, 300, 50] {
        let (lens, seq) = deep_longread_seq(120, 2000, 90, 20_000, err_period);
        let encode = || {
            encode_sequence_stream(&lens, &seq, &params, Platform::PacBio, Contenders::ALL).unwrap()
        };
        let with = encode();
        // SAFETY: no other thread is live between encodes; nextest isolates tests.
        unsafe { std::env::set_var("FQXV_SEQ_NO_TILE", "1") };
        let without = encode();
        unsafe { std::env::remove_var("FQXV_SEQ_NO_TILE") };
        assert!(
            with.len() <= without.len(),
            "1/{err_period} errors: {} bytes with the tiler, {} without",
            with.len(),
            without.len(),
        );
        let decoded = decode_sequence_stream(&with, None).expect("decode");
        assert_eq!(decoded, (lens.clone(), seq.clone()));
    }
}

/// The contenders left: shared reference, overlap codec, tiler.
fn contenders(reference: bool, overlap: bool, tile: bool) -> Contenders {
    Contenders {
        reference,
        overlap,
        tile,
    }
}

#[test]
fn block_0_drops_each_codec_that_loses_clearly() {
    let all = Contenders::ALL;
    // Block 0 of real runs: shared reference, per-block overlap, best candidate.
    // SRR36938642: the reads collapse onto neither consensus.
    assert_eq!(
        all.after(Some(45_250_465), Some(44_325_444), None, 16_746_995),
        contenders(false, false, true)
    );
    // SRR26131795: hopeless per block, but the whole-file reference wins the file.
    assert_eq!(
        all.after(Some(2_773_924), Some(18_348_080), None, 4_591_590),
        contenders(true, false, true)
    );
    // SRR39457985: the per-block stream loses by 2.3x because of the reference it
    // stores, while the shared one is the smallest of all, frame aside.
    assert_eq!(
        all.after(Some(2_885_207), Some(7_527_807), None, 3_221_908),
        contenders(true, false, true)
    );
    // SRR29405828: both lose to the match model, by less than on SRR36938642.
    assert_eq!(
        all.after(Some(63_702_081), Some(59_589_958), None, 49_648_346),
        contenders(false, false, true)
    );
    // SRR11434954 (ecoli_hifi): the tiler is far behind too.
    assert_eq!(
        all.after(Some(2_059_707), Some(3_224_127), Some(3_934_149), 2_546_480),
        contenders(true, false, false)
    );
    // The per-block codec alone still in reach keeps the reference.
    assert_eq!(all.after(Some(300), Some(110), None, 100), all);
    // From 15% on a codec is out, and the winner itself never is.
    assert_eq!(all.after(None, Some(114), Some(100), 100), all);
    assert_eq!(
        all.after(None, Some(115), Some(100), 100),
        contenders(true, false, true)
    );
    // What was not coded is not judged, and what is out stays out.
    assert_eq!(all.after(None, None, None, 100), all);
    let some = contenders(false, false, true);
    assert_eq!(some.after(Some(1), Some(1), Some(1), 1), some);
}

#[test]
fn a_dropped_codec_is_not_coded() {
    let (lens, seq) = deep_longread_seq(60, 2000, 200, 12_000, 300);
    let encode = |c| {
        PlainCandidates::encode(&lens, &seq, &Params::default(), Platform::PacBio, c, None).unwrap()
    };
    let all = encode(Contenders::ALL);
    assert!(all.overlap.is_some() && all.tile.is_some());
    let c = encode(contenders(true, false, true));
    assert!(c.overlap.is_none() && c.tile == all.tile);
    let c = encode(contenders(true, true, false));
    assert!(c.overlap == all.overlap && c.tile.is_none());
}

#[test]
fn a_quarter_of_a_deep_block_rules_codecs_out() {
    // Many reads of a small genome: the overlap codec and the tiler lose to the match
    // model on the whole block, and a quarter of it says so. What was already out is
    // not brought back.
    let params = Params::default();
    let narrow = |lens: &[u32], seq: &[u8], c| {
        narrow_by_sample(lens, seq, &params, Platform::PacBio, c).unwrap()
    };
    let (lens, seq) = deep_longread_seq(400, 2000, 7, 4000, 300);
    let size = |c: Option<Vec<u8>>| c.unwrap().len();
    let c = PlainCandidates::encode(
        &lens,
        &seq,
        &params,
        Platform::PacBio,
        Contenders::ALL,
        None,
    )
    .unwrap();
    let (overlap, tile, matched) = (size(c.overlap), size(c.tile), size(c.matched));
    assert!(hopeless(overlap, matched) && hopeless(tile, matched));
    assert_eq!(
        narrow(&lens, &seq, Contenders::ALL),
        contenders(true, false, false)
    );
    let none = contenders(true, false, false);
    assert_eq!(narrow(&lens, &seq, none), none);
    // Too few reads for a sample of any size: nothing is decided.
    assert_eq!(
        narrow(&lens[..3], &seq[..6000], Contenders::ALL),
        Contenders::ALL
    );
}

#[test]
fn hopeless_consensus_is_skipped_after_block_0() {
    // Raw LZMA wins this fixture outright, so block 0 must rule the consensus codecs
    // out. The plain layout then written reuses block 0's stream and codes the rest;
    // it must match the archive of a fresh plain pass at every thread count.
    let input = deep_longread_fastq(120, 2000, 20, 4000, 300);
    let whole_file_reference = |n| {
        let (lens, seq) = deep_longread_seq(n, 2000, 20, 4000, 300);
        let opts = fqxv_lroverlap::EncodeOpts {
            sketch: sketch_for(Platform::PacBio, SeedContext::WholeFile),
            ..Default::default()
        };
        fqxv_lroverlap::build_reference(&lens, &seq, &opts).unwrap()
    };
    let params = |threads| Params {
        threads,
        seq_order: 0,
        block_reads: 40,
        platform: Some(Platform::PacBio),
        ..Params::default()
    };
    let (lens, seq) = deep_longread_seq(40, 2000, 20, 4000, 300);
    let (_, _, left) = encode_sequence_stream_shared(
        &lens,
        &seq,
        &params(1),
        Platform::PacBio,
        &whole_file_reference(120),
        Contenders::ALL,
    )
    .unwrap();
    // The tiler is as far behind, and goes for a reason of its own.
    assert_eq!(left, contenders(false, false, false));

    let mut plain = Vec::new();
    compress_buffered_plain(&input, &mut plain, params(4), 1).expect("plain layout");
    for threads in [1, 4] {
        let mut archive = Vec::new();
        let stats = compress_auto(&input[..], &mut archive, params(threads)).expect("compress");
        assert_eq!(stats.blocks, 3);
        assert_eq!(archive, plain, "{threads} threads");
    }
    let mut out = Vec::new();
    decompress(&plain[..], &mut out, 4).expect("decompress");
    assert_eq!(out, input);
}

/// Deep-tiling long-read sequence: `n` reads of ~`read_len` bp tiling a genome at a
/// short step (high coverage, so the overlap codec forms a contig), each carrying
/// ~1% random substitution error — the sequencing noise that pollutes the order-k
/// context model but is voted out by the consensus, which is what makes the shared
/// reference win the size race (a clean synthetic genome is too easy for order-k).
/// One `N` per read exercises the non-ACGT exception path. Returns `(lens, seq)`.
/// `err_period` sets the per-base substitution rate (`1/err_period`): 300 is
/// HiFi-like (~0.3%), a small value is ONT-like and noisy enough that reads stop
/// collapsing onto a shared consensus.
fn deep_longread_seq(
    n: usize,
    read_len: usize,
    step: usize,
    genome_len: usize,
    err_period: u64,
) -> (Vec<u32>, Vec<u8>) {
    // splitmix64, used for both the genome and the per-read error, so the genome is
    // near-uniform ACGT (order-0 ≈ 2 bits/base) — a biased genome would let even a
    // low-order model compress it below what the reference-coded stream achieves.
    let rng = |x: &mut u64| {
        *x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = *x;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    let genome: Vec<u8> = {
        let mut g = 0x5eed_1234u64;
        (0..genome_len)
            .map(|_| b"ACGT"[(rng(&mut g) % 4) as usize])
            .collect()
    };
    let mut lens = Vec::with_capacity(n);
    let mut seq = Vec::with_capacity(n * read_len);
    for i in 0..n {
        let start = (i * step) % (genome.len() - read_len);
        let mut s = genome[start..start + read_len].to_vec();
        let mut state = 0x1234_5678u64.wrapping_add(i as u64);
        for b in s.iter_mut() {
            if rng(&mut state) % err_period == 0 {
                *b = b"ACGT"[(rng(&mut state) % 4) as usize];
            }
        }
        s[read_len / 2] = b'N'; // exercise the non-ACGT exception path
        lens.push(s.len() as u32);
        seq.extend_from_slice(&s);
    }
    (lens, seq)
}

/// [`deep_longread_seq`] wrapped as FASTQ, quality a flat `b'I'` (Phred 40) and
/// `read.<i>` names.
fn deep_longread_fastq(
    n: usize,
    read_len: usize,
    step: usize,
    genome_len: usize,
    err_period: u64,
) -> Vec<u8> {
    let (lens, seq) = deep_longread_seq(n, read_len, step, genome_len, err_period);
    let mut input = Vec::new();
    let mut off = 0usize;
    for (i, &l) in lens.iter().enumerate() {
        let l = l as usize;
        let s = &seq[off..off + l];
        let qual = vec![b'I'; l];
        write_record(&mut input, format!("read.{i}").as_bytes(), s, &qual);
        off += l;
    }
    input
}

/// `fastq` with every other read reverse-complemented (its quality left alone).
fn both_strands(fastq: &[u8]) -> Vec<u8> {
    let lines: Vec<&[u8]> = fastq.split(|&b| b == b'\n').collect();
    let mut out = Vec::new();
    for (i, r) in lines.as_chunks::<4>().0.iter().enumerate() {
        let seq = if i % 2 == 0 {
            r[1].to_vec()
        } else {
            fqxv_dna::revcomp(r[1])
        };
        write_record(&mut out, &r[0][1..], &seq, r[3]);
    }
    out
}

/// Random ACGT with no repeat structure: an order-0 stream. Deterministic
/// (splitmix64), so the test is reproducible without an rng dependency.
fn random_reads(n: usize, len: usize) -> (Vec<u32>, Vec<u8>) {
    let mut x = 0x1234_5678_9abc_def0u64;
    let mut next = || {
        x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = x;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    let seq: Vec<u8> = (0..n * len)
        .map(|_| b"ACGT"[(next() % 4) as usize])
        .collect();
    (vec![len as u32; n], seq)
}

#[test]
fn a_memory_limit_does_not_change_archives_or_what_they_decode_to() {
    let input = deep_longread_fastq(300, 2000, 60, 12_000, 100);
    let decoded = |archive: &[u8], memory| {
        let opts = DecodeOptions {
            threads: 4,
            memory,
            ..DecodeOptions::default()
        };
        let mut out = Vec::new();
        decompress(archive, &mut out, opts).unwrap();
        out
    };
    // Coded as it is read, grouped, and buffered for a shared reference.
    for (platform, group_reads) in [
        (Platform::Nanopore, false),
        (Platform::Nanopore, true),
        (Platform::PacBio, true),
        (Platform::PacBio, false),
    ] {
        let archive = |threads, memory| {
            let params = Params {
                platform: Some(platform),
                group_reads,
                block_seq_bytes: 60_000,
                threads,
                memory,
                ..Params::default()
            };
            let mut out = Vec::new();
            let stats = compress_auto(&input[..], &mut out, params).unwrap();
            assert!(stats.blocks > 4, "{} blocks", stats.blocks);
            out
        };
        let unlimited = archive(4, Some(u64::MAX));
        // One block at a time, a few, and what this machine has.
        for memory in [Some(0), Some(200 << 20), None] {
            assert!(
                archive(4, memory) == unlimited,
                "{platform:?}, grouped {group_reads}, {memory:?}"
            );
            assert!(decoded(&unlimited, memory) == input, "{memory:?}");
        }
        assert!(archive(1, Some(0)) == unlimited);
    }
}

#[test]
fn a_decoder_reads_the_cost_of_long_read_blocks_only() {
    let params = Params {
        platform: Some(Platform::Nanopore),
        ..Params::default()
    };
    let first_block = |input: &[u8]| {
        let archive = compress_bytes(input, params.clone());
        let mut r = io::Cursor::new(&archive[..]);
        read_header(&mut r).unwrap();
        read_block(&mut r, 0).unwrap().unwrap()
    };
    let budget = Budget::new(Some(0));
    let long = first_block(&deep_longread_fastq(20, 2000, 60, 12_000, 100));
    assert_eq!(budget.blocks_to_decode(&long, 8, 8), 1);
    assert_eq!(budget.blocks_to_decode(&long[..40], 8, 8), 8, "damaged");
    let short = first_block(&deep_longread_fastq(200, 100, 60, 12_000, 100));
    assert_eq!(budget.blocks_to_decode(&short, 8, 8), 8);
}

#[test]
fn a_memory_limit_holds_back_the_blocks_of_an_encrypted_archive() {
    use std::cell::Cell;
    let input = deep_longread_fastq(300, 2000, 60, 12_000, 100);
    let params = Params {
        platform: Some(Platform::Nanopore),
        group_reads: false,
        block_seq_bytes: 60_000,
        encrypt: Some(encrypt_params(b"pw")),
        ..Params::default()
    };
    let archive = compress_bytes(&input, params);
    let opts = DecodeOptions {
        password: Some(b"pw".to_vec()),
        ..DecodeOptions::default()
    };
    let pool = build_pool(4).unwrap();
    // The most blocks that were dispatched and not yet delivered.
    let in_flight = |budget: Budget| {
        let mut r = io::Cursor::new(&archive[..]);
        let header = read_header(&mut r).unwrap();
        let opened = Opened::read(&mut r, &header, &opts, StreamSelection::ALL).unwrap();
        let (out, most, blocks) = (Cell::new(0usize), Cell::new(0), Cell::new(0));
        decode_ordered(
            &mut r,
            &pool,
            budget,
            opened.cipher.as_ref(),
            |_, block| {
                out.set(out.get() + 1);
                most.set(most.get().max(out.get()));
                Ok(block)
            },
            |block| decode_block(&block.open()?, opened.shared()),
            |_| {
                out.set(out.get() - 1);
                blocks.set(blocks.get() + 1);
                Ok(())
            },
        )
        .unwrap();
        assert!(blocks.get() > 4, "{} blocks", blocks.get());
        most.get()
    };
    // The pool has as many threads as the machine allows it.
    assert_eq!(in_flight(Budget::new(Some(0))), 1);
    assert_eq!(in_flight(Budget::UNLIMITED), pool.current_num_threads());
}

#[test]
fn a_cap_that_falls_holds_back_later_items() {
    use std::cell::Cell;
    let pool = build_pool(4).unwrap();
    let (cap, out, most) = (Cell::new(4), Cell::new(0usize), Cell::new(0));
    let mut items = 0..50usize;
    let mut seen = Vec::new();
    map_ordered(
        &pool,
        || cap.get(),
        || {
            let item = items.next();
            if let Some(i) = item {
                if i == 10 {
                    cap.set(0);
                }
                out.set(out.get() + 1);
                if i > 14 {
                    most.set(most.get().max(out.get()));
                }
            }
            Ok(item)
        },
        Ok,
        |i| {
            seen.push(i);
            out.set(out.get() - 1);
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(seen, (0..50).collect::<Vec<_>>());
    assert_eq!(most.get(), 1, "a cap of 0 still lets one through");
}

#[test]
fn items_coded_beside_other_work_never_interrupt_it() {
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    thread_local!(static IN_STEP: std::cell::Cell<usize> = const { std::cell::Cell::new(0) });
    let nap = |us| std::thread::sleep(std::time::Duration::from_micros(us));
    for threads in [1, 2, 4] {
        let pool = build_pool(threads).unwrap();
        let (buried, both) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let (stop, stepping) = (AtomicBool::new(false), AtomicBool::new(false));
        let mut out = Vec::new();
        std::thread::scope(|s| {
            // Steps begin once the first item is through, as the encoder's do.
            let (tx, rx) = std::sync::mpsc::channel::<()>();
            let (pool, stop, stepping) = (&pool, &stop, &stepping);
            s.spawn(move || {
                rx.recv().unwrap();
                while !stop.load(Ordering::Relaxed) {
                    stepping.store(true, Ordering::Relaxed);
                    pool.install(|| {
                        (0..16u32).into_par_iter().with_max_len(1).for_each(|i| {
                            IN_STEP.set(IN_STEP.get() + 1);
                            // Waits for its other half, with uneven work.
                            rayon::join(|| nap(10), || nap(50 * u64::from(i % 4)));
                            IN_STEP.set(IN_STEP.get() - 1);
                        });
                    });
                    stepping.store(false, Ordering::Relaxed);
                }
            });
            let queue = WorkQueue::new(vec![usize::MAX]);
            let (done, items) = std::sync::mpsc::channel();
            let work = |i| {
                buried.fetch_add(IN_STEP.get(), Ordering::Relaxed);
                both.fetch_add(stepping.load(Ordering::Relaxed).into(), Ordering::Relaxed);
                nap(200);
                done.send(i).unwrap();
            };
            work_beside(pool, &queue, work, || {
                (0..200usize).for_each(|i| queue.push(0, i));
                for i in items.iter().take(200) {
                    out.push(i);
                    let _ = tx.send(());
                }
            })
            .unwrap();
            stop.store(true, Ordering::Relaxed);
        });
        out.sort_unstable();
        assert_eq!(out, (0..200).collect::<Vec<_>>());
        assert_eq!(buried.into_inner(), 0, "{threads} threads");
        assert!(threads == 1 || both.into_inner() > 0, "nothing ran beside");
    }
}

#[test]
fn a_work_queue_goes_by_rank() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let nap = || std::thread::sleep(std::time::Duration::from_micros(200));
    // One thread takes the first of the lowest rank there is.
    let queue = WorkQueue::new(vec![usize::MAX; 3]);
    for (rank, item) in [(2, 5), (0, 1), (1, 3), (2, 6), (0, 2), (1, 4)] {
        queue.push(rank, item);
    }
    let seen = std::sync::Mutex::new(Vec::new());
    let pool = build_pool(1).unwrap();
    let see = |i: i32| seen.lock().unwrap().push(i);
    work_beside(&pool, &queue, see, || queue.wait_empty()).unwrap();
    assert_eq!(*seen.lock().unwrap(), [1, 2, 3, 4, 5, 6]);
    // It is closed now, and drops what comes.
    queue.push(0, 7);
    assert_eq!(seen.into_inner().unwrap().len(), 6);

    // No more of a rank at once than is allowed, which keeps no others back.
    let queue = WorkQueue::new(vec![2, usize::MAX]);
    let (busy, most, others) = (
        AtomicUsize::new(0),
        AtomicUsize::new(0),
        AtomicUsize::new(0),
    );
    (0..60).for_each(|i| queue.push(usize::from(i % 3 == 0), i % 3 == 0));
    let work = |other| {
        if other {
            others.fetch_add(1, Ordering::Relaxed);
            return nap();
        }
        most.fetch_max(busy.fetch_add(1, Ordering::Relaxed) + 1, Ordering::Relaxed);
        nap();
        busy.fetch_sub(1, Ordering::Relaxed);
    };
    let pool = build_pool(8).unwrap();
    work_beside(&pool, &queue, work, || queue.wait_empty()).unwrap();
    assert_eq!(others.into_inner(), 20);
    assert!((1..=2).contains(&most.into_inner()));

    // Items that nobody waits for are dropped.
    let queue = WorkQueue::new(vec![0]);
    let item = std::sync::Arc::new(());
    queue.push(0, item.clone());
    work_beside(&pool, &queue, drop, || ()).unwrap();
    assert_eq!(std::sync::Arc::strong_count(&item), 1);
}

#[test]
fn order_k_is_dropped_only_when_it_cannot_be_kept() {
    // #305. What a limit drops must be what the comparison would have dropped.
    let (lens, seq) = deep_longread_seq(200, 1200, 30, 3000, 100);
    let params = Params {
        seq_order: 11,
        seq_hash_order: 13,
        seq_hash_bits: 25,
        ..Params::default()
    };
    let free = OrderK::encode(&lens, &seq, &params, usize::MAX).unwrap();
    let (plain, hashed) = (free.plain.unwrap(), free.hashed.unwrap());
    assert!(
        hashed < plain,
        "the fixture repeats itself: {hashed} vs {plain}"
    );
    // Between the two sizes only the hashed stream is left, and it is the winner.
    for limit in [plain, hashed] {
        let c = OrderK::encode(&lens, &seq, &params, limit).unwrap();
        assert_eq!(c.stream, free.stream, "limit {limit}");
    }
    let c = OrderK::encode(&lens, &seq, &params, hashed - 1).unwrap();
    assert!(c.stream.is_none() && c.plain.is_none() && c.hashed.is_none());

    // A long-read block codes order-k as far as its best rival, and no further.
    let c = PlainCandidates::encode(
        &lens,
        &seq,
        &params,
        Platform::PacBio,
        Contenders::ALL,
        None,
    )
    .unwrap();
    assert!(c.order_k.stream.is_none());
    assert!(c.into_smallest().unwrap().len() < hashed);
    // Its shared-reference stream has to be beaten too.
    let c = PlainCandidates::encode(
        &lens,
        &seq,
        &params,
        Platform::PacBio,
        Contenders::ALL,
        Some(plain),
    )
    .unwrap();
    assert_eq!(c.order_k.stream, free.stream);
}

#[test]
fn hashed_tier_never_enlarges_the_order_k_stream() {
    // #196, inversion (b): on a real low-redundancy library (BGISEQ-500) the
    // order-13 hashed tier (levels 8+) cost 280 KB *more* than plain order-k, so
    // `-l9`/`--max` produced a larger archive than the default.
    //
    // The gate in `order_k_stream` keeps the smaller of {tier off, tier on}, so
    // enabling the tier can never enlarge the stream. This asserts that structural
    // property directly by forcing the tier-off path through the tier-on
    // parameters: whatever the data, the tier-on stream is no larger. A synthetic
    // fixture cannot reproduce the 280 KB loss itself — order-0 random data never
    // repeats a 13-mer, so the tier escapes to exactly plain rather than
    // mispredicting — which is why the real regression is pinned by the measured
    // MGI numbers in bench/RESULTS.md, not by a crafted input here.
    let (lens, seq) = random_reads(4000, 120);
    let tier_off = order_k_stream(
        &lens,
        &seq,
        &Params {
            seq_order: 11,
            seq_hash_order: 0,
            seq_hash_bits: 0,
            ..Params::default()
        },
    )
    .unwrap();
    let tier_on = order_k_stream(
        &lens,
        &seq,
        &Params {
            seq_order: 11,
            seq_hash_order: 13,
            seq_hash_bits: 25,
            ..Params::default()
        },
    )
    .unwrap();
    assert!(
        tier_on.len() <= tier_off.len(),
        "enabling the hashed tier must never enlarge the stream ({} vs {})",
        tier_on.len(),
        tier_off.len(),
    );
    // Both are method-tagged order-k streams and must decode to the input.
    for stream in [&tier_off, &tier_on] {
        let (dl, ds) = decode_sequence_stream(stream, None).unwrap();
        assert_eq!(dl, lens);
        assert_eq!(ds, seq);
    }
}

#[test]
fn lzma_sequence_method_wins_and_round_trips_on_redundant_long_reads() {
    // #197. Long reads drawn from a small genome carry heavy cross-read exact
    // overlap — the regime where raw LZMA beats both order-k and the overlap codec.
    // The block must be stored as SEQ_METHOD_LZMA and round-trip byte-exact,
    // including the non-ACGT exception path.
    let input = deep_longread_fastq(200, 1200, 30, 3000, 300);
    // The match model wins this one too; LZMA is what is under test.
    // SAFETY: as below.
    unsafe { std::env::set_var("FQXV_SEQ_NO_MATCH", "1") };
    let archive = compress_bytes(
        &input,
        Params {
            seq_order: 0,
            ..Params::default()
        },
    );
    assert_eq!(
        first_block_seq_method(&archive),
        SEQ_METHOD_LZMA,
        "raw LZMA must win on heavily-overlapping long reads"
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 4).expect("decompress");
    assert_eq!(
        out, input,
        "LZMA sequence archive must round-trip byte-exact"
    );

    // The FQXV_SEQ_NO_LZMA toggle removes the candidate, so a different method wins
    // and the archive is still lossless. SAFETY: set before compress spawns
    // threads; nextest isolates the process so it does not leak.
    unsafe { std::env::set_var("FQXV_SEQ_NO_LZMA", "1") };
    let without = compress_bytes(
        &input,
        Params {
            seq_order: 0,
            ..Params::default()
        },
    );
    unsafe { std::env::remove_var("FQXV_SEQ_NO_LZMA") };
    assert_ne!(
        first_block_seq_method(&without),
        SEQ_METHOD_LZMA,
        "disabling the candidate must stop LZMA from being chosen"
    );
    assert!(
        archive.len() <= without.len(),
        "LZMA must not enlarge the archive vs the same input without it ({} vs {})",
        archive.len(),
        without.len(),
    );
    let mut out2 = Vec::new();
    decompress(&without[..], &mut out2, 4).expect("decompress without lzma");
    assert_eq!(out2, input);
}

#[test]
fn lzma_candidate_is_gated_off_on_nanopore_platform() {
    // #197 follow-up: raw LZMA is the slowest sequence candidate and only wins on
    // low-error long reads (PacBio HiFi), where reads share long exact substrings.
    // On high-error Nanopore it reliably loses, so it is skipped there entirely,
    // which cuts the ONT encode-time regression LZMA added (~5.5x on a real 600 MB
    // ONT run). Pinning the gate directly on `encode_sequence_stream` is exact:
    // `Unknown` and `Nanopore` both take the same ONT minimizer sketch (see
    // `sketch_for`), so the overlap and order-k candidates are byte-identical
    // between the two calls — the *only* difference is whether the LZMA candidate
    // is coded. On these heavily-overlapping reads LZMA wins when coded, so the
    // method byte flips iff the gate suppressed it.
    let (lens, seq) = deep_longread_seq(200, 1200, 30, 3000, 300);
    let params = Params {
        seq_order: 0,
        ..Params::default()
    };
    let coded =
        encode_sequence_stream(&lens, &seq, &params, Platform::Unknown, Contenders::ALL).unwrap();
    let gated =
        encode_sequence_stream(&lens, &seq, &params, Platform::Nanopore, Contenders::ALL).unwrap();

    assert_eq!(
        coded[0], SEQ_METHOD_LZMA,
        "with the candidate coded (non-Nanopore), raw LZMA wins on redundant long reads"
    );
    assert_ne!(
        gated[0], SEQ_METHOD_LZMA,
        "the LZMA candidate must be gated off on Nanopore, not merely lose"
    );

    // Gating changes candidate selection, never correctness: the Nanopore stream
    // still decodes to the exact input reads, exception path (`N`) and all.
    let (dec_lens, dec_seq) = decode_sequence_stream(&gated, None).expect("decode gated stream");
    assert_eq!(
        (dec_lens, dec_seq),
        (lens, seq),
        "a gated-off LZMA candidate must not affect losslessness"
    );
}

#[test]
fn reorder_falls_back_to_plain_and_round_trips_on_low_redundancy() {
    // #196, inversion (a): `--order any` scrambles per-position adjacency and adds
    // a permutation stream, so on a low-redundancy library it enlarges the archive.
    // The never-worse gate must fall back to the plain layout and still round-trip.
    let (lens, seq) = random_reads(6000, 120);
    let mut input = Vec::new();
    let mut off = 0usize;
    for (i, &l) in lens.iter().enumerate() {
        let l = l as usize;
        let s = &seq[off..off + l];
        let qual = vec![b'I'; l];
        write_record(&mut input, format!("r{i}").as_bytes(), s, &qual);
        off += l;
    }

    let reordered = compress_bytes(
        &input,
        Params {
            reorder: true,
            ..Params::default()
        },
    );
    // The gate's plain candidate is exactly compress_buffered(reorder=false); the
    // reorder archive is min(clustered, that), so it can never exceed it.
    let mut plain = Vec::new();
    compress_buffered(&input, &mut plain, Params::default(), 1).unwrap();
    assert!(
        reordered.len() <= plain.len(),
        "reorder must never exceed the plain layout it falls back to ({} vs {})",
        reordered.len(),
        plain.len(),
    );

    let mut out = Vec::new();
    decompress(&reordered[..], &mut out, 4).expect("decompress");
    assert_eq!(out, input, "reorder fallback must round-trip byte-exact");
}

#[test]
fn the_reference_wins_outright_only_far_ahead_of_the_match_model() {
    // Block 0 of ecoli_hifi, whose whole archive is smallest with the reference. The
    // match model is much closer to it than the overlap codec, so the older shortcut,
    // which waits for 3x the frame, does not see it.
    let (against, matched, bases_0, bases, frame) = (
        2_059_707,
        2_546_480,
        268_442_087,
        1_547_316_945,
        1_337_533usize,
    );
    assert!(reference_wins_outright(
        against, matched, bases_0, bases, frame
    ));
    assert!(!shortcut_to_shared_layout(
        against, matched, bases_0, bases, frame
    ));
    // Not when the saving predicted for the file is under 1.5 times the frame.
    assert!(!reference_wins_outright(
        against,
        matched,
        bases_0,
        bases,
        frame * 3 / 2
    ));
    // Nor when the match model is close, however small the frame.
    assert!(!reference_wins_outright(100, 114, 10, 1_000_000, 1));
    assert!(reference_wins_outright(100, 115, 10, 1_000_000, 1));
    // SRR36938642: the reference loses.
    assert!(!reference_wins_outright(
        45_250_465,
        16_746_995,
        268_442_087,
        1_346_000_000,
        1
    ));
    assert!(!reference_wins_outright(10, 20, 0, 100, 1));
}

/// Reads whose every block covers the same genome about four times, so that only the
/// whole-file reference holds the genome once, and the options to split them that way.
fn reference_wins_fixture() -> (Vec<u8>, impl Fn(usize) -> Params) {
    let input = deep_longread_fastq(240, 5000, 1009, 45_000, 1000);
    let params = |threads| Params {
        threads,
        block_reads: 40,
        platform: Some(Platform::PacBio),
        ..Params::default()
    };
    (input, params)
}

#[test]
fn a_file_the_reference_wins_outright_is_the_same_on_any_number_of_threads() {
    let (input, params) = reference_wins_fixture();
    let (lens, seq) = deep_longread_seq(240, 5000, 1009, 45_000, 1000);
    let opts = fqxv_lroverlap::EncodeOpts {
        sketch: sketch_for(Platform::PacBio, SeedContext::WholeFile),
        ..Default::default()
    };
    let reference = fqxv_lroverlap::build_reference(&lens, &seq, &opts).unwrap();
    let (lens_0, seq_0) = (&lens[..40], &seq[..200_000]);
    let probe =
        SharedProbe::encode(lens_0, seq_0, Platform::PacBio, &reference, &params(1)).unwrap();
    assert!(
        reference_wins_outright(
            probe.against.len(),
            probe.matched.as_ref().unwrap().len(),
            200_000,
            1_200_000,
            reference.encode().unwrap().len(),
        ),
        "the fixture must take the short way: {} against, {:?} matched, {} frame",
        probe.against.len(),
        probe.matched.as_ref().map(Vec::len),
        reference.encode().unwrap().len()
    );
    // Taking it codes the block as the blocks after it are coded.
    let p = params(1);
    let blind = encode_sequence_stream_shared_only(lens_0, seq_0, &p, Platform::PacBio, &reference);
    assert!(probe.into_shared(lens_0, seq_0, &p).unwrap() == blind.unwrap());

    let compress = |threads| {
        let mut out = Vec::new();
        compress_auto(&input[..], &mut out, params(threads)).unwrap();
        out
    };
    let archive = compress(1);
    let header = read_header(&mut &archive[..]).unwrap();
    assert!(header.flags & FLAG_GLOBAL_REFERENCE != 0);
    assert!(compress(4) == archive);
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 4).unwrap();
    assert!(out == input);
}

#[test]
fn the_full_contest_reuses_the_probed_streams() {
    // Two streams that cannot come from the reads: they are kept, so not coded again.
    let (lens, seq) = deep_longread_seq(40, 2000, 100, 6000, 300);
    let probe = SharedProbe {
        against: vec![SEQ_METHOD_OVERLAP_REF, 7],
        matched: Some(vec![SEQ_METHOD_MATCH, 9, 9]),
    };
    let params = Params::default();
    let (shared, plain, _) = probe
        .into_both(&lens, &seq, &params, Platform::PacBio, Contenders::ALL)
        .unwrap();
    assert_eq!(shared, [SEQ_METHOD_OVERLAP_REF, 7]);
    assert_eq!(plain, [SEQ_METHOD_MATCH, 9, 9]);
}

#[test]
fn an_archive_past_its_sequence_limit_is_given_up() {
    let within = |input: &[u8], params: Params, limit| {
        let mut out = Vec::new();
        let stats = compress_buffered_within(input, &mut out, params, 1, limit).unwrap();
        assert_eq!(
            stats.map(|s| s.out_bytes),
            (!out.is_empty()).then_some(out.len() as u64)
        );
        out
    };
    // One file that takes the shared reference, one whose block 0 rules it out.
    let (shared, params) = reference_wins_fixture();
    let plain = deep_longread_fastq(120, 2000, 20, 4000, 300);
    for (input, adopts) in [(shared, true), (plain, false)] {
        let archive = within(&input, params(2), None);
        let header = read_header(&mut &archive[..]).unwrap();
        assert_eq!(header.flags & FLAG_GLOBAL_REFERENCE != 0, adopts);
        // The limit is on what the sequence takes, together with the reference frame.
        let footer = footer_of(&archive);
        let seq: u64 = footer.stream_locs.iter().map(|s| u64::from(s[1].len)).sum();
        let mut r = io::Cursor::new(&archive);
        read_header(&mut r).unwrap();
        let frame = if adopts {
            footer.groups[0].0 - r.position() - 8
        } else {
            0
        };
        assert!(within(&input, params(2), Some(seq + frame)) == archive);
        assert!(within(&input, params(2), Some(seq + frame - 1)).is_empty());
        assert!(within(&input, params(2), Some(0)).is_empty());
    }
}

#[test]
fn block0_probe_shortcuts_only_when_the_reference_wins_overwhelmingly() {
    // The probe extrapolates block 0's margin over the whole file and must clear
    // the reference frame by a wide factor. Both fixtures are measured.
    //
    // HiFi (ecoli_hifi): the reference wins by ~1.5x on block 0 and the file is
    // ~5.8 blocks long, so the predicted saving dwarfs the 1.34 MB frame — the
    // plain candidate never had a chance and coding it for every block is what
    // made compression ~2x slower.
    assert!(
        shortcut_to_shared_layout(2_238_332, 3_422_989, 268_442_087, 1_547_316_945, 1_337_533),
        "HiFi: an overwhelming reference win must skip the plain candidate"
    );

    // ONT (ecoli_ont): block 0's PLAIN candidate is smaller than its shared one
    // (41.7 MB vs 42.9 MB), so there is no margin at all and the exact gate must
    // run — this is the case that recovers the 2.79 MB of issue #184.
    assert!(
        !shortcut_to_shared_layout(42_937_571, 41_723_362, 268_439_017, 301_194_857, 4_369_174),
        "ONT: a negative margin must never shortcut"
    );

    // A thin positive margin that does not cover the frame must still run the
    // exact gate: 1 KB/block over 2 blocks cannot pay for a 1 MB frame.
    assert!(
        !shortcut_to_shared_layout(1_000_000, 1_001_000, 1_000, 2_000, 1_000_000),
        "a margin that cannot cover the frame must not shortcut"
    );

    // Degenerate inputs never shortcut.
    assert!(!shortcut_to_shared_layout(10, 20, 0, 100, 1));
    assert!(!shortcut_to_shared_layout(10, 10, 100, 100, 1));
}

#[test]
fn shared_reference_gate_measures_against_the_plain_layout() {
    // Issue #184, pinned with the ONT numbers that actually regressed. The gate must
    // compare the shared-reference layout against the plain layout it falls back to
    // — per block, the smaller of the overlap codec and order-k — not against
    // order-k alone.
    //
    // These constants are the measured `ecoli_ont` (DRR205413) totals: a 4.37 MB
    // frame buys a sequence stream only 1.58 MB smaller than the plain layout's, so
    // adopting it inflates the archive by ~2.8 MB. Crucially it still beats order-k
    // (~1.8 b/base on ONT), which is exactly why the old bar let it through.
    let (frame, shared, plain, order_k) = (4_369_101, 48_292_740, 49_868_432, 67_768_843);

    assert!(
        frame + shared > plain,
        "fixture must describe a net loss against the plain layout"
    );
    assert!(
        frame + shared < order_k,
        "fixture must still clear the old order-k bar, or it would not be a regression"
    );
    assert!(
        !adopt_shared_reference(frame, shared, plain),
        "a reference that loses to the per-block overlap layout must be rejected"
    );

    // HiFi inverts the tradeoff: a compact consensus (1.36 MB frame) buys a 7.20 MB
    // smaller sequence stream, so there the reference must still be adopted.
    let (hifi_frame, hifi_plain, hifi_saving) = (1_356_344, 100_000_000, 7_201_416);
    assert!(
        adopt_shared_reference(hifi_frame, hifi_plain - hifi_saving, hifi_plain),
        "a reference that pays for itself must still be adopted"
    );

    // A tie is a loss: an equal-size archive plus a frame is pure overhead.
    let tie = 1_000;
    assert!(!adopt_shared_reference(0, tie, tie));
}

#[test]
fn longread_routing_roundtrips_and_never_loses_to_the_plain_layout() {
    // Broad guard on the long-read routing: whichever layout the whole-file gate
    // picks must decode byte-exact and must not produce a larger archive than the
    // plain layout.
    //
    // This does NOT pin issue #184 — verified by mutation: forcing the gate to
    // always adopt still passes here. Reproducing that regression needs the
    // whole-file assembly to collapse *worse* than the per-block assemblies, which
    // only happens at real coverage and read counts; on a fixture this small the
    // frame is cheap and always pays off. The gate arithmetic is pinned by
    // `shared_reference_gate_measures_against_the_plain_layout` instead, and the
    // end-to-end behaviour by the benchmark suite.
    for (label, err_period) in [("hifi-like", 300u64), ("ont-like", 12u64)] {
        let input = deep_longread_fastq(120, 2000, 20, 4000, err_period);
        // Order-0, small blocks: same fixture regime as the round-trip test above,
        // where the order-k model is weak enough not to memorize the tiny genome.
        let params = Params {
            threads: 4,
            seq_order: 0,
            block_reads: 60,
            ..Params::default()
        };

        let mut routed = Vec::new();
        compress_auto(&input[..], &mut routed, params.clone()).expect("compress");
        let mut plain = Vec::new();
        compress_buffered_plain(&input, &mut plain, params, 1).expect("plain layout");

        assert!(
            routed.len() <= plain.len(),
            "{label}: the shared-reference path must never produce a larger archive \
             than the plain layout it falls back to ({} vs {} bytes)",
            routed.len(),
            plain.len(),
        );

        // Whichever layout the gate chose must still decode byte-exact.
        let mut out = Vec::new();
        decompress(&routed[..], &mut out, 4).expect("decompress");
        assert_eq!(out, input, "{label}: archive must round-trip byte-exact");
    }
}

/// A damaged long-read reference costs the blocks coded against it and no others (#522).
#[test]
fn recovery_goes_on_without_a_damaged_long_read_reference() {
    // Deep reads, and a last block of reads that are like nothing else.
    let mut input = deep_longread_fastq(120, 2000, 20, 4000, 300);
    let other_at = input.len();
    let (_, seq) = random_reads(60, 2000);
    for (i, s) in seq.chunks(2000).take(60).enumerate() {
        input.extend_from_slice(format!("@x{i}\n").as_bytes());
        input.extend_from_slice(s);
        input.extend_from_slice(b"\n+\n");
        input.extend(std::iter::repeat_n(b'I', s.len()));
        input.push(b'\n');
    }
    // As in the test below. SAFETY: before any compress spawns threads.
    unsafe {
        std::env::set_var("FQXV_SEQ_NO_LZMA", "1");
        std::env::set_var("FQXV_SEQ_NO_MATCH", "1");
    }
    let params = Params {
        threads: 2,
        seq_order: 0,
        block_reads: 60,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress_auto(&input[..], &mut archive, params).unwrap();
    assert_ne!(archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REFERENCE, 0);
    assert_eq!(footer_of(&archive).groups.len(), 3);

    let mut bad = archive.clone();
    bad[HEADER_LEN + 4 + CRC_LEN + 10] ^= 1;
    let end = footer_of(&archive).start as usize;
    // With the footer and without it.
    for (cut, footer_lost) in [(bad.len(), false), (end, true)] {
        let mut out = Vec::new();
        let rec = decompress_recover(io::Cursor::new(&bad[..cut]), &mut out, 2).unwrap();
        assert_eq!(rec.footer_lost, footer_lost);
        assert_eq!((rec.blocks_recovered, rec.blocks_skipped), (1, 2));
        assert_eq!(rec.reads_lost, if footer_lost { 0 } else { 120 });
        assert!(out == input[other_at..]);
    }
}

/// The golden archive of that layout, all of whose blocks need the reference (#522).
#[test]
fn a_damaged_golden_reference_is_reported_as_blocks_lost() {
    let mut archive = include_bytes!("../../tests/fixtures/longread_ref.fqxv").to_vec();
    let groups = footer_of(&archive).groups.len() as u64;
    let reads = footer_of(&archive).total_reads;
    let header = read_header(&mut &archive[..]).unwrap();
    archive[header.frames_end() as usize + 4 + CRC_LEN + 10] ^= 1;
    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(&archive), &mut out, 1).unwrap();
    assert_eq!((rec.blocks_recovered, rec.blocks_skipped), (0, groups));
    assert_eq!(rec.reads_lost, reads);
    assert!(out.is_empty());
}

#[test]
fn shared_reference_longread_roundtrips_across_blocks() {
    // The whole-file shared-reference layout (issue #168): deep-tiling long reads
    // split across several blocks are coded against ONE reference stored between the
    // header and the first block. This guards the whole wiring — reference frame
    // written and read back, footer offsets that start past it, and every block's
    // sequence decoded against the shared frame — with a byte-exact round trip,
    // thread-count determinism, and a full verify.
    let input = deep_longread_fastq(120, 2000, 20, 4000, 300);

    // Order-0 keeps the order-k baseline weak enough (~2 bits/base) that the
    // reference-coded stream wins the size race on this compact synthetic fixture;
    // at default order-11 the model would memorize such a tiny genome outright,
    // which is why the plain long-read tests see order-k win. Small blocks force
    // multiple row groups over the one shared reference, exercising the cross-block
    // frame wiring.
    let mk = |threads: usize| Params {
        threads,
        seq_order: 0,
        block_reads: 60,
        ..Params::default()
    };
    // This fixture's redundant reads compress trivially under raw LZMA, which would
    // win the plain candidate and leave the reference unadopted — so disable the
    // LZMA candidate to exercise the shared-reference wiring specifically. nextest
    // runs each test in its own process, so the env var does not leak. (The
    // reference-vs-LZMA contest on real data is a ratio question, not a wiring one.)
    // SAFETY: single-threaded test setup, before any compress spawns threads.
    unsafe {
        std::env::set_var("FQXV_SEQ_NO_LZMA", "1");
        std::env::set_var("FQXV_SEQ_NO_MATCH", "1");
    }
    let mut archive = Vec::new();
    let stats = compress_auto(&input[..], &mut archive, mk(4)).expect("compress");
    assert!(stats.blocks > 1, "fixture must span multiple blocks");

    // The reference must have been adopted: the header flag and feature bit are set.
    assert_ne!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REFERENCE,
        0,
        "shared reference must be adopted for deep-tiling long reads"
    );
    let features = u64::from_le_bytes(archive[6..14].try_into().unwrap());
    assert_ne!(
        features & crate::feature::GLOBAL_REFERENCE,
        0,
        "the reference feature bit must be set so pre-feature readers refuse the archive"
    );

    // At least one block actually used the reference-coded method (else the frame
    // would be wasted overhead the whole-file gate should have rejected).
    assert_eq!(
        first_block_seq_method(&archive),
        SEQ_METHOD_OVERLAP_REF,
        "the first deep block should code against the shared reference"
    );

    // Byte-exact round trip and full structural + content verification.
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 4).expect("decompress");
    assert_eq!(
        out, input,
        "shared-reference archive must round-trip byte-exact"
    );
    verify_roundtrip(io::Cursor::new(&archive), 4).expect("shared-reference archive must verify");

    // Thread-count determinism: the reference build and per-block coding are pure.
    let mut archive1 = Vec::new();
    compress_auto(&input[..], &mut archive1, mk(1)).expect("compress 1-thread");
    assert_eq!(
        archive, archive1,
        "shared-reference output must be byte-identical regardless of thread count"
    );
}

#[test]
fn stream_selection_agrees_on_longread_archives() {
    // Stream-selective decode over the long-read layouts: the shared-reference
    // method (`SEQ_METHOD_OVERLAP_REF`, hifi-like) and the plain per-block
    // long-read path (ont-like). Long-read quality is sequence-conditioned, so a
    // quality selection here exercises the documented dependency (the sequence
    // stream is decoded internally but still returned empty), and a names-only
    // selection must skip the reference frame's decode entirely.
    //
    // Same fixture recipe as `shared_reference_longread_roundtrips_across_blocks`;
    // the LZMA candidate is disabled so the hifi-like input actually adopts the
    // shared reference (nextest gives each test its own process).
    // SAFETY: single-threaded test setup, before any compress spawns threads.
    unsafe {
        std::env::set_var("FQXV_SEQ_NO_LZMA", "1");
        std::env::set_var("FQXV_SEQ_NO_MATCH", "1");
    }
    for (label, err_period, expect_reference) in
        [("hifi-like", 300u64, true), ("ont-like", 12, false)]
    {
        let input = deep_longread_fastq(120, 2000, 20, 4000, err_period);
        let params = Params {
            threads: 2,
            seq_order: 0,
            block_reads: 60,
            ..Params::default()
        };
        let mut archive = Vec::new();
        compress_auto(&input[..], &mut archive, params).expect("compress");
        if expect_reference {
            assert_ne!(
                archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REFERENCE,
                0,
                "{label}: fixture must adopt the shared reference"
            );
        }

        let mut expected = Vec::new();
        decompress_records(&archive[..], 2, |r| expected.push(r)).expect("full decode");

        for sel in [
            StreamSelection::SEQUENCE_ONLY,
            StreamSelection::NAMES_ONLY,
            StreamSelection::QUALITY_ONLY,
            StreamSelection::NAMES_AND_SEQUENCE,
        ] {
            let mut got = Vec::new();
            decompress_records_select(&archive[..], 2, sel, |r| got.push(r))
                .expect("select decode");
            assert_eq!(got.len(), expected.len(), "{label} {sel:?}: record count");
            let empty: Vec<u8> = Vec::new();
            for (i, (g, e)) in got.iter().zip(&expected).enumerate() {
                assert_eq!(
                    &g.name,
                    if sel.names { &e.name } else { &empty },
                    "{label} {sel:?} record {i}: name"
                );
                assert_eq!(
                    &g.seq,
                    if sel.sequence { &e.seq } else { &empty },
                    "{label} {sel:?} record {i}: sequence"
                );
                assert_eq!(
                    &g.qual,
                    if sel.quality { &e.qual } else { &empty },
                    "{label} {sel:?} record {i}: quality"
                );
            }
        }
    }
}

#[test]
fn par_stream_selection_agrees_on_longread_archives() {
    // The parallel selective visitor (issue #272) over the long-read layouts:
    // the shared-reference method (`SEQ_METHOD_OVERLAP_REF`, hifi-like) and the
    // plain per-block long-read path (ont-like). Selecting quality exercises
    // the sequence-conditioned dependency *inside* the visitor's block tasks; a
    // names-only selection skips the shared reference frame's decode entirely.
    // The serial selective decode is the reference for every selection.
    //
    // Same fixture recipe as `stream_selection_agrees_on_longread_archives`.
    // SAFETY: single-threaded test setup, before any compress spawns threads.
    unsafe {
        std::env::set_var("FQXV_SEQ_NO_LZMA", "1");
        std::env::set_var("FQXV_SEQ_NO_MATCH", "1");
    }
    for (label, err_period, expect_reference) in
        [("hifi-like", 300u64, true), ("ont-like", 12, false)]
    {
        let input = deep_longread_fastq(120, 2000, 20, 4000, err_period);
        let params = Params {
            threads: 2,
            seq_order: 0,
            block_reads: 60,
            ..Params::default()
        };
        let mut archive = Vec::new();
        compress_auto(&input[..], &mut archive, params).expect("compress");
        if expect_reference {
            assert_ne!(
                archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REFERENCE,
                0,
                "{label}: fixture must adopt the shared reference"
            );
        }

        for sel in [
            StreamSelection::SEQUENCE_ONLY,
            StreamSelection::NAMES_AND_SEQUENCE,
            StreamSelection::NAMES_ONLY,
            StreamSelection::QUALITY_ONLY,
        ] {
            let mut expected = Vec::new();
            decompress_records_select(&archive[..], 2, sel, |r| expected.push(r))
                .expect("serial select decode");
            for threads in [1, 2, 4, 8] {
                let (mut pairs, stats) = decompress_records_par_select(
                    &archive[..],
                    threads,
                    sel,
                    Vec::new,
                    // `crate::Record`: this module's local `Record` alias (a
                    // FASTQ triple for the split tests) shadows the public one.
                    |v: &mut Vec<(u64, crate::Record)>, i, rec| {
                        v.push((i, rec.to_record()));
                        Ok(())
                    },
                    |mut a, mut b| {
                        a.append(&mut b);
                        a
                    },
                )
                .expect("parallel select decode");
                pairs.sort_by_key(|&(i, _)| i);
                assert_eq!(
                    pairs.len(),
                    expected.len(),
                    "{label} {sel:?} at {threads}t: record count"
                );
                assert_eq!(stats.reads, expected.len() as u64, "{label} {sel:?}: reads");
                for (k, (i, rec)) in pairs.iter().enumerate() {
                    assert_eq!(
                        *i, k as u64,
                        "{label} {sel:?} at {threads}t: indices must be dense"
                    );
                    assert_eq!(
                        rec, &expected[k],
                        "{label} {sel:?} at {threads}t: record {k}"
                    );
                }
            }
        }
    }
}

#[test]
fn sketch_for_platform_picks_hifi_only_for_pacbio() {
    // PacBio's low error rate earns the sparse HiFi sketch at either coverage;
    // every other platform (including a mis- or undetected one) falls back to the
    // dense ONT sketch, which also works on HiFi and never misses ONT overlaps.
    for ctx in [SeedContext::WholeFile, SeedContext::PerBlock] {
        assert_eq!(
            sketch_for(Platform::PacBio, ctx),
            fqxv_lroverlap::Sketch::hifi()
        );
        for p in [
            Platform::Nanopore,
            Platform::Unknown,
            Platform::Illumina,
            Platform::MgiBgi,
        ] {
            let s = sketch_for(p, ctx);
            let ont = fqxv_lroverlap::Sketch::ont();
            assert_eq!((s.w, s.k), (ont.w, ont.k), "{p:?}/{ctx:?} keeps ONT (w, k)");
        }
    }
}

#[test]
fn ont_seeding_scheme_follows_the_index_coverage() {
    // Issue #184 follow-up. Syncmers conserve anchors better at ONT error rates
    // but only pay off at depth, so the two long-read indexes want opposite
    // schemes: the whole-file reference sees full coverage (syncmers, 1.280 vs
    // 1.416 b/base measured on ecoli_ont), one block sees a fraction of it
    // (minimizers, 1.243 vs 1.517). Using syncmers for both — the state before
    // this split — cost 2.79 MB on that archive.
    for p in [Platform::Nanopore, Platform::Unknown, Platform::MgiBgi] {
        assert_eq!(
            sketch_for(p, SeedContext::WholeFile).scheme,
            fqxv_lroverlap::SeedScheme::Syncmer,
            "{p:?}: the whole-file reference sees full coverage"
        );
        assert_eq!(
            sketch_for(p, SeedContext::PerBlock).scheme,
            fqxv_lroverlap::SeedScheme::Minimizer,
            "{p:?}: a per-block index sees only its share of the coverage"
        );
    }
    // Anchor density is 2/(w + 1) and specificity follows k, so the split changes
    // only WHICH positions are selected — not how many, and not the index cost.
    let (whole, block) = (
        sketch_for(Platform::Nanopore, SeedContext::WholeFile),
        sketch_for(Platform::Nanopore, SeedContext::PerBlock),
    );
    assert_eq!((whole.w, whole.k), (block.w, block.k));
    // PacBio is deliberately unsplit: at <1% error nearly every k-mer survives,
    // so minimizers are already near-optimal at both coverages.
    assert_eq!(
        sketch_for(Platform::PacBio, SeedContext::WholeFile),
        sketch_for(Platform::PacBio, SeedContext::PerBlock),
    );
}

#[test]
fn pacbio_long_reads_use_hifi_sketch_and_roundtrip() {
    // Long PacBio reads route the overlap codec through the HiFi sketch (via
    // `sketch_for`) — a path the ONT default never exercised before. Guard that
    // the container detects PacBio, drives the HiFi-sketched overlap encode, and
    // round-trips byte-exact whichever codec ends up smaller. 1000 bp reads
    // tiling a 3 kb genome at high depth give the overlap codec real overlaps to
    // work with, the same shape as `container_decodes_overlap_tagged_sequence_stream`.
    let genome: Vec<u8> = (0..3000u32)
        .map(|i| b"ACGT"[((i.wrapping_mul(2_654_435_761) >> 13) & 3) as usize])
        .collect();
    let (read_len, step) = (1000usize, 100usize);
    let n = (genome.len() - read_len) / step;
    let mut input = Vec::new();
    for i in 0..n {
        let mut s = genome[i * step..i * step + read_len].to_vec();
        s[50] = b"ACGT"[(i + 1) & 3]; // a substitution the aligner must code
        let qual = vec![b'~'; s.len()];
        // PacBio `movie/zmw/ccs` read name so the platform detector fires.
        write_record(&mut input, format!("m64012/{i}/ccs").as_bytes(), &s, &qual);
    }

    let mut archive = Vec::new();
    compress(&input[..], &mut archive, Params::default()).unwrap();
    assert_eq!(
        peek(&archive[..]).unwrap().platform,
        Platform::PacBio,
        "container must detect PacBio from movie/zmw/ccs names"
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 4).unwrap();
    assert_eq!(
        out, input,
        "HiFi-sketched long-read archive must round-trip byte-exact"
    );
}

#[test]
fn reorder_free_preserves_records_as_a_set() {
    let input = dup_rich_input('e');
    let params = Params {
        reorder: true,
        keep_order: false,
        rescue: false,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, params).unwrap();
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(record_set(&out), record_set(&input));
}

#[test]
fn reorder_rescue_preserves_records_as_a_set() {
    // The literal-rescue sequence codec must round-trip through the container
    // (decode auto-detects the version byte). Multi-thread to exercise the
    // parallel per-block encode path.
    let input = dup_rich_input('e');
    for threads in [1usize, 4] {
        let params = Params {
            reorder: true,
            keep_order: false,
            rescue: true,
            threads,
            ..Params::default()
        };
        let mut archive = Vec::new();
        compress(&input[..], &mut archive, params).unwrap();
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 1).unwrap();
        assert_eq!(record_set(&out), record_set(&input), "threads={threads}");
    }
}

/// FASTQ of `n` overlapping windows (length `win`) of a fixed pseudo-random
/// reference, emitted in a SHUFFLED order with header text from `name(i)`.
/// The windows share minimizers so clustering re-groups them; because file
/// order is shuffled, clustered order differs from file order — so a
/// positional counter in the name scrambles under clustering (the case where
/// keep-order pays off). Bare `+`, so a keep-order archive round-trips
/// byte-for-byte.
fn windowed_input(name: impl Fn(usize) -> String, n: usize, win: usize) -> Vec<u8> {
    let bases = b"ACGT";
    let mut x = 0x1234_5678u32;
    let mut lcg = || {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        x
    };
    let mut refseq = Vec::with_capacity(n + win);
    for _ in 0..n + win {
        refseq.push(bases[((lcg() >> 16) & 3) as usize]);
    }
    // Window starts, Fisher-Yates shuffled so file order != clustered order.
    let mut starts: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        starts.swap(i, lcg() as usize % (i + 1));
    }
    let mut v = Vec::new();
    for i in 0..n {
        v.extend_from_slice(name(i).as_bytes());
        v.push(b'\n');
        let s = starts[i];
        v.extend_from_slice(&refseq[s..s + win]);
        v.extend_from_slice(b"\n+\n");
        v.extend(std::iter::repeat_n(b'I', win));
        v.push(b'\n');
    }
    v
}

/// Sorted multiset of sequence lines (record line 1) — the content a
/// reorder-lossy mode must preserve even as it renumbers names.
fn seq_set(fastq: &[u8]) -> Vec<Vec<u8>> {
    let lines: Vec<&[u8]> = fastq.split(|&b| b == b'\n').collect();
    let mut s: Vec<Vec<u8>> = lines
        .chunks(4)
        .filter(|c| c.len() == 4)
        .map(|c| c[1].to_vec())
        .collect();
    s.sort();
    s
}

#[test]
fn discard_order_renumbers_and_preserves_content() {
    // Counter-named, reorder-inducing input. Discard-order regenerates the
    // names as a fresh 1..n counter in OUTPUT order (reorder-lossy for names)
    // while preserving the sequence content exactly.
    let input = windowed_input(|i| format!("@read.{} {}", i + 1, i + 1), 3000, 40);
    for threads in [1usize, 4] {
        let params = Params {
            reorder: true,
            regenerate_names: true,
            threads,
            ..Params::default()
        };
        let mut archive = Vec::new();
        compress(&input[..], &mut archive, params).unwrap();
        // Discard-order is a non-keep-order layout with regenerated names.
        assert!(!peek(&archive[..]).unwrap().keep_order, "threads={threads}");
        // inspect must skip the name-template frame and report correctly.
        let info = inspect(io::Cursor::new(&archive[..])).unwrap();
        assert!(info.regenerated_names, "threads={threads}");
        assert_eq!(info.reads, 3000, "threads={threads}");

        let mut out = Vec::new();
        decompress(&archive[..], &mut out, 1).unwrap();

        let lines: Vec<&[u8]> = out.split(|&b| b == b'\n').collect();
        let recs: Vec<&[&[u8]]> = lines.chunks(4).filter(|c| c.len() == 4).collect();
        assert_eq!(recs.len(), 3000, "threads={threads}");
        // Names regenerated sequentially in output order.
        for (k, c) in recs.iter().enumerate() {
            assert_eq!(
                c[0],
                format!("@read.{} {}", k + 1, k + 1).as_bytes(),
                "name at output {k} (threads={threads})"
            );
        }
        // Sequence multiset preserved exactly.
        assert_eq!(seq_set(&out), seq_set(&input), "threads={threads}");
    }
}

#[test]
fn discard_order_renumbers_non_counter_names() {
    // Illumina tile/x/y names aren't a per-read counter (x/y vary
    // non-monotonically), so they can't be reproduced from position. Renumber
    // mode still engages: the reads are relabeled with a fresh 1..n counter (no
    // name stream, no permutation) rather than falling back to a lossless
    // order-preserving layout. Sequences are preserved as a set; original names
    // are intentionally discarded.
    let input = windowed_input(
        |i| {
            format!(
                "@INST:1:FC:1:1101:{}:{}",
                1000 + (i * 7) % 500,
                2000 + (i * 13) % 500
            )
        },
        2000,
        40,
    );
    let params = Params {
        reorder: true,
        regenerate_names: true,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, params).unwrap();
    // No permutation stored, names reported as regenerated.
    assert!(!peek(&archive[..]).unwrap().keep_order);
    assert!(
        inspect(io::Cursor::new(&archive[..]))
            .unwrap()
            .regenerated_names
    );

    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    // Sequences preserved exactly as a set (identity discarded).
    assert_eq!(seq_set(&out), seq_set(&input));
    // Names are a fresh 1..n counter in output order.
    let lines: Vec<&[u8]> = out.split(|&b| b == b'\n').collect();
    let recs: Vec<&[&[u8]]> = lines.chunks(4).filter(|c| c.len() == 4).collect();
    assert_eq!(recs.len(), 2000);
    for (k, c) in recs.iter().enumerate() {
        assert_eq!(c[0], format!("@{}", k + 1).as_bytes(), "name at output {k}");
    }
}

#[test]
fn adaptive_keeps_order_for_counter_names() {
    // Counter-style names (the `.N N` pattern) delta-code to almost nothing in
    // original order, so the permutation is cheaper than the scrambled-counter
    // clustered-order stream: adaptive should keep order — and then restore it
    // byte-for-byte.
    let input = windowed_input(|i| format!("@read.{i} {i}"), 2000, 40);
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, params).unwrap();
    assert!(
        peek(&archive[..]).unwrap().keep_order,
        "counter names should trigger keep_order"
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, input, "keep_order must restore original order exactly");
}

#[test]
fn adaptive_drops_order_for_random_names() {
    // Avalanched (splitmix64) names look i.i.d., so they carry no order
    // structure: original- and clustered-order coding cost the same and the
    // permutation is pure overhead — adaptive should NOT keep order.
    let splitmix = |i: usize| -> u64 {
        let mut z = (i as u64).wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    let input = windowed_input(|i| format!("@{:016x}", splitmix(i)), 2000, 40);
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress(&input[..], &mut archive, params).unwrap();
    assert!(
        !peek(&archive[..]).unwrap().keep_order,
        "random names should not keep order (permutation is pure overhead)"
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(record_set(&out), record_set(&input));
}

/// Duplicate-rich reads for one mate of a paired set (`n` spots), sharing
/// sequences across spots so clustering has real work — including a
/// reverse-complement so the flip path is exercised.
fn dup_rich_mate(mate: u8, n: u32) -> Vec<u8> {
    let a = b"ACGTTTGACCGATTGCAACGT";
    let ra = fqxv_reorder::revcomp(a);
    let mut v = Vec::new();
    for i in 0..n {
        let s = match (i + mate as u32) % 3 {
            0 => a.to_vec(),
            1 => ra.clone(),
            _ => b"TTTTGGGGCCCCAAAATTTTG".to_vec(),
        };
        v.extend_from_slice(format!("@spot.{i}/{mate}\n").as_bytes());
        v.extend_from_slice(&s);
        v.extend_from_slice(format!("\n+\n{}\n", "I".repeat(s.len())).as_bytes());
    }
    v
}

fn paired_readers<'a>(r1: &'a [u8], r2: &'a [u8]) -> Vec<Box<dyn Read + Send + 'a>> {
    vec![Box::new(r1) as Box<dyn Read + Send>, Box::new(r2)]
}

#[test]
fn reorder_paired_preserves_order_and_splits() {
    let r1 = dup_rich_mate(1, 30);
    let r2 = dup_rich_mate(2, 30);
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress_multi(paired_readers(&r1, &r2), &mut archive, params).unwrap();

    // Grouped reorder records the real group size and stays a reorder archive.
    assert_eq!(peek(&archive[..]).unwrap().group_size, 2);
    assert!(inspect(io::Cursor::new(&archive[..])).unwrap().reordered);

    // Interleaved decode matches a plain (non-reorder) archive byte-for-byte,
    // i.e. the permutation fully restored the original spot interleaving.
    let mut plain = Vec::new();
    compress_multi(paired_readers(&r1, &r2), &mut plain, Params::default()).unwrap();
    let (mut expected, mut got) = (Vec::new(), Vec::new());
    decompress(&plain[..], &mut expected, 1).unwrap();
    decompress(&archive[..], &mut got, 1).unwrap();
    assert_eq!(got, expected, "grouped reorder must restore spot order");

    // Split decode reconstructs each mate file exactly.
    let (mut o1, mut o2) = (Vec::new(), Vec::new());
    {
        let mut outs: Vec<&mut Vec<u8>> = vec![&mut o1, &mut o2];
        decompress_split(&archive[..], &mut outs, 1).unwrap();
    }
    assert_eq!(o1, r1);
    assert_eq!(o2, r2);
}

#[test]
fn reorder_paired_is_thread_count_deterministic() {
    let r1 = dup_rich_mate(1, 50);
    let r2 = dup_rich_mate(2, 50);
    let mut archives = Vec::new();
    for threads in [1usize, 4] {
        let params = Params {
            reorder: true,
            threads,
            ..Params::default()
        };
        let mut archive = Vec::new();
        compress_multi(paired_readers(&r1, &r2), &mut archive, params).unwrap();
        archives.push(archive);
    }
    assert_eq!(
        archives[0], archives[1],
        "reorder output must not vary by threads"
    );
}

#[test]
fn reorder_interleaved_single_stream_splits() {
    // One already-interleaved stream (as `sracha get -Z` emits), reordered.
    let mut stream = Vec::new();
    for i in 0..20u32 {
        for mate in 1..=2u8 {
            let s = if (i + mate as u32).is_multiple_of(2) {
                "ACGTACGTAC"
            } else {
                "TTTTGGGGCC"
            };
            stream.extend_from_slice(format!("@spot.{i}/{mate}\n{s}\n+\nIIIIIIIIII\n").as_bytes());
        }
    }
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let mut archive = Vec::new();
    compress_interleaved(&stream[..], &mut archive, params, 2).unwrap();
    assert_eq!(peek(&archive[..]).unwrap().group_size, 2);
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, stream, "interleaved reorder must be byte-exact");
}

#[test]
fn empty_input() {
    let archive = compress_bytes(b"", Params::default());
    let mut fastq = Vec::new();
    let stats = decompress(&archive[..], &mut fastq, 1).unwrap();
    assert_eq!(stats.reads, 0);
    assert!(fastq.is_empty());
}

#[test]
fn bad_magic() {
    let err = decompress(&b"not an fqxv file at all"[..], &mut Vec::new(), 1);
    assert!(matches!(err, Err(Error::BadMagic)));
}

// --- v1 footer: index, determinism --------------------------------------

#[test]
fn block_ranges_cuts_on_reads_bytes_and_spots() {
    // 10 reads × 100 bp, one parse chunk.
    let mut fq = Vec::new();
    for i in 0..10 {
        fq.extend_from_slice(
            format!("@r{i}\n{}\n+\n{}\n", "A".repeat(100), "I".repeat(100)).as_bytes(),
        );
    }
    let chunks = vec![parse_chunk(&fq, 0, fq.len()).unwrap()];

    // Byte budget binds first: cut every 3 reads (300 B ≥ 250 B).
    assert_eq!(
        block_ranges(&chunks, 1000, 250, 1),
        vec![(0, 3), (3, 6), (6, 9), (9, 10)]
    );
    // Read budget binds first.
    assert_eq!(
        block_ranges(&chunks, 4, usize::MAX, 1),
        vec![(0, 4), (4, 8), (8, 10)]
    );
    // A tiny byte budget still only cuts on whole spots (g = 2).
    assert_eq!(
        block_ranges(&chunks, 1000, 1, 2),
        vec![(0, 2), (2, 4), (4, 6), (6, 8), (8, 10)]
    );
}

#[test]
fn plain_candidate_from_slices_matches_serialized() {
    // Variable-length reads and mixed headers (with/without description).
    let mut fq = Vec::new();
    for i in 0..37usize {
        let l = 1 + (i * 7) % 23;
        let hdr = if i % 3 == 0 {
            format!("r.{i}")
        } else {
            format!("r.{i} len={l}")
        };
        fq.extend_from_slice(
            format!(
                "@{hdr}\n{}\n+\n{}\n",
                &"ACGTN".repeat(8)[..l],
                "I".repeat(l)
            )
            .as_bytes(),
        );
    }
    let all = buffer_records(&fq[..]).unwrap();
    let serialized = serialize_block(&all);
    let pool = build_pool(2).unwrap();
    let (chunks, gstart, n) = parse_chunks(&serialized, 1, &pool).unwrap();
    assert_eq!(n, all.n_reads());
    let mut offs = vec![0usize];
    for &l in &all.lens {
        offs.push(offs.last().unwrap() + l as usize);
    }
    let parsed = BlockSource::Parsed {
        buf: &serialized,
        chunks: &chunks,
        gstart: &gstart,
    };
    let buffered = BlockSource::Buffered {
        all: &all,
        offs: &offs,
    };
    for (br, mb) in [(4usize, usize::MAX), (1000, 40), (5, 1000)] {
        let r1 = block_ranges(&chunks, br, mb, 1);
        let r2 = block_ranges_from_lens(all.lens.iter().copied(), br, mb, 1);
        assert_eq!(r1, r2);
        for &(gs, ge) in &r1 {
            let a = parsed.build(gs, ge).unwrap();
            let b = buffered.build(gs, ge).unwrap();
            assert_eq!(a.header_buf, b.header_buf);
            assert_eq!(a.header_ends, b.header_ends);
            assert_eq!(a.lens, b.lens);
            assert_eq!(a.seq, b.seq);
            assert_eq!(a.qual, b.qual);
        }
    }
    assert_eq!(
        resolve_platform_buf(None, &serialized),
        resolve_platform_block(None, &all)
    );
}

#[test]
fn archive_is_deterministic_across_threads() {
    let input = make_reads("y", 500);
    let mk = |threads| {
        compress_bytes(
            &input,
            Params {
                block_reads: 32,
                threads,
                ..Params::default()
            },
        )
    };
    // Byte-identical (header, blocks, and footer offsets) regardless of pool.
    assert_eq!(mk(1), mk(4));
}

/// The per-block sequence byte budget resolves per platform on auto (0), and an
/// explicit value is clamped to the hard cap. Pure-function test because the real
/// long-read constant is hundreds of MiB — far too big to exercise end-to-end.
#[test]
fn block_seq_budget_resolves_per_platform_and_clamps() {
    let auto = Params::default();
    assert_eq!(
        resolve_block_seq_bytes(&auto, Platform::Nanopore),
        LONGREAD_BLOCK_SEQ_BYTES,
        "auto + Nanopore takes the long-read budget"
    );
    for p in [
        Platform::Unknown,
        Platform::Illumina,
        Platform::PacBio,
        Platform::MgiBgi,
    ] {
        assert_eq!(
            resolve_block_seq_bytes(&auto, p),
            MAX_BLOCK_SEQ_BYTES,
            "auto keeps the full cap for {p:?}"
        );
    }
    let explicit = Params {
        block_seq_bytes: 4096,
        ..Params::default()
    };
    assert_eq!(
        resolve_block_seq_bytes(&explicit, Platform::Nanopore),
        4096,
        "an explicit budget wins over the platform default"
    );
    let pinned = Params {
        block_seq_bytes: usize::MAX,
        ..Params::default()
    };
    assert_eq!(
        resolve_block_seq_bytes(&pinned, Platform::Illumina),
        MAX_BLOCK_SEQ_BYTES,
        "an explicit budget is clamped to the hard cap"
    );
}

/// Quality chunking resolves per platform on auto (0): the long-read platforms
/// take the measured warm-clone operating point (K = 8, ONT's fixed 8 MiB
/// warmup vs HiFi's total/K), short-read platforms stay serial, and `1` (the
/// CLI's `--fast-level 9`) pins serial everywhere. Pure-function test for the same
/// reason as the block budget above — the coder's own eligibility floor is
/// 16 MiB of quality, far too big to exercise end-to-end here (the fqzcomp
/// crate pins the wire round-trips; real-data validation covers the composed
/// path).
#[test]
fn quality_chunking_resolves_per_platform_and_level_9_pins_serial() {
    use fqxv_fqzcomp::{ChunkVariant, ChunkWarmup};
    let auto = Params::default();
    let ont = super::compress::resolve_quality_chunking(&auto, Platform::Nanopore)
        .expect("Nanopore chunks by default");
    assert_eq!(ont.segments, LONGREAD_QUALITY_CHUNKS);
    assert_eq!(ont.warmup, ChunkWarmup::Bases(8 << 20));
    assert_eq!(ont.variant, ChunkVariant::WarmClone);
    let hifi = super::compress::resolve_quality_chunking(&auto, Platform::PacBio)
        .expect("PacBio chunks by default");
    assert_eq!(hifi.segments, LONGREAD_QUALITY_CHUNKS);
    assert_eq!(
        hifi.warmup,
        ChunkWarmup::TotalOverSegments,
        "HiFi takes the proportional warmup (CCS quality drifts)"
    );
    assert_eq!(hifi.variant, ChunkVariant::WarmClone);
    for p in [Platform::Unknown, Platform::Illumina, Platform::MgiBgi] {
        assert!(
            super::compress::resolve_quality_chunking(&auto, p).is_none(),
            "short-read/unknown platforms stay serial ({p:?})"
        );
    }
    // The CLI's default: Nanopore as on auto, PacBio serial.
    let nanopore_only = Params {
        quality_chunks_nanopore_only: true,
        ..Params::default()
    };
    let ont = super::compress::resolve_quality_chunking(&nanopore_only, Platform::Nanopore);
    assert_eq!(ont.map(|c| c.segments), Some(LONGREAD_QUALITY_CHUNKS));
    assert!(
        super::compress::resolve_quality_chunking(&nanopore_only, Platform::PacBio).is_none(),
        "the CLI's default must leave PacBio serial"
    );
    // Level 9 (quality_chunks = 1) pins the serial smallest layout everywhere.
    let pinned = Params {
        quality_chunks: 1,
        ..Params::default()
    };
    for p in [Platform::Nanopore, Platform::PacBio] {
        assert!(
            super::compress::resolve_quality_chunking(&pinned, p).is_none(),
            "quality_chunks = 1 must pin serial on {p:?}"
        );
    }
    // An explicit K applies on any platform, with the platform's warmup.
    let explicit = Params {
        quality_chunks: 4,
        ..Params::default()
    };
    let forced = super::compress::resolve_quality_chunking(&explicit, Platform::Illumina)
        .expect("an explicit K forces chunking");
    assert_eq!(forced.segments, 4);
    assert_eq!(forced.warmup, ChunkWarmup::Bases(8 << 20));
}

/// Deterministic synthetic "long reads": `n` reads of `len` pseudo-random ACGT
/// bases with full-range quality, long enough per read that the byte budget (not
/// the read count) is what cuts blocks — the long-read shape of issue #273.
fn make_long_reads(n: usize, len: usize) -> Vec<u8> {
    let mut s = 0x9E37_79B9u64;
    let mut step = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s
    };
    let mut fq = Vec::new();
    for i in 0..n {
        fq.extend_from_slice(format!("@lr.{i}\n").as_bytes());
        for _ in 0..len {
            fq.push(b"ACGT"[(step() & 3) as usize]);
        }
        fq.extend_from_slice(b"\n+\n");
        for _ in 0..len {
            fq.push(b'!' + (step() % 60) as u8);
        }
        fq.push(b'\n');
    }
    fq
}

/// `block_seq_bytes` governs long-read block granularity end-to-end: an explicit
/// small budget cuts many blocks where the pinned cap yields one, every variant
/// reconstructs identical FASTQ, and the cut stays byte-identical across thread
/// counts (the determinism invariant the platform-resolved budget must not break).
#[test]
fn long_read_block_seq_budget_cuts_blocks_and_roundtrips() {
    // 24 reads x 1 KiB: tiny by long-read standards, so drive the cut with an
    // explicit budget. Forced platform keeps the test off the content classifier.
    let input = make_long_reads(24, 1024);
    let mk = |block_seq_bytes: usize, threads: usize| {
        compress_bytes(
            &input,
            Params {
                platform: Some(Platform::Nanopore),
                block_seq_bytes,
                threads,
                ..Params::default()
            },
        )
    };

    let small = mk(4096, 1);
    let pinned = mk(usize::MAX, 1);
    let small_info = inspect(io::Cursor::new(&small)).expect("inspect small");
    let pinned_info = inspect(io::Cursor::new(&pinned)).expect("inspect pinned");
    assert_eq!(pinned_info.blocks, 1, "pinned budget keeps one block");
    assert_eq!(
        small_info.blocks, 6,
        "4 KiB budget cuts a block per 4 reads of 1 KiB"
    );

    // Both granularities reconstruct the identical FASTQ.
    let decode = |archive: &[u8]| {
        let mut fastq = Vec::new();
        decompress(archive, &mut fastq, 2).expect("decompress");
        fastq
    };
    assert_eq!(decode(&small), input);
    assert_eq!(decode(&pinned), input);

    // The budget-driven cut is thread-count invariant.
    assert_eq!(mk(4096, 1), mk(4096, 4));
}

#[test]
fn inspect_falls_back_without_trailer() {
    let archive = compress_bytes(SAMPLE, Params::default());
    // Drop the trailing "FQXF" magic so the footer can't be located — a
    // partial download loses the EOF trailer this way. inspect must fall back
    // to a forward scan and still report the intact blocks rather than error.
    let truncated = &archive[..archive.len() - 4];
    let info = inspect(io::Cursor::new(truncated)).expect("fallback scan");
    assert_eq!(info.reads, 2);
    assert_eq!(info.blocks, 1);
}

#[test]
fn ragged_lengths_roundtrip_multiblock() {
    // Mixed read lengths (10..=310 bp) exercise variable-length framing; a
    // small block target spreads them over several row groups.
    let mut input = Vec::new();
    for i in 0..30usize {
        let len = 10 + (i % 7) * 50;
        let seq: String = "ACGT".chars().cycle().take(len).collect();
        input.extend_from_slice(format!("@read.{i}\n{seq}\n+\n{}\n", "I".repeat(len)).as_bytes());
    }
    let params = Params {
        block_reads: 5,
        ..Params::default()
    };
    let archive = compress_bytes(&input, params);
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1).unwrap();
    assert_eq!(out, input, "ragged variable-length reads must round-trip");
}

#[test]
fn nanopore_wide_quality_roundtrip_deterministic() {
    // The nanopore profile: long, variable-length reads with N bases and the
    // full Sanger quality range (Phred 0..=93) — which previously tripped the
    // 64-symbol quality cap. A small block target spreads the long reads over
    // several row groups. Output must be byte-exact and identical regardless
    // of thread count.
    let mut input = Vec::new();
    let mut st = 0x9e37_79b9u32;
    for i in 0..12usize {
        let len = 800 + (i % 5) * 900; // 800..=4400 bp
        let mut seq = String::with_capacity(len);
        let mut qual = String::with_capacity(len);
        for _ in 0..len {
            st ^= st << 13;
            st ^= st >> 17;
            st ^= st << 5;
            let r = st % 20;
            seq.push(if r == 0 {
                'N'
            } else {
                b"ACGT"[(r % 4) as usize] as char
            });
            st ^= st << 13;
            st ^= st >> 17;
            st ^= st << 5;
            qual.push((b'!' + (st % 94) as u8) as char); // '!'..='~'
        }
        input.extend_from_slice(format!("@read.{i} ch={i}\n{seq}\n+\n{qual}\n").as_bytes());
    }
    let base = Params {
        block_reads: 4,
        ..Params::default()
    };
    let a1 = compress_bytes(
        &input,
        Params {
            threads: 1,
            ..base.clone()
        },
    );
    let a4 = compress_bytes(&input, Params { threads: 4, ..base });
    assert_eq!(
        a1, a4,
        "nanopore archive must be deterministic across threads"
    );
    let mut out = Vec::new();
    decompress(&a1[..], &mut out, 1).unwrap();
    assert_eq!(
        out, input,
        "wide-quality long reads must round-trip byte-exact"
    );
}

// --- integrity: CRC detection, recovery, truncation --------------------

/// Build a multi-block archive of `n` uniform reads (small block target).
fn multiblock_archive(n: usize, block_reads: usize) -> Vec<u8> {
    let input = make_reads("x", n);
    compress_bytes(
        &input,
        Params {
            block_reads,
            ..Params::default()
        },
    )
}

#[test]
fn verify_accepts_intact_archive() {
    let archive = multiblock_archive(40, 8);
    verify(io::Cursor::new(&archive), 1).expect("intact archive verifies");
}

#[test]
fn verify_rejects_payload_bit_flip() {
    let mut archive = multiblock_archive(40, 8);
    // Header(10) + [8 len][4 crc]; the first payload byte is at offset 22.
    archive[HEADER_LEN + FRAME_HEAD_LEN] ^= 0x01;
    let err = verify(io::Cursor::new(&archive), 1).unwrap_err();
    assert!(matches!(err, Error::Corrupt { .. }), "got {err:?}");
}

#[test]
fn parallel_whole_file_crc_matches_serial() {
    // Exceed CHUNK (1 MiB) and the batch size so several parallel batches run,
    // then confirm the combined result is byte-identical to a single-pass CRC.
    let data: Vec<u8> = (0..5_000_000u32)
        .map(|i| (i.wrapping_mul(2_654_435_761) >> 13) as u8)
        .collect();
    let got = verify_whole_file_crc(&mut io::Cursor::new(&data), data.len() as u64, 0).unwrap();
    assert_eq!(got, crc32c(&data), "full buffer");
    // A partial covered_len must hash only that prefix (not a chunk boundary).
    let partial = 3_000_001usize;
    let got = verify_whole_file_crc(&mut io::Cursor::new(&data), partial as u64, 0).unwrap();
    assert_eq!(got, crc32c(&data[..partial]), "partial prefix");
}

#[test]
fn verify_rejects_footer_bit_flip() {
    let mut archive = multiblock_archive(40, 8);
    // Flip a byte inside the footer body (just before the EOF trailer).
    let i = archive.len() - TRAILER_LEN - 1;
    archive[i] ^= 0x01;
    let err = verify(io::Cursor::new(&archive), 1).unwrap_err();
    assert!(matches!(err, Error::Corrupt { .. }), "got {err:?}");
}

#[test]
fn verify_roundtrip_accepts_intact_archive() {
    // Returns the decoded read count so a caller can cross-check what it wrote.
    let archive = multiblock_archive(40, 8);
    let reads = verify_roundtrip(io::Cursor::new(&archive), 1).expect("intact archive round-trips");
    assert_eq!(reads, 40);
}

#[test]
fn verify_roundtrip_honors_thread_budget() {
    // The `threads` argument must reach both the whole-file CRC and the decode —
    // the plumbing that makes a CLI `--verify` respect the command's `--threads`
    // instead of grabbing every core. Output is thread-count-independent (the
    // determinism invariant), so a 1-worker and a many-worker verify must agree.
    let archive = multiblock_archive(40, 8);
    let single = verify_roundtrip(io::Cursor::new(&archive), 1).expect("1-thread verify");
    let many = verify_roundtrip(io::Cursor::new(&archive), 8).expect("many-thread verify");
    assert_eq!(
        single, many,
        "verify read count must not depend on thread budget"
    );
    assert_eq!(single, 40);
}

#[test]
fn verify_roundtrip_counts_empty_archive() {
    // An empty input still writes a valid header/terminator/footer; verify must
    // handle the zero-read case without erroring.
    let archive = compress_bytes(b"", Params::default());
    let reads = verify_roundtrip(io::Cursor::new(&archive), 1).expect("empty archive round-trips");
    assert_eq!(reads, 0);
}

#[test]
fn verify_roundtrip_rejects_payload_bit_flip() {
    let mut archive = multiblock_archive(40, 8);
    archive[HEADER_LEN + FRAME_HEAD_LEN] ^= 0x01;
    let err = verify_roundtrip(io::Cursor::new(&archive), 1).unwrap_err();
    assert!(matches!(err, Error::Corrupt { .. }), "got {err:?}");
}

#[test]
fn verify_roundtrip_accepts_reorder_archive() {
    // The globally-clustered layout has no whole-file CRC; verify_roundtrip must
    // decode it (frame CRCs + output digest) and still report the read count.
    let input = dup_rich_input('q');
    let archive = compress_reorder_clustered(
        &input,
        Params {
            reorder: true,
            ..Params::default()
        },
    );
    assert_eq!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
        FLAG_GLOBAL_REORDER,
        "test archive must use the reorder layout"
    );
    let reads =
        verify_roundtrip(io::Cursor::new(&archive), 1).expect("intact reorder archive round-trips");
    assert_eq!(reads, 40);
}

#[test]
fn verify_roundtrip_rejects_reorder_corruption() {
    let input = dup_rich_input('q');
    let mut archive = Vec::new();
    compress(
        &input[..],
        &mut archive,
        Params {
            reorder: true,
            ..Params::default()
        },
    )
    .unwrap();
    // Flip a content byte in the trailing whole-output digest frame (the last
    // thing in this layout); its frame CRC must reject it. Deliberately not a
    // framing length prefix, which is a separate (allocation-guard) path.
    *archive.last_mut().unwrap() ^= 0xFF;
    assert!(
        verify_roundtrip(io::Cursor::new(&archive), 1).is_err(),
        "corrupt reorder archive must not round-trip"
    );
}

#[test]
fn verify_roundtrip_rejects_corrupt_reorder_read_count() {
    // Regression: a corrupt read-count prefix (the u64 immediately past the
    // header) must fail *gracefully* rather than abort the process on a
    // multi-terabyte allocation. The reorder decode's capacity hints used to be
    // infallible `Vec::with_capacity(n)`.
    let input = dup_rich_input('q');
    let mut archive = compress_reorder_clustered(
        &input,
        Params {
            reorder: true,
            ..Params::default()
        },
    );
    assert_eq!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
        FLAG_GLOBAL_REORDER
    );
    // The read count is a little-endian u64 at `HEADER_LEN`; set its top byte to
    // blow the value past any real dataset.
    archive[HEADER_LEN + 7] ^= 0xFF;
    let err = verify_roundtrip(io::Cursor::new(&archive), 1).unwrap_err();
    assert!(matches!(err, Error::Malformed(_)), "got {err:?}");
}

/// Write `bytes` to a fresh temp file and return an open handle plus its path.
/// The name is unique per process *and* per call so it is safe whether tests
/// run as separate processes (nextest) or as threads (`cargo test`).
fn temp_archive(bytes: &[u8]) -> (File, std::path::PathBuf) {
    use std::sync::atomic::{AtomicU64, Ordering};
    static SEQ: AtomicU64 = AtomicU64::new(0);
    let n = SEQ.fetch_add(1, Ordering::Relaxed);
    let path = std::env::temp_dir().join(format!("fqxv-quick-{}-{n}.fqxv", std::process::id()));
    std::fs::write(&path, bytes).unwrap();
    (File::open(&path).unwrap(), path)
}

#[test]
fn verify_quick_accepts_intact_archive() {
    let archive = multiblock_archive(40, 8);
    let (file, path) = temp_archive(&archive);
    let result = verify_quick(&file, 1);
    std::fs::remove_file(&path).ok();
    result.expect("intact archive passes quick verify");
}

#[test]
fn verify_quick_rejects_payload_bit_flip() {
    let mut archive = multiblock_archive(40, 8);
    archive[HEADER_LEN + FRAME_HEAD_LEN] ^= 0x01;
    let (file, path) = temp_archive(&archive);
    let err = verify_quick(&file, 1).unwrap_err();
    std::fs::remove_file(&path).ok();
    // The per-block check localizes the failure to the offending block.
    assert!(
        matches!(&err, Error::Corrupt { what } if what.starts_with("block")),
        "got {err:?}"
    );
}

#[test]
fn verify_quick_falls_back_for_reorder_layout() {
    // The globally-clustered layout has no per-block footer index, so quick
    // verify must transparently run the full decode-driven check.
    let input = dup_rich_input('q');
    let params = Params {
        reorder: true,
        ..Params::default()
    };
    let archive = compress_reorder_clustered(&input, params);
    // Header flags byte sits at offset 8 ([4]magic [2]ver [1]order [1]binning).
    assert_eq!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
        FLAG_GLOBAL_REORDER,
        "test archive must use the reorder layout to exercise the fallback"
    );
    let (file, path) = temp_archive(&archive);
    let result = verify_quick(&file, 1);
    std::fs::remove_file(&path).ok();
    result.expect("intact reorder archive passes quick verify via fallback");
}

#[test]
fn verify_report_intact_lists_passing_checks() {
    let archive = multiblock_archive(40, 8);
    let (file, path) = temp_archive(&archive);
    let report = verify_report(&file, false, 1).expect("readable archive");
    std::fs::remove_file(&path).ok();
    assert!(report.passed());
    assert!(report.failed_blocks.is_empty());
    let names: Vec<&str> = report.checks.iter().map(|c| c.name.as_str()).collect();
    assert_eq!(names, ["header", "footer", "block CRCs", "whole-file CRC"]);
    assert!(report.blocks_total >= 2, "expected several small blocks");
}

#[test]
fn verify_report_localizes_corrupt_block() {
    let archive = multiblock_archive(40, 8);
    let footer = footer_of(&archive);
    assert!(footer.groups.len() >= 3, "need multiple blocks to localize");
    // Corrupt the payload of the second block (index 1): its footer offset
    // points at the frame head ([4 marker][8 len][4 crc]), so the payload follows.
    let mut archive = archive;
    archive[footer.groups[1].0 as usize + FRAME_HEAD_LEN] ^= 0xFF;
    let (file, path) = temp_archive(&archive);
    let report = verify_report(&file, false, 1).expect("still structurally readable");
    std::fs::remove_file(&path).ok();

    assert!(!report.passed());
    assert_eq!(report.failed_blocks, vec![1]);
    let blocks = report
        .checks
        .iter()
        .find(|c| c.name == "block CRCs")
        .unwrap();
    assert!(!blocks.ok);
    assert!(
        blocks.detail.contains("failed: 1"),
        "detail: {}",
        blocks.detail
    );
}

#[test]
fn verify_report_quick_skips_whole_file_crc() {
    let archive = multiblock_archive(40, 8);
    let (file, path) = temp_archive(&archive);
    let report = verify_report(&file, true, 1).expect("readable archive");
    std::fs::remove_file(&path).ok();
    assert!(report.passed());
    // Quick mode stops at the per-block CRCs; no whole-file digest row.
    let names: Vec<&str> = report.checks.iter().map(|c| c.name.as_str()).collect();
    assert_eq!(names, ["header", "footer", "block CRCs"]);
}

#[test]
fn decompress_detects_block_corruption() {
    let mut archive = multiblock_archive(40, 8);
    archive[HEADER_LEN + FRAME_HEAD_LEN] ^= 0xFF;
    let mut out = Vec::new();
    let err = decompress(&archive[..], &mut out, 1).unwrap_err();
    assert!(matches!(err, Error::Corrupt { .. }), "got {err:?}");
}

#[test]
fn stream_digests_localize_and_pin_boundaries() {
    let d = |names: &[&[u8]], lens: &[u32], seq: &[u8], qual: &[u8]| {
        stream_digests(names.len(), names.iter().copied(), lens, seq, qual)
    };
    let base = d(&[b"r1", b"r2"], &[3, 3], b"ACGTTT", b"IIIFFF");

    // Localization: a change in one stream perturbs ONLY that stream's digest,
    // so a mismatch names the stream that regressed.
    let name_changed = d(&[b"r1", b"rX"], &[3, 3], b"ACGTTT", b"IIIFFF");
    assert_ne!(
        base.names, name_changed.names,
        "name change -> names digest"
    );
    assert_eq!(base.seq, name_changed.seq, "name change leaves seq digest");
    assert_eq!(
        base.qual, name_changed.qual,
        "name change leaves qual digest"
    );

    let seq_changed = d(&[b"r1", b"r2"], &[3, 3], b"ACGTTA", b"IIIFFF");
    assert_ne!(base.seq, seq_changed.seq, "seq change -> seq digest");
    assert_eq!(
        base.names, seq_changed.names,
        "seq change leaves names digest"
    );
    assert_eq!(base.qual, seq_changed.qual, "seq change leaves qual digest");

    let qual_changed = d(&[b"r1", b"r2"], &[3, 3], b"ACGTTT", b"IIIFF#");
    assert_ne!(base.qual, qual_changed.qual, "qual change -> qual digest");
    assert_eq!(
        base.names, qual_changed.names,
        "qual change leaves names digest"
    );
    assert_eq!(base.seq, qual_changed.seq, "qual change leaves seq digest");

    // Boundary pinning per stream: the same concatenated bytes split differently
    // between reads must not collide (a byte "sliding" across a read boundary is
    // exactly the silent-corruption shape the length folds catch).
    let a = d(&[b"AB", b"C"], &[1, 2], b"G", b"I");
    let b = d(&[b"A", b"BC"], &[2, 1], b"G", b"I");
    assert_ne!(a.names, b.names, "names boundary");
    let c = d(&[b"n"], &[1, 2], b"ACG", b"III");
    let e = d(&[b"n"], &[2, 1], b"ACG", b"III");
    assert_ne!(c.seq, e.seq, "seq boundary");
    assert_ne!(c.qual, e.qual, "qual boundary");
}

#[test]
fn decompress_detects_and_localizes_content_digest_mismatch() {
    // The failure mode CRC cannot see: frame CRC intact, but the decoded content
    // does not match a stored digest (a codec round-trip bug). Simulate by
    // flipping a byte inside one of the three per-stream digests and repairing the
    // frame CRC, so only the content-digest check can reject it — and the reported
    // stream must match the digest that was corrupted.
    for (digest_idx, stream) in [(0usize, "names"), (1, "sequence"), (2, "quality")] {
        let mut archive = multiblock_archive(20, 64); // block_reads > n => one block
        let payload_start = HEADER_LEN + FRAME_HEAD_LEN;
        archive[payload_start + digest_idx * DIGEST_LEN] ^= 0xFF; // that stream's digest
        let len_at = HEADER_LEN + BLOCK_MAGIC.len();
        let len = u64::from_le_bytes(archive[len_at..len_at + 8].try_into().unwrap()) as usize;
        let repaired = crc32c(&archive[payload_start..payload_start + len]);
        archive[len_at + 8..payload_start].copy_from_slice(&repaired.to_le_bytes());

        let mut out = Vec::new();
        let err = decompress(&archive[..], &mut out, 1).unwrap_err();
        let expected = format!("block {stream} digest");
        assert!(
            matches!(&err, Error::Corrupt { what } if *what == expected),
            "flipping the {stream} digest should report {expected:?}, got {err:?}"
        );
    }
}

#[test]
fn content_digest_accepts_lossy_binning_roundtrip() {
    // The encode-side digest is over the POST-binning quality, so a lossy
    // archive must decode without a false digest failure (guards the scoping:
    // the digest checks the round-trip, not the lossy transform).
    let input = make_reads("x", 30);
    let archive = compress_bytes(
        &input,
        Params {
            quality_binning: QualityBinning::Bin4,
            ..Params::default()
        },
    );
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, 1)
        .expect("lossy archive round-trips without a false content-digest failure");
}

#[test]
fn decompress_rejects_header_bit_flip() {
    // The header CRC catches a flipped field byte (here the lossy binning tag)
    // that would otherwise silently change how the archive is interpreted.
    let mut archive = multiblock_archive(20, 64);
    archive[HDR_OFF_BINNING] ^= 0x02; // quality-binning tag, inside the CRC'd header fields
    let mut out = Vec::new();
    let err = decompress(&archive[..], &mut out, 1).unwrap_err();
    assert!(
        matches!(&err, Error::Corrupt { what } if what == "header"),
        "got {err:?}"
    );
}

#[test]
fn reorder_header_is_crc_protected() {
    // The reorder layout previously left its header (incl. the lossy binning
    // tag and flags) covered by no checksum; the header CRC now covers it too.
    let input = dup_rich_input('q');
    let mut archive = compress_reorder_clustered(
        &input,
        Params {
            reorder: true,
            ..Params::default()
        },
    );
    assert_eq!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
        FLAG_GLOBAL_REORDER
    );
    archive[HDR_OFF_BINNING] ^= 0x02; // binning tag in the reorder layout's header
    let mut out = Vec::new();
    let err = decompress(&archive[..], &mut out, 1).unwrap_err();
    assert!(
        matches!(&err, Error::Corrupt { what } if what == "header"),
        "got {err:?}"
    );
}

#[test]
fn decompress_detects_reorder_output_digest_mismatch() {
    // Reorder analog of the per-block content-digest test: repair the trailing
    // digest frame's CRC after corrupting the stored digest, so only the
    // whole-output content check can reject the (otherwise valid) archive.
    let input = dup_rich_input('q');
    let mut archive = compress_reorder_clustered(
        &input,
        Params {
            reorder: true,
            ..Params::default()
        },
    );
    assert_eq!(
        archive[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER,
        FLAG_GLOBAL_REORDER
    );
    // Trailing frame is [4 len=8][4 crc][8 digest] at the very end (no footer).
    let len = archive.len();
    let dig_start = len - DIGEST_LEN;
    let crc_start = dig_start - CRC_LEN;
    archive[len - 1] ^= 0xFF; // flip a stored-digest byte
    let repaired = crc32c(&archive[dig_start..len]);
    archive[crc_start..dig_start].copy_from_slice(&repaired.to_le_bytes());
    let mut out = Vec::new();
    let err = decompress(&archive[..], &mut out, 1).unwrap_err();
    assert!(
        matches!(&err, Error::Corrupt { what } if what.contains("output digest")),
        "got {err:?}"
    );
}

#[test]
fn oversized_block_length_is_rejected_not_allocated() {
    let mut archive = multiblock_archive(40, 8);
    // Overwrite the first block's [8] length (past the marker) with a hostile
    // value; the reader must reject it up front instead of allocating exabytes.
    let len_at = HEADER_LEN + BLOCK_MAGIC.len();
    archive[len_at..len_at + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    let mut out = Vec::new();
    let err = decompress(&archive[..], &mut out, 1).unwrap_err();
    assert!(matches!(err, Error::Malformed(_)), "got {err:?}");
}

#[test]
fn recover_skips_corrupt_block_and_keeps_the_rest() {
    let mut archive = multiblock_archive(40, 8);
    let footer = footer_of(&archive);
    assert!(
        footer.groups.len() >= 3,
        "need several blocks for this test"
    );
    let (off1, rc1) = footer.groups[1];
    // Corrupt one byte in block 1's payload (past its frame head).
    archive[off1 as usize + FRAME_HEAD_LEN] ^= 0xFF;

    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(&archive), &mut out, 1).unwrap();
    assert_eq!(rec.blocks_skipped, 1);
    assert_eq!(rec.reads_lost, u64::from(rc1));
    assert_eq!(rec.stats.reads, footer.total_reads - u64::from(rc1));
    assert_eq!(
        rec.blocks_recovered,
        footer.groups.len() as u64 - 1,
        "every other block recovered"
    );
    // Output is valid FASTQ for the recovered reads (4 lines each).
    assert_eq!(
        out.iter().filter(|&&b| b == b'\n').count() as u64,
        rec.stats.reads * 4
    );
}

/// Footer-independent recovery: a lost tail (no footer) still recovers every
/// whole block via the sync-marker scan.
#[test]
fn recover_scans_when_footer_is_lost() {
    let full = multiblock_archive(40, 8);
    let footer = footer_of(&full);
    assert!(footer.groups.len() >= 3, "need several blocks");
    // Drop the footer + trailer at the terminator boundary — a truncated tail.
    let n = full.len();
    let footer_offset =
        u64::from_le_bytes(full[n - TRAILER_LEN..n - 4].try_into().unwrap()) as usize;
    let truncated = full[..footer_offset - (BLOCK_MAGIC.len() + 8)].to_vec();

    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(&truncated), &mut out, 1).unwrap();
    assert_eq!(rec.blocks_recovered, footer.groups.len() as u64);
    assert_eq!(rec.stats.reads, footer.total_reads);
    assert!(rec.footer_lost);
    let mut full_out = Vec::new();
    decompress(&full[..], &mut full_out, 1).unwrap();
    assert_eq!(out, full_out, "scan recovery yields the same reads");

    let whole = decompress_recover(io::Cursor::new(&full), io::sink(), 1).unwrap();
    assert!(!whole.footer_lost);
}

/// As [`shared_damage_tests`] has it for the other layout: markers that each claim the
/// rest of the file are not checked forever (#471). What came before them is written.
#[test]
fn a_scan_through_false_markers_is_given_up_on() {
    const MARKERS: usize = 1 << 19;
    let full = multiblock_archive(40, 8);
    let mut archive = full[..footer_of(&full).start as usize].to_vec();
    for left in (0..MARKERS as u64).rev() {
        archive.extend_from_slice(&BLOCK_MAGIC);
        archive.extend_from_slice(&(16 * left).to_le_bytes());
        archive.extend_from_slice(&[1; 4]);
    }
    let mut out = Vec::new();
    let r = decompress_recover(io::Cursor::new(&archive), &mut out, 1);
    assert!(matches!(r, Err(Error::Malformed(_))), "{r:?}");
    let mut whole = Vec::new();
    decompress(&full[..], &mut whole, 1).unwrap();
    assert!(out == whole);
}

/// `archive` with the row groups of its footer changed.
fn with_groups(archive: &[u8], change: impl FnOnce(&mut Footer)) -> Vec<u8> {
    let mut footer = footer_of(archive);
    change(&mut footer);
    let mut out = archive[..footer.start as usize].to_vec();
    let body = footer.body_bytes();
    out.extend_from_slice(&body);
    out.extend_from_slice(&crc32c(&body).to_le_bytes());
    out.extend_from_slice(&archive[archive.len() - TRAILER_LEN..]);
    out
}

/// A footer that names one block many times had recovery decode it as often (#471). Such
/// a footer is damaged, and each block is then found once by its marker.
#[test]
fn a_block_named_twice_by_the_footer_is_recovered_once() {
    let archive = multiblock_archive(40, 8);
    let same = with_groups(&archive, |_| ());
    assert!(same == archive);
    let forged = with_groups(&archive, |f| {
        f.groups = vec![f.groups[0]; 1000];
        f.stream_locs = vec![f.stream_locs[0]; 1000];
    });
    assert!(Index::read(io::Cursor::new(&forged)).is_err());
    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(&forged), &mut out, 1).unwrap();
    assert!(rec.footer_lost);
    let mut whole = Vec::new();
    decompress(&archive[..], &mut whole, 1).unwrap();
    assert!(out == whole);
}

/// Nor may blocks overlap, which would have the same bytes read for each (#471).
#[test]
fn a_block_may_not_reach_into_the_next() {
    let mut archive = multiblock_archive(40, 8);
    let footer = footer_of(&archive);
    let (start, next) = footer.block_bounds(0);
    let (_, end) = footer.block_bounds(1);
    let read = |a: &[u8]| read_listed_block(&mut io::Cursor::new(a), &footer, 0);
    assert!(read(&archive).is_ok());
    assert_eq!(next, footer.groups[1].0);
    // Its payload is all of the second block too, under a checksum that holds.
    let body = start as usize + FRAME_HEAD_LEN;
    let crc = crc32c(&archive[body..end as usize]);
    let len = end - body as u64;
    archive[body - 12..body - 4].copy_from_slice(&len.to_le_bytes());
    archive[body - 4..body].copy_from_slice(&crc.to_le_bytes());
    assert!(matches!(read(&archive), Err(Error::Truncated)));
}

/// `inspect` reports what is left of an archive that was cut short, and says so.
#[test]
fn inspect_tells_a_cut_archive_from_a_whole_one() {
    let plain = multiblock_archive(40, 8);
    let params = Params {
        reorder: true,
        ..Default::default()
    };
    let reordered = compress_reorder_clustered(&dup_rich_input('q'), params);
    assert_ne!(reordered[HDR_OFF_FLAGS] & FLAG_GLOBAL_REORDER, 0);
    for archive in [plain, reordered] {
        let whole = inspect(io::Cursor::new(&archive)).unwrap();
        assert!(!whole.incomplete);
        // One byte is within the footer, or the digest.
        let cut = &archive[..archive.len() - 1];
        assert!(inspect(io::Cursor::new(cut)).unwrap().incomplete);
    }
}

/// Footer lost AND a middle block corrupt: the scan resynchronizes to the next
/// marker, skipping the bad block and recovering the rest — where streaming
/// `decompress` would stop at the bad block and lose everything after it.
#[test]
fn recover_scans_past_a_corrupt_block_without_footer() {
    let full = multiblock_archive(40, 8);
    let footer = footer_of(&full);
    assert!(footer.groups.len() >= 3, "need several blocks");
    let n = full.len();
    let footer_offset =
        u64::from_le_bytes(full[n - TRAILER_LEN..n - 4].try_into().unwrap()) as usize;
    let mut archive = full[..footer_offset - (BLOCK_MAGIC.len() + 8)].to_vec();
    // Corrupt a payload byte of the middle block (its marker stays intact).
    let (off1, rc1) = footer.groups[1];
    archive[off1 as usize + FRAME_HEAD_LEN] ^= 0xFF;

    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(&archive), &mut out, 1).unwrap();
    assert_eq!(
        rec.blocks_recovered,
        footer.groups.len() as u64 - 1,
        "every block but the corrupt one recovered"
    );
    assert_eq!(rec.stats.reads, footer.total_reads - u64::from(rc1));
    assert_eq!(
        out.iter().filter(|&&b| b == b'\n').count() as u64,
        rec.stats.reads * 4
    );
}

/// Where each block of `archive` lies.
fn block_spans(archive: &[u8]) -> Vec<std::ops::Range<usize>> {
    let span = |&(off, _): &(u64, u32)| {
        let at = off as usize;
        let len = u64::from_le_bytes(archive[at + 4..at + 12].try_into().unwrap());
        at..at + FRAME_HEAD_LEN + len as usize
    };
    footer_of(archive).groups.iter().map(span).collect()
}

/// An archive of several blocks in each layout that ends in a footer, and what opens
/// it.
fn footed_archives() -> Vec<(&'static str, Vec<u8>, DecodeOptions)> {
    let input = make_reads("x", 40);
    let small = Params {
        block_reads: 8,
        ..Params::default()
    };
    let shared = compress_bytes(
        &super::shared_tests::files(1, 2000, 1)[0],
        super::shared_tests::params(),
    );
    assert!(footer_of(&shared).frames.is_some());
    let longreads = dealt_longreads(30);
    vec![
        ("plain", compress_bytes(&input, small.clone()), 1.into()),
        ("shared", shared, 1.into()),
        ("grouped", grouped_archive(&longreads), 1.into()),
        (
            "encrypted",
            compress_encrypted(&input, SEALED, small),
            decode_opts(1, SEALED),
        ),
        (
            "encrypted grouped",
            sealed_grouped_archive(&longreads, sealed_params(2)),
            decode_opts(1, SEALED),
        ),
    ]
}

/// Every way of streaming an archive refuses `damaged`.
fn refused_by_every_decoder(damaged: &[u8], opts: &DecodeOptions, what: &str) {
    for stored_order in [false, true] {
        let opts = DecodeOptions {
            stored_order,
            ..opts.clone()
        };
        let r = decompress(damaged, io::sink(), opts.clone());
        assert!(r.is_err(), "{what}: decompress: {r:?}");
        let r = decompress_split(damaged, &mut [io::sink()], opts.clone());
        assert!(r.is_err(), "{what}: split: {r:?}");
        let r = content_stats(damaged, opts.clone());
        assert!(r.is_err(), "{what}: stats: {r:?}");
        for sel in [StreamSelection::ALL, StreamSelection::NAMES_ONLY] {
            let r = decompress_records_select(damaged, opts.clone(), sel, |_| ());
            assert!(r.is_err(), "{what}: records: {r:?}");
            let r = decompress_records_par_select(
                damaged,
                opts.clone(),
                sel,
                || (),
                |(), _, _| Ok(()),
                |(), ()| (),
            );
            assert!(r.is_err(), "{what}: parallel records: {r:?}");
        }
    }
}

#[test]
fn stream_rejects_removed_block() {
    for (what, archive, opts) in footed_archives() {
        decompress(&archive[..], io::sink(), opts.clone()).expect(what);
        let blocks = block_spans(&archive);
        assert!(blocks.len() >= 2, "{what}: needs several blocks");
        for span in [blocks[0].clone(), blocks[blocks.len() - 1].clone()] {
            let mut damaged = archive.clone();
            damaged.drain(span);
            refused_by_every_decoder(&damaged, &opts, what);
        }
    }
}

#[test]
fn stream_rejects_repeated_block() {
    for (what, archive, opts) in footed_archives() {
        let first = block_spans(&archive)[0].clone();
        let mut damaged = archive[..first.end].to_vec();
        damaged.extend_from_slice(&archive[first.clone()]);
        damaged.extend_from_slice(&archive[first.end..]);
        refused_by_every_decoder(&damaged, &opts, what);
    }
}

#[test]
fn stream_rejects_missing_terminator() {
    for (what, archive, opts) in footed_archives() {
        let blocks = block_spans(&archive);
        let (first, last) = (&blocks[0], &blocks[blocks.len() - 1]);
        let footer = footer_of(&archive).start as usize;
        // Before the first block, between blocks, within a marker, before the
        // terminator, before the footer and within the trailer.
        for cut in [
            first.start,
            first.end,
            first.end + 2,
            last.end,
            footer,
            archive.len() - 1,
        ] {
            refused_by_every_decoder(&archive[..cut], &opts, &format!("{what} cut at {cut}"));
        }
    }
    let full = multiblock_archive(40, 8);
    let cut = &full[..block_spans(&full)[1].end];
    let r = decompress(cut, io::sink(), 1);
    assert!(matches!(r, Err(Error::Truncated)), "{r:?}");
}

/// The counts of a footer that is sound in itself are held against the blocks.
#[test]
fn stream_rejects_a_footer_with_other_counts() {
    let archive = multiblock_archive(40, 8);
    for forged in [
        with_groups(&archive, |f| f.total_reads += 1),
        with_groups(&archive, |f| f.groups[1].1 += 1),
    ] {
        let r = decompress(&forged[..], io::sink(), 1);
        assert!(matches!(r, Err(Error::Malformed(_))), "{r:?}");
    }
}

/// Trailing blocks cut off and the footer rewritten to match: only the tag tells.
#[test]
fn decompress_checks_footer_tag() {
    let archive = compress_encrypted(
        &make_reads("x", 40),
        SEALED,
        Params {
            block_reads: 8,
            ..Params::default()
        },
    );
    let mut footer = footer_of(&archive);
    let dropped = block_spans(&archive).pop().unwrap();
    let mut forged = archive[..dropped.start].to_vec();
    forged.extend_from_slice(&BLOCK_MAGIC);
    forged.extend_from_slice(&0u64.to_le_bytes());
    let offset = forged.len() as u64;
    let (_, reads) = footer.groups.pop().unwrap();
    footer.stream_locs.pop();
    footer.total_reads -= u64::from(reads);
    let mut body = footer.body_bytes();
    body.extend_from_slice(&footer.footer_tag.unwrap());
    forged.extend_from_slice(&body);
    forged.extend_from_slice(&crc32c(&body).to_le_bytes());
    forged.extend_from_slice(&offset.to_le_bytes());
    forged.extend_from_slice(&FOOTER_MAGIC);

    let r = decompress(&forged[..], io::sink(), decode_opts(1, SEALED));
    assert!(matches!(r, Err(Error::Crypt(_))), "{r:?}");
}

#[test]
fn reorder_archive_detects_frame_corruption() {
    let input = make_reads("y", 200);
    let mut archive = Vec::new();
    compress(
        &input[..],
        &mut archive,
        Params {
            reorder: true,
            keep_order: true,
            rescue: false,
            block_reads: 64,
            ..Params::default()
        },
    )
    .unwrap();
    // Flip a byte well past the header, inside a framed payload. The frame
    // CRC (or a downstream consistency check) must catch it — never a silent
    // wrong decode.
    let mid = archive.len() / 2;
    archive[mid] ^= 0xFF;
    assert!(verify(io::Cursor::new(&archive), 1).is_err());
}

// --- random access: per-stream column projection (Gap 1 + Gap 3) -------------

/// One record's `(header, sequence, quality)` bytes.
type Record = (Vec<u8>, Vec<u8>, Vec<u8>);
/// A per-read column of byte slices (names, sequences, or qualities).
type Column = Vec<Vec<u8>>;

/// FASTQ with per-read varied names, sequence lengths, and quality, plus the
/// matching [`Record`] triples for checking a projection reconstructs exactly
/// what was stored.
fn varied_records(n: usize) -> (Vec<u8>, Vec<Record>) {
    let bases = *b"ACGT";
    let mut bytes = Vec::new();
    let mut recs = Vec::with_capacity(n);
    for i in 0..n {
        let len = 20 + (i % 30);
        let seq: Vec<u8> = (0..len).map(|j| bases[(i + j) % 4]).collect();
        let qual: Vec<u8> = (0..len).map(|j| b'!' + ((i + j) % 40) as u8).collect();
        let header = format!("read.{i} sample:{i}").into_bytes();
        bytes.push(b'@');
        bytes.extend_from_slice(&header);
        bytes.push(b'\n');
        bytes.extend_from_slice(&seq);
        bytes.extend_from_slice(b"\n+\n");
        bytes.extend_from_slice(&qual);
        bytes.push(b'\n');
        recs.push((header, seq, qual));
    }
    (bytes, recs)
}

/// Slice a group's concatenated stream buffer back into per-read pieces.
fn split_by_lens(buf: &[u8], lens: &[u32]) -> Vec<Vec<u8>> {
    let mut out = Vec::with_capacity(lens.len());
    let mut off = 0usize;
    for &l in lens {
        out.push(buf[off..off + l as usize].to_vec());
        off += l as usize;
    }
    out
}

/// The footer's per-stream index lets each column be fetched and decoded in
/// isolation, and every projected stream reconstructs exactly what was stored.
#[test]
fn index_projects_every_stream_and_roundtrips() {
    let (input, recs) = varied_records(130);
    // Small groups so the index has several rows to project across.
    let archive = compress_bytes(
        &input,
        Params {
            block_reads: 16,
            ..Params::default()
        },
    );
    let index = Index::read(io::Cursor::new(&archive)).unwrap();
    assert_eq!(index.total_reads(), recs.len() as u64);
    assert!(index.groups().len() >= 4, "expected several row groups");

    let (mut names, mut seqs, mut quals): (Column, Column, Column) =
        (Vec::new(), Vec::new(), Vec::new());
    for g in 0..index.groups().len() {
        // Names.
        let r = &index.byte_ranges(&[g], Stream::Names).unwrap()[0];
        let coded = &archive[r.start as usize..r.end as usize];
        index.verify_stream(g, Stream::Names, coded).unwrap();
        names.extend(decode_names(coded).unwrap());
        // Sequence.
        let r = &index.byte_ranges(&[g], Stream::Sequence).unwrap()[0];
        let coded = &archive[r.start as usize..r.end as usize];
        index.verify_stream(g, Stream::Sequence, coded).unwrap();
        let (lens, seq) = decode_sequence(coded).unwrap();
        seqs.extend(split_by_lens(&seq, &lens));
        // Quality.
        let r = &index.byte_ranges(&[g], Stream::Quality).unwrap()[0];
        let coded = &archive[r.start as usize..r.end as usize];
        index.verify_stream(g, Stream::Quality, coded).unwrap();
        let (lens, qual) = decode_quality(coded).unwrap();
        quals.extend(split_by_lens(&qual, &lens));
    }

    let exp_names: Vec<Vec<u8>> = recs.iter().map(|(h, _, _)| h.clone()).collect();
    let exp_seqs: Vec<Vec<u8>> = recs.iter().map(|(_, s, _)| s.clone()).collect();
    let exp_quals: Vec<Vec<u8>> = recs.iter().map(|(_, _, q)| q.clone()).collect();
    assert_eq!(names, exp_names, "projected names");
    assert_eq!(seqs, exp_seqs, "projected sequences");
    assert_eq!(quals, exp_quals, "projected qualities");
}

/// A whole fetched block payload decodes via the public IO-free entry point.
#[test]
fn index_decodes_a_whole_fetched_block() {
    let (input, recs) = varied_records(40);
    let archive = compress_bytes(
        &input,
        Params {
            block_reads: 16,
            ..Params::default()
        },
    );
    let index = Index::read(io::Cursor::new(&archive)).unwrap();
    let g = &index.groups()[0];
    // Fetch the block frame at its offset, check the frame CRC, decode the payload.
    let payload = read_block(&mut io::Cursor::new(&archive[g.block_offset as usize..]), 0)
        .unwrap()
        .unwrap();
    let block = decode_block_contents(&payload).unwrap();
    assert_eq!(block.names.len(), g.read_count as usize);
    assert_eq!(block.names[0], recs[0].0, "first read name");
    let first_len = block.lengths[0] as usize;
    assert_eq!(
        &block.sequence[..first_len],
        &recs[0].1[..],
        "first read seq"
    );
}

/// #142 F4: a block frame claiming the maximum payload but truncated must error
/// as `Truncated` after reading only the bytes present — not zero-fill the full
/// 2 GB claim before the short read is discovered.
#[test]
fn read_block_truncated_body_does_not_alloc_the_claim() {
    let mut frame = Vec::new();
    frame.extend_from_slice(&BLOCK_MAGIC);
    frame.extend_from_slice(&MAX_BLOCK_PAYLOAD.to_le_bytes()); // len = the cap
    frame.extend_from_slice(&0u32.to_le_bytes()); // crc
    frame.extend_from_slice(b"short"); // body far below the claim
    assert!(matches!(
        read_block(&mut io::Cursor::new(&frame), 0),
        Err(Error::Truncated)
    ));
}

/// A frame length past `MAX_BLOCK_PAYLOAD` is rejected outright.
#[test]
fn read_block_rejects_over_cap_length() {
    let mut frame = Vec::new();
    frame.extend_from_slice(&BLOCK_MAGIC);
    frame.extend_from_slice(&(MAX_BLOCK_PAYLOAD + 1).to_le_bytes());
    frame.extend_from_slice(&0u32.to_le_bytes());
    assert!(matches!(
        read_block(&mut io::Cursor::new(&frame), 0),
        Err(Error::Malformed(_))
    ));
}

/// A bit flipped in a projected stream is caught by the index's per-stream CRC —
/// the guarantee the joint block content digest can't provide on a column fetch.
#[test]
fn index_stream_crc_detects_corruption() {
    let (input, _) = varied_records(40);
    let archive = compress_bytes(
        &input,
        Params {
            block_reads: 16,
            ..Params::default()
        },
    );
    let index = Index::read(io::Cursor::new(&archive)).unwrap();
    let r = &index.byte_ranges(&[0], Stream::Sequence).unwrap()[0];
    let mut coded = archive[r.start as usize..r.end as usize].to_vec();
    coded[0] ^= 0xFF;
    let err = index
        .verify_stream(0, Stream::Sequence, &coded)
        .unwrap_err();
    assert!(matches!(err, Error::Corrupt { .. }), "got {err:?}");
}

/// `from_suffix` parses the index out of a fetched tail, and asks for a longer
/// tail (with the exact length) when the first fetch was too short.
#[test]
fn index_from_suffix_handles_short_and_full_tails() {
    let (input, recs) = varied_records(200);
    let archive = compress_bytes(
        &input,
        Params {
            block_reads: 16,
            ..Params::default()
        },
    );
    let file_len = archive.len() as u64;
    let full = Index::read(io::Cursor::new(&archive)).unwrap();

    // The whole file as a suffix parses to the same index.
    match Index::from_suffix(&archive, file_len).unwrap() {
        SuffixParse::Parsed(idx) => {
            assert_eq!(idx.total_reads(), recs.len() as u64);
            assert_eq!(idx.groups().len(), full.groups().len());
            assert_eq!(idx.whole_file_crc(), full.whole_file_crc());
        }
        SuffixParse::NeedAtLeast(_) => panic!("full file should parse"),
    }

    // A tiny tail can't reach the footer; it reports the exact length to refetch,
    // and that refetch then parses.
    let tiny = 16usize.min(archive.len());
    let need = match Index::from_suffix(&archive[archive.len() - tiny..], file_len).unwrap() {
        SuffixParse::NeedAtLeast(n) => n,
        SuffixParse::Parsed(_) => panic!("tiny tail should be insufficient"),
    };
    assert!(need as usize > tiny && need <= file_len);
    let refetched = &archive[archive.len() - need as usize..];
    match Index::from_suffix(refetched, file_len).unwrap() {
        SuffixParse::Parsed(idx) => {
            assert_eq!(idx.groups().len(), full.groups().len());
        }
        SuffixParse::NeedAtLeast(_) => panic!("exact refetch should parse"),
    }
}

/// The per-stream sizes `inspect` reports equal the sum of the index's per-stream
/// lengths — the same footer data, read two ways.
#[test]
fn index_stream_sizes_match_inspect() {
    let (input, _) = varied_records(90);
    let archive = compress_bytes(
        &input,
        Params {
            block_reads: 16,
            ..Params::default()
        },
    );
    let index = Index::read(io::Cursor::new(&archive)).unwrap();
    let sum = |s: Stream| -> u64 {
        index
            .groups()
            .iter()
            .map(|g| {
                let r = g.stream_range(s);
                r.end - r.start
            })
            .sum()
    };
    let info = inspect(io::Cursor::new(&archive)).unwrap();
    assert_eq!(info.names_bytes, sum(Stream::Names));
    assert_eq!(info.seq_bytes, sum(Stream::Sequence));
    assert_eq!(info.qual_bytes, sum(Stream::Quality));
}

/// The footer-less reorder layout has no row-group index, so `Index::read`
/// rejects it rather than pretending random access is possible.
#[test]
fn index_rejects_reorder_layout() {
    let input = make_reads("z", 200);
    let mut archive = Vec::new();
    compress(
        &input[..],
        &mut archive,
        Params {
            reorder: true,
            keep_order: true,
            rescue: false,
            block_reads: 64,
            ..Params::default()
        },
    )
    .unwrap();
    let err = Index::read(io::Cursor::new(&archive)).unwrap_err();
    assert!(matches!(err, Error::Malformed(_)), "got {err:?}");
}

// ---------------------------------------------------------------------------
// Forward-compatibility guards.
//
// The header's declared extension points — the feature word, the critical bit on
// an extension tag, and the per-stream method byte — all refuse an archive they
// can't fully honor. These three tests cover the parts of the layout that are
// *not* declared extension points, where a structural convention lives in a
// constant rather than on disk. Each one used to accept a future writer's archive
// and get it wrong; the guards make them fail closed instead. See the evolution
// policy in `docs/design/container.md`.
// ---------------------------------------------------------------------------

/// A payload carrying a fourth stream decoded its first three and dropped the rest
/// in silence — and the content digests, which cover only the streams that were
/// read, still matched, so the archive looked perfectly healthy. Refuse instead.
#[test]
fn block_payload_with_trailing_bytes_is_refused() {
    // 3 digests, n_reads, then three empty length-prefixed streams. The guard sits
    // ahead of any codec call, so the stream contents are irrelevant here.
    let mut payload = vec![0u8; 24];
    payload.extend_from_slice(&0u32.to_le_bytes()); // n_reads
    for _ in 0..3 {
        payload.extend_from_slice(&0u32.to_le_bytes());
    }
    let clean = block::decode_block_parts(&payload, Shared::default());
    assert!(
        !matches!(&clean, Err(Error::Malformed(m)) if m.contains("trailing bytes")),
        "a well-formed three-stream payload must not trip the guard: {clean:?}"
    );

    for tail in [
        // A fourth length-prefixed stream, i.e. what a future minor would add.
        vec![4, 0, 0, 0, b'a', b'b', b'c', b'd'],
        // Unframed trailing bytes.
        vec![0xde, 0xad],
    ] {
        let mut forged = payload.clone();
        forged.extend_from_slice(&tail);
        let err = block::decode_block_parts(&forged, Shared::default()).unwrap_err();
        assert!(
            matches!(&err, Error::Malformed(m) if m.contains("trailing bytes")),
            "expected the trailing-bytes guard, got {err:?}"
        );
    }
}

/// The footer's per-group record size is a constant carried nowhere on disk, so a
/// footer written at a different stride used to CRC-check fine and then be walked
/// wrong — `info` reported a 1,000-read archive as 46,048 reads. Require the body
/// length to match the group count exactly.
#[test]
fn footer_size_must_match_its_group_count() {
    /// Build a footer body for one row group, optionally at a wrong stride or with
    /// a trailing field, sealing both CRCs the way a real writer would.
    fn body(extra_per_group: usize, tail: &[u8]) -> Vec<u8> {
        let off = HEADER_LEN as u64;
        let mut b = 1u32.to_le_bytes().to_vec(); // n_groups
        b.extend_from_slice(&off.to_le_bytes());
        b.extend_from_slice(&1u32.to_le_bytes()); // read_count
        for _ in 0..3 + extra_per_group {
            b.extend_from_slice(&off.to_le_bytes()); // stream offset
            b.extend_from_slice(&0u32.to_le_bytes()); // len
            b.extend_from_slice(&0u32.to_le_bytes()); // crc
        }
        b.extend_from_slice(&1u64.to_le_bytes()); // total_reads
        b.extend_from_slice(tail);
        b.extend_from_slice(&0u32.to_le_bytes()); // whole_file_crc
        let crc = crc32c(&b);
        b.extend_from_slice(&crc.to_le_bytes());
        b
    }

    // The footer offset must sit past the single group's block for the range
    // checks to pass; anything beyond HEADER_LEN does.
    let footer_offset = HEADER_LEN as u64 + 4096;
    let ok = format::parse_footer_body(&body(0, &[]), footer_offset, false);
    assert!(ok.is_ok(), "a well-formed footer must still parse: {ok:?}");

    for (what, forged) in [
        ("a fourth per-group stream triple", body(1, &[])),
        (
            "a new field appended to the body",
            body(0, &1u64.to_le_bytes()),
        ),
    ] {
        let err = format::parse_footer_body(&forged, footer_offset, false).unwrap_err();
        assert!(
            matches!(&err, Error::Malformed(m) if m.contains("row-group count")),
            "expected the footer-size guard for {what}, got {err:?}"
        );
    }
}

/// Every flag bit changes how the archive is read, so an unknown one means the
/// writer intended something this reader will not do. The two free bits used to be
/// ignored silently, decoding the archive under the old interpretation.
#[test]
fn unknown_header_flag_bits_are_refused() {
    let build = |flags: u8| {
        let mut out = Vec::new();
        format::write_header_prefix(
            &mut out,
            &format::HeaderPrefix {
                seq_order: 3,
                binning: 0,
                flags,
                group_size: 1,
                platform: Platform::Illumina,
                required_features: 0,
            },
            &[],
        )
        .unwrap();
        out
    };
    for bit in [0x40u8, 0x80] {
        let buf = build(format::FLAG_PLUS_NORMALIZED | bit);
        let err = format::read_header(&mut io::Cursor::new(&buf)).unwrap_err();
        assert!(
            matches!(err, Error::UnsupportedFlags(b) if b == bit),
            "flag bit {bit:#x}: expected UnsupportedFlags, got {err:?}"
        );
    }
    // Every bit we do know must still be accepted, or the mask is wrong.
    let buf = build(format::KNOWN_FLAGS);
    let h = format::read_header(&mut io::Cursor::new(&buf)).expect("KNOWN_FLAGS must parse");
    assert_eq!(h.flags, format::KNOWN_FLAGS);
}

// --- encryption -----------------------------------------------------------

fn encrypt_params(passphrase: &[u8]) -> EncryptSpec {
    EncryptSpec {
        passphrase: passphrase.to_vec(),
        // The CLI tests derive keys at the full cost, which is 64 MiB a call.
        kdf: fqxv_crypt::KdfParams {
            m_cost_kib: 8,
            t_cost: 1,
            p_cost: 1,
        },
    }
}

fn compress_encrypted(input: &[u8], passphrase: &[u8], params: Params) -> Vec<u8> {
    compress_bytes(
        input,
        Params {
            encrypt: Some(encrypt_params(passphrase)),
            ..params
        },
    )
}

/// Blocks without a shared reference (as `--fast` writes) decode their streams side
/// by side; the text is the same whatever the thread count.
#[test]
fn per_block_decode_is_thread_count_invariant() {
    let mut input = Vec::new();
    for i in 0..400usize {
        let seq: String = (0..50 + i % 7)
            .map(|j| ['A', 'C', 'G', 'T', 'N'][(i * 7 + j * j) % 5])
            .collect();
        let qual: String = (0..seq.len())
            .map(|j| char::from(b'!' + ((i + j) % 40) as u8))
            .collect();
        input.extend_from_slice(format!("@r.{i}\n{seq}\n+\n{qual}\n").as_bytes());
    }
    let archive = compress_bytes(
        &input,
        Params {
            block_reads: 16,
            ..Params::default()
        },
    );
    for threads in [1, 2, 8] {
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, threads).unwrap();
        assert_eq!(out, input, "threads={threads}");
    }
}

fn decode_opts(threads: usize, passphrase: &[u8]) -> DecodeOptions {
    DecodeOptions {
        threads,
        password: Some(passphrase.to_vec()),
        ..DecodeOptions::default()
    }
}

/// An encrypted archive round-trips to the exact same FASTQ a plain archive of
/// the same input would produce, and its header actually advertises encryption
/// (`feature::ENCRYPTED` set, `inspect`/`peek` report it without a password).
#[test]
fn encrypted_archive_roundtrips() {
    let passphrase = b"correct horse battery staple";
    let archive = compress_encrypted(SAMPLE, passphrase, Params::default());

    let header = format::read_header(&mut io::Cursor::new(&archive)).unwrap();
    assert_ne!(header.required_features & crate::feature::ENCRYPTED, 0);
    assert!(header.encryption.is_some());

    let info = peek(io::Cursor::new(&archive)).unwrap();
    assert!(info.encrypted);

    let mut out = Vec::new();
    decompress(
        io::Cursor::new(&archive),
        &mut out,
        decode_opts(1, passphrase),
    )
    .unwrap();

    let mut expected = Vec::new();
    compress(SAMPLE, &mut Vec::new(), Params::default()).ok(); // sanity: SAMPLE compresses
    decompress(
        io::Cursor::new(compress_bytes(SAMPLE, Params::default())),
        &mut expected,
        1,
    )
    .unwrap();
    assert_eq!(
        out, expected,
        "encrypted archive must decode to the same FASTQ"
    );
}

/// Compressing identical input with an identical passphrase twice produces
/// *different* ciphertext (fresh random salt/nonce_id each time — see
/// `fqxv_crypt`'s docs on why), but both archives still decrypt to identical
/// content.
#[test]
fn encryption_is_nondeterministic_across_runs_but_content_agrees() {
    let passphrase = b"same passphrase, two runs";
    let a = compress_encrypted(SAMPLE, passphrase, Params::default());
    let b = compress_encrypted(SAMPLE, passphrase, Params::default());
    assert_ne!(a, b, "two runs must not produce byte-identical archives");

    let mut out_a = Vec::new();
    let mut out_b = Vec::new();
    decompress(io::Cursor::new(&a), &mut out_a, decode_opts(1, passphrase)).unwrap();
    decompress(io::Cursor::new(&b), &mut out_b, decode_opts(1, passphrase)).unwrap();
    assert_eq!(out_a, out_b, "both must decrypt to the same content");
}

/// Decoding an encrypted archive is thread-count invariant, exactly like a
/// plain archive: the same archive decrypted at different worker counts must
/// produce byte-identical output.
#[test]
fn encrypted_decode_is_thread_count_invariant() {
    let passphrase = b"thread invariance";
    let mut input = Vec::new();
    for i in 0..64u32 {
        input.extend_from_slice(format!("@r{i}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n").as_bytes());
    }
    let archive = compress_encrypted(
        &input,
        passphrase,
        Params {
            block_reads: 4,
            ..Params::default()
        },
    );
    let mut baseline = Vec::new();
    decompress(
        io::Cursor::new(&archive),
        &mut baseline,
        decode_opts(1, passphrase),
    )
    .unwrap();
    for threads in [2, 4, 8] {
        let mut out = Vec::new();
        decompress(
            io::Cursor::new(&archive),
            &mut out,
            decode_opts(threads, passphrase),
        )
        .unwrap();
        assert_eq!(
            out, baseline,
            "threads={threads} must match the single-thread decode"
        );
    }
}

/// A wrong passphrase must fail cleanly — no panic, and critically, no
/// partial/garbage output is ever handed to the writer before the error.
#[test]
fn wrong_passphrase_is_rejected_before_any_output_is_trusted() {
    let archive = compress_encrypted(SAMPLE, b"the real passphrase", Params::default());
    let mut out = Vec::new();
    let err = decompress(
        io::Cursor::new(&archive),
        &mut out,
        decode_opts(1, b"a wrong guess"),
    )
    .unwrap_err();
    assert!(
        matches!(err, Error::Crypt(_)),
        "expected a Crypt error, got {err:?}"
    );
    assert!(
        out.is_empty(),
        "no output must be written before the first block fails to open"
    );
}

/// No passphrase at all against an encrypted archive is a distinct, precise
/// error (`PasswordRequired`), not a generic decode failure.
#[test]
fn missing_passphrase_is_password_required() {
    let archive = compress_encrypted(SAMPLE, b"needs a password", Params::default());
    let err = decompress(io::Cursor::new(&archive), &mut Vec::new(), 1).unwrap_err();
    assert!(matches!(err, Error::PasswordRequired));
}

/// A passphrase supplied against a *plain* (unencrypted) archive is simply
/// unused — no error, exactly as an unencrypted archive requires none.
#[test]
fn password_is_ignored_against_a_plain_archive() {
    let archive = compress_bytes(SAMPLE, Params::default());
    let mut out = Vec::new();
    decompress(
        io::Cursor::new(&archive),
        &mut out,
        decode_opts(1, b"unused password"),
    )
    .unwrap();
    let mut expected = Vec::new();
    decompress(io::Cursor::new(&archive), &mut expected, 1).unwrap();
    assert_eq!(out, expected);
}

/// A single flipped ciphertext byte must be caught before any output is
/// trusted. The block frame's outer CRC-32C (a cheap, keyless corruption
/// filter, checked before the costlier AEAD open — see
/// `docs/design/encryption.md`) catches a single-byte flip first in practice,
/// surfacing `Corrupt`; a corruption that happened to preserve the CRC would
/// instead be caught by AEAD authentication (`Error::Crypt`, exercised
/// directly at the `fqxv_crypt` unit level). Either way decode must fail
/// cleanly with no output written, never succeed with wrong bytes.
#[test]
fn tampered_ciphertext_is_rejected_before_any_output_is_trusted() {
    let mut archive = compress_encrypted(SAMPLE, b"tamper test", Params::default());
    // Flip a byte well past the header, inside the first (and only) block's
    // ciphertext payload.
    let header_len = format::read_header(&mut io::Cursor::new(&archive))
        .unwrap()
        .header_len as usize;
    let flip_at = header_len + format::FRAME_HEAD_LEN + 4;
    archive[flip_at] ^= 0xFF;
    let mut out = Vec::new();
    let err = decompress(
        io::Cursor::new(&archive),
        &mut out,
        decode_opts(1, b"tamper test"),
    )
    .unwrap_err();
    assert!(
        matches!(err, Error::Crypt(_) | Error::Corrupt { .. }),
        "expected a Crypt or Corrupt error, got {err:?}"
    );
    assert!(
        out.is_empty(),
        "no output must be written before the first block fails to open"
    );
}

/// `--encrypt` combined with read reordering is refused, both via `compress`
/// (reorder path) and explicitly, before any output is produced.
#[test]
fn encryption_and_reorder_are_incompatible() {
    let err = compress(
        SAMPLE,
        &mut Vec::new(),
        Params {
            reorder: true,
            encrypt: Some(encrypt_params(b"pw")),
            ..Params::default()
        },
    )
    .unwrap_err();
    assert!(matches!(err, Error::Malformed(_)));
}

/// Random-access column projection refuses an encrypted archive outright,
/// rather than exposing the footer's degraded (whole-block-duplicated)
/// per-stream index as a misleading partial projection.
#[test]
fn index_read_refuses_encrypted_archives() {
    let archive = compress_encrypted(SAMPLE, b"random access", Params::default());
    let err = Index::read(io::Cursor::new(&archive)).unwrap_err();
    assert!(matches!(err, Error::EncryptedArchiveNotSupported));
}

/// `inspect`/`peek` report an encrypted archive's `encrypted`/`encrypted_bytes`
/// with no password at all, and never fabricate a per-stream split.
#[test]
fn inspect_and_peek_report_encryption_without_a_password() {
    let archive = compress_encrypted(SAMPLE, b"inspect me", Params::default());

    let peeked = peek(io::Cursor::new(&archive)).unwrap();
    assert!(peeked.encrypted);

    let info = inspect(io::Cursor::new(&archive)).unwrap();
    assert!(info.encrypted);
    assert!(info.encrypted_bytes > 0);
    assert_eq!(info.names_bytes, 0);
    assert_eq!(info.seq_bytes, 0);
    assert_eq!(info.qual_bytes, 0);
    assert!(info.reads > 0);
}

/// `decompress_recover` on an encrypted archive skips a block whose ciphertext
/// was corrupted (an AEAD-open failure) exactly as it skips a CRC failure on a
/// plain archive, and still recovers every other block.
#[test]
fn decompress_recover_skips_a_corrupted_block_in_an_encrypted_archive() {
    let mut input = Vec::new();
    for i in 0..40u32 {
        input.extend_from_slice(format!("@r{i}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n").as_bytes());
    }
    let passphrase = b"recovery test";
    let mut archive = compress_encrypted(
        &input,
        passphrase,
        Params {
            block_reads: 4,
            ..Params::default()
        },
    );
    let footer = footer_of(&archive);
    assert!(footer.groups.len() >= 3, "fixture must have several blocks");
    // Corrupt the second block's ciphertext.
    let (off, _) = footer.groups[1];
    let corrupt_at = off as usize + format::FRAME_HEAD_LEN + 2;
    archive[corrupt_at] ^= 0xFF;

    let mut out = Vec::new();
    let rec = decompress_recover(
        io::Cursor::new(&archive),
        &mut out,
        decode_opts(1, passphrase),
    )
    .unwrap();
    assert_eq!(rec.blocks_skipped, 1);
    assert_eq!(rec.blocks_recovered, footer.groups.len() as u64 - 1);
}

/// A lost footer does not lose the ordinals of an encrypted archive's blocks: only the one
/// a block was sealed under opens it (#523).
#[test]
fn an_encrypted_archive_is_recovered_without_its_footer() {
    let input = make_reads("x", 40);
    let passphrase = b"recovery test";
    let params = Params {
        block_reads: 8,
        ..Params::default()
    };
    let archive = compress_encrypted(&input, passphrase, params);
    let footer = footer_of(&archive);
    assert_eq!(footer.groups.len(), 5);
    let end = footer.start as usize - (BLOCK_MAGIC.len() + 8);
    let recover = |a: &[u8], pass: &[u8]| {
        let mut out = Vec::new();
        let rec = decompress_recover(io::Cursor::new(a), &mut out, decode_opts(1, pass));
        (rec, out)
    };
    let lines: Vec<&[u8]> = input.split_inclusive(|&b| b == b'\n').collect();
    let blocks: Vec<Vec<u8>> = lines.chunks(4 * 8).map(<[_]>::concat).collect();
    let without = |lost: &[usize]| -> Vec<u8> {
        let kept = blocks.iter().enumerate().filter(|b| !lost.contains(&b.0));
        kept.flat_map(|b| b.1.clone()).collect()
    };

    let (rec, out) = recover(&archive[..end], passphrase);
    let rec = rec.unwrap();
    assert!(rec.footer_lost);
    assert_eq!((rec.blocks_recovered, rec.blocks_skipped), (5, 0));
    assert!(out == input);

    // Damage to the first, a middle and the last block shifts none of the others. A
    // block changed under a checksum that holds is as lost as one whose checksum does not.
    for lost in [&[0][..], &[2], &[4], &[0, 1, 2], &[1, 3]] {
        for reseal in [false, true] {
            let mut bad = archive[..end].to_vec();
            for &i in lost {
                let start = footer.groups[i].0 as usize;
                let next = end.min(footer.block_bounds(i).1 as usize);
                let body = start + FRAME_HEAD_LEN;
                bad[body] ^= 1;
                if reseal {
                    let crc = crc32c(&bad[body..next]);
                    bad[body - 4..body].copy_from_slice(&crc.to_le_bytes());
                }
            }
            let (rec, out) = recover(&bad, passphrase);
            let rec = rec.unwrap_or_else(|e| panic!("lost {lost:?} {reseal}: {e}"));
            assert!(out == without(lost), "lost {lost:?} {reseal}");
            assert_eq!(rec.blocks_recovered, 5 - lost.len() as u64);
        }
    }

    // A block taken out is counted, and one that is there twice is written once.
    let (a, b) = (footer.groups[1].0 as usize, footer.groups[2].0 as usize);
    let cut = [&archive[..a], &archive[b..end]].concat();
    let (rec, out) = recover(&cut, passphrase);
    assert_eq!(rec.unwrap().blocks_skipped, 1);
    assert!(out == without(&[1]));
    let twice = [&archive[..b], &archive[a..end]].concat();
    let (_, out) = recover(&twice, passphrase);
    assert!(out == input);

    // The wrong passphrase opens nothing and writes nothing.
    let (e, out) = recover(&archive[..end], b"not it");
    assert!(matches!(e, Err(Error::Crypt(_))), "{e:?}");
    assert!(out.is_empty());
}

#[test]
fn the_search_for_an_ordinal_is_bounded() {
    let tried = std::cell::Cell::new(0);
    let never = |_| -> Option<()> {
        tried.set(tried.get() + 1);
        None
    };
    let attempts = |ordinals: &mut Ordinals, at| {
        tried.set(0);
        assert!(ordinals.open(at, 100, never).is_none());
        tried.get()
    };
    // For one piece: little where it follows the last, and never more than the cap.
    assert_eq!(attempts(&mut Ordinals::new(0, 1 << 40), 0), 17);
    assert_eq!(attempts(&mut Ordinals::new(0, 1 << 40), 500), 37);
    let far = attempts(&mut Ordinals::new(0, 1 << 40), 1 << 30);
    assert_eq!(far, MAX_ORDINAL_SEARCH + 1);
    // For all of them: after that, only the expected ordinal of each is tried.
    let mut ordinals = Ordinals::new(0, 100);
    let spent: u64 = (0..100).map(|i| attempts(&mut ordinals, i * 100)).sum();
    assert_eq!(spent, 100 + 16);
    assert_eq!((ordinals.next, ordinals.unopened), (0, 100));
    // The expected one still opens.
    let found = ordinals.open(10_000, 100, |n| (n == 0).then_some(()));
    assert_eq!(found, Some(((), 0, 0)));
}

/// The encrypted golden archive, cut short (#523).
#[test]
fn a_cut_golden_encrypted_archive_is_recovered() {
    let archive = include_bytes!("../../tests/fixtures/encrypted.fqxv");
    let opts = decode_opts(1, b"fqxv-golden-fixture-passphrase");
    let mut whole = Vec::new();
    decompress(&archive[..], &mut whole, opts.clone()).unwrap();
    let cut = &archive[..archive.len() - 20];
    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(cut), &mut out, opts).unwrap();
    assert!(rec.footer_lost);
    assert_eq!((rec.stats.reads, rec.blocks_skipped), (300, 0));
    assert!(out == whole);
}

/// `verify` without a passphrase runs only the keyless CRC checks; a forged
/// footer that recomputes those checks consistently (something an attacker
/// without the passphrase can always do) slips past them — but `verify` given
/// the real passphrase additionally checks the footer's authentication tag,
/// which the forger could not recompute without the key, and catches it. This
/// is the intentional, documented asymmetry (see `docs/design/encryption.md`).
#[test]
fn footer_auth_tag_catches_a_forged_but_crc_consistent_footer() {
    let mut archive = compress_encrypted(SAMPLE, b"footer tag test", Params::default());
    let n = archive.len();
    let footer_offset = u64::from_le_bytes(archive[n - 12..n - 4].try_into().unwrap()) as usize;
    let body_end = n - 12;

    let n_groups = footer_of(&archive).groups.len();
    let total_reads_off = footer_offset + 4 + n_groups * format::FOOTER_GROUP_BYTES;
    let whole_file_crc_off = total_reads_off + 8;
    let footer_crc_off = body_end - 4;

    // An attacker with file-write access can always edit `total_reads` and
    // recompute the two CRC-32C fields that cover it — CRC-32C is keyless.
    let bumped = u64::from_le_bytes(
        archive[total_reads_off..total_reads_off + 8]
            .try_into()
            .unwrap(),
    )
    .wrapping_add(1);
    archive[total_reads_off..total_reads_off + 8].copy_from_slice(&bumped.to_le_bytes());
    let new_whole_file_crc = crc32c(&archive[..whole_file_crc_off]);
    archive[whole_file_crc_off..whole_file_crc_off + 4]
        .copy_from_slice(&new_whole_file_crc.to_le_bytes());
    let new_footer_crc = crc32c(&archive[footer_offset..footer_crc_off]);
    archive[footer_crc_off..body_end].copy_from_slice(&new_footer_crc.to_le_bytes());
    // The footer_tag field itself (between whole_file_crc and footer_crc) is
    // left untouched — stale, since it no longer authenticates the edited body,
    // and the attacker cannot recompute it without the passphrase.

    assert!(
        verify(io::Cursor::new(archive.clone()), 1).is_ok(),
        "keyless checks alone must not catch a forged-but-consistent footer"
    );
    // The blocks open, so the report does not put it down to the passphrase.
    let mut file = tempfile::tempfile().unwrap();
    file.write_all(&archive).unwrap();
    let verdict = |pw: &[u8]| {
        (&file).rewind().unwrap();
        let report = verify_report(&file, false, decode_opts(1, pw)).unwrap();
        report.verdict()
    };
    assert_eq!(verdict(b"footer tag test"), Verdict::Corrupt);
    assert_eq!(verdict(b"another"), Verdict::NotChecked);
    let err = verify(io::Cursor::new(archive), decode_opts(1, b"footer tag test")).unwrap_err();
    assert!(
        matches!(err, Error::Crypt(_)),
        "expected a Crypt error, got {err:?}"
    );
}

/// Synthetic single-end reads with SRA-style bare names (no platform grammar).
fn synth_reads(n: usize, len: usize, q: u8) -> Vec<u8> {
    let mut out = Vec::new();
    for i in 0..n {
        out.extend_from_slice(format!("@SRR9.{}\n", i + 1).as_bytes());
        let seq: Vec<u8> = (0..len)
            .map(|j| b"ACGT"[(i * 7 + j * j + j / 3) % 4])
            .collect();
        out.extend_from_slice(&seq);
        out.extend_from_slice(b"\n+\n");
        out.extend(std::iter::repeat_n(q, len));
        out.push(b'\n');
    }
    out
}

#[test]
fn peek_classification_agrees_with_full() {
    // (reads, length, quality byte): ONT-like, HiFi-like, short, ambiguous Q.
    let cases: [(usize, usize, u8); 4] = [
        (40, 1000, b'5'),
        (40, 1000, b'I'),
        (40, 100, b'5'),
        (40, 1000, b'?'),
    ];
    for (n, len, q) in cases {
        let input = synth_reads(n, len, q);
        let full = resolve_platform_buf(None, &input);
        // The compress_auto peek holds AUTODETECT_PEEK records.
        let mut end = 0;
        for _ in 0..AUTODETECT_PEEK * 4 {
            end += input[end..].iter().position(|&b| b == b'\n').unwrap() + 1;
        }
        let peek = resolve_platform_buf(None, &input[..end]);
        assert_eq!(full, peek, "peek vs full verdict, len={len} q={q}");
        let mut params = Params::default();
        let long = len > 500;
        let ok = auto_stream_ok(&input[..end], long, &mut params);
        assert_eq!(ok, !long || full == Platform::Nanopore);
        assert_eq!(
            params.platform,
            (long && full == Platform::Nanopore).then_some(Platform::Nanopore)
        );
    }
    // Explicit non-Nanopore stays buffered; explicit Nanopore streams.
    let input = synth_reads(40, 1000, b'5');
    let mut p = Params {
        platform: Some(Platform::PacBio),
        ..Params::default()
    };
    assert!(!auto_stream_ok(&input, true, &mut p));
    let mut p = Params {
        platform: Some(Platform::Nanopore),
        ..Params::default()
    };
    assert!(auto_stream_ok(&input, true, &mut p));
}

#[test]
fn auto_ont_streams_and_matches_explicit_platform() {
    let input = synth_reads(60, 1000, b'5');
    let mut params = Params::default();
    assert!(auto_stream_ok(&input, true, &mut params));
    assert_eq!(params.platform, Some(Platform::Nanopore));

    let mut auto = Vec::new();
    compress_auto(&input[..], &mut auto, Params::default()).unwrap();
    let explicit = compress_bytes(
        &input,
        Params {
            platform: Some(Platform::Nanopore),
            ..Params::default()
        },
    );
    assert_eq!(auto, explicit, "auto ONT must equal --platform nanopore");
    // And equal to the buffered route.
    let mut buffered = Vec::new();
    compress_buffered(&input, &mut buffered, Params::default(), 1).unwrap();
    assert_eq!(auto, buffered, "auto ONT must equal the buffered archive");
    assert_eq!(peek(&auto[..]).unwrap().platform, Platform::Nanopore);

    // HiFi-like input falls back to buffering and is unchanged.
    let hifi = synth_reads(60, 1000, b'I');
    let mut p = Params::default();
    assert!(!auto_stream_ok(&hifi, true, &mut p));
    assert_eq!(p.platform, None);
}

/// `n` overlapping reads from each of four unrelated genomes, dealt out in turn, so
/// that consecutive reads have nothing in common.
fn dealt_longreads(n: usize) -> Vec<u8> {
    let mut x = 0x9E37_79B9_97F4_A7C1u64;
    let mut next = move |m: usize| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x % m as u64) as usize
    };
    let genomes: Vec<Vec<u8>> = (0..4)
        .map(|_| (0..12_000).map(|_| b"ACGT"[next(4)]).collect())
        .collect();
    let mut out = Vec::new();
    for i in 0..4 * n {
        let len = 2_000 + next(1_000);
        let at = next(12_000 - len);
        let mut s = genomes[i % 4][at..at + len].to_vec();
        if i % 7 == 0 {
            s[100] = b'N';
        }
        if i / 4 % 2 == 1 {
            s = fqxv_dna::revcomp(&s);
        }
        let q: Vec<u8> = (0..len).map(|j| b'5' + (j % 9) as u8).collect();
        write_record(&mut out, format!("read.{i}").as_bytes(), &s, &q);
    }
    out
}

fn grouped_params(threads: usize) -> Params {
    Params {
        threads,
        platform: Some(Platform::PacBio),
        group_reads: true,
        block_seq_bytes: 100_000,
        ..Params::default()
    }
}

fn grouped_archive(input: &[u8]) -> Vec<u8> {
    let mut archive = Vec::new();
    compress_auto(input, &mut archive, grouped_params(2)).expect("compress");
    assert!(
        read_header(&mut &archive[..]).unwrap().is_grouped(),
        "input must adopt grouping"
    );
    archive
}

/// Restore the order from a file rather than from memory.
fn on_disk() -> SpoolOptions {
    SpoolOptions {
        memory: 0,
        dir: None,
    }
}

#[test]
fn grouped_long_reads_roundtrip_in_original_order() {
    let input = dealt_longreads(30);
    let archive = grouped_archive(&input);
    let plain = {
        let mut a = Vec::new();
        let params = Params {
            group_reads: false,
            ..grouped_params(2)
        };
        compress_auto(&input[..], &mut a, params).unwrap();
        a
    };
    assert!(archive.len() < plain.len());

    for (threads, spool) in [(1, SpoolOptions::default()), (3, on_disk())] {
        let mut again = Vec::new();
        let params = Params {
            spool: spool.clone(),
            ..grouped_params(threads)
        };
        let stats = compress_auto(&input[..], &mut again, params).unwrap();
        assert!(again == archive, "same bytes for {threads} threads");
        assert_eq!(stats.out_bytes, archive.len() as u64);
        assert_eq!(stats.reads, 120);

        let mut out = Vec::new();
        let opts = DecodeOptions {
            threads,
            spool: spool.clone(),
            ..DecodeOptions::default()
        };
        let stats = decompress(&archive[..], &mut out, opts.clone()).unwrap();
        assert!(out == input);
        assert_eq!((stats.reads, stats.out_bytes), (120, input.len() as u64));

        let mut split = [Vec::new()];
        decompress_split(&archive[..], &mut split, opts.clone()).unwrap();
        assert!(split[0] == input);

        // As stored: the same reads in another order.
        let mut stored = Vec::new();
        let opts = DecodeOptions {
            stored_order: true,
            ..opts
        };
        decompress(&archive[..], &mut stored, opts).unwrap();
        assert!(stored != input);
        assert_eq!(record_set(&stored), record_set(&input));
    }
}

#[test]
fn grouped_archives_work_with_every_reader() {
    let input = dealt_longreads(30);
    let archive = grouped_archive(&input);

    verify(io::Cursor::new(&archive), 2).unwrap();
    assert_eq!(verify_roundtrip(io::Cursor::new(&archive), 2).unwrap(), 120);
    assert_eq!(content_stats(&archive[..], 2).unwrap().reads, 120);

    let info = inspect(io::Cursor::new(&archive)).unwrap();
    assert!(info.grouped && info.order_bytes > 0);
    assert_eq!(info.reads, 120);
    // The footer lost: the block scan has to step over the order frame.
    let cut = inspect(io::Cursor::new(&archive[..archive.len() - 30])).unwrap();
    assert_eq!((cut.blocks, cut.seq_bytes), (info.blocks, info.seq_bytes));

    let mut all = Vec::new();
    decompress_records(&archive[..], 2, |r| all.push(r)).unwrap();
    for sel in [
        StreamSelection::ALL,
        StreamSelection::SEQUENCE_ONLY,
        StreamSelection::NAMES_ONLY,
        StreamSelection::QUALITY_ONLY,
    ] {
        let mut serial = Vec::new();
        decompress_records_select(&archive[..], 2, sel, |r| serial.push(r)).unwrap();
        let (mut par, _) = decompress_records_par_select(
            &archive[..],
            4,
            sel,
            Vec::new,
            |v: &mut Vec<(u64, crate::Record)>, i, rec| {
                v.push((i, rec.to_record()));
                Ok(())
            },
            |mut a, mut b| {
                a.append(&mut b);
                a
            },
        )
        .unwrap();
        par.sort_by_key(|&(i, _)| i);
        assert_eq!(serial.len(), 120);
        for (k, ((i, p), s)) in par.iter().zip(&serial).enumerate() {
            assert_eq!(*i, k as u64);
            assert_eq!((&p.name, &p.seq, &p.qual), (&s.name, &s.seq, &s.qual));
            let e = &all[k];
            assert_eq!(s.name.is_empty(), !sel.names);
            assert!(!sel.names || s.name == e.name);
            assert!(!sel.sequence || s.seq == e.seq);
            assert!(!sel.quality || s.qual == e.qual);
        }
    }

    // Projection: the order frame puts a column's rows back.
    let index = Index::read(io::Cursor::new(&archive)).unwrap();
    let at = index.read_order_range().unwrap();
    let coded = &archive[at.start as usize..at.end as usize];
    index.verify_read_order(coded).unwrap();
    let mut names: Vec<_> = index
        .groups()
        .iter()
        .map(|g| {
            let r = g.stream_range(Stream::Names);
            decode_names(&archive[r.start as usize..r.end as usize])
                .unwrap()
                .into_iter()
        })
        .collect();
    for (b, e) in decode_read_order(coded).unwrap().iter().zip(&all) {
        assert_eq!(names[*b as usize].next().as_ref(), Some(&e.name));
    }
}

#[test]
fn a_damaged_grouped_archive_recovers_what_it_can() {
    let input = dealt_longreads(30);
    let archive = grouped_archive(&input);
    let index = Index::read(io::Cursor::new(&archive)).unwrap();
    let in_order = |out: &[u8]| {
        let mut want = input.split_inclusive(|&b| b == b'\n').collect::<Vec<_>>();
        let got = out.split_inclusive(|&b| b == b'\n').collect::<Vec<_>>();
        want.retain(|l| got.contains(l));
        got.chunks(4)
            .map(|r| r[0])
            .eq(want.into_iter().filter(|l| l.starts_with(b"@read")))
    };

    // One block damaged: the others keep their order.
    let mut bad = archive.clone();
    bad[index.groups()[1].stream_range(Stream::Sequence).start as usize + 40] ^= 1;
    assert!(decompress(&bad[..], io::sink(), 2).is_err());
    let mut out = Vec::new();
    let rec = decompress_recover(io::Cursor::new(&bad), &mut out, 2).unwrap();
    assert_eq!((rec.blocks_skipped, rec.order_lost), (1, false));
    assert_eq!(rec.stats.reads + rec.reads_lost, 120);
    assert!(in_order(&out));

    // The order itself damaged, or the footer: every read, as stored.
    let mut bad_order = archive.clone();
    bad_order[index.read_order_range().unwrap().start as usize + 30] ^= 1;
    for bad in [&bad_order[..], &archive[..archive.len() - 10]] {
        let mut out = Vec::new();
        let rec = decompress_recover(io::Cursor::new(bad), &mut out, 2).unwrap();
        assert!(rec.order_lost);
        assert_eq!(rec.stats.reads, 120);
        assert_eq!(record_set(&out), record_set(&input));
    }
    assert!(matches!(
        decompress(&bad_order[..], io::sink(), 2),
        Err(Error::Corrupt { .. })
    ));

    // Cut off before the last block: an error, and nothing written.
    let mut out = Vec::new();
    let end = index.groups().last().unwrap().block_offset as usize;
    assert!(decompress(&archive[..end], &mut out, 2).is_err());
    assert!(out.is_empty());
}

#[test]
fn grouping_is_dropped_when_it_does_not_pay() {
    // Every read overlaps its neighbours in the file already.
    let input = both_strands(&deep_longread_fastq(300, 2000, 60, 40_000, 200));
    let run = |group_reads| {
        let mut a = Vec::new();
        let params = Params {
            group_reads,
            ..grouped_params(2)
        };
        compress_auto(&input[..], &mut a, params).unwrap();
        a
    };
    let (with, without) = (run(true), run(false));
    assert!(with.len() <= without.len());
    let mut out = Vec::new();
    decompress(&with[..], &mut out, 2).unwrap();
    assert!(out == input);

    // Unrelated reads: byte for byte the archive that would have been written.
    let (lens, seq) = random_reads(40, 5_000);
    let mut input = Vec::new();
    for (i, s) in seq.chunks(5_000).enumerate().take(lens.len()) {
        write_record(&mut input, format!("r.{i}").as_bytes(), s, &[b'I'; 5_000]);
    }
    let run = |group_reads| {
        let mut a = Vec::new();
        let params = Params {
            group_reads,
            ..grouped_params(2)
        };
        compress_auto(&input[..], &mut a, params).unwrap();
        a
    };
    assert!(run(true) == run(false));
}

/// With ample memory the grouped and ungrouped archives are coded at the same time,
/// with none one after the other. Which one is kept, and its bytes, must not differ.
#[test]
fn coding_both_layouts_at_once_does_not_change_the_archive() {
    // Grouping pays on the first and not on the second.
    let dealt = dealt_longreads(30);
    let in_order = both_strands(&deep_longread_fastq(300, 2000, 60, 40_000, 200));
    let mut grouped = Vec::new();
    for input in [&dealt, &in_order] {
        for platform in [Platform::PacBio, Platform::Nanopore] {
            let run = |threads, memory, spool: SpoolOptions| {
                let params = Params {
                    platform: Some(platform),
                    memory: Some(memory),
                    spool,
                    ..grouped_params(threads)
                };
                let mut a = Vec::new();
                let stats = compress_auto(&input[..], &mut a, params).unwrap();
                assert_eq!(stats.out_bytes, a.len() as u64);
                a
            };
            let want = run(1, 0, SpoolOptions::default());
            let mut out = Vec::new();
            decompress(&want[..], &mut out, 2).unwrap();
            assert!(out == *input);
            grouped.push(read_header(&mut &want[..]).unwrap().is_grouped());
            for threads in [2, 8] {
                for memory in [0, 1 << 40] {
                    // The input in memory, and in a file.
                    for spool in [SpoolOptions::default(), on_disk()] {
                        assert!(
                            run(threads, memory, spool) == want,
                            "{platform:?}, {threads} threads, {memory} bytes of memory"
                        );
                    }
                }
            }
        }
    }
    // Both outcomes of the comparison were covered.
    assert!(grouped.contains(&true) && grouped.contains(&false));
}

/// The passphrase of the encrypted grouped archives below.
const SEALED: &[u8] = b"overlapping reads";

fn sealed_params(threads: usize) -> Params {
    Params {
        encrypt: Some(encrypt_params(SEALED)),
        ..grouped_params(threads)
    }
}

fn sealed_grouped_archive(input: &[u8], params: Params) -> Vec<u8> {
    let mut archive = Vec::new();
    let stats = compress_auto(input, &mut archive, params).expect("compress");
    assert_eq!(stats.out_bytes, archive.len() as u64);
    assert_eq!(
        features_of(&archive),
        crate::feature::GROUPED | crate::feature::ENCRYPTED | crate::feature::QUALITY_CTXMIX
    );
    archive
}

fn in_a_file(archive: &[u8]) -> File {
    let mut file = tempfile::tempfile().unwrap();
    file.write_all(archive).unwrap();
    file.rewind().unwrap();
    file
}

/// A grouped archive's header, the contents of its read-order frame and those of its
/// blocks.
fn grouped_pieces(archive: &[u8]) -> (Vec<u8>, Vec<u8>, Vec<Vec<u8>>) {
    let footer = footer_of(archive);
    let order = footer.order.unwrap();
    let head = order.offset as usize - 4 - CRC_LEN;
    let blocks = footer.groups.iter().map(|&(off, _)| {
        let at = off as usize;
        let len = u64::from_le_bytes(archive[at + 4..at + 12].try_into().unwrap()) as usize;
        archive[at + FRAME_HEAD_LEN..at + FRAME_HEAD_LEN + len].to_vec()
    });
    let end = order.offset as usize + order.len as usize;
    (
        archive[..head].to_vec(),
        archive[order.offset as usize..end].to_vec(),
        blocks.collect(),
    )
}

/// An archive of these pieces with every CRC right, as far as a streaming reader goes.
fn forge_grouped(head: &[u8], order: Option<&[u8]>, blocks: &[Vec<u8>]) -> Vec<u8> {
    let mut out = head.to_vec();
    if let Some(order) = order {
        write_framed(&mut out, order).unwrap();
    }
    for b in blocks {
        out.extend_from_slice(&BLOCK_MAGIC);
        out.extend_from_slice(&(b.len() as u64).to_le_bytes());
        out.extend_from_slice(&crc32c(b).to_le_bytes());
        out.extend_from_slice(b);
    }
    out.extend_from_slice(&BLOCK_MAGIC);
    out.extend_from_slice(&0u64.to_le_bytes());
    out
}

/// `forged` followed by the footer of `archive`, which the trailer points to where it
/// now stands.
fn with_footer_of(mut forged: Vec<u8>, archive: &[u8]) -> Vec<u8> {
    let start = footer_of(archive).start as usize;
    let offset = forged.len() as u64;
    forged.extend_from_slice(&archive[start..archive.len() - TRAILER_LEN]);
    forged.extend_from_slice(&offset.to_le_bytes());
    forged.extend_from_slice(&FOOTER_MAGIC);
    forged
}

#[test]
fn encrypted_grouped_archives_read_the_same_everywhere() {
    let input = dealt_longreads(30);
    let plain = grouped_archive(&input);
    let archive = sealed_grouped_archive(&input, sealed_params(2));
    let opts = |threads| decode_opts(threads, SEALED);
    for (threads, spool) in [(1, SpoolOptions::default()), (3, on_disk())] {
        let opts = DecodeOptions {
            spool: spool.clone(),
            ..opts(threads)
        };
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, opts.clone()).unwrap();
        assert!(out == input);
        let mut split = [Vec::new()];
        decompress_split(&archive[..], &mut split, opts.clone()).unwrap();
        assert!(split[0] == input);
        let (mut stored, mut plain_stored) = (Vec::new(), Vec::new());
        let opts = DecodeOptions {
            stored_order: true,
            ..opts
        };
        decompress(&archive[..], &mut stored, opts.clone()).unwrap();
        decompress(&plain[..], &mut plain_stored, opts).unwrap();
        assert!(stored == plain_stored && stored != input);
    }
    for sel in [
        StreamSelection::ALL,
        StreamSelection::SEQUENCE_ONLY,
        StreamSelection::NAMES_ONLY,
        StreamSelection::QUALITY_ONLY,
    ] {
        let read = |a: &[u8], opts: DecodeOptions| {
            let mut serial = Vec::new();
            decompress_records_select(a, opts.clone(), sel, |r| serial.push(r)).unwrap();
            let (mut par, _) = decompress_records_par_select(
                a,
                opts,
                sel,
                Vec::new,
                |v: &mut Vec<(u64, crate::Record)>, i, rec| {
                    v.push((i, rec.to_record()));
                    Ok(())
                },
                |mut a, mut b| {
                    a.append(&mut b);
                    a
                },
            )
            .unwrap();
            par.sort_by_key(|&(i, _)| i);
            assert!(par.into_iter().map(|(_, r)| r).eq(serial.iter().cloned()));
            serial
        };
        assert!(read(&archive, opts(3)) == read(&plain, 3.into()));
    }

    let cursor = || io::Cursor::new(&archive);
    assert_eq!(verify_roundtrip(cursor(), opts(2)).unwrap(), 120);
    assert_eq!(content_stats(&archive[..], opts(2)).unwrap().reads, 120);
    // The keyless checks, whole and quick, and those with the passphrase.
    verify(cursor(), 1).unwrap();
    verify(cursor(), opts(1)).unwrap();
    let file = in_a_file(&archive);
    verify_quick(&file, 2).unwrap();
    for opts in [DecodeOptions::default(), opts(1)] {
        for quick in [false, true] {
            (&file).rewind().unwrap();
            let report = verify_report(&file, quick, opts.clone()).unwrap();
            assert!(report.passed(), "{report:?}");
            assert!(report.checks.iter().any(|c| c.name == "read order"));
        }
    }

    // Everything sealed is counted once, with and without the footer.
    let info = inspect(cursor()).unwrap();
    let (_, order, blocks) = grouped_pieces(&archive);
    assert!(info.grouped && info.encrypted);
    assert_eq!(
        (info.names_bytes, info.seq_bytes, info.qual_bytes),
        (0, 0, 0)
    );
    assert_eq!((info.reads, info.order_bytes), (120, order.len() as u64));
    let sealed = order.len() + blocks.iter().map(Vec::len).sum::<usize>();
    assert_eq!(info.encrypted_bytes, sealed as u64);
    let cut = inspect(io::Cursor::new(&archive[..archive.len() - 30])).unwrap();
    assert_eq!(cut.blocks, info.blocks);
    assert_eq!(cut.encrypted_bytes, info.encrypted_bytes);

    assert!(matches!(
        Index::read(cursor()),
        Err(Error::EncryptedArchiveNotSupported)
    ));
    assert!(matches!(
        Index::from_suffix(&archive, archive.len() as u64),
        Err(Error::EncryptedArchiveNotSupported)
    ));

    // Without the passphrase, or with another, an error and no output.
    let wrong = decode_opts(2, b"wrong");
    for stored_order in [false, true] {
        for (password, needed) in [(None, true), (wrong.password.clone(), false)] {
            let opts = DecodeOptions {
                password,
                stored_order,
                ..DecodeOptions::default()
            };
            let mut out = Vec::new();
            let errs = [
                decompress(&archive[..], &mut out, opts.clone()).unwrap_err(),
                decompress_recover(cursor(), &mut out, opts).unwrap_err(),
            ];
            for e in errs {
                assert_eq!(matches!(e, Error::PasswordRequired), needed, "{e}");
                assert_eq!(matches!(e, Error::Crypt(_)), !needed, "{e}");
            }
            assert!(out.is_empty());
        }
    }
    assert!(verify(cursor(), wrong).is_err());
}

/// The archive is the unencrypted one with each piece sealed, however many threads
/// wrote it and wherever its input waited, and no two pieces share a keystream.
#[test]
fn encrypting_a_grouped_archive_changes_only_the_envelope() {
    let input = dealt_longreads(30);
    let (_, order, blocks) = grouped_pieces(&grouped_archive(&input));
    let mut nonce_ids = std::collections::HashSet::new();
    for (threads, spool) in [(1, SpoolOptions::default()), (3, on_disk())] {
        let archive = sealed_grouped_archive(
            &input,
            Params {
                spool,
                ..sealed_params(threads)
            },
        );
        let header = read_header(&mut &archive[..]).unwrap();
        let cipher = cipher_for_header(&header, &decode_opts(1, SEALED))
            .unwrap()
            .unwrap();
        let (_, sealed_order, sealed) = grouped_pieces(&archive);
        assert!(cipher.open_order_frame(&sealed_order).unwrap() == order);
        assert_eq!(sealed.len(), blocks.len());
        for (i, (s, b)) in sealed.iter().zip(&blocks).enumerate() {
            assert!(cipher.open_block(i as u64, s).unwrap() == *b);
        }
        let keystream = |s: &[u8], p: &[u8]| -> Vec<u8> {
            assert_eq!(s.len(), p.len() + fqxv_crypt::TAG_LEN);
            s.iter().zip(p).take(24).map(|(a, b)| a ^ b).collect()
        };
        let mut streams: std::collections::HashSet<_> = sealed
            .iter()
            .zip(&blocks)
            .map(|(s, p)| keystream(s, p))
            .collect();
        streams.insert(keystream(&sealed_order, &order));
        assert_eq!(streams.len(), blocks.len() + 1);
        assert!(nonce_ids.insert(header.encryption.unwrap().salt));
    }
}

#[test]
fn pieces_of_an_encrypted_grouped_archive_cannot_be_moved() {
    let input = dealt_longreads(30);
    let archive = sealed_grouped_archive(&input, sealed_params(2));
    let (head, order, blocks) = grouped_pieces(&archive);
    assert!(blocks.len() > 2);
    // A forgery must fail whether or not the reads are put back in order, and in the
    // first case before anything is written.
    let refused = |a: &[u8]| {
        let a = &with_footer_of(a.to_vec(), &archive)[..];
        for stored_order in [false, true] {
            let opts = DecodeOptions {
                stored_order,
                ..decode_opts(2, SEALED)
            };
            let mut out = Vec::new();
            let e = decompress(a, &mut out, opts.clone()).unwrap_err();
            assert!(stored_order || out.is_empty());
            assert!(matches!(e, Error::Crypt(_) | Error::Truncated), "{e}");
            let par = decompress_records_par(a, opts, || (), |(), _, _| Ok(()), |(), ()| ());
            assert!(par.is_err());
        }
    };
    let mut out = Vec::new();
    let whole = with_footer_of(forge_grouped(&head, Some(&order), &blocks), &archive);
    decompress(&whole[..], &mut out, decode_opts(2, SEALED)).unwrap();
    assert!(out == input);

    for i in 0..blocks.len() {
        let mut lost = blocks.clone();
        lost.remove(i);
        // The last one too: the read order says how many there are.
        refused(&forge_grouped(&head, Some(&order), &lost));
        let mut twice = blocks.clone();
        twice.insert(i, blocks[i].clone());
        refused(&forge_grouped(&head, Some(&order), &twice));
        let mut swapped = blocks.clone();
        swapped.swap(i, (i + 1) % blocks.len());
        refused(&forge_grouped(&head, Some(&order), &swapped));
        // One kind of piece as the other.
        refused(&forge_grouped(&head, Some(&blocks[i]), &blocks));
        let mut other = blocks.clone();
        other[i] = order.clone();
        refused(&forge_grouped(&head, Some(&order), &other));
    }
    // Of another archive with the same passphrase and the same reads.
    let again = sealed_grouped_archive(&input, sealed_params(2));
    refused(&forge_grouped(
        &head,
        Some(&grouped_pieces(&again).1),
        &blocks,
    ));

    // The frame taken away, and the header changed to say that there is none: the reads
    // would come out in the wrong order.
    let mut unmarked = head.clone();
    unmarked[6] &= !(crate::feature::GROUPED as u8);
    let at = unmarked.len() - CRC_LEN;
    let crc = crc32c(&unmarked[..at]);
    unmarked[at..].copy_from_slice(&crc.to_le_bytes());
    assert!(!read_header(&mut &unmarked[..]).unwrap().is_grouped());
    refused(&forge_grouped(&unmarked, None, &blocks));
    // And one put into an archive that has none.
    let plain = compress_encrypted(
        &input,
        SEALED,
        Params {
            group_reads: false,
            ..grouped_params(2)
        },
    );
    let at = footer_of(&plain).groups[0].0 as usize;
    let mut marked = plain[..read_header(&mut &plain[..]).unwrap().header_len as usize].to_vec();
    assert_eq!(at, marked.len(), "no reference frame");
    marked[6] |= crate::feature::GROUPED as u8;
    let end = marked.len() - CRC_LEN;
    let crc = crc32c(&marked[..end]);
    marked[end..].copy_from_slice(&crc.to_le_bytes());
    refused(&forge_grouped(&marked, Some(&order), &[]));
}

#[test]
fn a_damaged_encrypted_grouped_archive_recovers_what_it_can() {
    let input = dealt_longreads(30);
    let plain = grouped_archive(&input);
    let archive = sealed_grouped_archive(&input, sealed_params(2));
    let recover = |a: &[u8], opts: DecodeOptions| {
        let mut out = Vec::new();
        decompress_recover(io::Cursor::new(a), &mut out, opts).map(|rec| (rec, out))
    };
    // The same byte of the same block ruined in both.
    let ruin = |a: &[u8]| {
        let mut bad = a.to_vec();
        bad[footer_of(a).groups[1].0 as usize + FRAME_HEAD_LEN + 40] ^= 1;
        bad
    };
    for spool in [SpoolOptions::default(), on_disk()] {
        let opts = DecodeOptions {
            spool,
            ..decode_opts(2, SEALED)
        };
        let (rec, out) = recover(&ruin(&archive), opts.clone()).unwrap();
        let (_, want) = recover(&ruin(&plain), opts).unwrap();
        assert!(out == want);
        assert_eq!((rec.blocks_skipped, rec.order_lost), (1, false));
        assert_eq!(rec.stats.reads + rec.reads_lost, 120);
    }

    // The order damaged: every read, as stored.
    let mut bad = archive.clone();
    bad[footer_of(&archive).order.unwrap().offset as usize + 5] ^= 1;
    let (rec, out) = recover(&bad, decode_opts(2, SEALED)).unwrap();
    assert!(rec.order_lost);
    assert_eq!(record_set(&out), record_set(&input));
    assert!(verify(io::Cursor::new(&bad), 1).is_err());
    assert!(matches!(
        verify_quick(&in_a_file(&bad), 1),
        Err(Error::Corrupt { .. })
    ));
    let report = verify_report(&in_a_file(&bad), true, 1).unwrap();
    assert!(
        report
            .checks
            .iter()
            .any(|c| c.name == "read order" && !c.ok)
    );

    // The footer lost: every read is found by scanning, but not its place.
    let (rec, out) = recover(&archive[..archive.len() - 1], decode_opts(1, SEALED)).unwrap();
    assert!(rec.footer_lost && rec.order_lost);
    assert_eq!(rec.blocks_skipped, 0);
    assert_eq!(record_set(&out), record_set(&input));
    assert!(recover(&archive[..archive.len() - 1], decode_opts(1, b"not it")).is_err());
}

#[test]
fn grouping_is_dropped_under_encryption_when_it_does_not_pay() {
    let (lens, seq) = random_reads(40, 5_000);
    let mut input = Vec::new();
    for (i, s) in seq.chunks(5_000).enumerate().take(lens.len()) {
        write_record(&mut input, format!("r.{i}").as_bytes(), s, &[b'I'; 5_000]);
    }
    let mut archive = Vec::new();
    compress_auto(&input[..], &mut archive, sealed_params(2)).unwrap();
    let header = read_header(&mut &archive[..]).unwrap();
    assert!(header.encryption.is_some() && !header.is_grouped());
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, decode_opts(2, SEALED)).unwrap();
    assert!(out == input);
}

#[test]
fn grouping_ignores_other_layouts() {
    // Short reads: as if it had not been asked for.
    let short = make_reads("s", 200);
    let run = |group_reads| {
        let mut a = Vec::new();
        let params = Params {
            group_reads,
            ..Params::default()
        };
        compress_auto(&short[..], &mut a, params).unwrap();
        a
    };
    assert!(run(true) == run(false));
}

/// The `required_features` word of an archive.
fn features_of(archive: &[u8]) -> u64 {
    u64::from_le_bytes(archive[6..14].try_into().unwrap())
}

/// The quality mode byte of each block.
fn quality_modes(archive: &[u8]) -> Vec<u8> {
    let index = Index::read(io::Cursor::new(archive)).expect("index");
    let groups: Vec<usize> = (0..index.groups().len()).collect();
    index
        .byte_ranges(&groups, Stream::Quality)
        .expect("ranges")
        .iter()
        .map(|r| archive[r.start as usize + 2])
        .collect()
}

#[test]
fn quality_feature_bit_marks_mode_7_and_nothing_else() {
    let long = make_long_reads(24, 1024);
    let short = synth_reads(200, 100, b'I');
    let params = || Params {
        platform: Some(Platform::Nanopore),
        ..Params::default()
    };
    let check = |archive: &[u8], input: &[u8], bit: bool| {
        assert_eq!(
            features_of(archive) & crate::feature::QUALITY_CTXMIX != 0,
            bit
        );
        let mut out = Vec::new();
        decompress(archive, &mut out, 2).expect("decompress");
        assert_eq!(out, input);
    };
    for (input, bit) in [(&long, true), (&short, false)] {
        check(&compress_bytes(input, params()), input, bit);
        let mut buffered = Vec::new();
        compress_buffered(input, &mut buffered, params(), 1).unwrap();
        check(&buffered, input, bit);
    }
}

#[test]
fn quality_feature_bit_is_decided_by_the_first_block_of_a_stream() {
    let long = make_long_reads(4, 1024);
    let short = synth_reads(4, 100, b'I');
    let params = || Params {
        platform: Some(Platform::Nanopore),
        block_reads: 4,
        ..Params::default()
    };
    let round_trip = |archive: &[u8], input: &[u8]| {
        let mut out = Vec::new();
        decompress(archive, &mut out, 2).expect("decompress");
        assert_eq!(out, input);
    };

    // Long reads after a short first block: the header has gone out without the
    // bit, so they must not take mode 7.
    let input = [short.clone(), long.clone()].concat();
    let archive = compress_bytes(&input, params());
    assert_eq!(features_of(&archive), 0);
    assert_eq!(quality_modes(&archive), [0, 3]);
    round_trip(&archive, &input);

    // With every read in hand, the bit is set and they do.
    let mut archive = Vec::new();
    compress_buffered_plain(&input, &mut archive, params(), 1).unwrap();
    assert_eq!(features_of(&archive), crate::feature::QUALITY_CTXMIX);
    assert_eq!(quality_modes(&archive), [0, 7]);
    round_trip(&archive, &input);

    let input = [long, short].concat();
    let archive = compress_bytes(&input, params());
    assert_eq!(features_of(&archive), crate::feature::QUALITY_CTXMIX);
    assert_eq!(quality_modes(&archive), [7, 0]);
    round_trip(&archive, &input);
}

#[test]
fn quality_feature_bit_combines_with_grouping_and_encryption() {
    let input = dealt_longreads(40);
    let mut grouped = Vec::new();
    compress_auto(input.as_slice(), &mut grouped, grouped_params(2)).unwrap();
    assert_eq!(
        features_of(&grouped),
        crate::feature::GROUPED | crate::feature::QUALITY_CTXMIX
    );
    let mut out = Vec::new();
    decompress(grouped.as_slice(), &mut out, 2).expect("decompress grouped");
    assert_eq!(out, input);

    let sealed = compress_bytes(
        &make_long_reads(8, 1024),
        Params {
            platform: Some(Platform::Nanopore),
            encrypt: Some(encrypt_params(b"passphrase")),
            ..Params::default()
        },
    );
    assert_eq!(
        features_of(&sealed),
        crate::feature::ENCRYPTED | crate::feature::QUALITY_CTXMIX
    );
}

/// A writer that takes `left` bytes and then fails, as a full disk does.
pub(super) struct FailsAfter {
    pub(super) left: usize,
}

impl Write for FailsAfter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.len() > self.left {
            return Err(io::Error::other("no space left on device"));
        }
        self.left -= buf.len();
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// A write error ends a streaming compression with that error. With more blocks still
/// to read than the pipeline holds, the reader used to wait for room in a channel that
/// nothing took from any more, and the call never returned.
#[test]
fn a_write_error_ends_a_streaming_compression() {
    let input = make_reads("w", 4000);
    for threads in [1, 4] {
        let input = input.clone();
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let params = Params {
                threads,
                block_reads: 1,
                ..Params::default()
            };
            let result = compress(&input[..], FailsAfter { left: 4096 }, params);
            let _ = tx.send(result.map(|_| ()).map_err(|e| e.to_string()));
        });
        let result = rx
            .recv_timeout(std::time::Duration::from_secs(30))
            .unwrap_or_else(|_| panic!("{threads} threads: no return after a write error"));
        let message = result.expect_err("the writer failed");
        assert!(
            message.contains("no space left"),
            "{threads} threads: {message}"
        );
    }
}

/// The trailer's footer offset is any 64-bit value a damaged file holds. One near
/// the top used to overflow the bounds check.
#[test]
fn a_footer_offset_near_the_top_is_out_of_range() {
    let mut archive = Vec::new();
    compress(&make_reads("o", 10)[..], &mut archive, Params::default()).unwrap();
    let at = archive.len() - TRAILER_LEN;
    for offset in [u64::MAX, u64::MAX - 19, 1 << 63, archive.len() as u64] {
        archive[at..at + 8].copy_from_slice(&offset.to_le_bytes());
        let seek = Index::read(io::Cursor::new(&archive)).map(|_| ());
        let suffix = Index::from_suffix(&archive, archive.len() as u64).map(|_| ());
        for result in [seek, suffix] {
            let message = result.expect_err("refused").to_string();
            assert!(message.contains("footer offset out of range"), "{message}");
        }
    }
}

/// Reads with Illumina names, `x` on a grid of 9.04 and rising along rows of `y`, taken from
/// one short genome.
fn flowcell_reads(n: usize, mate: u8) -> Vec<u8> {
    let mut state = 0x5DEE_CE66u32;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state
    };
    let genome: Vec<u8> = (0..4000)
        .map(|_| b"ACGT"[(next() >> 9) as usize % 4])
        .collect();
    let (mut x, mut y) = (0u32, 0u32);
    let mut out = Vec::new();
    for _ in 0..n {
        x += 1 + (next() >> 9) % 60;
        if x > 3000 {
            (x, y) = (0, y + 1);
        }
        let at = (next() >> 9) as usize % (genome.len() - 50);
        let (x, y) = (1000 + x * 904 / 100, 1000 + y * 1566 / 100);
        out.extend_from_slice(format!("@A7:46:HV3:2:1101:{x}:{y} {mate}:N:0:ACGT\n").as_bytes());
        out.extend_from_slice(&genome[at..at + 50]);
        out.extend_from_slice(b"\n+\n");
        // Qualities that follow the bases pay for a quality table.
        for &b in &genome[at..at + 50] {
            let by_base = usize::from(b == b'C') + 2 * usize::from(b == b'G');
            let odd = (next() >> 9) as usize % 48;
            out.push(b"F:,#"[if odd < 4 { odd } else { by_base }]);
        }
        out.push(b'\n');
    }
    out
}

#[test]
fn compact_names_are_announced_in_every_layout() {
    use super::shared_tests::{interleaved, unpack};
    const BIT: u64 = crate::feature::COMPACT_NAMES;
    let pack = |files: &[Vec<u8>], params: Params| {
        let mut out = Vec::new();
        let readers = files
            .iter()
            .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>);
        compress_multi(readers.collect(), &mut out, params).expect("compress");
        out
    };
    // The two mates' names have the same coordinates, as the generator is the same.
    let files = [flowcell_reads(20_000, 1), flowcell_reads(20_000, 2)];
    let params = || Params {
        block_reads: 30_000,
        ..Params::default()
    };
    let shared = Params {
        shared_reference: Some(SharedReference::default()),
        ..params()
    };
    let table = Params {
        static_quality: true,
        ..params()
    };
    let sealed = |p: Params| Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"pw".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..p
    };
    let reorder = Params {
        reorder: true,
        keep_order: true,
        ..params()
    };
    let cases = [
        ("plain", params(), 0),
        ("shared", shared.clone(), crate::feature::SHARED_REFERENCE),
        ("table", table, crate::feature::STATIC_QUALITY),
        (
            "shared with a table",
            Params {
                static_quality: true,
                ..shared.clone()
            },
            crate::feature::SHARED_REFERENCE | crate::feature::STATIC_QUALITY,
        ),
        ("encrypted", sealed(params()), crate::feature::ENCRYPTED),
        (
            "encrypted shared",
            sealed(shared),
            crate::feature::ENCRYPTED | crate::feature::SHARED_REFERENCE,
        ),
        ("reorder", reorder, 0),
    ];
    for (what, params, others) in cases {
        for files in [&files[..1], &files[..]] {
            let what = format!("{what}, {} files", files.len());
            let input = interleaved(files);
            let read = |a: &[u8]| {
                if params.encrypt.is_none() {
                    return unpack(a).expect("decompress");
                }
                let mut out = Vec::new();
                decompress(a, &mut out, decode_opts(2, b"pw")).expect("decompress");
                out
            };
            let new = pack(files, params.clone());
            let plain = Params {
                compact_names: Some(false),
                ..params.clone()
            };
            let old = pack(files, plain);
            assert_eq!(features_of(&new) & others, others, "{what}");
            assert_eq!(features_of(&new), features_of(&old) | BIT, "{what}");
            assert_eq!(features_of(&old) & BIT, 0, "{what}");
            assert!(new.len() < old.len(), "{what}");
            assert!(read(&new) == input, "{what}");
            assert!(read(&old) == input, "{what}");
            if params.encrypt.is_none() {
                let threads = Params {
                    threads: 1,
                    ..params.clone()
                };
                assert!(pack(files, threads) == new, "{what}: threads");
            }
        }
    }
}

#[test]
fn names_stay_readable_by_older_releases_unless_it_pays() {
    // Too few reads to matter, and names that are only counters.
    let few = flowcell_reads(100, 1);
    let counted = synth_reads(5000, 50, b'I');
    for input in [&few[..], &counted, b""] {
        let archive = compress_bytes(input, Params::default());
        assert_eq!(features_of(&archive) & crate::feature::COMPACT_NAMES, 0);
    }
    // The first block decides: without the bit, no later block may need it.
    let input = [&counted[..], &flowcell_reads(20_000, 1)].concat();
    let params = Params {
        block_reads: 5000,
        ..Params::default()
    };
    let archive = compress_bytes(&input, params);
    assert_eq!(features_of(&archive) & crate::feature::COMPACT_NAMES, 0);
    let index = Index::read(io::Cursor::new(&archive[..])).unwrap();
    for r in index.byte_ranges(&[1, 2], Stream::Names).unwrap() {
        assert!(!fqxv_tokenizer::is_compact(&archive[r.start as usize..]));
    }
}

/// Reads with a UUID, a run id and a move table in their names.
fn nanopore_reads(n: usize, mate: u8, len: usize) -> Vec<u8> {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state.wrapping_mul(0x2545_F491_4F6C_DD1D)
    };
    let genome: Vec<u8> = (0..4 * len + 4000)
        .map(|_| b"ACGT"[(next() >> 60) as usize % 4])
        .collect();
    let mut out = Vec::new();
    for i in 0..n {
        let (a, b) = (next(), next());
        let id = format!(
            "{:08x}-{:04x}-{:04x}-{:04x}-{:012x}",
            a >> 32,
            a >> 16 & 0xffff,
            a & 0xffff,
            b >> 48,
            b & 0xffff_ffff_ffff
        );
        let moves: String = (0..20 + b % 20)
            .map(|k| if (a ^ b) >> k & 3 == 0 { ",1" } else { ",0" })
            .collect();
        let run = "ebfe2afa-b410-4c4a-a1a0-bec2df5d2c77";
        let name = format!(
            "@{id}/{mate}\tch:i:{}\tRG:Z:{run}\tmv:B:c,6{moves}\n",
            i % 97
        );
        out.extend_from_slice(name.as_bytes());
        let at = (next() >> 20) as usize % (genome.len() - len);
        let seq = &genome[at..at + len];
        out.extend_from_slice(seq);
        out.extend_from_slice(b"\n+\n");
        // Qualities that follow the bases pay for a quality table.
        out.extend(seq.iter().map(|&b| {
            let by_base = usize::from(b == b'C') + 2 * usize::from(b == b'G');
            let odd = (next() >> 20) as usize % 48;
            b"F:,#"[if odd < 4 { odd } else { by_base }]
        }));
        out.push(b'\n');
    }
    out
}

#[test]
fn name_units_are_announced_in_every_layout() {
    use super::shared_tests::{interleaved, unpack};
    const BITS: u64 = crate::feature::COMPACT_NAMES | crate::feature::NAME_UNITS;
    let pack = |files: &[Vec<u8>], params: Params| {
        let mut out = Vec::new();
        if let [file] = files {
            compress_auto(&file[..], &mut out, params).expect("compress");
            return out;
        }
        let readers = files
            .iter()
            .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>);
        compress_multi(readers.collect(), &mut out, params).expect("compress");
        out
    };
    let short = [nanopore_reads(1500, 1, 50), nanopore_reads(1500, 2, 50)];
    let long = [nanopore_reads(500, 1, 700)];
    let params = || Params {
        block_reads: 400,
        ..Params::default()
    };
    let shared = Params {
        shared_reference: Some(SharedReference::default()),
        static_quality: true,
        ..params()
    };
    let sealed = |p: Params| Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"pw".to_vec(),
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..p
    };
    let reorder = Params {
        reorder: true,
        keep_order: true,
        ..params()
    };
    // Reads that overlap, with the names of the others.
    let overlapping = {
        let named = nanopore_reads(1000, 1, 50);
        let mut names = named.split(|&b| b == b'\n').step_by(4);
        let (reads, mut out) = (dealt_longreads(30), Vec::new());
        for (i, line) in reads.split_inclusive(|&b| b == b'\n').enumerate() {
            match i % 4 {
                0 => {
                    out.extend_from_slice(names.next().unwrap());
                    out.push(b'\n');
                }
                _ => out.extend_from_slice(line),
            }
        }
        [out]
    };
    let grouped = grouped_params(2);
    let cases = [
        ("plain", &short[..1], params()),
        ("pairs", &short[..], params()),
        ("shared", &short[..], shared.clone()),
        ("encrypted shared", &short[..], sealed(shared)),
        ("reorder", &short[..], reorder),
        ("long", &long[..], params()),
        ("grouped", &overlapping[..], grouped.clone()),
        ("encrypted grouped", &overlapping[..], sealed(grouped)),
    ];
    for (what, files, params) in cases {
        let input = interleaved(files);
        let read = |a: &[u8]| {
            if params.encrypt.is_none() {
                return unpack(a).expect("decompress");
            }
            let mut out = Vec::new();
            decompress(a, &mut out, decode_opts(2, b"pw")).expect("decompress");
            out
        };
        let new = pack(files, params.clone());
        let without = Params {
            name_units: Some(false),
            ..params.clone()
        };
        let old = pack(files, without);
        assert_eq!(features_of(&old) & crate::feature::NAME_UNITS, 0, "{what}");
        // Smaller names can make another layout of long reads the smallest.
        let others = !(BITS | crate::feature::GROUPED | crate::feature::GLOBAL_REFERENCE);
        assert_eq!(
            features_of(&new) & others,
            features_of(&old) & others,
            "{what}"
        );
        assert_ne!(features_of(&new) & crate::feature::NAME_UNITS, 0, "{what}");
        let is_grouped = features_of(&new) & crate::feature::GROUPED != 0;
        assert_eq!(is_grouped, what.ends_with("grouped"), "{what}");
        assert!(new.len() < old.len(), "{what}");
        assert!(read(&new) == input, "{what}");
        assert!(read(&old) == input, "{what}");
        if params.encrypt.is_none() {
            let threads = Params {
                threads: 1,
                ..params.clone()
            };
            assert!(pack(files, threads) == new, "{what}: threads");
        }
        // Names that every release reads.
        let oldest = Params {
            compact_names: Some(false),
            ..params.clone()
        };
        assert_eq!(features_of(&pack(files, oldest)) & BITS, 0, "{what}");
    }
}

#[test]
fn name_units_are_used_only_if_they_pay() {
    // Too few reads to matter, and names without any.
    let few = nanopore_reads(3, 1, 50);
    let other = flowcell_reads(20_000, 1);
    for input in [&few[..], &other] {
        let archive = compress_bytes(input, Params::default());
        assert_eq!(features_of(&archive) & crate::feature::NAME_UNITS, 0);
    }
    // Allowed, but of no use: the names are the same bytes as without.
    let names = |name_units| {
        let params = Params {
            compact_names: Some(true),
            name_units: Some(name_units),
            ..Params::default()
        };
        let archive = compress_bytes(&other, params);
        let index = Index::read(io::Cursor::new(&archive[..])).unwrap();
        let r = index.byte_ranges(&[0], Stream::Names).unwrap()[0].clone();
        archive[r.start as usize..r.end as usize].to_vec()
    };
    assert!(names(true) == names(false));
}

/// One archive of every layout, and the options that make it.
fn every_layout() -> Vec<(&'static str, Vec<u8>, Params)> {
    let short = synth_reads(300, 80, b'I');
    let (deep, deep_params) = reference_wins_fixture();
    let shared = super::shared_tests::files(1, 3000, 5).remove(0);
    let plain = Params {
        threads: 2,
        block_reads: 100,
        ..Params::default()
    };
    let sealed = Params {
        encrypt: Some(encrypt_params(SEALED)),
        ..plain.clone()
    };
    vec![
        ("empty", Vec::new(), plain.clone()),
        ("plain", short.clone(), plain),
        ("sealed", short.clone(), sealed),
        ("grouped", dealt_longreads(30), grouped_params(2)),
        ("sealed grouped", dealt_longreads(30), sealed_params(2)),
        ("reference", deep, deep_params(2)),
        ("shared", shared, super::shared_tests::params()),
    ]
}

/// What an archive with `params` and metadata has to be compared with, and itself.
fn with_metadata(input: &[u8], params: &Params, m: &Metadata) -> (Vec<u8>, Vec<u8>) {
    let write = |metadata: Option<MetadataSource>| {
        let params = Params {
            metadata,
            ..params.clone()
        };
        let mut out = Vec::new();
        let stats = compress_auto(input, &mut out, params).unwrap();
        assert_eq!(stats.out_bytes, out.len() as u64);
        out
    };
    (write(None), write(Some(m.clone().into())))
}

fn some_metadata() -> Metadata {
    Metadata {
        sources: vec![SourceFile {
            name: Some("secret_name.fastq.gz".into()),
            text: Some(Checksum {
                bytes: 12,
                hash: [3; 16],
            }),
            ..SourceFile::default()
        }],
        user: Some(r#"{"tissue": "liver"}"#.into()),
    }
}

#[test]
fn every_layout_keeps_metadata_beside_the_same_reads() {
    let m = some_metadata();
    let opts = DecodeOptions {
        threads: 2,
        password: Some(SEALED.to_vec()),
        ..DecodeOptions::default()
    };
    for (what, input, params) in every_layout() {
        let (without, with) = with_metadata(&input, &params, &m);
        let read = |a: &[u8]| read_metadata(io::Cursor::new(a), opts.clone());
        assert_eq!(read(&without).unwrap(), None, "{what}");
        assert_eq!(read(&with).unwrap().as_ref(), Some(&m), "{what}");
        assert_eq!(features_of(&with), features_of(&without), "{what}");

        let mut out = Vec::new();
        decompress(&with[..], &mut out, opts.clone()).unwrap();
        assert!(out == input, "{what}");
        verify(io::Cursor::new(&with), opts.clone()).unwrap();
        let report = verify_report(&in_a_file(&with), false, opts.clone()).unwrap();
        assert!(report.passed(), "{what}: {report:?}");
        verify_quick(&in_a_file(&with), 2).unwrap();
        let (a, b) = (
            inspect(io::Cursor::new(&without)).unwrap(),
            inspect(io::Cursor::new(&with)).unwrap(),
        );
        assert_eq!((a.reads, a.blocks), (b.reads, b.blocks), "{what}");
        assert_eq!(a.seq_bytes, b.seq_bytes, "{what}");

        let mut out = Vec::new();
        let found = decompress_recover(io::Cursor::new(&with), &mut out, opts.clone()).unwrap();
        assert!(out == input, "{what}: recovery {found:?}");

        if params.encrypt.is_some() {
            assert!(!contains_sub(&with, b"secret_name"), "{what}");
            let err = read_metadata(io::Cursor::new(&with), 1).unwrap_err();
            assert!(matches!(err, Error::PasswordRequired), "{what}: {err}");
        }
    }
}

#[test]
fn the_clustered_layout_keeps_metadata_at_its_end() {
    let m = some_metadata();
    let input = synth_reads(300, 80, b'I');
    let params = |metadata| Params {
        reorder: true,
        keep_order: true,
        threads: 2,
        metadata,
        ..Params::default()
    };
    let without = compress_reorder_clustered(&input, params(None));
    let with = compress_reorder_clustered(&input, params(Some(m.clone().into())));
    assert_eq!(read_metadata(io::Cursor::new(&without), 1).unwrap(), None);
    assert_eq!(read_metadata(io::Cursor::new(&with), 1).unwrap(), Some(m));
    let mut out = Vec::new();
    decompress(&with[..], &mut out, 2).unwrap();
    assert!(out == input);
    verify(io::Cursor::new(&with), 2).unwrap();
    inspect(io::Cursor::new(&with)).unwrap();

    // Losing it, or part of it, is noticed and costs no reads. The header's record of it
    // takes the other three bytes.
    for cut in [1, 30, with.len() - without.len() - 3] {
        let cut = &with[..with.len() - cut];
        assert!(read_metadata(io::Cursor::new(cut), 1).is_err());
        assert!(verify(io::Cursor::new(cut), 2).is_err());
        let mut out = Vec::new();
        decompress(cut, &mut out, 2).unwrap();
        assert!(out == input);
    }
}

#[test]
fn damaged_metadata_is_noticed_and_costs_no_reads() {
    let m = some_metadata();
    let input = synth_reads(300, 80, b'I');
    let (_, archive) = with_metadata(&input, &Params::default(), &m);
    let end = super::shared_tests::footer_of(&archive).start as usize;
    let len = u32::from_le_bytes(archive[end - 8..end - 4].try_into().unwrap()) as usize;
    for at in end - len..end {
        let mut bad = archive.clone();
        bad[at] ^= 0x10;
        assert!(read_metadata(io::Cursor::new(&bad), 1).is_err(), "{at}");
        assert!(verify_quick(&in_a_file(&bad), 1).is_err(), "{at}");
        let report = verify_report(&in_a_file(&bad), true, 1).unwrap();
        let failed: Vec<_> = report.checks.iter().filter(|c| !c.ok).collect();
        assert_eq!(failed.len(), 1, "{at}");
        assert_eq!(failed[0].name, "source metadata");
        let mut out = Vec::new();
        decompress(&bad[..], &mut out, 1).unwrap();
        assert!(out == input, "{at}");
    }
}

/// The statistics as they follow from the text `decompress` writes, one byte at a time.
fn stats_of_text(text: &[u8]) -> ContentStats {
    let mut s = ContentStats::default();
    let mut lines = text.split(|&b| b == b'\n');
    while let (Some(_), Some(seq), Some(_), Some(qual)) =
        (lines.next(), lines.next(), lines.next(), lines.next())
    {
        let len = seq.len() as u32;
        s.min_len = if s.reads == 0 {
            len
        } else {
            s.min_len.min(len)
        };
        s.max_len = s.max_len.max(len);
        s.reads += 1;
        s.bases += u64::from(len);
        for &b in seq {
            match b {
                b'A' => s.a += 1,
                b'C' => s.c += 1,
                b'G' => s.g += 1,
                b'T' => s.t += 1,
                b'N' => s.n += 1,
                _ => s.other += 1,
            }
        }
        for &b in qual {
            let phred = usize::from(b - 33);
            s.qual_sum += phred as u64;
            s.qual_hist[phred] += 1;
        }
    }
    s
}

#[test]
fn content_stats_match_the_decompressed_text_in_every_layout() {
    use super::shared_tests::{files, interleaved, params as shared, unpack};
    let short = files(2, 3000, 7);
    let long = [nanopore_reads(300, 1, 900)];
    let plain = || Params {
        block_reads: 500,
        ..Params::default()
    };
    let reorder = |keep_order| Params {
        reorder: true,
        keep_order,
        ..plain()
    };
    let cases: [(&str, &[Vec<u8>], Params); 6] = [
        ("plain", &short, plain()),
        ("shared", &short, shared()),
        ("reorder, order kept", &short, reorder(true)),
        ("reorder, order dropped", &short[..1], reorder(false)),
        ("long", &long, plain()),
        ("empty", &[Vec::new()], plain()),
    ];
    for (what, files, params) in cases {
        let mut archive = Vec::new();
        let readers = files
            .iter()
            .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>);
        compress_multi(readers.collect(), &mut archive, params).expect("compress");
        let text = unpack(&archive).expect("decompress");
        let expected = stats_of_text(&text);
        assert_eq!(expected, stats_of_text(&interleaved(files)), "{what}");
        for threads in [1, 4] {
            let got = content_stats(&archive[..], threads).expect("stats");
            assert_eq!(got, expected, "{what}, {threads} threads");
        }
    }

    // Blocks of a grouped archive hold reads out of order.
    let input = dealt_longreads(60);
    let archive = grouped_archive(&input);
    assert_eq!(
        content_stats(&archive[..], 4).expect("stats"),
        stats_of_text(&input)
    );
}

#[test]
fn levels_keep_their_settings() {
    let of = |level| {
        let p = Params::for_level(level);
        let hash = (p.seq_hash_order, p.seq_hash_bits);
        let tile = (p.tile_band, p.tile_max_refs);
        (p.seq_order, hash, p.block_reads >> 10, tile)
    };
    let expected = [
        (6, (0, 0), 128, (256, 1)),
        (7, (0, 0), 128, (256, 1)),
        (8, (0, 0), 128, (256, 1)),
        (9, (0, 0), 256, (256, 1)),
        (10, (0, 0), 256, (256, 1)),
        (11, (0, 0), 1024, (256, 1)),
        (11, (0, 0), 1024, (256, 1)),
        (11, (0, 0), 2048, (256, 2)),
        (11, (13, 25), 2048, (256, 4)),
        (11, (13, 25), 4096, (768, 4)),
        (11, (13, 25), 4096, (768, 4)),
    ];
    for (level, expected) in expected.into_iter().enumerate() {
        assert_eq!(of(level as u8), expected, "level {level}");
    }
}

/// Nine bytes can claim any number of bases, so what a block may hold bounds them too.
#[test]
fn an_order_k_stream_cannot_claim_more_than_a_block_holds() {
    let claim = |lens: &[u32]| {
        // Version, order and no hashed tier.
        let mut s = vec![SEQ_METHOD_ORDERK, 1, 4, 0, 0];
        fqxv_bytes::write_lens(&mut s, lens);
        fqxv_bytes::write_varint(&mut s, 0); // no exceptions
        s.resize(s.len() + (1 << 20), 0x5a);
        decode_sequence_stream(&s, None).unwrap_err().to_string()
    };
    let e = claim(&[1 << 30, 1 << 30, 1]);
    assert!(e.contains("more bases than expected"), "{e}");
}

/// A fuzzer's favourite: one length of a small block raised to hundreds of megabases.
/// The decoders used to go on for minutes past the end of their payloads.
#[test]
fn a_block_whose_lengths_outrun_its_streams_is_refused() {
    let lens = [100u32, 200_000_000, 100];
    let mut seq = vec![SEQ_METHOD_ORDERK, 1, 4, 0, 0];
    fqxv_bytes::write_lens(&mut seq, &lens);
    fqxv_bytes::write_varint(&mut seq, 0);
    seq.resize(seq.len() + 40_000, 0x5a);
    let e = decode_sequence_stream(&seq, None).unwrap_err().to_string();
    assert!(e.contains("payload ends"), "{e}");

    // Version, no binning, positional contexts, two symbols.
    let mut qual = vec![2, 0, 0, 2, b'#', b'F'];
    fqxv_bytes::write_lens(&mut qual, &lens);
    qual.resize(qual.len() + 80, 0x5a);
    let e = decode_block_quality(&qual, &[], None)
        .unwrap_err()
        .to_string();
    assert!(e.contains("payload ends"), "{e}");
}

#[test]
fn ungrouped_nanopore_coded_from_the_spool_matches_the_buffered_layout() {
    let input = make_long_reads(12, 2048);
    let params = Params {
        platform: Some(Platform::Nanopore),
        block_reads: 5,
        spool: on_disk(),
        ..Params::default()
    };
    let mut spooled = Vec::new();
    compress_grouped(&input[..], &mut spooled, params.clone(), Platform::Nanopore).unwrap();
    let mut buffered = Vec::new();
    compress_buffered(&input, &mut buffered, params, 1).unwrap();
    assert_eq!(features_of(&spooled) & crate::feature::GROUPED, 0);
    assert!(spooled == buffered);
}
