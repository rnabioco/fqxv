//! Tests of the shared-reference layout.

use super::*;
use fqxv_shortref::{Encoder, Reads};
use std::io::Cursor as IoCursor;
use std::sync::Arc;

pub(super) struct Rng(pub(super) u64);

impl Rng {
    pub(super) fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    pub(super) fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    pub(super) fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

fn settings() -> SharedReference {
    SharedReference {
        first_chunk_spots: 1500,
        chunk_spots: 500,
        rewrite_after: vec![1500, 3000],
        // As in most archives there are: several extensions, and rewrites.
        build_first_spots: 0,
        ..SharedReference::default()
    }
}

pub(super) fn params() -> Params {
    Params {
        block_reads: 500,
        threads: 2,
        shared_reference: Some(settings()),
        ..Params::default()
    }
}

/// `g` files of `spots` reads each, from one genome. Lengths vary, some bases are
/// unusual, and some reads are from nowhere.
pub(super) fn files(g: usize, spots: usize, seed: u64) -> Vec<Vec<u8>> {
    let mut r = Rng(seed);
    let genome = r.bases(20_000 * g);
    let mut out = vec![Vec::new(); g];
    for i in 0..spots {
        for (j, f) in out.iter_mut().enumerate() {
            let len = if i % 9 == 0 { r.below(100) } else { 100 };
            let at = r.below(genome.len() - 100);
            let mut s = genome[at..at + len].to_vec();
            if i % 40 == 0 {
                s = r.bases(len);
            }
            if i % 31 == 0 && len > 20 {
                s[5] = b'N';
                s[6] = b'.';
                s[10..15].make_ascii_lowercase();
            }
            let q: Vec<u8> = (0..len).map(|_| b"5?IIIIII"[r.below(8)]).collect();
            f.extend_from_slice(format!("@r:{i} {}:N:0\n", j + 1).as_bytes());
            f.extend_from_slice(&s);
            f.extend_from_slice(b"\n+\n");
            f.extend_from_slice(&q);
            f.push(b'\n');
        }
    }
    out
}

pub(super) fn interleaved(files: &[Vec<u8>]) -> Vec<u8> {
    let records: Vec<Vec<&[u8]>> = files
        .iter()
        .map(|f| f.split_inclusive(|&b| b == b'\n').collect())
        .collect();
    (0..records[0].len() / 4)
        .flat_map(|i| records.iter().flat_map(move |f| &f[4 * i..4 * i + 4]))
        .flat_map(|l| l.iter().copied())
        .collect()
}

pub(super) fn pack(files: &[Vec<u8>], params: Params) -> Vec<u8> {
    let mut out = Vec::new();
    let readers = files
        .iter()
        .map(|f| Box::new(&f[..]) as Box<dyn Read + Send>)
        .collect();
    let stats = compress_multi(readers, &mut out, params).unwrap();
    assert_eq!(stats.out_bytes, out.len() as u64);
    out
}

pub(super) fn unpack(archive: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    decompress(archive, &mut out, 2)?;
    Ok(out)
}

pub(super) fn is_shared(archive: &[u8]) -> bool {
    peek(archive).unwrap().shared_reference
}

pub(super) fn footer_of(archive: &[u8]) -> Footer {
    let mut r = IoCursor::new(archive);
    let header = read_header(&mut r).unwrap();
    read_footer(&mut r, &header).unwrap()
}

/// The archive's frames and blocks as they lie on disk, with what is before and after.
pub(super) fn pieces(archive: &[u8]) -> (Vec<u8>, Vec<Vec<u8>>, Vec<u8>) {
    let footer = footer_of(archive);
    let mut starts: Vec<usize> = footer.groups.iter().map(|g| g.0 as usize).collect();
    starts.extend(footer.frames.iter().flatten().map(|f| f.offset as usize));
    starts.sort_unstable();
    let last = *starts.last().unwrap();
    // The last one is a block.
    let len = u64::from_le_bytes(archive[last + 4..last + 12].try_into().unwrap());
    let end = last + FRAME_HEAD_LEN + len as usize;
    let first = starts[0];
    let ends = starts[1..].iter().copied().chain([end]);
    let mid = starts.iter().zip(ends);
    let mid = mid.map(|(&a, b)| archive[a..b].to_vec()).collect();
    (archive[..first].to_vec(), mid, archive[end..].to_vec())
}

pub(super) fn is_frame(piece: &[u8]) -> bool {
    piece.starts_with(&FRAME_MAGIC)
}

/// Where the payload of a frame or a block is in its piece.
pub(super) fn payload_of(piece: &[u8]) -> std::ops::Range<usize> {
    let start = if is_frame(piece) {
        FRAME_HEAD
    } else {
        FRAME_HEAD_LEN
    };
    let len = u64::from_le_bytes(piece[4..12].try_into().unwrap());
    start..start + len as usize
}

/// Make a piece's checksum right again.
pub(super) fn fix_crc(piece: &mut [u8]) {
    let crc = crc32c(&piece[payload_of(piece)]);
    piece[12..16].copy_from_slice(&crc.to_le_bytes());
}

pub(super) fn join(head: &[u8], mid: &[Vec<u8>], tail: &[u8]) -> Vec<u8> {
    [head, &mid.concat(), tail].concat()
}

/// [`join`] of pieces that are not those of `of`, with the terminator and a footer
/// that lists the blocks among them.
pub(super) fn refoot(of: &[u8], head: &[u8], mid: &[Vec<u8>]) -> Vec<u8> {
    let mut footer = footer_of(of);
    footer.groups.clear();
    footer.stream_locs.clear();
    footer.total_reads = 0;
    let mut out = head.to_vec();
    for p in mid {
        if !is_frame(p) {
            let n = BlockView::parse(&p[payload_of(p)]).unwrap().n_reads;
            let offset = out.len() as u64;
            footer.groups.push((offset, n as u32));
            footer.stream_locs.push(
                [StreamLoc {
                    offset,
                    ..StreamLoc::default()
                }; 3],
            );
            footer.total_reads += n as u64;
        }
        out.extend_from_slice(p);
    }
    out.extend_from_slice(&BLOCK_MAGIC);
    out.extend_from_slice(&0u64.to_le_bytes());
    let offset = out.len() as u64;
    let body = footer.body_bytes();
    out.extend_from_slice(&body);
    out.extend_from_slice(&crc32c(&body).to_le_bytes());
    out.extend_from_slice(&offset.to_le_bytes());
    out.extend_from_slice(&FOOTER_MAGIC);
    out
}

#[test]
fn round_trips_for_every_group_size() {
    for g in 1..=4 {
        let input = files(g, 4000, g as u64);
        let whole = interleaved(&input);
        let archive = pack(&input, params());
        assert!(is_shared(&archive), "group {g}");
        let frames = footer_of(&archive).frames.unwrap();
        let count = |k: FrameKind| frames.iter().filter(|f| f.kind == k as u8).count();
        assert!(count(FrameKind::Extend) >= 5);
        assert_eq!(count(FrameKind::Extend), count(FrameKind::Literals));
        assert!(count(FrameKind::Rewrite) >= 1);
        for threads in [1, 5] {
            let mut out = Vec::new();
            decompress(&archive[..], &mut out, threads).unwrap();
            assert!(out == whole, "group {g}");
        }
        let mut split = vec![Vec::new(); g];
        decompress_split(&archive[..], &mut split, 2).unwrap();
        assert!(split == input);

        // The same reads from one interleaved stream.
        let mut one = Vec::new();
        compress_interleaved(&whole[..], &mut one, params(), g as u8).unwrap();
        assert!(one == archive);
        let mut auto = Vec::new();
        compress_auto(&whole[..], &mut auto, params()).unwrap();
        assert!(unpack(&auto).unwrap() == whole);
        assert!(is_shared(&auto));
    }
}

/// [`params`], with the reference built from the first `spots` spots before coding.
fn building_first(spots: u64) -> Params {
    let mut p = params();
    p.shared_reference = Some(SharedReference {
        build_first_spots: spots,
        ..settings()
    });
    p
}

/// The kinds of the frames of an archive, and the bytes of its extend frames.
fn frames_of(archive: &[u8]) -> (Vec<u8>, Vec<u64>) {
    let frames = footer_of(archive).frames.unwrap();
    let extends = frames.iter().filter(|f| f.kind == FrameKind::Extend as u8);
    let extends = extends.map(|f| f.len).collect();
    (frames.iter().map(|f| f.kind).collect(), extends)
}

#[test]
fn a_reference_built_first_is_stored_once() {
    let rewrites = |kinds: &[u8]| {
        let is = |&&k: &&u8| k == FrameKind::Rewrite as u8;
        kinds.iter().filter(is).count()
    };
    for g in 1..=4 {
        let input = files(g, 6000, 30 + g as u64);
        let whole = interleaved(&input);
        let as_it_comes = frames_of(&pack(&input, params())).1.len();
        // From everything, and from about half: the rest are then coded as they come.
        for spots in [u64::MAX, 2500] {
            let archive = pack(&input, building_first(spots));
            assert!(unpack(&archive).unwrap() == whole, "group {g}, {spots}");
            let (kinds, extends) = frames_of(&archive);
            // The first chunk is cut up as it is coded again.
            assert!(extends.len() > as_it_comes);
            assert!(extends[0] > extends[1..].iter().sum::<u64>());
            // Later reads may still give cause for one, as they do without this.
            assert!(rewrites(&kinds) <= usize::from(spots == 2500));
            for threads in [1, 7] {
                let p = Params {
                    threads,
                    ..building_first(spots)
                };
                assert!(archive == pack(&input, p));
            }
        }
        // The limit on memory ends it too.
        let mut p = building_first(u64::MAX);
        p.shared_reference.as_mut().unwrap().build_first_memory = 1;
        let archive = pack(&input, p);
        assert!(unpack(&archive).unwrap() == whole);
        assert!(archive != pack(&input, building_first(u64::MAX)));
    }
}

/// How many parts the bases of an extend frame are coded in. Its body is
/// `[patches][varint new bases][tokens][varint bases not copied][parts][histogram]`.
fn parts_of(frame: &Frame) -> usize {
    let mut r = Cursor::new(frame.body());
    r.take_stream().unwrap();
    r.varint().unwrap();
    r.take_stream().unwrap();
    let mut left = r.varint().unwrap() as usize;
    let mut parts = 0;
    while left > 0 {
        left -= fqxv_seq::stated_bases(r.take_stream().unwrap()).unwrap();
        parts += 1;
    }
    parts
}

/// A part holds at least 2^24 bases, more than any other test or fixture stores, so all of
/// those have one. This genome is just large enough to need two.
#[test]
fn a_reference_in_several_parts_decodes() {
    let genome = Rng(77).bases((1 << 24) + 400_000);
    let mut input = Vec::new();
    for (i, s) in genome.windows(150).step_by(100).enumerate() {
        input.extend_from_slice(format!("@r:{i}\n").as_bytes());
        input.extend_from_slice(s);
        input.extend_from_slice(b"\n+\n");
        input.resize(input.len() + s.len(), b'I');
        input.push(b'\n');
    }
    let input = [input];
    let archive = pack(
        &input,
        Params {
            threads: 4,
            shared_reference: Some(SharedReference {
                build_first_spots: u64::MAX,
                ..SharedReference::default()
            }),
            ..Params::default()
        },
    );
    assert!(is_shared(&archive));
    let mid = pieces(&archive).1;
    let frames = mid.iter().filter(|p| is_frame(p));
    let frames = frames.map(|p| Frame::parse(p[payload_of(p)].to_vec()).unwrap());
    let extends = frames.filter(|f| f.kind == FrameKind::Extend);
    assert_eq!(extends.map(|f| parts_of(&f)).max(), Some(2));
    assert!(unpack(&archive).unwrap() == input[0]);
}

#[test]
fn one_chunk_is_not_coded_again() {
    let input = files(2, 1500, 40);
    let archive = pack(&input, building_first(u64::MAX));
    assert!(is_shared(&archive));
    assert!(archive == pack(&input, params()));
    // One more block, and it is.
    let input = files(2, 1750, 40);
    let archive = pack(&input, building_first(u64::MAX));
    assert!(archive != pack(&input, params()));
    assert!(unpack(&archive).unwrap() == interleaved(&input));
}

#[test]
fn building_first_keeps_every_block_of_the_plain_layout() {
    // Unrelated reads in several chunks, where the reference is refused after the
    // first with the second already taken.
    let mut r = Rng(41);
    let mut noise = Vec::new();
    for i in 0..6000 {
        let s = r.bases(80);
        noise.extend_from_slice(format!("@n{i}\n").as_bytes());
        noise.extend_from_slice(&s);
        noise.extend_from_slice(b"\n+\n");
        noise.extend_from_slice(&[b'I'; 80]);
        noise.push(b'\n');
    }
    let input = std::slice::from_ref(&noise);
    let archive = pack(input, building_first(u64::MAX));
    assert!(!is_shared(&archive));
    assert!(archive == pack(input, params()));
    assert!(unpack(&archive).unwrap() == noise);
}

#[test]
fn a_failure_while_the_reference_is_built_is_reported() {
    // A record cut short in the last of several chunks, and a writer that fails.
    let mut input = files(1, 6000, 42).remove(0);
    let good = input.clone();
    input.truncate(input.len() - 30);
    let run = |input: &[u8], out: &mut dyn Write| {
        compress_multi(
            vec![Box::new(IoCursor::new(input.to_vec()))],
            out,
            building_first(u64::MAX),
        )
    };
    assert!(run(&input, &mut Vec::new()).is_err());
    struct Full(usize);
    impl Write for Full {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            if self.0 < b.len() {
                return Err(io::Error::other("full"));
            }
            self.0 -= b.len();
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    for room in [0, 10_000, 60_000] {
        assert!(matches!(run(&good, &mut Full(room)), Err(Error::Io(_))));
    }
}

#[test]
fn every_selection_reads_the_same_records() {
    let input = files(2, 3000, 7);
    let archive = pack(&input, params());
    let mut full: Vec<Record> = Vec::new();
    decompress_records_select(&archive[..], 2, StreamSelection::ALL, |r| full.push(r)).unwrap();
    assert_eq!(full.len(), 6000);
    for (names, sequence, quality) in [
        (true, false, false),
        (false, true, false),
        (false, false, true),
        (true, false, true),
    ] {
        let sel = StreamSelection {
            names,
            sequence,
            quality,
        };
        let mut some = Vec::new();
        decompress_records_select(&archive[..], 2, sel, |r| some.push(r)).unwrap();
        assert_eq!(some.len(), full.len());
        for (a, b) in some.iter().zip(&full) {
            assert!(!names || a.name == b.name);
            assert!(!sequence || a.seq == b.seq);
            assert!(!quality || a.qual == b.qual);
        }
    }
    let seen = std::sync::Mutex::new(vec![0u8; full.len()]);
    decompress_records_par(
        &archive[..],
        3,
        || (),
        |(), i, r| {
            assert!(r.to_record() == full[i as usize]);
            seen.lock().unwrap()[i as usize] += 1;
            Ok(())
        },
        |(), ()| (),
    )
    .unwrap();
    assert!(seen.into_inner().unwrap().iter().all(|&n| n == 1));
}

#[test]
fn output_does_not_depend_on_threads() {
    let input = files(2, 3000, 8);
    let with = |threads| {
        let p = Params {
            threads,
            ..params()
        };
        pack(&input, p)
    };
    let one = with(1);
    assert!(is_shared(&one));
    assert!(one == with(3) && one == with(8));
}

#[test]
fn input_it_does_not_help_gets_the_plain_layout() {
    let plain = || Params {
        shared_reference: None,
        ..params()
    };
    let mut r = Rng(9);
    // Unrelated reads.
    let mut noise = Vec::new();
    for i in 0..4000 {
        let s = r.bases(80);
        noise.extend_from_slice(format!("@n{i}\n").as_bytes());
        noise.extend_from_slice(&s);
        noise.extend_from_slice(b"\n+\n");
        noise.extend_from_slice(&[b'I'; 80]);
        noise.push(b'\n');
    }
    // Long reads.
    let genome = r.bases(20_000);
    let mut long = Vec::new();
    for i in 0..60 {
        let at = r.below(18_000);
        long.extend_from_slice(format!("@l{i}\n").as_bytes());
        long.extend_from_slice(&genome[at..at + 2000]);
        long.extend_from_slice(b"\n+\n");
        long.extend_from_slice(&[b'I'; 2000]);
        long.push(b'\n');
    }
    // Long reads get the layouts that take the whole input.
    let buffered = Params {
        reorder: true,
        ..plain()
    };
    let archive = pack(std::slice::from_ref(&long), params());
    assert!(!is_shared(&archive));
    assert!(archive == pack(std::slice::from_ref(&long), buffered));
    assert!(unpack(&archive).unwrap() == long);
    for input in [noise, Vec::new(), b"@one\nACGT\n+\nIIII\n".to_vec()] {
        let archive = pack(std::slice::from_ref(&input), params());
        assert!(!is_shared(&archive));
        assert!(archive == pack(std::slice::from_ref(&input), plain()));
        assert!(unpack(&archive).unwrap() == input);
    }
    // Five reads per spot are too many.
    let wide = files(5, 400, 10);
    assert!(pack(&wide, params()) == pack(&wide, plain()));
}

#[test]
fn damage_is_an_error() {
    let input = files(2, 2500, 11);
    let whole = interleaved(&input);
    let archive = pack(&input, params());
    let (head, mid, tail) = pieces(&archive);
    assert!(join(&head, &mid, &tail) == archive);

    let frames = footer_of(&archive).frames.unwrap();
    let in_parity = |at: usize| {
        frames.iter().any(|f| {
            let start = f.offset + FRAME_HEAD as u64 + f.len;
            (start..start + parity_len(f.len)).contains(&(at as u64))
        })
    };
    // One bit, anywhere in the block region.
    let mut r = Rng(12);
    let region = head.len()..archive.len() - tail.len();
    for _ in 0..150 {
        let mut bad = archive.clone();
        let at = region.start + r.below(region.len());
        bad[at] ^= 1 << r.below(8);
        // Decoding does not look at parity.
        match unpack(&bad) {
            Ok(got) => assert!(in_parity(at) && got == whole),
            Err(_) => assert!(!in_parity(at)),
        }
        assert!(verify(IoCursor::new(&bad), 1).is_err());
    }
    // Cut short.
    for _ in 0..40 {
        let cut = region.start + r.below(region.len());
        match unpack(&archive[..cut]) {
            Ok(got) => assert!(whole.starts_with(&got)),
            Err(_) => continue,
        }
    }
    // Frames lost, repeated and exchanged, each intact in itself.
    for i in (0..mid.len()).filter(|&i| is_frame(&mid[i])) {
        let mut lost = mid.clone();
        lost.remove(i);
        assert!(
            unpack(&join(&head, &lost, &tail)).is_err(),
            "frame {i} lost"
        );
        let mut twice = mid.clone();
        twice.insert(i, mid[i].clone());
        assert!(unpack(&join(&head, &twice, &tail)).is_err());
        let mut swapped = mid.clone();
        swapped.swap(i, i + 1);
        assert!(unpack(&join(&head, &swapped, &tail)).is_err());
    }
}

#[test]
fn damage_past_the_checksums_is_an_error_too() {
    // As a hostile writer would leave it: every CRC right.
    let input = files(2, 2500, 23);
    let whole = interleaved(&input);
    let (head, mid, tail) = pieces(&pack(&input, params()));
    let mut r = Rng(24);
    for _ in 0..400 {
        let mut mid = mid.clone();
        let i = r.below(mid.len());
        let payload = payload_of(&mid[i]);
        let p = &mut mid[i];
        // Half of the time near the front, where the lengths and counts are.
        let (start, span) = (payload.start, payload.len());
        let span = if r.below(2) == 0 { span.min(80) } else { span };
        for _ in 0..1 + r.below(3) {
            p[start + r.below(span)] = r.next() as u8;
        }
        fix_crc(p);
        if let Ok(got) = unpack(&join(&head, &mid, &tail)) {
            assert!(got == whole, "piece {i} decoded wrong");
        }
    }
}

#[test]
fn a_frame_of_another_archive_is_refused() {
    let a = pack(&files(2, 2500, 13), params());
    let b = pack(&files(2, 2500, 14), params());
    let ((head, a, tail), (_, b, _)) = (pieces(&a), pieces(&b));
    let last = |p: &[Vec<u8>]| {
        (0..p.len())
            .rfind(|&i| is_frame(&p[i]) && p[i][FRAME_HEAD] == FrameKind::Extend as u8)
            .unwrap()
    };
    let mut mixed = a.clone();
    mixed[last(&a)] = b[last(&b)].clone();
    assert!(matches!(
        unpack(&join(&head, &mixed, &tail)),
        Err(Error::Malformed(
            "reference frame does not follow from the ones before it"
        ))
    ));
}

#[test]
fn parity_of_any_length_is_skipped() {
    let input = files(1, 2500, 15);
    let archive = pack(&input, params());
    let (head, mut mid, _) = pieces(&archive);
    for p in mid.iter_mut().filter(|p| is_frame(p)) {
        p.truncate(payload_of(p).end);
        p[FRAME_HEAD - 4..FRAME_HEAD].copy_from_slice(&77u32.to_le_bytes());
        p.extend_from_slice(&[0xa5; 77]);
    }
    assert!(unpack(&refoot(&archive, &head, &mid)).unwrap() == input[0]);
    // None, as written before there was any.
    for p in mid.iter_mut().filter(|p| is_frame(p)) {
        p.truncate(payload_of(p).end);
        p[FRAME_HEAD - 4..FRAME_HEAD].fill(0);
    }
    assert!(unpack(&refoot(&archive, &head, &mid)).unwrap() == input[0]);
}

#[test]
fn unknown_frames_ask_for_an_upgrade() {
    let archive = pack(&files(1, 2500, 16), params());
    let (head, mid, tail) = pieces(&archive);
    for (at, value) in [(0, 9u8), (1, 2)] {
        let mut mid = mid.clone();
        mid[0][FRAME_HEAD + at] = value;
        fix_crc(&mut mid[0]);
        let e = unpack(&join(&head, &mid, &tail)).unwrap_err();
        assert!(matches!(e, Error::UnsupportedMethod { .. }), "{e}");
        assert!(e.to_string().contains("upgrade fqxv"), "{e}");
    }
}

#[test]
fn the_reference_limit_is_enforced() {
    let archive = pack(&files(1, 2500, 17), params());
    let with = |max_reference| {
        let opts = DecodeOptions {
            max_reference: Some(max_reference),
            threads: 2,
            ..DecodeOptions::default()
        };
        decompress(&archive[..], io::sink(), opts)
    };
    assert!(with(1 << 20).is_ok());
    assert!(matches!(with(5000), Err(Error::Shortref(_))));
}

#[test]
fn the_bit_goes_with_nothing_else() {
    let archive = pack(&files(2, 2500, 18), params());
    let refused = |at: usize, value: u8| {
        let mut bad = archive.clone();
        bad[at] = value;
        let crc = crc32c(&bad[..HEADER_PREFIX_LEN]);
        bad[HEADER_PREFIX_LEN..HEADER_LEN].copy_from_slice(&crc.to_le_bytes());
        let e = unpack(&bad).unwrap_err();
        assert!(e.to_string().contains("upgrade fqxv"), "{at} {value}: {e}");
    };
    assert_eq!(archive[6], 8);
    for bits in [9, 12, 24] {
        refused(6, bits);
    }
    refused(16, FLAG_PLUS_NORMALIZED | FLAG_GLOBAL_REFERENCE);
    refused(17, 5);
}

#[test]
fn literals_may_come_chunks_ahead() {
    // The layout a later writer may use: the literals of all chunks first.
    let spots = 600;
    let input = files(2, 3 * spots, 19);
    let whole = interleaved(&input);
    let mut fq = &whole[..];
    let mut blocks = Vec::new();
    for _ in 0..3 {
        let mut b = RawBlock::default();
        let (mut d, mut s, mut q) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..2 * spots {
            assert!(read_raw_record(&mut fq, &mut d, &mut s, &mut q).unwrap());
            b.push_raw(&d, &s, &q);
        }
        blocks.push(b);
    }
    let mut enc = Encoder::new(fqxv_shortref::Params::default()).unwrap();
    let coded: Vec<_> = blocks
        .iter()
        .map(|b| {
            let reads = Reads::new(b.seq.clone(), &b.lens, 2).unwrap();
            enc.encode_chunk(&reads, &[], &[spots]).unwrap()
        })
        .collect();

    let params = Params::default();
    let mut archive = Vec::new();
    let mut out = CrcWriter::new(&mut archive);
    let prefix = HeaderPrefix {
        seq_order: 11,
        binning: 0,
        flags: FLAG_PLUS_NORMALIZED,
        group_size: 2,
        platform: Platform::Illumina,
        required_features: crate::feature::SHARED_REFERENCE,
    };
    let mut header = Vec::new();
    let at = write_header_prefix(&mut header, &prefix, &[]).unwrap();
    out.write_all(&header).unwrap();
    let mut index = FooterIndex::new_at(at);
    let (mut stats, mut chain) = (Stats::default(), Chain::default());
    let mut pieces = Vec::new();
    for c in coded {
        let body = c.literals.encode(|_| false).unwrap();
        let (ix, st) = (&mut index, &mut stats);
        chain
            .write(&mut out, FrameKind::Literals, &body, None, ix, st)
            .unwrap();
        pieces.push((c.extend, c.blocks));
    }
    for (i, ((extend, slices), b)) in pieces.iter().zip(&blocks).enumerate() {
        let (ix, st) = (&mut index, &mut stats);
        chain
            .write(&mut out, FrameKind::Extend, extend, None, ix, st)
            .unwrap();
        let refs = BlockRefs {
            digest: chain.digest,
            literals: i as u32,
            first_slice: 0,
        };
        let seq = refs.stream(&slices[0], &[b.seq.len() as u64]).unwrap();
        let names = fqxv_tokenizer::encode(&b.header_refs()).unwrap();
        let qual = fqxv_fqzcomp::encode(&b.lens, &b.qual, QualityBinning::Lossless).unwrap();
        let digests = content_digests(b, &params);
        let payload = join_block_payload(&digests, b.n_reads(), &names, &seq, &qual).unwrap();
        write_block(&mut out, b.n_reads(), payload, st, ix, None).unwrap();
    }
    write_footer(&mut out, &index, stats.reads, &header, None, None).unwrap();
    for threads in [1, 4] {
        let mut got = Vec::new();
        decompress(&archive[..], &mut got, threads).unwrap();
        assert!(got == whole);
    }
}

#[test]
fn inspect_counts_the_reference() {
    let archive = pack(&files(2, 2500, 20), params());
    let info = inspect(IoCursor::new(&archive)).unwrap();
    let frames = footer_of(&archive).frames.unwrap();
    assert!(info.shared_reference);
    assert_eq!(info.reads, 5000);
    let bytes: u64 = frames.iter().map(|f| f.len).sum();
    assert_eq!(info.reference_bytes, bytes);
    // Without the footer it is found by walking the file.
    let scanned = inspect(IoCursor::new(&archive[..archive.len() - 5])).unwrap();
    assert_eq!(
        (scanned.reads, scanned.blocks, scanned.seq_bytes),
        (info.reads, info.blocks, info.seq_bytes)
    );
    assert_eq!(scanned.reference_bytes, info.reference_bytes);
}

#[test]
fn checks_that_skip_decoding_cover_the_frames() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.fqxv");
    let archive = pack(&files(1, 2500, 21), params());
    let check = |bytes: &[u8]| {
        std::fs::write(&path, bytes).unwrap();
        let open = || std::fs::File::open(&path).unwrap();
        let quick = verify_quick(&open(), 2).is_ok();
        let report = verify_report(&open(), true, 2).unwrap();
        (quick, report.passed())
    };
    assert_eq!(check(&archive), (true, true));
    for f in footer_of(&archive).frames.unwrap() {
        let mut bad = archive.clone();
        bad[f.offset as usize + FRAME_HEAD + 9] ^= 1;
        assert_eq!(check(&bad), (false, false));
    }
}

/// Long reads must come out as they did when `--max` asked for reordering, which long
/// reads skipped.
#[test]
fn long_reads_are_coded_as_under_reorder() {
    let mut r = Rng(12);
    let genome = r.bases(20_000);
    let mut file = |mate: usize| {
        let mut out = Vec::new();
        for i in 0..60 {
            let at = r.below(18_000);
            out.extend_from_slice(format!("@l:{i} {mate}:N:0\n").as_bytes());
            out.extend_from_slice(&genome[at..at + 2000]);
            out.extend_from_slice(b"\n+\n");
            out.extend_from_slice(&[b'I'; 2000]);
            out.push(b'\n');
        }
        out
    };
    let input = [file(1), file(2)];
    for platform in [None, Some(Platform::PacBio), Some(Platform::Nanopore)] {
        let reorder = Params {
            reorder: true,
            shared_reference: None,
            platform,
            ..params()
        };
        let shared = Params {
            platform,
            ..params()
        };
        for files in [&input[..], &input[..1]] {
            let auto = |p: &Params| {
                let mut out = Vec::new();
                compress_auto(&files[0][..], &mut out, p.clone()).unwrap();
                out
            };
            let multi = pack(files, shared.clone());
            assert!(!is_shared(&multi));
            // Nanopore takes the streaming path, which codes the same blocks.
            assert!(multi == pack(files, reorder.clone()), "{platform:?}");
            assert!(auto(&shared) == auto(&reorder), "{platform:?}");
        }
    }
}

/// From four threads up the first chunk's trial runs beside the pool, and chunks are
/// finished while the next is encoded. Neither may show in the bytes, whichever
/// layout wins.
#[test]
fn the_archive_does_not_depend_on_what_runs_beside_what() {
    let genomic = files(2, 4000, 11);
    // Reads from nowhere: no reference is worth storing, so the plain layout wins.
    let mut r = Rng(12);
    let scattered: Vec<u8> = (0..4000)
        .flat_map(|i| {
            let s = r.bases(100);
            [
                format!("@s:{i}\n").as_bytes(),
                &s,
                b"\n+\n",
                &[b'I'; 100],
                b"\n",
            ]
            .concat()
        })
        .collect();
    // As chunks come, with one chunk only, and with the reference built first, from less
    // than all if the blocks held for it take too much.
    let one = |s: &mut SharedReference| s.first_chunk_spots = 1 << 20;
    let first = |s: &mut SharedReference| s.build_first_spots = u64::MAX;
    let some = |s: &mut SharedReference| {
        (s.first_chunk_spots, s.chunk_spots) = (600, 500);
        (s.build_first_spots, s.build_first_memory) = (u64::MAX, 150_000);
    };
    let ways: [&dyn Fn(&mut SharedReference); 4] = [&|_| (), &one, &first, &some];
    // Trials that always have to be run again, sometimes, and never. And text that waits
    // for a turn of its own, or for none.
    let paces = [
        (0, Some(1)),
        (100, Some(60_000)),
        (u32::MAX, None),
        (60, None),
    ];
    for (input, shared) in [(genomic, true), (vec![scattered], false)] {
        for (way, set) in ways.iter().enumerate() {
            for static_quality in [false, true] {
                let with = |threads, (trial_limit, max_waiting)| {
                    let mut p = Params {
                        threads,
                        static_quality,
                        ..params()
                    };
                    let s = p.shared_reference.as_mut().unwrap();
                    set(s);
                    (s.trial_limit, s.max_waiting) = (trial_limit, max_waiting);
                    pack(&input, p)
                };
                let first = with(1, paces[2]);
                assert_eq!(is_shared(&first), shared);
                for threads in [1, 2, 4, 8, 32] {
                    for pace in paces {
                        assert!(
                            with(threads, pace) == first,
                            "{threads} threads, shared {shared}, way {way}, {pace:?}"
                        );
                    }
                }
                assert!(unpack(&first).unwrap() == interleaved(&input));
            }
        }
    }
}

/// What a trial says holds for the limit it is asked about, whatever it had got to by then.
#[test]
fn a_trial_answers_for_the_limit_it_is_asked_about() {
    let mut r = Rng(5);
    let seq = r.bases(50_000);
    let lens = Arc::new(vec![100; 500]);
    let (p, platform) = (params(), Platform::Unknown);
    let whole = alone(&lens, &seq, &p, platform).unwrap();
    let seq = Arc::new(PackedBases::new(seq));
    let n = whole.len();
    for guess in [0, n / 2, n, 2 * n, usize::MAX] {
        for limit in [0, n / 3, n / 2, n - 1, n, 3 * n, usize::MAX] {
            // Asked before it begins, after its first run, and after all of them.
            for runs in 0..3 {
                let (trial, job) = Trial::new(&lens, &seq, guess);
                let mut job = Some(job);
                for _ in 0..runs {
                    job = job.and_then(|j| j.run(&p, platform));
                }
                let begun_over = runs == 1 && guess < n;
                assert_eq!(job.is_some(), runs == 0 || begun_over, "{guess} {limit}");
                let known = trial.finish(limit).unwrap();
                let case = format!("guess {guess}, limit {limit}, {runs} runs of {n}");
                match &known {
                    Some(Some(coded)) => assert!(*coded == whole, "{case}"),
                    Some(None) => assert!(limit < n, "{case}"),
                    None => assert!(job.is_some(), "{case}"),
                }
                // It is known if the last run got that far.
                let told = job.is_none() || begun_over && limit <= guess;
                assert_eq!(known.is_some(), told, "{case}");
                // Nobody asks any more.
                assert!(job.and_then(|j| j.run(&p, platform)).is_none(), "{case}");
            }
        }
        // Without a guess it is coded in one go.
        let (trial, job) = Trial::new(&lens, &seq, guess);
        job.forget_guess();
        assert!(job.run(&p, platform).is_none());
        assert!(trial.finish(n - 1).unwrap().flatten().as_ref() == Some(&whole));
        // Asked while it runs.
        for limit in [n / 3, n, usize::MAX] {
            let (trial, job) = Trial::new(&lens, &seq, guess);
            let known = std::thread::scope(|s| {
                s.spawn(|| {
                    let mut job = Some(job);
                    while let Some(j) = job {
                        job = j.run(&p, platform);
                    }
                });
                std::thread::sleep(std::time::Duration::from_micros(300));
                trial.finish(limit).unwrap()
            });
            match &known {
                Some(Some(coded)) => assert!(*coded == whole),
                Some(None) => assert!(limit < n),
                None => {}
            }
        }
    }
}

/// Blocks grow with the file, so that a small one has several, unless a size is asked for.
#[test]
fn blocks_grow_with_the_file() {
    for g in 1..=3 {
        let input = files(g, 6000 / g, 80 + g as u64);
        let with = |split_bases, block_seq_bytes, threads| {
            let mut p = Params {
                block_reads: 1 << 20,
                block_seq_bytes,
                threads,
                ..params()
            };
            let s = p.shared_reference.as_mut().unwrap();
            (s.min_blocks, s.split_bases) = (4, split_bases);
            pack(&input, p)
        };
        let archive = with(20_000, 0, 2);
        assert!(is_shared(&archive));
        let blocks = footer_of(&archive).groups;
        let reads: Vec<u64> = blocks.iter().map(|b| u64::from(b.1)).collect();
        // The first ones hold 20,000 bases, and those after 80,000 bases a quarter of
        // what is before them.
        assert!((8..=14).contains(&reads.len()), "{reads:?}");
        assert!(
            reads[0] < 260 && reads[reads.len() - 2] > 2 * reads[0],
            "{reads:?}"
        );
        assert!(reads.iter().all(|n| n % g as u64 == 0));
        assert!(with(20_000, 0, 1) == archive && with(20_000, 0, 16) == archive);
        assert!(unpack(&archive).unwrap() == interleaved(&input));

        assert_eq!(footer_of(&with(1 << 26, 0, 2)).groups.len(), 1);
        assert_eq!(footer_of(&with(20_000, usize::MAX, 2)).groups.len(), 1);
    }
}

/// Coding a block without the reference is given up once it is past what matters. The
/// layout is still the one with the smaller sequence, and the blocks of the plain one
/// are whole.
#[test]
fn a_trial_given_up_does_not_change_the_choice() {
    let mut chosen = [0; 2];
    for noisy in 0..8 {
        // Blocks from a genome, which the reference suits, and blocks of two letters at
        // random, which it does not.
        let mut r = Rng(90);
        let genome = r.bases(20_000);
        let mut input = Vec::new();
        for i in 0..4000 {
            let s: Vec<u8> = if i / 500 < noisy {
                (0..100).map(|_| b"AC"[r.below(2)]).collect()
            } else {
                let at = r.below(genome.len() - 100);
                genome[at..at + 100].to_vec()
            };
            input.extend_from_slice(format!("@r:{i}\n").as_bytes());
            input.extend_from_slice(&s);
            input.extend_from_slice(b"\n+\n");
            input.extend_from_slice(&[b'I'; 100]);
            input.push(b'\n');
        }
        let input = [input];
        // All in the first chunk.
        let mut p = params();
        p.shared_reference.as_mut().unwrap().first_chunk_spots = 1 << 20;
        let archive = pack(&input, p.clone());
        let plain = pack(
            &input,
            Params {
                shared_reference: None,
                ..p.clone()
            },
        );
        assert!(archive == pack(&input, Params { threads: 9, ..p }));
        let shared = is_shared(&archive);
        chosen[usize::from(shared)] += 1;
        if shared {
            let seq = |a: &[u8]| inspect(IoCursor::new(a)).unwrap().seq_bytes;
            assert!(seq(&archive) < seq(&plain), "{noisy}");
        } else {
            assert!(archive == plain, "{noisy}");
        }
        assert!(unpack(&archive).unwrap() == input[0], "{noisy}");
    }
    assert!(chosen[0] > 0 && chosen[1] > 0, "{chosen:?}");
}

/// A write error at any point of the archive ends compression with that error, with
/// a thread encoding the next chunk and others behind it.
#[test]
fn a_write_error_ends_a_shared_compression() {
    use super::tests::FailsAfter;
    let input = interleaved(&files(1, 6000, 13));
    let whole = pack(std::slice::from_ref(&input), params()).len();
    for threads in [1, 8] {
        for left in [0, whole / 4, whole / 2, whole * 9 / 10] {
            let input = input.clone();
            let (tx, rx) = std::sync::mpsc::channel();
            std::thread::spawn(move || {
                let params = Params {
                    threads,
                    ..params()
                };
                let result = compress(&input[..], FailsAfter { left }, params);
                let _ = tx.send(result.map(|_| ()).map_err(|e| e.to_string()));
            });
            let result = rx
                .recv_timeout(std::time::Duration::from_secs(60))
                .unwrap_or_else(|_| panic!("{threads} threads, {left} bytes: no return"));
            let message = result.expect_err("the writer failed");
            assert!(message.contains("no space left"), "{message}");
        }
    }
}

/// A frame head with a length no frame can have is not a frame. The sum of its parts
/// used to be taken before the length was checked, and overflowed.
#[test]
fn a_frame_head_with_an_impossible_length_is_not_a_frame() {
    for len in [
        u64::MAX,
        u64::MAX - FRAME_HEAD as u64 + 1,
        MAX_FRAME_PAYLOAD + 1,
    ] {
        let mut head = FRAME_MAGIC.to_vec();
        head.extend_from_slice(&len.to_le_bytes());
        head.resize(FRAME_HEAD, 0xFF);
        assert!(
            super::shared_read::peek_frame(&mut &head[..]).is_none(),
            "{len}"
        );
    }
}

#[test]
fn barcode_reads_beside_cdna_round_trip() {
    let mut input = files(2, 4000, 21);
    // Cut the first member to the 28 bases of a 10x barcode and UMI read.
    let text = String::from_utf8(input[0].clone()).unwrap();
    let cut = text.lines().enumerate().map(|(i, l)| match i % 4 {
        1 | 3 => &l[..l.len().min(28)],
        _ => l,
    });
    input[0] = cut.flat_map(|l| l.bytes().chain(*b"\n")).collect();
    let expected = interleaved(&input);
    // Coded as the chunks come, and against a reference built first.
    for p in [params(), building_first(u64::MAX)] {
        let with = |threads| {
            pack(
                &input,
                Params {
                    threads,
                    ..p.clone()
                },
            )
        };
        let archive = with(1);
        assert!(is_shared(&archive));
        assert!(archive == with(4));
        assert!(unpack(&archive).unwrap() == expected);
    }
}

/// A block's slices are found in its stream by where they are, so that they are listed
/// once and not again for each (#471).
#[test]
fn slices_are_listed_by_place() {
    let refs = BlockRefs {
        digest: 1,
        literals: 2,
        first_slice: 3,
    };
    let slices = [b"one".to_vec(), Vec::new(), b"three".to_vec()];
    let stream = refs.stream(&slices, &[10, 0, 30]).unwrap();
    let (read, list) = BlockRefs::parse(&stream).unwrap();
    assert_eq!(read, refs);
    let found: Vec<_> = list
        .iter()
        .map(|(at, n)| (&stream[at.clone()], *n))
        .collect();
    assert_eq!(found, [(&b"one"[..], 10), (b"", 0), (b"three", 30)]);
    assert!(BlockRefs::parse(&stream[..stream.len() - 1]).is_err());
}
