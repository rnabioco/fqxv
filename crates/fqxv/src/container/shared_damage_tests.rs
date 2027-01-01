//! Tests of the shared-reference layout: recovery, encryption and random access.

use super::shared_tests::*;
use super::*;
use std::io::Cursor as IoCursor;
use std::ops::Range;

/// A mixed input: a genome, and in the middle reads that are easy for the context model
/// and too doubtful to enter the reference, so that some blocks do without it.
fn mixed(seed: u64) -> Vec<Vec<u8>> {
    let mut out = files(2, 4500, seed);
    let mut r = Rng(seed + 100);
    for f in &mut out {
        // Records of 2000..2500, which are one block.
        let lines: Vec<&[u8]> = f.split_inclusive(|&b| b == b'\n').collect();
        let mut new = lines[..4 * 2000].concat();
        for i in 2000..2500 {
            new.extend_from_slice(lines[4 * i]);
            new.extend((0..90).map(|_| b"AC"[r.below(2)]));
            new.extend_from_slice(b"\n+\n");
            new.extend_from_slice(&[b'+'; 90]);
            new.push(b'\n');
        }
        new.extend(lines[4 * 2500..].concat());
        *f = new;
    }
    out
}

/// What each piece of an archive is, and the FASTQ of each block.
struct Layout {
    archive: Vec<u8>,
    head: Vec<u8>,
    mid: Vec<Vec<u8>>,
    tail: Vec<u8>,
    /// The sequence method of each block and its FASTQ, `None` for frames.
    blocks: Vec<Option<(u8, Vec<u8>)>>,
}

fn layout(input: &[Vec<u8>]) -> Layout {
    let archive = pack(input, params());
    assert!(is_shared(&archive));
    let (head, mid, tail) = pieces(&archive);
    let whole = interleaved(input);
    let mut lines = whole.split_inclusive(|&b| b == b'\n');
    let blocks = mid.iter().map(|p| {
        (!is_frame(p)).then(|| {
            let view = BlockView::parse(&p[payload_of(p)]).unwrap();
            let fastq: Vec<&[u8]> = lines.by_ref().take(4 * view.n_reads).collect();
            (view.seq[0], fastq.concat())
        })
    });
    let blocks: Vec<_> = blocks.collect();
    assert!(blocks.iter().flatten().any(|b| b.0 == SEQ_METHOD_ORDERK));
    Layout {
        archive,
        head,
        mid,
        tail,
        blocks,
    }
}

impl Layout {
    fn kind(&self, i: usize) -> Option<u8> {
        let p = &self.mid[i];
        is_frame(p).then(|| p[FRAME_HEAD])
    }

    /// What must be left when piece `lost` is gone, by the rules in
    /// `docs/design/shared-reference.md`: the reads, how many are lost, and in how many
    /// blocks.
    fn without(&self, lost: usize) -> (Vec<u8>, u64, u64) {
        let literals = FrameKind::Literals as u8;
        let next = (lost + 1..self.mid.len()).find(|&i| self.kind(i) == Some(literals));
        let hit: Range<usize> = match self.kind(lost) {
            // The blocks of its chunk.
            Some(k) if k == literals => lost..next.unwrap_or(self.mid.len()),
            // Every later block.
            Some(_) => lost..self.mid.len(),
            None => lost..lost + 1,
        };
        let (mut kept, mut reads, mut blocks) = (Vec::new(), 0, 0);
        for (i, b) in self.blocks.iter().enumerate() {
            let Some((method, fastq)) = b else { continue };
            let needs = *method == SEQ_METHOD_SHARED || i == lost;
            if hit.contains(&i) && needs {
                reads += fastq.iter().filter(|&&b| b == b'\n').count() as u64 / 4;
                blocks += 1;
            } else {
                kept.extend_from_slice(fastq);
            }
        }
        (kept, reads, blocks)
    }
}

fn recover(archive: &[u8], opts: impl Into<DecodeOptions>) -> Result<(Vec<u8>, Recovery)> {
    let mut out = Vec::new();
    let rec = decompress_recover(IoCursor::new(archive), &mut out, opts)?;
    Ok((out, rec))
}

/// Overwrite so much of a piece's payload that no parity helps.
fn ruin(piece: &mut [u8]) {
    let at = payload_of(piece);
    for b in &mut piece[at] {
        *b ^= 0x5a;
    }
}

#[test]
fn a_lost_piece_costs_what_the_design_says() {
    let l = layout(&mixed(31));
    let mut kinds = std::collections::BTreeSet::new();
    let mut after_loss = false;
    for i in 0..l.mid.len() {
        let mut mid = l.mid.clone();
        ruin(&mut mid[i]);
        let bad = join(&l.head, &mid, &l.tail);
        let (kept, reads, blocks) = l.without(i);
        let is_frame = l.kind(i).is_some();
        kinds.insert(l.kind(i));
        assert!(unpack(&bad).is_err());
        for threads in [1, 3] {
            let (got, rec) = recover(&bad, threads).unwrap();
            assert!(got == kept, "piece {i}");
            assert_eq!((rec.reads_lost, rec.blocks_skipped), (reads, blocks));
            assert_eq!(rec.frames_lost, u64::from(is_frame));
            assert_eq!(rec.frames_repaired, 0);
            assert_eq!(rec.stats.out_bytes, kept.len() as u64);
        }
        after_loss |= is_frame && !kept.is_empty() && l.blocks[..i].iter().all(Option::is_none);

        // The same without the footer, and with the piece gone altogether.
        mid.remove(i);
        for bad in [&bad[..bad.len() - 5], &join(&l.head, &mid, &[])] {
            let (got, rec) = recover(bad, 2).unwrap();
            assert!(got == kept, "piece {i}, no footer");
            // The loss of a block, or of what is last, does not show.
            if is_frame {
                assert_eq!((rec.reads_lost, rec.blocks_skipped), (reads, blocks));
                assert_eq!(rec.frames_lost, 1);
            }
        }
    }
    assert_eq!(kinds.len(), 4, "every kind of frame, and blocks");
    assert!(
        after_loss,
        "a block without the reference survives its loss"
    );
}

#[test]
fn parity_repairs_a_run_anywhere_in_a_frame() {
    let input = mixed(32);
    let l = layout(&input);
    let whole = interleaved(&input);
    let mut r = Rng(33);
    for i in (0..l.mid.len()).filter(|&i| l.kind(i).is_some()) {
        let payload = payload_of(&l.mid[i]);
        let run = (payload.len() / 64).max(1);
        let last = l.mid[i].len() - run;
        let mut starts = vec![0, FRAME_HEAD, payload.end - run / 2, last];
        starts.extend((0..3).map(|_| r.below(last)));
        // One segment is shorter than a byte in a tiny frame, which is still repaired.
        for at in starts {
            let mut mid = l.mid.clone();
            for b in &mut mid[i][at..at + run] {
                *b = !*b;
            }
            let bad = join(&l.head, &mid, &l.tail);
            let (got, rec) = recover(&bad, 2).unwrap();
            assert!(got == whole, "frame {i} at {at}");
            assert_eq!((rec.frames_repaired, rec.frames_lost), (1, 0));
            assert_eq!((rec.reads_lost, rec.blocks_skipped), (0, 0));
            // Nothing else repairs silently.
            if at + run > FRAME_HEAD && at < payload.end {
                assert!(unpack(&bad).is_err());
            }
            // Without the footer the head must be whole.
            if at >= FRAME_HEAD {
                let (got, rec) = recover(&bad[..bad.len() - 5], 2).unwrap();
                assert!(got == whole, "frame {i} at {at}, no footer");
                assert_eq!(rec.frames_lost, 0);
            }
        }
    }
}

#[test]
fn recovery_of_an_undamaged_archive_is_decompression() {
    for g in [1, 4] {
        let input = files(g, 2500, 34);
        let archive = pack(&input, params());
        for a in [&archive[..], &archive[..archive.len() - 1]] {
            let (got, rec) = recover(a, 2).unwrap();
            assert!(got == interleaved(&input));
            assert_eq!(
                rec.blocks_skipped + rec.frames_lost + rec.frames_repaired,
                0
            );
        }
    }
}

#[test]
fn recovery_reads_archives_without_parity() {
    // As written before there was any. No footer, since its offsets would be wrong.
    let l = layout(&mixed(35));
    let mut mid = l.mid.clone();
    for p in mid.iter_mut().filter(|p| is_frame(p)) {
        p.truncate(payload_of(p).end);
        p[FRAME_HEAD - 4..FRAME_HEAD].fill(0);
    }
    let i = (0..mid.len()).rfind(|&i| l.kind(i) == Some(1)).unwrap();
    let bad = join(&l.head, &mid, &[]);
    assert!(recover(&bad, 2).unwrap().0 == interleaved(&mixed(35)));
    ruin(&mut mid[i]);
    let bad = join(&l.head, &mid, &[]);
    assert!(recover(&bad, 2).unwrap().0 == l.without(i).0);
}

#[test]
fn recovery_never_writes_wrong_reads() {
    // Damage of every sort, with checksums made right half of the time.
    let input = mixed(36);
    let l = layout(&input);
    let whole = interleaved(&input);
    let records = |f: &[u8]| -> Vec<Vec<u8>> {
        let lines: Vec<&[u8]> = f.split_inclusive(|&b| b == b'\n').collect();
        lines.chunks(4).map(<[&[u8]]>::concat).collect()
    };
    let all = records(&whole);
    let mut r = Rng(37);
    for round in 0..150 {
        let mut mid = l.mid.clone();
        for _ in 0..1 + r.below(3) {
            let i = r.below(mid.len());
            match r.below(4) {
                0 => {
                    let j = r.below(mid.len());
                    mid.swap(i, j);
                }
                1 => mid[i] = mid[r.below(l.mid.len())].clone(),
                _ => {
                    let at = payload_of(&mid[i]);
                    let span = if r.below(2) == 0 {
                        at.len().min(80)
                    } else {
                        at.len()
                    };
                    mid[i][at.start + r.below(span)] = r.next() as u8;
                    if round % 2 == 0 {
                        fix_crc(&mut mid[i]);
                    }
                }
            }
        }
        for tail in [&l.tail[..], &[]] {
            let bad = join(&l.head, &mid, tail);
            let Ok((got, _)) = recover(&bad, 2) else {
                continue;
            };
            let mut real = all.iter();
            for rec in records(&got) {
                // Blocks may have been moved or repeated, in any order.
                if !real.any(|a| *a == rec) {
                    real = all.iter();
                    assert!(real.any(|a| *a == rec), "round {round}");
                }
            }
        }
    }
}

#[test]
fn a_standalone_frame_ends_the_loss() {
    // This build does not write them, so append a second copy of an archive's pieces
    // whose first frame is one, with everything after it linked to it.
    let input = mixed(38);
    let l = layout(&input);
    let whole = interleaved(&input);
    let frames = l.mid.iter().filter(|p| is_frame(p)).count() as u32;
    let mut state = 0u64;
    let mut second = Vec::new();
    for (i, p) in l.mid.iter().enumerate() {
        let mut p = p.clone();
        let at = payload_of(&p);
        if let Some(kind) = l.kind(i) {
            p.truncate(at.end);
            p[FRAME_HEAD - 4..FRAME_HEAD].fill(0);
            let ordinal = u32::from_le_bytes(p[at.start + 2..at.start + 6].try_into().unwrap());
            p[at.start + 1] = u8::from(ordinal == 0);
            p[at.start + 2..at.start + 6].copy_from_slice(&(frames + ordinal).to_le_bytes());
            if kind != FrameKind::Literals as u8 {
                let mut h = Xxh3::new();
                h.update(&state.to_le_bytes());
                h.update(&p[at.start..at.start + 6]);
                h.update(&p[at.start + 14..]);
                state = h.digest();
                p[at.start + 6..at.start + 14].copy_from_slice(&state.to_le_bytes());
            }
        } else if l.blocks[i].as_ref().unwrap().0 == SEQ_METHOD_SHARED {
            let names = BlockView::parse(&p[at.clone()]).unwrap().names.len();
            let refs = at.start + STREAM_DIGESTS_LEN + 4 + 4 + names + 4 + 1;
            p[refs..refs + 8].copy_from_slice(&state.to_le_bytes());
            let old = u32::from_le_bytes(p[refs + 8..refs + 12].try_into().unwrap());
            p[refs + 8..refs + 12].copy_from_slice(&(frames + old).to_le_bytes());
        }
        fix_crc(&mut p);
        second.push(p);
    }
    let twice = [l.mid.clone(), second].concat();
    let archive = refoot(&l.archive, &l.head, &twice);
    assert!(unpack(&archive).unwrap() == [&whole[..], &whole].concat());
    let mut bad = twice;
    ruin(&mut bad[0]);
    let (got, rec) = recover(&join(&l.head, &bad, &[]), 2).unwrap();
    assert!(got == [&l.without(0).0[..], &whole].concat());
    assert_eq!(rec.frames_lost, 1);
}

#[test]
fn recovery_respects_the_reference_limit() {
    let archive = pack(&files(1, 2500, 39), params());
    let opts = DecodeOptions {
        max_reference: Some(5000),
        ..DecodeOptions::default()
    };
    assert!(matches!(recover(&archive, opts), Err(Error::Shortref(_))));
}

#[test]
fn verify_says_what_can_be_repaired() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.fqxv");
    let l = layout(&mixed(40));
    let mut mid = l.mid.clone();
    let frames: Vec<usize> = (0..mid.len()).filter(|&i| l.kind(i).is_some()).collect();
    let end = mid[frames[1]].len();
    mid[frames[1]][end - 1] ^= 1; // parity
    mid[frames[2]][5] ^= 1; // head
    ruin(&mut mid[frames[3]]);
    std::fs::write(&path, join(&l.head, &mid, &l.tail)).unwrap();
    let open = || std::fs::File::open(&path).unwrap();
    assert!(verify_quick(&open(), 2).is_err());
    let report = verify_report(&open(), true, 2).unwrap();
    let check = report.checks.iter().find(|c| c.name == "reference frames");
    let check = check.unwrap();
    assert!(!check.ok);
    let n = frames.len();
    let want = format!("{}/{n} intact; can be repaired: 1, 2; lost: 3", n - 3);
    assert_eq!(check.detail, want);
}

// --- encryption -------------------------------------------------------------------

fn secret() -> Params {
    Params {
        encrypt: Some(EncryptSpec {
            passphrase: b"correct horse".to_vec(),
            // As cheap as it gets.
            kdf: fqxv_crypt::KdfParams {
                m_cost_kib: 8,
                t_cost: 1,
                p_cost: 1,
            },
        }),
        ..params()
    }
}

fn with(password: Option<&[u8]>, threads: usize) -> DecodeOptions {
    DecodeOptions {
        threads,
        password: password.map(<[u8]>::to_vec),
        ..DecodeOptions::default()
    }
}

fn key(threads: usize) -> DecodeOptions {
    with(Some(b"correct horse"), threads)
}

#[test]
fn encrypted_archives_read_the_same_everywhere() {
    let input = mixed(41);
    let whole = interleaved(&input);
    let archive = pack(&input, secret());
    assert_eq!(archive[6], 0xa);
    assert!(is_shared(&archive));
    for threads in [1, 5] {
        let mut out = Vec::new();
        decompress(&archive[..], &mut out, key(threads)).unwrap();
        assert!(out == whole);
    }
    let mut split = vec![Vec::new(); 2];
    decompress_split(&archive[..], &mut split, key(2)).unwrap();
    assert!(split == input);
    let plain = pack(&input, params());
    for sequence in [true, false] {
        let sel = StreamSelection {
            sequence,
            ..StreamSelection::ALL
        };
        let read = |a: &[u8], opts: DecodeOptions| {
            let mut out = Vec::new();
            decompress_records_select(a, opts, sel, |r| out.push(r)).unwrap();
            out
        };
        assert!(read(&archive, key(2)) == read(&plain, with(None, 2)));
    }
    let n = std::sync::atomic::AtomicU64::new(0);
    decompress_records_par(
        &archive[..],
        key(3),
        || (),
        |(), _, _| {
            n.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            Ok(())
        },
        |(), ()| (),
    )
    .unwrap();
    assert_eq!(n.into_inner(), 9000);

    let cursor = || IoCursor::new(&archive);
    verify(cursor(), 1).unwrap();
    verify(cursor(), key(1)).unwrap();
    assert_eq!(verify_roundtrip(cursor(), key(2)).unwrap(), 9000);
    let info = inspect(cursor()).unwrap();
    assert!(info.shared_reference && info.encrypted && info.reference_bytes > 0);
    assert_eq!(info.seq_bytes, 0);
    let scanned = inspect(IoCursor::new(&archive[..archive.len() - 5])).unwrap();
    assert_eq!(scanned.encrypted_bytes, info.encrypted_bytes);
    assert_eq!(scanned.blocks, info.blocks);
    assert!(matches!(
        Index::read(cursor()),
        Err(Error::EncryptedArchiveNotSupported)
    ));
    let len = archive.len() as u64;
    assert!(matches!(
        Index::from_suffix(&archive, len),
        Err(Error::EncryptedArchiveNotSupported)
    ));

    // The wrong passphrase, and none.
    for password in [None, Some(&b"wrong"[..])] {
        assert!(decompress(&archive[..], io::sink(), with(password, 1)).is_err());
    }
    assert!(verify(cursor(), with(Some(b"wrong"), 1)).is_err());
    // Nothing is legible.
    let (_, mid, _) = pieces(&archive);
    let (_, open, _) = pieces(&plain);
    let mut streams = std::collections::HashSet::new();
    let mut long = 0;
    for (a, b) in mid.iter().zip(&open) {
        let (sealed, body) = (&a[payload_of(a)], &b[payload_of(b)]);
        assert_eq!(sealed.len(), body.len() + fqxv_crypt::TAG_LEN);
        // Some literal frames are shorter than this.
        if let Some(start) = body.first_chunk::<16>() {
            assert!(!sealed.windows(16).any(|w| w == start));
            // Nor does a nonce repeat, between blocks and frames or among either.
            let stream: Vec<u8> = sealed.iter().zip(start).map(|(a, b)| a ^ b).collect();
            streams.insert(stream);
            long += 1;
        }
    }
    assert_eq!(streams.len(), long);
}

#[test]
fn encryption_applies_when_the_reference_does_not_pay() {
    let mut input = Vec::new();
    let mut r = Rng(42);
    for i in 0..3000 {
        input.extend_from_slice(format!("@n{i}\n").as_bytes());
        input.extend(r.bases(80));
        input.extend_from_slice(b"\n+\n");
        input.extend_from_slice(&[b'I'; 80]);
        input.push(b'\n');
    }
    let archive = pack(std::slice::from_ref(&input), secret());
    assert_eq!(archive[6], 2);
    assert!(unpack(&archive).is_err());
    let mut out = Vec::new();
    decompress(&archive[..], &mut out, key(2)).unwrap();
    assert!(out == input);
}

#[test]
fn encrypted_pieces_cannot_be_moved() {
    let archive = pack(&mixed(43), secret());
    let open = |a: &[u8]| decompress(a, io::sink(), key(2));
    let (head, mid, tail) = pieces(&archive);
    open(&join(&head, &mid, &tail)).unwrap();
    for i in 0..mid.len() {
        for j in 0..i {
            if is_frame(&mid[i]) != is_frame(&mid[j]) {
                continue;
            }
            let mut moved = mid.clone();
            moved[i] = mid[j].clone();
            assert!(open(&join(&head, &moved, &tail)).is_err());
        }
        let mut lost = mid.clone();
        lost.remove(i);
        let lost = join(&head, &lost, &tail);
        // Of the last block, only the footer knows.
        assert!(open(&lost).is_err());
        assert!(verify(IoCursor::new(&lost), key(1)).is_err());
    }
    // A frame listed as another kind: the footer's tag covers the list.
    let entry = tail.windows(4).position(|w| w == b"FQXS").unwrap() + 8 + 20;
    let mut tail = tail;
    tail[entry] ^= 3;
    let crc_at = tail.len() - TRAILER_LEN - CRC_LEN;
    let footer_at = footer_of(&archive).start as usize - (archive.len() - tail.len());
    let crc = crc32c(&tail[footer_at..crc_at]);
    tail[crc_at..crc_at + CRC_LEN].copy_from_slice(&crc.to_le_bytes());
    let forged = join(&head, &mid, &tail);
    let footer = footer_of(&forged);
    assert_eq!(footer.frames.unwrap()[0].kind, 2);
    // Past the whole-file CRC, which anyone can compute, only the tag can tell.
    let e = verify(IoCursor::new(&forged), key(1)).unwrap_err();
    assert!(matches!(e, Error::Crypt(_)), "{e}");
}

#[test]
fn encrypted_archives_are_recovered_by_their_footer() {
    let input = mixed(44);
    let l = layout(&input);
    let (head, mid, tail) = pieces(&pack(&input, secret()));
    assert_eq!(mid.len(), l.mid.len());
    for i in 0..mid.len() {
        let mut bad = mid.clone();
        ruin(&mut bad[i]);
        let bad = join(&head, &bad, &tail);
        let (kept, reads, _) = l.without(i);
        let (got, rec) = recover(&bad, key(2)).unwrap();
        assert!(got == kept, "piece {i}");
        assert_eq!(rec.reads_lost, reads);
        if l.kind(i).is_none() {
            continue;
        }
        // Repair needs no passphrase to be checked, but what comes out does.
        let mut bad = mid.clone();
        bad[i][FRAME_HEAD + 3] ^= 1;
        let bad = join(&head, &bad, &tail);
        let (got, rec) = recover(&bad, key(2)).unwrap();
        assert!(got == interleaved(&input));
        assert_eq!(rec.frames_repaired, 1);
        assert!(matches!(
            recover(&bad, with(None, 1)),
            Err(Error::PasswordRequired)
        ));
    }
}

#[test]
fn encrypted_archives_are_recovered_without_their_footer() {
    let input = mixed(44);
    let l = layout(&input);
    let (head, mid, tail) = pieces(&pack(&input, secret()));
    let whole = join(&head, &mid, &tail);
    let (got, rec) = recover(&whole[..whole.len() - 1], key(2)).unwrap();
    assert!(got == interleaved(&input));
    assert_eq!((rec.blocks_skipped, rec.frames_lost), (0, 0));
    assert!(rec.footer_lost);
    // A damaged piece shifts none of those after it.
    for i in 0..mid.len() {
        let mut bad = mid.clone();
        ruin(&mut bad[i]);
        let bad = join(&head, &bad, &tail);
        let (kept, ..) = l.without(i);
        let (got, _) = recover(&bad[..bad.len() - 1], key(2)).unwrap();
        assert!(got == kept, "piece {i}");
    }
    let cut = &whole[..whole.len() - 1];
    let mut out = Vec::new();
    let wrong = with(Some(b"not it"), 1);
    let e = decompress_recover(IoCursor::new(cut), &mut out, wrong).unwrap_err();
    assert!(matches!(e, Error::Crypt(_)), "{e}");
    assert!(out.is_empty());
}

// --- random access ----------------------------------------------------------------

/// Serves ranges of an archive, counting the bytes.
fn server<'a>(
    archive: &'a [u8],
    served: &'a std::cell::Cell<u64>,
) -> impl FnMut(Range<u64>) -> io::Result<Vec<u8>> + 'a {
    move |r| {
        served.set(served.get() + (r.end - r.start));
        archive
            .get(r.start as usize..r.end as usize)
            .map(<[u8]>::to_vec)
            .ok_or_else(|| io::ErrorKind::UnexpectedEof.into())
    }
}

#[test]
fn row_groups_can_be_read_in_any_order() {
    let l = layout(&mixed(45));
    let index = Index::read(IoCursor::new(&l.archive)).unwrap();
    assert!(index.needs_reference());
    let len = l.archive.len() as u64;
    let SuffixParse::Parsed(tail) = Index::from_suffix(&l.archive, len).unwrap() else {
        panic!("the suffix is the whole archive");
    };
    let served = std::cell::Cell::new(0);
    let blocks: Vec<&[u8]> = l.blocks.iter().flatten().map(|b| &b.1[..]).collect();
    let n = blocks.len();
    let mut r = Rng(46);
    let mut any: Vec<usize> = (0..30).map(|_| r.below(n)).collect();
    any.extend((0..n).rev());
    let mut reader = SequenceReader::new(&l.archive[..], tail, None).unwrap();
    let mut check = |g: usize| {
        let lines: Vec<&[u8]> = blocks[g].split(|&b| b == b'\n').collect();
        let want: Vec<&[u8]> = lines.iter().skip(1).step_by(4).copied().collect();
        let (lens, seq) = reader.sequence(g, server(&l.archive, &served)).unwrap();
        assert!(seq == want.concat(), "group {g}");
        assert!(lens.iter().zip(&want).all(|(&l, w)| l as usize == w.len()));
        let block = reader.block(g, server(&l.archive, &served)).unwrap();
        assert!(block.sequence == seq && block.lengths == lens);
        assert_eq!(block.names.len(), want.len());
    };
    for g in any {
        check(g);
    }
    // In order, every byte of the frames is fetched once.
    let mut reader = SequenceReader::new(&l.archive[..], index.clone(), None).unwrap();
    served.set(0);
    let mut seqs = 0;
    for g in 0..n {
        reader.sequence(g, server(&l.archive, &served)).unwrap();
        let range = index.groups()[g].stream_range(Stream::Sequence);
        seqs += range.end - range.start;
    }
    // But for the literals of a chunk whose blocks all do without the reference.
    let empty = (0..l.mid.len()).filter(|&i| {
        let mut blocks = l.blocks[i + 1..].iter().map_while(Option::as_ref);
        l.kind(i) == Some(3) && blocks.all(|b| b.0 == SEQ_METHOD_ORDERK)
    });
    let skipped: usize = empty.map(|i| payload_of(&l.mid[i]).len()).sum();
    let frames: u64 = index.frames().iter().map(|f| f.len).sum();
    assert_eq!(served.get(), seqs + frames - skipped as u64);
    assert!(reader.sequence(n, server(&l.archive, &served)).is_err());
}

#[test]
fn random_access_checks_what_it_fetches() {
    let l = layout(&mixed(47));
    let index = Index::read(IoCursor::new(&l.archive)).unwrap();
    let last = index.groups().len() - 1;
    let served = std::cell::Cell::new(0);
    let mut reader = SequenceReader::new(&l.archive[..], index.clone(), None).unwrap();
    let good = reader.sequence(last, server(&l.archive, &served)).unwrap();
    for f in index.frames() {
        let mut bad = l.archive.clone();
        bad[f.offset as usize + FRAME_HEAD + 20] ^= 1;
        let mut reader = SequenceReader::new(&l.archive[..], index.clone(), None).unwrap();
        // Only the literals of its own chunk matter to a block.
        let needed = f.kind != FrameKind::Literals as u8 || {
            let after = index.frames().iter().filter(|g| g.offset > f.offset);
            after.count() == 0
        };
        let got = reader.sequence(last, server(&bad, &served));
        assert_eq!(got.is_err(), needed);
        // A failure does not stick.
        assert!(reader.sequence(last, server(&l.archive, &served)).unwrap() == good);
    }
    for stream in [Stream::Names, Stream::Sequence, Stream::Quality] {
        let mut bad = l.archive.clone();
        bad[index.groups()[last].stream_range(stream).end as usize - 1] ^= 1;
        let mut reader = SequenceReader::new(&l.archive[..], index.clone(), None).unwrap();
        let got = reader.block(last, server(&bad, &served));
        assert!(matches!(got, Err(Error::Corrupt { .. })), "{stream:?}");
    }
    let limited = SequenceReader::new(&l.archive[..], index.clone(), Some(5000));
    let got = limited.unwrap().sequence(last, server(&l.archive, &served));
    assert!(matches!(got, Err(Error::Shortref(_))));
    // The header of another archive.
    let mut plain = params();
    plain.shared_reference = None;
    let plain = pack(&mixed(47), plain);
    assert!(SequenceReader::new(&plain[..], index, None).is_err());
    // Which can be read the same way.
    let index = Index::read(IoCursor::new(&plain)).unwrap();
    assert!(!index.needs_reference());
    let mut reader = SequenceReader::new(&plain[..], index, None).unwrap();
    assert!(reader.sequence(last, server(&plain, &served)).unwrap() == good);
    assert!(
        reader
            .block(last, server(&plain, &served))
            .unwrap()
            .sequence
            == good.1
    );
}

#[test]
fn a_block_alone_says_what_it_needs() {
    let l = layout(&mixed(48));
    let i = (0..l.mid.len()).find(|&i| l.kind(i).is_none()).unwrap();
    let e = decode_block_contents(&l.mid[i][FRAME_HEAD_LEN..]).unwrap_err();
    assert!(e.to_string().contains("SequenceReader"), "{e}");
}

/// A file of markers that each claim the rest of it, behind an intact archive without its
/// footer, is given up on. Checking every claim took time in the square of its length
/// (#471).
#[test]
fn a_file_full_of_false_markers_is_given_up_on() {
    const MARKERS: usize = 1 << 18;
    let archive = pack(&files(2, 500, 40), params());
    let end = footer_of(&archive).start as usize;
    for magic in [BLOCK_MAGIC, FRAME_MAGIC] {
        let mut forged = archive[..end].to_vec();
        for left in (1..=MARKERS as u64).rev() {
            forged.extend_from_slice(&magic);
            forged.extend_from_slice(&(20 * left).to_le_bytes()[..8]);
            forged.extend_from_slice(&[1; 8]);
        }
        forged.resize(forged.len() + 64, 0);
        let r = recover(&forged, 2);
        assert!(
            matches!(r, Err(Error::Malformed(_))),
            "{:?}",
            r.map(|r| r.1)
        );
    }
}
