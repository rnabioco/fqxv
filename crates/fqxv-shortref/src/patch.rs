//! Correcting reference bases that a chunk's reads outvote.

use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

use fqxv_dna::code_strict;
use fqxv_range::wide::{Decoder, Encoder};
use rayon::prelude::*;

use crate::align::{Alignment, predict};
use crate::model::{Coder, Number, Tree};
use crate::reads::Reads;
use crate::reference::{PAD, Reference};
use crate::{Error, Result};

/// How many more reads must disagree with a base than agree before it is changed.
const MARGIN: u32 = 3;

/// A reference base to change: its position and new 2-bit code.
pub(crate) type Patch = (u32, u8);

/// The bases of `rf` that these reads outvote, in order of position.
pub(crate) fn find(rf: &Reference, reads: &Reads, alignments: &[Alignment]) -> Vec<Patch> {
    let inside = |p: usize| (PAD..rf.end()).contains(&p);
    let mut votes = differences(rf, reads, alignments, inside);
    votes.par_sort_unstable();

    // The most popular replacement at each position, if it has enough support to win
    // even unopposed.
    let mut wanted: Vec<(u32, u8, u32)> = Vec::new();
    for at in votes.chunk_by(|a, b| a >> 2 == b >> 2) {
        let best = at
            .chunk_by(|a, b| a == b)
            .fold(&at[..0], |m, c| if c.len() > m.len() { c } else { m });
        if best.len() >= MARGIN as usize {
            wanted.push(((at[0] >> 2) as u32, (best[0] & 3) as u8, best.len() as u32));
        }
    }
    drop(votes);
    if wanted.is_empty() {
        return Vec::new();
    }

    // Count the reads that agree with the base as it is.
    const BLOCK: u32 = 8;
    let mut first = vec![0u32; (rf.len() >> BLOCK) + 2];
    let mut k = 0;
    for (b, f) in first.iter_mut().enumerate() {
        while k < wanted.len() && ((wanted[k].0 >> BLOCK) as usize) < b {
            k += 1;
        }
        *f = k as u32;
    }
    let agree: Vec<AtomicU32> = wanted.iter().map(|_| AtomicU32::new(0)).collect();
    (0..reads.len())
        .into_par_iter()
        .with_min_len(4096)
        .for_each(|i| {
            let s = reads.read(i);
            for (from, to, at) in alignments[i].parts(s.len()) {
                let (lo, hi) = if at.rc {
                    (s.len() - to, s.len() - from)
                } else {
                    (from, to)
                };
                let (lo, hi) = (at.pos as usize + lo, at.pos as usize + hi);
                let start = first[lo >> BLOCK] as usize;
                for (w, n) in wanted[start..].iter().zip(&agree[start..]) {
                    let p = w.0 as usize;
                    if p >= hi {
                        break;
                    }
                    if p < lo {
                        continue;
                    }
                    let k = p - at.pos as usize;
                    let c = if at.rc {
                        3u8.wrapping_sub(code_strict(s[s.len() - 1 - k]))
                    } else {
                        code_strict(s[k])
                    };
                    if c == rf.seq.code(p) {
                        n.fetch_add(1, Relaxed);
                    }
                }
            }
        });
    wanted
        .iter()
        .zip(&agree)
        .filter(|(w, n)| w.2 >= n.load(Relaxed) + MARGIN)
        .map(|(w, _)| (w.0, w.1))
        .collect()
}

/// PROTOTYPE: read back a list of sites, for a reference of `end` bases.
pub(crate) fn decode_list(src: &[u8], end: usize) -> Result<Vec<Patch>> {
    let mut d = Decoder::new(src);
    let mut out = Vec::new();
    code(
        &mut d,
        0,
        |_| (0, 0),
        |d, p, b| {
            if d.overrun() || p < PAD as u64 || p >= end as u64 {
                return Err(Error::Malformed("bad site list"));
            }
            out.push((p as u32, b));
            Ok(())
        },
    )?;
    Ok(out)
}

/// Every disagreement at a position that is `inside`, as position and base.
pub(crate) fn differences(
    rf: &Reference,
    reads: &Reads,
    alignments: &[Alignment],
    inside: impl Fn(usize) -> bool + Sync,
) -> Vec<u64> {
    (0..reads.len())
        .into_par_iter()
        .with_min_len(4096)
        .fold(
            || (Vec::new(), Vec::new()),
            |(mut votes, mut expected), i| {
                let s = reads.read(i);
                for (from, to, at) in alignments[i].parts(s.len()) {
                    expected.clear();
                    predict(rf, at, s.len(), (from, to), &mut expected);
                    if expected == s[from..to] {
                        continue;
                    }
                    for (k, &e) in (from..to).zip(&expected) {
                        let c = code_strict(s[k]);
                        if s[k] == e || c > 3 {
                            continue;
                        }
                        let (p, c) = if at.rc {
                            (s.len() - 1 - k, 3 - c)
                        } else {
                            (k, c)
                        };
                        let p = at.pos as usize + p;
                        if inside(p) {
                            votes.push((p as u64) << 2 | u64::from(c));
                        }
                    }
                }
                (votes, expected)
            },
        )
        .flat_map_iter(|(votes, _)| votes)
        .collect()
}

/// Code `n` patches, applying each to `apply`. `get` gives the encoder's.
fn code<C: Coder>(
    c: &mut C,
    n: usize,
    get: impl Fn(usize) -> Patch,
    mut apply: impl FnMut(&C, u64, u8) -> Result<()>,
) -> Result<()> {
    let (mut number, mut base) = (Number::new(), Tree::new(2));
    let n = number.code(c, n as u64);
    let mut last = 0u64;
    for i in 0..n {
        let (p, b) = get(i as usize);
        let p = last.saturating_add(number.code(c, u64::from(p).wrapping_sub(last)));
        let b = base.code(c, u32::from(b)) as u8;
        apply(c, p, b)?;
        last = p;
    }
    Ok(())
}

/// Serialize patches, which are in order of position.
pub(crate) fn encode(patches: &[Patch]) -> Vec<u8> {
    let mut e = Encoder::new();
    code(&mut e, patches.len(), |i| patches[i], |_, _, _| Ok(())).expect("encoding does not fail");
    e.finish()
}

/// Decode patches and apply them to `rf`.
pub(crate) fn decode_onto(src: &[u8], rf: &mut Reference) -> Result<()> {
    const BAD: Error = Error::Malformed("bad reference patches");
    let end = rf.end() as u64;
    let mut d = Decoder::new(src);
    code(
        &mut d,
        0,
        |_| (0, 0),
        |d, p, b| {
            if d.overrun() || p < PAD as u64 || p >= end {
                return Err(BAD);
            }
            rf.seq.set_code(p as usize, b);
            Ok(())
        },
    )?;
    if d.finished() { Ok(()) } else { Err(BAD) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::Index;
    use crate::map::map_reads;
    use crate::testutil::{mutate, random_bases};
    use fqxv_dna::revcomp;
    use proptest::prelude::*;

    #[test]
    fn restores_an_edited_reference() {
        let g = random_bases(20_000, 21);
        let edited = mutate(&g, 40, 22);
        let mut seq = Vec::new();
        let n = 1000;
        for i in 0..n {
            let p = i * (g.len() - 150) / (n - 1);
            let s = &g[p..p + 150];
            seq.extend(if i % 2 == 0 { s.to_vec() } else { revcomp(s) });
        }
        let reads = Reads::new(seq, &vec![150; n], 1).unwrap();
        let mut rf = Reference::from_bases(&edited).unwrap();
        let al = map_reads(&rf, &Index::build(&rf, 1), &reads).unwrap();
        let patches = find(&rf, &reads, &al);
        decode_onto(&encode(&patches), &mut rf).unwrap();
        let wrong = {
            let mut v = Vec::new();
            rf.seq.unpack_into(PAD, g.len(), &mut v);
            v.iter().zip(&g).filter(|(a, b)| a != b).count()
        };
        // Coverage is 7.5, but thinner at the two ends.
        assert!(wrong <= 2, "{wrong} of 40 left");
        assert!(patches.len() <= 40);
    }

    proptest! {
        #[test]
        fn garbage_never_panics(src: Vec<u8>) {
            let mut rf = Reference::from_bases(&random_bases(500, 1)).unwrap();
            let _ = decode_onto(&src, &mut rf);
        }
    }
}
