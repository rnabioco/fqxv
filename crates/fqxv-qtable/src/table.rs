//! The per-file table: fitting it, and storing it.

use std::ops::Range;

use rayon::prelude::*;

use crate::coder::{Lane, bucket, check_classes, mate_bucket, rows};
use crate::{Error, LEVELS, OFFSETS, ROWS, Reads, Result, SIG, SIZES, starts};

/// Spots the fit looks at, evenly spaced through the block it is given.
const SAMPLE_SPOTS: usize = 80_000;
/// Spots of them that one task looks at.
const SPOTS_AT_ONCE: usize = 1 << 11;
/// Passes over the six tables.
const SWEEPS: usize = 3;
/// Logits while fitting are Q16; probabilities and their sums are Q30.
const Q: u32 = 16;
const P_ONE: i64 = 1 << 30;
/// Ridge of one half, as a Q30 count.
const RIDGE: i64 = 1 << 29;
/// Largest step of one row in one pass: 3 in the logit.
const MAX_STEP: i64 = 3 << Q;
/// Samples per parallel chunk. The sums are integers, so the split changes nothing.
const CHUNK: usize = 1 << 16;

/// The table one file's qualities are coded from: the file's quality values and
/// [`ROWS`] rows of three logits (one per decision), in sixteenths.
#[derive(Clone)]
pub struct Table {
    /// Quality values by role: `values[0]` is the highest ("top").
    values: Vec<u8>,
    pub(crate) rows: Vec<[i8; 3]>,
    /// The rows as the vector coders index them, made the first time one of
    /// them runs. Derived from `rows`: not part of the table's identity.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    wide: std::sync::OnceLock<crate::lanes::Wide>,
}

impl PartialEq for Table {
    fn eq(&self, other: &Self) -> bool {
        self.values == other.values && self.rows == other.rows
    }
}

impl Eq for Table {}

impl std::fmt::Debug for Table {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Table")
            .field("values", &self.values)
            .field("rows", &self.rows)
            .finish()
    }
}

impl Table {
    fn new(values: Vec<u8>, rows: Vec<[i8; 3]>) -> Self {
        Self {
            values,
            rows,
            #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
            wide: std::sync::OnceLock::new(),
        }
    }

    /// The rows as the vector coders index them (see `lanes::widen`).
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    pub(crate) fn wide(&self) -> &crate::lanes::Wide {
        self.wide.get_or_init(|| crate::lanes::widen(&self.rows))
    }

    /// A table from its parts: up to four distinct quality values, highest first,
    /// and exactly [`ROWS`] rows.
    ///
    /// # Errors
    /// If the parts do not have that shape.
    pub fn from_parts(values: &[u8], rows: Vec<[i8; 3]>) -> Result<Self> {
        if values.len() > 4 || values.windows(2).any(|w| w[0] <= w[1]) {
            return Err(Error::Malformed(
                "quality values must be at most four, strictly decreasing",
            ));
        }
        if rows.len() != ROWS {
            return Err(Error::Malformed("wrong number of rows"));
        }
        Ok(Self::new(values.to_vec(), rows))
    }

    /// The quality values, highest first.
    #[must_use]
    pub fn values(&self) -> &[u8] {
        &self.values
    }

    /// Rows with a logit that is not zero: what [`Table::to_bytes`] stores.
    #[must_use]
    pub fn rows_used(&self) -> usize {
        self.rows.iter().filter(|r| **r != [0, 0, 0]).count()
    }

    pub(crate) fn role(&self, quality: u8) -> Result<u8> {
        self.values
            .iter()
            .position(|&v| v == quality)
            .map(|r| r as u8)
            .ok_or(Error::UnknownValue(quality))
    }

    pub(crate) fn value(&self, role: u8) -> Result<u8> {
        self.values
            .get(role as usize)
            .copied()
            .ok_or(Error::Malformed(
                "decoded a role the table has no value for",
            ))
    }

    /// Fit a table to `reads`.
    ///
    /// Each decision's logit is a sum of one row from each of six tables. Rows of
    /// one table never occur together, so with the other five held fixed every row
    /// has its own one-dimensional problem, and a Newton step solves each. The fit
    /// cycles over the tables a few times on an evenly spaced sample of spots.
    /// All of it is integer arithmetic, on the current `rayon` pool: the result is
    /// the same on any machine at any thread count.
    ///
    /// # Errors
    /// [`Error::TooManyValues`] if the qualities take more than four values, or a
    /// shape error if the lengths do not describe the data.
    pub fn fit(reads: &Reads<'_>) -> Result<Self> {
        Self::fit_any(reads, None)
    }

    /// [`Table::fit`] for reads that each have a class: any number below [`CLASSES`]
    /// that whoever decodes the qualities knows too. In the table that goes by the bases,
    /// the class takes the place of the base after the position. Use the table with
    /// [`encode_classed`](crate::encode_classed) and
    /// [`decode_classed`](crate::decode_classed), which know of nothing in its bytes that
    /// says so.
    ///
    /// # Errors
    /// As [`Table::fit`], and if `classes` is not one class for each read.
    ///
    /// [`CLASSES`]: crate::CLASSES
    pub fn fit_classed(reads: &Reads<'_>, classes: &[u8]) -> Result<Self> {
        Self::fit_any(reads, Some(classes))
    }

    fn fit_any(reads: &Reads<'_>, classes: Option<&[u8]>) -> Result<Self> {
        check_classes(classes, reads.lens)?;
        let st = starts(
            reads.lens,
            reads.group,
            reads.bases.len(),
            Some(reads.quals.len()),
        )?;
        let mut seen = [false; 256];
        for &q in reads.quals {
            seen[q as usize] = true;
        }
        let values: Vec<u8> = (0..=255u8).rev().filter(|&v| seen[v as usize]).collect();
        if values.len() > 4 {
            return Err(Error::TooManyValues);
        }
        let mut table = Self::new(values, vec![[0; 3]; ROWS]);

        // The sample: every position of the chosen spots, with its rows and its role.
        let (g, nspots) = (reads.group, reads.lens.len() / reads.group);
        let take = SAMPLE_SPOTS.min(nspots);
        let sample = |spots: Range<usize>| -> Result<(Vec<[u32; 6]>, Vec<u8>)> {
            let mut ctx: Vec<[u32; 6]> = Vec::new();
            let mut role: Vec<u8> = Vec::new();
            for i in spots {
                // In 128 bits: the product passes 2^32 once a block has 53,688 spots, and a
                // 32-bit `usize` would then sample other spots than a 64-bit one (or overflow).
                let spot = (i as u128 * nspots as u128 / take as u128) as usize;
                let mut mate_nt = 0usize;
                let mut first: Vec<u8> = Vec::new();
                for mate in 0..g {
                    let ri = spot * g + mate;
                    let q: Vec<u8> = reads.quals[st[ri]..st[ri + 1]]
                        .iter()
                        .map(|&v| table.role(v))
                        .collect::<Result<_>>()?;
                    let lane = Lane {
                        q: &q,
                        mate_q: (mate == 1).then_some(first.as_slice()),
                        bases: &reads.bases[st[ri]..st[ri + 1]],
                        mate_bucket: if mate == 1 { mate_bucket(mate_nt) } else { 0 },
                        class: classes.map(|c| c[ri]),
                    };
                    let mut known = 0usize;
                    for (lv, &(start, stride)) in LEVELS.iter().enumerate() {
                        let mut bk = bucket(known);
                        let mut new_nt = 0usize;
                        for p in (start..q.len()).step_by(stride) {
                            ctx.push(rows(&lane, lv, p, bk).map(|r| r as u32));
                            role.push(q[p]);
                            new_nt += usize::from(q[p] != 0);
                            if lv == 0 {
                                bk = bucket(new_nt);
                            }
                        }
                        known += new_nt;
                    }
                    mate_nt = known;
                    first = q;
                }
            }
            Ok((ctx, role))
        };
        let starts: Vec<usize> = (0..take).step_by(SPOTS_AT_ONCE).collect();
        let pieces: Vec<_> = starts
            .into_par_iter()
            .map(|a| sample(a..(a + SPOTS_AT_ONCE).min(take)))
            .collect::<Result<_>>()?;
        let n = pieces.iter().map(|p| p.1.len()).sum();
        let mut ctx: Vec<[u32; 6]> = Vec::with_capacity(n);
        let mut role: Vec<u8> = Vec::with_capacity(n);
        for (c, r) in pieces {
            ctx.extend_from_slice(&c);
            role.extend_from_slice(&r);
        }

        let mut w = vec![[0i32; 3]; ROWS]; // Q16 logits
        let mut delta = vec![0i32; ROWS];
        for node in 0..3u8 {
            // Decision `node` is only asked of positions whose role is at least `node`.
            let idx: Vec<u32> = (0..role.len() as u32)
                .filter(|&i| role[i as usize] >= node)
                .collect();
            let mut logit = vec![0i32; idx.len()];
            let mut prev: Option<usize> = None; // table whose last step the logits lack
            for _ in 0..SWEEPS {
                for t in 0..6 {
                    let (lo, n) = (OFFSETS[t], SIZES[t]);
                    // One pass: absorb the previous table's step, then gather this table's
                    // gradient and curvature per row.
                    let (grad, hess) = logit
                        .par_chunks_mut(CHUNK)
                        .zip(idx.par_chunks(CHUNK))
                        .fold(
                            || (vec![0i64; n], vec![0i64; n]),
                            |(mut grad, mut hess), (logits, ids)| {
                                for (z, &i) in logits.iter_mut().zip(ids) {
                                    let c = &ctx[i as usize];
                                    if let Some(pt) = prev {
                                        *z += delta[c[pt] as usize];
                                    }
                                    let p = sigmoid(*z);
                                    let r = c[t] as usize - lo;
                                    grad[r] += if role[i as usize] == node {
                                        P_ONE - p
                                    } else {
                                        -p
                                    };
                                    hess[r] += (p * (P_ONE - p)) >> 30;
                                }
                                (grad, hess)
                            },
                        )
                        .reduce(
                            || (vec![0i64; n], vec![0i64; n]),
                            |(mut a, mut b), (c, d)| {
                                a.iter_mut().zip(&c).for_each(|(x, y)| *x += y);
                                b.iter_mut().zip(&d).for_each(|(x, y)| *x += y);
                                (a, b)
                            },
                        );
                    for r in 0..n {
                        let row = lo + r;
                        delta[row] = 0;
                        if hess[r] > 0 {
                            // (gradient - ridge * w) / (curvature + ridge), as a Q16 logit
                            let num =
                                i128::from(grad[r] - (i64::from(w[row][node as usize]) << 13)) << Q;
                            let step = (num / i128::from(hess[r] + RIDGE))
                                .clamp(-i128::from(MAX_STEP), i128::from(MAX_STEP))
                                as i32;
                            delta[row] = step;
                            w[row][node as usize] += step;
                        }
                    }
                    prev = Some(t);
                }
            }
        }
        for (row, logits) in table.rows.iter_mut().zip(&w) {
            // Q16 to sixteenths, to nearest.
            *row = logits.map(|v| ((v + (1 << 11)) >> 12).clamp(-127, 127) as i8);
        }
        Ok(table)
    }

    /// The table as bytes: how many quality values and the values, one bit per row
    /// saying whether it is stored, then the three logits of each stored row. A row
    /// is stored exactly when it is not all zero.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = vec![self.values.len() as u8];
        out.extend_from_slice(&self.values);
        let bits = out.len();
        out.resize(bits + ROWS.div_ceil(8), 0);
        for (i, r) in self.rows.iter().enumerate() {
            if *r != [0, 0, 0] {
                out[bits + i / 8] |= 1 << (i % 8);
                out.extend(r.iter().map(|&v| v as u8));
            }
        }
        out
    }

    /// Read a table written by [`Table::to_bytes`].
    ///
    /// # Errors
    /// If the bytes are not a table. Never panics, and allocates [`ROWS`] rows.
    pub fn from_bytes(src: &[u8]) -> Result<Self> {
        let (&n, rest) = src.split_first().ok_or(Error::Malformed("empty table"))?;
        let n = usize::from(n);
        if n > 4 || rest.len() < n + ROWS.div_ceil(8) {
            return Err(Error::Malformed("table ends early"));
        }
        let (values, rest) = rest.split_at(n);
        let (bits, mut rest) = rest.split_at(ROWS.div_ceil(8));
        let mut rows = vec![[0i8; 3]; ROWS];
        for i in 0..bits.len() * 8 {
            if bits[i / 8] >> (i % 8) & 1 == 0 {
                continue;
            }
            let (r, tail) = rest
                .split_first_chunk::<3>()
                .ok_or(Error::Malformed("table ends early"))?;
            if i >= ROWS || *r == [0, 0, 0] {
                return Err(Error::Malformed("table marks a row it should not"));
            }
            rows[i] = r.map(|v| v as i8);
            rest = tail;
        }
        if !rest.is_empty() {
            return Err(Error::Malformed("trailing bytes after table"));
        }
        Self::from_parts(values, rows)
    }
}

/// The format's sigmoid at a Q16 logit, as a Q30 probability: its table at
/// sixteenths, with straight lines between. Fitting to the coder's own function
/// is what makes the fitted rows right for the coder.
fn sigmoid(z: i32) -> i64 {
    let i = (z >> 12) + 768; // floor to sixteenths; the table starts at -48
    if i < 0 {
        return i64::from(SIG[0]) << 16;
    }
    if i >= 2047 {
        return i64::from(SIG[2047]) << 16;
    }
    let (a, b) = (i64::from(SIG[i as usize]), i64::from(SIG[i as usize + 1]));
    (a << 16) + (b - a) * i64::from(z & 0xFFF) * 16
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Path, decode, decode_with, encode};
    use proptest::prelude::*;

    /// Decode on every path the CPU has. They must agree: the same bytes, or an
    /// error from each. Returns what the scalar decoder returned.
    fn decode_on_every_path(
        table: &Table,
        src: &[u8],
        bases: &[u8],
        lens: &[u32],
        group: usize,
    ) -> Result<Vec<u8>> {
        let want = decode_with(Path::Scalar, table, src, bases, lens, group);
        for path in Path::ALL.into_iter().filter(|p| p.available()) {
            let got = decode_with(path, table, src, bases, lens, group);
            assert_eq!(got.as_ref().ok(), want.as_ref().ok(), "{path:?}");
        }
        want
    }

    fn block(spec: &[(Vec<u8>, Vec<u8>)]) -> (Vec<u8>, Vec<u8>, Vec<u32>) {
        let quals: Vec<u8> = spec.iter().flat_map(|r| r.0.iter().copied()).collect();
        let bases: Vec<u8> = spec
            .iter()
            .flat_map(|r| {
                r.1.iter()
                    .copied()
                    .take(r.0.len())
                    .chain(std::iter::repeat(b'N'))
                    .take(r.0.len())
            })
            .collect();
        (
            quals,
            bases,
            spec.iter().map(|r| r.0.len() as u32).collect(),
        )
    }

    #[allow(clippy::type_complexity)]
    fn reads_strategy() -> impl Strategy<Value = (usize, Vec<(Vec<u8>, Vec<u8>)>)> {
        (1..=2usize, 0..40usize, 1..=4usize).prop_flat_map(|(group, spots, nvals)| {
            let q = prop::sample::select(b"F:,#"[..nvals].to_vec());
            let read = (
                prop::collection::vec(q, 0..70),
                prop::collection::vec(prop::sample::select(b"ACGTNacgt".to_vec()), 0..70),
            );
            (Just(group), prop::collection::vec(read, spots * group))
        })
    }

    proptest! {
        /// One or two reads per spot, any lengths including zero, one to four quality values,
        /// with a fitted table that has been through its byte form.
        #[test]
        fn round_trips((group, spec) in reads_strategy()) {
            let (quals, bases, lens) = block(&spec);
            let reads = Reads { quals: &quals, bases: &bases, lens: &lens, group };
            let table = Table::fit(&reads).unwrap();
            let table = Table::from_bytes(&table.to_bytes()).unwrap();
            let coded = encode(&table, &reads).unwrap();
            prop_assert_eq!(decode(&table, &coded, &bases, &lens, group).unwrap(), quals);
        }

        /// Any rows at all still round-trip: the coder does not depend on the table being a good one.
        #[test]
        fn round_trips_with_arbitrary_rows((group, spec) in reads_strategy(), seed in any::<u64>()) {
            let (quals, bases, lens) = block(&spec);
            let reads = Reads { quals: &quals, bases: &bases, lens: &lens, group };
            let mut s = seed | 1;
            let rows = (0..ROWS).map(|_| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; [s as i8, (s >> 8) as i8, (s >> 16) as i8] }).collect();
            let table = Table::from_parts(b"F:,#", rows).unwrap();
            let coded = encode(&table, &reads).unwrap();
            prop_assert_eq!(decode(&table, &coded, &bases, &lens, group).unwrap(), quals);
        }

        /// Damaged streams and tables are errors, never panics, and a damaged table that
        /// still reads is the only spelling of the table it gives.
        #[test]
        fn hostile_bytes_do_not_panic((group, spec) in reads_strategy(), src in prop::collection::vec(any::<u8>(), 0..400), at in any::<prop::sample::Index>(), xor in 1..=255u8) {
            let _ = Table::from_bytes(&src);
            let (quals, bases, lens) = block(&spec);
            let reads = Reads { quals: &quals, bases: &bases, lens: &lens, group };
            let table = Table::fit(&reads).unwrap();
            let _ = decode_on_every_path(&table, &src, &bases, &lens, group);
            let coded = encode(&table, &reads).unwrap();
            let mut damaged = coded.clone();
            damaged[at.index(coded.len())] ^= xor;
            let _ = decode_on_every_path(&table, &damaged, &bases, &lens, group);
            let mut bytes = table.to_bytes();
            let i = at.index(bytes.len());
            let _ = Table::from_bytes(&bytes[..i]);
            bytes[i] ^= xor;
            if let Ok(other) = Table::from_bytes(&bytes) {
                prop_assert_eq!(other.to_bytes(), bytes);
                let _ = decode_on_every_path(&other, &coded, &bases, &lens, group);
            }
        }
    }

    /// With nothing to decode, a state that is not the encoder's starting one is damage.
    #[test]
    fn states_must_return_to_their_start() {
        let reads = Reads {
            quals: b"",
            bases: b"",
            lens: &[],
            group: 1,
        };
        let table = Table::fit(&reads).unwrap();
        let mut coded = encode(&table, &reads).unwrap();
        assert!(decode_on_every_path(&table, &coded, b"", &[], 1).is_ok());
        coded[0] ^= 1;
        assert!(matches!(
            decode_on_every_path(&table, &coded, b"", &[], 1),
            Err(Error::Malformed(_))
        ));
    }

    #[test]
    fn empty_block_round_trips() {
        for group in [1, 2] {
            let reads = Reads {
                quals: b"",
                bases: b"",
                lens: &[],
                group,
            };
            let table = Table::fit(&reads).unwrap();
            let coded = encode(&table, &reads).unwrap();
            assert!(decode(&table, &coded, b"", &[], group).unwrap().is_empty());
        }
    }

    #[test]
    fn more_than_four_values_is_refused() {
        let reads = Reads {
            quals: b"ABCDE",
            bases: b"ACGTA",
            lens: &[5],
            group: 1,
        };
        assert!(matches!(Table::fit(&reads), Err(Error::TooManyValues)));
        assert!(matches!(
            Table::fit(&Reads { group: 3, ..reads }),
            Err(Error::UnsupportedGroup(3))
        ));
    }

    /// The sample reaches the end of a block of more than 2^32 / 80,000 spots, where the
    /// spot index, worked out in a 32-bit `usize`, would overflow.
    #[test]
    fn sample_spans_a_block_of_many_spots() {
        let n = 100_000;
        let mut quals = vec![b'F'; n];
        quals[60_000..].fill(b'#');
        let (bases, lens) = (vec![b'A'; n], vec![1u32; n]);
        let reads = Reads {
            quals: &quals,
            bases: &bases,
            lens: &lens,
            group: 1,
        };
        let table = Table::fit(&reads).unwrap();
        // Two values, 60 to 40, in one context: 0.97 bits each, 12 KB. A sample that
        // never saw the second value would spend 15 bits on each one: 75 KB.
        let coded = encode(&table, &reads).unwrap();
        assert!(coded.len() < 16_000, "{} bytes", coded.len());
        assert_eq!(decode(&table, &coded, &bases, &lens, 1).unwrap(), quals);
    }

    /// Reads with structure to learn: quality falls along the read and read 2 follows read 1.
    fn structured(spots: usize) -> (Vec<u8>, Vec<u8>, Vec<u32>) {
        let (mut quals, mut bases, mut lens) = (Vec::new(), Vec::new(), Vec::new());
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..spots {
            let bad = rnd() % 5 == 0;
            for _mate in 0..2 {
                let len = 90 + (rnd() % 20) as usize;
                for p in 0..len {
                    let r = rnd() % 1000;
                    let fall = (p * 2) as u64 + if bad { 250 } else { 0 };
                    quals.push(if r < 20 + fall / 2 {
                        b','
                    } else if r < 30 + fall {
                        b':'
                    } else if r == 999 {
                        b'#'
                    } else {
                        b'F'
                    });
                    bases.push(b"ACGT"[(rnd() % 4) as usize]);
                }
                lens.push(len as u32);
            }
        }
        (quals, bases, lens)
    }

    #[test]
    fn fit_is_the_same_at_any_thread_count_and_learns() {
        let (quals, bases, lens) = structured(3000);
        let reads = Reads {
            quals: &quals,
            bases: &bases,
            lens: &lens,
            group: 2,
        };
        let fit = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| Table::fit(&reads).unwrap())
        };
        let (one, eight) = (fit(1), fit(8));
        assert_eq!(one, eight);
        assert_eq!(Table::from_bytes(&one.to_bytes()).unwrap(), one);
        // The fitted table codes these reads in well under the bytes an empty table needs.
        let flat = Table::from_parts(one.values(), vec![[0; 3]; ROWS]).unwrap();
        let (fitted, unfitted) = (
            encode(&one, &reads).unwrap().len(),
            encode(&flat, &reads).unwrap().len(),
        );
        assert!(fitted * 4 < unfitted * 3, "{fitted} against {unfitted}");
        assert_eq!(
            decode(&one, &encode(&one, &reads).unwrap(), &bases, &lens, 2).unwrap(),
            quals
        );
    }
}
