//! Read-length arrays in their coded forms.
//!
//! A codec stream holds its read lengths as [`fqxv_bytes::write_lens`] writes them:
//! `[varint n][flag]`, then the one length (flag 1) or every length (flag 0). An
//! archive with the container's `CODED_LENS` feature bit may hold two more forms:
//!
//! ```text
//! flag 2 (coded):     [varint total][u8 members][varint len][len bytes]
//! flag 3 (elsewhere): [varint total]
//! ```
//!
//! `total` is the sum of the lengths. Flag 3 stores no lengths: they are those of
//! the block's sequence stream, which the decoder has to supply. Releases without
//! the feature bit read any nonzero flag as "all equal", so a writer must not use
//! these forms without setting it.
//!
//! The coder is an adaptive binary model of each length: how many bits it has, then
//! those below the highest. It keeps a model for each read of a spot (`members`),
//! as mates of different runs have different lengths.

use crate::{Decoder, Encoder, OVERRUN_CHECK};
use fqxv_bytes::{
    MAX_LENS, Reader, ReaderError, read_lens_bounded, sum_lens, write_lens, write_varint,
};

const FLAG_CODED: u8 = 2;
/// The flag of an array that stores no lengths ([`Form::Elsewhere`]).
pub const FLAG_ELSEWHERE: u8 = 3;

/// The most reads of a spot that get a model of their own.
const MAX_MEMBERS: usize = 4;
/// Bits below the highest that are modelled in the context of those above them. Any
/// lower ones are close to uniform, and stored as they are.
const TOP_BITS: u32 = 12;
/// A length has up to 32 bits, so its bit count takes six.
const CLASS_BITS: u32 = 6;
const PROB_BITS: u32 = 16;
/// The probability of a 1 stays this far from 0 and 1.
const PROB_FLOOR: u32 = 32;
/// How slowly a probability settles, as a shift.
const RATE: u8 = 6;

/// How [`write()`] stores the lengths.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// As [`write_lens`] does, which every release reads.
    Plain,
    /// Coded, by a model for each of `members` reads of a spot.
    Coded {
        /// Reads in a spot.
        members: u8,
    },
    /// Not at all: the sequence stream has them.
    Elsewhere,
}

/// Append `lens` to `out` in `form`. Equal lengths, and any that `form` would not
/// make smaller, are written as [`write_lens`] writes them.
pub fn write(out: &mut Vec<u8>, lens: &[u32], form: Form) {
    let start = out.len();
    write_lens(out, lens);
    let equal = lens.windows(2).all(|w| w[0] == w[1]);
    if form == Form::Plain || equal {
        return;
    }
    let mut other = Vec::new();
    write_varint(&mut other, lens.len() as u64);
    let total: u64 = lens.iter().map(|&l| u64::from(l)).sum();
    match form {
        Form::Coded { members } => {
            let members = members.clamp(1, MAX_MEMBERS as u8);
            other.push(FLAG_CODED);
            write_varint(&mut other, total);
            other.push(members);
            let coded = encode(lens, usize::from(members));
            write_varint(&mut other, coded.len() as u64);
            other.extend_from_slice(&coded);
        }
        Form::Elsewhere => {
            other.push(FLAG_ELSEWHERE);
            write_varint(&mut other, total);
        }
        Form::Plain => return,
    }
    if other.len() < out.len() - start {
        out.truncate(start);
        out.extend_from_slice(&other);
    }
}

/// `stream`, whose lengths `lens` are at `at` in the [`write_lens`] form, with them
/// in `form` instead. A stream that does not hold that form there is left as it is.
#[must_use]
pub fn replace(mut stream: Vec<u8>, at: usize, lens: &[u32], form: Form) -> Vec<u8> {
    let mut plain = Vec::new();
    write_lens(&mut plain, lens);
    let end = at + plain.len();
    if form == Form::Plain || stream.get(at..end) != Some(&plain[..]) {
        debug_assert!(form == Form::Plain, "no read lengths at {at}");
        return stream;
    }
    let mut new = Vec::new();
    write(&mut new, lens, form);
    stream.splice(at..end, new);
    stream
}

/// The flag of the array that `r` is at.
fn peek<E: ReaderError>(r: &Reader<'_, E>) -> Result<u8, E> {
    let mut r = Reader::<E>::new(r.rest());
    r.varint()?;
    r.u8()
}

/// Read an array in any form, refusing one of more than `max_reads` reads before
/// anything is sized by it. `given` are the lengths of the block's sequence, for
/// an array that stores none of its own; without them such an array is refused.
///
/// # Errors
/// If the array is cut short, states too much, or does not agree with itself or
/// with `given`.
pub fn read<E: ReaderError>(
    r: &mut Reader<'_, E>,
    max_reads: usize,
    given: Option<&[u32]>,
) -> Result<Vec<u32>, E> {
    let flag = peek(r)?;
    if flag != FLAG_CODED && flag != FLAG_ELSEWHERE {
        return read_lens_bounded(r, max_reads);
    }
    let n = usize::try_from(r.varint()?).map_err(|_| E::oversized())?;
    if n > max_reads.min(MAX_LENS) {
        return Err(E::oversized());
    }
    r.u8()?;
    let total = r.varint()?;
    let lens = if flag == FLAG_ELSEWHERE {
        let given = given.filter(|g| g.len() == n).ok_or_else(E::truncated)?;
        let mut lens = Vec::new();
        lens.try_reserve_exact(n).map_err(|_| E::oversized())?;
        lens.extend_from_slice(given);
        lens
    } else {
        let members = usize::from(r.u8()?);
        if !(1..=MAX_MEMBERS).contains(&members) {
            return Err(E::oversized());
        }
        decode(r.take_stream()?, n, members)?
    };
    let sum = lens.iter().map(|&l| u64::from(l)).sum::<u64>();
    if sum != total {
        return Err(E::oversized());
    }
    Ok(lens)
}

/// The sum of the lengths in an array of any form, without reading the lengths.
///
/// # Errors
/// As [`sum_lens`].
pub fn total<E: ReaderError>(r: &mut Reader<'_, E>) -> Result<u64, E> {
    let flag = peek(r)?;
    if flag != FLAG_CODED && flag != FLAG_ELSEWHERE {
        return sum_lens(r);
    }
    r.varint()?;
    r.u8()?;
    r.varint()
}

/// An adaptive probability that the next bit is 1.
#[derive(Clone, Copy)]
struct Bit {
    p: u16,
    /// The shift of the next update: small at first, to learn fast.
    rate: u8,
}

impl Bit {
    const NEW: Bit = Bit {
        p: 1 << (PROB_BITS - 1),
        rate: 1,
    };

    fn p(self) -> u32 {
        u32::from(self.p).clamp(PROB_FLOOR, (1 << PROB_BITS) - PROB_FLOOR)
    }

    fn update(&mut self, bit: u32) {
        if bit == 1 {
            self.p += (u16::MAX - self.p) >> self.rate;
        } else {
            self.p -= self.p >> self.rate;
        }
        self.rate = (self.rate + 1).min(RATE);
    }

    fn encode(&mut self, enc: &mut Encoder, bit: u32) {
        let p = self.p();
        if bit == 1 {
            enc.encode(0, p, 1 << PROB_BITS);
        } else {
            enc.encode(p, (1 << PROB_BITS) - p, 1 << PROB_BITS);
        }
        self.update(bit);
    }

    fn decode(&mut self, dec: &mut Decoder<'_>) -> u32 {
        let bit = dec.decode_bit(self.p(), PROB_BITS);
        self.update(bit);
        bit
    }
}

/// The models of one read of a spot.
struct Member {
    /// A tree over the bit count.
    class: [Bit; 1 << CLASS_BITS],
    /// For each bit count, a tree over the highest bits below the first. Made as
    /// they are met: a file has few.
    below: [Vec<Bit>; 33],
}

impl Member {
    fn new() -> Self {
        Member {
            class: [Bit::NEW; 1 << CLASS_BITS],
            below: std::array::from_fn(|_| Vec::new()),
        }
    }

    fn below(&mut self, class: u32) -> &mut [Bit] {
        let tree = &mut self.below[class as usize];
        if tree.is_empty() {
            let modelled = class.saturating_sub(1).min(TOP_BITS);
            tree.resize(1 << modelled, Bit::NEW);
        }
        tree
    }
}

fn encode(lens: &[u32], members: usize) -> Vec<u8> {
    let mut models: Vec<Member> = (0..members).map(|_| Member::new()).collect();
    let mut enc = Encoder::new();
    for (i, &len) in lens.iter().enumerate() {
        let m = &mut models[i % members];
        let class = 32 - len.leading_zeros();
        let mut node = 1;
        for k in (0..CLASS_BITS).rev() {
            let bit = (class >> k) & 1;
            m.class[node].encode(&mut enc, bit);
            node = node * 2 + bit as usize;
        }
        let tree = m.below(class);
        let mut node = 1;
        for (j, k) in (0..class.saturating_sub(1)).rev().enumerate() {
            let bit = (len >> k) & 1;
            if (j as u32) < TOP_BITS {
                tree[node].encode(&mut enc, bit);
                node = node * 2 + bit as usize;
            } else {
                enc.encode(bit, 1, 2);
            }
        }
    }
    enc.finish()
}

/// `n` lengths from `src`. A damaged stream is given up on soon after its end.
fn decode<E: ReaderError>(src: &[u8], n: usize, members: usize) -> Result<Vec<u32>, E> {
    let mut models: Vec<Member> = (0..members).map(|_| Member::new()).collect();
    let mut dec = Decoder::new(src);
    let mut lens = Vec::new();
    // Not the whole of a stated count at once: it has yet to prove itself.
    lens.try_reserve(n.min(1 << 20))
        .map_err(|_| E::oversized())?;
    for i in 0..n {
        if i % OVERRUN_CHECK == 0 && dec.overrun() {
            return Err(E::truncated());
        }
        let m = &mut models[i % members];
        let mut node = 1;
        for _ in 0..CLASS_BITS {
            node = node * 2 + m.class[node].decode(&mut dec) as usize;
        }
        let class = (node - (1 << CLASS_BITS)) as u32;
        if class > 32 {
            return Err(E::oversized());
        }
        let tree = m.below(class);
        let (mut len, mut node) = (u32::from(class > 0), 1);
        for j in 0..class.saturating_sub(1) {
            let bit = if j < TOP_BITS {
                let bit = tree[node].decode(&mut dec);
                node = node * 2 + bit as usize;
                bit
            } else {
                let bit = u32::from(dec.freq(2) >= 1);
                dec.decode(bit, 1);
                bit
            };
            len = (len << 1) | bit;
        }
        lens.try_reserve(1).map_err(|_| E::oversized())?;
        lens.push(len);
    }
    if dec.overrun() {
        return Err(E::truncated());
    }
    Ok(lens)
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    #[derive(Debug, PartialEq)]
    struct Bad;

    impl ReaderError for Bad {
        fn truncated() -> Self {
            Bad
        }
        fn bad_varint() -> Self {
            Bad
        }
        fn oversized() -> Self {
            Bad
        }
    }

    fn round_trip(lens: &[u32], form: Form) -> usize {
        let mut out = Vec::new();
        write(&mut out, lens, form);
        let given = (form == Form::Elsewhere).then_some(lens);
        let mut r = Reader::<Bad>::new(&out);
        assert_eq!(read(&mut r, lens.len(), given).unwrap(), lens);
        assert!(r.rest().is_empty());
        let mut r = Reader::<Bad>::new(&out);
        assert_eq!(
            total(&mut r).unwrap(),
            lens.iter().map(|&l| u64::from(l)).sum::<u64>()
        );
        out.len()
    }

    #[test]
    fn small_rna_lengths_take_a_few_bits_each() {
        let lens: Vec<u32> = (0..10_000u32).map(|i| 21 + (i * i % 7) % 3).collect();
        assert!(round_trip(&lens, Form::Coded { members: 1 }) < 3000);
        assert!(round_trip(&lens, Form::Elsewhere) < 10);
    }

    #[test]
    fn the_widest_lengths_round_trip() {
        let mut lens = vec![0, u32::MAX, 1, 1 << 31, 12345, 0, 1 << 13];
        lens.extend(std::iter::repeat_n(150, 500));
        round_trip(&lens, Form::Coded { members: 2 });
    }

    #[test]
    fn a_plain_array_reads_as_before() {
        for lens in [vec![], vec![7; 5], vec![1, 2, 3]] {
            round_trip(&lens, Form::Plain);
        }
    }

    #[test]
    fn lengths_kept_elsewhere_must_be_supplied_and_agree() {
        let lens: Vec<u32> = (100..200).collect();
        let mut out = Vec::new();
        write(&mut out, &lens, Form::Elsewhere);
        let mut other = lens.clone();
        other[0] += 1;
        for given in [None, Some(&other[..]), Some(&lens[1..])] {
            assert!(read(&mut Reader::<Bad>::new(&out), 100, given).is_err());
        }
        assert!(read(&mut Reader::<Bad>::new(&out), 99, Some(&lens)).is_err());
    }

    #[test]
    fn a_cut_or_overstated_stream_is_refused() {
        let lens: Vec<u32> = (0..2000).map(|i| 20 + i % 9).collect();
        let mut out = Vec::new();
        write(&mut out, &lens, Form::Coded { members: 1 });
        assert!(read(&mut Reader::<Bad>::new(&out[..out.len() - 1]), 2000, None).is_err());
        // A handful of bytes that state the most reads there can be.
        let mut bomb = Vec::new();
        write_varint(&mut bomb, MAX_LENS as u64);
        bomb.extend_from_slice(&[FLAG_CODED, 0, 1, 2, 0xab, 0xcd]);
        assert!(read(&mut Reader::<Bad>::new(&bomb), usize::MAX, None).is_err());
    }

    proptest! {
        #[test]
        fn any_lengths_round_trip(
            lens in proptest::collection::vec(any::<u32>(), 0..200),
            members in 0u8..8,
        ) {
            round_trip(&lens, Form::Coded { members });
        }

        #[test]
        fn garbage_never_panics(bytes in proptest::collection::vec(any::<u8>(), 0..200)) {
            let _ = read(&mut Reader::<Bad>::new(&bytes), 1 << 16, Some(&[1, 2]));
            let _ = total(&mut Reader::<Bad>::new(&bytes));
        }
    }
}
