//! UUIDs and number lists, taken out of the names before they are split into tokens.
//!
//! Split into digits and other bytes, a UUID is anything from 1 to 20 or so tokens, and
//! whatever follows it lands in another column in every name. A list of numbers
//! (`mv:B:c,5,1,0,0,1`) has a length of its own and does the same. Here each becomes
//! one byte in the name, a mark, and its contents go elsewhere. What is left of the
//! names lines up again, and is coded as names are otherwise.
//!
//! **UUIDs** are of the form 8-4-4-4-12, with their letters in one case, the same for all
//! of a stream. The mark tells where to find the UUID: [`FIRST`] in this name,
//! [`ABOVE`] at the same place in the name before, [`SEEN`] somewhere in the block, or
//! [`NEW`]. Only a new one is stored, as 16 bytes.
//!
//! **Lists** are at least [`MIN_LIST`] numbers, each after a comma and written without
//! leading zeros. Lists whose field starts with the same bytes share a stream, so that
//! base modification scores, say, are not mixed with move tables. The decoder sees that
//! start of the field before the list, so nothing has to say which stream it is. A list
//! that is the same as the last one of its stream has a mark of its own, [`REPEAT`].
//!
//! A name that has one of the marks in it already is not coded this way, nor is any other
//! name of its block.

use std::collections::HashMap;

use fqxv_bytes::write_varint;
use fqxv_range::wide::{Decoder, Encoder};

use crate::coords::{Bit, Coder};
use crate::{Cursor, Error, Result, delta_planes, push_stream, read_planes, read_stream};

/// A UUID the block has not had yet.
const NEW: u8 = 1;
/// The first UUID of this name.
const FIRST: u8 = 2;
/// The UUID that has the same place among those of the name before.
const ABOVE: u8 = 3;
/// A UUID the block has had. Its number follows in a stream.
const SEEN: u8 = 4;
/// A list of numbers.
const LIST: u8 = 5;
/// The same list as the last one of its stream.
const REPEAT: u8 = 6;

/// The letters of the stream's UUIDs are capitals.
const CAPITALS: u8 = 1;

/// Length of a written UUID, and where its first hyphen is.
const UUID_LEN: usize = 36;
const UUID_HYPHEN: usize = 8;

/// Fewest numbers in a list. Shorter ones are common in ordinary names.
const MIN_LIST: usize = 4;
/// Most digits of a number in a list.
const MAX_DIGITS: usize = 9;
/// How many bytes at the start of a field decide which stream its lists are in.
const KEY_LEN: usize = 6;
/// Most streams of lists. The last one takes the lists of every further kind of field.
const MAX_STREAMS: usize = 16;
/// Names are coded this way only if their stream has no more numbers in lists, stored
/// UUIDs and references to them than this per byte, with [`MIN_NUMBERS`] allowed in any
/// case. It bounds what a damaged stream can ask for.
const MAX_NUMBERS_PER_BYTE: usize = 1 << 12;
const MIN_NUMBERS: usize = 1 << 20;

/// Forms of a stream of lists: byte planes of the numbers, or a first number and then
/// only zeros and ones.
const PLANES: u8 = 0;
const FLAGS: u8 = 1;

type Uuid = [u8; 16];

/// The UUID that `text` starts with, and whether its letters are capitals if it has any.
fn parse_uuid(text: &[u8]) -> Option<(Uuid, Option<bool>)> {
    let text = text.get(..UUID_LEN)?;
    let mut id = [0; 16];
    let mut capitals = None;
    let mut digits = 0;
    for (i, &c) in text.iter().enumerate() {
        if matches!(i, UUID_HYPHEN | 13 | 18 | 23) {
            if c != b'-' {
                return None;
            }
            continue;
        }
        let digit = char::from(c).to_digit(16)? as u8;
        if c.is_ascii_alphabetic() {
            let capital = c.is_ascii_uppercase();
            if *capitals.get_or_insert(capital) != capital {
                return None;
            }
        }
        id[digits / 2] = id[digits / 2] << 4 | digit;
        digits += 1;
    }
    Some((id, capitals))
}

fn push_uuid(out: &mut Vec<u8>, id: &Uuid, capitals: bool) {
    let digits: &[u8; 16] = if capitals {
        b"0123456789ABCDEF"
    } else {
        b"0123456789abcdef"
    };
    for (i, b) in id.iter().enumerate() {
        if matches!(i, 4 | 6 | 8 | 10) {
            out.push(b'-');
        }
        out.extend([digits[usize::from(b >> 4)], digits[usize::from(b & 15)]]);
    }
}

/// The length of the list that `text` starts with, comma first, and how many numbers it has.
fn find_list(text: &[u8]) -> Option<(usize, u32)> {
    let (mut end, mut count) = (0, 0);
    while text.get(end) == Some(&b',') {
        let digits = &text[end + 1..];
        let n = digits.iter().take_while(|c| c.is_ascii_digit()).count();
        if n == 0 || n > MAX_DIGITS || (n > 1 && digits[0] == b'0') || count == u32::MAX {
            break;
        }
        end += 1 + n;
        count += 1;
    }
    (count as usize >= MIN_LIST).then_some((end, count))
}

fn push_number(out: &mut Vec<u8>, mut n: u32) {
    let mut digits = [0; 10];
    let mut at = digits.len();
    loop {
        at -= 1;
        digits[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[at..]);
}

/// Which stream the lists of each kind of field are in, by order of appearance.
#[derive(Default)]
struct Keys(Vec<Vec<u8>>);

impl Keys {
    /// The stream of a list in a field that has the bytes `field` before it.
    fn stream(&mut self, field: &[u8]) -> usize {
        let key = &field[..field.len().min(KEY_LEN)];
        if let Some(i) = self.0.iter().position(|k| k == key) {
            return i;
        }
        if self.0.len() < MAX_STREAMS - 1 {
            self.0.push(key.to_vec());
            return self.0.len() - 1;
        }
        MAX_STREAMS - 1
    }
}

/// Lists that share a stream.
#[derive(Default)]
struct Lists {
    lens: Vec<u32>,
    numbers: Vec<u32>,
    /// How many numbers the repeated lists have. Used only to encode.
    repeated: usize,
}

impl Lists {
    /// `[form] [varint number of lists]`, their lengths, and the numbers.
    fn encode(&self) -> Result<Vec<u8>> {
        let mut head = Vec::new();
        write_varint(&mut head, self.lens.len() as u64);
        head.extend(delta_planes(&self.lens)?);
        let numbers = delta_planes(&self.numbers)?;
        let flags = self.encode_flags()?;
        let (form, body) = match flags {
            Some(flags) if flags.len() < numbers.len() => (FLAGS, flags),
            _ => (PLANES, numbers),
        };
        Ok([&[form], &head[..], &body].concat())
    }

    /// The first number of each list, then `[varint length]` and the range-coded rest.
    fn encode_flags(&self) -> Result<Option<Vec<u8>>> {
        let mut firsts = Vec::with_capacity(self.lens.len());
        let mut enc = Encoder::new();
        let mut model = FlagModel::new();
        let mut rest = &self.numbers[..];
        for &len in &self.lens {
            let (list, after) = rest.split_at(len as usize);
            rest = after;
            firsts.push(list[0]);
            model.start();
            for &n in &list[1..] {
                if n > 1 {
                    return Ok(None);
                }
                model.code(&mut enc, n == 1);
            }
        }
        let mut out = delta_planes(&firsts)?;
        let coded = enc.finish();
        write_varint(&mut out, coded.len() as u64);
        out.extend(coded);
        Ok(Some(out))
    }

    /// Read what [`Lists::encode`] wrote. `lists` and `numbers` are how many may still
    /// come, and are reduced by those that did.
    fn read(r: &mut Cursor<'_>, lists: &mut usize, numbers: &mut usize) -> Result<Self> {
        let form = r.u8()?;
        let n = r.varint()?;
        let n = usize::try_from(n).ok().filter(|n| n <= lists);
        let n = n.ok_or(Error::Malformed("more lists than marks"))?;
        *lists -= n;
        let lens: Vec<u32> = read_planes(r, n)?;
        let mut total = 0usize;
        for &len in &lens {
            total = total.saturating_add(len as usize);
        }
        if lens.len() != n || lens.contains(&0) || total > *numbers {
            return Err(Error::Malformed("bad list lengths"));
        }
        *numbers -= total;
        let numbers = match form {
            PLANES => read_planes(r, total)?,
            FLAGS => Self::read_flags(r, &lens, total)?,
            _ => return Err(Error::Malformed("unknown form of lists")),
        };
        if numbers.len() != total {
            return Err(Error::Malformed("list length mismatch"));
        }
        Ok(Lists {
            lens,
            numbers,
            repeated: 0,
        })
    }

    fn read_flags(r: &mut Cursor<'_>, lens: &[u32], total: usize) -> Result<Vec<u32>> {
        let bad = || Error::Malformed("list length mismatch");
        let firsts: Vec<u32> = read_planes(r, lens.len())?;
        if firsts.len() != lens.len() {
            return Err(bad());
        }
        let len = r.varint()? as usize;
        let mut dec = Decoder::new(r.take(len)?);
        let mut model = FlagModel::new();
        let mut numbers = Vec::new();
        numbers
            .try_reserve_exact(total)
            .map_err(|_| Error::Malformed("lists too large to allocate"))?;
        for (&first, &len) in firsts.iter().zip(lens) {
            numbers.push(first);
            model.start();
            for _ in 1..len {
                numbers.push(u32::from(model.code(&mut dec, false)));
            }
            if dec.overrun() {
                return Err(bad());
            }
        }
        if dec.finished() {
            Ok(numbers)
        } else {
            Err(bad())
        }
    }
}

/// Predicts a flag from how long ago the last three ones were.
struct FlagModel {
    bits: Vec<Bit>,
    since: usize,
    /// The last two distances between ones.
    gaps: [usize; 2],
}

impl FlagModel {
    const MAX_SINCE: usize = 63;

    fn new() -> Self {
        FlagModel {
            bits: vec![Bit::NEW; (Self::MAX_SINCE + 1) * 64],
            since: 0,
            gaps: [0; 2],
        }
    }

    /// Start the next list.
    fn start(&mut self) {
        self.since = 0;
        self.gaps = [0; 2];
    }

    #[inline]
    fn code<C: Coder>(&mut self, c: &mut C, flag: bool) -> bool {
        let size = |gap: usize| (usize::BITS - gap.leading_zeros()).min(7) as usize;
        let ctx = self.since * 64 + size(self.gaps[0]) * 8 + size(self.gaps[1]);
        let flag = c.bit(&mut self.bits[ctx], flag);
        if flag {
            self.gaps = [self.since, self.gaps[0]];
            self.since = 0;
        } else {
            self.since = (self.since + 1).min(Self::MAX_SINCE);
        }
        flag
    }
}

/// The new UUIDs: `[u16 which bytes are coded]`, those bytes of all UUIDs, a stream for
/// each of the 16 positions, and then the other positions as they are. Most of a UUID
/// is random, and a frequency table would only add to it.
fn push_ids(out: &mut Vec<u8>, ids: &[Uuid]) -> Result<()> {
    let mut mask = 0u16;
    let (mut coded, mut raw) = (Vec::new(), Vec::new());
    for i in 0..16 {
        let bytes: Vec<u8> = ids.iter().map(|id| id[i]).collect();
        let mut stream = Vec::new();
        push_stream(&mut stream, &bytes)?;
        if stream.len() < bytes.len() {
            mask |= 1 << i;
            coded.extend(stream);
        } else {
            raw.extend(bytes);
        }
    }
    out.extend(mask.to_le_bytes());
    out.extend(coded);
    out.extend(raw);
    Ok(())
}

/// Inverse of [`push_ids`], for `n` of them.
fn read_ids(r: &mut Cursor<'_>, n: usize) -> Result<Vec<Uuid>> {
    let mask = u16::from_le_bytes([r.u8()?, r.u8()?]);
    let mut ids = vec![[0; 16]; n];
    for coded in [true, false] {
        for i in (0..16).filter(|i| (mask >> i & 1 != 0) == coded) {
            let stream;
            let bytes = if coded {
                stream = read_stream(r, n)?;
                &stream[..]
            } else {
                r.take(n)?
            };
            if bytes.len() != n {
                return Err(Error::Malformed("UUID stream length mismatch"));
            }
            for (id, &b) in ids.iter_mut().zip(bytes) {
                id[i] = b;
            }
        }
    }
    Ok(ids)
}

/// Names with their UUIDs and lists taken out.
#[derive(Default)]
pub(crate) struct Units {
    /// The names, one after the other, and where each ends.
    text: Vec<u8>,
    ends: Vec<usize>,
    capitals: Option<bool>,
    /// The distinct UUIDs, the number of each, and those of the last name and this one.
    ids: Vec<Uuid>,
    numbers: HashMap<Uuid, usize>,
    above: Vec<usize>,
    here: Vec<usize>,
    /// The UUIDs of the [`SEEN`] marks.
    seen: Vec<u64>,
    keys: Keys,
    lists: Vec<Lists>,
}

impl Units {
    /// Take the UUIDs out of `names`, and the number lists `with_lists`. `None` if there
    /// are none, or if a name has a byte that is a mark.
    pub(crate) fn take(names: &[&[u8]], with_lists: bool) -> Option<Self> {
        let mut units = Units::default();
        for name in names {
            if !units.push_name(name, with_lists) {
                return None;
            }
        }
        (units.has_lists() || !units.ids.is_empty()).then_some(units)
    }

    pub(crate) fn has_lists(&self) -> bool {
        !self.lists.is_empty()
    }

    /// `false` if the name has a mark in it.
    fn push_name(&mut self, name: &[u8], with_lists: bool) -> bool {
        // Up to where the name is in `text`, where the field begins, and what is looked at.
        let (mut done, mut field, mut i) = (0, 0, 0);
        while let Some(&b) = name.get(i) {
            let (start, end) = match b {
                NEW..=REPEAT => return false,
                b'\t' | b' ' => {
                    field = i + 1;
                    (i, i)
                }
                b'-' if i >= done + UUID_HYPHEN => {
                    let start = i - UUID_HYPHEN;
                    match self.uuid(name, start) {
                        Some(mark) => {
                            self.text.extend_from_slice(&name[done..start]);
                            self.text.push(mark);
                            (start, start + UUID_LEN)
                        }
                        None => (i, i),
                    }
                }
                b',' if with_lists => match self.list(name, field, i) {
                    Some((mark, len)) => {
                        self.text.extend_from_slice(&name[done..i]);
                        self.text.push(mark);
                        (i, i + len)
                    }
                    None => (i, i),
                },
                _ => (i, i),
            };
            if end > start {
                (done, i) = (end, end);
            } else {
                i += 1;
            }
        }
        self.text.extend_from_slice(&name[done..]);
        self.ends.push(self.text.len());
        std::mem::swap(&mut self.above, &mut self.here);
        self.here.clear();
        true
    }

    /// The mark for the UUID at `start`, if there is one.
    fn uuid(&mut self, name: &[u8], start: usize) -> Option<u8> {
        // Part of something longer, more likely.
        let joined = |b: &u8| b.is_ascii_hexdigit() || *b == b'-';
        if start > 0 && joined(&name[start - 1]) || name.get(start + UUID_LEN).is_some_and(joined) {
            return None;
        }
        let (id, capitals) = parse_uuid(&name[start..])?;
        if let Some(c) = capitals
            && *self.capitals.get_or_insert(c) != c
        {
            return None;
        }
        let known = self.ids.len();
        let number = *self.numbers.entry(id).or_insert(known);
        let mark = if number == known {
            self.ids.push(id);
            NEW
        } else if self.here.first() == Some(&number) {
            FIRST
        } else if self.above.get(self.here.len()) == Some(&number) {
            ABOVE
        } else {
            self.seen.push(number as u64);
            SEEN
        };
        self.here.push(number);
        Some(mark)
    }

    /// The mark for the list that starts at the comma `at`, and its length, if there is one.
    fn list(&mut self, name: &[u8], field: usize, at: usize) -> Option<(u8, usize)> {
        let (len, count) = find_list(&name[at..])?;
        let stream = self.keys.stream(&name[field..at]);
        if self.lists.len() <= stream {
            self.lists.resize_with(stream + 1, Lists::default);
        }
        let Lists {
            lens,
            numbers,
            repeated,
        } = &mut self.lists[stream];
        let start = numbers.len();
        let written = name[at + 1..at + len].split(|&c| c == b',');
        numbers.extend(written.map(|digits| {
            let digit = |v, c: &u8| v * 10 + u32::from(c - b'0');
            digits.iter().fold(0, digit)
        }));
        let last = lens.last().map_or(0, |&n| n as usize);
        if numbers[start - last..start] == numbers[start..] {
            numbers.truncate(start);
            *repeated += count as usize;
            return Some((REPEAT, len));
        }
        lens.push(count);
        Some((LIST, len))
    }

    /// The names without what was taken out of them.
    pub(crate) fn names(&self) -> Vec<&[u8]> {
        let mut start = 0;
        let mut names = Vec::with_capacity(self.ends.len());
        for &end in &self.ends {
            names.push(&self.text[start..end]);
            start = end;
        }
        names
    }

    /// Append what follows the version byte. `names` is the coded [`Units::names`].
    /// `false` if there is more than a decoder accepts.
    pub(crate) fn write(&self, names: &[u8], out: &mut Vec<u8>) -> Result<bool> {
        let start = out.len();
        out.push(if self.capitals == Some(true) {
            CAPITALS
        } else {
            0
        });
        write_varint(out, names.len() as u64);
        out.extend_from_slice(names);
        push_ids(out, &self.ids)?;
        out.extend(delta_planes(&self.seen)?);
        out.push(self.lists.len() as u8);
        for lists in &self.lists {
            out.extend(lists.encode()?);
        }
        let numbers = self.lists.iter().map(|l| l.numbers.len() + l.repeated);
        let numbers = numbers.sum::<usize>() + self.ids.len() + self.seen.len();
        Ok(numbers <= max_numbers(out.len() - start))
    }
}

/// Most numbers and UUIDs that a stream of `len` bytes may have.
fn max_numbers(len: usize) -> usize {
    len.saturating_mul(MAX_NUMBERS_PER_BYTE).max(MIN_NUMBERS)
}

/// Whether UUIDs are in capitals, and the stream of the names that [`Units::write`] was
/// given. `r` is just past the version byte.
pub(crate) fn inner_stream<'a>(r: &mut Cursor<'a>) -> Result<(bool, &'a [u8])> {
    let capitals = match r.u8()? {
        0 => false,
        CAPITALS => true,
        _ => return Err(Error::Malformed("unknown name stream flags")),
    };
    let len = r.varint()? as usize;
    Ok((capitals, r.take(len)?))
}

/// The names of a stream, of which `src` is what follows the version byte. `inner` decodes
/// the names that [`Units::write`] was given.
pub(crate) fn decode(
    src: &[u8],
    inner: impl FnOnce(&[u8]) -> Result<Vec<Vec<u8>>>,
) -> Result<Vec<Vec<u8>>> {
    let mut r = Cursor::new(src);
    let (capitals, stream) = inner_stream(&mut r)?;
    let mut names = inner(stream)?;

    // The marks say how much of everything there is.
    let mut marks = [0usize; REPEAT as usize + 1];
    for &b in names.iter().flatten() {
        if b <= REPEAT {
            marks[usize::from(b)] += 1;
        }
    }
    let stored = marks[usize::from(NEW)] + marks[usize::from(SEEN)];
    let mut numbers_left = max_numbers(src.len())
        .checked_sub(stored)
        .ok_or(Error::Malformed("more UUIDs than the stream can hold"))?;
    let ids = read_ids(&mut r, marks[usize::from(NEW)])?;
    let seen: Vec<u64> = read_planes(&mut r, marks[usize::from(SEEN)])?;
    let n_streams = usize::from(r.u8()?);
    if n_streams > MAX_STREAMS {
        return Err(Error::Malformed("too many streams of lists"));
    }
    let mut lists = Vec::with_capacity(n_streams);
    let mut lists_left = marks[usize::from(LIST)];
    for _ in 0..n_streams {
        lists.push(Lists::read(&mut r, &mut lists_left, &mut numbers_left)?);
    }
    if lists_left > 0 || !r.rest().is_empty() {
        return Err(Error::Malformed("name stream length mismatch"));
    }

    let mut writer = Writer {
        capitals,
        ids: &ids,
        next_id: 0,
        above: Vec::new(),
        here: Vec::new(),
        seen: seen.iter(),
        keys: Keys::default(),
        lists: lists
            .iter()
            .map(|l| ListsLeft {
                lens: l.lens.iter(),
                numbers: &l.numbers,
                last: &[],
            })
            .collect(),
        numbers_left,
    };
    let mut full = Vec::new();
    for name in &mut names {
        full.clear();
        writer.restore(name, &mut full)?;
        name.clear();
        name.extend_from_slice(&full);
    }
    Ok(names)
}

/// Puts UUIDs and lists back into names.
struct Writer<'a> {
    capitals: bool,
    ids: &'a [Uuid],
    /// How many of `ids` there have been.
    next_id: usize,
    /// The numbers of the UUIDs in the last name and this one.
    above: Vec<usize>,
    here: Vec<usize>,
    seen: std::slice::Iter<'a, u64>,
    keys: Keys,
    lists: Vec<ListsLeft<'a>>,
    /// How many more numbers repeated lists may have.
    numbers_left: usize,
}

/// The lists of a stream that have not been written yet, and the last one that was.
struct ListsLeft<'a> {
    lens: std::slice::Iter<'a, u32>,
    numbers: &'a [u32],
    last: &'a [u32],
}

impl Writer<'_> {
    fn restore(&mut self, name: &[u8], out: &mut Vec<u8>) -> Result<()> {
        let mut field = 0;
        for &b in name {
            match b {
                NEW..=SEEN => self.push_uuid(b, out)?,
                LIST | REPEAT => {
                    let stream = self.keys.stream(&out[field..]);
                    self.push_list(b, stream, out)?;
                }
                _ => {
                    out.push(b);
                    if b == b'\t' || b == b' ' {
                        field = out.len();
                    }
                }
            }
        }
        std::mem::swap(&mut self.above, &mut self.here);
        self.here.clear();
        Ok(())
    }

    fn push_uuid(&mut self, mark: u8, out: &mut Vec<u8>) -> Result<()> {
        let number = match mark {
            NEW => {
                self.next_id += 1;
                Some(self.next_id - 1)
            }
            FIRST => self.here.first().copied(),
            ABOVE => self.above.get(self.here.len()).copied(),
            _ => self.seen.next().and_then(|&n| usize::try_from(n).ok()),
        };
        let number = number.filter(|&n| n < self.next_id);
        let number = number.ok_or(Error::Malformed("unknown UUID"))?;
        let id = self.ids.get(number);
        push_uuid(
            out,
            id.ok_or(Error::Malformed("unknown UUID"))?,
            self.capitals,
        );
        self.here.push(number);
        Ok(())
    }

    fn push_list(&mut self, mark: u8, stream: usize, out: &mut Vec<u8>) -> Result<()> {
        let missing = Error::Malformed("missing list");
        let Some(lists) = self.lists.get_mut(stream) else {
            return Err(missing);
        };
        if mark == LIST {
            let len = lists.lens.next();
            let list = len.and_then(|&len| lists.numbers.split_at_checked(len as usize));
            (lists.last, lists.numbers) = list.ok_or(missing)?;
        } else {
            let left = self.numbers_left.checked_sub(lists.last.len());
            self.numbers_left = left.ok_or(Error::Malformed("too many repeated lists"))?;
            if lists.last.is_empty() {
                return Err(missing);
            }
        }
        for &n in lists.last {
            out.push(b',');
            push_number(out, n);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use proptest::prelude::*;

    use super::*;
    use crate::{UNITS_VERSION, encode_compact, encode_units, has_units};

    const LOWER: &str = "2a7a3c74-d27f-4a25-8807-5a851b2b495c";

    /// Take the names apart, whether it pays or not, and put them together again.
    fn stream(names: &[Vec<u8>], with_lists: bool) -> Option<Vec<u8>> {
        let refs: Vec<&[u8]> = names.iter().map(Vec::as_slice).collect();
        let units = Units::take(&refs, with_lists)?;
        let mut out = vec![UNITS_VERSION];
        let inner = encode_compact(&units.names()).unwrap();
        assert!(units.write(&inner, &mut out).unwrap());
        Some(out)
    }

    /// Round-trip in every way, and return the sizes of the older form and of this one.
    fn round_trip(names: &[Vec<u8>]) -> (usize, usize) {
        for with_lists in [true, false] {
            if let Some(coded) = stream(names, with_lists) {
                assert!(crate::decode(&coded).unwrap() == names);
            }
        }
        let refs: Vec<&[u8]> = names.iter().map(Vec::as_slice).collect();
        let (old, new) = (encode_compact(&refs).unwrap(), encode_units(&refs).unwrap());
        assert!(new.len() < old.len() || new == old);
        assert_eq!(has_units(&new), new != old);
        assert!(crate::decode(&new).unwrap() == names);
        (old.len(), new.len())
    }

    /// The names without their units, with the marks as digits.
    fn marked(names: &[&str], with_lists: bool) -> Option<Vec<String>> {
        let refs: Vec<&[u8]> = names.iter().map(|n| n.as_bytes()).collect();
        let units = Units::take(&refs, with_lists)?;
        let text = |n: &[u8]| {
            let mark = |&b: &u8| char::from(if b <= REPEAT { b'0' + b } else { b });
            n.iter().map(mark).collect()
        };
        Some(units.names().into_iter().map(text).collect())
    }

    fn random() -> impl FnMut() -> u64 {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }
    }

    fn uuid(next: &mut impl FnMut() -> u64) -> String {
        let (a, b) = (next(), next());
        format!(
            "{:08x}-{:04x}-4{:03x}-{:04x}-{:012x}",
            a >> 32,
            a >> 16 & 0xffff,
            a & 0xfff,
            b >> 48 & 0x3fff | 0x8000,
            b & 0xffff_ffff_ffff
        )
    }

    /// Names as Dorado writes them, with move tables.
    fn nanopore(n: usize) -> Vec<Vec<u8>> {
        let mut next = random();
        let run = uuid(&mut next);
        let mut names = Vec::new();
        for i in 0..n {
            let id = uuid(&mut next);
            let parent = if i % 50 == 7 {
                uuid(&mut next)
            } else {
                id.clone()
            };
            let mut name = format!(
                "{id}\tch:i:{}\tRG:Z:{run}_sup\tpi:Z:{parent}\tmv:B:c,6",
                i % 512
            );
            for _ in 0..100 + next() % 200 {
                name.push_str(if next().is_multiple_of(9) { ",1" } else { ",0" });
            }
            name.push_str("\tML:B:C");
            for _ in 0..next() % 40 {
                name.push_str(&format!(",{}", next() % 256));
            }
            names.push(name.into_bytes());
        }
        names
    }

    #[test]
    fn a_uuid_is_marked_by_where_it_was_seen() {
        let other = LOWER.replace("2a7a", "0000");
        let names = [
            format!("{LOWER} x={LOWER}"),
            format!("{other} x={LOWER}"),
            format!("{LOWER}/1 x={LOWER}"),
            format!("{LOWER}/2 {other}"),
        ];
        let refs: Vec<&str> = names.iter().map(String::as_str).collect();
        let want = ["1 x=2", "1 x=3", "4/1 x=2", "3/2 4"];
        assert_eq!(marked(&refs, true).unwrap(), want);
        round_trip(&names.map(String::into_bytes));
    }

    #[test]
    fn what_only_looks_like_a_unit_stays() {
        let upper = LOWER.to_uppercase();
        for near in [
            LOWER.replace("d27f", "D27F"),
            LOWER.replace("5c", "5g"),
            LOWER.replace("d27f-4a25", "d27-f4a25"),
            LOWER.replace('-', ""),
            LOWER.replace('-', "_"),
            format!("0{LOWER}"),
            format!("{LOWER}0"),
            format!("{LOWER}-1"),
            LOWER[1..].to_string(),
            LOWER[..35].to_string(),
            "a,1,2,3".into(),
            "a,01,02,03,04".into(),
            "a,1,,2,3,,4,5,6".into(),
            "a,-1,-2,-3,-4".into(),
            "a,+1,+2,+3,+4".into(),
            "a,1234567890,1234567890,1234567890,1234567890".into(),
            ",".into(),
            ",,,,".into(),
        ] {
            assert_eq!(marked(&[&near], true), None, "{near}");
            round_trip(&[near.into_bytes()]);
        }
        // Units with something else around them, or in the other case.
        for (name, want) in [
            (format!("{upper} {LOWER}"), format!("1 {LOWER}")),
            (format!("{LOWER} {upper}"), format!("1 {upper}")),
            (format!("x{LOWER}_{LOWER}y"), "x1_2y".into()),
            ("a,1,2,3,4,05,1,2,3,4".into(), "a5,055".into()),
            ("a,1,2,3,4,,-7,0,0,0,999999999".into(), "a5,,-75".into()),
            ("a,1,2,3,4.5,6".into(), "a5.5,6".into()),
        ] {
            assert_eq!(marked(&[&name], true).unwrap(), [want]);
            round_trip(&[name.into_bytes()]);
        }
        // Digits only: in either case.
        let digits = "01234567-0123-0123-0123-012345678901";
        assert_eq!(marked(&[digits, &upper], true).unwrap(), ["1", "1"]);
        assert_eq!(marked(&[digits, LOWER], true).unwrap(), ["1", "1"]);
        round_trip(&[digits, &upper].map(|n| n.as_bytes().to_vec()));
    }

    #[test]
    fn names_with_marks_in_them_are_left_alone() {
        for mark in NEW..=REPEAT {
            let names = [LOWER.as_bytes(), &[b'a', mark]];
            assert!(Units::take(&names, true).is_none());
            round_trip(&names.map(<[u8]>::to_vec));
        }
        round_trip(&[[&[0, 7][..], LOWER.as_bytes()].concat()]);
    }

    #[test]
    fn nanopore_names_get_smaller() {
        let names = nanopore(3000);
        let (old, new) = round_trip(&names);
        assert!(new * 3 < old * 2, "{old} -> {new}");
        let plain: Vec<_> = names.iter().map(|n| n[..36].to_vec()).collect();
        let (old, new) = round_trip(&plain);
        // The names that are left take a few kilobytes, however many they are.
        assert!(
            new < 16 * names.len() + 6000 && new * 3 < old * 2,
            "{old} -> {new}"
        );
        let capitals: Vec<_> = plain.iter().map(|n| n.to_ascii_uppercase()).collect();
        assert_eq!(round_trip(&capitals), (old, new));
    }

    #[test]
    fn repeated_lists_cost_nothing() {
        let mut next = random();
        let list: String = (0..300).map(|_| format!(",{}", next() % 1000)).collect();
        let names: Vec<_> = (0..2000)
            .map(|_| format!("{} x{list}", uuid(&mut next)).into_bytes())
            .collect();
        let (_, new) = round_trip(&names);
        assert!(new < 16 * names.len() + 10_000, "{new}");
        // Unless they are too many for a decoder to accept.
        let names = vec![format!("{LOWER} x{}", ",1000".repeat(40_000)).into_bytes(); 2000];
        let refs: Vec<&[u8]> = names.iter().map(Vec::as_slice).collect();
        let units = Units::take(&refs, true).unwrap();
        assert!(!units.write(&[], &mut Vec::new()).unwrap());
    }

    #[test]
    fn lists_stay_in_the_names_where_that_is_smaller() {
        // Counters are steps of the same size there, and the UUIDs are worth marking.
        let mut next = random();
        let names: Vec<_> = (0..3000u32)
            .map(|i| {
                let list: String = (0..9).map(|k| format!(",{}", 10_000_019 * k + i)).collect();
                format!("x{list} {}", uuid(&mut next)).into_bytes()
            })
            .collect();
        let refs: Vec<&[u8]> = names.iter().map(Vec::as_slice).collect();
        assert!(encode_units(&refs).unwrap() == stream(&names, false).unwrap());
        round_trip(&names);
    }

    #[test]
    fn long_lists_and_many_kinds_of_them_round_trip() {
        let long: String = (0..300_000u64)
            .map(|i| format!(",{}", i * i % 1009))
            .collect();
        let flags: String = (0..300_000u32).map(|i| format!(",{}", i % 7 / 6)).collect();
        round_trip(&[format!("a{long}"), format!("b{flags}")].map(String::into_bytes));
        let kinds: Vec<_> = (0..200)
            .map(|i| format!("r t{}:{i},1,2,3,{i}\tz,9,9,9,{i}", i % 40).into_bytes())
            .collect();
        round_trip(&kinds);
    }

    #[test]
    fn a_tiny_stream_cannot_ask_for_many_numbers() {
        // One list with a billion zeros, which are a few bytes.
        let refs = [&b"a,0,0,0,0"[..]];
        let units = Units::take(&refs, true).unwrap();
        let inner = encode_compact(&units.names()).unwrap();
        let mut out = vec![UNITS_VERSION, 0];
        write_varint(&mut out, inner.len() as u64);
        out.extend(inner);
        out.extend([0, 0, 0, 1, PLANES, 1]); // no UUIDs, one stream, one list
        out.extend(delta_planes(&[1u32 << 30]).unwrap());
        let err = crate::decode(&out).unwrap_err();
        assert!(
            matches!(err, Error::Malformed("bad list lengths")),
            "{err:?}"
        );
        // Nor does the encoder write what is over the limit.
        let many = Units {
            ends: vec![0],
            lists: vec![Lists {
                lens: vec![1 << 24],
                numbers: vec![0; 1 << 24],
                repeated: 0,
            }],
            ..Units::default()
        };
        assert!(!many.write(&[], &mut Vec::new()).unwrap());
    }

    #[test]
    fn a_tiny_stream_cannot_ask_for_many_uuids() {
        for mark in [NEW, SEEN] {
            let name = vec![mark; MIN_NUMBERS + 1];
            let inner = crate::encode(&[&name]).unwrap();
            // The bound grows with the stream, and this one is well short of it.
            assert!(inner.len() * MAX_NUMBERS_PER_BYTE > name.len());
            let names = vec![&name[..]; 64];
            let inner = crate::encode(&names).unwrap();
            let mut out = vec![UNITS_VERSION, 0];
            write_varint(&mut out, inner.len() as u64);
            out.extend(inner);
            let err = crate::decode(&out).unwrap_err();
            let want = "more UUIDs than the stream can hold";
            assert!(matches!(err, Error::Malformed(e) if e == want), "{err:?}");
        }
    }

    #[test]
    fn damaged_streams_are_refused() {
        let names = nanopore(60);
        let coded = stream(&names, true).unwrap();
        for end in 0..coded.len() {
            assert!(crate::decode(&coded[..end]).is_err(), "cut to {end}");
        }
        assert!(crate::decode(&[&coded[..], &[0]].concat()).is_err());
        let mut bad = coded.clone();
        bad[1] = 2;
        assert!(crate::decode(&bad).is_err());
        // Names within names of this version.
        let mut nested = vec![UNITS_VERSION, 0];
        write_varint(&mut nested, coded.len() as u64);
        nested.extend(&coded);
        nested.extend([0, 0, 0, 0]);
        assert!(crate::decode(&nested).is_err());
        // Marks that refer to nothing.
        for name in [[FIRST], [ABOVE], [SEEN], [LIST], [REPEAT], [NEW]] {
            let inner = crate::encode(&[&name]).unwrap();
            let mut out = vec![UNITS_VERSION, 0, inner.len() as u8];
            out.extend(&inner);
            out.extend([0, 0, 0, 0]);
            assert!(crate::decode(&out).is_err(), "{name:?}");
        }
    }

    /// Names put together from units, near misses and separators.
    fn arb_names() -> impl Strategy<Value = Vec<Vec<u8>>> {
        let id = prop_oneof![
            3 => any::<u128>(),
            3 => 0u128..4,
        ]
        .prop_map(|v| {
            let h = format!("{v:032x}");
            let parts = [&h[..8], &h[8..12], &h[12..16], &h[16..20], &h[20..]];
            parts.join("-")
        });
        let number = prop_oneof![
            6 => (0u32..2).prop_map(|n| n.to_string()),
            3 => any::<u32>().prop_map(|n| n.to_string()),
            1 => proptest::sample::select(vec!["", "00", "-1", "+1", "1.5", "999999999", "1000000000"])
                .prop_map(str::to_string),
        ];
        let list = (0u32..300, proptest::collection::vec(number, 0..12)).prop_map(|(zeros, v)| {
            let zeros = if zeros.is_multiple_of(10) { zeros } else { 0 };
            v.iter().map(|n| format!(",{n}")).collect::<String>() + &",0".repeat(zeros as usize)
        });
        let piece = prop_oneof![
            4 => id.clone(),
            1 => id.clone().prop_map(|s| s.to_uppercase()),
            1 => (id, 0usize..36, any::<char>()).prop_map(|(mut s, at, c)| {
                s.replace_range(at..=at, &c.to_string());
                s
            }),
            4 => list,
            4 => proptest::sample::select(vec![" ", "\t", "mv:B:c", "\tch:i:12", "-", "a", "7", ",", "_"])
                .prop_map(str::to_string),
        ];
        let name = proptest::collection::vec(piece, 0..8).prop_map(|p| p.concat().into_bytes());
        proptest::collection::vec(name, 0..40)
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn units_round_trip(names in arb_names()) {
            round_trip(&names);
        }

        #[test]
        fn damage_never_panics(
            names in arb_names(),
            subs in proptest::collection::vec((any::<usize>(), any::<u8>()), 1..8),
        ) {
            if let Some(mut coded) = stream(&names, true) {
                for (at, b) in subs {
                    let at = at % coded.len();
                    coded[at] = b;
                }
                let _ = crate::decode(&coded);
            }
        }

        #[test]
        fn garbage_never_panics(bytes in proptest::collection::vec(any::<u8>(), 0..256)) {
            let _ = crate::decode(&[&[UNITS_VERSION], &bytes[..]].concat());
        }
    }
}
