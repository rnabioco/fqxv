//! Huffman codes and block headers.
//!
//! DEFLATE leaves the choice of code lengths to the encoder. These are the choices that
//! zlib makes, including how it breaks ties and how it shortens codes that are too long.

use crate::bits::BitWriter;

pub(crate) const LITERALS: usize = 256;
pub(crate) const END_BLOCK: usize = 256;
/// Literals, the end of block, and length codes. Two more exist but are never used.
pub(crate) const L_CODES: usize = 286;
pub(crate) const D_CODES: usize = 30;
const BL_CODES: usize = 19;
/// Most nodes a tree can have, plus one: heap places are counted from 1.
const HEAP: usize = 2 * L_CODES + 1;

const LENGTH_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
pub(crate) const DIST_EXTRA: [u8; D_CODES] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
const BL_EXTRA: [u8; BL_CODES] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 3, 7];
/// The order in which the lengths of the code length code are sent.
const BL_ORDER: [u8; BL_CODES] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];
const REPEAT: usize = 16;
const ZEROS_SHORT: usize = 17;
const ZEROS_LONG: usize = 18;

const fn starts<const N: usize>(extra: &[u8; N]) -> [u16; N] {
    let mut out = [0; N];
    let mut i = 1;
    while i < N {
        out[i] = out[i - 1] + (1 << extra[i - 1]);
        i += 1;
    }
    out
}

/// First match length less 3 of each length code. The last code stands for 258 alone,
/// though the one before has room for it.
const LENGTH_START: [u16; 29] = {
    let mut s = starts(&LENGTH_EXTRA);
    s[28] = 255;
    s
};
/// First distance less 1 of each distance code.
const DIST_START: [u16; D_CODES] = starts(&DIST_EXTRA);

const LENGTH_CODE: [u8; 256] = {
    let mut t = [0; 256];
    let (mut n, mut code) = (0, 0);
    while n < 256 {
        while code < 28 && LENGTH_START[code + 1] as usize <= n {
            code += 1;
        }
        t[n] = code as u8;
        n += 1;
    }
    t
};

pub(crate) fn length_code(len_less_3: u8) -> usize {
    LENGTH_CODE[len_less_3 as usize] as usize
}

pub(crate) fn dist_code(dist_less_1: u16) -> usize {
    let d = u32::from(dist_less_1);
    if d < 4 {
        return d as usize;
    }
    let top = d.ilog2();
    (2 * top + (d >> (top - 1) & 1)) as usize
}

/// A code: the bits of each symbol, ready to be sent, and their number.
#[derive(Debug, Clone)]
struct Code<const N: usize> {
    len: [u8; N],
    bits: [u16; N],
}

impl<const N: usize> Code<N> {
    const fn from_lengths(len: [u8; N]) -> Self {
        let mut count = [0u16; 16];
        let mut i = 0;
        while i < N {
            count[len[i] as usize] += 1;
            i += 1;
        }
        count[0] = 0;
        let mut next = [0u16; 16];
        let mut b = 1;
        while b < 16 {
            next[b] = (next[b - 1] + count[b - 1]) << 1;
            b += 1;
        }
        let mut bits = [0; N];
        let mut i = 0;
        while i < N {
            let l = len[i] as usize;
            if l != 0 {
                bits[i] = next[l].reverse_bits() >> (16 - l);
                next[l] = next[l].wrapping_add(1);
            }
            i += 1;
        }
        Code { len, bits }
    }

    #[inline]
    fn send(&self, w: &mut BitWriter, symbol: usize) {
        w.put(u32::from(self.bits[symbol]), u32::from(self.len[symbol]));
    }
}

static STATIC_L: Code<288> = Code::from_lengths({
    let mut l = [8; 288];
    let mut i = 144;
    while i < 280 {
        l[i] = if i < 256 { 9 } else { 7 };
        i += 1;
    }
    l
});
static STATIC_D: Code<D_CODES> = Code::from_lengths([5; D_CODES]);

/// A symbol of a block: a literal (`dist` 0), or a match.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Symbol {
    /// Distance, or 0 for a literal.
    pub(crate) dist: u16,
    /// The literal, or the match length less 3.
    pub(crate) value: u8,
}

/// How often each symbol occurs in the block so far.
#[derive(Debug, Clone)]
pub(crate) struct Counts {
    pub(crate) l: [u32; L_CODES],
    pub(crate) d: [u32; D_CODES],
}

impl Counts {
    pub(crate) fn new() -> Self {
        let mut l = [0; L_CODES];
        l[END_BLOCK] = 1;
        Counts { l, d: [0; D_CODES] }
    }
}

/// The lengths of an optimal code, and what they cost.
struct Tree<const N: usize> {
    len: [u8; N],
    /// Last symbol with a code.
    last: usize,
    /// Bits the block's symbols take, with their extra bits.
    cost: i64,
}

/// Build a Huffman code for `freq` with codes of up to `max_len` bits. `extra` gives the
/// extra bits of a symbol.
fn build<const N: usize>(freq: &[u32; N], max_len: usize, extra: impl Fn(usize) -> u8) -> Tree<N> {
    let mut f = [0u32; HEAP];
    f[..N].copy_from_slice(freq);
    let mut depth = [0u8; HEAP];
    let mut parent = [0u16; HEAP];
    // A heap from place 1 on, and from the other end the nodes in the order in which they
    // leave it.
    let mut heap = [0u16; HEAP + 1];
    let mut n = 0;
    let mut last = 0;
    for (i, _) in freq.iter().enumerate().filter(|(_, f)| **f != 0) {
        n += 1;
        heap[n] = i as u16;
        last = i;
    }
    let mut cost = 0i64;
    // There are always two codes, though the block may need fewer. A made-up one counts
    // as used once, which `cost` takes back below.
    if n == 0 {
        last = usize::MAX;
    }
    let mut made_up = [usize::MAX; 2];
    while n < 2 {
        let i = if last == usize::MAX || last < 2 {
            last = last.wrapping_add(1);
            last
        } else {
            0
        };
        n += 1;
        heap[n] = i as u16;
        f[i] = 1;
        made_up[n - 1] = i;
        cost -= 1;
    }

    // Ties go to the shallower node.
    let before = |f: &[u32; HEAP], depth: &[u8; HEAP], a: u16, b: u16| {
        let (a, b) = (a as usize, b as usize);
        f[a] < f[b] || f[a] == f[b] && depth[a] <= depth[b]
    };
    let sift = |heap: &mut [u16; HEAP + 1],
                f: &[u32; HEAP],
                depth: &[u8; HEAP],
                n: usize,
                mut k: usize| {
        let v = heap[k];
        let mut j = 2 * k;
        while j <= n {
            if j < n && before(f, depth, heap[j + 1], heap[j]) {
                j += 1;
            }
            if before(f, depth, v, heap[j]) {
                break;
            }
            heap[k] = heap[j];
            k = j;
            j *= 2;
        }
        heap[k] = v;
    };
    for k in (1..=n / 2).rev() {
        sift(&mut heap, &f, &depth, n, k);
    }
    let mut top = HEAP;
    let mut node = N;
    loop {
        let a = heap[1];
        heap[1] = heap[n];
        n -= 1;
        sift(&mut heap, &f, &depth, n, 1);
        let b = heap[1];
        heap[top - 1] = a;
        heap[top - 2] = b;
        top -= 2;
        let (a, b) = (a as usize, b as usize);
        f[node] = f[a] + f[b];
        depth[node] = depth[a].max(depth[b]) + 1;
        parent[a] = node as u16;
        parent[b] = node as u16;
        heap[1] = node as u16;
        node += 1;
        sift(&mut heap, &f, &depth, n, 1);
        if n < 2 {
            break;
        }
    }
    top -= 1;
    heap[top] = heap[1];

    // Lengths from the root down, then those above the limit are repaired.
    let mut lens = [0u8; HEAP];
    let mut count = [0i32; 16];
    let mut overflow = 0;
    for &i in &heap[top + 1..HEAP] {
        let i = i as usize;
        let mut bits = lens[parent[i] as usize] as usize + 1;
        if bits > max_len {
            bits = max_len;
            overflow += 1;
        }
        lens[i] = bits as u8;
        if i < N {
            count[bits] += 1;
        }
    }
    if overflow > 0 {
        while overflow > 0 {
            let mut bits = max_len - 1;
            while count[bits] == 0 {
                bits -= 1;
            }
            count[bits] -= 1;
            count[bits + 1] += 2;
            count[max_len] -= 1;
            overflow -= 2;
        }
        let mut leaves = heap[top..HEAP].iter().rev().filter(|&&i| (i as usize) < N);
        for bits in (1..=max_len).rev() {
            for &i in leaves.by_ref().take(count[bits] as usize) {
                lens[i as usize] = bits as u8;
            }
        }
    }
    let mut len = [0; N];
    len.copy_from_slice(&lens[..N]);
    for i in 0..N {
        cost += i64::from(f[i]) * (i64::from(len[i]) + i64::from(extra(i)));
    }
    // What is left of a made-up symbol is all but one bit of its code.
    Tree { len, last, cost }
}

/// Call `f` with the code length symbols that describe `len`: symbol, and for a repeat
/// how many more than the fewest.
fn run_lengths(len: &[u8], mut f: impl FnMut(usize, u32)) {
    let mut before = None;
    let mut i = 0;
    while i < len.len() {
        let cur = len[i];
        let most = match cur {
            0 => 138,
            _ if before == Some(cur) => 6,
            _ => 7,
        };
        let run = len[i..]
            .iter()
            .take(most)
            .take_while(|l| **l == cur)
            .count();
        let fewest = if cur == 0 || before == Some(cur) {
            3
        } else {
            4
        };
        if run < fewest {
            (0..run).for_each(|_| f(cur as usize, 0));
        } else if cur != 0 {
            let mut more = run;
            if before != Some(cur) {
                f(cur as usize, 0);
                more -= 1;
            }
            f(REPEAT, more as u32 - 3);
        } else if run <= 10 {
            f(ZEROS_SHORT, run as u32 - 3);
        } else {
            f(ZEROS_LONG, run as u32 - 11);
        }
        before = Some(cur);
        i += run;
    }
}

fn length_extra(symbol: usize) -> u8 {
    match symbol.checked_sub(LITERALS + 1) {
        Some(i) => LENGTH_EXTRA[i],
        None => 0,
    }
}

fn send_symbols<const L: usize>(
    w: &mut BitWriter,
    symbols: &[Symbol],
    l: &Code<L>,
    d: &Code<D_CODES>,
) {
    for s in symbols {
        if s.dist == 0 {
            l.send(w, s.value as usize);
            continue;
        }
        let code = length_code(s.value);
        l.send(w, code + LITERALS + 1);
        let more = u32::from(s.value) - u32::from(LENGTH_START[code]);
        w.put(more, u32::from(LENGTH_EXTRA[code]));
        let code = dist_code(s.dist - 1);
        d.send(w, code);
        let more = u32::from(s.dist - 1) - u32::from(DIST_START[code]);
        w.put(more, u32::from(DIST_EXTRA[code]));
    }
    l.send(w, END_BLOCK);
}

/// Write one block in whichever of the three forms is smallest. `text` is what it holds, or
/// `None` if that is far too long to be stored.
pub(crate) fn write_block(
    w: &mut BitWriter,
    symbols: &[Symbol],
    counts: &Counts,
    text: Option<&[u8]>,
    last: bool,
) {
    let l = build(&counts.l, 15, length_extra);
    let d = build(&counts.d, 15, |i| DIST_EXTRA[i]);
    let mut bl_freq = [0u32; BL_CODES];
    let (l_len, d_len) = (&l.len[..=l.last], &d.len[..=d.last]);
    run_lengths(l_len, |s, _| bl_freq[s] += 1);
    run_lengths(d_len, |s, _| bl_freq[s] += 1);
    let bl = build(&bl_freq, 7, |i| BL_EXTRA[i]);
    let sent = (3..BL_CODES)
        .rev()
        .find(|&i| bl.len[BL_ORDER[i] as usize] != 0)
        .unwrap_or(2)
        + 1;
    let dynamic = l.cost + d.cost + bl.cost + 3 * sent as i64 + 5 + 5 + 4;
    let cost = |freq: u32, len: u8, extra: u8| u64::from(freq) * u64::from(len + extra);
    let l_static = (0..L_CODES).map(|i| cost(counts.l[i], STATIC_L.len[i], length_extra(i)));
    let d_static = (0..D_CODES).map(|i| cost(counts.d[i], STATIC_D.len[i], DIST_EXTRA[i]));
    let fixed = l_static.chain(d_static).sum::<u64>() as i64;
    let (dynamic, fixed) = ((dynamic + 3 + 7) >> 3, (fixed + 3 + 7) >> 3);

    let last = u32::from(last);
    if let Some(text) = text
        && text.len() as i64 + 4 <= dynamic.min(fixed)
    {
        w.put(last, 3);
        w.stored(text);
    } else if fixed <= dynamic {
        w.put(2 | last, 3);
        send_symbols(w, symbols, &STATIC_L, &STATIC_D);
    } else {
        w.put(4 | last, 3);
        w.put(l.last as u32 + 1 - 257, 5);
        w.put(d.last as u32, 5);
        w.put(sent as u32 - 4, 4);
        for &i in &BL_ORDER[..sent] {
            w.put(u32::from(bl.len[i as usize]), 3);
        }
        let bl = Code::from_lengths(bl.len);
        for len in [l_len, d_len] {
            run_lengths(len, |s, more| {
                bl.send(w, s);
                w.put(more, u32::from(BL_EXTRA[s]));
            });
        }
        let (l, d) = (Code::from_lengths(l.len), Code::from_lengths(d.len));
        send_symbols(w, symbols, &l, &d);
    }
}
