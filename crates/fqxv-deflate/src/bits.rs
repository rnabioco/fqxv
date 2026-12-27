//! Output, a bit at a time.

/// Collects bits, lowest first, into bytes.
#[derive(Debug, Default)]
pub(crate) struct BitWriter {
    out: Vec<u8>,
    acc: u64,
    n: u32,
}

impl BitWriter {
    /// Append the low `n` bits of `v`, at most 16, which has no others set.
    #[inline]
    pub(crate) fn put(&mut self, v: u32, n: u32) {
        self.acc |= u64::from(v) << self.n;
        self.n += n;
        if self.n >= 32 {
            self.out.extend_from_slice(&(self.acc as u32).to_le_bytes());
            self.acc >>= 32;
            self.n -= 32;
        }
    }

    /// Bits since the last whole byte.
    pub(crate) fn loose(&self) -> u32 {
        self.n % 8
    }

    /// Fill up the last byte.
    pub(crate) fn align(&mut self) {
        let bytes = self.n.div_ceil(8) as usize;
        self.out.extend_from_slice(&self.acc.to_le_bytes()[..bytes]);
        (self.acc, self.n) = (0, 0);
    }

    /// The body of a stored block, which the caller has begun.
    pub(crate) fn stored(&mut self, text: &[u8]) {
        self.align();
        let len = text.len() as u16;
        self.out.extend_from_slice(&len.to_le_bytes());
        self.out.extend_from_slice(&(!len).to_le_bytes());
        self.out.extend_from_slice(text);
    }

    /// The whole bytes written since this was last called.
    pub(crate) fn take(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.out)
    }
}
