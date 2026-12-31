//! What the consensus codec ([`crate::codec`]) and the tiler ([`crate::tile`]) store
//! alike: the block header, the edit streams, and the non-ACGT exception list.

use fqxv_bytes::{read_varint, write_varint};
use fqxv_dna::{base_of_sym, is_acgt};
use fqxv_range::{Decoder, Encoder, SimpleModel};

use crate::codec::{base_code, compute_offs, get_stream, put_stream, stream_cap};
use crate::{Error, MAX_BASES_PER_BYTE, Op};

/// Substitution alphabet: ACGT (codes 0-3) plus a non-ACGT placeholder (4).
const SUB_SYMS: usize = 5;

/// One adaptive model per context base, for the `subs` and `ins` streams.
type BaseModels = [SimpleModel<SUB_SYMS>; SUB_SYMS];

/// Number of order-3 op-history contexts (last 3 ops × 2 bits).
const OP_CTXS: usize = 64;

/// The code of `refr[i]`, or the placeholder past its end.
#[inline]
fn code_at(refr: &[u8], i: usize) -> u8 {
    refr.get(i).map_or(4, |&b| base_code(b))
}

/// Range-code base codes, each conditioned on its context base: for `subs` the
/// reference base replaced, for `ins` the preceding read base. ONT substitutions are
/// strongly reference-base-dependent and its insertions are mostly homopolymer
/// extensions, so a model per context base beats the flat order-0/1 rANS (CoLoRd
/// conditions substitutions similarly). The models start uniform and adapt in stream
/// order, so [`EditReader`] rebuilds them exactly.
fn encode_bases(bases: &[u8], ctx: &[u8]) -> Vec<u8> {
    let mut enc = Encoder::new();
    let mut models: BaseModels = std::array::from_fn(|_| SimpleModel::new());
    for (&v, &c) in bases.iter().zip(ctx) {
        let ctx = (c as usize).min(SUB_SYMS - 1);
        models[ctx].encode(&mut enc, (v as usize).min(SUB_SYMS - 1));
    }
    enc.finish()
}

/// Range-code the op-type stream (Match/Sub/Ins/Del = 0..3) with an order-3 context
/// over the three preceding op types. Op sequences are strongly self-correlated
/// (Match follows Match; homopolymer indels cluster), so this beats the flat rANS.
/// The rolling context is derived from the ops themselves, so decode rebuilds it
/// identically as it decodes each op during reconstruction.
fn encode_ops(ops: &[u8]) -> Vec<u8> {
    let mut enc = Encoder::new();
    let mut models: [SimpleModel<4>; OP_CTXS] = std::array::from_fn(|_| SimpleModel::new());
    let mut ctx = 0usize;
    for &o in ops {
        let sym = (o as usize).min(3);
        models[ctx].encode(&mut enc, sym);
        ctx = ((ctx << 2) | sym) & (OP_CTXS - 1);
    }
    enc.finish()
}

/// Append a range-coded blob as `[varint symbol_count][varint blob_len][blob]`.
fn put_range(out: &mut Vec<u8>, blob: &[u8], count: usize) {
    write_varint(out, count as u64);
    write_varint(out, blob.len() as u64);
    out.extend_from_slice(blob);
}

/// Read a blob framed by [`put_range`]: its declared symbol count and a fresh decoder
/// over its bytes. `pos` is advanced past the blob.
fn take_range<'a>(src: &'a [u8], pos: &mut usize) -> Result<(usize, Decoder<'a>), Error> {
    let count = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    let blob_len = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    let end = pos.checked_add(blob_len).ok_or(Error::Corrupt)?;
    let blob = src.get(*pos..end).ok_or(Error::Corrupt)?;
    *pos = end;
    Ok((count, Decoder::new(blob)))
}

/// Start a block: magic, version, read count, base count and the read lengths.
pub(crate) fn write_header(magic: [u8; 3], version: u8, lens: &[u32]) -> Result<Vec<u8>, Error> {
    let mut out = magic.to_vec();
    out.push(version);
    write_varint(&mut out, lens.len() as u64);
    write_varint(&mut out, lens.iter().map(|&l| u64::from(l)).sum());
    let mut lens_raw = Vec::new();
    for &l in lens {
        write_varint(&mut lens_raw, u64::from(l));
    }
    put_stream(&mut out, &lens_raw)?;
    Ok(out)
}

/// Read what [`write_header`] wrote, returning `(total_bases, lens, offs)` with `pos`
/// advanced to the first stream after the lengths. Last comes how many bytes the streams
/// after them may still hold together (see [`stream_cap`]).
pub(crate) fn read_header(
    src: &[u8],
    pos: &mut usize,
    magic: [u8; 3],
    version: u8,
) -> Result<(usize, Vec<u32>, Vec<usize>, usize), Error> {
    if src.get(..3) != Some(&magic) || src.get(3) != Some(&version) {
        return Err(Error::Corrupt);
    }
    *pos = 4;
    let n = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    let total_bases = read_varint(src, pos).ok_or(Error::Corrupt)? as usize;
    // Reject a header whose declared base count could not possibly fit the coded
    // block before it drives the `vec![0u8; total_bases]` output allocation — and,
    // via each read's length, the op-replay buffers. This is the #142 "bound the
    // aggregate allocation against the input" rule (see `MAX_BASES_PER_BYTE`).
    // Deliberately loose (a real block decodes far below this); it only fails a
    // hostile length. In `decode_against`, `src` excludes the shared reference, so
    // bases/byte runs higher there, but the constant keeps a wide margin over any
    // real block.
    let limit = src
        .len()
        .saturating_mul(MAX_BASES_PER_BYTE)
        .saturating_add(MAX_BASES_PER_BYTE);
    if n > limit || total_bases > limit {
        return Err(Error::Corrupt);
    }

    let mut room = stream_cap(n, total_bases);
    let lens_raw = get_stream(src, pos, &mut room)?;
    let mut lp = 0usize;
    // `Vec::new`, not `with_capacity(n)`: `n` is an unvalidated header varint, so a
    // capacity hint would itself be the alloc bomb. The push loop is bounded by
    // `lens_raw` (a real stream) exhausting into `Corrupt`.
    let mut lens = Vec::new();
    for _ in 0..n {
        let l = read_varint(&lens_raw, &mut lp).ok_or(Error::Corrupt)?;
        lens.push(u32::try_from(l).map_err(|_| Error::Corrupt)?);
    }
    let offs = compute_offs(&lens, total_bases)?;
    Ok((total_bases, lens, offs, room))
}

/// The edit streams and literal bases of a run of reads.
#[derive(Default)]
pub(crate) struct EditStreams {
    ops: Vec<u8>,
    runs: Vec<u8>,
    subs: Vec<u8>,
    /// Parallel to `subs`: the reference base each substitution replaced.
    sub_ctx: Vec<u8>,
    ins_bases: Vec<u8>,
    /// Parallel to `ins_bases`: the preceding read base.
    ins_ctx: Vec<u8>,
    indel_lens: Vec<u8>,
    literals: Vec<u8>,
}

impl EditStreams {
    pub(crate) fn merge(&mut self, o: &EditStreams) {
        self.ops.extend_from_slice(&o.ops);
        self.runs.extend_from_slice(&o.runs);
        self.subs.extend_from_slice(&o.subs);
        self.sub_ctx.extend_from_slice(&o.sub_ctx);
        self.ins_bases.extend_from_slice(&o.ins_bases);
        self.ins_ctx.extend_from_slice(&o.ins_ctx);
        self.indel_lens.extend_from_slice(&o.indel_lens);
        self.literals.extend_from_slice(&o.literals);
    }

    /// Add one edit script against `refr`, deriving the contexts the entropy coders
    /// key on. Each script starts afresh: no preceding base, reference position 0.
    pub(crate) fn push_script(&mut self, refr: &[u8], ops: &[Op]) {
        let mut ref_pos = 0usize;
        let mut last = 4u8; // preceding read base; 4 = none yet
        for op in ops {
            match op {
                Op::Match(m) => {
                    self.ops.push(0);
                    write_varint(&mut self.runs, u64::from(*m));
                    ref_pos += *m as usize;
                    if *m > 0 {
                        last = code_at(refr, ref_pos - 1);
                    }
                }
                Op::Sub(b) => {
                    self.ops.push(1);
                    self.sub_ctx.push(code_at(refr, ref_pos));
                    last = base_code(*b);
                    self.subs.push(last);
                    ref_pos += 1;
                }
                Op::Ins(bs) => {
                    self.ops.push(2);
                    write_varint(&mut self.indel_lens, bs.len() as u64);
                    for &b in bs {
                        self.ins_ctx.push(last);
                        last = base_code(b);
                        self.ins_bases.push(last);
                    }
                }
                Op::Del(m) => {
                    self.ops.push(3);
                    write_varint(&mut self.indel_lens, u64::from(*m));
                    ref_pos += *m as usize;
                }
            }
        }
    }

    /// Add bases that no reference supplies.
    pub(crate) fn push_literal(&mut self, bases: &[u8]) {
        self.literals.extend(bases.iter().map(|&b| base_code(b)));
    }

    /// End a block: entropy-code the streams, then the exception list, which gives the
    /// position and byte of every non-ACGT base of `seq`. Decode applies it last, so
    /// correctness never depends on how such a base was coded above.
    pub(crate) fn write(&self, out: &mut Vec<u8>, seq: &[u8]) -> Result<(), Error> {
        put_range(out, &encode_ops(&self.ops), self.ops.len());
        put_stream(out, &self.runs)?;
        let subs = encode_bases(&self.subs, &self.sub_ctx);
        put_range(out, &subs, self.subs.len());
        let ins = encode_bases(&self.ins_bases, &self.ins_ctx);
        put_range(out, &ins, self.ins_bases.len());
        put_stream(out, &self.indel_lens)?;
        put_stream(out, &self.literals)?;

        let (mut exc_pos, mut exc_bytes) = (Vec::new(), Vec::new());
        let mut prev = 0usize;
        for (i, &b) in seq.iter().enumerate() {
            if !is_acgt(b) {
                write_varint(&mut exc_pos, (i - prev) as u64);
                prev = i;
                exc_bytes.push(b);
            }
        }
        put_stream(out, &exc_pos)?;
        put_stream(out, &exc_bytes)
    }
}

/// Reads back what [`EditStreams::write`] wrote. The range-coded streams are decoded
/// as the scripts are replayed, which rebuilds their contexts as encode did.
pub(crate) struct EditReader<'a> {
    op_dec: Decoder<'a>,
    op_models: [SimpleModel<4>; OP_CTXS],
    op_ctx: usize,
    sub_dec: Decoder<'a>,
    sub_models: BaseModels,
    ins_dec: Decoder<'a>,
    ins_models: BaseModels,
    /// Ops, substitutions and inserted bases framed, and how many were decoded.
    framed: [usize; 3],
    seen: [usize; 3],
    runs: Vec<u8>,
    runs_at: usize,
    indel_lens: Vec<u8>,
    indel_at: usize,
    literals: Vec<u8>,
    lit_at: usize,
    exc_pos: Vec<u8>,
    exc_bytes: Vec<u8>,
}

impl<'a> EditReader<'a> {
    /// `room` bounds the streams together (see [`stream_cap`]).
    pub(crate) fn new(src: &'a [u8], pos: &mut usize, room: &mut usize) -> Result<Self, Error> {
        let (n_ops, op_dec) = take_range(src, pos)?;
        let runs = get_stream(src, pos, room)?;
        let (n_subs, sub_dec) = take_range(src, pos)?;
        let (n_ins, ins_dec) = take_range(src, pos)?;
        Ok(Self {
            op_dec,
            op_models: std::array::from_fn(|_| SimpleModel::new()),
            op_ctx: 0,
            sub_dec,
            sub_models: std::array::from_fn(|_| SimpleModel::new()),
            ins_dec,
            ins_models: std::array::from_fn(|_| SimpleModel::new()),
            framed: [n_ops, n_subs, n_ins],
            seen: [0; 3],
            runs,
            runs_at: 0,
            indel_lens: get_stream(src, pos, room)?,
            indel_at: 0,
            literals: get_stream(src, pos, room)?,
            lit_at: 0,
            exc_pos: get_stream(src, pos, room)?,
            exc_bytes: get_stream(src, pos, room)?,
        })
    }

    /// Append the next `n` literal bases to `out`.
    pub(crate) fn literal(&mut self, n: usize, out: &mut Vec<u8>) -> Result<(), Error> {
        let end = self.lit_at.checked_add(n).ok_or(Error::Corrupt)?;
        let codes = self.literals.get(self.lit_at..end).ok_or(Error::Corrupt)?;
        self.lit_at = end;
        out.extend(codes.iter().map(|&c| base_of_sym(c)));
        Ok(())
    }

    /// Replay the next script against `refr`, appending the `want` bases it produces to
    /// `out`. The ops are applied **directly**, with no intermediate `Vec<Op>`, so a
    /// hostile `want` cannot inflate an op vector (`~32 B/op`) to OOM.
    pub(crate) fn replay(
        &mut self,
        refr: &[u8],
        want: usize,
        out: &mut Vec<u8>,
    ) -> Result<(), Error> {
        let start = out.len();
        let mut produced = 0usize; // query bases the ops declare
        let mut ref_pos = 0usize;
        let mut last = 4u8; // preceding read base; 4 = none yet
        while produced < want {
            let code = self.op_models[self.op_ctx].decode(&mut self.op_dec);
            if self.op_dec.overrun() {
                return Err(Error::Corrupt);
            }
            self.op_ctx = ((self.op_ctx << 2) | code) & (OP_CTXS - 1);
            self.seen[0] += 1;
            match code {
                0 => {
                    let m = read_varint(&self.runs, &mut self.runs_at).ok_or(Error::Corrupt)?;
                    let end = ref_pos.saturating_add(m as usize);
                    // Clamped to what the reference holds. A valid script never
                    // overruns; a corrupt one is caught by the length check.
                    out.extend_from_slice(&refr[ref_pos.min(refr.len())..end.min(refr.len())]);
                    if m > 0 {
                        last = code_at(refr, end - 1);
                    }
                    produced = produced.saturating_add(m as usize);
                    ref_pos = end;
                }
                1 => {
                    let ctx = code_at(refr, ref_pos) as usize;
                    last = self.sub_models[ctx].decode(&mut self.sub_dec) as u8;
                    self.seen[1] += 1;
                    out.push(base_of_sym(last));
                    produced += 1;
                    ref_pos = ref_pos.saturating_add(1);
                }
                2 => {
                    let k = read_varint(&self.indel_lens, &mut self.indel_at);
                    let k = k.ok_or(Error::Corrupt)? as usize;
                    // An insertion can't produce more bases than are still wanted.
                    if k > want - produced {
                        return Err(Error::Corrupt);
                    }
                    for _ in 0..k {
                        last = self.ins_models[last as usize].decode(&mut self.ins_dec) as u8;
                        out.push(base_of_sym(last));
                    }
                    self.seen[2] += k;
                    produced += k;
                }
                3 => {
                    let m = read_varint(&self.indel_lens, &mut self.indel_at);
                    ref_pos = ref_pos.saturating_add(m.ok_or(Error::Corrupt)? as usize);
                }
                _ => return Err(Error::Corrupt),
            }
        }
        // The ops must have declared exactly `want` bases and appended exactly that
        // many: a corrupt script overshoots, or clamps a match.
        if produced != want || out.len() - start != want {
            return Err(Error::Corrupt);
        }
        Ok(())
    }

    /// Once every read is rebuilt into `seq`, check that the framed symbol counts were
    /// all used, and apply the exceptions.
    pub(crate) fn finish(self, seq: &mut [u8]) -> Result<(), Error> {
        let overrun = [&self.op_dec, &self.sub_dec, &self.ins_dec]
            .iter()
            .any(|d| d.overrun());
        if self.seen != self.framed || overrun {
            return Err(Error::Corrupt);
        }
        let mut ep = 0usize;
        let mut at = 0u64;
        for &b in &self.exc_bytes {
            let delta = read_varint(&self.exc_pos, &mut ep).ok_or(Error::Corrupt)?;
            at = at.saturating_add(delta);
            *seq.get_mut(at as usize).ok_or(Error::Corrupt)? = b;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The op stream used to go on past its end, for as many reads as a header claims.
    #[test]
    fn scripts_past_the_end_of_the_ops_are_refused() {
        let refr = b"ACGTTGCAACGTAGGT".repeat(8);
        let script = [Op::Match(20), Op::Sub(b'A'), Op::Match(30), Op::Del(2)];
        let ops = [&script[..], &[Op::Ins(b"GATTACA".to_vec()), Op::Match(9)]].concat();
        let mut streams = EditStreams::default();
        streams.push_script(&refr, &ops);
        let mut coded = Vec::new();
        streams.write(&mut coded, b"").unwrap();

        let (mut pos, mut room) = (0, 1 << 20);
        let mut r = EditReader::new(&coded, &mut pos, &mut room).unwrap();
        let mut out = Vec::new();
        r.replay(&refr, 67, &mut out).unwrap();
        assert_eq!(out.len(), 67);
        assert!(!r.op_dec.overrun() && !r.sub_dec.overrun() && !r.ins_dec.overrun());
        let mut refused = false;
        for _ in 0..100_000 {
            // Give back what the scripts use up besides ops.
            (r.runs_at, r.indel_at) = (0, 0);
            out.clear();
            if r.replay(&refr, 20, &mut out).is_err() && r.op_dec.overrun() {
                refused = true;
                break;
            }
        }
        assert!(refused);
    }
}
