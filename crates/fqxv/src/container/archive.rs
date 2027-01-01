//! Writing an archive that ends in a footer: the header, the blocks and the footer.

use super::*;

/// The key of an archive to be encrypted, and what its header says of it.
pub(crate) type Seal = (fqxv_crypt::ArchiveCipher, EncryptionHeader);

/// Set up encryption, if `params` ask for it.
pub(crate) fn seal_for(params: &Params) -> Result<Option<Seal>> {
    let spec = params.encrypt.as_ref();
    spec.map(|e| setup_encryption(&e.passphrase, e.kdf))
        .transpose()
}

/// An archive being written.
pub(crate) struct Archive<'a, W: Write> {
    out: CrcWriter<BufWriter<W>>,
    pub(crate) index: FooterIndex,
    /// [`Stats::out_bytes`] is of the header and the blocks until [`Self::finish`].
    stats: Stats,
    /// The reference frames so far, in a shared-reference layout.
    pub(crate) chain: Chain,
    metadata: Option<&'a MetadataSource>,
    /// The header as written, for its second copy.
    header: Vec<u8>,
    cipher: Option<&'a fqxv_crypt::ArchiveCipher>,
}

impl<'a, W: Write> Archive<'a, W> {
    /// Write the header, as [`write_header`] does, and the quality table if there is one.
    pub(crate) fn new(
        writer: W,
        params: &'a Params,
        group_size: u8,
        platform: Platform,
        features: u64,
        seal: Option<&'a Seal>,
        table: Option<&QualityTable>,
    ) -> Result<Self> {
        // Not to store what was to be encrypted as it is.
        assert_eq!(params.encrypt.is_some(), seal.is_some());
        let mut out = CrcWriter::new(BufWriter::new(writer));
        let encryption = seal.map(|s| &s.1);
        let mut header = Vec::new();
        let header_len = write_header(
            &mut header,
            params,
            group_size,
            platform,
            encryption,
            features,
            table,
        )?;
        out.write_all(&header)?;
        let mut index = FooterIndex::new_at(header_len);
        if let Some(t) = table {
            t.write_frames(&mut out)?;
            index.quality_table = Some(t.loc(header_len));
            index.offset = out.written();
        }
        Ok(Archive {
            stats: Stats {
                group_size,
                out_bytes: index.offset,
                ..Stats::default()
            },
            out,
            index,
            chain: Chain::default(),
            metadata: params.metadata.as_ref(),
            header,
            cipher: seal.map(|s| &s.0),
        })
    }

    /// Write a frame that goes ahead of the blocks, sealed already if it is to be, and
    /// say where its contents are.
    pub(crate) fn frame(&mut self, bytes: &[u8]) -> Result<StreamLoc> {
        let loc = StreamLoc {
            offset: self.index.offset + 4 + CRC_LEN as u64,
            len: bytes.len() as u32,
            crc: crc32c(bytes),
        };
        write_framed(&mut self.out, bytes)?;
        self.index.offset = self.out.written();
        Ok(loc)
    }

    /// Write a frame of the shared reference, and note it for the footer.
    pub(crate) fn reference_frame(&mut self, kind: FrameKind, body: &[u8]) -> Result<()> {
        let (out, index, stats) = (&mut self.out, &mut self.index, &mut self.stats);
        self.chain.write(out, kind, body, self.cipher, index, stats)
    }

    /// Write the next block, of `n_reads` reads.
    pub(crate) fn block(&mut self, n_reads: usize, payload: Vec<u8>) -> Result<()> {
        let (out, stats, index) = (&mut self.out, &mut self.stats, &mut self.index);
        write_block(out, n_reads, payload, stats, index, self.cipher)
    }

    /// Write the footer.
    pub(crate) fn finish(mut self) -> Result<Stats> {
        let (index, reads) = (&self.index, self.stats.reads);
        write_footer(
            &mut self.out,
            index,
            reads,
            &self.header,
            self.metadata,
            self.cipher,
        )?;
        self.out.flush()?;
        self.stats.out_bytes = self.out.written();
        Ok(self.stats)
    }
}
