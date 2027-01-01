//! Shared by `golden.rs` and `examples/make_fixtures.rs`: reads the on-disk
//! discriminator bytes of an archive, so a fixture can be *shown* to exercise the
//! path it is named for rather than assumed to. A thin input silently falls back
//! to another codec, and the decode test alone would never notice.
//!
//! This is deliberately a second, minimal reading of the layout documented in
//! `src/container/mod.rs`, not a call into the reader under test.

use std::collections::BTreeSet;

/// Passphrase of every encrypted fixture. Test material only.
pub(crate) const PASSPHRASE: &[u8] = b"fqxv-golden-fixture-passphrase";

/// What fixture `metadata` records about its origin.
pub(crate) fn metadata() -> fqxv::Metadata {
    let source = |name: &str, tag: u8| fqxv::SourceFile {
        name: Some(name.into()),
        file: Some(fqxv::Checksum {
            bytes: 7_000 + u64::from(tag),
            hash: [tag; 16],
        }),
        text: Some(fqxv::Checksum {
            bytes: 25_000,
            hash: std::array::from_fn(|i| tag + i as u8),
        }),
        exact: tag == 1,
    };
    fqxv::Metadata {
        sources: vec![source("a_R1.fastq.gz", 1), source("a_R2.fastq.gz", 2)],
        user: Some(r#"{"tissue": "liver", "note": "µ"}"#.into()),
    }
}

/// Every fixture that must be present, with the traits (see [`traits`]) it has to
/// show. Adding a fixture means adding a row here.
pub(crate) const REQUIRED: &[(&str, &[&str])] = &[
    // Plain layout and header.
    ("plain_se", &["seq:0", "qual:0", "qbin:0"]),
    ("paired_labels", &["group:2", "ext:0x01"]),
    ("nonacgt", &["seq:0"]),
    ("hashed", &["seq:0", "seq_hashed"]),
    ("multiblock", &["multiblock"]),
    // Lossy quality binning, one per tag.
    ("bin8", &["qbin:1"]),
    ("bin4", &["qbin:2"]),
    ("bin2", &["qbin:3"]),
    ("bin_ont", &["qbin:4", "qual:3"]),
    ("bin_hifi", &["qbin:5", "platform:3"]),
    // Long-read sequence methods.
    ("longread", &["seq:4", "qual:3"]),
    ("overlap", &["seq:1", "qual:4"]),
    (
        "longread_ref",
        &["seq:2", "global_reference", "longread_ref"],
    ),
    ("lzma", &["seq:3"]),
    ("match_model", &["seq:5", "platform:3", "multiblock"]),
    ("ont_tiled", &["seq:4", "platform:2"]),
    // Chunked long-read quality.
    ("quality_chunked", &["qual:5", "chunk:1"]),
    ("quality_chunked_q", &["qual:6", "chunk:1"]),
    // Sequence-geometry quality contexts: both symbol trees, serial and chunked.
    ("quality_geometry", &["qual:7", "tree:0", "segments:1"]),
    (
        "quality_geometry_chunked",
        &["qual:7", "tree:1", "chunk:1", "segments:8"],
    ),
    // The header bit announcing mode 7; the two above predate it and lack it.
    ("quality_feature", &["qual:7", "quality_feature"]),
    // Overlapping long reads grouped into blocks.
    ("grouped", &["grouped", "multiblock", "platform:3"]),
    // Short reads against a reference stored between the blocks.
    (
        "shared_paired",
        &[
            "group:2",
            "seq:6",
            "seq:0",
            "frame:1",
            "frame:2",
            "frame:3",
            "extended_again",
            "multiblock",
            "ext:0x01",
        ],
    ),
    ("shared_single", &["group:1", "seq:6", "frame:1", "frame:3"]),
    // The two above predate parity; every later one has it.
    (
        "shared_parity",
        &["group:2", "seq:6", "seq:0", "frame:2", "parity"],
    ),
    // Whole-file reorder layout.
    (
        "reorder",
        &["reorder", "regen_names", "reorder_seq:4", "reorder_ref:4"],
    ),
    ("reorder_keep", &["reorder", "keep_order", "permutation"]),
    // No flag beyond `reorder`; see `ABSENT`.
    ("reorder_discard", &["reorder"]),
    ("reorder_norescue", &["reorder_seq:2"]),
    ("reorder_rescue", &["reorder_seq:3"]),
    ("reorder_paired", &["reorder", "group:2", "permutation"]),
    ("reorder_ref_orderk", &["reorder_ref:1"]),
    // Quality coded from a table fitted to the file: the plain layout, with one
    // block the table cannot code, and the reorder layout.
    (
        "static_paired",
        &[
            "group:2",
            "ext:0x82",
            "quality_table",
            "qual:static",
            "qual:0",
            "multiblock",
        ],
    ),
    (
        "static_reorder",
        &[
            "reorder",
            "group:2",
            "ext:0x82",
            "quality_table",
            "qual:static",
        ],
    ),
    // The table beside the shared reference.
    (
        "shared_static",
        &[
            "group:2",
            "seq:6",
            "frame:1",
            "extended_again",
            "parity",
            "ext:0x82",
            "quality_table",
            "qual:static",
            "qual:0",
            "multiblock",
        ],
    ),
    // And quality that also goes by where the reads match it.
    (
        "shared_matched",
        &[
            "group:2",
            "seq:6",
            "frame:1",
            "extended_again",
            "ext:0x82",
            "quality_table",
            "matched_feature",
            "qual:matched",
            "qual:0",
            "multiblock",
        ],
    ),
    // Reads that run into an adapter, with mates to tell and without.
    (
        "shared_tails_paired",
        &[
            "group:2",
            "seq:6",
            "frame:1",
            "extended_again",
            "tails_feature",
            "multiblock",
        ],
    ),
    (
        "shared_tails_single",
        &["group:1", "seq:6", "frame:1", "tails_feature"],
    ),
    // The same with its spots in order of position.
    (
        "shared_unordered",
        &["group:2", "seq:6", "frame:3", "multiblock", "unordered"],
    ),
    (
        "encrypted_shared_static",
        &[
            "encrypted",
            "ext:0x81",
            "ext:0x82",
            "quality_table",
            "shared_reference",
        ],
    ),
    // Flowcell coordinates and sample indexes in the names' compact form, with a block
    // of other names among them.
    (
        "names_compact",
        &[
            "group:2",
            "names_feature",
            "names:1",
            "names:2",
            "string_list",
            "coordinates",
            "multiblock",
        ],
    ),
    // UUIDs and number lists in names, in both forms of a list, with a block of other
    // names among them.
    (
        "names_units",
        &[
            "names_feature",
            "units_feature",
            "names:3",
            "uuids",
            "seen_uuids",
            "lists:0",
            "lists:1",
            "repeated_lists",
            "multiblock",
        ],
    ),
    // Coded read lengths, in each sequence method that holds them and in quality.
    (
        "lens_orderk",
        &[
            "lens_feature",
            "seq:0",
            "seq_lens:2",
            "qual_lens:3",
            "multiblock",
        ],
    ),
    (
        "lens_shared",
        &[
            "lens_feature",
            "shared_reference",
            "seq:6",
            "qual_lens:3",
            "group:2",
        ],
    ),
    ("lens_reorder", &["lens_feature", "reorder", "qual_lens:2"]),
    ("lens_match", &["lens_feature", "seq:5", "qual_lens:3"]),
    ("lens_graph", &["lens_feature", "seq:7", "qual_lens:3"]),
    // Encryption.
    ("encrypted", &["encrypted", "ext:0x81"]),
    (
        "encrypted_longread",
        &["encrypted", "ext:0x81", "global_reference"],
    ),
    (
        "encrypted_grouped",
        &["encrypted", "ext:0x81", "grouped", "quality_feature"],
    ),
    (
        "encrypted_shared",
        &["encrypted", "ext:0x81", "ext:0x01", "shared_reference"],
    ),
    // The section that records where the reads came from.
    ("metadata", &["group:2", "ext:0x01", "ext:0x02"]),
    // Written by release binaries.
    (
        "releases/v0.5.0-blocks",
        &["seq:0", "qual:0", "multiblock", "platform:1"],
    ),
    ("releases/v0.5.0-hashed", &["seq_hashed"]),
    ("releases/v0.5.0-bin8", &["qbin:1"]),
    ("releases/v0.5.0-paired", &["group:2", "seq:0"]),
    (
        "releases/v0.5.0-any",
        &["group:2", "permutation", "reorder_ref:4", "reorder_seq:4"],
    ),
    (
        "releases/v0.5.0-shuffle",
        &["reorder", "regen_names", "reorder_ref:4"],
    ),
    (
        "releases/v0.5.0-norescue",
        &["permutation", "reorder_seq:2"],
    ),
    (
        "releases/v0.5.0-ont_max",
        &["platform:2", "seq:4", "qual:3"],
    ),
    ("releases/v0.5.0-hifi", &["platform:3", "seq:1", "qual:4"]),
    (
        "releases/v0.5.0-hifi_ref",
        &["seq:2", "longread_ref", "multiblock"],
    ),
    ("releases/v0.5.0-hifi_lzma", &["seq:3", "qual:3"]),
    ("releases/v0.6.0-paired", &["group:2", "ext:0x01"]),
    ("releases/v0.6.1-cell", &["group:4"]),
    ("releases/v0.7.0-ont_chunked", &["qual:5", "chunk:1"]),
    ("releases/v0.7.0-hifi_chunked", &["qual:6", "chunk:1"]),
    (
        "releases/v0.8.0-encrypted",
        &["encrypted", "ext:0x81", "ext:0x01", "group:2"],
    ),
    (
        "releases/v0.8.1-encrypted_ref",
        &["encrypted", "ext:0x81", "global_reference"],
    ),
];

/// Traits a fixture must *not* show, where the absence is the path.
pub(crate) const ABSENT: &[(&str, &[&str])] = &[
    (
        "reorder_discard",
        &["keep_order", "regen_names", "permutation"],
    ),
    ("shared_paired", &["parity"]),
    ("shared_single", &["parity"]),
    ("shared_static", &["matched_feature", "qual:matched"]),
    ("shared_matched", &["qual:static"]),
    ("releases/v0.5.0-paired", &["ext:0x01"]),
];

/// Panic unless the archive of fixture `name` exercises what it is listed for.
pub(crate) fn assert_exercises(name: &str, archive: &[u8]) {
    let got = traits(archive);
    let (_, want) = REQUIRED
        .iter()
        .find(|r| r.0 == name)
        .unwrap_or_else(|| panic!("fixture `{name}` has no row in REQUIRED"));
    for t in *want {
        assert!(
            got.contains(*t),
            "`{name}` does not exercise `{t}`: {got:?}"
        );
    }
    for t in ABSENT.iter().filter(|r| r.0 == name).flat_map(|r| r.1) {
        assert!(
            !got.contains(*t),
            "`{name}` unexpectedly shows `{t}`: {got:?}"
        );
    }
}

struct Cur<'a>(&'a [u8], usize);

impl<'a> Cur<'a> {
    fn take(&mut self, n: usize) -> &'a [u8] {
        let s = &self.0[self.1..self.1 + n];
        self.1 += n;
        s
    }
    fn u8(&mut self) -> u8 {
        self.take(1)[0]
    }
    fn u16(&mut self) -> usize {
        usize::from(u16::from_le_bytes(self.take(2).try_into().unwrap()))
    }
    fn u32(&mut self) -> usize {
        u32::from_le_bytes(self.take(4).try_into().unwrap()) as usize
    }
    fn u64(&mut self) -> u64 {
        u64::from_le_bytes(self.take(8).try_into().unwrap())
    }
    /// A `[u32 len][u32 crc][bytes]` frame.
    fn framed(&mut self) -> &'a [u8] {
        let len = self.u32();
        self.take(4);
        self.take(len)
    }
}

/// Quality stream: `[version][binning][mode][k][syms; k]`, then for the chunked
/// modes a qtable (mode 6 only) and the chunk variant. Mode 7 has a tree tag, the
/// context buckets, then the chunk variant and segment count.
/// The form of the read lengths in a quality stream that has some other than plain.
fn lens_traits(q: &[u8], out: &mut BTreeSet<String>) {
    if fqxv_fqzcomp::lens_elsewhere(q) {
        out.insert("qual_lens:3".to_string());
        return;
    }
    // A short-read stream: `[version][binning][mode 0][k][k symbols][reads][form]`.
    if q.get(..3).is_some_and(|h| h[0] == 2 && h[2] == 0) {
        let mut at = 4 + usize::from(q[3]);
        fqxv_bytes::read_varint(q, &mut at).expect("read count");
        if q[at] > 1 {
            out.insert(format!("qual_lens:{}", q[at]));
        }
    }
}

fn quality_traits(q: &[u8], out: &mut BTreeSet<String>) {
    lens_traits(q, out);
    // Coded from the archive's quality table: `[0x40][8 table digest][1 group]`.
    if q[0] == 0x40 {
        out.insert("qual:static".to_string());
        return;
    }
    // The same beside matches to the shared reference.
    if q[0] == 0x41 {
        out.insert("qual:matched".to_string());
        return;
    }
    let (mode, k) = (q[2], usize::from(q[3]));
    out.insert(format!("qbin:{}", q[1]));
    out.insert(format!("qual:{mode}"));
    match mode {
        5 => out.insert(format!("chunk:{}", q[4 + k])),
        6 => out.insert(format!("chunk:{}", q[4 + 3 * k])),
        7 => {
            out.insert(format!("tree:{}", q[4 + k]));
            out.insert(format!("chunk:{}", q[5 + 3 * k]));
            out.insert(format!("segments:{}", q[6 + 3 * k]))
        }
        _ => false,
    };
}

/// Name stream of version 3: `[3][flags][varint length][names]`, the UUIDs, the numbers of
/// those that recur, and the lists. The parts have no lengths of their own, so only
/// decoding tells how many UUIDs there are.
fn units_traits(names: &[u8], out: &mut BTreeSet<String>) {
    let mut c = Cur(names, 2);
    let varint = |c: &mut Cur| {
        let (mut v, mut shift) = (0, 0);
        loop {
            let b = usize::from(c.u8());
            v |= (b & 127) << shift;
            shift += 7;
            if b < 128 {
                return v;
            }
        }
    };
    let planes = |c: &mut Cur| {
        let width = varint(c);
        for _ in 0..width {
            let len = varint(c);
            c.take(len);
        }
        width
    };
    let len = varint(&mut c);
    let inner = fqxv_tokenizer::decode(c.take(len)).expect("names without units");
    let new = inner.iter().flatten().filter(|&&b| b == 1).count();
    if inner.iter().flatten().any(|&b| b == 6) {
        out.insert("repeated_lists".to_string());
    }
    let coded = c.u16().count_ones() as usize;
    for _ in 0..coded {
        let len = varint(&mut c);
        c.take(len);
    }
    c.take((16 - coded) * new);
    if new > 0 {
        out.insert("uuids".to_string());
    }
    if planes(&mut c) > 0 {
        out.insert("seen_uuids".to_string());
    }
    for _ in 0..c.u8() {
        let form = c.u8();
        out.insert(format!("lists:{form}"));
        varint(&mut c); // lists
        planes(&mut c); // their lengths
        planes(&mut c); // numbers, or the first ones
        if form == 1 {
            let len = varint(&mut c);
            c.take(len);
        }
    }
    assert_eq!(c.1, names.len());
}

/// The on-disk paths `a` exercises. The blocks of an encrypted archive are
/// sealed, so only its header traits are visible.
pub(crate) fn traits(a: &[u8]) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let mut c = Cur(a, 0);
    assert_eq!(c.take(4), b"FQXV");
    c.take(2); // version
    let features = c.u64();
    let _order = c.u8();
    let _binning = c.u8();
    let flags = c.u8();
    let group = c.u8();
    let platform = c.u8();
    let ext_len = c.u16();
    let mut ext = Cur(c.take(ext_len), 0);
    c.take(4); // header crc
    let mut table_len = 0;
    while ext.1 < ext.0.len() {
        let tag = ext.u8();
        let len = ext.u16();
        let mut payload = Cur(ext.take(len), 0);
        if tag == 0x82 {
            // Quality table: `[4 length][8 digest]`.
            table_len = payload.u32();
        }
        out.insert(format!("ext:{tag:#04x}"));
    }
    if features & 0x20 != 0 {
        // Two table frames follow the header, in either layout.
        for _ in 0..2 {
            assert_eq!(c.take(4), b"FQXT");
            c.take(4 + table_len); // crc, table
        }
        out.insert("quality_table".to_string());
    }
    out.insert(format!("group:{group}"));
    out.insert(format!("platform:{platform}"));
    for (bit, name) in [
        (0x02, "reorder"),
        (0x04, "keep_order"),
        (0x10, "regen_names"),
        (0x20, "global_reference"),
    ] {
        if flags & bit != 0 {
            out.insert(name.to_string());
        }
    }
    if features & 16 != 0 {
        out.insert("quality_feature".to_string());
    }
    if features & 64 != 0 {
        out.insert("names_feature".to_string());
    }
    if features & 256 != 0 {
        out.insert("units_feature".to_string());
    }
    if features & 2048 != 0 {
        out.insert("tails_feature".to_string());
    }
    if features & 4096 != 0 {
        out.insert("lens_feature".to_string());
    }
    if features & 512 != 0 {
        out.insert("matched_feature".to_string());
    }
    if features & 8 != 0 {
        out.insert("shared_reference".to_string());
    }
    if features & 128 != 0 {
        out.insert("unordered".to_string());
    }
    if features & 2 != 0 {
        out.insert("encrypted".to_string());
        if features & 4 != 0 {
            out.insert("grouped".to_string());
        }
        return out;
    }

    if flags & 0x08 != 0 {
        // Whole-file reorder layout.
        c.u64(); // n
        c.framed(); // flip
        if !c.framed().is_empty() {
            out.insert("permutation".to_string());
        }
        c.framed(); // name template
        if flags & 0x20 != 0 {
            out.insert(format!("reorder_ref:{}", c.framed()[0]));
        }
        let n_blocks = c.u32();
        for _ in 0..n_blocks {
            out.insert(format!("reorder_seq:{}", c.framed()[0]));
        }
        for _ in 0..n_blocks {
            c.framed(); // names
            quality_traits(c.framed(), &mut out);
        }
        return out;
    }

    if features & 4 != 0 {
        c.framed(); // read order
        out.insert("grouped".to_string());
    }
    if flags & 0x20 != 0 {
        c.framed(); // whole-file long-read reference
        out.insert("longread_ref".to_string());
    }
    let mut blocks = 0;
    let mut frames = [0; 4];
    loop {
        let marker = c.take(4);
        if features & 8 != 0 && marker == b"FQXR" {
            let len = c.u64() as usize;
            c.take(4); // payload crc
            let parity = c.u32();
            let kind = c.take(len)[0];
            if parity > 0 {
                assert_eq!(parity, 2 * len.div_ceil(64) + 256);
                out.insert("parity".to_string());
            }
            c.take(parity);
            frames[usize::from(kind)] += 1;
            out.insert(format!("frame:{kind}"));
            if frames[1] > 1 {
                out.insert("extended_again".to_string());
            }
            continue;
        }
        assert_eq!(marker, b"FQXB");
        let len = c.u64() as usize;
        if len == 0 {
            break;
        }
        c.take(4); // payload crc
        let mut p = Cur(c.take(len), 0);
        p.take(24 + 4); // stream digests, n_reads
        let names_len = p.u32();
        let names = p.take(names_len);
        out.insert(format!("names:{}", names[0]));
        if names[0] == 2 {
            for (bit, name) in [(1, "string_list"), (2, "coordinates")] {
                if names[1] & bit != 0 {
                    out.insert(name.to_string());
                }
            }
        }
        if names[0] == 3 {
            units_traits(names, &mut out);
        }
        let seq_len = p.u32();
        let seq = p.take(seq_len);
        out.insert(format!("seq:{}", seq[0]));
        // Order-k and graph streams: `[method][4 bytes][reads][form]`.
        if matches!(seq[0], 0 | 7) {
            let mut at = 5;
            fqxv_bytes::read_varint(seq, &mut at).expect("read count");
            out.insert(format!("seq_lens:{}", seq[at]));
        }
        // Order-k: `[method][version][k][hash order][hash bits]`.
        if seq[0] == 0 && seq[3] != 0 {
            out.insert("seq_hashed".to_string());
        }
        let qual_len = p.u32();
        quality_traits(p.take(qual_len), &mut out);
        blocks += 1;
    }
    if blocks > 1 {
        out.insert("multiblock".to_string());
    }
    out
}
