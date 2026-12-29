//! Passphrase-based AEAD envelope for the `fqxv` container format.
//!
//! This crate is the one place in the workspace that takes real, non-clean-room
//! cryptographic dependencies (see `THIRD-PARTY-NOTICES.md`): [Argon2id] for
//! key derivation and [ChaCha20-Poly1305] for authenticated encryption, both
//! via RustCrypto crates rather than reimplemented from a spec. Every other
//! codec crate in the DAG is clean-room by policy; hand-rolling a cipher/KDF
//! is a different risk class (constant-time behavior, nonce-misuse resistance,
//! side channels) that policy was never meant to cover.
//!
//! [Argon2id]: https://www.rfc-editor.org/rfc/rfc9106
//! [ChaCha20-Poly1305]: https://www.rfc-editor.org/rfc/rfc8439
//!
//! # Scheme
//!
//! One passphrase-derived 256-bit key and one random 16-byte `nonce_id` cover
//! a whole archive. Every block, the footer, and any reference frames are
//! sealed independently under that one key, each with its own deterministic
//! nonce/associated-data derived from `nonce_id` and a position index (see
//! [`ArchiveCipher`]) — never a single stream cipher over the whole file, so
//! sealing/opening a block stays an independent, order-free operation (the
//! container's blocks are the unit of `rayon` parallelism).
//!
//! `nonce_id` and the Argon2id salt are freshly random on every archive, even
//! for identical input and passphrase: fixing them would let two archives'
//! ciphertext be compared to learn whether their contents matched, without
//! ever decrypting either — the exact leak a passphrase is meant to prevent.
//!
//! ```
//! use fqxv_crypt::{ArchiveCipher, KdfParams, Passphrase, derive_key, random_bytes32};
//!
//! let material = random_bytes32().unwrap();
//! let (salt, nonce_id) = (
//!     <[u8; 16]>::try_from(&material[..16]).unwrap(),
//!     <[u8; 16]>::try_from(&material[16..]).unwrap(),
//! );
//! let pass = Passphrase::from(b"correct horse battery staple".to_vec());
//! let key = derive_key(&pass, &salt, KdfParams::DEFAULT).unwrap();
//! let cipher = ArchiveCipher::new(key, nonce_id);
//!
//! let ciphertext = cipher.seal_block(0, b"a coded block payload");
//! assert_eq!(cipher.open_block(0, &ciphertext).unwrap(), b"a coded block payload");
//! // Wrong index: this ciphertext was sealed at index 0, not 1.
//! assert!(cipher.open_block(1, &ciphertext).is_err());
//! ```

use argon2::{Algorithm, Argon2, Params as Argon2Params, Version as Argon2Version};
use chacha20poly1305::{
    ChaCha20Poly1305, Key, Nonce, Tag,
    aead::{Aead, AeadInOut, KeyInit, Payload, inout::InOutBuf},
};
use std::fmt;
use thiserror::Error;
use zeroize::Zeroizing;

/// Bytes of the Argon2id salt stored per archive.
pub const SALT_LEN: usize = 16;
/// Bytes of the random per-archive nonce identifier stored per archive.
pub const NONCE_ID_LEN: usize = 16;
/// Bytes of the derived key ([`ArchiveKey`] / ChaCha20-Poly1305 key size).
pub const KEY_LEN: usize = 32;
/// Bytes of a ChaCha20-Poly1305 authentication tag.
pub const TAG_LEN: usize = 16;

/// Bytes of a ChaCha20-Poly1305 nonce. Deterministic per use (see
/// [`ArchiveCipher`]), never random, so it never needs to be stored.
const NONCE_LEN: usize = 12;

/// Domain-separation tag mixed into a block's associated data, so a block
/// ciphertext can never be mistaken for (or replayed as) a footer tag or
/// reference-frame ciphertext even though all three share one key.
const AAD_BLOCK: &[u8; 8] = b"FQXVBLK1";
/// See [`AAD_BLOCK`]; the footer's domain tag.
const AAD_FOOTER: &[u8; 8] = b"FQXVFTR1";
/// See [`AAD_BLOCK`]; the whole-file reference frame's domain tag.
const AAD_GREF: &[u8; 8] = b"FQXVGRF1";
/// See [`AAD_BLOCK`]; the domain tag of the blocks of an archive that has a read-order
/// frame. Being different from [`AAD_BLOCK`], it makes that frame impossible to take
/// away: without it a reader would open the blocks as ordinary ones, which fails.
const AAD_GROUPED_BLOCK: &[u8; 8] = b"FQXVGBK1";
/// See [`AAD_BLOCK`]; the read-order frame's domain tag.
const AAD_ORDER: &[u8; 8] = b"FQXVORD1";
/// See [`AAD_BLOCK`]; the domain tag of a [`SpoolCipher`]'s chunks. Those have a key of
/// their own, so this only guards against mistakes.
const AAD_SPOOL: &[u8; 8] = b"FQXVTMP1";
/// See [`AAD_BLOCK`]; the domain tag of the frames of a short-read shared reference.
const AAD_SREF: &[u8; 8] = b"FQXVSRF1";
/// See [`AAD_BLOCK`]; the quality table's domain tag.
const AAD_QTABLE: &[u8; 8] = b"FQXVQTB1";
/// See [`AAD_BLOCK`]; the metadata section's domain tag.
const AAD_METADATA: &[u8; 8] = b"FQXVMTA1";

/// Reserved block index for the footer's authentication tag. Real block
/// indices are bounded by the container's per-block read/byte budgets, so
/// this is unreachable by any actual block — [`ArchiveCipher::mac_footer`]/
/// [`ArchiveCipher::verify_footer`] debug-assert against a real block ever
/// colliding with it.
const FOOTER_INDEX: u64 = u64::MAX;
/// Reserved block index for the whole-file reference frame; see
/// [`FOOTER_INDEX`].
const GREF_INDEX: u64 = u64::MAX - 1;
/// Reserved block index for the read-order frame; see [`FOOTER_INDEX`].
const ORDER_INDEX: u64 = u64::MAX - 2;
/// Reserved block index for the quality table; see [`FOOTER_INDEX`].
const QTABLE_INDEX: u64 = u64::MAX - 3;
/// Reserved block index for the metadata section; see [`FOOTER_INDEX`].
const METADATA_INDEX: u64 = u64::MAX - 4;
/// Index of the first shared-reference frame; frame `n` has this plus `n`. Everything
/// shares one key and the nonce depends on the index alone, so no block may have an index
/// this high. `n` is 32 bits, which keeps frames clear of the five indices above.
const SREF_BASE: u64 = 1 << 63;

/// Errors from key derivation and authenticated encryption/decryption.
///
/// Decryption failure is deliberately one variant ([`Error::Open`]): AEAD
/// cannot distinguish "wrong passphrase" from "tampered or corrupted
/// ciphertext," and reporting a more specific cause would be misleading, not
/// helpful.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// Argon2id key derivation failed (an invalid parameter combination, not
    /// a runtime condition — validated once, at the source of the params).
    #[error("key derivation failed: {0}")]
    Kdf(String),
    /// Decryption or footer-tag verification failed: wrong passphrase, or the
    /// data was corrupted or tampered with after it was sealed.
    #[error("decryption failed: wrong passphrase, or the data is corrupted or tampered")]
    Open,
    /// The operating system's random number generator was unavailable.
    #[error("system random number generator unavailable: {0}")]
    Rng(String),
}

/// The result type for this crate.
pub type Result<T> = std::result::Result<T, Error>;

/// Argon2id cost parameters. Stored on disk per archive (not baked into a
/// build), so a later `fqxv` release can raise [`KdfParams::DEFAULT`] without
/// breaking any archive already written — decoding always uses whatever
/// params the archive recorded, never a build-time constant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KdfParams {
    /// Memory cost in kibibytes.
    pub m_cost_kib: u32,
    /// Iteration count.
    pub t_cost: u32,
    /// Degree of parallelism.
    pub p_cost: u8,
}

impl KdfParams {
    /// RFC 9106 §4's "less memory available" recommended parameter set: 64
    /// MiB, 3 iterations, 4 lanes. Paid once per archive *open* (to derive the
    /// key), not per block, so it never sits in the per-block `rayon` hot
    /// path. The stronger 2 GiB profile is deliberately not the default here:
    /// `fqxv` runs everywhere from a laptop to a memory-constrained CI runner,
    /// and 2 GiB just to open one archive is a real availability cost for
    /// marginal extra resistance over 64 MiB, which is already far beyond a
    /// realistic cracking budget for this threat model.
    pub const DEFAULT: Self = Self {
        m_cost_kib: 65_536,
        t_cost: 3,
        p_cost: 4,
    };

    /// The most memory a key derivation may take: 4 GiB, twice the largest set that
    /// RFC 9106 recommends. The parameters come from the archive, and deriving the key is
    /// what comes before anything in it is authenticated.
    pub const MAX_M_COST_KIB: u32 = 1 << 22;
    /// The most memory to fill over all iterations, in kibibytes: 64 GiB.
    pub const MAX_WORK_KIB: u64 = 1 << 26;
}

/// A passphrase, held as raw bytes and zeroized on drop.
///
/// Deliberately has no encoding opinion: a caller decides how a passphrase
/// becomes bytes (UTF-8 for an interactive/env-var/string source, raw file
/// contents for a `--password-file`), and the same source must be used to
/// decrypt as was used to encrypt, since different encodings of "the same"
/// passphrase derive different keys.
pub struct Passphrase(Zeroizing<Vec<u8>>);

impl fmt::Debug for Passphrase {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Passphrase").field(&"<redacted>").finish()
    }
}

impl From<Vec<u8>> for Passphrase {
    fn from(bytes: Vec<u8>) -> Self {
        Passphrase(Zeroizing::new(bytes))
    }
}

impl From<&[u8]> for Passphrase {
    fn from(bytes: &[u8]) -> Self {
        Passphrase(Zeroizing::new(bytes.to_vec()))
    }
}

/// A derived 256-bit archive key, zeroized on drop.
pub struct ArchiveKey(Zeroizing<[u8; KEY_LEN]>);

impl fmt::Debug for ArchiveKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("ArchiveKey").field(&"<redacted>").finish()
    }
}

/// Fill `out` with cryptographically random bytes from the OS CSPRNG. Used to
/// draw a fresh Argon2id salt and archive `nonce_id` (16 bytes each) once per
/// `compress` invocation.
///
/// # Errors
/// Returns [`Error::Rng`] if the OS random source is unavailable.
pub fn random_bytes32() -> Result<[u8; 32]> {
    let mut buf = [0u8; 32];
    getrandom::fill(&mut buf).map_err(|e| Error::Rng(e.to_string()))?;
    Ok(buf)
}

/// Derive a 256-bit archive key from a passphrase and salt via Argon2id.
///
/// # Errors
/// Returns [`Error::Kdf`] if `kdf` describes an invalid Argon2 parameter
/// combination (out of range memory/time/parallelism costs), or one that costs more than
/// [`KdfParams::MAX_M_COST_KIB`] or [`KdfParams::MAX_WORK_KIB`].
pub fn derive_key(pass: &Passphrase, salt: &[u8; SALT_LEN], kdf: KdfParams) -> Result<ArchiveKey> {
    if kdf.m_cost_kib > KdfParams::MAX_M_COST_KIB
        || u64::from(kdf.m_cost_kib) * u64::from(kdf.t_cost) > KdfParams::MAX_WORK_KIB
    {
        return Err(Error::Kdf("memory or time cost is too high".to_string()));
    }
    let params = Argon2Params::new(
        kdf.m_cost_kib,
        kdf.t_cost,
        u32::from(kdf.p_cost),
        Some(KEY_LEN),
    )
    .map_err(|e| Error::Kdf(e.to_string()))?;
    let argon2 = Argon2::new(Algorithm::Argon2id, Argon2Version::V0x13, params);
    let mut out = [0u8; KEY_LEN];
    argon2
        .hash_password_into(&pass.0, salt, &mut out)
        .map_err(|e| Error::Kdf(e.to_string()))?;
    Ok(ArchiveKey(Zeroizing::new(out)))
}

/// A key bound to one archive's random `nonce_id`, sealing/opening its
/// blocks, footer, and optional reference frame.
///
/// # Nonce and associated-data construction
///
/// Never exposed to callers — every `seal_*`/`open_*`/`mac_*`/`verify_*`
/// method builds its own nonce and AAD internally from `nonce_id` and a
/// position index:
///
/// - `nonce(idx) = nonce_id[0..4] ‖ LE64(idx)` — a block's `idx` is its
///   0-based footer ordinal: unique and strictly increasing within one
///   archive by construction, so `(key, nonce)` never repeats within an
///   archive (the property a stream cipher's nonce must have). A fully
///   random per-block nonce was not used because it would have to be stored
///   per block; this one is a pure function of position, free on disk.
///   The footer and the reference frames have indexes no block can have.
/// - `aad(domain, idx) = domain ‖ nonce_id ‖ LE64(idx)` binds three things:
///   domain separation (a block can't be replayed as a footer or reference
///   frame), archive identity (`nonce_id`), and *position* — a decoder
///   recomputes the expected AAD from where a block sits in the stream, so
///   splicing, reordering, or duplicating blocks fails authentication
///   immediately, before any bytes are trusted.
///
/// Position-bound AAD does not catch dropping only the *trailing* blocks
/// behind a forged terminator (every surviving block still sits at its
/// correct ordinal) — [`ArchiveCipher::mac_footer`] closes that gap for any
/// reader that checks the footer with a passphrase.
pub struct ArchiveCipher {
    cipher: ChaCha20Poly1305,
    nonce_id: [u8; NONCE_ID_LEN],
    /// [`AAD_BLOCK`] or [`AAD_GROUPED_BLOCK`].
    block_domain: &'static [u8; 8],
}

impl fmt::Debug for ArchiveCipher {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ArchiveCipher")
            .field("nonce_id", &self.nonce_id)
            .finish_non_exhaustive()
    }
}

impl ArchiveCipher {
    /// Bind a derived key to one archive's `nonce_id`.
    #[must_use]
    pub fn new(key: ArchiveKey, nonce_id: [u8; NONCE_ID_LEN]) -> Self {
        let cipher = ChaCha20Poly1305::new(&Key::from(*key.0));
        ArchiveCipher {
            cipher,
            nonce_id,
            block_domain: AAD_BLOCK,
        }
    }

    /// The same cipher for an archive with a read-order frame
    /// ([`ArchiveCipher::seal_order_frame`]). Its blocks are sealed in a domain of
    /// their own, so that they do not open in an archive that has lost the frame.
    #[must_use]
    pub fn for_grouped_archive(mut self) -> Self {
        self.block_domain = AAD_GROUPED_BLOCK;
        self
    }

    /// Seal `plaintext` as number `index` of `domain`. The pair must be used once.
    fn seal(&self, domain: &[u8; 8], index: u64, plaintext: &[u8]) -> Vec<u8> {
        let aad = self.aad_for(domain, index);
        let payload = Payload {
            msg: plaintext,
            aad: &aad,
        };
        self.cipher
            .encrypt(&self.nonce_for(index), payload)
            .expect("ChaCha20Poly1305 seal cannot fail for in-bounds input")
    }

    /// Open what [`ArchiveCipher::seal`] sealed under the same domain and index.
    fn open(&self, domain: &[u8; 8], index: u64, ciphertext: &[u8]) -> Result<Vec<u8>> {
        let aad = self.aad_for(domain, index);
        let payload = Payload {
            msg: ciphertext,
            aad: &aad,
        };
        self.cipher
            .decrypt(&self.nonce_for(index), payload)
            .map_err(|_| Error::Open)
    }

    fn nonce_for(&self, index: u64) -> Nonce {
        let mut n = [0u8; NONCE_LEN];
        n[..4].copy_from_slice(&self.nonce_id[..4]);
        n[4..].copy_from_slice(&index.to_le_bytes());
        Nonce::from(n)
    }

    fn aad_for(&self, domain: &[u8; 8], index: u64) -> [u8; 8 + NONCE_ID_LEN + 8] {
        let mut a = [0u8; 8 + NONCE_ID_LEN + 8];
        a[..8].copy_from_slice(domain);
        a[8..8 + NONCE_ID_LEN].copy_from_slice(&self.nonce_id);
        a[8 + NONCE_ID_LEN..].copy_from_slice(&index.to_le_bytes());
        a
    }

    /// Seal one block's already-coded plaintext payload, bound to its 0-based
    /// footer ordinal `block_index`. Returns ciphertext with the 16-byte
    /// authentication tag appended.
    ///
    /// # Panics
    /// Panics if `block_index` is 2^63 or more: those indices are reserved for the
    /// footer and the reference frames, and sharing one would repeat a nonce. An archive
    /// of that many blocks cannot exist.
    #[must_use]
    pub fn seal_block(&self, block_index: u64, plaintext: &[u8]) -> Vec<u8> {
        assert!(
            block_index < SREF_BASE,
            "block index collides with a reserved index"
        );
        let nonce = self.nonce_for(block_index);
        let aad = self.aad_for(self.block_domain, block_index);
        self.cipher
            .encrypt(
                &nonce,
                Payload {
                    msg: plaintext,
                    aad: &aad,
                },
            )
            .expect("ChaCha20Poly1305 seal cannot fail for in-bounds input")
    }

    /// Open one block's ciphertext at its 0-based footer ordinal
    /// `block_index`. Fails if the passphrase is wrong, the ciphertext was
    /// tampered with, or it was sealed at a different index (defeating
    /// splicing/reordering) — see [`ArchiveCipher`]'s AAD construction.
    ///
    /// # Errors
    /// Returns [`Error::Open`] on authentication failure.
    pub fn open_block(&self, block_index: u64, ciphertext: &[u8]) -> Result<Vec<u8>> {
        let nonce = self.nonce_for(block_index);
        let aad = self.aad_for(self.block_domain, block_index);
        self.cipher
            .decrypt(
                &nonce,
                Payload {
                    msg: ciphertext,
                    aad: &aad,
                },
            )
            .map_err(|_| Error::Open)
    }

    /// Authenticate (not encrypt — the footer must stay directly readable
    /// without a key, for `inspect`/size reporting) the plaintext footer
    /// body. Returns a 16-byte tag binding the *entire* footer body,
    /// including the read/block counts a tail-truncation attacker would
    /// otherwise leave unchecked (see [`ArchiveCipher`]'s docs).
    #[must_use]
    pub fn mac_footer(&self, footer_body: &[u8]) -> [u8; TAG_LEN] {
        let nonce = self.nonce_for(FOOTER_INDEX);
        let aad = self.footer_aad(footer_body);
        let mut empty: [u8; 0] = [];
        let tag: Tag = self
            .cipher
            .encrypt_inout_detached(&nonce, &aad, InOutBuf::from(&mut empty[..]))
            .expect("ChaCha20Poly1305 detached seal cannot fail for in-bounds input");
        tag.into()
    }

    /// Verify a tag produced by [`ArchiveCipher::mac_footer`] over the same
    /// footer body.
    ///
    /// # Errors
    /// Returns [`Error::Open`] on authentication failure.
    pub fn verify_footer(&self, footer_body: &[u8], tag: &[u8; TAG_LEN]) -> Result<()> {
        let nonce = self.nonce_for(FOOTER_INDEX);
        let aad = self.footer_aad(footer_body);
        let mut empty: [u8; 0] = [];
        let tag_arr = Tag::from(*tag);
        self.cipher
            .decrypt_inout_detached(&nonce, &aad, InOutBuf::from(&mut empty[..]), &tag_arr)
            .map_err(|_| Error::Open)
    }

    /// `mac_footer`/`verify_footer`'s associated data: domain tag, archive
    /// identity, then the footer body itself (there is only one footer per
    /// archive, so no position index is needed the way blocks need one).
    fn footer_aad(&self, footer_body: &[u8]) -> Vec<u8> {
        let mut a = Vec::with_capacity(8 + NONCE_ID_LEN + footer_body.len());
        a.extend_from_slice(AAD_FOOTER);
        a.extend_from_slice(&self.nonce_id);
        a.extend_from_slice(footer_body);
        a
    }

    /// Seal the whole-file long-read reference frame (`FLAG_GLOBAL_REFERENCE`)
    /// — it carries real assembled sequence, so it must be sealed whenever
    /// present in an encrypted archive.
    #[must_use]
    pub fn seal_reference_frame(&self, plaintext: &[u8]) -> Vec<u8> {
        let nonce = self.nonce_for(GREF_INDEX);
        let aad = self.aad_for(AAD_GREF, GREF_INDEX);
        self.cipher
            .encrypt(
                &nonce,
                Payload {
                    msg: plaintext,
                    aad: &aad,
                },
            )
            .expect("ChaCha20Poly1305 seal cannot fail for in-bounds input")
    }

    /// Open the whole-file long-read reference frame sealed by
    /// [`ArchiveCipher::seal_reference_frame`].
    ///
    /// # Errors
    /// Returns [`Error::Open`] on authentication failure.
    pub fn open_reference_frame(&self, ciphertext: &[u8]) -> Result<Vec<u8>> {
        let nonce = self.nonce_for(GREF_INDEX);
        let aad = self.aad_for(AAD_GREF, GREF_INDEX);
        self.cipher
            .decrypt(
                &nonce,
                Payload {
                    msg: ciphertext,
                    aad: &aad,
                },
            )
            .map_err(|_| Error::Open)
    }

    /// Seal the read-order frame of an archive whose blocks hold overlapping reads. An
    /// archive has at most one.
    #[must_use]
    pub fn seal_order_frame(&self, plaintext: &[u8]) -> Vec<u8> {
        self.seal(AAD_ORDER, ORDER_INDEX, plaintext)
    }

    /// Open the frame sealed by [`ArchiveCipher::seal_order_frame`].
    ///
    /// # Errors
    /// Returns [`Error::Open`] on authentication failure.
    pub fn open_order_frame(&self, ciphertext: &[u8]) -> Result<Vec<u8>> {
        self.open(AAD_ORDER, ORDER_INDEX, ciphertext)
    }

    /// Seal the quality table, which says how the archive's qualities are distributed.
    /// An archive has at most one. Seal it once: both copies that are stored are the same
    /// ciphertext.
    #[must_use]
    pub fn seal_quality_table(&self, plaintext: &[u8]) -> Vec<u8> {
        self.seal(AAD_QTABLE, QTABLE_INDEX, plaintext)
    }

    /// Open the table sealed by [`ArchiveCipher::seal_quality_table`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::Open`] on authentication failure.
    pub fn open_quality_table(&self, ciphertext: &[u8]) -> Result<Vec<u8>> {
        self.open(AAD_QTABLE, QTABLE_INDEX, ciphertext)
    }

    /// Seal the metadata section, which names the source files. An archive has at most
    /// one.
    #[must_use]
    pub fn seal_metadata(&self, plaintext: &[u8]) -> Vec<u8> {
        self.seal(AAD_METADATA, METADATA_INDEX, plaintext)
    }

    /// Open the section sealed by [`ArchiveCipher::seal_metadata`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::Open`] on authentication failure.
    pub fn open_metadata(&self, ciphertext: &[u8]) -> Result<Vec<u8>> {
        self.open(AAD_METADATA, METADATA_INDEX, ciphertext)
    }

    /// Seal frame `ordinal` of a short-read shared reference. The frames of an archive
    /// are counted from 0 in file order, whatever they hold, so each is bound to its
    /// place among them.
    #[must_use]
    pub fn seal_shared_frame(&self, ordinal: u32, plaintext: &[u8]) -> Vec<u8> {
        let index = SREF_BASE + u64::from(ordinal);
        self.cipher
            .encrypt(
                &self.nonce_for(index),
                Payload {
                    msg: plaintext,
                    aad: &self.aad_for(AAD_SREF, index),
                },
            )
            .expect("ChaCha20Poly1305 seal cannot fail for in-bounds input")
    }

    /// Open frame `ordinal`, sealed by [`ArchiveCipher::seal_shared_frame`].
    ///
    /// # Errors
    /// Returns [`Error::Open`] on authentication failure, also if the frame was sealed
    /// as another one.
    pub fn open_shared_frame(&self, ordinal: u32, ciphertext: &[u8]) -> Result<Vec<u8>> {
        let index = SREF_BASE + u64::from(ordinal);
        self.cipher
            .decrypt(
                &self.nonce_for(index),
                Payload {
                    msg: ciphertext,
                    aad: &self.aad_for(AAD_SREF, index),
                },
            )
            .map_err(|_| Error::Open)
    }
}

/// Seals plaintext that has to wait in a temporary file, under a random key that is
/// never written anywhere and is gone once this is dropped. The key is not derived from
/// a passphrase and shares nothing with an archive's.
#[derive(Debug)]
pub struct SpoolCipher(ArchiveCipher);

impl SpoolCipher {
    /// A cipher with a new random key. Use one per file: chunks are numbered from 0.
    ///
    /// # Errors
    /// Returns [`Error::Rng`] if the OS random source is unavailable.
    pub fn new() -> Result<Self> {
        let key = ArchiveKey(Zeroizing::new(random_bytes32()?));
        // The key is used for one file only, so there is nothing to tell apart.
        Ok(SpoolCipher(ArchiveCipher::new(key, [0; NONCE_ID_LEN])))
    }

    /// Seal chunk `index`, [`TAG_LEN`] bytes longer. Seal each index once.
    #[must_use]
    pub fn seal_chunk(&self, index: u64, plaintext: &[u8]) -> Vec<u8> {
        self.0.seal(AAD_SPOOL, index, plaintext)
    }

    /// Open chunk `index`.
    ///
    /// # Errors
    /// Returns [`Error::Open`] if it is not what was sealed under that index.
    pub fn open_chunk(&self, index: u64, ciphertext: &[u8]) -> Result<Vec<u8>> {
        self.0.open(AAD_SPOOL, index, ciphertext)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn cipher_for(
        passphrase: &[u8],
        salt: [u8; SALT_LEN],
        nonce_id: [u8; NONCE_ID_LEN],
    ) -> ArchiveCipher {
        let pass = Passphrase::from(passphrase.to_vec());
        let key = derive_key(&pass, &salt, KdfParams::DEFAULT).unwrap();
        ArchiveCipher::new(key, nonce_id)
    }

    /// An archive states what its key costs to derive, in up to 4 TiB of memory.
    #[test]
    fn a_key_that_costs_too_much_is_refused() {
        let pass = Passphrase::from(&b"pass"[..]);
        for (m_cost_kib, t_cost) in [(u32::MAX, 1), ((1 << 22) + 1, 1), (8, u32::MAX)] {
            let kdf = KdfParams {
                m_cost_kib,
                t_cost,
                p_cost: 1,
            };
            let got = derive_key(&pass, &[0; SALT_LEN], kdf);
            assert!(matches!(got, Err(Error::Kdf(_))), "{kdf:?}");
        }
    }

    /// One `ArchiveCipher`, derived once and reused across every proptest case
    /// below. Argon2id at [`KdfParams::DEFAULT`] costs real wall time by design
    /// (§ the crate's own docs on why); a proptest run generates on the order of
    /// hundreds of cases; deriving fresh per case turned two property tests into
    /// a multi-minute KDF benchmark instead of an AEAD correctness check, which
    /// is the property actually under test here — key derivation itself has its
    /// own dedicated, non-proptest tests above.
    fn shared_cipher() -> &'static ArchiveCipher {
        static CIPHER: std::sync::OnceLock<ArchiveCipher> = std::sync::OnceLock::new();
        CIPHER.get_or_init(|| cipher_for(b"proptest passphrase", [3; SALT_LEN], [4; NONCE_ID_LEN]))
    }

    #[test]
    fn derive_key_is_deterministic() {
        let pass = Passphrase::from(b"hunter2".to_vec());
        let salt = [7u8; SALT_LEN];
        let k1 = derive_key(&pass, &salt, KdfParams::DEFAULT).unwrap();
        let k2 = derive_key(&pass, &salt, KdfParams::DEFAULT).unwrap();
        assert_eq!(&*k1.0, &*k2.0);
    }

    #[test]
    fn derive_key_is_sensitive_to_salt() {
        let pass = Passphrase::from(b"hunter2".to_vec());
        let k1 = derive_key(&pass, &[1u8; SALT_LEN], KdfParams::DEFAULT).unwrap();
        let k2 = derive_key(&pass, &[2u8; SALT_LEN], KdfParams::DEFAULT).unwrap();
        assert_ne!(&*k1.0, &*k2.0);
    }

    #[test]
    fn seal_open_block_round_trips() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let ct = cipher.seal_block(3, b"hello, block");
        assert_eq!(cipher.open_block(3, &ct).unwrap(), b"hello, block");
    }

    #[test]
    fn seal_open_block_round_trips_empty_plaintext() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let ct = cipher.seal_block(0, b"");
        assert_eq!(cipher.open_block(0, &ct).unwrap(), b"");
    }

    #[test]
    fn open_block_rejects_wrong_key() {
        let a = cipher_for(b"pw-a", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let b = cipher_for(b"pw-b", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let ct = a.seal_block(0, b"secret");
        assert!(matches!(b.open_block(0, &ct), Err(Error::Open)));
    }

    #[test]
    fn open_block_rejects_wrong_nonce_id() {
        let a = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let b = cipher_for(b"pw", [1; SALT_LEN], [9; NONCE_ID_LEN]);
        let ct = a.seal_block(0, b"secret");
        assert!(matches!(b.open_block(0, &ct), Err(Error::Open)));
    }

    #[test]
    fn open_block_rejects_wrong_index() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let ct = cipher.seal_block(3, b"secret");
        assert!(matches!(cipher.open_block(5, &ct), Err(Error::Open)));
    }

    #[test]
    fn open_block_rejects_tampered_ciphertext() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let mut ct = cipher.seal_block(0, b"secret payload");
        let last = ct.len() - 1;
        ct[last] ^= 0xff;
        assert!(matches!(cipher.open_block(0, &ct), Err(Error::Open)));
    }

    #[test]
    fn mac_verify_footer_round_trips() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let body = b"a footer body worth authenticating";
        let tag = cipher.mac_footer(body);
        assert!(cipher.verify_footer(body, &tag).is_ok());
    }

    #[test]
    fn verify_footer_rejects_tampered_body() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let mut body = b"a footer body worth authenticating".to_vec();
        let tag = cipher.mac_footer(&body);
        body[0] ^= 0xff;
        assert!(matches!(
            cipher.verify_footer(&body, &tag),
            Err(Error::Open)
        ));
    }

    #[test]
    fn seal_open_reference_frame_round_trips() {
        let cipher = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let ct = cipher.seal_reference_frame(b"a whole-file reference");
        assert_eq!(
            cipher.open_reference_frame(&ct).unwrap(),
            b"a whole-file reference"
        );
    }

    #[test]
    fn open_reference_frame_rejects_wrong_key() {
        let a = cipher_for(b"pw-a", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let b = cipher_for(b"pw-b", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let ct = a.seal_reference_frame(b"reference bytes");
        assert!(matches!(b.open_reference_frame(&ct), Err(Error::Open)));
    }

    #[test]
    fn shared_frames_are_bound_to_their_place() {
        let c = shared_cipher();
        for n in [0, 1, u32::MAX] {
            let ct = c.seal_shared_frame(n, b"contigs");
            assert_eq!(c.open_shared_frame(n, &ct).unwrap(), b"contigs");
            assert!(c.open_shared_frame(n ^ 1, &ct).is_err());
            // Not even as a block that would have the same nonce.
            assert!(c.open_block(SREF_BASE + u64::from(n), &ct).is_err());
        }
    }

    #[test]
    fn the_order_frame_is_nothing_else() {
        let c = shared_cipher();
        let ct = c.seal_order_frame(b"order");
        assert_eq!(c.open_order_frame(&ct).unwrap(), b"order");
        assert!(c.open_reference_frame(&ct).is_err());
        assert!(c.open_shared_frame(0, &ct).is_err());
        assert!(c.open_block(0, &ct).is_err());
        // Not even under its own nonce.
        assert!(c.open_block(ORDER_INDEX, &ct).is_err());
        assert!(
            c.open_order_frame(&c.seal_reference_frame(b"order"))
                .is_err()
        );
        assert!(c.open_order_frame(&c.seal_shared_frame(0, b"x")).is_err());
        assert!(c.open_order_frame(&c.seal_block(0, b"x")).is_err());
    }

    #[test]
    fn the_quality_table_is_nothing_else() {
        let c = shared_cipher();
        let ct = c.seal_quality_table(b"table");
        assert_eq!(ct, c.seal_quality_table(b"table"));
        assert_eq!(c.open_quality_table(&ct).unwrap(), b"table");
        assert!(c.open_order_frame(&ct).is_err());
        assert!(c.open_reference_frame(&ct).is_err());
        assert!(c.open_shared_frame(0, &ct).is_err());
        assert!(c.open_block(QTABLE_INDEX, &ct).is_err());
        for other in [
            c.seal_order_frame(b"x"),
            c.seal_reference_frame(b"x"),
            c.seal_shared_frame(0, b"x"),
            c.seal_block(0, b"x"),
        ] {
            assert!(c.open_quality_table(&other).is_err());
        }
        assert!(c.open_quality_table(&ct[..ct.len() - 1]).is_err());
    }

    #[test]
    fn the_metadata_is_nothing_else() {
        let c = shared_cipher();
        let ct = c.seal_metadata(b"names");
        assert_eq!(c.open_metadata(&ct).unwrap(), b"names");
        assert!(c.open_quality_table(&ct).is_err());
        assert!(c.open_order_frame(&ct).is_err());
        assert!(c.open_block(METADATA_INDEX, &ct).is_err());
        assert!(c.open_metadata(&c.seal_quality_table(b"x")).is_err());
        assert!(c.open_metadata(&c.seal_block(0, b"x")).is_err());
    }

    #[test]
    fn blocks_of_a_grouped_archive_open_only_in_one() {
        let plain = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]);
        let grouped = cipher_for(b"pw", [1; SALT_LEN], [2; NONCE_ID_LEN]).for_grouped_archive();
        for i in [0, 7] {
            let ct = grouped.seal_block(i, b"block");
            assert_eq!(grouped.open_block(i, &ct).unwrap(), b"block");
            assert!(grouped.open_block(i + 1, &ct).is_err());
            assert!(plain.open_block(i, &ct).is_err());
            assert!(
                grouped
                    .open_block(i, &plain.seal_block(i, b"block"))
                    .is_err()
            );
        }
    }

    #[test]
    fn spool_chunks_are_bound_to_their_place_and_file() {
        let (a, b) = (SpoolCipher::new().unwrap(), SpoolCipher::new().unwrap());
        let ct = a.seal_chunk(3, b"reads");
        assert_eq!(ct.len(), 5 + TAG_LEN);
        assert_eq!(a.open_chunk(3, &ct).unwrap(), b"reads");
        assert!(a.open_chunk(2, &ct).is_err());
        assert!(b.open_chunk(3, &ct).is_err());
    }

    #[test]
    fn no_two_uses_share_a_nonce() {
        let c = shared_cipher();
        // The ends of each range, which do not overlap.
        let frame = |n: u32| SREF_BASE + u64::from(n);
        let used = [
            0,
            SREF_BASE - 1,
            frame(0),
            frame(u32::MAX),
            METADATA_INDEX,
            QTABLE_INDEX,
            ORDER_INDEX,
            GREF_INDEX,
            FOOTER_INDEX,
        ];
        assert!(used.is_sorted_by(|a, b| a < b));
        let nonces: std::collections::HashSet<_> =
            used.iter().map(|&i| c.nonce_for(i).to_vec()).collect();
        assert_eq!(nonces.len(), used.len());
    }

    #[test]
    #[should_panic(expected = "reserved index")]
    fn a_block_cannot_take_the_index_of_a_frame() {
        let _ = shared_cipher().seal_block(SREF_BASE, b"");
    }

    #[test]
    fn random_bytes32_is_not_constant() {
        // Not a statistical test — just a sanity check that two draws differ,
        // which would fail if this were ever wired to a fixed buffer by mistake.
        let a = random_bytes32().unwrap();
        let b = random_bytes32().unwrap();
        assert_ne!(a, b);
    }

    proptest! {
        #[test]
        fn seal_open_round_trips_arbitrary_plaintext(
            index in 0..SREF_BASE,
            plaintext in proptest::collection::vec(any::<u8>(), 0..2048),
        ) {
            let cipher = shared_cipher();
            let ct = cipher.seal_block(index, &plaintext);
            prop_assert_eq!(cipher.open_block(index, &ct).unwrap(), plaintext);
        }

        #[test]
        fn tampering_any_ciphertext_byte_is_caught(
            plaintext in proptest::collection::vec(any::<u8>(), 1..256),
            flip_at in 0usize..256,
        ) {
            let cipher = shared_cipher();
            let mut ct = cipher.seal_block(0, &plaintext);
            let idx = flip_at % ct.len();
            ct[idx] ^= 0x01;
            prop_assert!(cipher.open_block(0, &ct).is_err());
        }
    }
}
