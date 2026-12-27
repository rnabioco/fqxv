//! A DEFLATE encoder whose output is that of zlib, GNU gzip or pigz, byte for byte.
//!
//! Any DEFLATE encoder gives text back. This one is for getting a `.gz` file back: given
//! the text and which program compressed it at which level, it writes the same bytes.
//!
//! - [`Encoder`] compresses one deflate stream.
//! - [`Strategy::guess`] finds out from the start of a file how it was compressed.
//! - [`GzipReader`] or [`BgzfMembers`] and a [`LayoutBuilder`] follow a file as it is
//!   read, and give a [`Recipe`] with everything else there is to know.
//! - [`Rebuilder`] turns the text into the file again.
//!
//! Only the output tells whether a file can be rebuilt: compare it, or its checksum.
//!
//! The format is RFC 1951 and RFC 1952. The choices an encoder makes within it are those
//! of zlib by Jean-loup Gailly and Mark Adler; see `THIRD-PARTY-NOTICES.md`.

mod bits;
mod encoder;
mod gzip;
mod huffman;
mod rebuild;
mod recipe;
mod strategy;

pub use encoder::{Blocks, Encoder, End};
pub use gzip::{BgzfMembers, GzipReader, Member};
pub use rebuild::Rebuilder;
pub use recipe::{LayoutBuilder, Recipe};
pub use strategy::{Guess, Program, Strategy};
