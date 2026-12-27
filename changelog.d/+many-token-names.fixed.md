**Names of more than 64 parts can be read back.** A name is split where digits and other
characters meet. If a block's names averaged more than 64 such parts, as long Nanopore
headers can, the archive was written but its names could not be decoded, and `decompress`
failed with `op run too long`. The archives themselves are intact, and this release
reads them.
