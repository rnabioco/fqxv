**Faster default compression with much less memory.** A thread waiting on one
block's streams could pick up a whole further block, holding finished blocks in
memory; a block's streams are now independent tasks. Gzip input inflates on its own
thread per file, BGZF input gets more inflate workers, and checksums use the CPU's
CRC-32C instruction. Archives are unchanged, byte for byte.
