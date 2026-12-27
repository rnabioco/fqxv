**Get the original `.gz` back.** `compress` now records how each gzipped input was compressed, and `fqxv
decompress --original DIR` writes the source files again under their own names, byte for byte. It recognises the
output of zlib, GNU gzip and pigz at any level from the file's first megabyte (85 of 98 original
uploads to the SRA); libdeflate, ISA-L and zlib-ng are not recognised. The MD5 is checked before anything is written.
`fqxv info` shows the strategy as `unproven` until `compress --prove-gzip` has compressed the whole input
again and compared it. With `--rm-source`, `--prove-gzip` keeps the inputs if one of them could not be rebuilt.
