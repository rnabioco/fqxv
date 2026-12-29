**Errors that name the file and say what to do** (#466). Input that is not FASTQ is reported with the file and the number
of the read, files with different numbers of reads with the one that ends first, and gzipped input that is cut short or damaged as such.
`compress` recognizes archives and zstd, bzip2 and xz files. For a damaged archive `decompress` suggests `--recover`, and for an
encrypted one it names `--password-file` and `FQXV_PASSWORD`. `--level` must be 1 to 9; other values used to be
taken as the nearest. A missing input, and `--no-gzip` or `--mate-style` without `--split`, are usage errors with exit
status 2. The library has new error variants for these: `InvalidFastq`, `Input`, `UnequalInputs` and
`PartialSpot`.
