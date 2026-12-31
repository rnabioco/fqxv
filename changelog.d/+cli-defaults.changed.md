**Files that are not mates are refused.** `compress` now stops when the first reads of the
files given together have different names, as when one glob matches two samples.
`--allow-mismatched-names` compresses them anyway.

**`decompress` needs no destination.** Without `-o`, `--split` or `-Z` it writes to the
current directory under the archive's name: `s.fqxv` gives `s_1.fastq.gz` and
`s_2.fastq.gz`, or `s.fastq.gz` for single-end reads.
