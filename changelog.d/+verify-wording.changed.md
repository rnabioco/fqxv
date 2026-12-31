**`verify` says when it did not check something.** A skipped check reads `skipped` in the table
and in `--tsv`, not `ok`, and `--json` marks it. A file that is not named `.fqxv` and is not an
archive, such as a FASTQ given by mistake, is `NOT CHECKED` rather than `CORRUPT`.
