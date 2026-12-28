**Archives record where they came from.** `compress` stores each input file's name (without
its folder), the size and XXH3-128 hash of its FASTQ and, if it is gzipped, the size and MD5 of the file. `--metadata FILE` adds a JSON document
of your own, stored compressed. `fqxv info` shows all of it, as does `fqxv.read_metadata()`
in Python, and `verify --source` decodes an archive and compares it with the recorded hashes. Because the
name is stored, the same reads from a renamed file give a slightly different archive; `--source-info
checksums` leaves names out, and `--source-info none` records nothing. In an encrypted archive the record is
encrypted. It does not keep an older release from reading an archive.
