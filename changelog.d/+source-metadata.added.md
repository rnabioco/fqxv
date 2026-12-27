**Archives record where they came from.** `compress` stores each input file's name (without
its folder), its size and MD5, and the size and MD5 of the FASTQ in it. `--metadata FILE` adds a JSON document
of your own, stored compressed. `fqxv info` shows all of it, as does `fqxv.read_metadata()`
in Python, and `verify --source` decodes an archive and compares it with the recorded MD5s. Because the
name is stored, the same reads from a renamed file give a slightly different archive; `--source-info
checksums` leaves names out, and `--source-info none` records nothing. In an encrypted archive the record is
encrypted. Older releases that can read an archive otherwise ignore it.
