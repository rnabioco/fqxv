**Mate files get one archive name.** Without `-o`, the archive is named for what they share:
`s_1.fastq.gz s_2.fastq.gz` gives `s.fqxv`, not `s_1.fqxv`. Scripts that expect the
old name need updating or `-o`.
