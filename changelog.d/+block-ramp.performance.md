**Small short-read files compress and decode on more threads by default.** Quality decodes on one thread per block, and
a file of 4 million reads had two or three. Blocks now start at 67 Mbase and grow with the file. On 44 threads, 4 million
GAIIx reads decode in 3.5 s instead of 11.9 and compress in 7.7 s instead of 15.2, for an archive 0.14% larger; NovaSeq
reads take 0.09% more and MiSeq reads 0.5% less. `--level 9` and an explicit `--block-reads` keep the old sizes. The format
does not change.
