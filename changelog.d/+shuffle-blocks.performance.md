**`--order shuffle` archives of small files decode on more threads.** Since #384 a file of
4 million reads held only two or three blocks, and quality decodes on one thread per block. It
is now cut into up to six, of at least 67 Mbase each: on 44 threads, 4 million GAIIx reads
decode in 3.4 s instead of 11.5 and compress in 27 s instead of 36, for an archive 0.14% larger. NovaSeq
and MiSeq files grew by 0.05% and 0.40%. Files of six blocks or more do not change, nor does the format. An
explicit `--block-reads` is still followed exactly, and a large one gives the smallest archive.
