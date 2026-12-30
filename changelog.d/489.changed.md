**Nanopore archives are another 0.4 to 2.4% smaller, and written twice as fast.** The k-mer
graph coder of #486 now codes a block on up to 32 threads, in lanes whose bytes do not depend
on the thread count. Where it is far ahead of the other codecs on the first reads, a file is
coded by it alone, in blocks of up to 1 GiB of bases, or one block for a file of up to
1.5 GiB. Its constants were tuned again as well. On three E. coli runs the sequence is 3 to 28%
smaller than in #486 (21.6 MB instead of 29.8 MB for 1.35 Gbase), compression takes 39 to 124 s
instead of 91 to 256 s on 16 threads, and decompression the same or up to 15% less.
`--level 9` archives are 1.1 to 1.6% smaller; at that level a 300 Mbase file decompresses
in 60% of the time, but the 1.35 Gbase file, now one block with one quality stream, takes
2.7 times as long. Such a block is held in memory whole: the 1.35 Gbase file takes 12 GB to
compress and 6.7 GB to decompress by default, on any number of threads.
