**Faster `--max` and `--order any` compression of short reads.** Archives are
byte-identical. Paired inputs are parsed on one thread per file, the reference
frame is coded while the blocks are, and the reference assembly and overlap-merge
use flatter data structures. With 32 threads, a 3.1 GB paired bacterial genome
went from 33 to 22 s and a 1.5 GB RNA-seq pair from 31 to 20 s, with 0.7 and
2.3 GB less peak memory.
