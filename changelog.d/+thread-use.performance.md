**Short reads use more of the threads they are given.** Compressing and decompressing
with the shared reference no longer wait on one thread for long stretches. The input is
cut into blocks on one thread but parsed on the pool; joining, numbering and laying out
contigs is mostly parallel; most of a reference frame is decoded before its turn comes;
and no block's sequence, names or literal bases wait behind the quality of another. The
archives are the same bytes as before.
