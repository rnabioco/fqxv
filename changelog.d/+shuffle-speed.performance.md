**`--order shuffle` is much faster on short reads.** With 44 threads, 4 million NovaSeq
reads take 11 s instead of 30 and 4 million RNA-seq reads 8 s instead of 27; with 4 threads
the NovaSeq reads take 29 s instead of 42. The check that the shared reference pays stops as
soon as the answer is certain and runs beside the assembly, and reading, packing, sorting and
coding of the first chunk use more threads. Reads too short for the shared reference (miRNA)
take about a third less time. Archives are byte-identical to before. Peak memory
is up to a fifth higher on some files and lower on others, and a small file can need about
2 GB where it took 0.9.
