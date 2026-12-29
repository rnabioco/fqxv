**Faster decompression of short reads.** The line count behind the progress display
uses `memchr`, and the AVX2 quality decoders also use BMI1, BMI2, LZCNT and POPCNT
where the CPU has them. At 16 threads on one Xeon node, decompression took 8 to 11%
less wall time on NovaSeq, 14 to 18% less on HiSeq and 3% less on Nanopore. Archives
and output are unchanged.
