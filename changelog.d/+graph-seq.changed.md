**Nanopore archives are 2 to 6% smaller, and slower to decompress.** By default and at `--level 9`,
Nanopore sequence is coded with a k-mer graph of all earlier reads, which takes 25 to 40% off it.
Decompressing a default archive takes 1.8 to 3.5 times as long (57 s against 17 s for a 0.6 GB
run on 16 threads). `--fast` is unchanged. fqxv 0.10 cannot read these archives and asks for
an upgrade; those of older releases are read as before.
