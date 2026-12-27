**Faster alignment of long reads.** Banded alignment now computes 64 cells at a time in
ordinary integer registers, on any CPU, and wavefront alignment compares eight bases at a
time. With 16 threads, on top of the faster overlap search, compressing an ONT run takes 55 s
instead of 134 s, or 19 s instead of 30 s with `--fast`; `--fast` on three PacBio HiFi runs
takes 11 to 56% less time. Archives are unchanged, byte for byte.
