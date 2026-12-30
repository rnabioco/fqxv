**Long reads with many quality levels take less memory, and use up to 32 threads**
(#304). The quality model now stores most of a context's counters only once the context
occurs, so the copies that parallel segments work on are much smaller, and the allowance
for them no longer holds back 17 to 32 threads. On a Nanopore run at 32 threads,
decompression peaks at 7.7 GB, where 0.9.0 took 16.7. Archives are byte for byte the same.
