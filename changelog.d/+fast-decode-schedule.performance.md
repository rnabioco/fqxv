**Faster decompression of archives coded block by block**, such as those written
with `--fast` or `--level`. The thread that takes up a block now decodes its
sequence itself, so a finished block is no longer held back behind another one.
About 10% less wall time at 8 and 16 threads on two short-read sets; no change to
the archive or the output.
