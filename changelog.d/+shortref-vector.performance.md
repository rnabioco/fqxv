**Less CPU time for the short-read default mode.** Rescuing and splitting reads and checking
overlaps now compile to vector instructions. Compressing uses 31% less CPU time on a GAIIx run
and 21% less on a NovaSeq run. With 4 to 8 threads the GAIIx run finishes 13 to 23% sooner;
the NovaSeq run takes as long as before. Archives are unchanged, byte for byte.
