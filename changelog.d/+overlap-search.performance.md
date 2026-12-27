**Faster overlap search on long reads.** The minimizer index is looked up from a table of
hash prefixes, anchors are grouped without a full sort, and chaining stops as soon as no
earlier anchor can win. With 16 threads, `--fast` compression takes 7 to 24% less time on
three PacBio HiFi runs and 17% less on an ONT run. Archives are unchanged, byte for byte.
