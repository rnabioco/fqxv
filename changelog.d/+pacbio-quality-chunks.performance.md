**PacBio archives decompress faster by default** (PR). The default now codes PacBio
quality in segments that decode in parallel, as `--fast` and Nanopore already did.
Archives are slightly larger (+0.03% on a Revio set); `--level 9` keeps the old,
smaller layout. Releases from 0.9.0 read the new archives, and older ones ask for an
upgrade, as they do for every long-read archive 0.9.0 writes.
