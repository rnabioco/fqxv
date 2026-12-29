**Illumina reads named `/3` or `/4`** (#439). A file whose read names all end in `/3`
or `/4`, such as an index read of a four-file run, was recorded with an unknown platform,
while the same names ending in `/1` or `/2` were recorded as Illumina. All four suffixes
are now recognised. For short reads only the platform tag and the header checksum change.
Reads longer than 500 bases with such names are now coded as Illumina, as `/1` and `/2`
already were, instead of having their platform guessed from their qualities.
