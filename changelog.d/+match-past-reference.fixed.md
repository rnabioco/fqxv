**A crafted long-read archive no longer aborts `decompress`.** A read coded against a
reference could copy from beyond the reference's end, which stopped the program with
`range start index out of range`. Such an archive is now refused as corrupt. Files damaged
by accident were not affected, because their checksums fail first.
