**The Linux release binaries are faster on many threads.** The static musl builds of the
`fqxv` command now use mimalloc, because musl's allocator takes one lock for all threads. At
32 threads, compressing PacBio Revio HiFi reads at the default level took 105 s instead of
289 s, and paired Illumina reads 30 s instead of 47 s. They can also use more memory, most
on decompression: up to 10 GB instead of 4 GB on the HiFi reads at 8 threads. Archives are
byte-identical. glibc, macOS and Windows builds, the library and the Python package are
unchanged.
