**`--threads` defaults to all available cores** (#320), as its help implied, instead of
16. On a machine with more than 16 cores this is faster and takes more memory; pass
`--threads 16` for the old behaviour. Archives do not depend on the number of threads.
