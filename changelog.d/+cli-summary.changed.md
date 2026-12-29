**A summary that says what the archive holds** (#466). `compress` now names the platform and
whether the archive is lossless, and points out whatever differs from the default: a platform that was given or could
not be told, rounded quality, discarded order or names, encryption. The block count moved to `-v`, together with the
shared reference, read grouping, quality table and threads. `decompress` adds a note if its output
differs from the original reads.
