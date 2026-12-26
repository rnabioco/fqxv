**Warnings about options that do nothing or give something up** (#320). `compress` warns
when `--keep-order`, `--no-rescue` or `--block-reads` has no effect, when `--order
shuffle` discards read order and names, and when reordering holds a large input in
memory, with the least that takes. `--quiet` silences them.
