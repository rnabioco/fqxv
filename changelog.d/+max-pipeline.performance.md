**The new default overlaps more of its work on short reads.** The trial without the shared
reference runs in the background while the first chunk is gathered and encoded, and
each later chunk is finished and written while the next is encoded. Archives are
unchanged, byte for byte.
