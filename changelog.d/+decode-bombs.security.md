**Damaged or crafted input no longer drives huge allocations.** A few bytes of a
long-read sequence block could ask for hundreds of gigabytes, and a quality stream
could declare up to 16 GiB. Both are now refused against what the block can hold.
Quality streams whose symbol alphabet is out of order are rejected as damaged.
