**Smaller read names from Illumina flowcells.** Coordinates are coded as steps on the
flowcell's grid of wells, and sample indexes that recur are stored once. On NovaSeq names
this takes about 40% off the name stream. A block is coded this way only if that makes it
smaller. That goes for `--fast` and `--level` too. Archives that use it, which are those of
most Illumina runs, need this release or later: earlier ones refuse them and ask for an upgrade.
Names from the SRA or MGI stay readable. Set `Params::compact_names` to `Some(false)` to keep names in the older form.
