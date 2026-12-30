**Warning when a lossy table discards Q93.** `compress` now warns if the input holds
Q93 (`~`), a marker in PacBio HiFi data, and the quality table (`ont`, `bin8`, `bin4` or
`bin2`) folds it into a lower value. `--quality-bin hifi` keeps it.
