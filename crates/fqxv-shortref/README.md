# fqxv-shortref

Shared-reference coding of short-read sequence. A reference is assembled from the
reads as they come, and each read is coded as a position on it plus its differences.
Reads stay in file order, and slices of them code and decode in parallel.

The design and the measurements behind it are in
[`docs/design/shared-reference.md`](../../docs/design/shared-reference.md). The `fqxv`
command uses it for short reads by default; the `fqxv` library when
`Params::shared_reference` is set.

Part of the [`fqxv`](https://github.com/rnabioco/fqxv) FASTQ-archiver workspace.

```bash
cargo run --release -p fqxv-shortref --example shortref
```

License: MIT OR Apache-2.0.
