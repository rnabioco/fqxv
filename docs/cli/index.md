# CLI Reference

The `fqxv` binary has four subcommands:

| Command | Purpose |
| --- | --- |
| [`compress`](compress.md) | Compress one or more FASTQ files to a `.fqxv` archive |
| [`decompress`](decompress.md) | Restore FASTQ — to files, split mates, or stdout |
| [`verify`](verify.md) | Validate a container's CRC-32C checksums without decompressing |
| [`info`](info.md) | Print container metadata and per-stream sizes |

`verify` and `info` also take several archives, or a directory scanned
recursively for `*.fqxv`, and report one entry per archive.

![fqxv -h](../images/help.gif)

## Global options

| Option | Description |
| --- | --- |
| `--threads <N>` | Worker threads. Default: 0, meaning all available cores; a larger number than that is capped to it. Compression holds a block or more per thread, so more threads take more memory. |
| `-v, --verbose` | Increase log verbosity, repeatable (`-v` info, `-vv` debug, `-vvv` trace with targets, thread ids, and span timing); overridden by `RUST_LOG`. Logs go to stderr, so piped FASTQ stays clean. They start with `warning:` or `info:`, and are colored only on a terminal, and not if `NO_COLOR` is set. |
| `-q, --quiet` | Silence all output except errors: no progress indicator, summary or warnings, including the warning that `--order shuffle` discards data. |
| `-h, --help` | Print help (`-h` for the summary, `--help` for the long form). |
| `-V, --version` | Print version. A build that is not a clean release tag also reports its git description (`0.8.0 (v0.8.0-5-gb2c6fee)`). |

## Exit status

| Status | Meaning |
| --- | --- |
| `0` | Success. |
| `1` | An error, a failed check, or an input of a batch that could not be read. |
| `2` | Wrong usage. |
| `130` | Ended by Ctrl-C, `SIGTERM` or `SIGHUP`. Unfinished output files are removed. |
| `141` | Whatever read stdout stopped before the end, as `head` does. Nothing is printed about it. |

`compress` and `decompress` fan blocks out across threads with `rayon`; the
output is byte-identical regardless of thread count.
