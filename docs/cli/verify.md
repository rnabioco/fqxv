# fqxv verify

Check a `.fqxv` archive for damage without decompressing it. `verify` checks the checksums
in the archive and reports each check in a table.

## Usage

```bash
fqxv verify [--quick] [--tsv | --json] <INPUTS>...
```

Give several files, or a directory (scanned recursively for `*.fqxv`), to verify
a batch; the exit status is non-zero if *any* archive is corrupt or could not be checked.

## Arguments

| Argument | Description |
| --- | --- |
| `<INPUTS>...` | Input `.fqxv` file(s), or a directory scanned for `*.fqxv`. |

## Options

| Option | Description |
| --- | --- |
| `--quick` | Faster, weaker check: check only the checksum of each block, not that of the whole file. |
| `--source` | Also decode the archive and compare the FASTQ with the hashes recorded for the source files. Costs a full `decompress`. See [below](#checking-against-the-source). |
| `--tsv` | Emit tab-separated per-check rows instead of the table (a batch prepends a `file` column). |
| `--json` | Emit a JSON object instead of the table (a batch emits an array of them). |
| `--threads <N>` | Worker threads (0 = all cores). |
| `--password-file <PATH>` | Passphrase for the end-of-archive check of an [encrypted](#encryption) archive. Optional, since every other check runs without it. `verify` never prompts interactively (see [Encryption](#encryption)). |

## Output and exit status

The default output is a table of per-check results followed by an overall
verdict line. It exits `0` when intact and **non-zero (`1`) otherwise** in
every output format, so it drops cleanly into scripts and CI. The verdict is one of:

| Verdict | `--json` | Meaning | Exit status |
| --- | --- | --- | --- |
| `OK` | `ok` | Every check passed. | `0` |
| `NOT CHECKED` | `not_checked` | No damage was found, but the passphrase is wrong, or `--source` needs one, or (in a batch) the file could not be opened, or it is neither named `.fqxv` nor an archive. | `1` |
| `CORRUPT` | `corrupt` | A check failed. | `1` |

```text
sample.fqxv
╭─────────────────┬────────┬───────────────────────────╮
│ check           │ result │ detail                    │
├─────────────────┼────────┼───────────────────────────┤
│ header          │ ok     │ format v1.0, plain layout │
│ footer          │ ok     │ 20 blocks, 100000 reads   │
│ source metadata │ ok     │                           │
│ block CRCs      │ ok     │ 20/20 intact              │
│ whole-file CRC  │ ok     │                           │
╰─────────────────┴────────┴───────────────────────────╯
sample.fqxv: OK
```

When a check fails, its row shows `FAIL` and the reason. A whole-file CRC failure
triggers a block-by-block scan that names the damaged blocks:

```text
│ block CRCs      │ FAIL   │ 18/20 intact; failed: 6, 9 │
│ whole-file CRC  │ FAIL   │ digest mismatch            │
...
sample.fqxv: CORRUPT
```

`--quick` checks only the blocks, so its table has no `whole-file CRC` row.

### Machine-readable output

`--tsv` emits a header line plus one row per check (`result` is `ok`/`fail`; a check that
the passphrase stopped is a `fail` too, and `detail` says so):

```bash
fqxv verify sample.fqxv --tsv
```

```text
check	result	detail
header	ok	format v1.0, plain layout
footer	ok	20 blocks, 100000 reads
source metadata	ok	
block CRCs	ok	20/20 intact
whole-file CRC	ok	
```

`--json` emits an object with the overall `passed` and `verdict`, the per-check array,
and any `failed_blocks` (`--tsv` and `--json` are mutually exclusive):

```json
{
  "file": "sample.fqxv",
  "passed": true,
  "verdict": "ok",
  "checks": [
    { "name": "header", "ok": true, "detail": "format v1.0, plain layout" },
    { "name": "footer", "ok": true, "detail": "20 blocks, 100000 reads" },
    { "name": "source metadata", "ok": true, "detail": "" },
    { "name": "block CRCs", "ok": true, "detail": "20/20 intact" },
    { "name": "whole-file CRC", "ok": true, "detail": "" }
  ]
}
```

## Examples

```bash
# full integrity check (recomputes the whole-file CRC)
fqxv verify sample.fqxv

# faster, weaker: per-block CRCs only
fqxv verify sample.fqxv --quick

# gate a pipeline on integrity (only decompress if the archive is sound)
fqxv verify sample.fqxv >/dev/null && fqxv decompress sample.fqxv -o sample.fastq

# verify every archive under a directory in one run (non-zero if any fails)
fqxv verify archives/

# ...as rows keyed by file, for a script
fqxv verify archives/ --tsv | awk -F'\t' '$3=="fail"'
```

## Notes

- The default check covers every byte of the archive. If it fails, `verify` goes on to name
  the damaged blocks.
- `--quick` is typically a few times faster on an archive with many blocks, but it is a
  **weaker** check: it misses damage outside the blocks.
- Archives made with the deprecated `--order any --no-rescue`, and reordered ones from older releases, are
  checked by decompressing them (one `streams (decode)` check).
- Archives of short reads made by default also get a `reference frames` check, for the data
  that their blocks share. It says which damage `decompress --recover` can repair.
- To *recover data* from an archive that fails verification rather than just
  detect the damage, use [`decompress --recover`](decompress.md#recovering-a-corrupted-archive),
  which skips the corrupt blocks and decodes the rest.

## Checking against the source

`compress` [records](compress.md#source-files-and-metadata) a hash (XXH3-128) of the FASTQ of each input file.
`verify --source` decodes the archive and compares, which shows that it still
gives back the original data, without the original at hand:

```bash
fqxv verify sample.fqxv --source
```

The result is a `source fastq` row. It reads `skipped`, with the reason, where the archive was not meant to
give the same text: when no hashes were recorded, with lossy quality or discarded order, or when the
source had something fqxv does not keep, such as text after the `+`. An encrypted
archive needs `--password-file`. A skipped check does not change the verdict or the exit status;
`--json` marks it with `"skipped": true`.

`--source` is a switch and takes no file names.

## Encryption

Every check above works on an [encrypted](compress.md#encryption) archive without the
passphrase. With `--password-file`, `verify` also runs a `footer auth tag` check, which shows
that the passphrase is right and that no blocks were removed from the end of the archive. The
other checks cannot show that, because someone who can write to the file can recompute them.
Without a passphrase the row reads `skipped`:

```text
│ footer auth tag │ skipped │ skipped (no passphrase supplied) │
```

With the wrong passphrase that row is `not checked` and the verdict is `NOT CHECKED`, unless
another check found damage. If the passphrase opens the blocks but the footer does not match
them, the archive was tampered with, and the verdict is `CORRUPT`.

`verify` never prompts for a passphrase, so a batch run does not stop to wait. Use
`--password-file` or `FQXV_PASSWORD`.
