# fqxv verify

Check the integrity of a `.fqxv` archive without decoding it or writing any
output. `verify` validates the CRC-32C checksums the container carries — the
whole-file checksum, the footer checksum, and every block frame — and reports
each check in a table.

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
| `--quick` | Faster, weaker check: validate each block's stored CRC via the footer index (parallel positioned reads) instead of the whole-file digest. |
| `--source` | Also decode the archive and compare the FASTQ with the hashes recorded for the source files. Costs a full `decompress`. See [below](#checking-against-the-source). |
| `--tsv` | Emit tab-separated per-check rows instead of the table (a batch prepends a `file` column). |
| `--json` | Emit a JSON object instead of the table (a batch emits an array of them). |
| `--threads <N>` | Worker threads (0 = all cores) for the parallelized CRC pass. |
| `--password-file <PATH>` | Passphrase for an [encrypted](#encryption) archive's footer-authentication check. Optional even for an encrypted archive — every other check still runs without it. `verify` never prompts interactively (see [Encryption](#encryption)). |

## Output and exit status

The default output is a table of per-check results followed by an overall
verdict line. It exits `0` when intact and **non-zero (`1`) otherwise** in
every output format, so it drops cleanly into scripts and CI. The verdict is one of:

| Verdict | `--json` | Meaning | Exit status |
| --- | --- | --- | --- |
| `OK` | `ok` | Every check passed. | `0` |
| `NOT CHECKED` | `not_checked` | No damage was found, but the passphrase is wrong, or `--source` needs one, or (in a batch) the file could not be opened. | `1` |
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

`--quick` runs only the per-block payload CRCs, so its table omits the
`whole-file CRC` row (see the note below on what it trades away).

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

- Without `--source`, `verify` never runs the codecs — the default check reads the archive once and
  recomputes the whole-file CRC-32C (parallelized across cores), which covers
  **every** byte: the header, the footer index, the inter-block framing, and
  every payload. Only when that CRC fails does it make a second pass to localize
  the damaged blocks.
- `--quick` instead checks only the per-block payload CRCs, reading blocks
  concurrently from their footer offsets. On a large multi-block archive this is
  typically a few times faster and still localizes any failure to specific
  blocks, but it is a **weaker** check: corruption confined to the header,
  footer, or framing bytes is not detected, and a single-block archive gains no
  parallelism. The globally-reordered layout has no per-block index, so both
  modes verify it by decoding into a sink (one `streams (decode)` check).
- In an archive that codes short reads against a shared reference, `verify` also checks
  the frames that hold it (`reference frames`), with and without `--quick`. It lists
  those that `decompress --recover` can repair apart from those that are lost, which
  cost the blocks that need them.
- To *recover data* from an archive that fails verification rather than just
  detect the damage, use [`decompress --recover`](decompress.md#recovering-a-corrupted-archive),
  which skips the corrupt blocks and decodes the rest.

## Checking against the source

`compress` [records](compress.md#source-files-and-metadata) a hash (XXH3-128) of the FASTQ in each input file.
`verify --source` decodes the archive and compares, which shows that it still
gives back the original data, without the original at hand:

```bash
fqxv verify sample.fqxv --source
```

The result is a `source fastq` row. It is `ok` with `skipped` and the reason where the archive was not meant to
give the same text: when no hashes were recorded, with lossy quality or discarded order, or when the
source had something fqxv does not keep, such as text after the `+`. An encrypted
archive needs `--password-file`.

## Encryption

Every check above works on an [encrypted](compress.md#encryption) archive with
no passphrase — CRC-32C covers whatever bytes are actually on disk, ciphertext
included, so it needs no key. Pass `--password-file` to additionally run a
`footer auth tag` check: it proves both that the passphrase is correct and
that no block was silently dropped from the archive's *tail* — something the
keyless CRC checks above cannot catch, since an attacker with file-write
access can always recompute them for a forged, shorter footer. Without
`--password-file` that one row is reported as `ok` with detail `skipped (no
passphrase supplied)`, not silently omitted:

```text
│ footer auth tag │ ok     │ skipped (no passphrase supplied) │
```

With the wrong passphrase that row is `not checked` and the verdict is `NOT CHECKED`,
unless another check found damage. If the passphrase opens the blocks but the footer does
not match it, the footer was tampered with, and the verdict is `CORRUPT`.

`verify` **never prompts interactively** for this, unlike `compress`/
`decompress` — a routine `fqxv verify archives/*.fqxv` batch run should never
block waiting on a TTY. Supply `--password-file` or set `FQXV_PASSWORD`
explicitly if you want the deeper check.
