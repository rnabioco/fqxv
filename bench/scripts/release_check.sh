#!/usr/bin/env bash
# End-to-end speed, size and memory check, to run before a release.
#
# Compresses and decompresses one fixed dataset per platform, in the default mode
# and with --fast, and compares the result with the previous run. The Criterion
# benches time single codecs; this is what notices when a whole run gets slower,
# larger or hungrier.
#
# Each input spans several blocks, because grouping long reads and sharing a
# reference between blocks only happen then. For every cell it records wall time and
# peak memory of both directions and the archive size, and compares the
# decompressed reads with the input, in order and byte for byte (except the text
# after `+`, which fqxv drops by design).
#
# Run it through Slurm, which also builds the binary: slurm/release_check.sbatch.
#
#   release_check.sh                     run, then compare with the previous run
#   release_check.sh compare OLD NEW     compare two result files
#
# Env knobs:
#   FQXV_DATA_DIR      staged FASTQ           (default $SCRATCH/fqxv/data)
#   FQXV_RESULTS_DIR   results go to its release_check/ (default $SCRATCH/fqxv/results)
#   FQXV_BIN           fqxv binary            (default <repo>/target/release/fqxv)
#   FQXV_THREADS       threads                (default: the CPUs available)
#   FQXV_REPS          timed runs of each command; the fastest counts (default 1)
#   FQXV_CHECK_ONLY    platforms to run, e.g. "hifi ont" (default: all)
#   FQXV_PREV          result file to compare with (default: the newest other one)
#
# Exits non-zero if an input is missing or a cell fails or does not round-trip.
# Slower or larger only shows in the table: whether it matters is for a person.
set -euo pipefail

# platform, accession (all in panels/datasets.tsv, so fetch.sh stages them), files
PANEL="\
illumina SRR453566   SRR453566_1.fastq SRR453566_2.fastq
hifi     SRR36938642 SRR36938642.fastq
ont      DRR205413   DRR205413.fastq
mgi      SRR11412616 SRR11412616.fastq"

compare() {  # OLD NEW
  awk -F'\t' '
    function pct(old, new) { return old > 0 ? sprintf("%+.1f%%", 100 * (new - old) / old) : "-" }
    function cell(old, new) { return new " (" (old == "" ? "new" : pct(old, new)) ")" }
    FNR == 1 { file++ }
    /^# / {
      split(substr($0, 3), kv, ": ")
      meta[file, kv[1]] = substr($0, length(kv[1]) + 5)
      next
    }
    $1 == "platform" { next }
    file == 1 { for (i = 4; i <= 8; i++) was[$1, $2, $3, i] = $i; next }
    !header++ {
      printf "old: %s\nnew: %s\n", meta[1, "commit"], meta[2, "commit"]
      if (meta[1, "cpu"] != meta[2, "cpu"] || meta[1, "threads"] != meta[2, "threads"])
        printf "WARNING: times do not compare: %s x%s, then %s x%s\n", \
          meta[1, "cpu"], meta[1, "threads"], meta[2, "cpu"], meta[2, "threads"]
      print ""
      printf "%-9s %-8s %-18s %-18s %-18s %-18s %-22s %s\n", "platform", "mode", \
        "compress s", "compress MB", "decompress s", "decompress MB", "archive bytes", "round trip"
    }
    {
      printf "%-9s %-8s %-18s %-18s %-18s %-18s %-22s %s\n", $1, $3, \
        cell(was[$1, $2, $3, 4], $4), cell(was[$1, $2, $3, 5], $5), \
        cell(was[$1, $2, $3, 6], $6), cell(was[$1, $2, $3, 7], $7), \
        cell(was[$1, $2, $3, 8], $8), $11
    }' "$1" "$2"
}

if [[ "${1:-}" == compare ]]; then
  [[ $# -eq 3 ]] || { echo "usage: release_check.sh compare OLD.tsv NEW.tsv" >&2; exit 2; }
  compare "$2" "$3"
  exit
fi

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DATA_DIR="${FQXV_DATA_DIR:-${SCRATCH:-$HOME/scratch}/fqxv/data}"
OUT_DIR="${FQXV_RESULTS_DIR:-${SCRATCH:-$HOME/scratch}/fqxv/results}/release_check"
FQXV_BIN="${FQXV_BIN:-${CARGO_TARGET_DIR:-$ROOT/target}/release/fqxv}"
THREADS="${FQXV_THREADS:-$(nproc)}"
REPS="${FQXV_REPS:-1}"
ONLY="${FQXV_CHECK_ONLY:-}"

[[ -x "$FQXV_BIN" ]] || { echo "error: no fqxv binary at $FQXV_BIN" >&2; exit 1; }
[[ -x /usr/bin/time ]] || { echo "error: needs GNU time at /usr/bin/time" >&2; exit 1; }

# Find every input before spending an hour on the first.
missing=0
while read -r platform acc files; do
  [[ -z "$ONLY" || " $ONLY " == *" $platform "* ]] || continue
  for f in $files; do
    [[ -f "$DATA_DIR/$f" ]] || { echo "missing: $DATA_DIR/$f (scripts/fetch.sh $acc)" >&2; missing=1; }
  done
done <<<"$PANEL"
[[ $missing == 0 ]] || exit 1

mkdir -p "$OUT_DIR"
PREV="${FQXV_PREV:-$(ls -t "$OUT_DIR"/*.tsv 2>/dev/null | head -n1 || true)}"

# Archives and output go to local disk: on a shared filesystem they would be timed too.
WORK="$(mktemp -d "${TMPDIR:-/tmp}/fqxv-release-check.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
export TMPDIR="$WORK"

commit="$(git -C "$ROOT" describe --always --tags --dirty 2>/dev/null || echo unknown)"
TSV="$OUT_DIR/$(date +%Y%m%d-%H%M%S)-$commit.tsv"
{
  echo "# commit: $commit"
  echo "# version: $("$FQXV_BIN" --version)"
  echo "# node: $(hostname -s)"
  echo "# cpu: $(sed -n 's/^model name[^:]*: //p' /proc/cpuinfo | head -n1)"
  echo "# threads: $THREADS"
  echo "# reps: $REPS"
  printf 'platform\tdataset\tmode\tcompress_s\tcompress_mb\tdecompress_s\tdecompress_mb\tarchive_bytes\tblocks\tdetected\tround_trip\n'
} >"$WORK/results.tsv"

# Run a command REPS times. Sets `secs` to the fastest and `mb` to the highest peak memory.
timed() {
  local i s kb
  secs="" mb=0
  for ((i = 0; i < REPS; i++)); do
    /usr/bin/time -o "$WORK/time" -f '%e %M' "$@" || return 1
    read -r s kb <"$WORK/time"
    secs="$(awk -v a="${secs:-$s}" -v b="$s" 'BEGIN { print (b < a ? b : a) }')"
    mb="$(awk -v a="$mb" -v b="$kb" 'BEGIN { b = int(b / 1024 + 0.5); print (b > a ? b : a) }')"
  done
}

# Whether decompressed file $2 holds the reads of input $1.
same_reads() { cmp -s <(sed '3~4s/.*/+/' "$1") "$2"; }

failed=0
while read -r platform acc files; do
  [[ -z "$ONLY" || " $ONLY " == *" $platform "* ]] || continue
  inputs=()
  for f in $files; do inputs+=("$DATA_DIR/$f"); done
  for mode in default fast; do
    echo "==> $platform $acc $mode ($(date +%T))"
    flags=()
    [[ $mode == fast ]] && flags=(--fast)
    archive="$WORK/a.fqxv"
    cat "${inputs[@]}" >/dev/null   # so that the first cell is not the only one to read from disk

    c_s=- c_mb=- d_s=- d_mb=- bytes=0 blocks=- detected=- rt=no
    if timed "$FQXV_BIN" compress -q -f --threads "$THREADS" "${flags[@]}" -o "$archive" "${inputs[@]}"; then
      c_s=$secs c_mb=$mb
      bytes="$(stat -c %s "$archive")"
      read -r blocks detected < <("$FQXV_BIN" info --tsv "$archive" | awk -F'\t' 'NR == 2 { print $3, $11 }')
      [[ $blocks -gt 1 ]] || echo "    note: only one block"
      if [[ ${#inputs[@]} -gt 1 ]]; then
        outputs=("$WORK/o_1.fastq" "$WORK/o_2.fastq")
        out_flags=(--split "$WORK/o" --mate-style num --no-gzip)
      else
        outputs=("$WORK/o.fastq")
        out_flags=(-o "$WORK/o.fastq")
      fi
      if timed "$FQXV_BIN" decompress -q -f --threads "$THREADS" "${out_flags[@]}" "$archive"; then
        d_s=$secs d_mb=$mb rt=yes
        for i in "${!inputs[@]}"; do
          same_reads "${inputs[$i]}" "${outputs[$i]}" || rt=no
        done
      fi
      rm -f "$archive" "${outputs[@]}"
    fi
    [[ $rt == yes ]] || { echo "    FAILED: $platform $mode" >&2; failed=1; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$platform" "$acc" "$mode" \
      "$c_s" "$c_mb" "$d_s" "$d_mb" "$bytes" "$blocks" "$detected" "$rt" | tee -a "$WORK/results.tsv"
  done
done <<<"$PANEL"

mv "$WORK/results.tsv" "$TSV"
echo
echo "results: $TSV"
if [[ -n "$PREV" ]]; then
  echo "against: $PREV"
  compare "$PREV" "$TSV"
else
  echo "no previous run to compare with"
  compare /dev/null "$TSV"
fi
exit $failed
