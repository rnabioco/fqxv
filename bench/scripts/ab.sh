#!/usr/bin/env bash
# A/B of two fqxv binaries on one FASTQ (plain or gzip): size, time, memory, round trip.
# Submits itself with srun, so run it directly:
#
#   bench/scripts/ab.sh OLD NEW FILE [compress flags, e.g. --fast]
#
# Both binaries and the file must be on a filesystem the compute node sees (not /tmp);
# they are copied to the node's own disk before anything is timed. Round trip is not
# checked with flags that change the reads (--quality-bin, --lossy-quality, --order).
#
# Env: FQXV_REPS (default 1; the fastest counts, sides alternate), FQXV_SRUN_OPTS
#      (default "-p <partition> -c 16 --mem 64G -t 1:00:00"; for an allocation you
#      already hold: "--overlap --jobid=N -c 16"), FQXV_THREADS (default: the job's CPUs).
set -euo pipefail

usage() { sed -n '2,/^set /{/^#/s/^# \{0,1\}//p}' "$0" >&2; exit 2; }
[[ $# -ge 3 ]] || usage
old="$1" new="$2" file="$3"
shift 3
for b in "$old" "$new"; do [[ -f "$b" && -x "$b" ]] || { echo "not an executable: $b" >&2; exit 2; }; done
[[ -s "$file" ]] || { echo "no such file, or empty: $file" >&2; exit 2; }
old="$(realpath "$old")" new="$(realpath "$new")" file="$(realpath "$file")"

if [[ -z "${FQXV_AB_INNER:-}" ]]; then
  HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  # shellcheck source=./cluster.sh
  . "$HERE/cluster.sh"
  for p in "$old" "$new" "$file"; do
    [[ "$p" != /tmp/* ]] || { echo "$p is on this node's /tmp; put it on scratch" >&2; exit 2; }
  done
  read -r -a opts <<<"${FQXV_SRUN_OPTS:--p $FQXV_PARTITION -c 16 --mem 64G -t 1:00:00}"
  FQXV_AB_INNER=1 exec srun "${opts[@]}" -n1 -J fqxv-ab --comment fqxv-ab \
    bash "$HERE/ab.sh" "$old" "$new" "$file" "$@"
fi

threads="${FQXV_THREADS:-${SLURM_CPUS_PER_TASK:-$(nproc)}}"
reps="${FQXV_REPS:-1}"
d="$(mktemp -d /tmp/fqxv-ab.XXXXXX)"
trap 'rm -rf "$d"' EXIT
export TMPDIR="$d"
cp "$old" "$d/old"
cp "$new" "$d/new"
in="$d/in.fastq"
[[ "$file" != *.gz ]] || in="$d/in.fastq.gz"
cp "$file" "$in"
! cmp -s "$d/old" "$d/new" ||
  echo "WARNING: the two binaries are identical; was the new one rebuilt?" >&2

check=1
for a in "$@"; do
  case "$a" in --quality-bin* | --lossy-quality* | --max-lossy* | --renumber | --order*) check=0 ;; esac
done

declare -A best_c best_d rss_c rss_d bytes rt
# Run a command, then set `secs` and `mb` from it.
timed() {
  /usr/bin/time -o "$d/time" -f '%e %M' "$@" || return 1
  read -r secs mb < "$d/time"
  mb=$((mb / 1024))
}
faster() { awk -v a="${1:-$2}" -v b="$2" 'BEGIN { print (b < a ? b : a) }'; }

failed=0
for ((r = 1; r <= reps; r++)); do
  for side in old new; do
    timed "$d/$side" compress "$in" -o "$d/a.fqxv" -f -q --threads "$threads" "$@" ||
      { echo "$side: compress failed" >&2; exit 1; }
    best_c[$side]="$(faster "${best_c[$side]:-}" "$secs")"
    (( mb <= ${rss_c[$side]:-0} )) || rss_c[$side]=$mb
    bytes[$side]="$(stat -c %s "$d/a.fqxv")"
    timed "$d/$side" decompress "$d/a.fqxv" -o "$d/out.fastq" -f -q --threads "$threads" ||
      { echo "$side: decompress failed" >&2; exit 1; }
    best_d[$side]="$(faster "${best_d[$side]:-}" "$secs")"
    (( mb <= ${rss_d[$side]:-0} )) || rss_d[$side]=$mb
    rt[$side]="n/a"
    if (( check )); then
      if cmp -s <(zcat -f "$in" | sed '3~4s/.*/+/') "$d/out.fastq"; then rt[$side]=ok
      else rt[$side]=FAILED failed=1; fi
    fi
    rm -f "$d/a.fqxv" "$d/out.fastq"
  done
done

echo "file: $file ($(stat -c %s "$file") bytes)"
echo "flags: ${*:-none}; threads: $threads; reps: $reps; node: $(hostname -s)"
for side in old new; do
  path="$old"
  [[ $side == old ]] || path="$new"
  echo "$side: $path ($("$d/$side" --version))"
done
printf '\n%-18s %14s %14s %9s\n' "" old new change
row() {  # label old new
  printf '%-18s %14s %14s %9s\n' "$1" "$2" "$3" \
    "$(awk -v a="$2" -v b="$3" 'BEGIN { if (a > 0) printf "%+.2f%%", 100 * (b - a) / a; else print "-" }')"
}
row "archive bytes" "${bytes[old]}" "${bytes[new]}"
row "compress s" "${best_c[old]}" "${best_c[new]}"
row "compress MB" "${rss_c[old]}" "${rss_c[new]}"
row "decompress s" "${best_d[old]}" "${best_d[new]}"
row "decompress MB" "${rss_d[old]}" "${rss_d[new]}"
printf '%-18s %14s %14s\n' "round trip" "${rt[old]}" "${rt[new]}"
exit $failed
