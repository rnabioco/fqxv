#!/usr/bin/env bash
# Put the part files of a parallel run together: results.tsv and meta.tsv with their
# headers, and decode_scaling.tsv, sra_compare.tsv where there are parts of them. Then
# render the report. Run by submit_parallel.sh once every cell has ended, failed or not.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R="${FQXV_RESULTS_DIR:?}"
shopt -s nullglob

# merge OUT PART...: one header, then every part's rows. `#` lines (node, versions)
# are kept from all parts, on top.
merge() {
  local out="$1"; shift
  [[ $# -gt 0 ]] || return 0
  { grep -h '^#' "$@" | sort -u || true; grep -hv '^#' "$1" | sed 1q
    for p in "$@"; do grep -v '^#' "$p" | tail -n +2; done; } > "$out"
  echo "==> $out: $# parts"
}
merge "$R/results.tsv" "$R"/parts/results.*.tsv
merge "$R/meta.tsv" "$R"/parts/meta.*.tsv
merge "$R/decode_scaling.tsv" "$R"/parts/decode.*.tsv
merge "$R/sra_compare.tsv" "$R"/parts/sra.*.tsv

if [[ -f "$R/cells.tsv" && -f "$R/results.tsv" ]]; then
  echo "==> cells with no result:"
  awk -F'\t' 'NR==FNR{sub(/-paired$/,"",$1); seen[$1 FS $2]=1; next} !(($1 FS $2) in seen){print "   " $1, $2}' \
    "$R/results.tsv" "$R/cells.tsv"
  { grep '^#' "$HERE/../panels/last_run.tsv"; printf 'dataset\ttool\tsecs\trss_mb\n'
    awk -F'\t' 'NR>1{sub(/-paired$/,"",$1); m=$8>$9?$8:$9; printf "%s\t%s\t%d\t%d\n",$1,$2,$6+$7,m/1024}' \
      "$R/results.tsv" | sort; } > "$R/last_run.tsv"
fi
[[ ! -f "$R/results.tsv" ]] || python "$HERE/report.py"
