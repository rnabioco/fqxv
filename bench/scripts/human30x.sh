#!/usr/bin/env bash
# The 30x human genome in docs/benchmarks.md: HG001, PCR-free NovaSeq, 361 million
# pairs of 2x151, as the two .fastq.gz files it is published as (53 GB). Compresses it
# by default, with --fast and with --order shuffle, one after another, and checks every
# archive by a digest of what it decompresses to. Needs about 120 GB in $FQXV_WORK_DIR
# and 64 GB of memory; submit_parallel.sh runs it (FQXV_SUITES=human).
#
# Emits $FQXV_RESULTS_DIR/human30x.tsv.
set -euo pipefail

: "${FQXV_WORK_DIR:?}" "${FQXV_RESULTS_DIR:?}" "${FQXV_BIN:?}"
THREADS="${FQXV_THREADS:-32}"
FQDIGEST="${FQDIGEST:-${FQXV_TOOLS_DIR:-${SCRATCH:-$HOME/scratch}/fqxv/tools}/bin/fqdigest}"
URL=https://storage.googleapis.com/brain-genomics-public/research/sequencing/fastq/novaseq/wgs_pcr_free/30x/HG001.novaseq.pcr-free.30x
OUT="$FQXV_RESULTS_DIR/human30x.tsv"
mkdir -p "$FQXV_RESULTS_DIR"
cd "$FQXV_WORK_DIR"

get() {  # mate: 16 ranges at once, then the size and MD5 the server states
  local r="$1" n md5 step i pids=()
  curl -sSfI --retry 5 "$URL.$r.fastq.gz" | tr -d '\r' > "$r.head"
  n="$(awk 'tolower($1)=="content-length:"{print $2}' "$r.head")"
  md5="$(sed -n 's/^x-goog-hash: md5=//Ip' "$r.head")"
  step=$(( (n + 15) / 16 ))
  for i in $(seq 10 25); do
    curl -sSf --retry 8 --retry-all-errors -r "$(( (i - 10) * step ))-$(( (i - 9) * step - 1 ))" \
      -o "$r.part$i" "$URL.$r.fastq.gz" &
    pids+=($!)
  done
  for i in "${pids[@]}"; do wait "$i" || return 1; done
  : > "$r.fastq.gz"
  for i in $(seq 10 25); do cat "$r.part$i" >> "$r.fastq.gz"; : > "$r.part$i"; done
  [[ "$(stat -c %s "$r.fastq.gz")" == "$n" ]] || { echo "$r: wrong size" >&2; return 1; }
  [[ "$(openssl md5 -binary "$r.fastq.gz" | base64)" == "$md5" ]] || { echo "$r: wrong MD5" >&2; return 1; }
}
for r in R1 R2; do get "$r"; done
echo "==> downloaded $(date)"

input() { pigz -dc R1.fastq.gz; pigz -dc R2.fastq.gz; }
input | "$FQDIGEST" - > full & full=$!
input | "$FQDIGEST" --no-names - > nonames & nonames=$!
wait "$full"; wait "$nonames"
echo "==> input digests $(cat full) $(cat nonames) $(date)"

printf 'mode\tthreads\tcomp_bytes\tc_secs\tc_rss_kb\td_secs\td_rss_kb\tnames_bytes\tseq_bytes\tqual_bytes\trt_ok\tnode\n' > "$OUT"
run() {  # label digest-file digest-flag compress-flags...
  local mode="$1" want="$2" flag="$3" rt=no got; shift 3
  /usr/bin/time -o c.time -f '%e\t%M' "$FQXV_BIN" compress R1.fastq.gz R2.fastq.gz -o a.fqxv \
    --force --quiet --threads "$THREADS" "$@"
  # The digest at the other end of the pipe can be what holds decompression up, so
  # d_secs is an upper bound.
  # shellcheck disable=SC2086  # an empty flag must vanish
  got="$(/usr/bin/time -o d.time -f '%e\t%M' "$FQXV_BIN" decompress a.fqxv -Z --quiet --threads "$THREADS" | "$FQDIGEST" $flag -)"
  [[ "$got" == "$(cat "$want")" ]] && rt=yes
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$mode" "$THREADS" "$(stat -c %s a.fqxv)" \
    "$(cat c.time)" "$(cat d.time)" \
    "$("$FQXV_BIN" info a.fqxv --tsv | awk -F'\t' 'NR==2{print $8 "\t" $9 "\t" $10}')" "$rt" "$(hostname -s)" >> "$OUT"
  tail -n1 "$OUT"
}
run default full ""
run fast full "" --fast
run shuffle nonames --no-names --order shuffle
if grep -q "$(printf '\tno\t')" "$OUT"; then echo "round trip FAILED" >&2; exit 1; fi
