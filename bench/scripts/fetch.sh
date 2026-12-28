#!/usr/bin/env bash
# Fetch benchmark FASTQ to $SCRATCH/fqxv/data using sracha (raw, uncompressed).
#
# We download uncompressed FASTQ so every compressor starts from the identical
# source bytes; the harness synthesizes the .fastq.gz "baseline of record" itself.
#
#   pixi run -e bench bash scripts/fetch.sh                 # every dataset, one after another
#   pixi run -e bench bash scripts/fetch.sh SRR2627175      # just one accession
#
# submit_parallel.sh runs it as one job per missing accession, all at once.
#
# Files appear in the data directory only when complete: a download that dies leaves
# nothing that a later run would take for a finished one.
set -euo pipefail

DATA_DIR="${FQXV_DATA_DIR:-${SCRATCH:-$HOME/scratch}/fqxv/data}"
THREADS="${FQXV_FETCH_THREADS:-${FQXV_THREADS:-8}}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# ecoli_hifi is the first 120k reads (~1.5 Gbp, ~300x) of a ~23 Gbp run.
HIFI_RUN=SRR11434954
HIFI_READS="${HIFI_SUBSAMPLE_READS:-120000}"

mkdir -p "$DATA_DIR"
# Downloads go to the job's own disk when there is one (the HiFi run is 44 GB).
STAGE="$(mktemp -d "${FQXV_WORK_DIR:-$DATA_DIR}/.fetch.XXXXXX")"
trap 'rm -rf "${STAGE:?}"' EXIT

# Accessions: CLI args override the manifest.
if [[ $# -gt 0 ]]; then
  accessions=("$@")
else
  mapfile -t accessions < <(grep -v '^#' "$HERE/../panels/datasets.tsv" | awk 'NF{print $1}')
fi

fetch() {  # accession
  local acc="$1" run="$1" f name
  [[ "$acc" == ecoli_hifi ]] && run="$HIFI_RUN"
  sracha get "$run" --output-dir "$STAGE" --threads "$THREADS" \
    --split split-3 --no-gzip --no-progress || return 1
  if [[ "$acc" == ecoli_hifi ]]; then
    # `seqkit head`, not `head`: it also drops the names repeated on the `+` lines,
    # and the published ratios are of the file without them.
    seqkit head -n "$HIFI_READS" "$STAGE/$run"*.fastq -o "$STAGE/$acc.fastq" || return 1
  fi
  for f in "$STAGE/$acc"*.fastq; do
    [[ -s "$f" ]] || return 1
    name="${f##*/}"
    cp "$f" "$DATA_DIR/.$name.new" && mv "$DATA_DIR/.$name.new" "$DATA_DIR/$name" || return 1
  done
}

echo "==> fetching ${#accessions[@]} accession(s) to $DATA_DIR"
failed=0
for acc in "${accessions[@]}"; do
  if compgen -G "$DATA_DIR/${acc}*.fastq" > /dev/null; then
    echo "  [skip] $acc (already present)"
    continue
  fi
  echo "  [get ] $acc"
  # One accession that fails (e.g. a cSRA archive sracha can't reconstruct) must not
  # stop the others, but the exit status says so.
  fetch "$acc" || { echo "  [FAIL] $acc" >&2; failed=1; }
done

echo "==> done. Contents:"
ls -lh "$DATA_DIR"/*.fastq 2>/dev/null || true
exit "$failed"
