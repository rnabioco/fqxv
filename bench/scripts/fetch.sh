#!/usr/bin/env bash
# Fetch benchmark FASTQ with sracha, uncompressed, so every compressor starts from the
# same bytes. Run it in a Slurm allocation, in the pixi `bench` environment.
#
#   fetch.sh                        every dataset of panels/datasets.tsv
#   fetch.sh ecoli_ont SRR2627175   some of them, by label or accession
#   fetch.sh --platform nanopore    one platform: illumina | nanopore | hifi | mgi
#   fetch.sh --corpus               the 48 runs of panels/corpus.tsv, into $CORPUS_DIR/data
#
# A dataset that is already whole is skipped; one that is partial or the wrong size is
# fetched again (see data.sh for the checks). Files appear in the data directory only after
# they pass, so a download that dies leaves nothing to be taken for a finished one.
#
# Env: FQXV_DATA_DIR, FQXV_CORPUS_DIR, FQXV_FETCH_THREADS (per dataset, default 8),
#      FQXV_FETCH_JOBS (datasets at once, default 1), FQXV_WORK_DIR (where to download).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=./data.sh
. "$HERE/data.sh"
# shellcheck source=./toolsets.sh
. "$HERE/toolsets.sh"

BASE="${SCRATCH:-$HOME/scratch}/fqxv"
THREADS="${FQXV_FETCH_THREADS:-${FQXV_THREADS:-8}}"
JOBS="${FQXV_FETCH_JOBS:-1}"

usage() { sed -n '2,/^set /{/^#/s/^# \{0,1\}//p}' "$0"; }

platform="" corpus="" wanted=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --platform) platform="${2:?--platform needs illumina, nanopore, hifi or mgi}"; shift ;;
    --corpus) corpus=1 ;;
    -h | --help) usage; exit 0 ;;
    -*) echo "unknown option $1" >&2; exit 2 ;;
    *) wanted+=("$1") ;;
  esac
  shift
done

if [[ -n "$corpus" ]]; then
  DATA_DIR="${FQXV_CORPUS_DIR:-$BASE/corpus}/data"
else
  DATA_DIR="${FQXV_DATA_DIR:-$BASE/data}"
fi

if [[ -n "$platform" ]]; then
  [[ -z "$corpus" && ${#wanted[@]} -eq 0 ]] || { echo "--platform takes no other selection" >&2; exit 2; }
  mapfile -t wanted < <(data_rows datasets.tsv | while read -r acc _ plat _; do
    [[ "$(data_platform "$plat")" != "$(data_platform "$platform")" ]] || echo "$acc"
  done)
  [[ ${#wanted[@]} -gt 0 ]] || { echo "no dataset for platform '$platform'" >&2; exit 2; }
fi
if [[ ${#wanted[@]} -eq 0 ]]; then
  if [[ -n "$corpus" ]]; then
    mapfile -t wanted < <(data_rows corpus.tsv | awk '{print $1}')
  else
    mapfile -t wanted < <(data_rows datasets.tsv | awk '{print $1}')
  fi
fi
# Labels of datasets.tsv stand for their accession.
for i in "${!wanted[@]}"; do
  acc="$(data_rows datasets.tsv | awk -v n="${wanted[$i]}" '$2==n{print $1}')"
  [[ -z "$acc" ]] || wanted[i]="$acc"
done

command -v sracha >/dev/null ||
  { echo "no sracha: run through \`pixi run -e bench\` (see bench/DATA.md)" >&2; exit 1; }
mkdir -p "$DATA_DIR"
ROOT_STAGE="$(mktemp -d "${FQXV_WORK_DIR:-$DATA_DIR}/.fetch.XXXXXX")"
trap 'rm -rf "${ROOT_STAGE:?}"' EXIT
trap 'exit 130' INT TERM

fetch() {  # name
  local acc="$1" run="$1" reads="" defline="" f name state args=()
  local stage="$ROOT_STAGE/$acc"
  mkdir -p "$stage"
  read -r run reads defline < <(data_rows subsets.tsv |
    awk -v n="$acc" '$1==n{print $2, $3, $4; f=1} END{if(!f) print n}') || true
  if [[ -n "$reads" ]]; then
    args=(--max-spot-id "$reads" --qual-defline +)
    # shellcheck disable=SC2016  # $sn is sracha's variable
    [[ "$defline" != original ]] || args+=(--seq-defline '@$sn')
  fi
  # Reference-compressed runs would otherwise cache their references under ~/.cache.
  SRACHA_REFSEQ_DIR="$ROOT_STAGE/refseq" sracha get "$run" --output-dir "$stage" \
    --threads "$THREADS" --split split-3 --no-gzip --no-progress "${args[@]}" || return 1
  # sracha names files after the run; a subset goes by the dataset's name.
  if [[ "$run" != "$acc" ]]; then
    for f in "$stage/$run"*.fastq; do
      [[ ! -e "$f" ]] || mv "$f" "$stage/$acc.fastq" || return 1
    done
  fi
  # sracha can exit 0 without the files landing, so look.
  state="$(data_state "$stage" "$acc" deep)"
  [[ "$state" == ok ]] || { echo "  $acc: after download, $state" >&2; return 1; }
  for f in "$stage/$acc".fastq "$stage/$acc"_[0-9].fastq; do
    [[ -e "$f" ]] || continue
    name="${f##*/}"
    mv "$f" "$DATA_DIR/.$name.new" && mv "$DATA_DIR/.$name.new" "$DATA_DIR/$name" || return 1
  done
  rm -rf "${stage:?}"
}

one() {  # name
  local acc="$1" state
  state="$(data_state "$DATA_DIR" "$acc")"
  case "$state" in
    ok) echo "  [skip] $acc (already present)"; return 0 ;;
    missing) echo "  [get ] $acc" ;;
    *) echo "  [redo] $acc ($state)" ;;
  esac
  if fetch "$acc"; then echo "  [done] $acc"; else
    echo "  [FAIL] $acc" >&2
    rm -rf "${ROOT_STAGE:?}/$acc"
    return 1
  fi
}

echo "==> fetching ${#wanted[@]} dataset(s) to $DATA_DIR, $JOBS at a time"
# One that fails must not stop the others, but the exit status says so.
failed=0 running=0
for acc in "${wanted[@]}"; do
  if (( JOBS > 1 )); then
    if (( running >= JOBS )); then
      wait -n || failed=1
      running=$((running - 1))
    fi
    one "$acc" &
    running=$((running + 1))
  else
    one "$acc" || failed=1
  fi
done
while (( running > 0 )); do
  wait -n || failed=1
  running=$((running - 1))
done

echo "==> done$([[ $failed == 0 ]] || echo ', with failures (see [FAIL] above; run the same command again)')"
exit "$failed"
