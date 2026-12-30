#!/usr/bin/env bash
# Is everything a benchmark needs here? Reports the environment, the baseline tools and the
# data, and prints the command that closes each gap. Changes nothing. Exits 1 on a gap.
#
#   pixi run -e bench check                        everything in panels/datasets.tsv
#   pixi run -e bench check --platform nanopore    one platform's data
#   pixi run -e bench check --corpus               the robustness corpus too (reads it all)
#   pixi run -e bench check --deep                 compare MD5s, not only sizes
#   check.sh --manifest DIR                        print panels/files.tsv rows for DIR
#
# Env: FQXV_DATA_DIR, FQXV_CORPUS_DIR, FQXV_TOOLS_DIR.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=./data.sh
. "$HERE/data.sh"
# shellcheck source=./toolsets.sh
. "$HERE/toolsets.sh"
# shellcheck source=./cluster.sh
. "$HERE/cluster.sh"

BASE="${SCRATCH:-$HOME/scratch}/fqxv"
DATA_DIR="${FQXV_DATA_DIR:-$BASE/data}"
CORPUS_DATA="${FQXV_CORPUS_DIR:-$BASE/corpus}/data"
TOOLS_DIR="${FQXV_TOOLS_DIR:-$BASE/tools}"

platform="" corpus="" deep="" manifest=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --platform) platform="$(data_platform "${2:?--platform needs a name}")"; shift ;;
    --corpus) corpus=1 ;;
    --deep) deep=deep ;;
    --manifest) manifest="${2:?--manifest needs a directory}"; shift ;;
    -h | --help) sed -n '2,/^set /{/^#/s/^# \{0,1\}//p}' "$0"; exit 0 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done

if [[ -n "$manifest" ]]; then
  data_rows datasets.tsv | awk '{print $1}' | while read -r name; do
    while read -r f; do
      [[ -n "$f" ]] || continue
      records="$(data_records "$f")" || { echo "$f is not whole" >&2; exit 1; }
      printf '%s\t%s\t%s\t%s\t%s\n' "$name" "${f##*/}" "$(stat -Lc %s "$f")" "$records" \
        "$(md5sum < "$f" | cut -c1-32)"
    done < <(data_inputs "$manifest" "$name")
  done
  exit
fi

gaps=0
ok() { printf '  ok       %s\n' "$1"; }
gap() { printf '  MISSING  %s\n           fix: %s\n' "$1" "$2"; gaps=$((gaps + 1)); }
note() { printf '  note     %s\n' "$1"; }
in_job() {  # name cpus mem time
  echo "srun -p $FQXV_PARTITION -c $2 --mem $3 -t $4 -J $1 --comment $1"
}

echo "environment"
missing=()
for t in sracha pigz zstd xz seqkit spring fqz_comp colord python3; do
  command -v "$t" >/dev/null || missing+=("$t")
done
if (( ${#missing[@]} )); then
  gap "not on PATH: ${missing[*]}" \
    "$(in_job fqxv-env 4 16G 1:00:00) pixi install -e bench, then \`pixi run -e bench check\` (from a worktree, borrow the main checkout's environment: bench/DATA.md)"
else
  ok "bench environment (sracha $(sracha --version | awk '{print $2}'))"
fi
if [[ -x /usr/bin/time ]]; then ok "GNU time"; else
  gap "/usr/bin/time (release_check.sh, ab.sh)" "use a node that has GNU time"; fi
if command -v cargo >/dev/null || [[ -x "$HOME/.cargo/bin/cargo" ]]; then ok "cargo"; else
  gap "cargo, to build fqxv and fqdigest" "install the Rust toolchain with rustup"; fi

echo "tools in $TOOLS_DIR"
if [[ -x "$TOOLS_DIR/bin/fqzcomp5" ]]; then ok "fqzcomp5"; else
  gap "fqzcomp5 (its cells record rt=miss)" \
    "$(in_job fqxv-tools 8 16G 1:00:00) pixi run -e bench build-tools"
fi
[[ -x "$TOOLS_DIR/bin/fqdigest" ]] || note "fqdigest is built by the first run that needs it"

# check_data DIR FETCH-FLAG NAME...
check_data() {
  local dir="$1" flag="$2" name state bad=()
  shift 2
  for name in "$@"; do
    state="$(data_state "$dir" "$name" "$deep")"
    if [[ "$state" == ok ]]; then ok "$name"; else
      printf '  MISSING  %s: %s\n' "$name" "$state"
      bad+=("$name")
    fi
  done
  if (( ${#bad[@]} )); then
    printf '           fix: %s env FQXV_FETCH_JOBS=4 pixi run -e bench bash bench/scripts/fetch.sh %s%s\n' \
      "$(in_job fqxv-fetch 16 32G 8:00:00)" "$flag" "${bad[*]}"
    gaps=$((gaps + ${#bad[@]}))
  fi
  local left
  left="$(find "$dir" -maxdepth 1 \( -name '.fetch.*' -o -name '.*.new' \) 2>/dev/null | head -n 5)"
  [[ -z "$left" ]] ||
    note "left by a fetch that was killed, or one still running (delete if none is): ${left//$'\n'/ }"
}

echo "data in $DATA_DIR"
names=()
while read -r acc _ plat _; do
  [[ -n "$platform" && "$(data_platform "$plat")" != "$platform" ]] || names+=("$acc")
done < <(data_rows datasets.tsv)
(( ${#names[@]} )) || { echo "no dataset for platform '$platform'" >&2; exit 2; }
check_data "$DATA_DIR" "" "${names[@]}"

if [[ -n "$corpus" ]]; then
  echo "corpus in $CORPUS_DATA"
  mapfile -t names < <(data_rows corpus.tsv | awk '{print $1}')
  check_data "$CORPUS_DATA" "--corpus " "${names[@]}"
fi

if (( gaps )); then
  echo "$gaps gap(s)${FQXV_DATA_DIR:+; the fix commands assume FQXV_DATA_DIR stays set to $FQXV_DATA_DIR}"
  exit 1
fi
echo "all present"
