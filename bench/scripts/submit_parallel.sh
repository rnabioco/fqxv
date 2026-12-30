#!/usr/bin/env bash
# Submit the benchmarks as parallel Slurm jobs. Run from a login node:
#
#   pixi run -e bench bash scripts/submit_parallel.sh                  # the matrix
#   FQXV_SUITES="matrix docs4m decode sra bam human" pixi run ...      # everything published
#
#   build ─┬─> prep, one per dataset ──> cells, one per (dataset, tool) ──> merge
#   fetch ─┘   (fetch: one per missing accession; a dataset waits only for its own)
#
# Suites:
#   matrix   every tool of the platform on whole files, 16 CPUs (bench/RESULTS.md, README)
#   docs4m   the first 4M reads of two Illumina runs, 44 threads (docs/benchmarks.md)
#   decode   decode scaling to 32 threads, one job per (dataset, tool)
#   sra      archive size against the native .sra, one job per run
#   bam      alignment-level round trip
#   human    the 30x human genome: 53 GB download, three modes one after another
#
# Where a job runs depends on whether its times are published (FQXV_TIMED_* in
# toolsets.sh, all of docs4m, decode and human). Those get a whole node of one CPU model
# (FQXV_TIMED_NODES in cluster.sh). The others are there for sizes and round trips,
# which no machine changes: they share the other nodes, so that everything else can run
# at once and the timed nodes come free sooner. The `alone`, `node` and `cpu` columns of
# results.tsv say which was which. All work happens on the node's own disk.
#
# Requests are sized from the last full run (panels/last_run.tsv): cells of a dataset that
# need about the same memory and time go in one array.
#
# Env knobs:
#   FQXV_SUITES       what to run                   (default: matrix)
#   FQXV_DATASETS     labels of datasets.tsv        (default: all)
#   FQXV_ONLY         long | short: one read class
#   FQXV_TOOLS        one tool list for every platform; FQXV_LR_TOOLS_ONT and
#                     FQXV_LR_TOOLS_HIFI replace just that platform's
#   FQXV_BIN          a binary to measure instead of building this checkout
#   FQXV_ENV          prefix of the pixi `bench` environment (default: the active one),
#                     for a worktree without its own
#   FQXV_DATA_DIR / FQXV_RESULTS_DIR  as in run_bench.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=./toolsets.sh
. "$HERE/toolsets.sh"
# shellcheck source=./cluster.sh
. "$HERE/cluster.sh"
# shellcheck source=./data.sh
. "$HERE/data.sh"

BASE="${SCRATCH:-$HOME/scratch}/fqxv"
R="${FQXV_RESULTS_DIR:-$BASE/results}"
SUITES="${FQXV_SUITES:-matrix}"
PANEL="$HERE/../panels/datasets.tsv"
export FQXV_BENCH; FQXV_BENCH="$(cd "$HERE/.." && pwd)"
export FQXV_ENV="${FQXV_ENV:-${CONDA_PREFIX:-}}"
export FQXV_DATA_DIR="${FQXV_DATA_DIR:-$BASE/data}" FQXV_TOOLS_DIR="${FQXV_TOOLS_DIR:-$BASE/tools}"
export FQDIGEST="$FQXV_TOOLS_DIR/bin/fqdigest" FQXV_BAMCMP="$FQXV_TOOLS_DIR/bin/bamcmp"
[[ -x "$FQXV_ENV/bin/pigz" ]] ||
  { echo "no bench environment: use \`pixi run -e bench\`, or set FQXV_ENV" >&2; exit 1; }
[[ ! -e "$R/parts" ]] || { echo "$R already holds a run; set FQXV_RESULTS_DIR to a new one" >&2; exit 1; }
mkdir -p "$R/logs" "$R/tasks" "$FQXV_DATA_DIR"

# These would reach every job and override what its own command line says.
MY_TOOLS="${FQXV_TOOLS:-}" MY_ONLY="${FQXV_ONLY:-}"
unset FQXV_TOOLS FQXV_ONLY FQXV_RESULTS_DIR FQXV_READS FQXV_THREADS

SHARED=() TIMED=(--exclusive --mem=0)
if [[ -n "$FQXV_TIMED_NODES" ]]; then
  SHARED=(--exclude="$FQXV_TIMED_NODES")
  other="$(sinfo -h -N -p "$FQXV_PARTITION" -o %N | sort -u |
    grep -vxF -f <(scontrol show hostnames "$FQXV_TIMED_NODES") | paste -sd, -)"
  [[ -z "$other" ]] || TIMED+=(--exclude="$other")
fi

# submit NAME DEPENDENCY CPUS TIME SBATCH-OPTIONS... -- COMMAND   -> JID
# A file in $R/tasks as COMMAND is an array: one task per line.
submit() {
  local name="$1" dep="$2" cpus="$3" time="$4" out="%j"; shift 4
  local opts=(--job-name="fqxv-bench-$name" --comment="fqxv-bench-$name" --cpus-per-task="$cpus" --time="$time")
  while [[ "$1" != -- ]]; do opts+=("$1"); shift; done
  shift
  if [[ "$1" == "$R/tasks/"* ]]; then
    export FQXV_TASKS="$1"; opts+=(--array="1-$(wc -l < "$1")"); out="%A_%a"; set --
  fi
  [[ -z "$dep" ]] || opts+=(--dependency="$dep")
  JID="$(sbatch --parsable "${FQXV_SBATCH_OPTS[@]}" --output="$R/logs/%x-$out.out" "${opts[@]}" \
    "$HERE/../slurm/job.sbatch" "$@")"
  printf '%s\t%s\t%s\n' "$JID" "$name" "$dep" | tee -a "$R/jobs.tsv"
}

# request LABEL TOOL -> CPUS_MEMORY_MINUTES of a shared cell: the last run's peak plus a
# quarter plus 2 GB, in steps of 4 GB; three times its seconds plus 10 minutes for the
# copy and the checks, as nodes differ. A cell that has not run before gets 32 GB, 2 h.
request() {
  local cpus=16
  case "$2" in fqz_comp | fqzcomp5) cpus=4 ;; esac   # run without a thread count
  awk -F'\t' -v d="$1" -v t="$2" -v c="$cpus" '
    $1==d && $2==t { g = int(($4*1.25/1024 + 2 + 3.999)/4)*4; m = $3*3/60 + 10; hit=1 }
    END { if (!hit) { g=32; m=120 }
          printf "%d_%dG_%d\n", c, g, m<=15 ? 15 : m<=30 ? 30 : m<=60 ? 60 : m<=120 ? 120 : 240 }' \
    "$HERE/../panels/last_run.tsv"
}

READY=""   # what every job needs first
if [[ -z "${FQXV_BIN:-}" ]]; then
  export FQXV_BIN="$R/bin/fqxv"
  submit build "" 16 00:30:00 --mem=6G "${SHARED[@]}" -- scripts/build.sh
  READY="afterok:$JID"
fi
export FQXV_BIN

declare -A FETCHED
need() {  # accession -> DEP: the build, and the download if the reads are not there
  local acc="$1"
  if [[ -z "${FETCHED[$acc]:-}" && "$(data_state "$FQXV_DATA_DIR" "$acc")" != ok ]]; then
    submit "fetch-$acc" "" 8 02:00:00 --mem=16G "${SHARED[@]}" -- "scripts/fetch.sh $acc"
    FETCHED[$acc]="$JID"
  fi
  DEP="$READY"
  [[ -z "${FETCHED[$acc]:-}" ]] || DEP="${DEP:+$DEP,}afterok:${FETCHED[$acc]}"
}

# matrix RESULTS CPUS READS DATASETS TOOLS TIMED-TOOLS SBATCH-OPTIONS...
# Long reads first: they have the longest cells.
matrix() {
  local dir="$1" cpus="$2" reads="$3" only="$4" pinned="$5" timed="$6"; shift 6
  local acc label platform layout class pass sel tool env ends=() t f cpus_ mem min
  mkdir -p "$dir"
  for pass in long short; do
    while read -r acc label platform layout _; do
      class="$(fqxv_read_class "$platform")"
      [[ "$class" == "$pass" && ( -z "$MY_ONLY" || "$class" == "$MY_ONLY" ) ]] || continue
      [[ -z "$only" || " $only " == *" $label "* ]] || continue
      sel="$(fqxv_toolset_for_platform "$platform")"
      case "$sel" in
        "$FQXV_TOOLSET_ONT") sel="${FQXV_LR_TOOLS_ONT:-$sel}" ;;
        "$FQXV_TOOLSET_HIFI") sel="${FQXV_LR_TOOLS_HIFI:-$sel}" ;;
      esac
      sel="${pinned:-$sel}"
      [[ "$layout" == paired && -z "$reads" && " $sel " == *" fqxv "* ]] && sel="$sel fqxv-paired"
      t="$timed"
      [[ -n "$t" ]] || { [[ "$class" == long ]] && t="$FQXV_TIMED_LONG" || t="$FQXV_TIMED_SHORT"; }

      env="FQXV_RESULTS_DIR=$dir FQXV_READS=$reads FQXV_ONLY_DATASET=$label"
      f="$R/tasks/${dir##*/}.$label"
      for tool in $sel; do
        printf '%s\t%s\n' "$label" "$tool" >> "$dir/cells.tsv"
        if [[ " $t " == *" $tool "* ]]; then
          echo "$env FQXV_TOOLS=$tool FQXV_PART_TAG=$label.$tool FQXV_ALONE=yes scripts/run_bench.sh" >> "$f.timed"
        else
          echo "$env FQXV_TOOLS=$tool FQXV_PART_TAG=$label.$tool FQXV_ALONE=no scripts/run_bench.sh" >> "$f.shared.$(request "$label" "$tool")"
        fi
      done
      need "$acc"
      submit "prep-$label" "$DEP" 2 00:30:00 --mem=2G "${SHARED[@]}" -- "$env FQXV_PREP_ONLY=1 scripts/run_bench.sh"
      DEP="afterok:$JID"
      # A whole node each, so only their time needs sizing: no timed cell takes an hour.
      if [[ -f "$f.timed" ]]; then
        submit "$label-timed" "$DEP" "$cpus" 01:00:00 "${TIMED[@]}" "$@" -- "$f.timed"
        ends+=("$JID")
      fi
      for t in "$f".shared.*; do
        [[ -f "$t" ]] || continue
        IFS=_ read -r cpus_ mem min <<< "${t##*.shared.}"
        submit "$label" "$DEP" "$cpus_" "$min" --mem="$mem" "${SHARED[@]}" -- "$t"
        ends+=("$JID")
      done
    done < <(grep -v '^#' "$PANEL" | awk 'NF')
  done
  ENDS="$(IFS=:; echo "${ends[*]}")"
}

MAIN=""   # the jobs whose parts the merge of $R puts together
for suite in $SUITES; do
  case "$suite" in
    human)
      submit human "$READY" 32 04:00:00 "${TIMED[@]}" -- "FQXV_RESULTS_DIR=$R scripts/human30x.sh" ;;
    decode)
      f="$R/tasks/decode"
      deps="$READY"; : > "$f"
      for acc in DRR174812 DRR205413 SRR2627175; do
        need "$acc"; deps="$deps,$DEP"
        # gzip and pigz read the same file; every other tool needs its own.
        for tools in fqxv fqxv-max "gzip pigz" zstd; do
          echo "FQXV_RESULTS_DIR=$R FQXV_DECODE_DATASETS=$acc FQXV_DECODE_TOOLS='$tools' FQXV_PART_TAG=$acc.${tools%% *} scripts/decode_scaling.sh" >> "$f"
        done
      done
      deps="$(tr , '\n' <<< "$deps" | awk 'NF && !seen[$0]++' | paste -sd, -)"
      submit decode "$deps" 32 01:00:00 "${TIMED[@]}" -- "$f"; MAIN="$MAIN:$JID" ;;
    sra)
      while read -r acc _ _ size; do
        [[ "$size" != large ]] || continue
        need "$acc"
        submit "sra-$acc" "$DEP" 16 00:30:00 --mem=24G "${SHARED[@]}" -- \
          "FQXV_RESULTS_DIR=$R SRA_ONLY=$acc SRA_POINTS=max scripts/sra_compare.sh all"
        MAIN="$MAIN:$JID"
      done < <(grep -v '^#' "$HERE/../panels/sra_panel.tsv" | awk 'NF') ;;
    bam)
      need SRR2627175
      submit bam "$DEP" 16 01:00:00 --mem=16G "${SHARED[@]}" -- "FQXV_RESULTS_DIR=$R scripts/bam_identity.sh ecoli_miseq" ;;
    docs4m)
      # As this table was always measured: 44 threads with the node's 96 CPUs open to them.
      tools="fqxv fqxv-max fqxv-shuffle spring fqz_comp zstd19 xz9 gzip"
      matrix "$R/docs4m" 44 4000000 "rnaseq_novaseq rnaseq_fullrange" "$tools" "$tools" --export=ALL,FQXV_BIND=0
      submit merge-docs4m "afterany:$ENDS" 1 00:10:00 --mem=1G "${SHARED[@]}" -- "FQXV_RESULTS_DIR=$R/docs4m scripts/merge.sh" ;;
    matrix)
      matrix "$R" 16 "" "${FQXV_DATASETS:-}" "$MY_TOOLS" ""
      MAIN="$MAIN:$ENDS" ;;
    *) echo "unknown suite $suite" >&2; exit 1 ;;
  esac
done
[[ -z "$MAIN" ]] ||
  submit merge "afterany$MAIN" 1 00:10:00 --mem=1G "${SHARED[@]}" -- "FQXV_RESULTS_DIR=$R scripts/merge.sh"
echo "results: $R (jobs.tsv, logs/, results.tsv)"
