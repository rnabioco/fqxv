#!/usr/bin/env bash
# Fuzz every target at once on a Slurm cluster. Run from a login node:
#
#   bash fuzz/slurm.sh                                   # every target, an hour each
#   FQXV_FUZZ_TIME=28800 FQXV_FUZZ_TARGETS="container reorder" bash fuzz/slurm.sh
#
#   build ──> fuzz, an array of one task per target ──> summary
#
# A task runs its target in libFuzzer's fork mode, one process per CPU sharing one
# corpus. A crash, OOM or timeout is saved and the task goes on. It works on the node's
# own disk; what stays under FQXV_FUZZ_DIR is a few files per target:
#
#   corpus/<target>.tar.zst    the minimised corpus: the next campaign starts from it
#   runs/<time>/summary.txt    one line per target, then the findings
#   runs/<time>/findings.tsv   one line per distinct failure
#   runs/<time>/artifacts/     a reproducer of each, and <target>.tar.zst with all of them
#   runs/<time>/logs/
#
# Env knobs:
#   FQXV_FUZZ_TARGETS      targets to run              (default: all of fuzz_targets/)
#   FQXV_FUZZ_TIME         seconds to fuzz each        (default: 3600)
#   FQXV_FUZZ_CPUS         processes, and CPUs, each   (default: 16)
#   FQXV_FUZZ_JOBS         targets to run at a time    (default: all)
#   FQXV_FUZZ_RSS_LIMIT    MB at which one process is an OOM finding (default: 2048)
#   FQXV_FUZZ_MEM          MB of a task                (default: every process at that limit,
#                          and 4096; with less, Slurm may kill what should be a finding)
#   FQXV_FUZZ_DIR          what is kept                (default: ${SCRATCH:-~/scratch}/fqxv/fuzz)
#   FQXV_FUZZ_TMP          node-local work space       (default: /tmp)
#   FQXV_FUZZ_TOOLCHAIN                                (default: nightly)
#   FQXV_PARTITION / FQXV_QOS / FQXV_ACCOUNT           as in bench/scripts/cluster.sh
set -euo pipefail

# As in .github/workflows/fuzz.yml: a decoder's `try_reserve` must see the allocation fail.
export ASAN_OPTIONS=allocator_may_return_null=1:detect_odr_violation=0
UNIT_TIMEOUT=30

submit() {
  local repo targets t cpus minutes build summary
  repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
  # shellcheck source=bench/scripts/cluster.sh
  . "$repo/bench/scripts/cluster.sh"
  read -ra targets <<< "${FQXV_FUZZ_TARGETS:-$(cd "$repo/fuzz/fuzz_targets" && printf '%s ' *.rs | sed 's/\.rs//g')}"
  for t in "${targets[@]}"; do
    [[ -f "$repo/fuzz/fuzz_targets/$t.rs" ]] || { echo "no such target: $t" >&2; exit 1; }
  done

  export REPO="$repo" TARGETS="${targets[*]}"
  export FQXV_FUZZ_DIR="${FQXV_FUZZ_DIR:-${SCRATCH:-$HOME/scratch}/fqxv/fuzz}"
  export FQXV_FUZZ_TIME="${FQXV_FUZZ_TIME:-3600}" FQXV_FUZZ_RSS_LIMIT="${FQXV_FUZZ_RSS_LIMIT:-2048}"
  export FQXV_FUZZ_TMP="${FQXV_FUZZ_TMP:-/tmp}" FQXV_FUZZ_TOOLCHAIN="${FQXV_FUZZ_TOOLCHAIN:-nightly}"
  export RUN; RUN="$FQXV_FUZZ_DIR/runs/$(date +%Y%m%d-%H%M%S)"
  mkdir -p "$FQXV_FUZZ_DIR/corpus" "$FQXV_FUZZ_DIR/runs"
  mkdir "$RUN" "$RUN"/{work,artifacts,logs}
  cp "${BASH_SOURCE[0]}" "$RUN/work/slurm.sh"   # what the jobs run, whatever the checkout does

  # job NAME SBATCH-OPTIONS...: runs the function of that name below
  job() {
    local name="$1"; shift
    sbatch --parsable "${FQXV_SBATCH_OPTS[@]}" -J "fqxv-fuzz-$name" --comment="fqxv-fuzz-$name" \
      --nodes=1 --ntasks=1 --output="$RUN/logs/%x-%j.out" "$@" --wrap "exec bash '$RUN/work/slurm.sh' $name"
  }
  # Minimising and replaying follow the fuzzing; `run` gives them less than this.
  minutes=$((FQXV_FUZZ_TIME * 3 / 2 / 60 + 30))
  cpus="${FQXV_FUZZ_CPUS:-16}"
  build="$(job build --cpus-per-task=16 --mem=8G --time=30)"
  export FUZZ_JOB
  FUZZ_JOB="$(job run --dependency="afterok:$build" --array="0-$((${#targets[@]} - 1))%${FQXV_FUZZ_JOBS:-${#targets[@]}}" \
    --cpus-per-task="$cpus" --mem="${FQXV_FUZZ_MEM:-$((cpus * FQXV_FUZZ_RSS_LIMIT + 4096))}" \
    --time="$minutes" --output="$RUN/logs/%x-%A_%a.out")"
  summary="$(job summary --dependency="afterany:$FUZZ_JOB" --cpus-per-task=1 --mem=1G --time=10)"
  echo "jobs: build $build, fuzz $FUZZ_JOB (${#targets[@]} targets), summary $summary"
  echo "results: $RUN/summary.txt"
}

# A directory on the node's own disk, gone when the job ends.
work_dir() {
  WORK="$(mktemp -d "$FQXV_FUZZ_TMP/fqxv-fuzz.XXXXXX")"
  trap 'rm -rf "${WORK:?}"' EXIT
  export TMPDIR="$WORK/tmp"
  mkdir "$TMPDIR"
}

build() {
  local host t
  work_dir
  export PATH="$HOME/.cargo/bin:$PATH"
  cd "$REPO"
  echo "$(git describe --always --dirty) on $(hostname)"
  # Named, as a musl build of cargo-fuzz would build for musl, which the sanitizer
  # cannot link.
  host="$(rustc "+$FQXV_FUZZ_TOOLCHAIN" -vV | sed -n 's/^host: //p')"
  cargo "+$FQXV_FUZZ_TOOLCHAIN" fuzz build --target "$host" --target-dir "$WORK/target"
  for t in $TARGETS; do cp "$WORK/target/$host/release/$t" "$RUN/work/"; done
}

# Golden archives for `container*`, which get nowhere without them. Those that decode to
# more than 16 MB take the sanitized build longer than the timeout.
seed() {
  local fixtures="$REPO/crates/fqxv/tests/fixtures" name
  [[ "$1" == container* ]] || return 0
  cp "$fixtures"/*.fqxv "$WORK/corpus/"
  while read -r name; do rm -f "${WORK:?}/corpus/$name.fqxv"; done \
    < <(awk -F'\t' '!/^#/ && $2 > 16e6 {print $1}' "$fixtures/manifest.tsv")
}

# Run one input of the starting corpus; one that fails becomes an artifact.
check() {
  local limits kind code=0
  read -ra limits <<< "$LIMITS"
  "$WORK/bin" "${limits[@]}" "$1" > /dev/null 2>&1 || code=$?
  case "$code" in 0) return 0 ;; 70) kind=timeout ;; 71 | 137) kind=oom ;; *) kind=crash ;; esac
  mv "$1" "$WORK/artifacts/$kind-${1##*/}"
}

# Replay one artifact -> SIGNATURE FILE. Failures with one signature are one finding.
replay() {
  local log="$TMPDIR/replay.$$" sig limits
  read -ra limits <<< "$LIMITS"
  timeout $((UNIT_TIMEOUT * 2)) "$WORK/bin" "${limits[@]}" -artifact_prefix="$TMPDIR/" "$1" > "$log" 2>&1 || true
  sig="$(grep -m1 -oP 'panicked at \K.*(?=:$)' "$log" || true)"
  [[ -n "$sig" ]] || sig="$(grep -m1 -oP '^SUMMARY: \K.*' "$log" || true)"
  # An OOM or a timeout says nothing of where: add the first frame in our own code. A node
  # without llvm-symbolizer has only offsets in the stack, and binutils may not read
  # the line table: then it is a function, roughly demangled.
  if [[ "$sig" == libFuzzer:* ]]; then
    sig+=" in $({ grep -oP '^ *#\d+ .* in .*\Kcrates/fqxv[^ ]*' "$log" ||
      grep -oP '^ *#\d+ .*/bin\+\K0x\w+' "$log" | head -200 | addr2line -f -e "$WORK/bin" |
      grep -oP '\dfqxv(_[a-z]+)?\d.*' | sed -E 's/^[0-9]//; s/[0-9]+/::/g'; } 2> /dev/null | sed -n 1p || true)"
  fi
  sig="${sig#"$REPO/"}"
  printf '%s\t%s\n' "${sig:-did not fail again}" "$1"
}

run() {
  local targets target limits cpus="$SLURM_CPUS_PER_TASK" log saved start secs runs cov ft kind sig n file
  read -ra targets <<< "$TARGETS"
  target="${targets[$SLURM_ARRAY_TASK_ID]}"
  work_dir
  mkdir "$WORK"/{corpus,min,artifacts}
  log="$WORK/log" saved="$FQXV_FUZZ_DIR/corpus/$target.tar.zst"
  cp "$RUN/work/$target" "$WORK/bin"
  LIMITS="-malloc_limit_mb=0 -rss_limit_mb=$FQXV_FUZZ_RSS_LIMIT -timeout=$UNIT_TIMEOUT -report_slow_units=$UNIT_TIMEOUT"
  read -ra limits <<< "$LIMITS"
  export RAYON_NUM_THREADS=1   # the processes are the parallelism
  ulimit -c 0

  seed "$target"
  [[ ! -f "$saved" ]] || tar -C "$WORK/corpus" --zstd -xf "$saved"
  echo "$target: $cpus processes on $(hostname), from $(find "$WORK/corpus" -type f | wc -l) inputs"

  # libFuzzer would first run the whole corpus in one process, minutes for `container`.
  # `-keep_seed=1` skips that; this does it on every CPU, and takes out what fails.
  export -f check replay
  export WORK LIMITS UNIT_TIMEOUT
  start=$SECONDS
  # shellcheck disable=SC2016
  find "$WORK/corpus" -type f -print0 | xargs -0 -r -P "$cpus" -n 1 bash -c 'check "$1"' _
  echo "checked them in $((SECONDS - start)) s: $(find "$WORK/artifacts" -type f | wc -l) failed"

  start=$SECONDS
  "$WORK/bin" -fork="$cpus" -keep_seed=1 -ignore_crashes=1 -ignore_ooms=1 -ignore_timeouts=1 "${limits[@]}" \
    -max_total_time="$FQXV_FUZZ_TIME" -artifact_prefix="$WORK/artifacts/" "$WORK/corpus" 2>&1 |
    tee "$log" | grep --line-buffered -E '^#[0-9]+: cov' || echo "fuzzer ended with ${PIPESTATUS[*]}"
  secs=$((SECONDS - start))
  gzip -c "$log" > "$RUN/logs/$target.log.gz"

  # What `cargo fuzz cmin` runs, without building again. The saved corpus goes in once
  # more: another campaign may have added to it since.
  [[ ! -f "$saved" ]] || tar -C "$WORK/corpus" --zstd -xf "$saved"
  start=$SECONDS
  if ! timeout $((FQXV_FUZZ_TIME / 4 + 900)) "$WORK/bin" -merge=1 "${limits[@]}" \
    -artifact_prefix="$TMPDIR/" "$WORK/min" "$WORK/corpus" > "$WORK/merge.log" 2>&1; then
    tail -5 "$WORK/merge.log"
    echo "could not minimise the corpus: keeping all of it"
    rm -rf "${WORK:?}/min"
    mv "$WORK/corpus" "$WORK/min"
  fi
  echo "minimised in $((SECONDS - start)) s"
  tar -C "$WORK/min" --zstd -cf "$saved.$SLURM_JOB_ID" .
  mv "$saved.$SLURM_JOB_ID" "$saved"

  if [[ -n "$(ls "$WORK/artifacts")" ]]; then
    tar -C "$WORK/artifacts" --zstd -cf "$RUN/artifacts/$target.tar.zst" .
    # Smallest first, so that the first of a signature is the one to look at.
    find "$WORK/artifacts" -type f -printf '%s\t%p\n' | sort -n | cut -f2 > "$WORK/list"
    # shellcheck disable=SC2016
    timeout $((FQXV_FUZZ_TIME / 16 + 300)) xargs -a "$WORK/list" -P "$cpus" -I{} \
      bash -c 'replay "$1"' _ {} > "$WORK/replayed" || echo "replaying stopped early"
    awk -F'\t' -v OFS='\t' '
      FILENAME != last { last = FILENAME; pass++ }
      pass == 1 && NF == 2 { sig[$2] = $1; next }
      { s = ($1 in sig) ? sig[$1] : "not replayed"
        kind = $1; sub(/.*\//, "", kind); sub(/-[^-]*$/, "", kind)
        k = kind OFS s
        if (!n[k]++) { first[k] = $1; order[++m] = k } }
      END { for (i = 1; i <= m; i++) print order[i], n[order[i]], first[order[i]] }' \
      "$WORK/replayed" "$WORK/list" > "$WORK/findings"
    while IFS=$'\t' read -r kind sig n file; do
      cp "$file" "$RUN/artifacts/$target-${file##*/}"
      printf '%s\t%s\t%s\t%s\t%s\n' "$target" "$kind" "$n" "$sig" "$RUN/artifacts/$target-${file##*/}"
    done < "$WORK/findings" > "$RUN/work/$target.findings"
  fi

  count() { find "$WORK/artifacts" -name "$1-*" | wc -l; }
  # Coverage of the whole corpus, from the merge into an empty directory.
  runs="$(sed -nE 's/^#([0-9]+): cov: .*/\1/p' "$log" | tail -1)"
  read -r ft cov < <(sed -nE 's/^MERGE-OUTER: .* with ([0-9]+) new features added; ([0-9]+) new coverage.*/\1 \2/p' \
    "$WORK/merge.log" | tail -1) || true
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$target" "$cpus" "$secs" "${runs:-0}" \
    "$(awk -v r="${runs:-0}" -v s="$secs" 'BEGIN { printf "%.1f", r / (s ? s : 1) }')" "${cov:-?}" "${ft:-?}" \
    "$(find "$WORK/min" -type f | wc -l)" "$(du -h --apparent-size "$saved" | cut -f1)" \
    "$(count crash)/$(count oom)/$(count timeout)" "$(cat "$RUN/work/$target.findings" 2>/dev/null | wc -l)" \
    > "$RUN/work/$target.row"
}

summary() {
  local targets i state row killed=""
  read -ra targets <<< "$TARGETS"
  cat "$RUN"/work/*.findings > "$RUN/findings.tsv" 2>/dev/null || true
  {
    printf 'target\tcpus\tseconds\texecs\texecs/s\tcov\tfeatures\tcorpus\tsize\tcrash/oom/timeout\tdistinct\tjob\n'
    for i in "${!targets[@]}"; do
      state="$(sacct -X -n -P -j "${FUZZ_JOB}_$i" -o State 2>/dev/null | sed -n 1p || true)"
      [[ "$state" != OUT_OF_MEMORY ]] || killed+=" ${targets[$i]}"
      row="$(cat "$RUN/work/${targets[$i]}.row" 2>/dev/null)" ||
        row="${targets[$i]}"$'\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-'
      printf '%s\t%s\n' "$row" "${state:-unknown}"
    done
  } > "$RUN/work/table"
  {
    column -t -s $'\t' "$RUN/work/table"
    echo
    [[ -z "$killed" ]] || printf '%s\n' \
      "SLURM KILLED PROCESSES FOR MEMORY:$killed. Not findings by themselves, but some may be missing:" \
      "run again with a larger FQXV_FUZZ_MEM." ""
    if [[ -s "$RUN/findings.tsv" ]]; then
      echo "Findings (target, kind, times, where, reproducer):"
      cat "$RUN/findings.tsv"
      echo "Replay as in fuzz/README.md: cargo +$FQXV_FUZZ_TOOLCHAIN fuzz run <target> <reproducer> --" \
        "-malloc_limit_mb=0 -rss_limit_mb=$FQXV_FUZZ_RSS_LIMIT -timeout=$UNIT_TIMEOUT"
    else
      echo "No findings."
    fi
  } | tee "$RUN/summary.txt"
  rm -rf "${RUN:?}/work"
}

"${1:-submit}"
