#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=%x-%j.out
# Runs one command of the parallel harness: its arguments, or for an array task the
# line of $FQXV_TASKS that the task index names. scripts/submit_parallel.sh submits it
# and passes everything else (name, partition, CPUs, memory, time, dependencies).
#
# The command gets a private directory on the node's own disk in $FQXV_WORK_DIR, so
# the shared filesystem is not part of any timing and jobs cannot meet in a work
# directory. It is bound to the CPUs it asked for, also on a node it has to itself;
# FQXV_BIND=0 lets it use the whole node.
set -euo pipefail

: "${FQXV_BENCH:?set by submit_parallel.sh}" "${FQXV_ENV:?set by submit_parallel.sh}"
export PATH="$FQXV_ENV/bin:$HOME/.cargo/bin:$PATH"
export FQXV_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export RAYON_NUM_THREADS="$FQXV_THREADS"

if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  cmd="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$FQXV_TASKS")"
else
  cmd="$*"
fi
[[ -n "$cmd" ]] || { echo "nothing to run" >&2; exit 1; }

FQXV_WORK_DIR="$(mktemp -d "/tmp/fqxv-bench-$SLURM_JOB_ID.XXXXXX")"
trap 'rm -rf "$FQXV_WORK_DIR"' EXIT
export FQXV_WORK_DIR TMPDIR="$FQXV_WORK_DIR"

echo "==> $cmd"
echo "==> $(hostname -s),$(lscpu | sed -n 's/^Model name: */ /p'), $FQXV_THREADS threads, load $(cut -d' ' -f1-3 /proc/loadavg), $(date)"
step=()
if [[ "${FQXV_BIND:-1}" == 1 ]]; then
  step=(srun --overlap --nodes=1 --ntasks=1 --cpus-per-task="$FQXV_THREADS" --exact --mem=0 --cpu-bind=cores)
fi
cd "$FQXV_BENCH"
"${step[@]}" bash -c "$cmd"
echo "==> done, load $(cut -d' ' -f1-3 /proc/loadavg), $(date)"
