#!/usr/bin/env bash
#SBATCH --job-name=fqxv-release-check
#SBATCH --comment=fqxv-release-check
#SBATCH --partition=rna
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out
# One node type, so that times compare between runs: this leaves Bodhi's Xeon Gold
# 6240R nodes. On another cluster, delete the line or pick your own.
#SBATCH --exclude=compute[07-09,13-14]
#
# Pre-release end-to-end check (see scripts/release_check.sh). Builds this checkout,
# then runs it; the knobs pass through the environment:
#   sbatch bench/slurm/release_check.sbatch
set -euo pipefail

BENCH="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
# Tolerate submission from the repo root, bench/, or bench/slurm/.
for _c in "$BENCH" "$BENCH/.." "$BENCH/bench"; do
  [ -d "$_c/scripts" ] && [ -d "$_c/panels" ] && { BENCH="$(cd "$_c" && pwd)"; break; }
done

export PATH="$HOME/.cargo/bin:$PATH"
echo "==> node $(hostname), ${SLURM_CPUS_PER_TASK:-$(nproc)} cpus, $(date)"
if [ -z "${FQXV_BIN:-}" ]; then
  (cd "$BENCH/.." && cargo build --release -p fqxv-cli)
fi
bash "$BENCH/scripts/release_check.sh"
