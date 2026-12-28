#!/usr/bin/env bash
# Build what every job of a parallel run shares, once: this checkout's fqxv (into
# $FQXV_BIN) and the digest tools (into $FQXV_TOOLS_DIR/bin). Run by submit_parallel.sh.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TOOLS="${FQXV_TOOLS_DIR:-${SCRATCH:-$HOME/scratch}/fqxv/tools}/bin"
export CARGO_TARGET_DIR="${FQXV_WORK_DIR:?}/target"
mkdir -p "$TOOLS" "$(dirname "${FQXV_BIN:?}")"
for t in fqdigest bamcmp; do
  rustc -O --edition 2024 "$HERE/../tools/$t.rs" -o "$FQXV_WORK_DIR/$t"
  cp "$FQXV_WORK_DIR/$t" "$TOOLS/$t.new" && mv "$TOOLS/$t.new" "$TOOLS/$t"
done
(cd "$HERE/../.." && git status --short -- crates Cargo.toml Cargo.lock &&
  cargo build --release --locked -p fqxv-cli -j "${FQXV_THREADS:-8}")
cp "$CARGO_TARGET_DIR/release/fqxv" "$FQXV_BIN"
"$FQXV_BIN" --version
