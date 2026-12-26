#!/bin/bash
# Generate all VHS gifs for the docs. Run from anywhere; it cds to repo root.
#
#   pixi run tapes           # builds the release binary first, then renders
#   ./docs/tapes/generate.sh # if fqxv + vhs are already on PATH
#
# vhs writes the final GIFs directly — no post-processing. The tapes use the
# Source Code Pro monospace font shipped by the pixi env (VHS's headless
# chromium reads it via fontconfig); don't rename it to a font that isn't
# installed or glyphs render with broken metrics.

set -euo pipefail

cd "$(dirname "$0")/../.."

# Always build, so the tapes never record a stale binary (a no-op when fresh).
cargo build --profile release
root=$PWD
export PATH="$root/target/release:$PATH"
# Silence the library's info-level diagnostics (e.g. the "detected layout" span)
# so the tapes show only the user-facing run summary. The summary is printed via
# eprintln! and is independent of the log level, so it still appears. VHS's shell
# inherits this env, just like PATH.
export RUST_LOG=warn

mkdir -p docs/images

# Everything the tapes read and write lives in a scratch directory that is new for
# each tape, so no tape sees what another left behind (or what is in the repo).
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# --- self-contained demo fixture -------------------------------------------
# A small synthetic FASTQ (30k reads x 100 bp) so the tapes render identically
# anywhere without downloading anything. Modeled loosely on real Illumina data —
# reads sampled from a short reference (cross-read redundancy) with occasional
# mismatches, and low-entropy quality skewed toward high scores — so the demo
# ratios are representative rather than worst-case random. Ignored by git
# (*.fastq.gz / *.fqxv) and cleaned up below.
echo "Building demo fixture…"
awk 'BEGIN {
    srand(42);
    b = "ACGT";
    # Quality alphabet weighted toward high Illumina scores (mostly F/J).
    qs = "FFFFFFFFFFFFFFFFFFFFFFJJJJJJJJJJ::::,,##";
    # A 4 kbp reference; reads are 100 bp windows into it, so the sequence
    # stream carries realistic cross-read redundancy.
    ref = "";
    for (k = 0; k < 4000; k++) ref = ref substr(b, int(rand() * 4) + 1, 1);
    reflen = length(ref);
    for (i = 0; i < 30000; i++) {
        start = int(rand() * (reflen - 100)) + 1;
        s = substr(ref, start, 100);
        # ~1% per-base sequencing error so reads are not identical copies.
        q = "";
        for (j = 1; j <= 100; j++) {
            if (rand() < 0.01) {
                s = substr(s, 1, j - 1) substr(b, int(rand() * 4) + 1, 1) substr(s, j + 1);
            }
            q = q substr(qs, int(rand() * length(qs)) + 1, 1);
        }
        printf "@READ%d\n%s\n+\n%s\n", i, s, q;
    }
}' | gzip > "$work/demo.fastq.gz"

# The info and decompress tapes start from an existing archive.
fqxv --quiet compress "$work/demo.fastq.gz" -o "$work/demo.fqxv"

# A directory holding only what the named tape starts from.
stage() {
    local dir=$work/$1
    rm -rf "$dir"
    mkdir -p "$dir/docs/images"
    cp "$work/demo.fastq.gz" "$dir/"
    case "$1" in
        decompress | info) cp "$work/demo.fqxv" "$dir/" ;;
    esac
}

# --- render -----------------------------------------------------------------
for tape in "$root"/docs/tapes/*.tape; do
    name=$(basename "$tape" .tape)
    # vhs records a failing command as happily as a working one, so run the
    # tape's commands first and stop here if any of them fails.
    stage "$name"
    sed -n 's/^Type "\(.*\)"$/\1/p' "$tape" >"$work/$name.sh"
    (cd "$work/$name" && bash -euo pipefail "$work/$name.sh" >/dev/null)

    echo "Generating: docs/tapes/$name.tape"
    # vhs's headless browser sometimes drops its connection, and vhs can then
    # exit 0 with nothing or half a recording, so check its output and retry.
    for attempt in 1 2 3 4 5; do
        stage "$name"
        if (cd "$work/$name" && timeout 180 vhs "$tape") >"$work/vhs.log" 2>&1 &&
            ! grep -qE '^error:|recording failed' "$work/vhs.log" &&
            [[ -s $work/$name/docs/images/$name.gif ]]; then
            break
        fi
        tail -n 3 "$work/vhs.log" >&2
        [[ $attempt -lt 5 ]] || exit 1
        echo "retrying $name ($attempt)" >&2
    done
    cp "$work/$name/docs/images/$name.gif" docs/images/
done

echo "Done — gifs are in docs/images/"
