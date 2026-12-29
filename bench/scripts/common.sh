# shellcheck shell=bash
# Functions shared by the bench scripts. Sourcing this only defines them and
# looks for GNU time; callers set the variables each function names.

# GNU time for wall + peak RSS; fall back to bash timing (RSS unknown = -1).
GNU_TIME=""
for c in /usr/bin/time "$(command -v time || true)"; do
  if [[ -x "$c" ]] && "$c" -f '%e %M' true >/dev/null 2>&1; then GNU_TIME="$c"; break; fi
done

# measure CMD... -> sets MEAS_SECS, MEAS_RSS_KB, MEAS_RC (the command's exit
# code). Never returns non-zero itself, so a tool that fails — e.g. fqz_comp,
# which cannot parse long-read (Nanopore) FASTQ — is captured in MEAS_RC and
# recorded rather than aborting the whole run under `set -e`.
# shellcheck disable=SC2034  # the MEAS_ results are read by the caller
measure() {
  local tf; tf="$(mktemp)"; MEAS_RC=0
  if [[ -n "$GNU_TIME" ]]; then
    "$GNU_TIME" -o "$tf" -f '%e %M' "$@" || MEAS_RC=$?
    # On failure GNU time prepends a "Command exited with non-zero status N"
    # line before the "%e %M" line, so read the *last* line for the metrics.
    read -r MEAS_SECS MEAS_RSS_KB < <(tail -n1 "$tf") || { MEAS_SECS=-1; MEAS_RSS_KB=-1; }
  else
    local t0 t1; t0="$EPOCHREALTIME"; { "$@" || MEAS_RC=$?; }; t1="$EPOCHREALTIME"
    MEAS_SECS="$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.2f", b-a}')"
    MEAS_RSS_KB="-1"
  fi
  rm -f "$tf"
}

# Resolve a reference: `src` may be a URL (downloaded, gunzipped) or a local
# FASTA path. Lands it in $REFDIR and builds the bwa + samtools indexes (cached).
# Echoes the local .fa path.
prepare_ref() {  # src
  local src="$1" base fa
  base="$(basename "$src")"; base="${base%.gz}"
  fa="$REFDIR/$base"
  if [[ ! -f "$fa" ]]; then
    if [[ -f "$src" ]]; then
      if [[ "$src" == *.gz ]]; then gzip -dc "$src" > "$fa"; else cp "$src" "$fa"; fi
    elif [[ "$src" == *.gz ]]; then
      curl -fsSL "$src" | gzip -dc > "$fa"
    else
      curl -fsSL "$src" > "$fa"
    fi
  fi
  [[ -f "$fa.fai" ]] || samtools faidx "$fa"
  [[ -f "$fa.bwt" ]] || bwa index "$fa" >/dev/null 2>&1
  echo "$fa"
}

# fresh <out> <dep>... -> true when <out> exists, is non-empty, and is newer
# than every dependency (and re-prep was not forced with REPREP=1).
fresh() {
  local out="$1"; shift
  [[ "$REPREP" == 1 ]] && return 1
  [[ -s "$out" ]] || return 1
  local d
  for d in "$@"; do [[ "$out" -nt "$d" ]] || return 1; done
  return 0
}

# ver CMD... -> the first line it prints, on either stream (pigz uses stderr).
ver() { "$@" 2>&1 | head -n1; }
