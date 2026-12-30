# shellcheck shell=bash
# Where each dataset lives on disk and whether it is all there. Sourced by fetch.sh,
# check.sh and the drivers, so that they agree on file names and on what "present" means.
#
#   data_inputs DIR NAME   the FASTQ of a dataset, one path a line: _1 and _2 for paired
#                          runs, else NAME.fastq or NAME_0.fastq (sracha writes either)
#   data_state  DIR NAME [deep]
#                          prints `ok`, `missing` or `bad: why`. Panel files are held to
#                          the sizes in panels/files.tsv (deep: the MD5 too); corpus runs
#                          to the read count in panels/corpus.tsv; anything else to a
#                          whole number of records.
DATA_PANELS="$(cd "$(dirname "${BASH_SOURCE[0]}")/../panels" && pwd)"

# The rows of a panel table, comments and blank lines left out.
data_rows() { awk 'NF && !/^#/' "$DATA_PANELS/$1"; }

data_inputs() {  # DIR NAME
  local d="$1" n="$2" f found=()
  if [[ -f "$d/${n}_1.fastq" || -f "$d/${n}_2.fastq" ]]; then
    for f in "$d/${n}"_[1-9].fastq; do [[ -f "$f" ]] && found+=("$f"); done
  elif [[ -f "$d/$n.fastq" ]]; then found=("$d/$n.fastq")
  elif [[ -f "$d/${n}_0.fastq" ]]; then found=("$d/${n}_0.fastq")
  fi
  [[ ${#found[@]} -eq 0 ]] || printf '%s\n' "${found[@]}"
}

# Records in a FASTQ; fails on a partial record or a last line cut short.
data_records() {  # FILE
  local lines
  [[ -s "$1" && -z "$(tail -c 1 "$1")" ]] || return 1
  lines=$(wc -l < "$1")
  (( lines % 4 == 0 )) || return 1
  echo $(( lines / 4 ))
}

data_state() {  # DIR NAME [deep]
  local d="$1" n="$2" deep="${3:-}" file bytes md5 path size expected=0 present=0
  local why="" spots inputs=() f r total=0 r1="" r2=""
  while IFS=$'\t' read -r file bytes _ md5; do
    expected=$((expected + 1))
    path="$d/$file"
    # A single-end run may be under either name.
    if [[ ! -f "$path" ]]; then
      case "$file" in
        "$n.fastq") path="$d/${n}_0.fastq" ;;
        "${n}_0.fastq") path="$d/$n.fastq" ;;
      esac
    fi
    [[ -f "$path" ]] || { why="${why:-$file is missing}"; continue; }
    present=$((present + 1))
    size=$(stat -Lc %s "$path")
    if [[ "$size" != "$bytes" ]]; then
      why="$file is $size bytes, expected $bytes"
    elif [[ -n "$deep" && "$(md5sum < "$path" | cut -c1-32)" != "$md5" ]]; then
      why="$file has the wrong MD5"
    fi
  done < <(data_rows files.tsv | awk -F'\t' -v OFS='\t' -v n="$n" '$1==n{print $2,$3,$4,$5}')
  if (( expected )); then
    if (( present == 0 )); then echo missing
    elif [[ -n "$why" ]]; then echo "bad: $why"
    else echo ok; fi
    return
  fi

  mapfile -t inputs < <(data_inputs "$d" "$n")
  (( ${#inputs[@]} )) || { echo missing; return; }
  read -r _ spots < <(data_rows corpus.tsv | awk -F'\t' -v n="$n" '$1==n{print $5, $6}') || true
  # Unpaired reads of a paired run are beside the mates, in _0.
  [[ "${inputs[0]}" == *_1.fastq && -f "$d/${n}_0.fastq" ]] && inputs+=("$d/${n}_0.fastq")
  for f in "${inputs[@]}"; do
    r=$(data_records "$f") || { echo "bad: ${f##*/} is empty or ends part way through a record"; return; }
    case "$f" in
      *_1.fastq) r1=$r ;;
      *_2.fastq) r2=$r; continue ;;
    esac
    total=$((total + r))
  done
  if [[ -n "$r1$r2" && "$r1" != "$r2" ]]; then
    echo "bad: mates differ (_1 has ${r1:-none}, _2 has ${r2:-none} reads)"
  elif [[ -n "${spots:-}" && "$total" != "$spots" ]]; then
    echo "bad: $total reads, the run has $spots"
  else
    echo ok
  fi
}
