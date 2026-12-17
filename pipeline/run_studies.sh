#!/usr/bin/env bash
# Run pipeline/run_study.sh once per study listed in a sample sheet, smallest study first.
# The sheet needs a header with at least 'sample' and 'study' columns (read_count is used for
# ordering when present). Each study gets results/<study>/samples.tsv and is processed on its
# own; a study that fails is reported and the next one still runs.
#
# Usage: pipeline/run_studies.sh SAMPLES_TSV [STUDY ...]      (default: every study in the sheet)
#   env: FETCH_TRIES (download attempts per file), REF_DIR, PY
set -euo pipefail
cd "$(dirname "$0")/.."

SAMPLES="$1"; shift
[[ -s "$SAMPLES" ]] || { echo "no such sample sheet: $SAMPLES" >&2; exit 1; }
if [[ -z "${PY:-}" ]]; then
  if [[ -x /opt/t6ss-venv/bin/python ]]; then PY=/opt/t6ss-venv/bin/python; else PY=python3; fi
fi
export PY
mkdir -p logs

col() {  # col NAME -> 1-based column index of that header field
  awk -F'\t' -v n="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==n){print i; exit}}' "$SAMPLES"
}
c_study=$(col study); c_reads=$(col read_count)
[[ -n "$c_study" ]] || { echo "sample sheet has no 'study' column" >&2; exit 1; }

if [[ $# -gt 0 ]]; then
  studies=("$@")
else   # smallest study first, by total reads when the column exists
  if [[ -n "$c_reads" ]]; then
    mapfile -t studies < <(awk -F'\t' -v s="$c_study" -v r="$c_reads" \
      'NR>1 {n[$s] += $r} END {for (k in n) print n[k] "\t" k}' "$SAMPLES" | sort -n | cut -f2)
  else
    mapfile -t studies < <(awk -F'\t' -v s="$c_study" 'NR>1 {print $s}' "$SAMPLES" | sort -u)
  fi
fi

for st in "${studies[@]}"; do
  out="results/$st"
  mkdir -p "$out"
  awk -F'\t' -v s="$c_study" -v st="$st" 'NR==1 || $s==st' "$SAMPLES" > "$out/samples.tsv"
  n=$(($(wc -l < "$out/samples.tsv") - 1))
  if [[ "$n" -le 0 ]]; then echo "== $st: no samples in $SAMPLES, skipped"; continue; fi
  echo "== $st ($n samples) $(date -u +%H:%M:%S)"
  if bash pipeline/run_study.sh "$out/samples.tsv" "$out" > "logs/${st}.log" 2>&1; then
    echo "   ok: strandedness -s $(cat "$out/strandedness_call.txt")"
  else
    echo "   FAILED or no consistent strandedness call: see logs/${st}.log"
    tail -n 5 "logs/${st}.log" | sed 's/^/   | /'
  fi
done
echo "== all studies finished $(date -u +%H:%M:%S)"
