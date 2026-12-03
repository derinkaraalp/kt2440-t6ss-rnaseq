#!/usr/bin/env bash
# Task T2: the 'tssM3-only' contrasts of João's package (config/tssM3_only_contrasts.tsv).
# For each study in config/tssM3_only_samples.tsv: pipeline/run_study.sh into results/<GSE>/
# (samples, counts at -s 0/1/2, strandedness call), then pipeline/tssM3_only.py runs PyDESeq2 per
# contrast and writes results/tssM3_only/SUMMARY.md. Resumable. A study that fails (download,
# no consistent strandedness call, ...) is reported and the next one is processed.
#
# Usage: pipeline/run_tssM3_only.sh [GSE ...]      (default: all studies, smallest first)
set -euo pipefail
cd "$(dirname "$0")/.."

SAMPLES=config/tssM3_only_samples.tsv
if [[ -z "${PY:-}" ]]; then
  if [[ -x /opt/t6ss-venv/bin/python ]]; then PY=/opt/t6ss-venv/bin/python; else PY=python3; fi
fi
export PY
mkdir -p logs

if [[ $# -gt 0 ]]; then
  studies=("$@")
else   # smallest study (total reads) first
  mapfile -t studies < <(awk -F'\t' 'NR > 1 {n[$2] += $6} END {for (s in n) print n[s] "\t" s}' \
                           "$SAMPLES" | sort -n | cut -f2)
fi

for st in "${studies[@]}"; do
  out="results/$st"
  mkdir -p "$out"
  awk -F'\t' -v s="$st" 'NR == 1 || $2 == s' "$SAMPLES" > "$out/samples.tsv"
  echo "== $st ($(($(wc -l < "$out/samples.tsv") - 1)) samples) $(date -u +%H:%M:%S)"
  if bash pipeline/run_study.sh "$out/samples.tsv" "$out" > "logs/${st}.log" 2>&1; then
    echo "   ok: strandedness -s $(cat "$out/strandedness_call.txt")"
  else
    echo "   FAILED or no consistent strandedness call: see logs/${st}.log"
    tail -n 5 "logs/${st}.log" | sed 's/^/   | /'
  fi
done

echo "== contrasts and summary"
"$PY" pipeline/tssM3_only.py
