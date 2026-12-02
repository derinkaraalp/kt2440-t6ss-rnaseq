#!/usr/bin/env bash
# Full recount for one dataset. Safe to re-run: every finished step is skipped.
#
# Usage: pipeline/run_all.sh [SAMPLES_TSV] [OUT_DIR]
#   defaults: config/GSE281821_samples.tsv  results/GSE281821
# Long run? Start it in the background and poll the log:
#   nohup bash pipeline/run_all.sh > logs/GSE281821.log 2>&1 &
#   tail -n 20 logs/GSE281821.log
set -euo pipefail
cd "$(dirname "$0")/.."

SAMPLES="${1:-config/GSE281821_samples.tsv}"
OUT="${2:-results/GSE281821}"
REF_DIR="${REF_DIR:-data/reference}"
TARGETS="${TARGETS:-config/t6ss_targets.tsv}"
if [[ -z "${PY:-}" ]]; then
  if [[ -x /opt/t6ss-venv/bin/python ]]; then PY=/opt/t6ss-venv/bin/python; else PY=python3; fi
fi
export PY
mkdir -p "$OUT" logs

echo "== reference"; bash pipeline/get_reference.sh "$REF_DIR"

echo "== samples"
for id in $(tail -n +2 "$SAMPLES" | cut -f1); do
  echo "-- $id  (free disk: $(df -h . | awk 'NR==2{print $4}'))"
  bash pipeline/run_sample.sh "$id" "$OUT" "$REF_DIR"
done

echo "== counting"; bash pipeline/count.sh "$SAMPLES" "$OUT" "$REF_DIR"
s=$(cat "$OUT/strandedness_call.txt")

echo "== DESeq2"
for lab in s0 "s${s}" "s${s}_Q10"; do
  if [[ ! -s "$OUT/de/de_${lab}.tsv" ]]; then
    "$PY" pipeline/deseq2.py --counts "$OUT/counts/fc_${lab}.txt" --samples "$SAMPLES" \
      --label "$lab" --out "$OUT/de"
  fi
done

echo "== summary"; "$PY" pipeline/summarize.py "$OUT" "$SAMPLES" "$TARGETS" > /dev/null
echo "done: $OUT/SUMMARY.md"
