#!/usr/bin/env bash
# Reference + all samples of one study + featureCounts (-s 0/1/2, strandedness call, -Q 10).
# Samples are processed one at a time; the next sample's FASTQ is downloaded while the current
# one is trimmed and aligned (downloads are network-bound, alignment is CPU-bound).
# Safe to re-run: finished samples and count tables are skipped.
#
# Usage: pipeline/run_study.sh SAMPLES_TSV OUT_DIR        (env: REF_DIR, PY, LOCAL_FASTQ_DIR)
#   SAMPLES_TSV: first column = sample ID (SRR or SRX), header line first.
set -euo pipefail

SAMPLES="$1"; OUT="$2"
REF_DIR="${REF_DIR:-data/reference}"
mkdir -p "$OUT" logs

echo "== reference"; bash pipeline/get_reference.sh "$REF_DIR"

echo "== samples"
mapfile -t ids < <(tail -n +2 "$SAMPLES" | cut -f1)
pf=""
trap '[[ -n "$pf" ]] && kill "$pf" 2>/dev/null || true' EXIT
for k in "${!ids[@]}"; do
  id="${ids[$k]}"; next="${ids[$((k + 1))]:-}"
  echo "-- $id  (free disk: $(df -h . | awk 'NR==2{print $4}'))"
  if [[ -n "$next" && -z "${LOCAL_FASTQ_DIR:-}" ]]; then
    FETCH_ONLY=1 bash pipeline/run_sample.sh "$next" "$OUT" "$REF_DIR" \
      > "logs/prefetch_${next}.log" 2>&1 &
    pf=$!
  fi
  bash pipeline/run_sample.sh "$id" "$OUT" "$REF_DIR"
  if [[ -n "$pf" ]]; then
    wait "$pf" || echo "[study] prefetch of $next failed; run_sample will retry it"
    pf=""
  fi
done

echo "== counting"; bash pipeline/count.sh "$SAMPLES" "$OUT" "$REF_DIR"
