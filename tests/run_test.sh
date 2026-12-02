#!/usr/bin/env bash
# Offline end-to-end test on synthetic data (~1 min). Run from the repo root:
#   bash tests/run_test.sh
set -euo pipefail
cd "$(dirname "$0")/.."
T="${TEST_DIR:-/tmp/t6ss_test}"
rm -rf "$T" data/bam/TEST
PY="${PY:-$([[ -x /opt/t6ss-venv/bin/python ]] && echo /opt/t6ss-venv/bin/python || echo python3)}"

"$PY" tests/make_test_data.py "$T"
LOCAL_FASTQ_DIR="$T/fastq" REF_DIR="$T/reference" PY="$PY" \
  bash pipeline/run_all.sh "$T/samples_test.tsv" "$T/out/TEST"
"$PY" tests/check_test.py "$T/out/TEST"
rm -rf data/bam/TEST
