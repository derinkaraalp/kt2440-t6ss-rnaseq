#!/usr/bin/env bash
# Offline end-to-end test on synthetic data, paired-end and single-end (~2 min). Run from the repo root:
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

# Single-end case: the R1 files of the same data (R1 of an RF library is antisense -> -s 2).
mkdir -p "$T/fastq_se"
for f in "$T"/fastq/*_1.fastq.gz; do cp "$f" "$T/fastq_se/$(basename "$f" _1.fastq.gz).fastq.gz"; done
rm -rf data/bam/TEST_SE data/qc_tmp/TEST data/qc_tmp/TEST_SE
LOCAL_FASTQ_DIR="$T/fastq_se" REF_DIR="$T/reference" PY="$PY" \
  bash pipeline/run_all.sh "$T/samples_test.tsv" "$T/out/TEST_SE"
echo "== single-end checks"
"$PY" tests/check_test.py "$T/out/TEST_SE"
rm -rf data/bam/TEST_SE data/qc_tmp/TEST data/qc_tmp/TEST_SE

# T11's level scale must stay identical to the committed antisense ceiling's; see the script.
echo "== level scale"
"$PY" tests/check_level_scale.py

echo "== t11 config"
"$PY" tests/check_t11_config.py

# The bedGraph conventions seqhub_tracks.py writes; both were wrong once and neither is
# visible by reading the output. See the script.
echo "== seqhub bedgraph"
"$PY" tests/check_seqhub_tracks.py "$T"
