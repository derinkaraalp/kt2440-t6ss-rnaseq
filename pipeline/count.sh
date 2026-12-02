#!/usr/bin/env bash
# featureCounts for all samples at -s 0, 1 and 2, strandedness call, then a MAPQ>=10 count
# at the called strandedness (hcp2/hcp3 are near-identical paralogs; see CLAUDE.md).
#
# Differences from the earlier Colab run (fastq_url_fixed notebook):
#   -t gene,pseudogene     RefSeq marks tssC2 (PP_4075), vgrG2 (PP_4083), hcp4 (PP_0655) ...
#                          as 'pseudogene' features; '-t gene' silently dropped them.
#   --extraAttributes      old_locus_tag (PP_xxxx) and Name are carried into the table.
#   -s 0/1/2               the earlier run used -s 0 without checking the library type.
#
# Usage: pipeline/count.sh SAMPLES_TSV OUT_DIR [REF_DIR]
set -euo pipefail

SAMPLES="$1"; OUT="$2"; REF_DIR="${3:-data/reference}"
THREADS="${THREADS:-4}"
PY="${PY:-python3}"
BAM_DIR="data/bam/$(basename "$OUT")"
CNT="$OUT/counts"
mkdir -p "$CNT"

mapfile -t ids < <(tail -n +2 "$SAMPLES" | cut -f1)
bams=()
for id in "${ids[@]}"; do
  b="$BAM_DIR/${id}.bam"
  [[ -s "$b" ]] || { echo "[count] missing BAM: $b" >&2; exit 1; }
  bams+=("$b")
done

fc() {  # fc OUTFILE extra-args...
  local out="$1"; shift
  featureCounts -T "$THREADS" -p --countReadPairs -B -C \
    -t gene,pseudogene -g locus_tag --extraAttributes old_locus_tag,Name,gene_biotype \
    -a "$REF_DIR/annotation.gff" -o "$out" "$@" "${bams[@]}" > "${out%.txt}.log" 2>&1
}

for s in 0 1 2; do
  if [[ ! -s "$CNT/fc_s${s}.txt.summary" ]]; then
    echo "[count] featureCounts -s $s"
    fc "$CNT/fc_s${s}.txt" -s "$s"
  fi
done

"$PY" pipeline/infer_strand.py "$CNT" "$OUT"
s=$(cat "$OUT/strandedness_call.txt")
if [[ ! -s "$CNT/fc_s${s}_Q10.txt.summary" ]]; then
  echo "[count] featureCounts -s $s -Q 10"
  fc "$CNT/fc_s${s}_Q10.txt" -s "$s" -Q 10
fi
echo "[count] done; strandedness call: -s $s"
