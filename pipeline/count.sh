#!/usr/bin/env bash
# featureCounts for all samples at -s 0, 1 and 2, strandedness call, then a MAPQ>=10 count
# at the called strandedness (hcp2/hcp3 are near-identical paralogs; see CLAUDE.md).
#
# Differences from the earlier Colab run (fastq_url_fixed notebook):
#   -t gene,pseudogene     RefSeq marks tssC2 (PP_4075), vgrG2 (PP_4083), hcp4 (PP_0655) ...
#                          as 'pseudogene' features; '-t gene' silently dropped them.
#   --extraAttributes      old_locus_tag (PP_xxxx) and Name are carried into the table.
#   -s 0/1/2               the earlier run used -s 0 without checking the library type.
# Single-end studies: layout is read from each sample's flagstat ('paired in sequencing' = 0);
# the pair options (-p --countReadPairs -B -C) are then left out. All samples of a study must
# have the same layout.
#
# Usage: pipeline/count.sh SAMPLES_TSV OUT_DIR [REF_DIR]
#   env STRAND_EXCLUDE=SAMPLE[,SAMPLE...]  leave those samples out of the strandedness consensus
#   (for a run already shown to be bad on other grounds; see pipeline/infer_strand.py).
set -euo pipefail

SAMPLES="$1"; OUT="$2"; REF_DIR="${3:-data/reference}"
THREADS="${THREADS:-4}"
PY="${PY:-python3}"
BAM_DIR="data/bam/$(basename "$OUT")"
CNT="$OUT/counts"
mkdir -p "$CNT"

mapfile -t ids < <(tail -n +2 "$SAMPLES" | cut -f1)
bams=(); layouts=()
for id in "${ids[@]}"; do
  b="$BAM_DIR/${id}.bam"
  [[ -s "$b" ]] || { echo "[count] missing BAM: $b" >&2; exit 1; }
  bams+=("$b")
  fs="$OUT/qc/${id}.flagstat.txt"
  [[ -s "$fs" ]] || { echo "[count] missing flagstat: $fs" >&2; exit 1; }
  if [[ "$(awk '/paired in sequencing/ {print $1}' "$fs")" -gt 0 ]]; then layouts+=(PAIRED)
  else layouts+=(SINGLE); fi
done
layout=$(printf '%s\n' "${layouts[@]}" | sort -u)
[[ "$(wc -l <<< "$layout")" -eq 1 ]] || { echo "[count] mixed layouts in $SAMPLES" >&2; exit 1; }
if [[ "$layout" == "PAIRED" ]]; then pair_opts=(-p --countReadPairs -B -C); else pair_opts=(); fi
echo "$layout" > "$CNT/layout.txt"

# A finished count is reused only when it covers exactly the BAMs asked for, in the same order.
# Testing for the output file alone (what this script did until 2026-12-19) silently kept a stale
# table when a study gained samples: the T10 control arms were added to results/HNS_protein and
# the counts still held the four T9 samples.
same_bams() {  # same_bams FILE -> 0 when FILE's sample columns are exactly "${bams[@]}"
  local f="$1"
  [[ -s "$f" && -s "${f}.summary" ]] || return 1
  [[ "$(awk -F'\t' '$1 == "Geneid" {for (i = 1; i <= NF; i++) if ($i ~ /\.bam$/) print $i; exit}' "$f")" \
     == "$(printf '%s\n' "${bams[@]}")" ]]
}

fc() {  # fc OUTFILE extra-args...
  local out="$1"; shift
  featureCounts -T "$THREADS" "${pair_opts[@]}" \
    -t gene,pseudogene -g locus_tag --extraAttributes old_locus_tag,Name,gene_biotype \
    -a "$REF_DIR/annotation.gff" -o "$out" "$@" "${bams[@]}" > "${out%.txt}.log" 2>&1
}

for s in 0 1 2; do
  if ! same_bams "$CNT/fc_s${s}.txt"; then
    echo "[count] featureCounts -s $s"
    fc "$CNT/fc_s${s}.txt" -s "$s"
  fi
done

"$PY" pipeline/infer_strand.py "$CNT" "$OUT" ${STRAND_EXCLUDE:+--exclude "$STRAND_EXCLUDE"}
s=$(cat "$OUT/strandedness_call.txt")
if ! same_bams "$CNT/fc_s${s}_Q10.txt"; then
  echo "[count] featureCounts -s $s -Q 10"
  fc "$CNT/fc_s${s}_Q10.txt" -s "$s" -Q 10
fi
# stranded: the opposite strand at MAPQ >= 10 too (antisense counts of near-identical paralogs)
if [[ "$s" != "0" ]]; then
  a=$((3 - s))
  if ! same_bams "$CNT/fc_s${a}_Q10.txt"; then
    echo "[count] featureCounts -s $a -Q 10 (antisense)"
    fc "$CNT/fc_s${a}_Q10.txt" -s "$a" -Q 10
  fi
fi
echo "[count] done; strandedness call: -s $s"
