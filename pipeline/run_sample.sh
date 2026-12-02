#!/usr/bin/env bash
# One sample: ENA download (md5-checked; pipeline/fetch_fastq.sh) -> fastp -> Bowtie2
# --very-sensitive -> sorted, indexed BAM + QC files. Paired-end settings are the same as in the
# earlier Colab run; single-end uses the same tools and flags without the mate options.
#
# SAMPLE_ID may be a run (SRR...) or an experiment (SRX...). All runs of an experiment form one
# sample: each run is trimmed separately (QC: qc/<ID>.<RUN>.fastp.*), then all trimmed files are
# aligned together into one BAM. With a single run the QC files are qc/<ID>.fastp.* as before.
#
# Idempotent: if the BAM, its index and flagstat exist, the sample is skipped.
# Raw and trimmed FASTQ are deleted after success (set KEEP_FASTQ=1 to keep them).
# FETCH_ONLY=1: download and md5-check the FASTQ, then stop (prefetching the next sample).
#
# Usage: pipeline/run_sample.sh SAMPLE_ID OUT_DIR [REF_DIR]
#   BAMs go to data/bam/<basename OUT_DIR>/ (git-ignored); QC files to OUT_DIR/qc/.
# Test/offline use: LOCAL_FASTQ_DIR=/path with ID_1.fastq.gz + ID_2.fastq.gz (paired-end) or
#   ID.fastq.gz (single-end) skips ENA.
set -euo pipefail

ID="$1"; OUT="$2"; REF_DIR="${3:-data/reference}"
THREADS="${THREADS:-4}"
FQ_DIR="${FQ_DIR:-data/fastq}"
BAM_DIR="data/bam/$(basename "$OUT")"   # BAMs are large: kept under data/ (git-ignored)
QC_DIR="$OUT/qc"
QW="data/qc_tmp/$(basename "$OUT")"     # QC files are written here and moved to QC_DIR when
mkdir -p "$FQ_DIR" "$BAM_DIR" "$QC_DIR" "$QW"   # the sample is finished (flagstat last)

bam="$BAM_DIR/${ID}.bam"
if [[ -s "$bam" && -s "$bam.bai" && -s "$QC_DIR/${ID}.flagstat.txt" ]]; then
  echo "[$ID] already done, skipping"; exit 0
fi

# 1) FASTQ -> manifest: run, layout, mate (1/2, 0 = single-end), path, md5
man="$FQ_DIR/${ID}.manifest.tsv"
if [[ -n "${LOCAL_FASTQ_DIR:-}" ]]; then
  if [[ -s "$LOCAL_FASTQ_DIR/${ID}_1.fastq.gz" ]]; then
    for m in 1 2; do cp -n "$LOCAL_FASTQ_DIR/${ID}_${m}.fastq.gz" "$FQ_DIR/"; done
    printf '%s\tPAIRED\t%s\t%s\t-\n' "$ID" 1 "$FQ_DIR/${ID}_1.fastq.gz" "$ID" 2 \
      "$FQ_DIR/${ID}_2.fastq.gz" > "$man"
  else
    cp -n "$LOCAL_FASTQ_DIR/${ID}.fastq.gz" "$FQ_DIR/"
    printf '%s\tSINGLE\t0\t%s\t-\n' "$ID" "$FQ_DIR/${ID}.fastq.gz" > "$man"
  fi
else
  bash pipeline/fetch_fastq.sh "$ID" "$FQ_DIR"
fi
[[ "${FETCH_ONLY:-0}" == "1" ]] && exit 0

mapfile -t runs < <(cut -f1 "$man" | uniq)
layout=$(cut -f2 "$man" | sort -u)
[[ "$layout" == "PAIRED" || "$layout" == "SINGLE" ]] || { echo "[$ID] bad layout: $layout" >&2; exit 1; }
fq() { awk -F'\t' -v r="$1" -v m="$2" '$1==r && $3==m {print $4}' "$man"; }

# 2) fastp per run (same flags as the Colab run for paired-end)
trimmed1=(); trimmed2=(); trimmed0=()
for run in "${runs[@]}"; do
  if [[ "${#runs[@]}" -eq 1 ]]; then q="$QW/${ID}"; else q="$QW/${ID}.${run}"; fi
  if [[ "$layout" == "PAIRED" ]]; then
    t1="$FQ_DIR/${run}_1.trim.fastq.gz"; t2="$FQ_DIR/${run}_2.trim.fastq.gz"
    fastp -i "$(fq "$run" 1)" -I "$(fq "$run" 2)" -o "$t1" -O "$t2" --detect_adapter_for_pe \
          --thread "$THREADS" --json "$q.fastp.json" --html "$q.fastp.html" 2> "$q.fastp.log"
    trimmed1+=("$t1"); trimmed2+=("$t2")
  else
    t0="$FQ_DIR/${run}.trim.fastq.gz"
    fastp -i "$(fq "$run" 0)" -o "$t0" \
          --thread "$THREADS" --json "$q.fastp.json" --html "$q.fastp.html" 2> "$q.fastp.log"
    trimmed0+=("$t0")
  fi
done

# 3) Bowtie2 -> sorted BAM (several runs: comma-separated file lists, one BAM)
join() { local IFS=,; echo "$*"; }
if [[ "$layout" == "PAIRED" ]]; then
  reads=(-1 "$(join "${trimmed1[@]}")" -2 "$(join "${trimmed2[@]}")")
else
  reads=(-U "$(join "${trimmed0[@]}")")
fi
bowtie2 --very-sensitive -p "$THREADS" -x "$REF_DIR/KT2440" "${reads[@]}" \
        2> "$QW/${ID}.bowtie2.log" \
  | samtools sort -@ 2 -m 1G -o "$bam.tmp.bam" -
mv "$bam.tmp.bam" "$bam"
samtools index "$bam"
samtools flagstat "$bam" > "$QW/${ID}.flagstat.txt"
echo "[$ID] $layout, runs: ${runs[*]}; overall alignment: $(tail -n1 "$QW/${ID}.bowtie2.log")"
for f in "$QW/${ID}".*; do                # QC into results/; flagstat (= finished) last
  [[ "$f" == *.flagstat.txt ]] || mv -f "$f" "$QC_DIR/"
done
mv -f "$QW/${ID}.flagstat.txt" "$QC_DIR/"

# 4) free disk
if [[ "${KEEP_FASTQ:-0}" != "1" ]]; then
  cut -f4 "$man" | xargs rm -f
  rm -f "${trimmed1[@]}" "${trimmed2[@]}" "${trimmed0[@]}" "$man"
fi
echo "[$ID] done -> $bam"
