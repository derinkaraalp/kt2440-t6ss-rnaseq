#!/usr/bin/env bash
# One paired-end sample: ENA download (md5-checked) -> fastp -> Bowtie2 --very-sensitive
# -> sorted, indexed BAM + QC files. Same settings as the earlier Colab run.
# Idempotent: if the BAM, its index and flagstat exist, the sample is skipped.
# Raw and trimmed FASTQ are deleted after success (set KEEP_FASTQ=1 to keep them).
#
# Usage: pipeline/run_sample.sh SRR_ID OUT_DIR [REF_DIR]
#   OUT_DIR gets bam/ and qc/ ; FASTQ go to data/fastq/ (git-ignored).
# Test/offline use: LOCAL_FASTQ_DIR=/path with SRR_1.fastq.gz and SRR_2.fastq.gz skips ENA.
set -euo pipefail

SRR="$1"; OUT="$2"; REF_DIR="${3:-data/reference}"
THREADS="${THREADS:-4}"
FQ_DIR="${FQ_DIR:-data/fastq}"
BAM_DIR="data/bam/$(basename "$OUT")"   # BAMs are large: kept under data/ (git-ignored)
QC_DIR="$OUT/qc"
mkdir -p "$FQ_DIR" "$BAM_DIR" "$QC_DIR"

bam="$BAM_DIR/${SRR}.bam"
if [[ -s "$bam" && -s "$bam.bai" && -s "$QC_DIR/${SRR}.flagstat.txt" ]]; then
  echo "[$SRR] already done, skipping"; exit 0
fi

r1="$FQ_DIR/${SRR}_1.fastq.gz"; r2="$FQ_DIR/${SRR}_2.fastq.gz"

# 1) FASTQ
if [[ -n "${LOCAL_FASTQ_DIR:-}" ]]; then
  cp -n "$LOCAL_FASTQ_DIR/${SRR}_1.fastq.gz" "$r1"
  cp -n "$LOCAL_FASTQ_DIR/${SRR}_2.fastq.gz" "$r2"
else
  report=$(curl -fsSL --retry 5 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${SRR}&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" \
    | tail -n +2)
  IFS=$'\t' read -r _acc urls md5s <<< "$report"
  IFS=';' read -r -a all_urls <<< "$urls"
  IFS=';' read -r -a all_md5 <<< "$md5s"
  url_arr=(); md5_arr=()                     # keep only the _1/_2 mates (ENA may add an unpaired file)
  for k in "${!all_urls[@]}"; do
    if [[ "${all_urls[$k]}" =~ _[12]\.fastq\.gz$ ]]; then
      url_arr+=("${all_urls[$k]}"); md5_arr+=("${all_md5[$k]}")
    fi
  done
  if [[ "${#url_arr[@]}" -ne 2 ]]; then
    echo "[$SRR] expected _1/_2 FASTQ files from ENA, got: $urls" >&2; exit 1
  fi
  for i in 0 1; do
    dest="$FQ_DIR/$(basename "${url_arr[$i]}")"
    if [[ ! -s "$dest" ]] || [[ "$(md5sum "$dest" | cut -d' ' -f1)" != "${md5_arr[$i]}" ]]; then
      echo "[$SRR] downloading $(basename "$dest")"
      curl -fL --retry 5 --retry-delay 15 -C - -o "$dest" "https://${url_arr[$i]}"
    fi
    actual=$(md5sum "$dest" | cut -d' ' -f1)
    [[ "$actual" == "${md5_arr[$i]}" ]] || { echo "[$SRR] md5 mismatch: $dest" >&2; exit 1; }
    echo "[$SRR] md5 ok: $(basename "$dest") ($(du -h "$dest" | cut -f1))"
  done
fi

# 2) fastp (same flags as the Colab run)
t1="$FQ_DIR/${SRR}_1.trim.fastq.gz"; t2="$FQ_DIR/${SRR}_2.trim.fastq.gz"
fastp -i "$r1" -I "$r2" -o "$t1" -O "$t2" --detect_adapter_for_pe --thread "$THREADS" \
      --json "$QC_DIR/${SRR}.fastp.json" --html "$QC_DIR/${SRR}.fastp.html" \
      2> "$QC_DIR/${SRR}.fastp.log"

# 3) Bowtie2 -> sorted BAM
bowtie2 --very-sensitive -p "$THREADS" -x "$REF_DIR/KT2440" -1 "$t1" -2 "$t2" \
        2> "$QC_DIR/${SRR}.bowtie2.log" \
  | samtools sort -@ 2 -m 1G -o "$bam.tmp.bam" -
mv "$bam.tmp.bam" "$bam"
samtools index "$bam"
samtools flagstat "$bam" > "$QC_DIR/${SRR}.flagstat.txt"
echo "[$SRR] overall alignment: $(tail -n1 "$QC_DIR/${SRR}.bowtie2.log")"

# 4) free disk
if [[ "${KEEP_FASTQ:-0}" != "1" ]]; then
  rm -f "$r1" "$r2" "$t1" "$t2"
fi
echo "[$SRR] done -> $bam"
