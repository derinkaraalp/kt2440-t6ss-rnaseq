#!/usr/bin/env bash
# Download the P. putida KT2440 reference (RefSeq GCF_000007565.2, chromosome NC_002947.4),
# verify md5 sums, and build the Bowtie2 index. Idempotent: finished steps are skipped.
#
# Usage: pipeline/get_reference.sh [REF_DIR]        (default: data/reference)
# Offline/test use: put genome.fna and annotation.gff in REF_DIR yourself; download is skipped.
set -euo pipefail

REF_DIR="${1:-data/reference}"
ASM="GCF_000007565.2_ASM756v2"
BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/007/565/${ASM}"
mkdir -p "$REF_DIR"
cd "$REF_DIR"

fetch() {  # fetch URL DEST
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1" && mv "$2.part" "$2"
}

if [[ ! -s genome.fna || ! -s annotation.gff ]]; then
  echo "[ref] downloading ${ASM} from NCBI"
  fetch "${BASE}/md5checksums.txt" md5checksums.txt
  for suffix in genomic.fna.gz genomic.gff.gz; do
    f="${ASM}_${suffix}"
    [[ -s "$f" ]] || fetch "${BASE}/${f}" "$f"
    expected=$(awk -v f="./${f}" '$2==f {print $1}' md5checksums.txt)
    actual=$(md5sum "$f" | cut -d' ' -f1)
    if [[ -z "$expected" || "$expected" != "$actual" ]]; then
      echo "[ref] md5 mismatch for $f (expected '$expected', got '$actual')" >&2
      exit 1
    fi
    echo "[ref] md5 ok: $f"
  done
  gunzip -c "${ASM}_genomic.fna.gz" > genome.fna
  gunzip -c "${ASM}_genomic.gff.gz" > annotation.gff
fi

# Sanity checks: one chromosome NC_002947.4, and RefSeq locus tags with old_locus_tag.
n_seq=$(grep -c '^>' genome.fna)
first=$(grep -m1 '^>' genome.fna | cut -c2- | cut -d' ' -f1)
echo "[ref] sequences: ${n_seq}; first: ${first}"
if [[ "$n_seq" -ne 1 ]] || [[ "$first" != NC_002947* ]]; then
  echo "[ref] WARNING: expected a single NC_002947 sequence" >&2
fi
grep -q 'old_locus_tag=PP_2615' annotation.gff || { echo "[ref] PP_2615 not found in GFF" >&2; exit 1; }

if [[ ! -s KT2440.1.bt2 ]]; then
  echo "[ref] building Bowtie2 index"
  bowtie2-build --threads "${THREADS:-4}" genome.fna KT2440 > bowtie2_build.log 2>&1
fi
samtools faidx genome.fna
echo "[ref] ready: $(pwd)/KT2440"
