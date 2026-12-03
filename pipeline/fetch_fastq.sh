#!/usr/bin/env bash
# Download the FASTQ files of one sample from ENA: md5-checked, resumed and retried on the
# transient connection resets / HTTP 5xx seen through the proxy (T1).
#
# SAMPLE_ID is a run (SRR/ERR/DRR...) or an experiment (SRX/ERX/DRX...). An experiment can have
# several runs; all of them belong to the sample. Layout comes from ENA's library_layout
# (override with LAYOUT=PAIRED|SINGLE); all runs of a sample must have the same layout.
#
# Writes FQ_DIR/<ID>.manifest.tsv  (run, layout, mate 1/2 or 0 for single-end, local path, md5),
# runs sorted by accession, mate 1 before mate 2. Files that already have the right md5 are kept.
#
# Usage: pipeline/fetch_fastq.sh SAMPLE_ID [FQ_DIR]        (default FQ_DIR: data/fastq)
set -euo pipefail

ID="$1"; FQ_DIR="${2:-${FQ_DIR:-data/fastq}}"
TRIES="${FETCH_TRIES:-8}"
mkdir -p "$FQ_DIR"
man="$FQ_DIR/${ID}.manifest.tsv"

md5_of() { md5sum "$1" | cut -d' ' -f1; }

# One fetch per sample at a time (a prefetch and run_sample may ask for the same sample):
# a second caller waits here, then finds the files ready via the manifest check below.
exec 9> "$FQ_DIR/${ID}.lock"
flock 9

# Already fetched (e.g. by a prefetch): every file in the manifest still has its md5 -> done.
if [[ -s "$man" ]]; then
  ok=1
  while IFS=$'\t' read -r _run _layout _mate path md5; do
    [[ -s "$path" && "$(md5_of "$path")" == "$md5" ]] || { ok=0; break; }
  done < "$man"
  if [[ $ok -eq 1 ]]; then echo "[$ID] all files present, md5 ok (manifest)"; exit 0; fi
fi

# ENA file report (retried; curl -f prints nothing on HTTP errors; a report without data rows,
# seen once as a transient API answer, counts as a failed attempt too)
api="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ID}&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_md5&format=tsv"
report=""
for ((k = 1; k <= 6; k++)); do
  if report=$(curl -fsSL "$api") && [[ "$(tail -n +2 <<< "$report" | grep -c .)" -gt 0 ]]; then
    break
  fi
  echo "[$ID] ENA file report: attempt $k failed or empty" >&2; report=""; sleep $((20 * k))
done
[[ -n "$report" ]] || { echo "[$ID] no usable ENA file report after 6 attempts" >&2; exit 1; }

rows=()        # run \t layout \t mate \t url \t md5
layouts=()
while IFS=$'\t' read -r run layout urls md5s; do
  [[ -z "$run" ]] && continue
  layout="${LAYOUT:-$layout}"
  layouts+=("$layout")
  IFS=';' read -r -a U <<< "$urls"
  IFS=';' read -r -a M <<< "$md5s"
  if [[ "$layout" == "PAIRED" ]]; then
    for mate in 1 2; do
      hit=""
      for k in "${!U[@]}"; do [[ "${U[$k]}" =~ _${mate}\.fastq\.gz$ ]] && hit=$k; done
      [[ -n "$hit" ]] || { echo "[$ID] $run: no _${mate} file in: $urls" >&2; exit 1; }
      rows+=("$run"$'\t'PAIRED$'\t'"$mate"$'\t'"${U[$hit]}"$'\t'"${M[$hit]}")
    done
  elif [[ "$layout" == "SINGLE" ]]; then
    hit=""
    for k in "${!U[@]}"; do [[ "${U[$k]}" =~ _[12]\.fastq\.gz$ ]] || hit=$k; done
    if [[ -z "$hit" && "${#U[@]}" -eq 1 ]]; then hit=0; fi
    [[ -n "$hit" ]] || { echo "[$ID] $run: cannot pick the single-end file in: $urls" >&2; exit 1; }
    rows+=("$run"$'\t'SINGLE$'\t'0$'\t'"${U[$hit]}"$'\t'"${M[$hit]}")
  else
    echo "[$ID] $run: unknown layout '$layout'" >&2; exit 1
  fi
done < <(tail -n +2 <<< "$report" | sort -k1,1)

[[ "${#rows[@]}" -gt 0 ]] || { echo "[$ID] ENA lists no FASTQ files" >&2; exit 1; }
if [[ "$(printf '%s\n' "${layouts[@]}" | sort -u | wc -l)" -ne 1 ]]; then
  echo "[$ID] runs have different layouts: ${layouts[*]}" >&2; exit 1
fi

download() {  # download URL DEST MD5 ; resume partial files, drop complete-but-wrong ones
  local url="$1" dest="$2" md5="$3" k rc
  for ((k = 1; k <= TRIES; k++)); do
    if [[ -s "$dest" && "$(md5_of "$dest")" == "$md5" ]]; then return 0; fi
    echo "[$ID] downloading $(basename "$dest") (attempt $k)"
    rc=0; curl -fL -sS --connect-timeout 60 -C - -o "$dest" "https://${url}" || rc=$?
    if [[ -s "$dest" && "$(md5_of "$dest")" == "$md5" ]]; then return 0; fi
    # finished (0), or 'range not satisfiable' (33/22 on a complete file): content is wrong
    if [[ $rc -eq 0 || $rc -eq 33 ]]; then rm -f "$dest"; fi
    echo "[$ID] attempt $k failed (curl exit $rc)" >&2
    sleep $((15 * k))
  done
  return 1
}

tmp="$man.tmp"; : > "$tmp"
for row in "${rows[@]}"; do
  IFS=$'\t' read -r run layout mate url md5 <<< "$row"
  dest="$FQ_DIR/$(basename "$url")"
  download "$url" "$dest" "$md5" || { echo "[$ID] giving up on $(basename "$dest")" >&2; exit 1; }
  echo "[$ID] md5 ok: $(basename "$dest") ($(du -h "$dest" | cut -f1))"
  printf '%s\t%s\t%s\t%s\t%s\n' "$run" "$layout" "$mate" "$dest" "$md5" >> "$tmp"
done
mv "$tmp" "$man"
