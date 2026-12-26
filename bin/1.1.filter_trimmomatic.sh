#!/usr/bin/env bash
# Independent single-end treatments: Trimmomatic 0.39
# Run with Bash from any directory. Use --check to inspect inputs without writing.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
meta="$root/metadata/Qmacdougallii_79ind_metadata.csv"
data=${QMACD_DATA_DIR:-"$root/data"}
out="$data/1.1.filter"
die() { echo "$*" >&2; exit 1; }
[[ $# == 0 || ( $# == 1 && ${1:-} == --check ) ]] || die "Usage: $0 [--check]"

# Read IDs in CSV order. Validate before starting any external analysis.
ids=$(python3 - "$meta" <<'PY'
import csv, re, sys
with open(sys.argv[1], encoding="utf-8-sig", newline="") as stream:
    table = csv.DictReader(stream, strict=True)
    if (table.fieldnames or []).count("VCF_ID") != 1:
        sys.exit("Expected one VCF_ID column")
    ids = [row["VCF_ID"] for row in table]
if len(ids) != 79 or len(set(ids)) != 79 or any(
        not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", x or "") for x in ids):
    sys.exit("Expected 79 unique, nonempty sample IDs in VCF_ID")
print("\n".join(ids))
PY
)
samples=()
inputs=()
shopt -s nullglob
while IFS= read -r id; do
  samples+=("$id")
  matches=("$data/raw/${id}_"*.fastq "$data/raw/${id}_"*.fastq.gz)
  for file in "$data/raw/$id.fastq" "$data/raw/$id.fastq.gz"; do
    if [[ -e $file || -L $file ]]; then matches+=("$file"); fi
  done
  [[ ${#matches[@]} == 1 ]] || die "Expected one raw FASTQ for $id, found ${#matches[@]}"
  [[ -f ${matches[0]} && -r ${matches[0]} && -s ${matches[0]} ]] || die "Unavailable: ${matches[0]}"
  inputs+=("${matches[0]}")
done <<< "$ids"
echo "Validated ${#samples[@]} samples and ${#inputs[@]} input files."
jar=${TRIMMOMATIC_JAR:-"$root/bin/software/Trimmomatic-0.39/trimmomatic-0.39.jar"}
[[ -r $jar ]] || die "Set TRIMMOMATIC_JAR to the Trimmomatic 0.39 JAR."
command -v java >/dev/null || die "Java not found."
[[ $# == 0 ]] || exit 0
# Refuse existing results (including broken links) before writing anything.
mkdir -p "$out"
for id in "${samples[@]}"; do
  for trim in 01 02 03; do
    for file in "$out/$id.trim$trim.fastq" "$out/$id.trim$trim.fastq.gz"; do
      [[ ! -e $file && ! -L $file ]] || die "Already exists: $file"
    done
  done
done
for i in "${!samples[@]}"; do
  id=${samples[i]}
  cmd=(java -jar "$jar" SE -threads "${TRIM_THREADS:-10}" -phred33 "${inputs[i]}")
  # T01: lax; T02: intermediate; T03: stringent. Each starts from the raw reads.
  "${cmd[@]}" "$out/$id.trim01.fastq.gz" LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 CROP:140 HEADCROP:10 MINLEN:100
  "${cmd[@]}" "$out/$id.trim02.fastq.gz" SLIDINGWINDOW:4:20 CROP:120 HEADCROP:20 MINLEN:100
  "${cmd[@]}" "$out/$id.trim03.fastq.gz" LEADING:30 TRAILING:30 SLIDINGWINDOW:4:30 CROP:140 HEADCROP:10 MINLEN:80
done
