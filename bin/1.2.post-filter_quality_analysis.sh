#!/usr/bin/env bash
# Post-trimming quality: FastQC 0.11.9 and MultiQC 1.18
# Run with Bash from any directory. Use --check to inspect inputs without writing.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
meta="$root/metadata/Qmacdougallii_79ind_metadata.csv"
data=${QMACD_DATA_DIR:-"$root/data"}
out="$data/1.2.post-filter_quality_analysis"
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
  for trim in 01 02 03; do
    stem="$data/1.1.filter/$id.trim$trim"
    matches=()
    for file in "$stem.fastq" "$stem.fastq.gz"; do
      if [[ -e $file || -L $file ]]; then matches+=("$file"); fi
    done
    [[ ${#matches[@]} == 1 ]] || die "Expected one FASTQ for $stem"
    [[ -f ${matches[0]} && -r ${matches[0]} && -s ${matches[0]} ]] || die "Unavailable: ${matches[0]}"
    inputs+=("${matches[0]}")
  done
done <<< "$ids"
echo "Validated ${#samples[@]} samples and ${#inputs[@]} input files."
fastqc=${FASTQC:-"$root/bin/software/FastQC/fastqc"}
if [[ ! -x $fastqc && -z ${FASTQC:-} ]]; then fastqc=fastqc; fi
command -v "$fastqc" >/dev/null || die "Set FASTQC or install FastQC on PATH."
command -v multiqc >/dev/null || die "Activate the MultiQC 1.18 environment."
[[ $# == 0 ]] || exit 0
# Refuse existing results (including broken links) before writing anything.
mkdir -p "$out"
[[ ! -e $out/multiqc && ! -L $out/multiqc ]] || die "Already exists: $out/multiqc"
reports=()
for file in "${inputs[@]}"; do
  name=${file##*/}
  report="$out/${name%.fastq*}_fastqc"
  for target in "$report.zip" "$report.html" "$report"; do
    [[ ! -e $target && ! -L $target ]] || die "Already exists: $target"
  done
  reports+=("$report.zip")
done
"$fastqc" --noextract --threads "${FASTQC_THREADS:-4}" --outdir "$out" "${inputs[@]}"
for zip in "${reports[@]}"; do
  [[ -s $zip && -s ${zip%.zip}.html ]] || die "Incomplete FastQC output: $zip"
done
echo "FastQC: ${#reports[@]} report pairs."
# Only aggregate this run's reports, never unrelated files in the directory.
multiqc --fullnames --fn_as_s_name -o "$out/multiqc" "${reports[@]}"
summary="$out/multiqc/multiqc_data/multiqc_fastqc.txt"
[[ -s $out/multiqc/multiqc_report.html && -s $summary ]] || die "Missing MultiQC output"
python3 - "$summary" "${reports[@]}" <<'PY'
import csv, pathlib, sys
with open(sys.argv[1], newline="") as f:
    names = [r["Sample"] for r in csv.DictReader(f, delimiter="\t")]
if sorted(names) != sorted(pathlib.Path(p).name for p in sys.argv[2:]):
    sys.exit("MultiQC report IDs differ from the expected sample/treatment pairs")
print(f"MultiQC: {len(names)} sample/treatment pairs verified.")
PY
