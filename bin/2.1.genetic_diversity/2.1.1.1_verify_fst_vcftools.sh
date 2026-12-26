#!/usr/bin/env bash

set -euo pipefail


# ============================================================
# Independent WC84 FST verification with VCFtools
# Quercus macdougallii
#
# Input:
#   T01 master VCF
#   79 individuals
#   5,385 biallelic SNPs
#
# Purpose:
#   independently verify hierfstat WC84 estimates using
#   VCFtools --weir-fst-pop.
# ============================================================


REPO_ROOT="$(
  cd "$(dirname "${BASH_SOURCE[0]}")/../.." &&
  pwd
)"


VCF="${REPO_ROOT}/data/1.3.assembly_variant_calling/filtered/qmacd_T01_qrob_NS79_biallelic_SNPs.vcf"

METADATA="${REPO_ROOT}/metadata/Qmacdougallii_79ind_metadata.csv"

OUTDIR="${REPO_ROOT}/results/genetic_diversity/audit_T01_5385/vcftools_FST"

POPDIR="${OUTDIR}/population_lists"

mkdir -p "${POPDIR}"
mkdir -p "${OUTDIR}"


# ============================================================
# Software
# ============================================================

if ! command -v vcftools >/dev/null 2>&1; then
  echo "ERROR: vcftools not found in PATH." >&2
  exit 1
fi


# ============================================================
# Generate population files from canonical metadata
# ============================================================

python3 - "${METADATA}" "${POPDIR}" <<'PY'
import csv
import sys
from pathlib import Path

metadata_file = Path(sys.argv[1])
outdir = Path(sys.argv[2])

site_order = [
    "CZ",
    "MT",
    "CY",
    "MB",
    "MC",
    "LS",
    "IT",
    "CR",
    "PZ",
]

sites = {site: [] for site in site_order}
zones = {}

with metadata_file.open(newline="") as handle:
    reader = csv.DictReader(handle)

    required = {
        "VCF_ID",
        "SITE_ORDER_NS",
        "ZONE",
    }

    missing = required - set(reader.fieldnames or [])

    if missing:
        raise SystemExit(
            "Missing metadata columns: "
            + ", ".join(sorted(missing))
        )

    for row in reader:
        sample = row["VCF_ID"]
        site_order_ns = row["SITE_ORDER_NS"]
        zone = row["ZONE"]

        site = "".join(
            c for c in site_order_ns
            if not c.isdigit()
        )

        if site not in sites:
            raise SystemExit(
                f"Unexpected site: {site}"
            )

        sites[site].append(sample)
        zones.setdefault(zone, []).append(sample)


for site, samples in sites.items():
    path = outdir / f"{site}.txt"
    path.write_text(
        "\n".join(samples) + "\n"
    )


for zone, samples in zones.items():
    path = outdir / f"{zone}.txt"
    path.write_text(
        "\n".join(samples) + "\n"
    )


print("Population files:")
for site in site_order:
    print(
        f"  {site}: {len(sites[site])}"
    )

print("Geographic sectors:")
for zone, samples in zones.items():
    print(
        f"  {zone}: {len(samples)}"
    )
PY


# ============================================================
# Global FST across nine sites
# ============================================================

GLOBAL_ARGS=()

for SITE in CZ MT CY MB MC LS IT CR PZ; do
  GLOBAL_ARGS+=(
    --weir-fst-pop "${POPDIR}/${SITE}.txt"
  )
done


vcftools \
  --vcf "${VCF}" \
  "${GLOBAL_ARGS[@]}" \
  --out "${OUTDIR}/global_9sites" \
  2>&1 |
  tee "${OUTDIR}/global_9sites.log"


# ============================================================
# Pairwise FST among nine sites
# ============================================================

SITES=(
  CZ MT CY MB MC LS IT CR PZ
)


SUMMARY="${OUTDIR}/pairwise_FST_summary.tsv"

printf \
  "population_1\tpopulation_2\tmean_FST\tweighted_FST\n" \
  > "${SUMMARY}"


for (( i=0; i<${#SITES[@]}-1; i++ )); do

  for (( j=i+1; j<${#SITES[@]}; j++ )); do

    P1="${SITES[$i]}"
    P2="${SITES[$j]}"

    PREFIX="${OUTDIR}/${P1}_vs_${P2}"
    LOG="${PREFIX}.log"

    echo
    echo "========================================"
    echo "${P1} vs ${P2}"
    echo "========================================"

    vcftools \
      --vcf "${VCF}" \
      --weir-fst-pop "${POPDIR}/${P1}.txt" \
      --weir-fst-pop "${POPDIR}/${P2}.txt" \
      --out "${PREFIX}" \
      2>&1 |
      tee "${LOG}"


    MEAN_FST="$(
      sed -n \
        's/^Weir and Cockerham mean Fst estimate: //p' \
        "${LOG}" |
      tail -1
    )"

    WEIGHTED_FST="$(
      sed -n \
        's/^Weir and Cockerham weighted Fst estimate: //p' \
        "${LOG}" |
      tail -1
    )"


    printf \
      "%s\t%s\t%s\t%s\n" \
      "${P1}" \
      "${P2}" \
      "${MEAN_FST}" \
      "${WEIGHTED_FST}" \
      >> "${SUMMARY}"

  done
done


# ============================================================
# NORTH vs SOUTH
# ============================================================

if [[ -f "${POPDIR}/NORTH.txt" && -f "${POPDIR}/SOUTH.txt" ]]; then

  vcftools \
    --vcf "${VCF}" \
    --weir-fst-pop "${POPDIR}/NORTH.txt" \
    --weir-fst-pop "${POPDIR}/SOUTH.txt" \
    --out "${OUTDIR}/NORTH_vs_SOUTH" \
    2>&1 |
    tee "${OUTDIR}/NORTH_vs_SOUTH.log"

else

  echo
  echo "WARNING: NORTH.txt and/or SOUTH.txt not found."

fi


# ============================================================
# Final
# ============================================================

echo
echo "========================================"
echo "VCFtools FST verification complete"
echo "========================================"

echo
echo "Pairwise summary:"
column -t -s $'\t' "${SUMMARY}"

echo
echo "Outputs:"
echo "${OUTDIR}"
