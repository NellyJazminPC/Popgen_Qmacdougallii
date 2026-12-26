#!/usr/bin/env bash

set -euo pipefail


# ============================================================
# Rarefied allelic richness and private allelic richness
# Quercus macdougallii
#
# Software:
#   ADZE 1.0
#
# Canonical dataset:
#   T01 master VCF
#   79 individuals
#   5,385 strictly biallelic SNPs
#   complete genotypes
#   no MAF/MAC filtering
#   no LD pruning
#
# Sampling unit:
#   nine sampling sites
#
# Rarefaction:
#   MAX_G = 6 gene copies
#   (= 3 diploid individuals; limited by IT)
#
# ADZE input:
#   STRUCTURE-like format
#   2 genotype rows per diploid individual
#   non-data columns:
#       1 = VCF_ID
#       2 = SITE
#   GROUP_BY_COL = 2
# ============================================================


# ============================================================
# Paths
# ============================================================

REPO_ROOT="$(
  cd "$(dirname "${BASH_SOURCE[0]}")/../.." &&
  pwd
)"


VCF="${REPO_ROOT}/data/1.3.assembly_variant_calling/filtered/qmacd_T01_qrob_NS79_biallelic_SNPs.vcf"

METADATA="${REPO_ROOT}/metadata/Qmacdougallii_79ind_metadata.csv"

ADZE_BIN="${REPO_ROOT}/tools/ADZE/src/adze-1.0"

OUTDIR="${REPO_ROOT}/results/genetic_diversity/audit_T01_5385/adze_private_allelic_richness"

STRUCTURE_FILE="${OUTDIR}/qmacd_T01_5385_79ind_9sites.structure"

PARAMFILE="${OUTDIR}/qmacd_T01_5385_9sites.paramfile.txt"

R_OUT="${OUTDIR}/adze_allelic_richness.txt"

P_OUT="${OUTDIR}/adze_private_allelic_richness.txt"


mkdir -p "${OUTDIR}"


# ============================================================
# Validate required files
# ============================================================

for FILE in \
  "${VCF}" \
  "${METADATA}" \
  "${ADZE_BIN}"
do

  if [[ ! -f "${FILE}" ]]; then
    echo "ERROR: required file not found:" >&2
    echo "  ${FILE}" >&2
    exit 1
  fi

done


if [[ ! -x "${ADZE_BIN}" ]]; then
  echo "ERROR: ADZE binary is not executable:" >&2
  echo "  ${ADZE_BIN}" >&2
  exit 1
fi


# ============================================================
# Record ADZE binary architecture
# ============================================================

echo "=== ADZE binary ==="
file "${ADZE_BIN}"

echo


# ============================================================
# Prepare STRUCTURE input
#
# Python is used only for deterministic data conversion,
# validation, and export.
#
# Genotypes are represented as allele codes:
#   0/0 -> row1 0, row2 0
#   0/1 -> row1 0, row2 1
#   1/1 -> row1 1, row2 1
#
# Phasing is irrelevant to the richness calculation.
# ============================================================

python3 - \
  "${VCF}" \
  "${METADATA}" \
  "${STRUCTURE_FILE}" \
<<'PY'
import csv
import re
import sys
from pathlib import Path


vcf_file = Path(sys.argv[1])
metadata_file = Path(sys.argv[2])
output_file = Path(sys.argv[3])


SITE_ORDER = [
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


# ============================================================
# Read metadata
# ============================================================

with metadata_file.open(
    newline="",
    encoding="utf-8"
) as handle:

    reader = csv.DictReader(handle)

    required = {
        "VCF_ID",
        "SITE_ORDER_NS",
    }

    fields = set(
        reader.fieldnames or []
    )

    missing = required - fields

    if missing:
        raise SystemExit(
            "ERROR: metadata missing columns: "
            + ", ".join(sorted(missing))
        )

    metadata_rows = list(reader)


if len(metadata_rows) != 79:
    raise SystemExit(
        f"ERROR: expected 79 metadata rows; "
        f"found {len(metadata_rows)}"
    )


metadata_by_id = {}

for row in metadata_rows:

    sample = row["VCF_ID"].strip()

    site_order_ns = row[
        "SITE_ORDER_NS"
    ].strip()

    site = re.sub(
        r"^[0-9]+",
        "",
        site_order_ns
    )

    if site not in SITE_ORDER:
        raise SystemExit(
            f"ERROR: unexpected site {site} "
            f"for sample {sample}"
        )

    if sample in metadata_by_id:
        raise SystemExit(
            f"ERROR: duplicate metadata ID: {sample}"
        )

    metadata_by_id[sample] = site


# ============================================================
# Read VCF
# ============================================================

samples = None
locus_names = []
genotypes_by_sample = {}


with vcf_file.open(
    encoding="utf-8"
) as handle:

    for line in handle:

        if line.startswith("##"):
            continue

        if line.startswith("#CHROM"):

            fields = line.rstrip(
                "\n"
            ).split("\t")

            samples = fields[9:]

            if len(samples) != 79:
                raise SystemExit(
                    "ERROR: expected 79 VCF samples; "
                    f"found {len(samples)}"
                )

            if set(samples) != set(
                metadata_by_id
            ):
                only_vcf = sorted(
                    set(samples)
                    - set(metadata_by_id)
                )

                only_metadata = sorted(
                    set(metadata_by_id)
                    - set(samples)
                )

                raise SystemExit(
                    "ERROR: VCF/metadata sample mismatch.\n"
                    f"Only VCF: {only_vcf}\n"
                    f"Only metadata: {only_metadata}"
                )

            genotypes_by_sample = {
                sample: []
                for sample in samples
            }

            continue


        if line.startswith("#"):
            continue


        if samples is None:
            raise SystemExit(
                "ERROR: VCF header not found."
            )


        fields = line.rstrip(
            "\n"
        ).split("\t")


        if len(fields) != 9 + len(samples):
            raise SystemExit(
                "ERROR: malformed VCF record."
            )


        chrom = fields[0]
        pos = fields[1]
        ref = fields[3]
        alt = fields[4]


        # Strictly biallelic SNP validation.
        if (
            "," in alt
            or len(ref) != 1
            or len(alt) != 1
        ):
            raise SystemExit(
                "ERROR: non-biallelic SNP encountered at "
                f"{chrom}:{pos}"
            )


        locus_name = (
            f"{chrom}_{pos}_{ref}_{alt}"
        )

        locus_names.append(
            locus_name
        )


        format_fields = fields[
            8
        ].split(":")


        try:
            gt_index = format_fields.index(
                "GT"
            )
        except ValueError:
            raise SystemExit(
                "ERROR: GT field absent at "
                f"{chrom}:{pos}"
            )


        for sample, sample_field in zip(
            samples,
            fields[9:]
        ):

            values = sample_field.split(
                ":"
            )

            if gt_index >= len(values):
                raise SystemExit(
                    "ERROR: missing GT value at "
                    f"{chrom}:{pos}, {sample}"
                )


            gt = values[
                gt_index
            ]


            if "." in gt:
                raise SystemExit(
                    "ERROR: missing genotype at "
                    f"{chrom}:{pos}, {sample}"
                )


            alleles = re.split(
                r"[/|]",
                gt
            )


            if len(alleles) != 2:
                raise SystemExit(
                    "ERROR: expected diploid genotype at "
                    f"{chrom}:{pos}, {sample}: {gt}"
                )


            if not all(
                allele in {"0", "1"}
                for allele in alleles
            ):
                raise SystemExit(
                    "ERROR: unexpected allele code at "
                    f"{chrom}:{pos}, {sample}: {gt}"
                )


            genotypes_by_sample[
                sample
            ].append(
                tuple(alleles)
            )


# ============================================================
# Final VCF validations
# ============================================================

if len(locus_names) != 5385:
    raise SystemExit(
        "ERROR: expected 5,385 loci; "
        f"found {len(locus_names)}"
    )


if len(set(locus_names)) != 5385:
    raise SystemExit(
        "ERROR: locus names are not unique."
    )


for sample in samples:

    if len(
        genotypes_by_sample[sample]
    ) != 5385:

        raise SystemExit(
            "ERROR: genotype count mismatch for "
            f"{sample}"
        )


# ============================================================
# Canonical individual ordering
#
# Sites:
# CZ -> MT -> CY -> MB -> MC -> LS -> IT -> CR -> PZ
#
# Within each site:
# retain original VCF order.
# ============================================================

sample_index = {
    sample: i
    for i, sample in enumerate(samples)
}


ordered_samples = sorted(
    samples,
    key=lambda sample: (
        SITE_ORDER.index(
            metadata_by_id[sample]
        ),
        sample_index[sample],
    )
)


site_counts = {
    site: 0
    for site in SITE_ORDER
}


for sample in ordered_samples:
    site_counts[
        metadata_by_id[sample]
    ] += 1


expected_counts = {
    "CZ": 10,
    "MT": 10,
    "CY": 10,
    "MB": 10,
    "MC": 10,
    "LS": 4,
    "IT": 3,
    "CR": 10,
    "PZ": 12,
}


if site_counts != expected_counts:
    raise SystemExit(
        "ERROR: unexpected site sample sizes:\n"
        f"{site_counts}"
    )


# ============================================================
# Write ADZE STRUCTURE-format file
#
# First row:
#   locus names only
#
# Each diploid individual:
#   two consecutive genotype rows
#
# Non-data columns:
#   VCF_ID SITE
# ============================================================

with output_file.open(
    "w",
    encoding="utf-8"
) as out:

    out.write(
        "\t".join(
            locus_names
        )
        + "\n"
    )


    for sample in ordered_samples:

        site = metadata_by_id[
            sample
        ]

        genotypes = genotypes_by_sample[
            sample
        ]


        allele_row_1 = [
            gt[0]
            for gt in genotypes
        ]

        allele_row_2 = [
            gt[1]
            for gt in genotypes
        ]


        out.write(
            "\t".join(
                [
                    sample,
                    site,
                    *allele_row_1,
                ]
            )
            + "\n"
        )


        out.write(
            "\t".join(
                [
                    sample,
                    site,
                    *allele_row_2,
                ]
            )
            + "\n"
        )


# ============================================================
# Report
# ============================================================

print(
    "STRUCTURE file created successfully."
)

print(
    f"Individuals: {len(ordered_samples)}"
)

print(
    f"Data lines: {2 * len(ordered_samples)}"
)

print(
    f"Loci: {len(locus_names)}"
)

print(
    "Sites:"
)

for site in SITE_ORDER:
    print(
        f"  {site}: {site_counts[site]}"
    )

print(
    f"Output: {output_file}"
)
PY


# ============================================================
# Validate generated file dimensions
#
# Header:
#   5,385 columns
#
# Data rows:
#   2 metadata columns + 5,385 loci
#   = 5,387 columns
#
# Total file lines:
#   1 header + 158 data
#   = 159
# ============================================================

TOTAL_LINES="$(
  wc -l < "${STRUCTURE_FILE}" |
  tr -d ' '
)"


HEADER_COLS="$(
  awk -F '\t' \
    'NR==1 {print NF; exit}' \
    "${STRUCTURE_FILE}"
)"


DATA_COLS="$(
  awk -F '\t' \
    'NR==2 {print NF; exit}' \
    "${STRUCTURE_FILE}"
)"


if [[ "${TOTAL_LINES}" != "159" ]]; then
  echo "ERROR: expected 159 total lines; found ${TOTAL_LINES}" >&2
  exit 1
fi


if [[ "${HEADER_COLS}" != "5385" ]]; then
  echo "ERROR: expected 5385 header columns; found ${HEADER_COLS}" >&2
  exit 1
fi


if [[ "${DATA_COLS}" != "5387" ]]; then
  echo "ERROR: expected 5387 data columns; found ${DATA_COLS}" >&2
  exit 1
fi


echo
echo "=== STRUCTURE file validation ==="
echo "Total lines:   ${TOTAL_LINES}"
echo "Header loci:   ${HEADER_COLS}"
echo "Data columns:  ${DATA_COLS}"


# ============================================================
# Create ADZE parameter file
# ============================================================

cat > "${PARAMFILE}" <<EOF
# ============================================================
# ADZE 1.0 parameter file
# Quercus macdougallii
# Nine sampling sites
# Rarefaction to six gene copies
# ============================================================

MAX_G 6

DATA_LINES 158

LOCI 5385

NON_DATA_ROWS 1

NON_DATA_COLS 2

GROUP_BY_COL 2

DATA_FILE ${STRUCTURE_FILE}

R_OUT ${R_OUT}

P_OUT ${P_OUT}

COMB 0

MISSING -9

TOLERANCE 1

FULL_R 1

FULL_P 1

FULL_C 0

PRINT_PROGRESS 1
EOF


echo
echo "=== ADZE parameter file ==="
cat "${PARAMFILE}"


# ============================================================
# Run ADZE
# ============================================================

echo
echo "=============================================="
echo "RUNNING ADZE"
echo "=============================================="
echo


"${ADZE_BIN}" \
  "${PARAMFILE}" \
  2>&1 |
  tee "${OUTDIR}/adze_run.log"


# ============================================================
# Final outputs
# ============================================================

echo
echo "=============================================="
echo "ADZE RUN COMPLETE"
echo "=============================================="

echo
echo "Output directory:"
echo "${OUTDIR}"

echo
echo "Files:"
ls -lh "${OUTDIR}"
