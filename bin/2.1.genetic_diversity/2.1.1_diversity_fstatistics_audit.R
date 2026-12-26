#!/usr/bin/env Rscript


# ============================================================
# Genetic diversity and differentiation audit
# Quercus macdougallii
#
# Canonical input:
#   T01 master dataset
#   79 individuals
#   5,385 strictly biallelic SNPs
#   complete genotypes
#   no routine MAF/MAC filter
#   no LD pruning
#
# Statistics:
#
#   Ho / Hs
#     hierfstat::basic.stats()
#
#   Fis by sampling site / geographic sector
#     hierfstat::basic.stats()
#     Nei (1987)
#
#   Global FIS / FST
#     hierfstat::wc()
#     Weir & Cockerham (1984)
#
#   Pairwise FST
#     hierfstat::pairwise.WCfst()
#     Weir & Cockerham (1984)
#
# IMPORTANT:
#   No F statistics are calculated manually.
#
#   Private alleles are intentionally excluded from this audit.
#
#   Pi, Watterson's theta, and Tajima's D are intentionally
#   excluded pending evaluation of callable/invariant sites.
# ============================================================


# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "vcfR",
  "adegenet",
  "hierfstat"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {

  stop(
    paste(
      "Missing required R packages:",
      paste(
        missing_packages,
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


suppressPackageStartupMessages({
  library(vcfR)
  library(adegenet)
  library(hierfstat)
})


# ============================================================
# Repository root
# ============================================================

args <- commandArgs(
  trailingOnly = FALSE
)

file_arg <- grep(
  "^--file=",
  args,
  value = TRUE
)

if (length(file_arg) != 1L) {

  stop(
    "Could not determine script path.",
    call. = FALSE
  )
}


script_path <- normalizePath(
  sub(
    "^--file=",
    "",
    file_arg
  ),
  mustWork = TRUE
)


repo_root <- normalizePath(
  file.path(
    dirname(script_path),
    "..",
    ".."
  ),
  mustWork = TRUE
)


# ============================================================
# Input / output
# ============================================================

vcf_file <- file.path(
  repo_root,
  "data",
  "1.3.assembly_variant_calling",
  "filtered",
  "qmacd_T01_qrob_NS79_biallelic_SNPs.vcf"
)


metadata_file <- file.path(
  repo_root,
  "metadata",
  "Qmacdougallii_79ind_metadata.csv"
)


output_dir <- file.path(
  repo_root,
  "results",
  "genetic_diversity",
  "audit_T01_5385"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Validate input files
# ============================================================

for (file in c(
  vcf_file,
  metadata_file
)) {

  if (!file.exists(file)) {

    stop(
      paste(
        "Missing required file:",
        file
      ),
      call. = FALSE
    )
  }
}


# ============================================================
# Read VCF + metadata
# ============================================================

vcf <- vcfR::read.vcfR(
  vcf_file,
  verbose = FALSE
)


metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


required_metadata <- c(
  "VCF_ID",
  "SITE_ORDER_NS",
  "ZONE"
)


if (!all(
  required_metadata %in%
    colnames(metadata)
)) {

  stop(
    paste(
      "Metadata lacks required columns:",
      paste(
        setdiff(
          required_metadata,
          colnames(metadata)
        ),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


# ============================================================
# Validate VCF dimensions
# ============================================================

vcf_samples <- colnames(
  vcf@gt
)[-1]


n_samples <- length(
  vcf_samples
)

n_variants <- nrow(
  vcf@fix
)


if (n_samples != 79L) {

  stop(
    paste(
      "Expected 79 VCF samples; found",
      n_samples
    ),
    call. = FALSE
  )
}


if (n_variants != 5385L) {

  stop(
    paste(
      "Expected 5,385 SNPs; found",
      n_variants
    ),
    call. = FALSE
  )
}


# ============================================================
# Validate strictly biallelic SNP records
# ============================================================

ref <- vcf@fix[, "REF"]

alt <- vcf@fix[, "ALT"]


is_biallelic_snp <- (
  !grepl(
    ",",
    alt,
    fixed = TRUE
  ) &
  nchar(ref) == 1L &
  nchar(alt) == 1L
)


if (!all(
  is_biallelic_snp
)) {

  stop(
    paste(
      "VCF contains",
      sum(!is_biallelic_snp),
      "records that are not strictly biallelic SNPs."
    ),
    call. = FALSE
  )
}


# ============================================================
# Validate complete genotypes
# ============================================================

gt <- vcfR::extract.gt(
  vcf,
  element = "GT",
  as.numeric = FALSE
)


missing_gt <- is.na(gt) |
  grepl(
    "\\.",
    gt
  )


if (any(
  missing_gt
)) {

  stop(
    paste(
      "Expected complete genotypes, but found",
      sum(missing_gt),
      "missing or partially missing genotype calls."
    ),
    call. = FALSE
  )
}


# ============================================================
# Validate sample IDs
# ============================================================

if (!setequal(
  vcf_samples,
  metadata$VCF_ID
)) {

  only_vcf <- setdiff(
    vcf_samples,
    metadata$VCF_ID
  )

  only_metadata <- setdiff(
    metadata$VCF_ID,
    vcf_samples
  )


  stop(
    paste0(
      "VCF and metadata sample IDs do not match.\n",
      "Only in VCF: ",
      paste(
        only_vcf,
        collapse = ", "
      ),
      "\n",
      "Only in metadata: ",
      paste(
        only_metadata,
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


# Reorder metadata to exactly match VCF sample order.
metadata <- metadata[
  match(
    vcf_samples,
    metadata$VCF_ID
  ),
  ,
  drop = FALSE
]


if (!identical(
  metadata$VCF_ID,
  vcf_samples
)) {

  stop(
    "Failed to reorder metadata to VCF sample order.",
    call. = FALSE
  )
}


# ============================================================
# Canonical sampling-site labels
# ============================================================

metadata$SITE <- sub(
  "^[0-9]+",
  "",
  metadata$SITE_ORDER_NS
)


site_order <- c(
  "CZ",
  "MT",
  "CY",
  "MB",
  "MC",
  "LS",
  "IT",
  "CR",
  "PZ"
)


if (!setequal(
  unique(metadata$SITE),
  site_order
)) {

  stop(
    paste(
      "Unexpected site codes:",
      paste(
        unique(metadata$SITE),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


metadata$SITE <- factor(
  metadata$SITE,
  levels = site_order
)


# ============================================================
# Geographic-sector labels
# ============================================================

zone_order <- unique(
  metadata$ZONE
)


if (length(zone_order) != 2L) {

  stop(
    paste(
      "Expected two geographic sectors; found:",
      paste(
        zone_order,
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


metadata$ZONE <- factor(
  metadata$ZONE,
  levels = zone_order
)


# ============================================================
# Convert VCF -> genind
# ============================================================

genind <- vcfR::vcfR2genind(
  vcf,
  sep = "[/|]"
)


if (adegenet::nInd(genind) != 79L) {

  stop(
    paste(
      "Expected 79 genind individuals; found",
      adegenet::nInd(genind)
    ),
    call. = FALSE
  )
}


if (adegenet::nLoc(genind) != 5385L) {

  stop(
    paste(
      "Expected 5,385 genind loci; found",
      adegenet::nLoc(genind)
    ),
    call. = FALSE
  )
}


if (!identical(
  adegenet::indNames(genind),
  metadata$VCF_ID
)) {

  stop(
    "genind individual order does not match metadata.",
    call. = FALSE
  )
}


# ============================================================
# Helper functions
# ============================================================

# Convert genind -> hierfstat while explicitly encoding
# population/group levels as 1...N in the intended order.
#
# This prevents accidental dependence on historical site labels
# or alphabetical ordering.

make_hierfstat <- function(
  genind_object,
  population_factor
) {

  population_factor <- droplevels(
    population_factor
  )


  x <- genind_object

  adegenet::pop(x) <- population_factor


  hf <- hierfstat::genind2hierfstat(
    x
  )


  # Explicitly enforce factor-level order.
  hf[[1]] <- as.integer(
    population_factor
  )


  if (
    length(
      unique(
        hf[[1]]
      )
    ) != nlevels(
      population_factor
    )
  ) {

    stop(
      "Unexpected number of groups after genind2hierfstat().",
      call. = FALSE
    )
  }


  hf
}


# Mean only across finite values.
# Fis can be undefined at loci without within-group variation.

mean_finite <- function(x) {

  x <- x[
    is.finite(x)
  ]


  if (length(x) == 0L) {

    return(
      NA_real_
    )
  }


  mean(x)
}


column_means_finite <- function(x) {

  apply(
    x,
    2,
    mean_finite
  )
}


# ============================================================
# SITE-LEVEL ANALYSIS
# ============================================================

site_hf <- make_hierfstat(
  genind,
  metadata$SITE
)


# ------------------------------------------------------------
# Ho, Hs, and Fis
# hierfstat::basic.stats()
# Nei (1987)
# ------------------------------------------------------------

site_basic <- hierfstat::basic.stats(
  site_hf,
  diploid = TRUE,
  digits = 10
)


if (
  ncol(site_basic$Ho) != length(site_order) ||
  ncol(site_basic$Hs) != length(site_order) ||
  ncol(site_basic$Fis) != length(site_order)
) {

  stop(
    "Unexpected population dimensions in basic.stats output.",
    call. = FALSE
  )
}


site_Ho <- column_means_finite(
  site_basic$Ho
)

site_Hs <- column_means_finite(
  site_basic$Hs
)

site_Fis <- column_means_finite(
  site_basic$Fis
)


# We explicitly encoded the populations as 1...9 according
# to SITE_ORDER_NS, so these columns correspond to site_order.

names(site_Ho) <- site_order
names(site_Hs) <- site_order
names(site_Fis) <- site_order


site_n <- table(
  factor(
    metadata$SITE,
    levels = site_order
  )
)


site_summary <- data.frame(
  SITE = site_order,

  n = as.integer(
    site_n
  ),

  Ho = as.numeric(
    site_Ho[
      site_order
    ]
  ),

  Hs = as.numeric(
    site_Hs[
      site_order
    ]
  ),

  Fis_Nei1987 = as.numeric(
    site_Fis[
      site_order
    ]
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Overall Ho / Hs / Fis
#
# Values returned directly by hierfstat::basic.stats().
# Fst from basic.stats() is deliberately NOT used as the
# manuscript FST estimator; FST is estimated below using WC84.
# ============================================================

required_overall_stats <- c(
  "Ho",
  "Hs",
  "Fis"
)


if (!all(
  required_overall_stats %in%
    names(
      site_basic$overall
    )
)) {

  stop(
    paste(
      "basic.stats overall output lacks:",
      paste(
        setdiff(
          required_overall_stats,
          names(
            site_basic$overall
          )
        ),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


overall_diversity <- data.frame(
  statistic = c(
    "Ho",
    "Hs",
    "Fis_Nei1987"
  ),

  value = as.numeric(
    site_basic$overall[
      c(
        "Ho",
        "Hs",
        "Fis"
      )
    ]
  ),

  estimator = c(
    "hierfstat::basic.stats",
    "hierfstat::basic.stats",
    "hierfstat::basic.stats; Nei 1987"
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Weir & Cockerham 1984
# Global FIS and FST across the nine sampling sites
# ============================================================

site_wc <- hierfstat::wc(
  site_hf,
  diploid = TRUE
)


if (
  !is.finite(site_wc$FIS) ||
  !is.finite(site_wc$FST)
) {

  stop(
    "Non-finite global WC84 F statistic.",
    call. = FALSE
  )
}


global_WC84 <- data.frame(
  statistic = c(
    "FIS_WC84",
    "FST_WC84"
  ),

  value = c(
    site_wc$FIS,
    site_wc$FST
  ),

  estimator = rep(
    "hierfstat::wc; Weir & Cockerham 1984",
    2
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Pairwise FST among sampling sites
# Weir & Cockerham 1984
# ============================================================

pairwise_site_WC84 <- as.matrix(
  hierfstat::pairwise.WCfst(
    site_hf,
    diploid = TRUE
  )
)


if (
  nrow(pairwise_site_WC84) != length(site_order) ||
  ncol(pairwise_site_WC84) != length(site_order)
) {

  stop(
    "Unexpected pairwise site FST matrix dimensions.",
    call. = FALSE
  )
}


# The factor codes were explicitly fixed as 1...9 in
# north-to-south order.

rownames(
  pairwise_site_WC84
) <- site_order

colnames(
  pairwise_site_WC84
) <- site_order


# ============================================================
# GEOGRAPHIC-SECTOR ANALYSIS
# ============================================================

zone_hf <- make_hierfstat(
  genind,
  metadata$ZONE
)


# ------------------------------------------------------------
# Ho, Hs, Fis by geographic sector
# ------------------------------------------------------------

zone_basic <- hierfstat::basic.stats(
  zone_hf,
  diploid = TRUE,
  digits = 10
)


if (
  ncol(zone_basic$Ho) != length(zone_order) ||
  ncol(zone_basic$Hs) != length(zone_order) ||
  ncol(zone_basic$Fis) != length(zone_order)
) {

  stop(
    "Unexpected geographic-sector dimensions in basic.stats.",
    call. = FALSE
  )
}


zone_Ho <- column_means_finite(
  zone_basic$Ho
)

zone_Hs <- column_means_finite(
  zone_basic$Hs
)

zone_Fis <- column_means_finite(
  zone_basic$Fis
)


names(zone_Ho) <- zone_order
names(zone_Hs) <- zone_order
names(zone_Fis) <- zone_order


zone_n <- table(
  factor(
    metadata$ZONE,
    levels = zone_order
  )
)


zone_summary <- data.frame(
  geographic_sector = zone_order,

  n = as.integer(
    zone_n
  ),

  Ho = as.numeric(
    zone_Ho[
      zone_order
    ]
  ),

  Hs = as.numeric(
    zone_Hs[
      zone_order
    ]
  ),

  Fis_Nei1987 = as.numeric(
    zone_Fis[
      zone_order
    ]
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Geographic-sector WC84 FIS / FST
# ============================================================

zone_wc <- hierfstat::wc(
  zone_hf,
  diploid = TRUE
)


if (
  !is.finite(zone_wc$FIS) ||
  !is.finite(zone_wc$FST)
) {

  stop(
    "Non-finite geographic-sector WC84 F statistic.",
    call. = FALSE
  )
}


zone_WC84 <- data.frame(
  statistic = c(
    "FIS_WC84",
    "FST_WC84"
  ),

  value = c(
    zone_wc$FIS,
    zone_wc$FST
  ),

  estimator = rep(
    "hierfstat::wc; Weir & Cockerham 1984",
    2
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Pairwise FST between geographic sectors
# ============================================================

pairwise_zone_WC84 <- as.matrix(
  hierfstat::pairwise.WCfst(
    zone_hf,
    diploid = TRUE
  )
)


if (
  nrow(pairwise_zone_WC84) != length(zone_order) ||
  ncol(pairwise_zone_WC84) != length(zone_order)
) {

  stop(
    "Unexpected geographic-sector FST matrix dimensions.",
    call. = FALSE
  )
}


rownames(
  pairwise_zone_WC84
) <- zone_order

colnames(
  pairwise_zone_WC84
) <- zone_order


# ============================================================
# Audit comparison of FIS estimators
#
# This table is diagnostic. It does NOT imply that both
# estimators will be reported in the manuscript.
# ============================================================

fis_comparison <- data.frame(
  estimator = c(
    "Nei1987_basic.stats",
    "WC84_wc"
  ),

  FIS = c(
    as.numeric(
      site_basic$overall[
        "Fis"
      ]
    ),
    site_wc$FIS
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Per-locus outputs
#
# Saved for reproducibility / later diagnostics.
# ============================================================

basic_per_locus <- as.data.frame(
  site_basic$perloc
)

basic_per_locus$locus <- rownames(
  site_basic$perloc
)

basic_per_locus <- basic_per_locus[
  ,
  c(
    "locus",
    setdiff(
      colnames(basic_per_locus),
      "locus"
    )
  ),
  drop = FALSE
]


wc_per_locus <- as.data.frame(
  site_wc$per.loc
)

wc_per_locus$locus <- rownames(
  site_wc$per.loc
)

wc_per_locus <- wc_per_locus[
  ,
  c(
    "locus",
    setdiff(
      colnames(wc_per_locus),
      "locus"
    )
  ),
  drop = FALSE
]


# ============================================================
# Write main outputs
# ============================================================

write.csv(
  site_summary,
  file.path(
    output_dir,
    "diversity_by_site.csv"
  ),
  row.names = FALSE
)


write.csv(
  overall_diversity,
  file.path(
    output_dir,
    "overall_diversity_basic_stats.csv"
  ),
  row.names = FALSE
)


write.csv(
  global_WC84,
  file.path(
    output_dir,
    "global_Fstatistics_WC84.csv"
  ),
  row.names = FALSE
)


write.csv(
  pairwise_site_WC84,
  file.path(
    output_dir,
    "pairwise_FST_sites_WC84.csv"
  )
)


write.csv(
  zone_summary,
  file.path(
    output_dir,
    "diversity_by_geographic_sector.csv"
  ),
  row.names = FALSE
)


write.csv(
  zone_WC84,
  file.path(
    output_dir,
    "geographic_sector_Fstatistics_WC84.csv"
  ),
  row.names = FALSE
)


write.csv(
  pairwise_zone_WC84,
  file.path(
    output_dir,
    "pairwise_FST_geographic_sectors_WC84.csv"
  )
)


write.csv(
  fis_comparison,
  file.path(
    output_dir,
    "FIS_estimator_comparison.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Write per-locus audit outputs
# ============================================================

write.csv(
  basic_per_locus,
  file.path(
    output_dir,
    "basic_stats_per_locus.csv"
  ),
  row.names = FALSE
)


write.csv(
  wc_per_locus,
  file.path(
    output_dir,
    "WC84_Fstatistics_per_locus.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Reproducibility information
# ============================================================

versions_file <- file.path(
  output_dir,
  "software_versions.txt"
)


sink(
  versions_file
)

cat(
  "Quercus macdougallii genetic diversity audit\n"
)

cat(
  "=============================================\n\n"
)

cat(
  "Input VCF:\n",
  vcf_file,
  "\n\n",
  sep = ""
)

cat(
  "Individuals: ",
  n_samples,
  "\n",
  sep = ""
)

cat(
  "SNPs: ",
  n_variants,
  "\n\n",
  sep = ""
)

cat(
  "R version: ",
  R.version.string,
  "\n\n",
  sep = ""
)

cat(
  "vcfR: ",
  as.character(
    packageVersion(
      "vcfR"
    )
  ),
  "\n",
  sep = ""
)

cat(
  "adegenet: ",
  as.character(
    packageVersion(
      "adegenet"
    )
  ),
  "\n",
  sep = ""
)

cat(
  "hierfstat: ",
  as.character(
    packageVersion(
      "hierfstat"
    )
  ),
  "\n",
  sep = ""
)

sink()


# ============================================================
# Console report
# ============================================================

cat(
  "\n==============================================\n"
)

cat(
  "GENETIC DIVERSITY / F-STATISTICS AUDIT\n"
)

cat(
  "==============================================\n\n"
)


cat(
  "Dataset:\n"
)

cat(
  "  Individuals: 79\n",
  "  SNPs:        5385\n",
  "  Filter:      strictly biallelic SNPs, complete genotypes\n",
  "  MAF/MAC:     none\n",
  "  LD pruning:  none\n\n",
  sep = ""
)


cat(
  "=== Diversity by sampling site ===\n\n"
)

print(
  site_summary,
  row.names = FALSE,
  digits = 8
)


cat(
  "\n=== Overall diversity across sites ===\n"
)

cat(
  "    hierfstat::basic.stats()\n\n"
)

print(
  overall_diversity,
  row.names = FALSE,
  digits = 10
)


cat(
  "\n=== Global F statistics ===\n"
)

cat(
  "    Weir & Cockerham 1984; hierfstat::wc()\n\n"
)

print(
  global_WC84,
  row.names = FALSE,
  digits = 10
)


cat(
  "\n=== Pairwise FST among sampling sites ===\n"
)

cat(
  "    Weir & Cockerham 1984; hierfstat::pairwise.WCfst()\n\n"
)

print(
  round(
    pairwise_site_WC84,
    6
  )
)


cat(
  "\n=== Diversity by geographic sector ===\n\n"
)

print(
  zone_summary,
  row.names = FALSE,
  digits = 8
)


cat(
  "\n=== Geographic-sector F statistics ===\n"
)

cat(
  "    Weir & Cockerham 1984; hierfstat::wc()\n\n"
)

print(
  zone_WC84,
  row.names = FALSE,
  digits = 10
)


cat(
  "\n=== FIS estimator audit ===\n\n"
)

print(
  fis_comparison,
  row.names = FALSE,
  digits = 10
)


cat(
  "\nNOTE:\n"
)

cat(
  "  FIS_estimator_comparison.csv is diagnostic only.\n",
  "  The manuscript estimator will be selected after comparing\n",
  "  the documented Nei (1987) and WC84 implementations.\n\n",
  sep = ""
)


cat(
  "Outputs:\n",
  output_dir,
  "\n",
  sep = ""
)

