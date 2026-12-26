#!/usr/bin/env Rscript


# ============================================================
# Rarefied allelic richness
# Quercus macdougallii
#
# Canonical input:
#   T01 master dataset
#   79 individuals
#   5,385 strictly biallelic SNPs
#   complete genotypes
#   no MAF/MAC filter
#   no LD pruning
#
# Analysis:
#   hierfstat::allelic.richness()
#
# Sampling scale:
#   nine sampling sites
#
# Rarefaction:
#   6 gene copies (= 3 diploid individuals)
#   determined by the smallest sampling site, IT (n = 3)
#
# Geographic sectors are NOT treated as populations here.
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
      paste(missing_packages, collapse = ", ")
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
  "audit_T01_5385",
  "allelic_richness"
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
# Read data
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
  "SITE_ORDER_NS"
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
# Validate canonical dataset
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
      "Expected 79 samples; found",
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


if (any(missing_gt)) {
  stop(
    paste(
      "Found",
      sum(missing_gt),
      "missing or partially missing genotype calls."
    ),
    call. = FALSE
  )
}


# ============================================================
# Match metadata to VCF
# ============================================================

if (!setequal(
  vcf_samples,
  metadata$VCF_ID
)) {

  stop(
    "VCF and metadata sample IDs do not match.",
    call. = FALSE
  )
}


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
    "Failed to reorder metadata to VCF order.",
    call. = FALSE
  )
}


# ============================================================
# Sampling sites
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


site_n <- table(
  factor(
    metadata$SITE,
    levels = site_order
  )
)


# ============================================================
# Determine rarefaction level
# ============================================================

min_individuals <- min(
  as.integer(site_n)
)

min_gene_copies <- 2L * min_individuals


if (min_individuals != 3L) {
  stop(
    paste(
      "Expected minimum site sample size = 3; found",
      min_individuals
    ),
    call. = FALSE
  )
}


if (min_gene_copies != 6L) {
  stop(
    paste(
      "Expected rarefaction level = 6 gene copies; found",
      min_gene_copies
    ),
    call. = FALSE
  )
}


# ============================================================
# Convert VCF -> genind -> hierfstat
# ============================================================

genind <- vcfR::vcfR2genind(
  vcf,
  sep = "[/|]"
)


if (
  adegenet::nInd(genind) != 79L ||
  adegenet::nLoc(genind) != 5385L
) {

  stop(
    "Unexpected genind dimensions.",
    call. = FALSE
  )
}


adegenet::pop(genind) <- metadata$SITE


site_hf <- hierfstat::genind2hierfstat(
  genind
)


# Explicitly encode sites according to canonical
# north-to-south order.

site_hf[[1]] <- as.integer(
  metadata$SITE
)


# ============================================================
# Rarefied allelic richness
#
# min.n is explicitly set to 6 gene copies rather than relying
# on the automatic default.
# ============================================================

ar_result <- hierfstat::allelic.richness(
  site_hf,
  min.n = min_gene_copies,
  diploid = TRUE
)


if (ar_result$min.all != min_gene_copies) {
  stop(
    paste(
      "Unexpected rarefaction level returned by hierfstat:",
      ar_result$min.all
    ),
    call. = FALSE
  )
}


ar_matrix <- as.matrix(
  ar_result$Ar
)


if (
  nrow(ar_matrix) != 5385L ||
  ncol(ar_matrix) != length(site_order)
) {

  stop(
    paste(
      "Unexpected allelic-richness matrix dimensions:",
      nrow(ar_matrix),
      "x",
      ncol(ar_matrix)
    ),
    call. = FALSE
  )
}


colnames(
  ar_matrix
) <- site_order


# ============================================================
# Summarize allelic richness across loci
# ============================================================

mean_ar <- colMeans(
  ar_matrix,
  na.rm = TRUE
)


sd_ar <- apply(
  ar_matrix,
  2,
  sd,
  na.rm = TRUE
)


median_ar <- apply(
  ar_matrix,
  2,
  median,
  na.rm = TRUE
)


n_finite <- colSums(
  is.finite(
    ar_matrix
  )
)


site_summary <- data.frame(
  SITE = site_order,

  n_individuals = as.integer(
    site_n
  ),

  available_gene_copies =
    2L * as.integer(
      site_n
    ),

  rarefaction_gene_copies =
    rep(
      min_gene_copies,
      length(site_order)
    ),

  Ar_mean = as.numeric(
    mean_ar[
      site_order
    ]
  ),

  Ar_SD = as.numeric(
    sd_ar[
      site_order
    ]
  ),

  Ar_median = as.numeric(
    median_ar[
      site_order
    ]
  ),

  loci_used = as.integer(
    n_finite[
      site_order
    ]
  ),

  stringsAsFactors = FALSE
)


# ============================================================
# Per-locus output
# ============================================================

ar_per_locus <- data.frame(
  locus = rownames(
    ar_matrix
  ),
  ar_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)


# ============================================================
# Write outputs
# ============================================================

write.csv(
  site_summary,
  file.path(
    output_dir,
    "allelic_richness_by_site_rarefied6.csv"
  ),
  row.names = FALSE
)


write.csv(
  ar_per_locus,
  file.path(
    output_dir,
    "allelic_richness_per_locus_rarefied6.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Software / analysis metadata
# ============================================================

sink(
  file.path(
    output_dir,
    "software_versions.txt"
  )
)


cat(
  "Quercus macdougallii rarefied allelic richness\n"
)

cat(
  "==============================================\n\n"
)


cat(
  "Input VCF: ",
  vcf_file,
  "\n",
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
  "\n",
  sep = ""
)

cat(
  "Minimum sampling-site n: ",
  min_individuals,
  "\n",
  sep = ""
)

cat(
  "Rarefaction level: ",
  min_gene_copies,
  " gene copies\n\n",
  sep = ""
)


cat(
  "R version: ",
  R.version.string,
  "\n",
  sep = ""
)

cat(
  "vcfR: ",
  as.character(
    packageVersion("vcfR")
  ),
  "\n",
  sep = ""
)

cat(
  "adegenet: ",
  as.character(
    packageVersion("adegenet")
  ),
  "\n",
  sep = ""
)

cat(
  "hierfstat: ",
  as.character(
    packageVersion("hierfstat")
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
  "RAREFIED ALLELIC RICHNESS\n"
)

cat(
  "==============================================\n\n"
)


cat(
  "Dataset:\n"
)

cat(
  "  Individuals:            ",
  n_samples,
  "\n",
  sep = ""
)

cat(
  "  SNPs:                   ",
  n_variants,
  "\n",
  sep = ""
)

cat(
  "  Sampling sites:         ",
  length(site_order),
  "\n",
  sep = ""
)

cat(
  "  Minimum site n:         ",
  min_individuals,
  " individuals (IT)\n",
  sep = ""
)

cat(
  "  Rarefaction level:      ",
  min_gene_copies,
  " gene copies\n",
  sep = ""
)

cat(
  "  MAF/MAC filter:         none\n"
)

cat(
  "  LD pruning:             none\n\n"
)


cat(
  "=== Rarefied allelic richness by sampling site ===\n\n"
)


print(
  site_summary,
  row.names = FALSE,
  digits = 8
)


cat(
  "\nNOTE:\n"
)

cat(
  "  Ar is rarefied to 6 gene copies for all sites.\n",
  "  Values are averaged across the 5,385 retained SNP loci.\n",
  "  Because these are biallelic SNPs, per-locus Ar ranges\n",
  "  between 1 and 2.\n\n",
  sep = ""
)


cat(
  "Outputs:\n",
  output_dir,
  "\n",
  sep = ""
)

