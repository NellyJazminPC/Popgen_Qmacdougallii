# Principal component analysis of Quercus macdougallii
# population structure.
#
# STRUCTURE DATASET
# -----------------
# Starting T01 master:
#   79 individuals
#   5,385 complete strictly biallelic SNPs
#
# Structure-specific filtering was performed upstream with PLINK 2:
#   MAC >= 3
#   LD pruning = 500 kb, r2 < 0.2
#
# Final structure dataset:
#   79 individuals
#   2,056 SNPs
#
# IMPORTANT:
# No additional MAC/MAF or LD filtering is performed here.
#
# Input:
#   data/1.3.assembly_variant_calling/derived/structure/
#   qmacd_T01_qrob_NS79_MAC3_LD500kb_R2_0.2.vcf
#
# Metadata:
#   metadata/Qmacdougallii_79ind_metadata.csv
#
# Sample matching:
#   VCF sample name <-> metadata$VCF_ID
#
# The shorter biological identifier metadata$ID is retained
# in output tables but is not used to match VCF samples.
#
# Outputs:
#   results/population_structure/pca_structure.png
#   results/population_structure/pca_structure.tiff
#   results/population_structure/pca_scores.csv
#   results/population_structure/pca_explained_variance.csv
#
# Run:
#   /usr/local/bin/Rscript \
#   bin/2.2.population_structure/2.2.1_pca.R


# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "vcfR",
  "adegenet",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (
  length(missing_packages) > 0
) {

  stop(
    "Missing required R packages: ",
    paste(
      missing_packages,
      collapse = ", "
    ),
    call. = FALSE
  )
}


suppressPackageStartupMessages({
  library(vcfR)
  library(adegenet)
  library(ggplot2)
})


# ============================================================
# Repository root
# ============================================================

find_repo_root <- function(
  start = getwd()
) {

  current <- normalizePath(
    start,
    winslash = "/",
    mustWork = TRUE
  )

  repeat {

    has_git <-
      dir.exists(
        file.path(
          current,
          ".git"
        )
      )

    has_data <-
      dir.exists(
        file.path(
          current,
          "data"
        )
      )

    has_metadata <-
      dir.exists(
        file.path(
          current,
          "metadata"
        )
      )

    if (
      has_git &&
      has_data &&
      has_metadata
    ) {

      return(
        current
      )
    }

    parent <- dirname(
      current
    )

    if (
      identical(
        parent,
        current
      )
    ) {

      stop(
        "Repository root not found. Run this script from the repository ",
        "root or one of its subdirectories.",
        call. = FALSE
      )
    }

    current <- parent
  }
}


repo_root <- find_repo_root()


# ============================================================
# Paths
# ============================================================

vcf_path <- file.path(
  repo_root,
  "data",
  "1.3.assembly_variant_calling",
  "derived",
  "structure",
  "qmacd_T01_qrob_NS79_MAC3_LD500kb_R2_0.2.vcf"
)


metadata_path <- file.path(
  repo_root,
  "metadata",
  "Qmacdougallii_79ind_metadata.csv"
)


output_dir <- file.path(
  repo_root,
  "results",
  "population_structure"
)


dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


if (
  !file.exists(
    vcf_path
  )
) {

  stop(
    "Missing VCF file: ",
    vcf_path,
    call. = FALSE
  )
}


if (
  !file.exists(
    metadata_path
  )
) {

  stop(
    "Missing metadata file: ",
    metadata_path,
    call. = FALSE
  )
}


# ============================================================
# Metadata
# ============================================================

metadata <- read.csv(
  metadata_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


required_metadata_columns <- c(
  "ID",
  "VCF_ID",
  "SITE_NAME",
  "SITE_ORDER_NS",
  "ZONE",
  "NUM_SAMPLE"
)


missing_metadata_columns <- setdiff(
  required_metadata_columns,
  colnames(metadata)
)


if (
  length(missing_metadata_columns) > 0
) {

  stop(
    "Missing metadata columns: ",
    paste(
      missing_metadata_columns,
      collapse = ", "
    ),
    call. = FALSE
  )
}


if (
  nrow(metadata) != 79
) {

  stop(
    "Expected 79 metadata rows; found ",
    nrow(metadata),
    ".",
    call. = FALSE
  )
}


if (
  anyDuplicated(
    metadata$ID
  )
) {

  stop(
    "The metadata ID column contains duplicates.",
    call. = FALSE
  )
}


if (
  anyDuplicated(
    metadata$VCF_ID
  )
) {

  stop(
    "The metadata VCF_ID column contains duplicates.",
    call. = FALSE
  )
}


if (
  anyNA(metadata$VCF_ID) ||
  any(metadata$VCF_ID == "")
) {

  stop(
    "metadata$VCF_ID contains missing or empty values.",
    call. = FALSE
  )
}


# ============================================================
# Read and validate VCF
# ============================================================

message(
  "Reading structure VCF:"
)

message(
  vcf_path
)


qmacd_vcf <- read.vcfR(
  vcf_path,
  verbose = FALSE
)


vcf_ids <- colnames(
  qmacd_vcf@gt
)[-1]


n_individuals <- length(
  vcf_ids
)


n_snps <- nrow(
  qmacd_vcf@fix
)


message(
  sprintf(
    "VCF contains %d individuals and %d SNPs.",
    n_individuals,
    n_snps
  )
)


if (
  n_individuals != 79
) {

  stop(
    "Expected 79 VCF individuals; found ",
    n_individuals,
    ".",
    call. = FALSE
  )
}


if (
  n_snps != 2056
) {

  stop(
    "Expected 2,056 SNPs in the canonical structure dataset; found ",
    n_snps,
    ".",
    call. = FALSE
  )
}


if (
  anyDuplicated(
    vcf_ids
  )
) {

  stop(
    "The VCF contains duplicate sample IDs.",
    call. = FALSE
  )
}


# ============================================================
# Match VCF samples to metadata using VCF_ID
# ============================================================

if (
  !setequal(
    vcf_ids,
    metadata$VCF_ID
  )
) {

  only_vcf <- setdiff(
    vcf_ids,
    metadata$VCF_ID
  )

  only_metadata <- setdiff(
    metadata$VCF_ID,
    vcf_ids
  )

  stop(
    paste0(
      "Sample IDs differ between the VCF and metadata$VCF_ID.\n",
      "Only in VCF: ",
      paste(
        only_vcf,
        collapse = ", "
      ),
      "\nOnly in metadata: ",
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
    vcf_ids,
    metadata$VCF_ID
  ),
  ,
  drop = FALSE
]


if (
  !identical(
    metadata$VCF_ID,
    vcf_ids
  )
) {

  stop(
    "Metadata could not be reordered to match VCF sample order.",
    call. = FALSE
  )
}


message(
  "Sample validation passed: all 79 VCF IDs match metadata$VCF_ID."
)


# ============================================================
# VCF -> genlight
# ============================================================

qmacd_genlight <- vcfR2genlight(
  qmacd_vcf
)


ploidy(
  qmacd_genlight
) <- 2


pop(
  qmacd_genlight
) <- metadata$SITE_NAME


message(
  sprintf(
    "Converted VCF to genlight: %d individuals and %d SNPs retained.",
    nInd(qmacd_genlight),
    nLoc(qmacd_genlight)
  )
)


if (
  nInd(qmacd_genlight) != 79 ||
  nLoc(qmacd_genlight) != 2056
) {

  stop(
    "Unexpected dimensions after VCF -> genlight conversion.",
    call. = FALSE
  )
}


# ============================================================
# PCA
# ============================================================

max_components <- min(
  nInd(qmacd_genlight) - 1L,
  nLoc(qmacd_genlight)
)


if (
  max_components < 2L
) {

  stop(
    "At least two principal components are required.",
    call. = FALSE
  )
}


# Retain all mathematically available axes so explained
# percentages are calculated relative to the complete
# eigenvalue spectrum.

qmacd_pca <- glPca(
  qmacd_genlight,
  nf = max_components,
  parallel = FALSE
)


explained_variance <-
  100 *
  qmacd_pca$eig /
  sum(
    qmacd_pca$eig
  )


# ============================================================
# Explained variance
# ============================================================

pca_variance <- data.frame(
  component =
    seq_along(
      explained_variance
    ),

  explained_variance_percent =
    explained_variance,

  cumulative_variance_percent =
    cumsum(
      explained_variance
    )
)


write.csv(
  pca_variance,
  file.path(
    output_dir,
    "pca_explained_variance.csv"
  ),
  row.names = FALSE
)


# ============================================================
# PCA scores + metadata
# ============================================================

pca_scores <- as.data.frame(
  qmacd_pca$scores
)


# Use the exact VCF sample identifier as the primary join key.

pca_scores$VCF_ID <- vcf_ids


pca_scores <- merge(
  pca_scores,
  metadata,
  by = "VCF_ID",
  sort = FALSE
)


# Restore original VCF sample order after metadata join.

pca_scores <- pca_scores[
  match(
    vcf_ids,
    pca_scores$VCF_ID
  ),
  ,
  drop = FALSE
]


if (
  !identical(
    pca_scores$VCF_ID,
    vcf_ids
  )
) {

  stop(
    "PCA score order does not match VCF sample order.",
    call. = FALSE
  )
}


# SITE_NAME includes a numeric prefix such as 1CZ or 2MT.
# Create the short site code used for plotting.

pca_scores$SITE_CODE <- sub(
  "^[0-9]+",
  "",
  pca_scores$SITE_NAME
)


# SITE_ORDER_NS stores the site-level north-to-south order
# derived from sampling-site latitude.
#
# Example:
#   1CZ = northernmost site
#   ...
#   9PZ = southernmost site
#
# Coordinates themselves are intentionally not stored in this
# individual-level metadata file.

site_order_labels <- unique(
  metadata$SITE_ORDER_NS
)

site_order_numbers <- as.integer(
  sub(
    "^([0-9]+).*",
    "\\1",
    site_order_labels
  )
)

site_order <- sub(
  "^[0-9]+",
  "",
  site_order_labels[
    order(site_order_numbers)
  ]
)

if (
  length(site_order) != 9 ||
  anyDuplicated(site_order)
) {

  stop(
    "SITE_ORDER_NS must define exactly 9 unique sampling sites.",
    call. = FALSE
  )
}


zone_order <- c(
  "NORTH",
  "SOUTH"
)


pca_scores$SITE_CODE <- factor(
  pca_scores$SITE_CODE,
  levels = site_order
)


pca_scores$ZONE <- factor(
  toupper(
    pca_scores$ZONE
  ),
  levels = zone_order
)


if (
  anyNA(
    pca_scores$SITE_CODE
  )
) {

  stop(
    "One or more sampling-site codes could not be assigned.",
    call. = FALSE
  )
}


if (
  anyNA(
    pca_scores$ZONE
  )
) {

  stop(
    "ZONE must contain only NORTH or SOUTH after conversion to uppercase.",
    call. = FALSE
  )
}


write.csv(
  pca_scores,
  file.path(
    output_dir,
    "pca_scores.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Plot aesthetics
# ============================================================

site_colors <- c(
  CZ = "#D55E00",
  MT = "#000000",
  MC = "#56B4E9",
  MB = "#009E73",
  CY = "#F0E442",
  LS = "#999999",
  PZ = "#0072B2",
  CR = "#CC79A7",
  IT = "#E69F00"
)


missing_site_colors <- setdiff(
  levels(
    pca_scores$SITE_CODE
  ),
  names(
    site_colors
  )
)


if (
  length(missing_site_colors) > 0
) {

  stop(
    "No PCA color was defined for: ",
    paste(
      missing_site_colors,
      collapse = ", "
    ),
    call. = FALSE
  )
}


zone_shapes <- c(
  NORTH = 21,
  SOUTH = 24
)


# ============================================================
# PCA figure
# ============================================================

pca_plot <- ggplot(
  pca_scores,
  aes(
    x = PC1,
    y = PC2,
    fill = SITE_CODE,
    shape = ZONE
  )
) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.4
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.4
  ) +

  geom_point(
    size = 5,
    alpha = 0.65,
    colour = "black",
    stroke = 0.5
  ) +

  scale_fill_manual(
    values = site_colors,
    breaks = site_order,
    drop = FALSE
  ) +

  scale_shape_manual(
    values = zone_shapes,
    labels = c(
      NORTH = "North",
      SOUTH = "South"
    ),
    drop = FALSE
  ) +

  guides(
    shape = guide_legend(
      order = 1,
      override.aes = list(
        fill = "white",
        colour = "black",
        alpha = 1,
        size = 4
      )
    ),

    fill = guide_legend(
      order = 2,
      override.aes = list(
        shape = 21,
        colour = "black",
        alpha = 1,
        size = 4
      )
    )
  ) +

  labs(
    x = sprintf(
      "PC1 (%.2f%%)",
      explained_variance[1]
    ),

    y = sprintf(
      "PC2 (%.2f%%)",
      explained_variance[2]
    ),

    fill =
      "Sampling site",

    shape =
      "Geographic sector"
  ) +

  theme_bw(
    base_size = 12
  ) +

  theme(
    panel.grid =
      element_blank(),

    legend.position =
      "right",

    axis.title =
      element_text(
        size = 14
      ),

    axis.text =
      element_text(
        size = 11
      )
  )


# ============================================================
# Save figure
# ============================================================

ggsave(
  filename = file.path(
    output_dir,
    "pca_structure.png"
  ),
  plot = pca_plot,
  width = 10,
  height = 8,
  dpi = 300
)


ggsave(
  filename = file.path(
    output_dir,
    "pca_structure.tiff"
  ),
  plot = pca_plot,
  width = 10,
  height = 8,
  dpi = 300,
  compression = "lzw"
)


# ============================================================
# Console summary
# ============================================================

message("")

message(
  "=== Final PCA summary ==="
)

message(
  sprintf(
    "Individuals: %d",
    nInd(qmacd_genlight)
  )
)

message(
  sprintf(
    "SNPs: %d",
    nLoc(qmacd_genlight)
  )
)

message(
  sprintf(
    "PC1 = %.2f%%",
    explained_variance[1]
  )
)

message(
  sprintf(
    "PC2 = %.2f%%",
    explained_variance[2]
  )
)

message(
  sprintf(
    "PC1 + PC2 = %.2f%%",
    sum(
      explained_variance[1:2]
    )
  )
)

message("")

message(
  "PCA outputs were written to:"
)

message(
  output_dir
)
