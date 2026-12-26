# PCA sensitivity analysis across trimming treatments for
# Quercus macdougallii.
#
# Datasets:
#   T01 = Lax
#   T02 = Intermediate
#   T03 = Stringent
#
# Input:
#   Canonical complete-case, strictly biallelic core VCFs.
#
# No additional MAF, LD, or missingness filtering is performed.
# This analysis evaluates whether the trimming treatment changes
# the inferred multivariate genetic structure.
#
# Outputs:
#   results/sensitivity_trimming/pca_core_comparison/
#
# Run:
#   Rscript bin/1.3.assembly_variant_calling_ipyrad/1.3.7_pca_trimming_sensitivity.R


# ------------------------------------------------------------
# Packages
# ------------------------------------------------------------

required_packages <- c(
  "vcfR",
  "adegenet",
  "ggplot2",
  "vegan"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(vcfR)
  library(adegenet)
  library(ggplot2)
})


# ------------------------------------------------------------
# Find repository root
# ------------------------------------------------------------

find_repo_root <- function(start = getwd()) {

  current <- normalizePath(
    start,
    winslash = "/",
    mustWork = TRUE
  )

  repeat {

    has_git <- dir.exists(
      file.path(current, ".git")
    )

    has_data <- dir.exists(
      file.path(current, "data")
    )

    has_metadata <- dir.exists(
      file.path(current, "metadata")
    )

    if (has_git && has_data && has_metadata) {
      return(current)
    }

    parent <- dirname(current)

    if (identical(parent, current)) {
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


# ------------------------------------------------------------
# Dataset definitions
# ------------------------------------------------------------

treatment_names <- c(
  T01 = "Lax",
  T02 = "Intermediate",
  T03 = "Stringent"
)

vcf_paths <- c(
  T01 = file.path(
    repo_root,
    "data",
    "1.3.assembly_variant_calling",
    "filtered",
    "qmacd_T01_qrob_NS79_biallelic_SNPs.vcf"
  ),
  T02 = file.path(
    repo_root,
    "data",
    "1.3.assembly_variant_calling",
    "filtered",
    "qmacd_T02_qrob_NS79_biallelic_SNPs.vcf"
  ),
  T03 = file.path(
    repo_root,
    "data",
    "1.3.assembly_variant_calling",
    "filtered",
    "qmacd_T03_qrob_NS79_biallelic_SNPs.vcf"
  )
)

metadata_path <- file.path(
  repo_root,
  "metadata",
  "Qmacdougallii_79ind_metadata.csv"
)

output_dir <- file.path(
  repo_root,
  "results",
  "sensitivity_trimming",
  "pca_core_comparison"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# Validate input files
# ------------------------------------------------------------

missing_vcfs <- vcf_paths[
  !file.exists(vcf_paths)
]

if (length(missing_vcfs) > 0) {
  stop(
    "Missing VCF file(s):\n",
    paste(missing_vcfs, collapse = "\n"),
    call. = FALSE
  )
}

if (!file.exists(metadata_path)) {
  stop(
    "Missing metadata file: ",
    metadata_path,
    call. = FALSE
  )
}


# ------------------------------------------------------------
# Metadata
# ------------------------------------------------------------

metadata <- read.csv(
  metadata_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_metadata_columns <- c(
  "ID",
  "VCF_ID",
  "SITE_NAME",
  "ZONE",
  "NUM_SAMPLE"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  colnames(metadata)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(
      missing_metadata_columns,
      collapse = ", "
    ),
    call. = FALSE
  )
}

if (anyDuplicated(metadata$ID)) {
  stop(
    "The metadata ID column contains duplicates.",
    call. = FALSE
  )
}

if (anyDuplicated(metadata$VCF_ID)) {
  stop(
    "The metadata VCF_ID column contains duplicates.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# Plot settings
# Same site colors and geographic-zone shapes as the main PCA
# ------------------------------------------------------------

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

zone_shapes <- c(
  NORTH = 21,
  SOUTH = 24
)


# ------------------------------------------------------------
# Storage
# ------------------------------------------------------------

pca_results <- list()
summary_rows <- list()
combined_scores <- list()


# ------------------------------------------------------------
# Run identical PCA for T01, T02, and T03
# ------------------------------------------------------------

for (dataset in names(vcf_paths)) {

  vcf_path <- vcf_paths[[dataset]]

  message("")
  message("========================================")
  message(
    dataset,
    " — ",
    treatment_names[[dataset]]
  )
  message("========================================")
  message("Reading: ", vcf_path)


  # ----------------------------------------------------------
  # Read VCF
  # ----------------------------------------------------------

  qmacd_vcf <- read.vcfR(
    vcf_path,
    verbose = FALSE
  )

  vcf_ids <- colnames(
    qmacd_vcf@gt
  )[-1]


  # ----------------------------------------------------------
  # Validate samples
  # ----------------------------------------------------------

  if (length(vcf_ids) != 79) {
    stop(
      dataset,
      " does not contain 79 individuals.",
      call. = FALSE
    )
  }

  if (anyDuplicated(vcf_ids)) {
    stop(
      dataset,
      " contains duplicate sample IDs.",
      call. = FALSE
    )
  }

  if (!setequal(vcf_ids, metadata$VCF_ID)) {

    only_vcf <- setdiff(
      vcf_ids,
      metadata$VCF_ID
    )

    only_metadata <- setdiff(
      metadata$VCF_ID,
      vcf_ids
    )

    stop(
      "Sample IDs differ between ",
      dataset,
      " and metadata.\n",
      "Only in VCF: ",
      paste(only_vcf, collapse = ", "),
      "\nOnly in metadata: ",
      paste(only_metadata, collapse = ", "),
      call. = FALSE
    )
  }


  # Match metadata explicitly to VCF sample order.
  dataset_metadata <- metadata[
    match(vcf_ids, metadata$VCF_ID),
    ,
    drop = FALSE
  ]


  # ----------------------------------------------------------
  # Convert VCF to genlight
  # ----------------------------------------------------------

  qmacd_genlight <- vcfR2genlight(
    qmacd_vcf
  )

  ploidy(qmacd_genlight) <- 2

  pop(qmacd_genlight) <-
    dataset_metadata$SITE_NAME

  n_ind <- nInd(
    qmacd_genlight
  )

  n_snp <- nLoc(
    qmacd_genlight
  )

  message(
    sprintf(
      "%s: %d individuals, %d SNPs.",
      dataset,
      n_ind,
      n_snp
    )
  )


  # ----------------------------------------------------------
  # PCA
  # ----------------------------------------------------------

  max_components <- min(
    n_ind - 1L,
    n_snp
  )

  if (max_components < 2L) {
    stop(
      "At least two principal components are required.",
      call. = FALSE
    )
  }

  # Same PCA procedure as the main population-structure script.
  # All mathematically available axes are retained so that the
  # variance percentages use the complete eigenvalue spectrum.
  qmacd_pca <- glPca(
    qmacd_genlight,
    nf = max_components,
    parallel = FALSE
  )

  explained_variance <-
    100 *
    qmacd_pca$eig /
    sum(qmacd_pca$eig)


  # ----------------------------------------------------------
  # Explained variance
  # ----------------------------------------------------------

  variance_table <- data.frame(
    DATASET = dataset,
    TREATMENT = treatment_names[[dataset]],
    COMPONENT = seq_along(
      explained_variance
    ),
    EXPLAINED_VARIANCE_PERCENT =
      explained_variance,
    CUMULATIVE_VARIANCE_PERCENT =
      cumsum(explained_variance)
  )

  write.csv(
    variance_table,
    file.path(
      output_dir,
      paste0(
        dataset,
        "_pca_explained_variance.csv"
      )
    ),
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # PCA scores
  # ----------------------------------------------------------

  pca_scores <- as.data.frame(
    qmacd_pca$scores
  )

  pca_scores$VCF_ID <- vcf_ids

  pca_scores <- merge(
    pca_scores,
    dataset_metadata,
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

  pca_scores$DATASET <- dataset

  pca_scores$TREATMENT <-
    treatment_names[[dataset]]


  # ----------------------------------------------------------
  # Plotting variables
  # ----------------------------------------------------------

  pca_scores$SITE_CODE <- sub(
    "^[0-9]+",
    "",
    pca_scores$SITE_NAME
  )

  site_order <- unique(
    sub(
      "^[0-9]+",
      "",
      dataset_metadata$SITE_NAME
    )
  )

  pca_scores$SITE_CODE <- factor(
    pca_scores$SITE_CODE,
    levels = site_order
  )

  pca_scores$ZONE <- factor(
    toupper(
      pca_scores$ZONE
    ),
    levels = c(
      "NORTH",
      "SOUTH"
    )
  )

  if (anyNA(pca_scores$SITE_CODE)) {
    stop(
      "One or more sampling-site codes could not be assigned.",
      call. = FALSE
    )
  }

  if (anyNA(pca_scores$ZONE)) {
    stop(
      "ZONE must contain only NORTH or SOUTH after conversion to uppercase.",
      call. = FALSE
    )
  }

  missing_site_colors <- setdiff(
    levels(
      pca_scores$SITE_CODE
    ),
    names(site_colors)
  )

  if (length(missing_site_colors) > 0) {
    stop(
      "No PCA color was defined for: ",
      paste(
        missing_site_colors,
        collapse = ", "
      ),
      call. = FALSE
    )
  }


  # ----------------------------------------------------------
  # Save scores
  # ----------------------------------------------------------

  write.csv(
    pca_scores,
    file.path(
      output_dir,
      paste0(
        dataset,
        "_pca_scores.csv"
      )
    ),
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # Individual PCA plot
  # ----------------------------------------------------------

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
      title = paste0(
        dataset,
        " — ",
        treatment_names[[dataset]]
      ),
      subtitle = paste0(
        format(
          n_snp,
          big.mark = ","
        ),
        " complete biallelic SNPs"
      ),
      x = sprintf(
        "PC1 (%.2f%%)",
        explained_variance[1]
      ),
      y = sprintf(
        "PC2 (%.2f%%)",
        explained_variance[2]
      ),
      fill = "Sampling site",
      shape = "Geographic zone"
    ) +
    theme_bw(
      base_size = 12
    ) +
    theme(
      panel.grid = element_blank(),
      legend.position = "right",
      axis.title = element_text(
        size = 14
      ),
      axis.text = element_text(
        size = 11
      )
    )

  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        dataset,
        "_pca_core.png"
      )
    ),
    plot = pca_plot,
    width = 10,
    height = 8,
    dpi = 300
  )


  # ----------------------------------------------------------
  # Store results for combined and pairwise analyses
  # ----------------------------------------------------------

  pca_results[[dataset]] <- list(
    scores = pca_scores,
    variance = explained_variance,
    n_snp = n_snp
  )

  combined_scores[[dataset]] <-
    pca_scores

  summary_rows[[dataset]] <- data.frame(
    DATASET = dataset,
    TREATMENT = treatment_names[[dataset]],
    N_INDIVIDUALS = n_ind,
    N_SNPS = n_snp,
    PC1_PERCENT = explained_variance[1],
    PC2_PERCENT = explained_variance[2],
    PC1_PC2_PERCENT =
      sum(
        explained_variance[1:2]
      )
  )

  message(
    sprintf(
      "%s PCA: PC1 = %.2f%%, PC2 = %.2f%%, cumulative = %.2f%%.",
      dataset,
      explained_variance[1],
      explained_variance[2],
      sum(
        explained_variance[1:2]
      )
    )
  )
}


# ------------------------------------------------------------
# PCA variance summary
# ------------------------------------------------------------

pca_summary <- do.call(
  rbind,
  summary_rows
)

rownames(pca_summary) <- NULL

write.csv(
  pca_summary,
  file.path(
    output_dir,
    "pca_trimming_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Combined scores
# ------------------------------------------------------------

all_scores <- do.call(
  rbind,
  combined_scores
)

rownames(all_scores) <- NULL

write.csv(
  all_scores,
  file.path(
    output_dir,
    "pca_combined_scores.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Combined three-panel PCA figure
#
# Each PCA was calculated independently from the complete core
# SNP dataset produced by that trimming treatment.
#
# Panel scales are allowed to vary because PCA score magnitudes
# are dataset-specific. Formal similarity among configurations
# is evaluated below with Procrustes analysis.
# ------------------------------------------------------------

panel_labels <- setNames(
  vapply(
    names(treatment_names),
    function(dataset) {

      row <- pca_summary[
        pca_summary$DATASET == dataset,
        ,
        drop = FALSE
      ]

      sprintf(
        "%s — %s\n%s SNPs | PC1 %.2f%% | PC2 %.2f%%",
        dataset,
        treatment_names[[dataset]],
        format(
          row$N_SNPS,
          big.mark = ","
        ),
        row$PC1_PERCENT,
        row$PC2_PERCENT
      )
    },
    character(1)
  ),
  names(treatment_names)
)

all_scores$FACET_LABEL <- factor(
  all_scores$DATASET,
  levels = c(
    "T01",
    "T02",
    "T03"
  ),
  labels = unname(
    panel_labels[
      c(
        "T01",
        "T02",
        "T03"
      )
    ]
  )
)

combined_plot <- ggplot(
  all_scores,
  aes(
    x = PC1,
    y = PC2,
    fill = SITE_CODE,
    shape = ZONE
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.3
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.3
  ) +
  geom_point(
    size = 3.5,
    alpha = 0.65,
    colour = "black",
    stroke = 0.4
  ) +
  facet_wrap(
    ~ FACET_LABEL,
    nrow = 1,
    scales = "free"
  ) +
  scale_fill_manual(
    values = site_colors,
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
        size = 3.5
      )
    ),
    fill = guide_legend(
      order = 2,
      override.aes = list(
        shape = 21,
        colour = "black",
        alpha = 1,
        size = 3.5
      )
    )
  ) +
  labs(
    title = "PCA sensitivity to trimming treatment",
    subtitle = paste0(
      "Each panel uses its complete biallelic core SNP dataset; ",
      "panel scales are independent."
    ),
    x = "PC1 score",
    y = "PC2 score",
    fill = "Sampling site",
    shape = "Geographic zone"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    strip.text = element_text(
      size = 11,
      face = "bold"
    ),
    axis.title = element_text(
      size = 12
    ),
    axis.text = element_text(
      size = 9
    )
  )

ggsave(
  filename = file.path(
    output_dir,
    "pca_trimming_comparison.png"
  ),
  plot = combined_plot,
  width = 16,
  height = 6,
  dpi = 300
)

ggsave(
  filename = file.path(
    output_dir,
    "pca_trimming_comparison.pdf"
  ),
  plot = combined_plot,
  width = 16,
  height = 6
)


# ------------------------------------------------------------
# Orthogonal Procrustes similarity for PC1-PC2
#
# This compares the relative configuration of the same 79
# individuals between independently calculated PCAs while
# allowing rotation/reflection and differences in overall scale.
#
# Values close to 1 indicate highly similar configurations.
# ------------------------------------------------------------

# vegan performs the symmetric Procrustes fit. The correlation-like
# similarity r = sqrt(1 - ss) follows the package documentation.
# Rows are matched by individual ID before fitting.

pairs_to_compare <- list(
  c("T01", "T02"),
  c("T01", "T03"),
  c("T02", "T03")
)

procrustes_rows <- list()

for (i in seq_along(
  pairs_to_compare
)) {

  pair <- pairs_to_compare[[i]]

  a <- pair[1]
  b <- pair[2]

  scores_a <-
    pca_results[[a]]$scores

  scores_b <-
    pca_results[[b]]$scores

  common_ids <- intersect(
    scores_a$VCF_ID,
    scores_b$VCF_ID
  )

  if (length(common_ids) != 79) {
    stop(
      "Expected 79 shared individuals between ",
      a,
      " and ",
      b,
      ".",
      call. = FALSE
    )
  }

  scores_a <- scores_a[
    match(
      common_ids,
      scores_a$VCF_ID
    ),
    ,
    drop = FALSE
  ]

  scores_b <- scores_b[
    match(
      common_ids,
      scores_b$VCF_ID
    ),
    ,
    drop = FALSE
  ]

  procrustes_fit <- vegan::procrustes(
    scores_a[
      ,
      c(
        "PC1",
        "PC2"
      )
    ],
    scores_b[
      ,
      c(
        "PC1",
        "PC2"
      )
    ],
    symmetric = TRUE,
    scale = TRUE
  )

  similarity <- sqrt(max(0, 1 - procrustes_fit$ss))

  procrustes_rows[[i]] <- data.frame(
    DATASET_A = a,
    TREATMENT_A = treatment_names[[a]],
    DATASET_B = b,
    TREATMENT_B = treatment_names[[b]],
    N_INDIVIDUALS =
      length(common_ids),
    PROCRUSTES_SIMILARITY_PC1_PC2 =
      similarity
  )
}

procrustes_table <- do.call(
  rbind,
  procrustes_rows
)

write.csv(
  procrustes_table,
  file.path(
    output_dir,
    "pca_pairwise_procrustes.csv"
  ),
  row.names = FALSE
)



# ------------------------------------------------------------
# Shared-site PCA: T01 vs T02
#
# This analysis controls the marker set by retaining only SNPs
# present in both T01 and T02. Therefore, differences between
# the two PCAs can arise only from genotype-call differences at
# the same loci, not from different SNP composition.
# ------------------------------------------------------------

message("")
message(
  "========================================"
)
message(
  "Shared-site PCA: T01 vs T02"
)
message(
  "========================================"
)


# ------------------------------------------------------------
# Read T01 and T02 core VCFs again
# ------------------------------------------------------------

shared_vcf_T01 <- read.vcfR(
  vcf_paths[["T01"]],
  verbose = FALSE
)

shared_vcf_T02 <- read.vcfR(
  vcf_paths[["T02"]],
  verbose = FALSE
)


# ------------------------------------------------------------
# Construct exact variant identifiers
# ------------------------------------------------------------

variant_keys <- function(vcf_object) {

  paste(
    vcf_object@fix[, "CHROM"],
    vcf_object@fix[, "POS"],
    vcf_object@fix[, "REF"],
    vcf_object@fix[, "ALT"],
    sep = "|"
  )
}

keys_T01 <- variant_keys(
  shared_vcf_T01
)

keys_T02 <- variant_keys(
  shared_vcf_T02
)

if (anyDuplicated(keys_T01)) {
  stop(
    "Duplicate variant keys detected in T01.",
    call. = FALSE
  )
}

if (anyDuplicated(keys_T02)) {
  stop(
    "Duplicate variant keys detected in T02.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# Identify exact SNP intersection
# ------------------------------------------------------------

shared_keys_T01_T02 <- intersect(
  keys_T01,
  keys_T02
)

idx_T01 <- match(
  shared_keys_T01_T02,
  keys_T01
)

idx_T02 <- match(
  shared_keys_T01_T02,
  keys_T02
)

if (
  anyNA(idx_T01) ||
  anyNA(idx_T02)
) {
  stop(
    "Shared SNP indices could not be matched correctly.",
    call. = FALSE
  )
}


# Preserve the same SNP order in both VCF objects.
shared_vcf_T01 <- shared_vcf_T01[
  idx_T01,
]

shared_vcf_T02 <- shared_vcf_T02[
  idx_T02,
]


# Validate exact locus identity and order.
if (
  !identical(
    variant_keys(shared_vcf_T01),
    variant_keys(shared_vcf_T02)
  )
) {
  stop(
    "T01 and T02 shared VCFs do not contain identical SNPs in identical order.",
    call. = FALSE
  )
}


n_shared_snps <- length(
  shared_keys_T01_T02
)

message(
  sprintf(
    "Exact shared SNPs: %d",
    n_shared_snps
  )
)


# ------------------------------------------------------------
# Function for shared-site PCA
# ------------------------------------------------------------

run_shared_pca <- function(
  vcf_object,
  dataset
) {

  vcf_ids <- colnames(
    vcf_object@gt
  )[-1]

  if (
    length(vcf_ids) != 79 ||
    anyDuplicated(vcf_ids)
  ) {
    stop(
      dataset,
      " shared-site VCF does not contain 79 unique individuals.",
      call. = FALSE
    )
  }

  if (
    !setequal(
      vcf_ids,
      metadata$VCF_ID
    )
  ) {
    stop(
      "Sample IDs differ between ",
      dataset,
      " shared-site VCF and metadata.",
      call. = FALSE
    )
  }

  dataset_metadata <- metadata[
    match(
      vcf_ids,
      metadata$VCF_ID
    ),
    ,
    drop = FALSE
  ]

  if (
    anyNA(
      dataset_metadata$VCF_ID
    )
  ) {
    stop(
      "Metadata matching failed for ",
      dataset,
      ".",
      call. = FALSE
    )
  }


  # Convert to genlight.
  gl <- vcfR2genlight(
    vcf_object
  )

  ploidy(gl) <- 2

  pop(gl) <-
    dataset_metadata$SITE_NAME


  # PCA using the same procedure as the full-core analysis.
  max_components <- min(
    nInd(gl) - 1L,
    nLoc(gl)
  )

  pca <- glPca(
    gl,
    nf = max_components,
    parallel = FALSE
  )

  explained_variance <-
    100 *
    pca$eig /
    sum(pca$eig)


  # Scores.
  scores <- as.data.frame(
    pca$scores
  )

  scores$VCF_ID <- vcf_ids

  scores <- merge(
    scores,
    dataset_metadata,
    by = "VCF_ID",
    sort = FALSE
  )

  scores <- scores[
    match(
      vcf_ids,
      scores$VCF_ID
    ),
    ,
    drop = FALSE
  ]

  scores$DATASET <- dataset

  scores$TREATMENT <-
    treatment_names[[dataset]]

  scores$SITE_CODE <- sub(
    "^[0-9]+",
    "",
    scores$SITE_NAME
  )

  site_order <- unique(
    sub(
      "^[0-9]+",
      "",
      dataset_metadata$SITE_NAME
    )
  )

  scores$SITE_CODE <- factor(
    scores$SITE_CODE,
    levels = site_order
  )

  scores$ZONE <- factor(
    toupper(
      scores$ZONE
    ),
    levels = c(
      "NORTH",
      "SOUTH"
    )
  )


  # Save shared-site PCA results.
  write.csv(
    scores,
    file.path(
      output_dir,
      paste0(
        dataset,
        "_shared_T01_T02_pca_scores.csv"
      )
    ),
    row.names = FALSE
  )

  variance_table <- data.frame(
    DATASET = dataset,
    TREATMENT =
      treatment_names[[dataset]],
    COMPONENT =
      seq_along(
        explained_variance
      ),
    EXPLAINED_VARIANCE_PERCENT =
      explained_variance,
    CUMULATIVE_VARIANCE_PERCENT =
      cumsum(
        explained_variance
      )
  )

  write.csv(
    variance_table,
    file.path(
      output_dir,
      paste0(
        dataset,
        "_shared_T01_T02_pca_explained_variance.csv"
      )
    ),
    row.names = FALSE
  )


  list(
    scores = scores,
    variance =
      explained_variance,
    n_snps =
      nLoc(gl)
  )
}


# ------------------------------------------------------------
# Run shared-site PCAs
# ------------------------------------------------------------

shared_pca_T01 <- run_shared_pca(
  shared_vcf_T01,
  "T01"
)

shared_pca_T02 <- run_shared_pca(
  shared_vcf_T02,
  "T02"
)


# ------------------------------------------------------------
# Shared-site Procrustes similarity
# ------------------------------------------------------------

shared_scores_T01 <-
  shared_pca_T01$scores

shared_scores_T02 <-
  shared_pca_T02$scores

shared_ids <- intersect(
  shared_scores_T01$VCF_ID,
  shared_scores_T02$VCF_ID
)

shared_scores_T01 <-
  shared_scores_T01[
    match(
      shared_ids,
      shared_scores_T01$VCF_ID
    ),
    ,
    drop = FALSE
  ]

shared_scores_T02 <-
  shared_scores_T02[
    match(
      shared_ids,
      shared_scores_T02$VCF_ID
    ),
    ,
    drop = FALSE
  ]

shared_procrustes_fit <- vegan::procrustes(
  shared_scores_T01[
    ,
    c(
      "PC1",
      "PC2"
    )
  ],
  shared_scores_T02[
    ,
    c(
      "PC1",
      "PC2"
    )
  ],
  symmetric = TRUE,
  scale = TRUE
)

shared_procrustes <- sqrt(max(0, 1 - shared_procrustes_fit$ss))


# ------------------------------------------------------------
# Shared-site summary table
# ------------------------------------------------------------

shared_summary <- data.frame(
  DATASET = c(
    "T01",
    "T02"
  ),
  TREATMENT = c(
    treatment_names[["T01"]],
    treatment_names[["T02"]]
  ),
  N_SHARED_SNPS = c(
    shared_pca_T01$n_snps,
    shared_pca_T02$n_snps
  ),
  PC1_PERCENT = c(
    shared_pca_T01$variance[1],
    shared_pca_T02$variance[1]
  ),
  PC2_PERCENT = c(
    shared_pca_T01$variance[2],
    shared_pca_T02$variance[2]
  ),
  PC1_PC2_PERCENT = c(
    sum(
      shared_pca_T01$variance[1:2]
    ),
    sum(
      shared_pca_T02$variance[1:2]
    )
  )
)

write.csv(
  shared_summary,
  file.path(
    output_dir,
    "pca_T01_T02_shared_sites_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    DATASET_A = "T01",
    DATASET_B = "T02",
    N_SHARED_SNPS =
      n_shared_snps,
    N_INDIVIDUALS =
      length(shared_ids),
    PROCRUSTES_SIMILARITY_PC1_PC2 =
      shared_procrustes
  ),
  file.path(
    output_dir,
    "pca_T01_T02_shared_sites_procrustes.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Two-panel shared-site PCA figure
#
# Because both analyses use the same SNP set, fixed scales are
# used here. Axis signs remain arbitrary in PCA; Procrustes
# similarity provides the formal comparison.
# ------------------------------------------------------------

shared_plot_scores <- rbind(
  shared_pca_T01$scores,
  shared_pca_T02$scores
)

shared_labels <- c(
  T01 = sprintf(
    "T01 — Lax\n%d shared SNPs | PC1 %.2f%% | PC2 %.2f%%",
    n_shared_snps,
    shared_pca_T01$variance[1],
    shared_pca_T01$variance[2]
  ),
  T02 = sprintf(
    "T02 — Intermediate\n%d shared SNPs | PC1 %.2f%% | PC2 %.2f%%",
    n_shared_snps,
    shared_pca_T02$variance[1],
    shared_pca_T02$variance[2]
  )
)

shared_plot_scores$FACET_LABEL <- factor(
  shared_plot_scores$DATASET,
  levels = c(
    "T01",
    "T02"
  ),
  labels = unname(
    shared_labels[
      c(
        "T01",
        "T02"
      )
    ]
  )
)

shared_plot <- ggplot(
  shared_plot_scores,
  aes(
    x = PC1,
    y = PC2,
    fill = SITE_CODE,
    shape = ZONE
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.3
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.3
  ) +
  geom_point(
    size = 4,
    alpha = 0.65,
    colour = "black",
    stroke = 0.4
  ) +
  facet_wrap(
    ~ FACET_LABEL,
    nrow = 1,
    scales = "fixed"
  ) +
  scale_fill_manual(
    values = site_colors,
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
        size = 3.5
      )
    ),
    fill = guide_legend(
      order = 2,
      override.aes = list(
        shape = 21,
        colour = "black",
        alpha = 1,
        size = 3.5
      )
    )
  ) +
  labs(
    title =
      "PCA comparison using identical SNPs",
    subtitle =
      "T01 and T02 restricted to their exact shared core SNP set.",
    x = "PC1 score",
    y = "PC2 score",
    fill = "Sampling site",
    shape = "Geographic zone"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid =
      element_blank(),
    legend.position =
      "right",
    strip.text =
      element_text(
        size = 11,
        face = "bold"
      )
  )

ggsave(
  filename = file.path(
    output_dir,
    "pca_T01_T02_shared_sites_comparison.png"
  ),
  plot = shared_plot,
  width = 12,
  height = 6,
  dpi = 300
)

ggsave(
  filename = file.path(
    output_dir,
    "pca_T01_T02_shared_sites_comparison.pdf"
  ),
  plot = shared_plot,
  width = 12,
  height = 6
)


# ------------------------------------------------------------
# Shared-site console summary
# ------------------------------------------------------------

message("")
message(
  "=== T01-T02 shared-site PCA ==="
)

message(
  sprintf(
    "Shared SNPs: %d",
    n_shared_snps
  )
)

message(
  sprintf(
    "T01: PC1 %.2f%% | PC2 %.2f%% | PC1+PC2 %.2f%%",
    shared_pca_T01$variance[1],
    shared_pca_T01$variance[2],
    sum(
      shared_pca_T01$variance[1:2]
    )
  )
)

message(
  sprintf(
    "T02: PC1 %.2f%% | PC2 %.2f%% | PC1+PC2 %.2f%%",
    shared_pca_T02$variance[1],
    shared_pca_T02$variance[2],
    sum(
      shared_pca_T02$variance[1:2]
    )
  )
)

message(
  sprintf(
    "Shared-site T01 vs T02 Procrustes similarity: %.6f",
    shared_procrustes
  )
)



# ------------------------------------------------------------
# Console summary
# ------------------------------------------------------------

message("")
message(
  "=== PCA trimming sensitivity summary ==="
)

for (i in seq_len(
  nrow(pca_summary)
)) {

  x <- pca_summary[i, ]

  message(
    sprintf(
      "%s — %s: %d SNPs | PC1 %.2f%% | PC2 %.2f%% | PC1+PC2 %.2f%%",
      x$DATASET,
      x$TREATMENT,
      x$N_SNPS,
      x$PC1_PERCENT,
      x$PC2_PERCENT,
      x$PC1_PC2_PERCENT
    )
  )
}


message("")
message(
  "=== Pairwise PC1-PC2 Procrustes similarity ==="
)

for (i in seq_len(
  nrow(procrustes_table)
)) {

  x <- procrustes_table[i, ]

  message(
    sprintf(
      "%s vs %s: %.6f",
      x$DATASET_A,
      x$DATASET_B,
      x$PROCRUSTES_SIMILARITY_PC1_PC2
    )
  )
}


message("")
message(
  "Combined PCA figure:"
)

message(
  file.path(
    output_dir,
    "pca_trimming_comparison.png"
  )
)


message("")
message(
  "Results written to:"
)

message(
  output_dir
)
