#!/usr/bin/env Rscript


# ============================================================
# PCA sensitivity to LD pruning
#
# Purpose:
# Compare population-structure PCA under several LD-pruning
# thresholds while keeping the frequency criterion fixed at
# MAC >= 3.
#
# This isolates the effect of LD pruning from the effect of
# allele-frequency filtering.
# ============================================================


suppressPackageStartupMessages({
  library(vcfR)
  library(adegenet)
  library(ggplot2)
})


# ------------------------------------------------------------
# Project paths
# ------------------------------------------------------------

project_root <-
  normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset = getwd()), mustWork = TRUE)

vcf_dir <- file.path(
  project_root,
  "results",
  "ld_maf_qc",
  "pca_ld_sensitivity",
  "vcfs"
)

output_dir <- file.path(
  project_root,
  "results",
  "ld_maf_qc",
  "pca_ld_sensitivity",
  "pca"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

metadata_file <- file.path(
  project_root,
  "metadata",
  "Qmacdougallii_79ind_metadata.csv"
)


# ------------------------------------------------------------
# Input datasets
# ------------------------------------------------------------

datasets <- data.frame(
  DATASET = c(
    "MAC3_noLD",
    "MAC3_R2_0.8",
    "MAC3_R2_0.5",
    "MAC3_R2_0.2"
  ),

  LABEL = c(
    "MAC >= 3, no LD pruning",
    "MAC >= 3, 500 kb, r2 < 0.8",
    "MAC >= 3, 500 kb, r2 < 0.5",
    "MAC >= 3, 500 kb, r2 < 0.2"
  ),

  VCF = c(
    file.path(
      vcf_dir,
      "T01_MAC3_noLD.vcf"
    ),
    file.path(
      vcf_dir,
      "T01_MAC3_W500kb_R2_0.8.vcf"
    ),
    file.path(
      vcf_dir,
      "T01_MAC3_W500kb_R2_0.5.vcf"
    ),
    file.path(
      vcf_dir,
      "T01_MAC3_W500kb_R2_0.2.vcf"
    )
  ),

  stringsAsFactors = FALSE
)


# ------------------------------------------------------------
# Validate files
# ------------------------------------------------------------

missing_vcfs <- datasets$VCF[
  !file.exists(
    datasets$VCF
  )
]

if (
  length(missing_vcfs) > 0
) {

  stop(
    paste(
      "Missing VCF(s):",
      paste(
        missing_vcfs,
        collapse = "\n"
      ),
      sep = "\n"
    ),
    call. = FALSE
  )
}

if (
  !file.exists(
    metadata_file
  )
) {

  stop(
    "Metadata file not found: ",
    metadata_file,
    call. = FALSE
  )
}


# ------------------------------------------------------------
# Metadata
# ------------------------------------------------------------

metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_metadata_columns <- c(
  "ID",
  "VCF_ID",
  "SITE_NAME",
  "ZONE"
)

missing_columns <- setdiff(
  required_metadata_columns,
  colnames(metadata)
)

if (
  length(missing_columns) > 0
) {

  stop(
    "Missing metadata columns: ",
    paste(
      missing_columns,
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
    metadata$VCF_ID
  )
) {

  stop(
    "Duplicated VCF_ID values in metadata.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# Plot aesthetics
# ------------------------------------------------------------

site_colors <- c(
  CZ = "#E69F00",
  MT = "#56B4E9",
  MC = "#009E73",
  MB = "#F0E442",
  CY = "#0072B2",
  LS = "#D55E00",
  PZ = "#CC79A7",
  CR = "#999999",
  IT = "#000000"
)

zone_shapes <- c(
  NORTH = 21,
  SOUTH = 24
)


# ------------------------------------------------------------
# Orthogonal Procrustes similarity
#
# Scores are centered. The singular values of X'Y give the
# maximum correlation obtainable after orthogonal
# rotation/reflection.
#
# The normalization makes the statistic insensitive to global
# scale differences.
#
# 1 = identical configuration up to rotation/reflection/scale.
# ------------------------------------------------------------

procrustes_similarity <- function(
  x,
  y
) {

  x <- as.matrix(
    x
  )

  y <- as.matrix(
    y
  )

  if (
    nrow(x) != nrow(y)
  ) {

    stop(
      "Procrustes matrices contain different numbers of individuals.",
      call. = FALSE
    )
  }

  x <- scale(
    x,
    center = TRUE,
    scale = FALSE
  )

  y <- scale(
    y,
    center = TRUE,
    scale = FALSE
  )

  singular_values <- svd(
    crossprod(
      x,
      y
    )
  )$d

  numerator <- sum(
    singular_values
  )

  denominator <- sqrt(
    sum(x^2)
    *
    sum(y^2)
  )

  numerator / denominator
}


# ------------------------------------------------------------
# Storage
# ------------------------------------------------------------

pca_results <- list()

summary_rows <- list()


# ------------------------------------------------------------
# PCA loop
# ------------------------------------------------------------

for (
  i in seq_len(
    nrow(datasets)
  )
) {

  dataset <- datasets$DATASET[i]
  label <- datasets$LABEL[i]
  vcf_file <- datasets$VCF[i]

  message("")
  message(
    "========================================"
  )
  message(
    dataset,
    " - ",
    label
  )
  message(
    "========================================"
  )

  message(
    "Reading: ",
    vcf_file
  )


  # ----------------------------------------------------------
  # Read VCF
  # ----------------------------------------------------------

  vcf <- read.vcfR(
    vcf_file,
    verbose = FALSE
  )

  vcf_ids <- colnames(
    vcf@gt
  )[-1]

  n_individuals <- length(
    vcf_ids
  )

  n_snps <- nrow(
    vcf@fix
  )

  message(
    sprintf(
      "%s: %d individuals, %d SNPs.",
      dataset,
      n_individuals,
      n_snps
    )
  )


  # ----------------------------------------------------------
  # Sample validation
  # ----------------------------------------------------------

  if (
    n_individuals != 79
  ) {

    stop(
      dataset,
      ": expected 79 individuals; found ",
      n_individuals,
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
      dataset,
      ": duplicated VCF sample IDs.",
      call. = FALSE
    )
  }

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
        dataset,
        ": sample IDs differ between VCF and metadata.\n",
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


  dataset_metadata <- metadata[
    match(
      vcf_ids,
      metadata$VCF_ID
    ),
    ,
    drop = FALSE
  ]

  if (
    !identical(
      dataset_metadata$VCF_ID,
      vcf_ids
    )
  ) {

    stop(
      dataset,
      ": metadata order could not be matched to VCF order.",
      call. = FALSE
    )
  }


  # ----------------------------------------------------------
  # Convert VCF -> genlight
  # ----------------------------------------------------------

  gl <- vcfR2genlight(
    vcf
  )

  ploidy(gl) <- 2

  pop(gl) <-
    dataset_metadata$SITE_NAME


  # ----------------------------------------------------------
  # PCA
  # ----------------------------------------------------------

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
    sum(
      pca$eig
    )

  pc1 <- explained_variance[1]
  pc2 <- explained_variance[2]


  # ----------------------------------------------------------
  # Scores
  # ----------------------------------------------------------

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
  scores$LABEL <- label

  scores$SITE_CODE <- sub(
    "^[0-9]+",
    "",
    scores$SITE_NAME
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


  # ----------------------------------------------------------
  # Save scores
  # ----------------------------------------------------------

  write.csv(
    scores,
    file.path(
      output_dir,
      paste0(
        dataset,
        "_pca_scores.csv"
      )
    ),
    row.names = FALSE
  )


  variance_table <- data.frame(
    DATASET = dataset,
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
        "_pca_explained_variance.csv"
      )
    ),
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # Store
  # ----------------------------------------------------------

  pca_results[[dataset]] <- list(
    scores = scores,
    variance =
      explained_variance,
    n_snps =
      n_snps,
    label =
      label
  )

  summary_rows[[dataset]] <- data.frame(
    DATASET = dataset,
    LABEL = label,
    N_SNPS = n_snps,
    PC1_PERCENT = pc1,
    PC2_PERCENT = pc2,
    PC1_PC2_PERCENT =
      pc1 + pc2
  )


  message(
    sprintf(
      "%s PCA: PC1 = %.2f%%, PC2 = %.2f%%, cumulative = %.2f%%.",
      dataset,
      pc1,
      pc2,
      pc1 + pc2
    )
  )
}


# ------------------------------------------------------------
# PCA summary
# ------------------------------------------------------------

pca_summary <- do.call(
  rbind,
  summary_rows
)

rownames(
  pca_summary
) <- NULL

write.csv(
  pca_summary,
  file.path(
    output_dir,
    "T01_MAC3_ld_pca_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Pairwise Procrustes similarity
#
# Reference dataset:
# MAC >= 3, no LD pruning.
# ------------------------------------------------------------

reference_dataset <-
  "MAC3_noLD"

reference_scores <-
  pca_results[[reference_dataset]]$scores

comparison_datasets <- c(
  "MAC3_R2_0.8",
  "MAC3_R2_0.5",
  "MAC3_R2_0.2"
)

procrustes_rows <- list()

for (
  dataset in comparison_datasets
) {

  comparison_scores <-
    pca_results[[dataset]]$scores

  common_ids <- intersect(
    reference_scores$VCF_ID,
    comparison_scores$VCF_ID
  )

  reference_ordered <-
    reference_scores[
      match(
        common_ids,
        reference_scores$VCF_ID
      ),
      ,
      drop = FALSE
    ]

  comparison_ordered <-
    comparison_scores[
      match(
        common_ids,
        comparison_scores$VCF_ID
      ),
      ,
      drop = FALSE
    ]

  similarity <-
    procrustes_similarity(
      reference_ordered[
        ,
        c(
          "PC1",
          "PC2"
        )
      ],
      comparison_ordered[
        ,
        c(
          "PC1",
          "PC2"
        )
      ]
    )

  procrustes_rows[[dataset]] <-
    data.frame(
      REFERENCE =
        reference_dataset,
      COMPARISON =
        dataset,
      N_INDIVIDUALS =
        length(
          common_ids
        ),
      PROCRUSTES_PC1_PC2 =
        similarity
    )
}

procrustes_summary <- do.call(
  rbind,
  procrustes_rows
)

rownames(
  procrustes_summary
) <- NULL

write.csv(
  procrustes_summary,
  file.path(
    output_dir,
    "T01_MAC3_ld_pca_procrustes.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Combined PCA figure
# ------------------------------------------------------------

all_scores <- do.call(
  rbind,
  lapply(
    pca_results,
    function(x) {
      x$scores
    }
  )
)

facet_labels <- setNames(
  paste0(
    pca_summary$LABEL,
    "\n",
    pca_summary$N_SNPS,
    " SNPs | PC1 ",
    sprintf(
      "%.2f",
      pca_summary$PC1_PERCENT
    ),
    "% | PC2 ",
    sprintf(
      "%.2f",
      pca_summary$PC2_PERCENT
    ),
    "%"
  ),
  pca_summary$DATASET
)

all_scores$FACET_LABEL <- factor(
  all_scores$DATASET,
  levels =
    pca_summary$DATASET,
  labels =
    facet_labels[
      pca_summary$DATASET
    ]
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
    size = 3.4,
    alpha = 0.7,
    colour = "black",
    stroke = 0.35
  ) +

  facet_wrap(
    ~ FACET_LABEL,
    ncol = 2,
    scales = "free"
  ) +

  scale_fill_manual(
    values =
      site_colors,
    drop = FALSE
  ) +

  scale_shape_manual(
    values =
      zone_shapes,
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
      "PCA sensitivity to LD pruning",
    subtitle =
      "T01 Lax; MAC >= 3 fixed across all datasets",
    x =
      "PC1 score",
    y =
      "PC2 score",
    fill =
      "Sampling site",
    shape =
      "Geographic sector"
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
        size = 9.5,
        face = "bold"
      )
  )


ggsave(
  filename = file.path(
    output_dir,
    "T01_MAC3_pca_ld_sensitivity.png"
  ),
  plot =
    combined_plot,
  width = 12,
  height = 9,
  dpi = 300
)

ggsave(
  filename = file.path(
    output_dir,
    "T01_MAC3_pca_ld_sensitivity.pdf"
  ),
  plot =
    combined_plot,
  width = 12,
  height = 9
)


# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

message("")
message(
  "=== PCA LD sensitivity summary ==="
)

for (
  i in seq_len(
    nrow(
      pca_summary
    )
  )
) {

  message(
    sprintf(
      "%s: %d SNPs | PC1 %.2f%% | PC2 %.2f%% | PC1+PC2 %.2f%%",
      pca_summary$DATASET[i],
      pca_summary$N_SNPS[i],
      pca_summary$PC1_PERCENT[i],
      pca_summary$PC2_PERCENT[i],
      pca_summary$PC1_PC2_PERCENT[i]
    )
  )
}

message("")
message(
  "=== Procrustes vs MAC>=3 no-LD reference ==="
)

for (
  i in seq_len(
    nrow(
      procrustes_summary
    )
  )
) {

  message(
    sprintf(
      "%s vs %s: %.6f",
      procrustes_summary$REFERENCE[i],
      procrustes_summary$COMPARISON[i],
      procrustes_summary$PROCRUSTES_PC1_PC2[i]
    )
  )
}

message("")
message(
  "Combined figure:"
)

message(
  file.path(
    output_dir,
    "T01_MAC3_pca_ld_sensitivity.png"
  )
)

message("")
message(
  "Results written to:"
)

message(
  output_dir
)
