# Cross-validated site-assignment diagnostic for the final DAPC.
#
# Purpose:
#   Identify which a priori sampling sites are confused with
#   one another during validation.
#
# This is a diagnostic complement to xvalDapc().
#
# Final DAPC settings:
#   79 individuals
#   2,056 SNPs
#   9 a priori sampling sites
#   12 retained PCs
#   8 discriminant axes
#
# Cross-validation:
#   stratified by sampling site
#   100 replicates
#   requested training proportion = 0.90
#   effective training proportion = 2/3
#
# The effective training proportion is constrained by the
# smallest group (IT, n = 3), ensuring that every site has
# representatives in both training and validation sets.


suppressPackageStartupMessages({
  library(vcfR)
  library(adegenet)
  library(ade4)
  library(ggplot2)
})


# ============================================================
# Paths
# ============================================================

repo_root <-
  normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset = getwd()), mustWork = TRUE)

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

xval_path <- file.path(
  repo_root,
  "results",
  "population_structure",
  "dapc_xval_focused.rds"
)

output_dir <- file.path(
  repo_root,
  "results",
  "population_structure"
)


# ============================================================
# Settings
# ============================================================

SEED <- 999
N_REP <- 100
REQUESTED_TRAINING_SET <- 0.90
N_DA <- 8


# ============================================================
# Read metadata
# ============================================================

metadata <- read.csv(
  metadata_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata$SITE_CODE <- sub(
  "^[0-9]+",
  "",
  metadata$SITE_ORDER_NS
)

site_labels <- unique(
  metadata$SITE_ORDER_NS
)

site_numbers <- as.integer(
  sub(
    "^([0-9]+).*",
    "\\1",
    site_labels
  )
)

site_order <- sub(
  "^[0-9]+",
  "",
  site_labels[
    order(site_numbers)
  ]
)


# ============================================================
# Read VCF
# ============================================================

vcf <- read.vcfR(
  vcf_path,
  verbose = FALSE
)

vcf_ids <- colnames(
  vcf@gt
)[-1]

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
    "VCF_ID matching failed.",
    call. = FALSE
  )
}


# ============================================================
# VCF -> genotype matrix
# ============================================================

gl <- vcfR2genlight(
  vcf
)

ploidy(gl) <- 2

genotype_matrix <- tab(
  gl,
  NA.method = "mean"
)

rownames(
  genotype_matrix
) <- vcf_ids

site_groups <- factor(
  metadata$SITE_CODE,
  levels = site_order
)

group_sizes <- table(
  site_groups
)


# ============================================================
# Recover selected number of PCs from xvalDapc
# ============================================================

xval <- readRDS(
  xval_path
)

N_PCA <- as.integer(
  xval[[
    "Number of PCs Achieving Lowest MSE"
  ]]
)

if (
  N_PCA != 12
) {
  warning(
    "Expected 12 selected PCs; recovered ",
    N_PCA,
    "."
  )
}


# ============================================================
# Effective training proportion
# ============================================================

min_group_size <- min(
  group_sizes
)

max_training_set <- (
  min_group_size - 1
) / min_group_size

training_set <- min(
  REQUESTED_TRAINING_SET,
  max_training_set
)


# ============================================================
# PCA used by the cross-validation
#
# This follows the logic used internally by xvalDapc:
# PCA is calculated before the stratified DAPC training runs.
# ============================================================

pca_full <- ade4::dudi.pca(
  genotype_matrix,
  nf = max(30, N_PCA),
  scannf = FALSE,
  center = TRUE,
  scale = FALSE
)


# ============================================================
# Storage
# ============================================================

confusion_counts <- matrix(
  0L,
  nrow = length(site_order),
  ncol = length(site_order),
  dimnames = list(
    observed = site_order,
    assigned = site_order
  )
)

prediction_rows <- list()
replicate_rows <- list()

row_counter <- 1L


# ============================================================
# Stratified cross-validation
# ============================================================

set.seed(
  SEED
)

for (
  rep in seq_len(N_REP)
) {

  train_idx <- unlist(
    lapply(
      site_order,
      function(site) {

        idx <- which(
          site_groups == site
        )

        n_train <- floor(
          training_set *
          length(idx)
        )

        sample(
          idx,
          size = n_train,
          replace = FALSE
        )
      }
    ),
    use.names = FALSE
  )

  validation_idx <- setdiff(
    seq_len(
      nrow(genotype_matrix)
    ),
    train_idx
  )


  train_data <- genotype_matrix[
    train_idx,
    ,
    drop = FALSE
  ]

  validation_data <- genotype_matrix[
    validation_idx,
    ,
    drop = FALSE
  ]

  train_groups <- droplevels(
    site_groups[
      train_idx
    ]
  )

  validation_groups <- factor(
    site_groups[
      validation_idx
    ],
    levels = site_order
  )


  # Match the implementation used internally by xvalDapc:
  # restrict the PCA scores to the current training samples.

  pca_training <- pca_full

  pca_training$li <- pca_full$li[
    train_idx,
    ,
    drop = FALSE
  ]


  dapc_fit <- suppressWarnings(
    dapc(
      train_data,
      train_groups,
      dudi = pca_training,
      n.pca = N_PCA,
      n.da = N_DA
    )
  )


  prediction <- predict(
    dapc_fit,
    newdata = validation_data
  )


  assigned_groups <- factor(
    as.character(
      prediction$assign
    ),
    levels = site_order
  )


  # ----------------------------------------------------------
  # Confusion counts
  # ----------------------------------------------------------

  confusion_counts <-
    confusion_counts +
    table(
      observed = validation_groups,
      assigned = assigned_groups
    )


  # ----------------------------------------------------------
  # Individual validation predictions
  # ----------------------------------------------------------

  current_predictions <- data.frame(
    replicate = rep,
    VCF_ID = vcf_ids[
      validation_idx
    ],
    ID = metadata$ID[
      validation_idx
    ],
    observed_site =
      as.character(
        validation_groups
      ),
    assigned_site =
      as.character(
        assigned_groups
      ),
    correct =
      as.character(
        validation_groups
      ) ==
      as.character(
        assigned_groups
      ),
    stringsAsFactors = FALSE
  )

  prediction_rows[[
    row_counter
  ]] <- current_predictions

  row_counter <-
    row_counter + 1L


  # ----------------------------------------------------------
  # Replicate-level success
  #
  # group_mean_success matches the "groupMean" concept used
  # by xvalDapc: each sampling site contributes equally.
  # ----------------------------------------------------------

  success_by_site <- tapply(
    current_predictions$correct,
    current_predictions$observed_site,
    mean
  )

  replicate_rows[[rep]] <- data.frame(
    replicate = rep,

    group_mean_success =
      mean(
        success_by_site,
        na.rm = TRUE
      ),

    pooled_success =
      mean(
        current_predictions$correct
      ),

    n_validation =
      nrow(
        current_predictions
      )
  )
}


# ============================================================
# Combine results
# ============================================================

predictions <- do.call(
  rbind,
  prediction_rows
)

replicate_summary <- do.call(
  rbind,
  replicate_rows
)


# ============================================================
# Row-normalized confusion matrix
# ============================================================

confusion_proportions <- prop.table(
  confusion_counts,
  margin = 1
)


# ============================================================
# Per-site cross-validated success
# ============================================================

site_success <- data.frame(
  SITE_CODE = site_order,

  N_VALIDATION_PREDICTIONS =
    rowSums(
      confusion_counts
    ),

  N_CORRECT =
    diag(
      confusion_counts
    ),

  CV_SUCCESS =
    diag(
      confusion_proportions
    )
)


# ============================================================
# Write tables
# ============================================================

write.csv(
  as.data.frame.matrix(
    confusion_counts
  ),
  file.path(
    output_dir,
    "dapc_cv_confusion_counts.csv"
  )
)

write.csv(
  as.data.frame.matrix(
    confusion_proportions
  ),
  file.path(
    output_dir,
    "dapc_cv_confusion_proportions.csv"
  )
)

write.csv(
  site_success,
  file.path(
    output_dir,
    "dapc_cv_site_success.csv"
  ),
  row.names = FALSE
)

write.csv(
  predictions,
  file.path(
    output_dir,
    "dapc_cv_validation_predictions.csv"
  ),
  row.names = FALSE
)

write.csv(
  replicate_summary,
  file.path(
    output_dir,
    "dapc_cv_replicate_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Confusion heatmap
# ============================================================

heatmap_data <- as.data.frame(
  confusion_proportions
)

colnames(
  heatmap_data
) <- c(
  "Observed",
  "Assigned",
  "Proportion"
)

heatmap_data$Observed <- factor(
  heatmap_data$Observed,
  levels = rev(site_order)
)

heatmap_data$Assigned <- factor(
  heatmap_data$Assigned,
  levels = site_order
)


heatmap_plot <- ggplot(
  heatmap_data,
  aes(
    x = Assigned,
    y = Observed,
    fill = Proportion
  )
) +

  geom_tile() +

  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        Proportion
      )
    ),
    size = 3.5
  ) +

  scale_fill_gradient(
    low = "white",
    high = "black",
    limits = c(
      0,
      1
    )
  ) +

  labs(
    x = "Assigned sampling site",
    y = "Observed sampling site",
    fill = "Proportion"
  ) +

  theme_bw(
    base_size = 12
  ) +

  theme(
    panel.grid =
      element_blank()
  )


ggsave(
  file.path(
    output_dir,
    "dapc_cv_confusion_heatmap.png"
  ),
  heatmap_plot,
  width = 8,
  height = 7,
  dpi = 300
)


# ============================================================
# Console summary
# ============================================================

message("")
message(
  "=== Fixed-12-PC cross-validation diagnostic ==="
)

message(
  sprintf(
    "Replicates: %d",
    N_REP
  )
)

message(
  sprintf(
    "Training proportion: %.3f",
    training_set
  )
)

message(
  sprintf(
    "Mean group-wise success: %.4f",
    mean(
      replicate_summary$group_mean_success
    )
  )
)

message(
  sprintf(
    "Mean pooled individual success: %.4f",
    mean(
      replicate_summary$pooled_success
    )
  )
)

message("")
message(
  "=== Cross-validated success by site ==="
)

for (
  i in seq_len(
    nrow(site_success)
  )
) {

  message(
    sprintf(
      "%s: %.3f (%d/%d validation predictions)",
      site_success$SITE_CODE[i],
      site_success$CV_SUCCESS[i],
      site_success$N_CORRECT[i],
      site_success$N_VALIDATION_PREDICTIONS[i]
    )
  )
}

message("")
message(
  "Results written to:"
)

message(
  output_dir
)
