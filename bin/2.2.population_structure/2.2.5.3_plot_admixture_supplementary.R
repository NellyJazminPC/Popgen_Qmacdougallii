# Figure S2
# ADMIXTURE model assessment, replicate stability,
# and ancestry coefficients
#
# Quercus macdougallii
#
# Panel A:
#   fivefold CV error, K = 1-10, 10 runs per K
#
# Panel B:
#   replicate concordance measured as pairwise JSD
#
# Panel C:
#   highest-log-likelihood run for each K = 1-10
#   after label alignment across K for visualization
#
# IMPORTANT:
#   K is assessed from CV error.
#   Log-likelihood is used only to select a representative
#   optimized run within each K.
#
# Individuals are plotted in the fixed geographic order:
# CZ -> MT -> CY -> MB -> MC -> LS -> IT -> CR -> PZ


# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "ggplot2",
  "gridExtra",
  "pophelper"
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
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(gridExtra)
  library(pophelper)
})


# ============================================================
# Paths
# ============================================================

repo_root <-
  normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset = getwd()), mustWork = TRUE)

runs_file <- file.path(
  repo_root,
  "data",
  "1.4.population_structure",
  "admixture_output",
  "admixture_cv_replicates.tsv"
)

stability_file <- file.path(
  repo_root,
  "results",
  "population_structure",
  "admixture_replicate_stability",
  "admixture_replicate_stability_summary.csv"
)

fam_file <- file.path(
  repo_root,
  "data",
  "1.4.population_structure",
  "admixture_input",
  "qmacd_T01_qrob_NS79_MAC3_LD500kb_R2_0.2_admixture.fam"
)

metadata_file <- file.path(
  repo_root,
  "metadata",
  "Qmacdougallii_79ind_metadata.csv"
)

output_dir <- file.path(
  repo_root,
  "results",
  "population_structure",
  "supplementary"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


for (f in c(
  runs_file,
  stability_file,
  fam_file,
  metadata_file
)) {

  if (!file.exists(f)) {
    stop(
      "Missing input: ",
      f,
      call. = FALSE
    )
  }
}


# ============================================================
# Read ADMIXTURE run information
# ============================================================

runs <- read.delim(
  runs_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (nrow(runs) != 100) {
  stop(
    "Expected 100 ADMIXTURE runs; found ",
    nrow(runs),
    ".",
    call. = FALSE
  )
}


# ============================================================
# CV summary
# ============================================================

cv_summary <- do.call(
  rbind,
  lapply(
    split(runs, runs$K),
    function(x) {

      data.frame(
        K = unique(x$K),
        mean_CV = mean(x$CV_error),
        sd_CV = sd(x$CV_error)
      )
    }
  )
)

rownames(cv_summary) <- NULL

cv_summary <- cv_summary[
  order(cv_summary$K),
  ,
  drop = FALSE
]


# ============================================================
# Panel A: cross-validation
# ============================================================

panel_A <- ggplot(
  runs,
  aes(
    x = K,
    y = CV_error
  )
) +

  geom_point(
    position = position_jitter(
      width = 0.11,
      height = 0,
      seed = 12345
    ),
    shape = 21,
    size = 2.6,
    fill = "#56B4E9",
    colour = "black",
    stroke = 0.4,
    alpha = 0.65
  ) +

  geom_errorbar(
    data = cv_summary,
    aes(
      x = K,
      ymin = mean_CV - sd_CV,
      ymax = mean_CV + sd_CV
    ),
    inherit.aes = FALSE,
    width = 0.16,
    linewidth = 0.65
  ) +

  geom_line(
    data = cv_summary,
    aes(
      x = K,
      y = mean_CV
    ),
    inherit.aes = FALSE,
    linewidth = 0.8
  ) +

  geom_point(
    data = cv_summary,
    aes(
      x = K,
      y = mean_CV
    ),
    inherit.aes = FALSE,
    size = 3.2
  ) +

  scale_x_continuous(
    breaks = 1:10
  ) +

  labs(
    title = "A)",
    x = "Number of ancestral clusters (K)",
    y = "Cross-validation error"
  ) +

  theme_bw(
    base_size = 12
  ) +

  theme(
    panel.grid = element_blank(),

    plot.title = element_text(
      face = "bold",
      size = 14
    )
  )


# ============================================================
# Panel B: replicate stability
# ============================================================

stability <- read.csv(
  stability_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!identical(
  stability$K,
  1:10
)) {
  stop(
    "Unexpected K ordering in stability summary.",
    call. = FALSE
  )
}


stability_long <- rbind(

  data.frame(
    K = stability$K,
    statistic = "Mean pairwise JSD",
    JSD = stability$JSD_all_mean
  ),

  data.frame(
    K = stability$K,
    statistic = "Maximum pairwise JSD",
    JSD = stability$JSD_all_max
  )
)


panel_B <- ggplot(
  stability_long,
  aes(
    x = K,
    y = JSD,
    linetype = statistic,
    shape = statistic
  )
) +

  geom_line(
    linewidth = 0.8
  ) +

  geom_point(
    size = 2.7
  ) +

  scale_x_continuous(
    breaks = 1:10
  ) +

  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +

  labs(
    title = "B)",
    x = "Number of ancestral clusters (K)",
    y = "Jensen–Shannon divergence",
    linetype = NULL,
    shape = NULL
  ) +

  theme_bw(
    base_size = 12
  ) +

  theme(
    panel.grid = element_blank(),

    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    legend.position = "bottom",

    legend.text = element_text(
      size = 9
    )
  )


# ============================================================
# Select highest-log-likelihood run within each K
# ============================================================

best_rows <- lapply(
  split(runs, runs$K),
  function(x) {

    # Highest log-likelihood first.
    # For exact ties, retain the lowest replicate number.

    x <- x[
      order(
        -x$loglikelihood,
        x$replicate
      ),
      ,
      drop = FALSE
    ]

    x[1, , drop = FALSE]
  }
)

best <- do.call(
  rbind,
  best_rows
)

rownames(best) <- NULL

best <- best[
  order(best$K),
  ,
  drop = FALSE
]


# ============================================================
# Resolve Q paths
# ============================================================

resolve_path <- function(x) {

  if (grepl("^/", x)) {
    return(x)
  }

  file.path(
    repo_root,
    x
  )
}

best$Q_path <- vapply(
  best$Q_file,
  resolve_path,
  character(1)
)

if (any(!file.exists(best$Q_path))) {

  stop(
    "One or more representative Q files are missing.",
    call. = FALSE
  )
}


write.csv(
  best,
  file.path(
    output_dir,
    "Figure_S2_ADMIXTURE_representative_runs.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Read representative Q matrices
# ============================================================

q_best <- pophelper::readQ(
  files = best$Q_path,
  filetype = "basic"
)


# Validate that we have one matrix for each K.

observed_K <- vapply(
  q_best,
  ncol,
  integer(1)
)

if (
  length(observed_K) != 10L ||
  !identical(
    sort(
      as.integer(
        unname(observed_K)
      )
    ),
    1:10
  )
) {

  stop(
    paste0(
      "Representative Q matrices do not span K=1-10. ",
      "Observed K values: ",
      paste(
        sort(unname(observed_K)),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


# ============================================================
# Align ancestry-component labels across K
#
# This alignment is only for visualization.
# It is NOT used for model selection.
# ============================================================

q_aligned <- pophelper::alignK(
  q_best,
  type = "across"
)


# ============================================================
# FAM sample order
# ============================================================

fam <- read.table(
  fam_file,
  header = FALSE,
  stringsAsFactors = FALSE
)

if (nrow(fam) != 79) {
  stop(
    "Expected 79 individuals in ADMIXTURE FAM; found ",
    nrow(fam),
    ".",
    call. = FALSE
  )
}

sample_ids <- fam[[2]]


# ============================================================
# Metadata
# ============================================================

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

missing_metadata <- setdiff(
  required_metadata,
  names(metadata)
)

if (length(missing_metadata) > 0) {

  stop(
    "Missing metadata columns: ",
    paste(
      missing_metadata,
      collapse = ", "
    ),
    call. = FALSE
  )
}


metadata_fam <- metadata[
  match(
    sample_ids,
    metadata$VCF_ID
  ),
  ,
  drop = FALSE
]

if (any(is.na(metadata_fam$VCF_ID))) {

  stop(
    "At least one FAM individual is missing from metadata.",
    call. = FALSE
  )
}


if (!identical(
  metadata_fam$VCF_ID,
  sample_ids
)) {

  stop(
    "FAM / metadata matching failed.",
    call. = FALSE
  )
}


# ============================================================
# Geographic plotting order
# ============================================================

site_levels <- c(
  "1CZ",
  "2MT",
  "3CY",
  "4MB",
  "5MC",
  "6LS",
  "7IT",
  "8CR",
  "9PZ"
)

site_short <- c(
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


site_factor <- factor(
  metadata_fam$SITE_ORDER_NS,
  levels = site_levels
)

if (any(is.na(site_factor))) {

  stop(
    "Unexpected SITE_ORDER_NS value.",
    call. = FALSE
  )
}


# Preserve original FAM order within each site.

individual_order <- order(
  site_factor,
  seq_along(sample_ids)
)


ordered_metadata <- metadata_fam[
  individual_order,
  ,
  drop = FALSE
]

ordered_ids <- sample_ids[
  individual_order
]


position_table <- data.frame(
  position = seq_along(ordered_ids),
  VCF_ID = ordered_ids,
  SITE_ORDER_NS =
    ordered_metadata$SITE_ORDER_NS,
  ZONE =
    ordered_metadata$ZONE,
  stringsAsFactors = FALSE
)


# ============================================================
# Site centres and boundaries
# ============================================================

site_centres <- do.call(
  rbind,
  lapply(
    site_levels,
    function(site) {

      x <- position_table$position[
        position_table$SITE_ORDER_NS == site
      ]

      data.frame(
        SITE_ORDER_NS = site,
        centre = mean(x)
      )
    }
  )
)

site_centres$label <- site_short


site_counts <- table(
  factor(
    position_table$SITE_ORDER_NS,
    levels = site_levels
  )
)

site_boundaries <- cumsum(
  as.numeric(site_counts)
)

site_boundaries <- site_boundaries[
  -length(site_boundaries)
] + 0.5


# ============================================================
# Convert aligned Q matrices to long table
# ============================================================

ancestry_long <- list()

counter <- 1L


for (K in 1:10) {

  idx <- which(
    vapply(
      q_aligned,
      ncol,
      integer(1)
    ) == K
  )

  if (length(idx) != 1) {

    stop(
      "Could not uniquely identify aligned K=",
      K,
      " matrix.",
      call. = FALSE
    )
  }


  q <- as.matrix(
    q_aligned[[idx]]
  )

  if (nrow(q) != 79) {

    stop(
      "Unexpected number of individuals at K=",
      K,
      ".",
      call. = FALSE
    )
  }


  # Reorder individuals geographically.

  q <- q[
    individual_order,
    ,
    drop = FALSE
  ]


  for (j in seq_len(K)) {

    ancestry_long[[counter]] <- data.frame(
      K = K,
      K_label = sprintf(
        "K = %d",
        K
      ),
      position = seq_len(79),
      VCF_ID = ordered_ids,
      site = ordered_metadata$SITE_ORDER_NS,
      zone = ordered_metadata$ZONE,
      cluster = paste0(
        "Cluster",
        j
      ),
      ancestry = q[, j],
      stringsAsFactors = FALSE
    )

    counter <- counter + 1L
  }
}


ancestry_long <- do.call(
  rbind,
  ancestry_long
)


ancestry_long$K_label <- factor(
  ancestry_long$K_label,
  levels = sprintf(
    "K = %d",
    1:10
  )
)

ancestry_long$cluster <- factor(
  ancestry_long$cluster,
  levels = paste0(
    "Cluster",
    1:10
  )
)


write.csv(
  ancestry_long,
  file.path(
    output_dir,
    "Figure_S2_ADMIXTURE_aligned_ancestry_coefficients.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Cluster colours
#
# Component colours have no sampling-site meaning.
# ============================================================

cluster_colours <- c(
  "#0072B2",
  "#E69F00",
  "#009E73",
  "#CC79A7",
  "#D55E00",
  "#56B4E9",
  "#F0E442",
  "#999999",
  "#332288",
  "#88CCEE"
)


# ============================================================
# Panel C: ancestry coefficients
# ============================================================

panel_C <- ggplot(
  ancestry_long,
  aes(
    x = position,
    y = ancestry,
    fill = cluster
  )
) +

  geom_col(
    width = 1,
    colour = NA
  ) +

  geom_vline(
    xintercept = site_boundaries,
    colour = "white",
    linewidth = 0.35
  ) +

  facet_grid(
    K_label ~ .,
    switch = "y"
  ) +

  scale_fill_manual(
    values = cluster_colours,
    drop = FALSE
  ) +

  scale_x_continuous(
    breaks = site_centres$centre,
    labels = site_centres$label,
    expand = c(0, 0)
  ) +

  scale_y_continuous(
    breaks = c(
      0,
      0.5,
      1
    ),
    expand = c(0, 0)
  ) +

  coord_cartesian(
    ylim = c(0, 1),
    expand = FALSE
  ) +

  labs(
    title = "C)",
    x = "Sampling site",
    y = "Ancestry coefficient",
    fill = "Ancestry component"
  ) +

  theme_bw(
    base_size = 11
  ) +

  theme(
    panel.grid = element_blank(),

    panel.spacing.y = grid::unit(
      0.40,
      "lines"
    ),

    strip.placement = "outside",

    strip.background = element_blank(),

    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 9
    ),

    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    axis.text.x = element_text(
      size = 9
    ),

    axis.text.y = element_text(
      size = 7.5
    ),

    legend.position = "bottom",

    legend.text = element_text(
      size = 8
    ),

    legend.title = element_text(
      size = 9
    )
  ) +

  guides(
    fill = guide_legend(
      nrow = 2,
      byrow = TRUE
    )
  )


# ============================================================
# Combine panels
# ============================================================

top_row <- gridExtra::arrangeGrob(
  panel_A,
  panel_B,
  ncol = 2
)

figure_S2 <- gridExtra::arrangeGrob(
  top_row,
  panel_C,
  ncol = 1,
  heights = c(
    1,
    3.2
  )
)


# ============================================================
# Export individual panels
# ============================================================

ggsave(
  filename = file.path(
    output_dir,
    "Figure_S2A_ADMIXTURE_CV.png"
  ),
  plot = panel_A,
  width = 7.2,
  height = 5.2,
  dpi = 600
)

ggsave(
  filename = file.path(
    output_dir,
    "Figure_S2B_ADMIXTURE_stability.png"
  ),
  plot = panel_B,
  width = 7.2,
  height = 5.2,
  dpi = 600
)

ggsave(
  filename = file.path(
    output_dir,
    "Figure_S2C_ADMIXTURE_K1-K10.png"
  ),
  plot = panel_C,
  width = 10,
  height = 12,
  dpi = 600
)


# ============================================================
# Export combined Figure S2
# ============================================================

ggsave(
  filename = file.path(
    output_dir,
    "Figure_S2_ADMIXTURE.png"
  ),
  plot = figure_S2,
  width = 11,
  height = 16,
  dpi = 600
)

ggsave(
  filename = file.path(
    output_dir,
    "Figure_S2_ADMIXTURE.tiff"
  ),
  plot = figure_S2,
  width = 11,
  height = 15,
  dpi = 600,
  device = "tiff",
  compression = "lzw"
)


# ============================================================
# Console summary
# ============================================================

cat(
  "\n=== Figure S2: ADMIXTURE ===\n\n"
)

cat(
  "Representative runs:\n"
)

print(
  best[
    ,
    c(
      "K",
      "replicate",
      "seed",
      "CV_error",
      "loglikelihood"
    )
  ],
  row.names = FALSE
)

cat(
  "\nLowest mean CV error: K = ",
  cv_summary$K[
    which.min(
      cv_summary$mean_CV
    )
  ],
  "\n",
  sep = ""
)

cat(
  "\nOutputs:\n",
  output_dir,
  "\n",
  sep = ""
)
