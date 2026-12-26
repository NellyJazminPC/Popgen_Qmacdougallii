#!/usr/bin/env Rscript


# ============================================================
# Figure S3
# fastStructure simple-prior model assessment
# Quercus macdougallii
#
# Panel A:
#   chooseK.py results across 10 random initializations
#
# Panel B:
#   replicate concordance across K=1-10 using JSD
#
# Panel C:
#   representative ancestry coefficients for K=1-10
#
# IMPORTANT:
#   Model complexity is assessed using chooseK.py.
#   JSD is used only as a replicate-stability diagnostic.
#   Representative Q matrices are used only for visualization.
# ============================================================


# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "ggplot2",
  "pophelper",
  "patchwork"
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
      "Missing R packages:",
      paste(
        missing_packages,
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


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
# Paths
# ============================================================

simple_dir <- file.path(
  repo_root,
  "results",
  "population_structure",
  "faststructure_simple"
)

runs_file <- file.path(
  repo_root,
  "data",
  "1.4.population_structure",
  "faststructure_output",
  "simple_replicates",
  "simple_runs.tsv"
)

choosek_file <- file.path(
  simple_dir,
  "faststructure_simple_chooseK_replicates.csv"
)

stability_file <- file.path(
  simple_dir,
  "faststructure_simple_stability_by_K.csv"
)

representative_file <- file.path(
  simple_dir,
  "faststructure_simple_representative_runs.csv"
)

fam_file <- file.path(
  repo_root,
  "data",
  "1.3.assembly_variant_calling",
  "derived",
  "structure",
  "qmacd_T01_qrob_NS79_MAC3_LD500kb_R2_0.2.fam"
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


required_files <- c(
  runs_file,
  choosek_file,
  stability_file,
  representative_file,
  fam_file,
  metadata_file
)

missing_files <- required_files[
  !file.exists(
    required_files
  )
]

if (length(missing_files) > 0L) {
  stop(
    paste(
      "Missing required files:",
      paste(
        missing_files,
        collapse = "\n"
      )
    ),
    call. = FALSE
  )
}


# ============================================================
# Read summaries
# ============================================================

runs <- read.delim(
  runs_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

choosek <- read.csv(
  choosek_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stability <- read.csv(
  stability_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

representative <- read.csv(
  representative_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# Metadata / individual order
# ============================================================

fam <- read.table(
  fam_file,
  header = FALSE,
  stringsAsFactors = FALSE
)

if (nrow(fam) != 79L) {
  stop(
    paste(
      "Expected 79 individuals in FAM; found",
      nrow(fam)
    ),
    call. = FALSE
  )
}

fam_ids <- fam[[2]]


metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(
  c(
    "VCF_ID",
    "SITE_ORDER_NS"
  ) %in% colnames(metadata)
)) {

  stop(
    "Metadata must contain VCF_ID and SITE_ORDER_NS.",
    call. = FALSE
  )
}


metadata_fam <- metadata[
  match(
    fam_ids,
    metadata$VCF_ID
  ),
  ,
  drop = FALSE
]

if (any(
  is.na(
    metadata_fam$VCF_ID
  )
)) {

  stop(
    "One or more FAM IDs were not found in metadata.",
    call. = FALSE
  )
}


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

metadata_fam$site <- sub(
  "^[0-9]+",
  "",
  metadata_fam$SITE_ORDER_NS
)

metadata_fam$site <- factor(
  metadata_fam$site,
  levels = site_order
)


# ============================================================
# Panel A
# chooseK.py across random initializations
# ============================================================

choosek_long <- rbind(
  data.frame(
    replicate = choosek$replicate,
    seed = choosek$seed,
    criterion =
      "K maximizing marginal likelihood",
    K_selected =
      choosek$K_max_marginal_likelihood,
    stringsAsFactors = FALSE
  ),
  data.frame(
    replicate = choosek$replicate,
    seed = choosek$seed,
    criterion =
      "Ancestry components required",
    K_selected =
      choosek$K_components_used,
    stringsAsFactors = FALSE
  )
)


choosek_long$criterion <- factor(
  choosek_long$criterion,
  levels = c(
    "K maximizing marginal likelihood",
    "Ancestry components required"
  )
)


panel_A <- ggplot2::ggplot(
  choosek_long,
  ggplot2::aes(
    x = replicate,
    y = K_selected,
    shape = criterion,
    linetype = criterion,
    group = criterion
  )
) +

  ggplot2::geom_line(
    linewidth = 0.55,
    position = ggplot2::position_dodge(
      width = 0.08
    )
  ) +

  ggplot2::geom_point(
    size = 2.7,
    stroke = 0.8,
    position = ggplot2::position_dodge(
      width = 0.08
    )
  ) +

  ggplot2::scale_x_continuous(
    breaks = 1:10,
    expand = ggplot2::expansion(
      mult = c(
        0.02,
        0.02
      )
    )
  ) +

  ggplot2::scale_y_continuous(
    breaks = 1:3,
    limits = c(
      0.8,
      3.2
    )
  ) +

  ggplot2::scale_shape_manual(
    values = c(
      16,
      17
    )
  ) +

  ggplot2::scale_linetype_manual(
    values = c(
      "solid",
      "dashed"
    )
  ) +

  ggplot2::labs(
    x = "Independent run",
    y = "K",
    shape = NULL,
    linetype = NULL,
    tag = "A"
  ) +

  ggplot2::theme_classic(
    base_size = 10
  ) +

  ggplot2::theme(
    legend.position = "top",
    legend.justification = "left",
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 12
    )
  )


# ============================================================
# Panel B
# replicate stability
# ============================================================

stability_long <- rbind(
  data.frame(
    K = stability$K,
    statistic = "Mean pairwise JSD",
    JSD = stability$mean_pairwise_JSD,
    stringsAsFactors = FALSE
  ),
  data.frame(
    K = stability$K,
    statistic = "Maximum pairwise JSD",
    JSD = stability$max_pairwise_JSD,
    stringsAsFactors = FALSE
  )
)


stability_long$statistic <- factor(
  stability_long$statistic,
  levels = c(
    "Mean pairwise JSD",
    "Maximum pairwise JSD"
  )
)


panel_B <- ggplot2::ggplot(
  stability_long,
  ggplot2::aes(
    x = K,
    y = JSD,
    shape = statistic,
    linetype = statistic,
    group = statistic
  )
) +

  ggplot2::geom_line(
    linewidth = 0.6
  ) +

  ggplot2::geom_point(
    size = 2.7,
    stroke = 0.8
  ) +

  ggplot2::scale_x_continuous(
    breaks = 1:10
  ) +

  ggplot2::scale_y_continuous(
    limits = c(
      0,
      1
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +

  ggplot2::scale_shape_manual(
    values = c(
      16,
      17
    )
  ) +

  ggplot2::scale_linetype_manual(
    values = c(
      "solid",
      "dashed"
    )
  ) +

  ggplot2::labs(
    x = "Number of ancestry components (K)",
    y = "Jensen–Shannon divergence",
    shape = NULL,
    linetype = NULL,
    tag = "B"
  ) +

  ggplot2::theme_classic(
    base_size = 10
  ) +

  ggplot2::theme(
    legend.position = "top",
    legend.justification = "left",
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 12
    )
  )


# ============================================================
# Panel C
# representative Q matrices K=1-10
# ============================================================

representative <- representative[
  order(
    representative$K
  ),
  ,
  drop = FALSE
]


q_files <- file.path(
  repo_root,
  representative$Q_file
)

if (any(
  !file.exists(
    q_files
  )
)) {

  stop(
    paste(
      "Missing representative Q files:",
      paste(
        q_files[
          !file.exists(
            q_files
          )
        ],
        collapse = "\n"
      )
    ),
    call. = FALSE
  )
}


q_list <- pophelper::readQ(
  q_files,
  filetype = "basic"
)


names(q_list) <- paste0(
  "K",
  representative$K,
  "_rep",
  sprintf(
    "%02d",
    representative$replicate
  ),
  "_seed",
  representative$seed
)


observed_K <- vapply(
  q_list,
  ncol,
  integer(1)
)


if (
  length(observed_K) != 10L ||
  !identical(
    sort(
      as.integer(
        unname(
          observed_K
        )
      )
    ),
    1:10
  )
) {

  stop(
    paste(
      "Representative Q matrices do not span K=1-10.",
      "Observed:",
      paste(
        sort(
          unname(
            observed_K
          )
        ),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


# Align labels across K for visualization.
q_aligned <- pophelper::alignK(
  q_list,
  type = "across"
)


q_long_list <- vector(
  "list",
  length(
    q_aligned
  )
)


for (i in seq_along(
  q_aligned
)) {

  q <- as.matrix(
    q_aligned[[i]]
  )

  K_value <- ncol(
    q
  )


  if (nrow(q) != length(
    fam_ids
  )) {

    stop(
      paste(
        "Unexpected number of individuals at K=",
        K_value
      ),
      call. = FALSE
    )
  }


  q_df <- data.frame(
    VCF_ID = rep(
      fam_ids,
      times = K_value
    ),
    cluster = rep(
      paste0(
        "Cluster ",
        seq_len(
          K_value
        )
      ),
      each = length(
        fam_ids
      )
    ),
    ancestry = as.vector(
      q
    ),
    K = K_value,
    stringsAsFactors = FALSE
  )


  q_long_list[[i]] <- q_df
}


q_long <- do.call(
  rbind,
  q_long_list
)

rownames(
  q_long
) <- NULL


q_long$site <- metadata_fam$site[
  match(
    q_long$VCF_ID,
    metadata_fam$VCF_ID
  )
]


# ------------------------------------------------------------
# North-to-south ordering of individuals
# ------------------------------------------------------------

individual_order <- unlist(
  lapply(
    site_order,
    function(site_value) {

      metadata_fam$VCF_ID[
        metadata_fam$site ==
          site_value
      ]

    }
  )
)


q_long$VCF_ID <- factor(
  q_long$VCF_ID,
  levels = individual_order
)


q_long$K_label <- factor(
  paste0(
    "K = ",
    q_long$K
  ),
  levels = paste0(
    "K = ",
    1:10
  )
)


# ------------------------------------------------------------
# Site boundaries / labels
# ------------------------------------------------------------

site_counts <- table(
  factor(
    metadata_fam$site,
    levels = site_order
  )
)

site_end <- cumsum(
  as.integer(
    site_counts
  )
)

site_start <- c(
  1,
  head(
    site_end,
    -1
  ) + 1
)

site_mid <- (
  site_start +
    site_end
) / 2


site_boundaries <- head(
  site_end,
  -1
) + 0.5


site_labels <- data.frame(
  site = site_order,
  x = site_mid,
  stringsAsFactors = FALSE
)


# ------------------------------------------------------------
# Cluster palette
# ------------------------------------------------------------

cluster_colors <- c(
  "#0072B2",
  "#D55E00",
  "#009E73",
  "#CC79A7",
  "#E69F00",
  "#56B4E9",
  "#F0E442",
  "#999999",
  "#332288",
  "#88CCEE"
)


all_clusters <- paste0(
  "Cluster ",
  1:10
)

q_long$cluster <- factor(
  q_long$cluster,
  levels = all_clusters
)


panel_C <- ggplot2::ggplot(
  q_long,
  ggplot2::aes(
    x = VCF_ID,
    y = ancestry,
    fill = cluster
  )
) +

  ggplot2::geom_col(
    width = 1
  ) +

  ggplot2::geom_vline(
    xintercept = site_boundaries,
    linewidth = 0.25,
    colour = "white"
  ) +

  ggplot2::facet_grid(
    K_label ~ .,
    switch = "y"
  ) +

  ggplot2::scale_fill_manual(
    values = stats::setNames(
      cluster_colors,
      all_clusters
    ),
    drop = TRUE
  ) +

  ggplot2::scale_x_discrete(
    breaks = individual_order[
      round(
        site_mid
      )
    ],
    labels = site_order,
    expand = c(
      0,
      0
    )
  ) +

  ggplot2::scale_y_continuous(
    breaks = c(
      0,
      0.5,
      1
    ),
    expand = c(
      0,
      0
    )
  ) +

  ggplot2::coord_cartesian(
    ylim = c(
      0,
      1
    ),
    expand = FALSE
  ) +

  ggplot2::labs(
    x = "Sampling site",
    y = "Ancestry coefficient",
    fill = NULL,
    tag = "C"
  ) +

  ggplot2::theme_classic(
    base_size = 9
  ) +

  ggplot2::theme(
    legend.position = "none",

    strip.background =
      ggplot2::element_blank(),

    strip.placement = "outside",

    strip.text.y.left =
      ggplot2::element_text(
        angle = 0,
        face = "bold",
        size = 8
      ),

    panel.spacing.y =
      grid::unit(
        0.40,
        "lines"
      ),

    axis.text.x =
      ggplot2::element_text(
        size = 8
      ),

    axis.text.y =
      ggplot2::element_text(
        size = 7.5
      ),

    axis.ticks.x =
      ggplot2::element_blank(),

    plot.tag =
      ggplot2::element_text(
        face = "bold",
        size = 12
      )
  )


# ============================================================
# Combine panels
# ============================================================

top_panels <- panel_A +
  panel_B +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    )
  )


figure_S3 <- top_panels /
  panel_C +
  patchwork::plot_layout(
    heights = c(
      1,
      3.2
    )
  )


# ============================================================
# Save individual panels
# ============================================================

ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_S3A_fastStructure_simple_chooseK.png"
  ),
  plot = panel_A,
  width = 6,
  height = 4,
  dpi = 600
)


ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_S3B_fastStructure_simple_stability.png"
  ),
  plot = panel_B,
  width = 6,
  height = 4,
  dpi = 600
)


ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_S3C_fastStructure_simple_K1-K10.png"
  ),
  plot = panel_C,
  width = 10,
  height = 12,
  dpi = 600
)


# ============================================================
# Save combined Figure S3
# ============================================================

ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_S3_fastStructure_simple.png"
  ),
  plot = figure_S3,
  width = 11,
  height = 16,
  dpi = 600
)


ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_S3_fastStructure_simple.tiff"
  ),
  plot = figure_S3,
  width = 11,
  height = 16,
  dpi = 600,
  compression = "lzw"
)


# ============================================================
# Export ancestry table used for visualization
# ============================================================

write.csv(
  q_long,
  file.path(
    output_dir,
    "Figure_S3_fastStructure_simple_aligned_ancestry_coefficients.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Console summary
# ============================================================

cat(
  "\n=== Figure S3: fastStructure simple prior ===\n\n"
)


cat(
  "chooseK.py:\n"
)

cat(
  "  K maximizing marginal likelihood:\n"
)

print(
  table(
    choosek$K_max_marginal_likelihood
  )
)


cat(
  "\n  Ancestry components required:\n"
)

print(
  table(
    choosek$K_components_used
  )
)


cat(
  "\nReplicate stability:\n"
)

print(
  stability[
    ,
    c(
      "K",
      "mean_pairwise_JSD",
      "max_pairwise_JSD"
    )
  ],
  row.names = FALSE,
  digits = 8
)


cat(
  "\nRepresentative runs:\n"
)

print(
  representative[
    ,
    c(
      "K",
      "replicate",
      "seed",
      "marginal_likelihood"
    )
  ],
  row.names = FALSE,
  digits = 10
)


cat(
  "\nOutputs:\n",
  output_dir,
  "\n",
  sep = ""
)

