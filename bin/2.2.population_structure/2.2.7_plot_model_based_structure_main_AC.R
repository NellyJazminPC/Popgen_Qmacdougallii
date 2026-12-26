#!/usr/bin/env Rscript


# ============================================================
# Main figure — model-based population structure
# Quercus macdougallii
#
# Panel A:
#   ADMIXTURE cross-validation, K = 1-10
#
# Panel B:
#   fastStructure simple-prior chooseK.py criteria across
#   10 independent initializations
#
# Panel C:
#   Secondary K=2 ancestry patterns:
#     - ADMIXTURE representative K=2 solution
#     - fastStructure logistic K=2 top-five consensus
#
# Interpretation:
#   Panels A-B summarize global model complexity.
#   Panel C visualizes a reproducible secondary K=2 pattern.
# ============================================================


# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "ggplot2",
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

admixture_runs_file <- file.path(
  repo_root,
  "data",
  "1.4.population_structure",
  "admixture_output",
  "admixture_cv_replicates.tsv"
)

choosek_file <- file.path(
  repo_root,
  "results",
  "population_structure",
  "faststructure_simple",
  "faststructure_simple_chooseK_replicates.csv"
)

admixture_q_file <- file.path(
  repo_root,
  "results",
  "population_structure",
  "supplementary",
  "Figure_S2_ADMIXTURE_aligned_ancestry_coefficients.csv"
)

faststructure_q_file <- file.path(
  repo_root,
  "results",
  "population_structure",
  "supplementary",
  "Figure_S4_fastStructure_logistic_K2_consensus.csv"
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
  "main_figure"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


required_files <- c(
  admixture_runs_file,
  choosek_file,
  admixture_q_file,
  faststructure_q_file,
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
# Metadata + canonical individual order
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

required_metadata <- c(
  "VCF_ID",
  "SITE_ORDER_NS"
)

if (!all(
  required_metadata %in%
    colnames(metadata)
)) {

  stop(
    "Metadata lacks VCF_ID and/or SITE_ORDER_NS.",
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
    "Some FAM IDs were not found in metadata.",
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


# ============================================================
# Panel A — ADMIXTURE CV
# ============================================================

admixture_runs <- read.delim(
  admixture_runs_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


if (!all(
  c(
    "K",
    "CV_error"
  ) %in% colnames(admixture_runs)
)) {

  stop(
    paste(
      "ADMIXTURE summary columns are:",
      paste(
        colnames(admixture_runs),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


admixture_cv <- aggregate(
  CV_error ~ K,
  data = admixture_runs,
  FUN = function(x) {
    c(
      mean = mean(x),
      sd = stats::sd(x)
    )
  }
)


admixture_cv <- data.frame(
  K = admixture_cv$K,
  mean_CV = admixture_cv$CV_error[, "mean"],
  sd_CV = admixture_cv$CV_error[, "sd"]
)


panel_A <- ggplot2::ggplot(
  admixture_cv,
  ggplot2::aes(
    x = K,
    y = mean_CV
  )
) +

  ggplot2::geom_errorbar(
    ggplot2::aes(
      ymin = mean_CV - sd_CV,
      ymax = mean_CV + sd_CV
    ),
    width = 0.12,
    linewidth = 0.45
  ) +

  ggplot2::geom_line(
    linewidth = 0.65
  ) +

  ggplot2::geom_point(
    size = 2.6
  ) +

  ggplot2::geom_point(
    data = admixture_cv[
      admixture_cv$K == 1,
      ,
      drop = FALSE
    ],
    size = 4,
    shape = 21,
    fill = "white",
    stroke = 1
  ) +

  ggplot2::scale_x_continuous(
    breaks = 1:10
  ) +

  ggplot2::labs(
    x = "Number of ancestral clusters (K)",
    y = "Cross-validation error",
    tag = "A"
  ) +

  ggplot2::theme_classic(
    base_size = 10
  ) +

  ggplot2::theme(
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 12
    )
  )


# ============================================================
# Panel B — fastStructure chooseK.py
# ============================================================

choosek <- read.csv(
  choosek_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


choosek_long <- rbind(
  data.frame(
    K = choosek$K_max_marginal_likelihood,
    criterion = "K maximizing marginal likelihood"
  ),
  data.frame(
    K = choosek$K_components_used,
    criterion = "Ancestry components required"
  )
)


choosek_frequency <- as.data.frame(
  table(
    factor(
      choosek_long$K,
      levels = 1:3
    ),
    choosek_long$criterion
  ),
  stringsAsFactors = FALSE
)

colnames(
  choosek_frequency
) <- c(
  "K",
  "criterion",
  "frequency"
)

choosek_frequency$K <- as.integer(
  as.character(
    choosek_frequency$K
  )
)


choosek_frequency$criterion <- factor(
  choosek_frequency$criterion,
  levels = c(
    "K maximizing marginal likelihood",
    "Ancestry components required"
  )
)


panel_B <- ggplot2::ggplot(
  choosek_frequency,
  ggplot2::aes(
    x = factor(K),
    y = frequency,
    fill = criterion
  )
) +

  ggplot2::geom_col(
    position = ggplot2::position_dodge(
      width = 0.78
    ),
    width = 0.68,
    colour = "black",
    linewidth = 0.35
  ) +

  ggplot2::scale_fill_manual(
    values = c(
      "K maximizing marginal likelihood" =
        "grey25",
      "Ancestry components required" =
        "grey75"
    )
  ) +

  ggplot2::scale_y_continuous(
    breaks = seq(
      0,
      10,
      by = 2
    ),
    limits = c(
      0,
      10.5
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0
      )
    )
  ) +

  ggplot2::labs(
    x = "Number of ancestry components (K)",
    y = "Number of independent runs",
    fill = NULL,
    tag = "B"
  ) +

  ggplot2::theme_classic(
    base_size = 10
  ) +

  ggplot2::theme(
    legend.position = "top",
    legend.justification = "left",

    legend.text =
      ggplot2::element_text(
        size = 8
      ),

    plot.tag =
      ggplot2::element_text(
        face = "bold",
        size = 12
      )
  )


# ============================================================
# Panel C — secondary K=2 pattern
# ============================================================

admix_q <- read.csv(
  admixture_q_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

fast_q <- read.csv(
  faststructure_q_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ------------------------------------------------------------
# ADMIXTURE K=2 only
# ------------------------------------------------------------

admix_q <- admix_q[
  admix_q$K == 2,
  c(
    "VCF_ID",
    "cluster",
    "ancestry"
  ),
  drop = FALSE
]


admix_q$method <- "ADMIXTURE, K = 2"


# ------------------------------------------------------------
# fastStructure logistic K=2 consensus
# ------------------------------------------------------------

fast_q <- fast_q[
  ,
  c(
    "VCF_ID",
    "cluster",
    "ancestry"
  ),
  drop = FALSE
]


fast_q$method <-
  "fastStructure logistic, K = 2"


# ============================================================
# Harmonize component orientation
#
# For each method:
#   component 2 = component with highest mean ancestry in PZ
#   component 1 = the other component
#
# This is purely label orientation for visualization.
# ============================================================

orient_two_components <- function(
  x,
  metadata_fam
) {

  x$site <- as.character(
    metadata_fam$site[
      match(
        x$VCF_ID,
        metadata_fam$VCF_ID
      )
    ]
  )


  if (any(
    is.na(
      x$site
    )
  )) {

    stop(
      "Could not assign sites to ancestry table.",
      call. = FALSE
    )
  }


  pz <- x[
    x$site == "PZ",
    ,
    drop = FALSE
  ]


  pz_means <- tapply(
    pz$ancestry,
    pz$cluster,
    mean
  )


  if (length(pz_means) != 2L) {
    stop(
      "Expected exactly two ancestry components.",
      call. = FALSE
    )
  }


  pz_component <- names(
    which.max(
      pz_means
    )
  )

  other_component <- setdiff(
    unique(
      as.character(
        x$cluster
      )
    ),
    pz_component
  )


  x$component <- ifelse(
    as.character(
      x$cluster
    ) == pz_component,
    "Ancestry component 2",
    "Ancestry component 1"
  )


  x
}


admix_q <- orient_two_components(
  admix_q,
  metadata_fam
)

fast_q <- orient_two_components(
  fast_q,
  metadata_fam
)


q_main <- rbind(
  admix_q,
  fast_q
)


q_main$VCF_ID <- factor(
  q_main$VCF_ID,
  levels = individual_order
)


q_main$method <- factor(
  q_main$method,
  levels = c(
    "ADMIXTURE, K = 2",
    "fastStructure logistic, K = 2"
  )
)


q_main$component <- factor(
  q_main$component,
  levels = c(
    "Ancestry component 1",
    "Ancestry component 2"
  )
)


# ============================================================
# Sampling-site boundaries
# ============================================================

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


cluster_colors <- c(
  "Ancestry component 1" = "#0072B2",
  "Ancestry component 2" = "#E69F00"
)


panel_C <- ggplot2::ggplot(
  q_main,
  ggplot2::aes(
    x = VCF_ID,
    y = ancestry,
    fill = component
  )
) +

  ggplot2::geom_col(
    width = 1
  ) +

  ggplot2::geom_vline(
    xintercept = site_boundaries,
    colour = "white",
    linewidth = 0.35
  ) +

  ggplot2::facet_grid(
    method ~ .
  ) +

  ggplot2::scale_fill_manual(
    values = cluster_colors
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
    legend.position = "top",
    legend.justification = "left",

    strip.background =
      ggplot2::element_blank(),

    strip.text.y =
      ggplot2::element_text(
        face = "bold",
        size = 8.5
      ),

    panel.spacing.y =
      grid::unit(
        0.35,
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
# Combine A-C
# ============================================================

top <- panel_A +
  panel_B +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    )
  )


figure_main_AC <- top /
  panel_C +
  patchwork::plot_layout(
    heights = c(
      1,
      1.25
    )
  )


# ============================================================
# Save
# ============================================================

ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_model_based_structure_AC.png"
  ),
  plot = figure_main_AC,
  width = 11,
  height = 8.5,
  dpi = 600
)


ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_model_based_structure_AC.tiff"
  ),
  plot = figure_main_AC,
  width = 11,
  height = 8.5,
  dpi = 600,
  compression = "lzw"
)


ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "Figure_model_based_structure_C.png"
  ),
  plot = panel_C,
  width = 10,
  height = 4,
  dpi = 600
)


# ============================================================
# Export plotted K2 ancestry table
# ============================================================

write.csv(
  q_main,
  file.path(
    output_dir,
    "Figure_model_based_structure_K2_coefficients.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Console summary
# ============================================================

cat(
  "\n=== Main model-based structure figure A-C ===\n\n"
)


cat(
  "ADMIXTURE CV minimum:\n"
)

print(
  admixture_cv[
    admixture_cv$mean_CV ==
      min(
        admixture_cv$mean_CV
      ),
    ,
    drop = FALSE
  ],
  row.names = FALSE,
  digits = 8
)


cat(
  "\nfastStructure chooseK.py frequencies:\n\n"
)

print(
  choosek_frequency[
    choosek_frequency$frequency > 0,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)


cat(
  "\nMean K=2 ancestry by method and site:\n\n"
)

site_summary <- aggregate(
  ancestry ~ method + site + component,
  data = q_main,
  FUN = mean
)

print(
  site_summary,
  row.names = FALSE,
  digits = 6
)


cat(
  "\nOutputs:\n",
  output_dir,
  "\n",
  sep = ""
)

