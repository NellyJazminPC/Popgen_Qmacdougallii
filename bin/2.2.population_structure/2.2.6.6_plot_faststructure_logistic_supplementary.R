#!/usr/bin/env Rscript


# ============================================================
# Figure S4
# fastStructure logistic-prior sensitivity analysis
# Quercus macdougallii
#
# Panel A:
#   marginal likelihood across independent runs, K=1-3
#
# Panel B:
#   replicate concordance using Jensen-Shannon divergence,
#   all ten runs versus top five marginal-likelihood runs
#
# Panel C:
#   K=2 consensus from the five highest-likelihood runs
#
# Panel D:
#   five highest-likelihood K=3 solutions shown separately
#
# IMPORTANT:
#   Logistic-prior K=1-3 is a sensitivity analysis for weak
#   structure. JSD is a stability diagnostic, not a K-selection
#   criterion.
# ============================================================


# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "ggplot2",
  "pophelper",
  "philentropy",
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
      paste(missing_packages, collapse = ", ")
    ),
    call. = FALSE
  )
}


# ============================================================
# Repository root
# ============================================================

args <- commandArgs(trailingOnly = FALSE)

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
  sub("^--file=", "", file_arg),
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
# Locate logistic summary
# ============================================================

faststructure_root <- file.path(
  repo_root,
  "data",
  "1.4.population_structure",
  "faststructure_output"
)

logistic_candidates <- list.files(
  faststructure_root,
  pattern = "^logistic_runs\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(logistic_candidates) != 1L) {
  stop(
    paste0(
      "Expected exactly one logistic_runs.tsv; found ",
      length(logistic_candidates),
      ".\n",
      paste(logistic_candidates, collapse = "\n")
    ),
    call. = FALSE
  )
}

runs_file <- logistic_candidates[[1]]


# ============================================================
# Other paths
# ============================================================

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


# ============================================================
# Read runs
# ============================================================

runs <- read.delim(
  runs_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "K",
  "replicate",
  "seed",
  "marginal_likelihood",
  "Q_file"
)

if (!all(required_columns %in% colnames(runs))) {
  stop(
    paste(
      "logistic_runs.tsv lacks required columns:",
      paste(
        setdiff(
          required_columns,
          colnames(runs)
        ),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


runs$K <- as.integer(runs$K)
runs$replicate <- as.integer(runs$replicate)
runs$seed <- as.integer(runs$seed)
runs$marginal_likelihood <- as.numeric(
  runs$marginal_likelihood
)


# Formal sensitivity analysis = K 1-3 only
runs <- runs[
  runs$K %in% 1:3 &
  is.finite(runs$marginal_likelihood),
  ,
  drop = FALSE
]


if (!all(
  table(runs$K) == 10L
)) {
  stop(
    paste(
      "Expected 10 finite runs for each of K=1-3. Counts:",
      paste(
        names(table(runs$K)),
        as.integer(table(runs$K)),
        sep = "=",
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}


# ============================================================
# Resolve Q paths
# ============================================================

resolve_q <- function(path) {

  if (file.exists(path)) {
    return(
      normalizePath(
        path,
        mustWork = TRUE
      )
    )
  }

  candidate <- file.path(
    repo_root,
    path
  )

  if (file.exists(candidate)) {
    return(
      normalizePath(
        candidate,
        mustWork = TRUE
      )
    )
  }

  stop(
    paste(
      "Could not locate Q file:",
      path
    ),
    call. = FALSE
  )
}


runs$Q_full <- vapply(
  runs$Q_file,
  resolve_q,
  character(1)
)


# ============================================================
# Rank within K
# ============================================================

runs$likelihood_rank <- NA_integer_

for (K_value in 1:3) {

  idx <- which(
    runs$K == K_value
  )

  ord <- order(
    -runs$marginal_likelihood[idx],
    runs$replicate[idx]
  )

  runs$likelihood_rank[
    idx[ord]
  ] <- seq_along(ord)
}


runs$top5 <- runs$likelihood_rank <= 5L


# ============================================================
# FAM + metadata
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

metadata_fam <- metadata[
  match(
    fam_ids,
    metadata$VCF_ID
  ),
  ,
  drop = FALSE
]

if (any(is.na(metadata_fam$VCF_ID))) {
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
        metadata_fam$site == site_value
      ]
    }
  )
)


# ============================================================
# Helpers
# ============================================================

normalize_Q <- function(x) {

  x <- as.matrix(x)
  storage.mode(x) <- "double"

  rs <- rowSums(x)

  if (any(!is.finite(rs) | rs <= 0)) {
    stop(
      "Invalid Q row sums.",
      call. = FALSE
    )
  }

  x / rs
}


individual_jsd <- function(p, q) {

  p <- p / sum(p)
  q <- q / sum(q)

  out <- philentropy::JSD(
    rbind(p, q),
    unit = "log2"
  )

  if (length(out) == 1L) {
    return(as.numeric(out))
  }

  as.numeric(out[1, 2])
}


mean_runpair_jsd <- function(q1, q2) {

  mean(
    vapply(
      seq_len(nrow(q1)),
      function(i) {
        individual_jsd(
          q1[i, ],
          q2[i, ]
        )
      },
      numeric(1)
    )
  )
}


# ============================================================
# Read + align runs within each K
# ============================================================

aligned_by_K <- list()

stability_rows <- list()


for (K_value in 1:3) {

  k_runs <- runs[
    runs$K == K_value,
    ,
    drop = FALSE
  ]

  k_runs <- k_runs[
    order(k_runs$replicate),
    ,
    drop = FALSE
  ]


  q_list <- pophelper::readQ(
    k_runs$Q_full,
    filetype = "basic"
  )


  names(q_list) <- sprintf(
    "rep%02d_seed%d",
    k_runs$replicate,
    k_runs$seed
  )


  q_aligned <- pophelper::alignK(
    q_list,
    type = "within"
  )

  q_aligned <- lapply(
    q_aligned,
    normalize_Q
  )


  aligned_by_K[[
    as.character(K_value)
  ]] <- list(
    runs = k_runs,
    q = q_aligned
  )


  # ----------------------------------------------------------
  # ALL TEN
  # ----------------------------------------------------------

  all_pairs <- combn(
    seq_along(q_aligned),
    2
  )

  all_jsd <- apply(
    all_pairs,
    2,
    function(pair) {
      mean_runpair_jsd(
        q_aligned[[pair[1]]],
        q_aligned[[pair[2]]]
      )
    }
  )


  # ----------------------------------------------------------
  # TOP FIVE
  # Align top-five independently
  # ----------------------------------------------------------

  top_idx <- which(
    k_runs$likelihood_rank <= 5L
  )

  q_top <- q_list[top_idx]

  q_top_aligned <- pophelper::alignK(
    q_top,
    type = "within"
  )

  q_top_aligned <- lapply(
    q_top_aligned,
    normalize_Q
  )


  top_pairs <- combn(
    seq_along(q_top_aligned),
    2
  )

  top_jsd <- apply(
    top_pairs,
    2,
    function(pair) {
      mean_runpair_jsd(
        q_top_aligned[[pair[1]]],
        q_top_aligned[[pair[2]]]
      )
    }
  )


  stability_rows[[
    as.character(K_value)
  ]] <- rbind(
    data.frame(
      K = K_value,
      run_set = "All 10 runs",
      mean_JSD = mean(all_jsd),
      maximum_JSD = max(all_jsd),
      stringsAsFactors = FALSE
    ),
    data.frame(
      K = K_value,
      run_set = "Top 5 runs",
      mean_JSD = mean(top_jsd),
      maximum_JSD = max(top_jsd),
      stringsAsFactors = FALSE
    )
  )
}


stability <- do.call(
  rbind,
  stability_rows
)

rownames(stability) <- NULL


# ============================================================
# Panel A — marginal likelihood
# ============================================================

panel_A <- ggplot2::ggplot(
  runs,
  ggplot2::aes(
    x = factor(K),
    y = marginal_likelihood
  )
) +

  ggplot2::geom_point(
    ggplot2::aes(
      shape = top5
    ),
    size = 2.8,
    stroke = 0.8,
    position = ggplot2::position_jitter(
      width = 0.08,
      height = 0
    )
  ) +

  ggplot2::scale_shape_manual(
    values = c(
      `FALSE` = 1,
      `TRUE` = 16
    ),
    labels = c(
      `FALSE` = "Other runs",
      `TRUE` = "Top 5 runs"
    )
  ) +

  ggplot2::labs(
    x = "Number of ancestry components (K)",
    y = "Marginal likelihood",
    shape = NULL,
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
# Panel B — JSD all 10 vs top 5
# ============================================================

stability$run_set <- factor(
  stability$run_set,
  levels = c(
    "All 10 runs",
    "Top 5 runs"
  )
)


panel_B <- ggplot2::ggplot(
  stability,
  ggplot2::aes(
    x = K,
    y = mean_JSD,
    shape = run_set,
    linetype = run_set,
    group = run_set
  )
) +

  ggplot2::geom_line(
    linewidth = 0.6
  ) +

  ggplot2::geom_point(
    size = 2.8,
    stroke = 0.8
  ) +

  ggplot2::scale_x_continuous(
    breaks = 1:3
  ) +

  ggplot2::scale_y_continuous(
    limits = c(0, 1),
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
    y = "Mean pairwise JSD",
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
# K=2 top-five consensus
# ============================================================

k2 <- runs[
  runs$K == 2 &
  runs$top5,
  ,
  drop = FALSE
]

k2 <- k2[
  order(
    k2$likelihood_rank
  ),
  ,
  drop = FALSE
]


q2_list <- pophelper::readQ(
  k2$Q_full,
  filetype = "basic"
)

names(q2_list) <- sprintf(
  "rep%02d_seed%d",
  k2$replicate,
  k2$seed
)

q2_aligned <- pophelper::alignK(
  q2_list,
  type = "within"
)

q2_aligned <- lapply(
  q2_aligned,
  normalize_Q
)


q2_consensus <- Reduce(
  "+",
  q2_aligned
) / length(q2_aligned)

q2_consensus <- normalize_Q(
  q2_consensus
)


# ------------------------------------------------------------
# Deterministic orientation:
# Cluster 1 = widespread/North-like component
# Cluster 2 = PZ-enriched component
# ------------------------------------------------------------

pz_rows <- which(
  metadata_fam$site == "PZ"
)

pz_mean <- colMeans(
  q2_consensus[
    pz_rows,
    ,
    drop = FALSE
  ]
)

if (pz_mean[1] > pz_mean[2]) {
  q2_consensus <- q2_consensus[
    ,
    c(2, 1),
    drop = FALSE
  ]
}


# ============================================================
# Build K2 long table
# ============================================================

q2_long <- data.frame(
  VCF_ID = rep(
    fam_ids,
    times = 2
  ),
  cluster = rep(
    c(
      "Cluster 1",
      "Cluster 2"
    ),
    each = length(fam_ids)
  ),
  ancestry = as.vector(
    q2_consensus
  ),
  stringsAsFactors = FALSE
)

q2_long$VCF_ID <- factor(
  q2_long$VCF_ID,
  levels = individual_order
)


# ============================================================
# Site boundaries / labels
# ============================================================

site_counts <- table(
  factor(
    metadata_fam$site,
    levels = site_order
  )
)

site_end <- cumsum(
  as.integer(site_counts)
)

site_start <- c(
  1,
  head(site_end, -1) + 1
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
  "Cluster 1" = "#0072B2",
  "Cluster 2" = "#E69F00",
  "Cluster 3" = "#009E73"
)


panel_C <- ggplot2::ggplot(
  q2_long,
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
    colour = "white",
    linewidth = 0.3
  ) +

  ggplot2::scale_fill_manual(
    values = cluster_colors[
      c(
        "Cluster 1",
        "Cluster 2"
      )
    ]
  ) +

  ggplot2::scale_x_discrete(
    breaks = individual_order[
      round(site_mid)
    ],
    labels = site_order,
    expand = c(0, 0)
  ) +

  ggplot2::scale_y_continuous(
    breaks = c(
      0,
      0.5,
      1
    ),
    expand = c(0, 0)
  ) +

  ggplot2::coord_cartesian(
    ylim = c(0, 1),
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
    axis.text.x = ggplot2::element_text(
      size = 8
    ),
    axis.text.y = ggplot2::element_text(
      size = 7.5
    ),
    axis.ticks.x = ggplot2::element_blank(),
    plot.tag = ggplot2::element_text(
      face = "bold",
      size = 12
    )
  )


# ============================================================
# Panel D — K3 top-five solutions individually
# ============================================================

k3 <- runs[
  runs$K == 3 &
  runs$top5,
  ,
  drop = FALSE
]

k3 <- k3[
  order(
    k3$likelihood_rank
  ),
  ,
  drop = FALSE
]


q3_list <- pophelper::readQ(
  k3$Q_full,
  filetype = "basic"
)

names(q3_list) <- sprintf(
  "Rank %d: rep%02d",
  k3$likelihood_rank,
  k3$replicate
)


q3_aligned <- pophelper::alignK(
  q3_list,
  type = "within"
)

q3_aligned <- lapply(
  q3_aligned,
  normalize_Q
)


q3_long_list <- vector(
  "list",
  length(q3_aligned)
)


for (i in seq_along(q3_aligned)) {

  q <- q3_aligned[[i]]

  q3_long_list[[i]] <- data.frame(
    VCF_ID = rep(
      fam_ids,
      times = 3
    ),
    cluster = rep(
      paste0(
        "Cluster ",
        1:3
      ),
      each = length(fam_ids)
    ),
    ancestry = as.vector(q),
    solution = names(q3_aligned)[i],
    stringsAsFactors = FALSE
  )
}


q3_long <- do.call(
  rbind,
  q3_long_list
)

q3_long$VCF_ID <- factor(
  q3_long$VCF_ID,
  levels = individual_order
)

q3_long$solution <- factor(
  q3_long$solution,
  levels = names(q3_aligned)
)


panel_D <- ggplot2::ggplot(
  q3_long,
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
    colour = "white",
    linewidth = 0.25
  ) +

  ggplot2::facet_grid(
    solution ~ .
  ) +

  ggplot2::scale_fill_manual(
    values = cluster_colors
  ) +

  ggplot2::scale_x_discrete(
    breaks = individual_order[
      round(site_mid)
    ],
    labels = site_order,
    expand = c(0, 0)
  ) +

  ggplot2::scale_y_continuous(
    breaks = c(
      0,
      0.5,
      1
    ),
    expand = c(0, 0)
  ) +

  ggplot2::coord_cartesian(
    ylim = c(0, 1),
    expand = FALSE
  ) +

  ggplot2::labs(
    x = "Sampling site",
    y = "Ancestry coefficient",
    fill = NULL,
    tag = "D"
  ) +

  ggplot2::theme_classic(
    base_size = 8.5
  ) +

  ggplot2::theme(
    legend.position = "top",
    legend.justification = "left",

    strip.background =
      ggplot2::element_blank(),

    strip.text.y =
      ggplot2::element_text(
        face = "bold",
        size = 7.5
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
        size = 7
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
# Combined figure
# ============================================================

top <- panel_A +
  panel_B +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    )
  )

figure_S4 <- top /
  panel_C /
  panel_D +
  patchwork::plot_layout(
    heights = c(
      1,
      0.9,
      2.4
    )
  )


# ============================================================
# Save
# ============================================================

ggplot2::ggsave(
  file.path(
    output_dir,
    "Figure_S4_fastStructure_logistic.png"
  ),
  figure_S4,
  width = 11,
  height = 16,
  dpi = 600
)

ggplot2::ggsave(
  file.path(
    output_dir,
    "Figure_S4_fastStructure_logistic.tiff"
  ),
  figure_S4,
  width = 11,
  height = 16,
  dpi = 600,
  compression = "lzw"
)


ggplot2::ggsave(
  file.path(
    output_dir,
    "Figure_S4C_fastStructure_logistic_K2_consensus.png"
  ),
  panel_C,
  width = 10,
  height = 3.5,
  dpi = 600
)

ggplot2::ggsave(
  file.path(
    output_dir,
    "Figure_S4D_fastStructure_logistic_K3_top5.png"
  ),
  panel_D,
  width = 10,
  height = 8,
  dpi = 600
)


# ============================================================
# Export tables
# ============================================================

write.csv(
  stability,
  file.path(
    output_dir,
    "Figure_S4_fastStructure_logistic_stability.csv"
  ),
  row.names = FALSE
)

write.csv(
  q2_long,
  file.path(
    output_dir,
    "Figure_S4_fastStructure_logistic_K2_consensus.csv"
  ),
  row.names = FALSE
)

write.csv(
  q3_long,
  file.path(
    output_dir,
    "Figure_S4_fastStructure_logistic_K3_top5.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Console summary
# ============================================================

cat(
  "\n=== Figure S4: fastStructure logistic prior ===\n\n"
)

cat(
  "Top-five runs by K:\n\n"
)

print(
  runs[
    runs$top5,
    c(
      "K",
      "replicate",
      "seed",
      "marginal_likelihood",
      "likelihood_rank"
    )
  ],
  row.names = FALSE,
  digits = 10
)

cat(
  "\nStability summary:\n\n"
)

print(
  stability,
  row.names = FALSE,
  digits = 8
)

cat(
  "\nOutputs:\n",
  output_dir,
  "\n",
  sep = ""
)

