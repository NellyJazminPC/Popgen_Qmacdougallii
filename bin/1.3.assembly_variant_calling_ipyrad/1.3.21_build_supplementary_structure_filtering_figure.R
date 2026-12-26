#!/usr/bin/env Rscript


# ============================================================
# Supplementary figure:
# sensitivity of population-structure inference to
# trimming, MAC filtering, and LD pruning
#
# Outputs:
#   population_structure_filtering_sensitivity.png
#   population_structure_filtering_sensitivity.tiff
#   population_structure_filtering_sensitivity.pdf
#
# This script uses previously validated PCA and LD-summary
# outputs. It does not recalculate PCA or LD.
# ============================================================


# ============================================================
# 1. PACKAGES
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

if (length(missing_packages) > 0) {

  stop(
    paste0(
      "Missing required R package(s): ",
      paste(
        missing_packages,
        collapse = ", "
      ),
      "\nInstall them before rerunning."
    ),
    call. = FALSE
  )
}


library(ggplot2)
library(patchwork)


# ============================================================
# 2. PROJECT PATHS
# ============================================================

project_root <-
  normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset = getwd()), mustWork = TRUE)

results_root <-
  file.path(
    project_root,
    "results"
  )

metadata_file <-
  file.path(
    project_root,
    "metadata",
    "Qmacdougallii_79ind_metadata.csv"
  )

trim_root <-
  file.path(
    results_root,
    "sensitivity_trimming",
    "pca_core_comparison"
  )

mac_root <-
  file.path(
    results_root,
    "ld_maf_qc",
    "pca_mac_sensitivity"
  )

ld_pca_root <-
  file.path(
    results_root,
    "ld_maf_qc",
    "pca_ld_sensitivity",
    "pca"
  )

ld_characterization_root <-
  file.path(
    results_root,
    "ld_maf_qc",
    "ld_characterization"
  )

output_dir <-
  file.path(
    results_root,
    "supplementary"
  )

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 3. INPUT FILES
# ============================================================

trim_score_files <- c(
  T01 = file.path(
    trim_root,
    "T01_pca_scores.csv"
  ),
  T02 = file.path(
    trim_root,
    "T02_pca_scores.csv"
  ),
  T03 = file.path(
    trim_root,
    "T03_pca_scores.csv"
  )
)

trim_summary_file <-
  file.path(
    trim_root,
    "pca_trimming_summary.csv"
  )


mac_score_files <- c(
  MAC2 = file.path(
    mac_root,
    "MAC2_pca_scores.csv"
  ),
  MAC3 = file.path(
    mac_root,
    "MAC3_pca_scores.csv"
  ),
  MAC5 = file.path(
    mac_root,
    "MAC5_pca_scores.csv"
  ),
  MAC8 = file.path(
    mac_root,
    "MAC8_pca_scores.csv"
  )
)

mac_summary_file <-
  file.path(
    mac_root,
    "T01_mac_pca_summary.csv"
  )


ld_score_files <- c(
  MAC3_noLD = file.path(
    ld_pca_root,
    "MAC3_noLD_pca_scores.csv"
  ),
  MAC3_R2_0.8 = file.path(
    ld_pca_root,
    "MAC3_R2_0.8_pca_scores.csv"
  ),
  MAC3_R2_0.5 = file.path(
    ld_pca_root,
    "MAC3_R2_0.5_pca_scores.csv"
  ),
  MAC3_R2_0.2 = file.path(
    ld_pca_root,
    "MAC3_R2_0.2_pca_scores.csv"
  )
)

ld_summary_file <-
  file.path(
    ld_pca_root,
    "T01_MAC3_ld_pca_summary.csv"
  )

ld_pairs_file <-
  file.path(
    ld_characterization_root,
    "T01_MAC3_LD_pairs_annotated.tsv"
  )


# ============================================================
# 4. CONSTANTS
# ============================================================

expected_n_individuals <- 79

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

site_colors <- c(
  CZ = "#D55E00",
  MT = "#000000",
  CY = "#F0E442",
  MB = "#009E73",
  MC = "#56B4E9",
  LS = "#999999",
  IT = "#E69F00",
  CR = "#CC79A7",
  PZ = "#0072B2"
)

trim_order <- c(
  "T01",
  "T02",
  "T03"
)

mac_order <- c(
  "MAC2",
  "MAC3",
  "MAC5",
  "MAC8"
)

ld_order <- c(
  "MAC3_noLD",
  "MAC3_R2_0.8",
  "MAC3_R2_0.5",
  "MAC3_R2_0.2"
)


# ============================================================
# 5. GENERIC VALIDATION HELPERS
# ============================================================

check_file <- function(path) {

  if (!file.exists(path)) {

    stop(
      paste(
        "Required file does not exist:",
        path
      ),
      call. = FALSE
    )
  }
}


all_input_files <- c(
  metadata_file,
  trim_score_files,
  trim_summary_file,
  mac_score_files,
  mac_summary_file,
  ld_score_files,
  ld_summary_file,
  ld_pairs_file
)

invisible(
  lapply(
    all_input_files,
    check_file
  )
)


require_columns <- function(
  x,
  required,
  label
) {

  missing_columns <-
    setdiff(
      required,
      names(x)
    )

  if (length(missing_columns) > 0) {

    stop(
      paste0(
        label,
        " is missing required columns: ",
        paste(
          missing_columns,
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
}


check_unique <- function(
  x,
  label
) {

  if (anyDuplicated(x) > 0) {

    stop(
      paste(
        label,
        "contains duplicated values."
      ),
      call. = FALSE
    )
  }
}


# ============================================================
# 6. METADATA
# ============================================================

metadata <-
  read.csv(
    metadata_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

require_columns(
  metadata,
  c(
    "VCF_ID",
    "SITE_ORDER_NS",
    "ZONE"
  ),
  "Metadata"
)

if (
  nrow(metadata)
  != expected_n_individuals
) {

  stop(
    paste0(
      "Metadata contains ",
      nrow(metadata),
      " individuals; expected ",
      expected_n_individuals,
      "."
    ),
    call. = FALSE
  )
}

check_unique(
  metadata$VCF_ID,
  "Metadata VCF_ID"
)


metadata$SITE_CODE <-
  sub(
    "^[0-9]+",
    "",
    metadata$SITE_ORDER_NS
  )

if (
  !setequal(
    unique(metadata$SITE_CODE),
    site_order
  )
) {

  stop(
    "Metadata site codes do not match expected sites.",
    call. = FALSE
  )
}


# ============================================================
# 7. READ AND VALIDATE PCA SCORE FILES
# ============================================================

read_pca_scores <- function(
  file,
  dataset_name
) {

  x <-
    read.csv(
      file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

  require_columns(
    x,
    c(
      "VCF_ID",
      "PC1",
      "PC2",
      "SITE_CODE",
      "DATASET"
    ),
    basename(file)
  )

  if (
    nrow(x)
    != expected_n_individuals
  ) {

    stop(
      paste0(
        basename(file),
        " contains ",
        nrow(x),
        " individuals; expected ",
        expected_n_individuals,
        "."
      ),
      call. = FALSE
    )
  }

  check_unique(
    x$VCF_ID,
    paste0(
      basename(file),
      " VCF_ID"
    )
  )

  if (
    !setequal(
      x$VCF_ID,
      metadata$VCF_ID
    )
  ) {

    stop(
      paste(
        basename(file),
        "does not contain exactly the canonical 79 individuals."
      ),
      call. = FALSE
    )
  }

  if (
    any(
      !is.finite(x$PC1)
    ) ||
    any(
      !is.finite(x$PC2)
    )
  ) {

    stop(
      paste(
        basename(file),
        "contains non-finite PC1/PC2 scores."
      ),
      call. = FALSE
    )
  }

  # Independent metadata validation.

  map <-
    metadata[
      match(
        x$VCF_ID,
        metadata$VCF_ID
      ),
      c(
        "VCF_ID",
        "SITE_CODE"
      )
    ]

  if (
    !identical(
      as.character(x$SITE_CODE),
      as.character(map$SITE_CODE)
    )
  ) {

    stop(
      paste(
        basename(file),
        "SITE_CODE does not match canonical metadata."
      ),
      call. = FALSE
    )
  }

  if (
    length(
      unique(
        x$DATASET
      )
    ) != 1 ||
    unique(
      x$DATASET
    ) != dataset_name
  ) {

    stop(
      paste0(
        basename(file),
        ": DATASET column does not equal ",
        dataset_name,
        "."
      ),
      call. = FALSE
    )
  }

  x$SITE_CODE <-
    factor(
      x$SITE_CODE,
      levels = site_order
    )

  x
}


trim_scores <-
  lapply(
    names(trim_score_files),
    function(dataset) {

      read_pca_scores(
        trim_score_files[[dataset]],
        dataset
      )
    }
  )

names(trim_scores) <-
  names(trim_score_files)


mac_scores <-
  lapply(
    names(mac_score_files),
    function(dataset) {

      read_pca_scores(
        mac_score_files[[dataset]],
        dataset
      )
    }
  )

names(mac_scores) <-
  names(mac_score_files)


ld_scores <-
  lapply(
    names(ld_score_files),
    function(dataset) {

      read_pca_scores(
        ld_score_files[[dataset]],
        dataset
      )
    }
  )

names(ld_scores) <-
  names(ld_score_files)


# ============================================================
# 8. PCA SIGN HARMONIZATION FOR DISPLAY
#
# PCA eigenvector signs are arbitrary. We allow only sign
# reversal of PC1 and PC2 for display. No rotations, scaling,
# or Procrustes transformation are applied.
# ============================================================

harmonize_signs <- function(
  target,
  reference,
  target_name,
  reference_name
) {

  reference_aligned <-
    reference[
      match(
        target$VCF_ID,
        reference$VCF_ID
      ),
    ]

  if (
    any(
      reference_aligned$VCF_ID
      != target$VCF_ID
    )
  ) {

    stop(
      "Internal individual-order alignment failed.",
      call. = FALSE
    )
  }

  cor_pc1 <-
    cor(
      target$PC1,
      reference_aligned$PC1
    )

  cor_pc2 <-
    cor(
      target$PC2,
      reference_aligned$PC2
    )

  flip_pc1 <-
    is.finite(cor_pc1) &&
    cor_pc1 < 0

  flip_pc2 <-
    is.finite(cor_pc2) &&
    cor_pc2 < 0

  if (flip_pc1) {
    target$PC1 <-
      -target$PC1
  }

  if (flip_pc2) {
    target$PC2 <-
      -target$PC2
  }

  message(
    sprintf(
      "%s vs %s: PC1 correlation = %.6f%s; PC2 correlation = %.6f%s",
      target_name,
      reference_name,
      cor_pc1,
      ifelse(
        flip_pc1,
        " [sign flipped]",
        ""
      ),
      cor_pc2,
      ifelse(
        flip_pc2,
        " [sign flipped]",
        ""
      )
    )
  )

  target
}


# Trimming reference = T01.

trim_scores$T02 <-
  harmonize_signs(
    trim_scores$T02,
    trim_scores$T01,
    "T02",
    "T01"
  )

trim_scores$T03 <-
  harmonize_signs(
    trim_scores$T03,
    trim_scores$T01,
    "T03",
    "T01"
  )


# MAC reference = MAC3.

for (
  dataset in c(
    "MAC2",
    "MAC5",
    "MAC8"
  )
) {

  mac_scores[[dataset]] <-
    harmonize_signs(
      mac_scores[[dataset]],
      mac_scores$MAC3,
      dataset,
      "MAC3"
    )
}


# LD reference = no LD pruning.

for (
  dataset in c(
    "MAC3_R2_0.8",
    "MAC3_R2_0.5",
    "MAC3_R2_0.2"
  )
) {

  ld_scores[[dataset]] <-
    harmonize_signs(
      ld_scores[[dataset]],
      ld_scores$MAC3_noLD,
      dataset,
      "MAC3_noLD"
    )
}


# ============================================================
# 9. PCA SUMMARIES AND FACET LABELS
# ============================================================

trim_summary <-
  read.csv(
    trim_summary_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

require_columns(
  trim_summary,
  c(
    "DATASET",
    "TREATMENT",
    "N_SNPS",
    "PC1_PERCENT",
    "PC2_PERCENT"
  ),
  "Trimming PCA summary"
)


mac_summary <-
  read.csv(
    mac_summary_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

require_columns(
  mac_summary,
  c(
    "DATASET",
    "LABEL",
    "N_SNPS",
    "PC1_PERCENT",
    "PC2_PERCENT"
  ),
  "MAC PCA summary"
)


ld_summary <-
  read.csv(
    ld_summary_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

require_columns(
  ld_summary,
  c(
    "DATASET",
    "LABEL",
    "N_SNPS",
    "PC1_PERCENT",
    "PC2_PERCENT"
  ),
  "LD PCA summary"
)


make_trim_label <- function(dataset) {

  row <-
    trim_summary[
      trim_summary$DATASET
      == dataset,
    ]

  if (nrow(row) != 1) {
    stop(
      paste(
        "Expected one trimming-summary row for",
        dataset
      ),
      call. = FALSE
    )
  }

  sprintf(
    "%s %s\n%s SNPs | PC1 %.2f%%, PC2 %.2f%%",
    dataset,
    row$TREATMENT,
    format(
      row$N_SNPS,
      big.mark = ",",
      scientific = FALSE
    ),
    row$PC1_PERCENT,
    row$PC2_PERCENT
  )
}


make_mac_label <- function(dataset) {

  row <-
    mac_summary[
      mac_summary$DATASET
      == dataset,
    ]

  if (nrow(row) != 1) {
    stop(
      paste(
        "Expected one MAC-summary row for",
        dataset
      ),
      call. = FALSE
    )
  }

  sprintf(
    "%s\n%s SNPs | PC1 %.2f%%, PC2 %.2f%%",
    row$LABEL,
    format(
      row$N_SNPS,
      big.mark = ",",
      scientific = FALSE
    ),
    row$PC1_PERCENT,
    row$PC2_PERCENT
  )
}


make_ld_label <- function(dataset) {

  row <-
    ld_summary[
      ld_summary$DATASET
      == dataset,
    ]

  if (nrow(row) != 1) {
    stop(
      paste(
        "Expected one LD-summary row for",
        dataset
      ),
      call. = FALSE
    )
  }

  label <-
    switch(
      dataset,

      MAC3_noLD =
        "No LD pruning",

      MAC3_R2_0.8 =
        "500 kb, r² < 0.8",

      MAC3_R2_0.5 =
        "500 kb, r² < 0.5",

      MAC3_R2_0.2 =
        "500 kb, r² < 0.2"
    )

  sprintf(
    "%s\n%s SNPs | PC1 %.2f%%, PC2 %.2f%%",
    label,
    format(
      row$N_SNPS,
      big.mark = ",",
      scientific = FALSE
    ),
    row$PC1_PERCENT,
    row$PC2_PERCENT
  )
}


# ============================================================
# 10. COMBINE PCA DATASETS
# ============================================================

combine_scores <- function(
  score_list,
  order,
  label_function
) {

  pieces <-
    lapply(
      order,
      function(dataset) {

        x <-
          score_list[[dataset]]

        x$PANEL_DATASET <-
          dataset

        x$PANEL_LABEL <-
          label_function(
            dataset
          )

        x
      }
    )

  combined <-
    do.call(
      rbind,
      pieces
    )

  panel_labels <-
    vapply(
      order,
      label_function,
      character(1)
    )

  combined$PANEL_LABEL <-
    factor(
      combined$PANEL_LABEL,
      levels = panel_labels
    )

  combined
}


trim_plot_data <-
  combine_scores(
    trim_scores,
    trim_order,
    make_trim_label
  )

mac_plot_data <-
  combine_scores(
    mac_scores,
    mac_order,
    make_mac_label
  )

ld_plot_data <-
  combine_scores(
    ld_scores,
    ld_order,
    make_ld_label
  )


# ============================================================
# ============================================================
# 11. LD-DISTANCE DATA FOR ECDF
#
# Only pairs from DIFFERENT ipyrad loci are used here.
# This avoids allowing tightly linked SNPs from the same
# short GBS locus to dominate the physical-distance summary.
#
# For each LD threshold, the empirical cumulative
# distribution describes the distances among pairs meeting
# or exceeding that threshold.
# ============================================================

ld_pairs <-
  read.delim(
    ld_pairs_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )


require_columns(
  ld_pairs,
  c(
    "DISTANCE_BP",
    "SAME_IPYRAD_LOCUS",
    "R2"
  ),
  "Annotated LD-pair table"
)


ld_pairs <-
  ld_pairs[
    ld_pairs$SAME_IPYRAD_LOCUS
    == "NO",
  ]


if (nrow(ld_pairs) == 0) {

  stop(
    "No LD pairs from different ipyrad loci were found.",
    call. = FALSE
  )
}


ld_pairs$DISTANCE_BP <-
  as.numeric(
    ld_pairs$DISTANCE_BP
  )

ld_pairs$R2 <-
  as.numeric(
    ld_pairs$R2
  )


if (
  any(
    !is.finite(
      ld_pairs$DISTANCE_BP
    )
  ) ||
  any(
    !is.finite(
      ld_pairs$R2
    )
  )
) {

  stop(
    "Non-finite distance or R2 values detected in LD-pair table.",
    call. = FALSE
  )
}


if (
  any(
    ld_pairs$DISTANCE_BP < 0
  )
) {

  stop(
    "Negative physical distances detected in LD-pair table.",
    call. = FALSE
  )
}


if (
  any(
    ld_pairs$R2 < 0
  ) ||
  any(
    ld_pairs$R2 > 1
  )
) {

  stop(
    "R2 values outside the expected [0,1] interval.",
    call. = FALSE
  )
}


ld_thresholds <-
  c(
    0.2,
    0.5,
    0.8
  )


ld_threshold_labels <-
  c(
    "r² ≥ 0.2 (n = 403)",
    "r² ≥ 0.5 (n = 214)",
    "r² ≥ 0.8 (n = 134)"
  )


ld_ecdf <-
  do.call(
    rbind,
    lapply(
      seq_along(
        ld_thresholds
      ),
      function(i) {

        threshold <-
          ld_thresholds[i]

        distances <-
          ld_pairs$DISTANCE_BP[
            ld_pairs$R2
            >= threshold
          ]

        if (
          length(distances)
          == 0
        ) {

          stop(
            paste(
              "No different-locus pairs found for R2 threshold",
              threshold
            ),
            call. = FALSE
          )
        }


        data.frame(
          DISTANCE_KB =
            distances / 1000,

          THRESHOLD =
            factor(
              ld_threshold_labels[i],
              levels =
                ld_threshold_labels
            ),

          stringsAsFactors =
            FALSE
        )
      }
    )
  )


ld_500_summary <-
  do.call(
    rbind,
    lapply(
      ld_thresholds,
      function(threshold) {

        distances <-
          ld_pairs$DISTANCE_BP[
            ld_pairs$R2
            >= threshold
          ]

        data.frame(
          R2_THRESHOLD =
            threshold,

          N_HIGH_LD_PAIRS =
            length(
              distances
            ),

          N_WITHIN_500KB =
            sum(
              distances
              <= 500000
            ),

          PCT_WITHIN_500KB =
            100 *
            mean(
              distances
              <= 500000
            ),

          stringsAsFactors =
            FALSE
        )
      }
    )
  )


# 12. COMMON PCA THEME
# ============================================================

pca_theme <-
  theme_classic(
    base_size = 10
  ) +
  theme(
    strip.background =
      element_blank(),

    strip.text =
      element_text(
        size = 8.5,
        face = "bold",
        lineheight = 1.05
      ),

    axis.title =
      element_text(
        size = 9.5
      ),

    axis.text =
      element_text(
        size = 8
      ),

    legend.title =
      element_text(
        size = 9,
        face = "bold"
      ),

    legend.text =
      element_text(
        size = 8.5
      ),

    panel.spacing =
      grid::unit(
        0.8,
        "lines"
      ),

    plot.margin =
      margin(
        5,
        5,
        5,
        5
      )
  )


pca_geom <- function() {

  geom_point(
    aes(
      x = PC1,
      y = PC2,
      fill = SITE_CODE
    ),
    shape = 21,
    size = 2.2,
    stroke = 0.35,
    colour = "black",
    alpha = 0.82
  )
}


site_scale <-
  scale_fill_manual(
    values = site_colors,
    breaks = site_order,
    drop = FALSE,
    name = "SAMPLING SITE"
  )


# ============================================================
# 13. PANEL A — TRIMMING SENSITIVITY
# ============================================================

pA <-
  ggplot(
    trim_plot_data
  ) +
  pca_geom() +
  site_scale +
  facet_wrap(
    ~ PANEL_LABEL,
    nrow = 1,
    scales = "free"
  ) +
  labs(
    x = "PC1 score",
    y = "PC2 score"
  ) +
  pca_theme


# ============================================================
# 14. PANEL B — MAC SENSITIVITY
# ============================================================

pB <-
  ggplot(
    mac_plot_data
  ) +
  pca_geom() +
  site_scale +
  facet_wrap(
    ~ PANEL_LABEL,
    ncol = 2,
    scales = "free"
  ) +
  labs(
    x = "PC1 score",
    y = "PC2 score"
  ) +
  pca_theme


# ============================================================
# ============================================================
# 15. PANEL C — PHYSICAL EXTENT OF HIGH LD
# ============================================================

pC <-
  ggplot(
    ld_ecdf,
    aes(
      x = DISTANCE_KB,
      linetype = THRESHOLD
    )
  ) +
  stat_ecdf(
    geom = "step",
    pad = FALSE,
    linewidth = 0.85,
    colour = "black"
  ) +
  geom_vline(
    xintercept = 500,
    linetype = "dashed",
    linewidth = 0.45
  ) +
  annotate(
    "text",
    x = 500,
    y = 0.08,
    label = "500 kb",
    angle = 90,
    hjust = 0,
    vjust = -0.45,
    size = 3
  ) +
  scale_linetype_manual(
    values = c(
      "solid",
      "longdash",
      "dotted"
    ),
    name = "LD threshold",
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks =
      seq(
        0,
        1,
        by = 0.2
      ),

    labels =
      function(x) {
        paste0(
          round(
            100 * x
          ),
          "%"
        )
      },

    limits =
      c(
        0,
        1
      ),

    expand =
      expansion(
        mult = c(
          0,
          0.01
        )
      )
  ) +
  scale_x_continuous(
    limits = c(
      0,
      1000
    ),
    breaks = seq(
      0,
      1000,
      by = 250
    ),
    expand =
      expansion(
        mult = c(
          0,
          0
        )
      )
  ) +
  labs(
    x =
      "Physical distance between SNPs from different ipyrad loci (kb)",

    y =
      "Cumulative proportion of high-LD pairs"
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text =
      element_text(
        size = 8
      ),

    axis.title =
      element_text(
        size = 9.5
      ),

    legend.title =
      element_text(
        size = 9,
        face = "bold"
      ),

    legend.text =
      element_text(
        size = 8.5
      ),

    plot.margin =
      margin(
        5,
        5,
        5,
        5
      )
  )


# 16. PANEL D — LD-PRUNING PCA SENSITIVITY
# ============================================================

pD <-
  ggplot(
    ld_plot_data
  ) +
  pca_geom() +
  site_scale +
  facet_wrap(
    ~ PANEL_LABEL,
    ncol = 2,
    scales = "free"
  ) +
  labs(
    x = "PC1 score",
    y = "PC2 score"
  ) +
  pca_theme


# ============================================================
# 17. COMBINE PANELS
# ============================================================

upper <-
  pA + pB +
  plot_layout(
    widths = c(
      1.05,
      1
    )
  )

lower <-
  pC + pD +
  plot_layout(
    widths = c(
      1.05,
      1
    )
  )

final_figure <-
  upper / lower +
  plot_layout(
    guides = "collect",
    heights = c(
      1,
      1.05
    )
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    legend.position = "bottom",

    legend.direction = "horizontal",

    legend.box = "horizontal",

    plot.tag =
      element_text(
        face = "bold",
        size = 13
      )
  ) &
  guides(
    fill =
      guide_legend(
        title = "SAMPLING SITE",
        nrow = 2,
        byrow = TRUE,
        override.aes = list(
          size = 3,
          alpha = 1
        )
      )
  )


# ============================================================
# 18. EXPORT
# ============================================================

png_file <-
  file.path(
    output_dir,
    "population_structure_filtering_sensitivity.png"
  )

tiff_file <-
  file.path(
    output_dir,
    "population_structure_filtering_sensitivity.tiff"
  )

pdf_file <-
  file.path(
    output_dir,
    "population_structure_filtering_sensitivity.pdf"
  )


ggsave(
  filename = png_file,
  plot = final_figure,
  width = 16,
  height = 11,
  units = "in",
  dpi = 600,
  bg = "white"
)


ggsave(
  filename = tiff_file,
  plot = final_figure,
  width = 16,
  height = 11,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


ggsave(
  filename = pdf_file,
  plot = final_figure,
  width = 16,
  height = 11,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# ============================================================
# 19. FINAL VALIDATION / REPORT
# ============================================================

if (
  nrow(trim_plot_data)
  != expected_n_individuals
  * length(trim_order)
) {

  stop(
    "Unexpected trimming plot-data size.",
    call. = FALSE
  )
}


if (
  nrow(mac_plot_data)
  != expected_n_individuals
  * length(mac_order)
) {

  stop(
    "Unexpected MAC plot-data size.",
    call. = FALSE
  )
}


if (
  nrow(ld_plot_data)
  != expected_n_individuals
  * length(ld_order)
) {

  stop(
    "Unexpected LD plot-data size.",
    call. = FALSE
  )
}


message("")
message("VALIDATION OK")
message(
  "Trimming PCA datasets: ",
  paste(
    trim_order,
    collapse = ", "
  )
)

message(
  "MAC PCA datasets: ",
  paste(
    mac_order,
    collapse = ", "
  )
)

message(
  "LD PCA datasets: ",
  paste(
    ld_order,
    collapse = ", "
  )
)

message(
  "Different-locus LD pairs evaluated: ",
  nrow(ld_pairs)
)

for (
  i in seq_len(
    nrow(
      ld_500_summary
    )
  )
) {

  message(
    sprintf(
      "r2 >= %.1f within 500 kb: %d / %d (%.2f%%)",
      ld_500_summary$R2_THRESHOLD[i],
      ld_500_summary$N_WITHIN_500KB[i],
      ld_500_summary$N_HIGH_LD_PAIRS[i],
      ld_500_summary$PCT_WITHIN_500KB[i]
    )
  )
}

message("")
message("Outputs written to:")
message(png_file)
message(tiff_file)
message(pdf_file)
