# Publication layout only: independent PCA and supplementary CV + DAPC.
# Reads existing scores and saved CV; never reruns PCA, DAPC or validation.
# Run from the repository root with /usr/local/bin/Rscript --vanilla.
# Optional STRUCTURE_FIGURE_OUTPUT_DIR redirects exports for review.
# Historical metadata ZONE is relabelled internally as SECTOR.

# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "ggplot2",
  "grid"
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
  library(ggplot2)
  library(grid)
})


# ============================================================
# Paths
# ============================================================

repo_root <-
  normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset = getwd()), mustWork = TRUE)

results_dir <- file.path(
  repo_root,
  "results",
  "population_structure"
)

metadata_path <- file.path(
  repo_root,
  "metadata",
  "Qmacdougallii_79ind_metadata.csv"
)

pca_scores_path <- file.path(
  results_dir,
  "pca_scores.csv"
)

pca_variance_path <- file.path(
  results_dir,
  "pca_explained_variance.csv"
)

dapc_scores_path <- file.path(
  results_dir,
  "dapc_scores.csv"
)


for (
  file in c(
    metadata_path,
    pca_scores_path,
    pca_variance_path,
    dapc_scores_path
  )
) {

  if (!file.exists(file)) {
    stop(
      "Missing required file: ",
      file,
      call. = FALSE
    )
  }
}


# ============================================================
# Read data
# ============================================================

metadata <- read.csv(
  metadata_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

pca_scores <- read.csv(
  pca_scores_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

pca_variance <- read.csv(
  pca_variance_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

dapc_scores <- read.csv(
  dapc_scores_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# Validate individuals
# ============================================================

if (
  nrow(pca_scores) != 79 ||
  nrow(dapc_scores) != 79
) {
  stop(
    "Expected 79 individuals in both PCA and DAPC scores.",
    call. = FALSE
  )
}

if (
  !setequal(
    pca_scores$VCF_ID,
    dapc_scores$VCF_ID
  )
) {
  stop(
    "PCA and DAPC contain different individual IDs.",
    call. = FALSE
  )
}


# ============================================================
# North-to-south sampling-site order
# ============================================================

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
    "SITE_ORDER_NS must define exactly nine unique sites.",
    call. = FALSE
  )
}


# ============================================================
# Prepare plotting variables
# ============================================================

for (
  object_name in c(
    "pca_scores",
    "dapc_scores"
  )
) {

  object <- get(
    object_name
  )

  object$SITE_CODE <- factor(
    object$SITE_CODE,
    levels = site_order
  )

  object$SECTOR <- factor(
    toupper(
      object$ZONE
    ),
    levels = c(
      "NORTH",
      "SOUTH"
    )
  )

  assign(
    object_name,
    object
  )
}


# ============================================================
# PCA variance
# ============================================================

pc1_percent <-
  pca_variance$explained_variance_percent[
    pca_variance$component == 1
  ]

pc2_percent <-
  pca_variance$explained_variance_percent[
    pca_variance$component == 2
  ]

if (
  length(pc1_percent) != 1 ||
  length(pc2_percent) != 1
) {
  stop(
    "Could not recover PC1/PC2 explained variance.",
    call. = FALSE
  )
}


# ============================================================
# Shared aesthetics
#
# These are identical to the final PCA and DAPC analyses.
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

sector_shapes <- c(
  NORTH = 21,
  SOUTH = 24
)

if (
  !all(
    site_order %in%
    names(site_colors)
  )
) {
  stop(
    "Missing colors for one or more sampling sites.",
    call. = FALSE
  )
}


# ============================================================
# Shared theme
#
# This theme applies to both panels.
# The legend is first generated using this theme, extracted,
# and then removed from the individual PCA/DAPC panels so that
# only one shared legend is shown in the final figure.
# ============================================================

structure_theme <- theme_bw(
  base_size = 13
) +

  theme(
    panel.grid =
      element_blank(),

    axis.title =
      element_text(
        size = 15
      ),

    axis.text =
      element_text(
        size = 12
      ),

    plot.title =
      element_text(
        size = 18,
        face = "bold",
        hjust = 0
      ),

    plot.title.position =
      "plot",

    legend.title =
      element_text(
        size = 16,
        face = "bold"
      ),

    legend.text =
      element_text(
        size = 15
      ),

    legend.key.size =
      unit(
        0.78,
        "cm"
      ),

    legend.spacing.y =
      unit(
        0.12,
        "cm"
      ),

    legend.box.spacing =
      unit(
        0.22,
        "cm"
      ),

    legend.position =
      "right",

    plot.margin =
      margin(
        t = 8,
        r = 8,
        b = 8,
        l = 8
      )
  )


# ============================================================
# PCA panel
# ============================================================

pca_plot <- ggplot(
  pca_scores,
  aes(
    x = PC1,
    y = PC2,
    fill = SITE_CODE,
    shape = SECTOR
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
    size = 4.6,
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
    values = sector_shapes,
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
        size = 5.4
      )
    ),

    fill = guide_legend(
      order = 2,
      override.aes = list(
        shape = 21,
        colour = "black",
        alpha = 1,
        size = 5.4
      )
    )
  ) +

  labs(
    title = "A",

    x = sprintf(
      "PC1 (%.2f%%)",
      pc1_percent
    ),

    y = sprintf(
      "PC2 (%.2f%%)",
      pc2_percent
    ),

    fill =
      "Sampling site",

    shape =
      "Geographic sector"
  ) +

  structure_theme


# ============================================================
# DAPC panel
# ============================================================

dapc_plot <- ggplot(
  dapc_scores,
  aes(
    x = LD1,
    y = LD2,
    fill = SITE_CODE,
    shape = SECTOR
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
    size = 4.6,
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
    values = sector_shapes,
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
        size = 5.4
      )
    ),

    fill = guide_legend(
      order = 2,
      override.aes = list(
        shape = 21,
        colour = "black",
        alpha = 1,
        size = 5.4
      )
    )
  ) +

  labs(
    title = "B",

    x = "LD1",

    y = "LD2",

    fill =
      "Sampling site",

    shape =
      "Geographic sector"
  ) +

  structure_theme



output_dir <- Sys.getenv("STRUCTURE_FIGURE_OUTPUT_DIR", unset = results_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cv <- readRDS(file.path(results_dir, "dapc_xval_focused.rds"))
cv_data <- cv[["Cross-Validation Results"]]
selected <- as.integer(cv[["Number of PCs Achieving Lowest MSE"]])
stopifnot(selected == 12L, nrow(cv_data) == 3000L,
          setequal(unique(cv_data$n.pca), 1:30),
          all(table(cv_data$n.pca) == 100L))
stopifnot(isTRUE(all.equal(unname(as.matrix(dapc_scores[, c("LD1", "LD2")])),
                         unname(cv$DAPC$ind.coord[match(dapc_scores$VCF_ID,
                           rownames(cv$DAPC$ind.coord)), 1:2]), tolerance = 1e-8)))
if (!requireNamespace("png", quietly = TRUE)) stop("png package required")
cv_file <- tempfile(fileext = ".png")
png(cv_file, width = 9, height = 4.3, units = "in", res = 600)
par(mar = c(4.2, 4.6, 2, 1), mgp = c(2.8, .8, 0), cex = .95)
smoothScatter(cv_data$n.pca, cv_data$success, nrpoints = Inf,
              pch = 20, col = adjustcolor("black", alpha.f = .4),
              ylim = c(0, 1), xlim = c(1, 30),
              xlab = "Number of retained PCs", ylab = "Mean assignment success across sites",
              main = "", cex = .65)
abline(h = cv[["Median and Confidence Interval for Random Chance"]], lty = c(2,1,2))
abline(v = selected, col = "#A63603", lty = 3, lwd = 1.2)
text(selected, .99, "12 PCs", pos = 4, cex = .85, col = "#A63603")

dev.off()
cv_image <- png::readPNG(cv_file)
pca_plot <- pca_plot + labs(title = NULL) + theme(
  legend.title = element_text(size = 13), legend.text = element_text(size = 12),
  legend.key.size = unit(.6, "cm"))
dapc_plot <- dapc_plot + theme(
  legend.title = element_text(size = 13), legend.text = element_text(size = 12),
  legend.key.size = unit(.6, "cm"))
draw_supp <- function() {
  grid.newpage()
  grid.raster(cv_image, x = .5, y = .785, width = 1, height = .43, interpolate = FALSE)
  grid.text("A", x = unit(8, "pt"), y = unit(1, "npc") - unit(8, "pt"), just = c("left", "top"), gp = gpar(fontsize = 18, fontface = "bold"))
  print(dapc_plot, vp = viewport(x = .5, y = .285, width = 1, height = .57), newpage = FALSE)
}
for (ext in c("png", "tiff", "pdf")) {
  p <- file.path(output_dir, paste0("population_structure_pca.", ext))
  if (ext == "tiff") ggsave(p, pca_plot, width=9, height=7, dpi=600, compression="lzw")
  else ggsave(p, pca_plot, width=9, height=7, dpi=600)
  p <- file.path(output_dir, paste0("population_structure_dapc_cv.", ext))
  if (ext == "png") png(p, width=9, height=10, units="in", res=600)
  if (ext == "tiff") tiff(p, width=9, height=10, units="in", res=600, type="cairo", compression="lzw")
  if (ext == "pdf") pdf(p, width=9, height=10, useDingbats=FALSE)
  draw_supp(); dev.off()
}
unlink(cv_file)
message("VALIDATION OK: saved CV (30 PC counts x 100 replicates), 12 PCs; DAPC coordinates match saved fitted model.")
message("PCA and DAPC scores unchanged; no analyses rerun. Outputs: ", output_dir)
