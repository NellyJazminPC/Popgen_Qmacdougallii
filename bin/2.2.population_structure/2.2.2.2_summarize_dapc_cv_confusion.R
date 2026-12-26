# Summarize cross-validated DAPC confusion among sampling sites.
#
# Inputs:
#   dapc_cv_confusion_proportions.csv
#   dapc_cv_site_success.csv
#   metadata/Qmacdougallii_79ind_metadata.csv
#
# Output:
#   dapc_cv_site_confusion_summary.csv
#   dapc_cv_site_confusion_summary.txt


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

confusion_path <- file.path(
  results_dir,
  "dapc_cv_confusion_proportions.csv"
)

success_path <- file.path(
  results_dir,
  "dapc_cv_site_success.csv"
)


# ============================================================
# Geographic site order
# ============================================================

metadata <- read.csv(
  metadata_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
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
# Read results
# ============================================================

confusion <- read.csv(
  confusion_path,
  row.names = 1,
  check.names = FALSE
)

success <- read.csv(
  success_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


if (
  !setequal(
    rownames(confusion),
    site_order
  ) ||
  !setequal(
    colnames(confusion),
    site_order
  )
) {

  stop(
    "Confusion matrix sites do not match SITE_ORDER_NS.",
    call. = FALSE
  )
}


# Reorder explicitly north -> south.

confusion <- confusion[
  site_order,
  site_order,
  drop = FALSE
]

success <- success[
  match(
    site_order,
    success$SITE_CODE
  ),
  ,
  drop = FALSE
]


# ============================================================
# Identify the two most frequent misassignments per site
# ============================================================

summary_rows <- lapply(
  site_order,
  function(site) {

    x <- as.numeric(
      confusion[
        site,
        ,
        drop = TRUE
      ]
    )

    names(x) <- colnames(
      confusion
    )

    correct <- x[
      site
    ]

    errors <- x[
      names(x) != site
    ]

    errors <- sort(
      errors,
      decreasing = TRUE
    )

    top1_site <- names(errors)[1]
    top1_prop <- errors[1]

    top2_site <- names(errors)[2]
    top2_prop <- errors[2]

    data.frame(
      SITE_CODE = site,

      CV_SUCCESS =
        correct,

      TOP_MISASSIGNMENT =
        top1_site,

      TOP_MISASSIGNMENT_PROP =
        top1_prop,

      SECOND_MISASSIGNMENT =
        top2_site,

      SECOND_MISASSIGNMENT_PROP =
        top2_prop,

      stringsAsFactors = FALSE
    )
  }
)


summary_table <- do.call(
  rbind,
  summary_rows
)


# Add numbers of repeated validation predictions.

summary_table <- merge(
  summary_table,
  success[
    ,
    c(
      "SITE_CODE",
      "N_VALIDATION_PREDICTIONS",
      "N_CORRECT"
    )
  ],
  by = "SITE_CODE",
  sort = FALSE
)

summary_table <- summary_table[
  match(
    site_order,
    summary_table$SITE_CODE
  ),
  ,
  drop = FALSE
]


# More readable percentages.

summary_table$CV_SUCCESS_PERCENT <-
  100 *
  summary_table$CV_SUCCESS

summary_table$TOP_MISASSIGNMENT_PERCENT <-
  100 *
  summary_table$TOP_MISASSIGNMENT_PROP

summary_table$SECOND_MISASSIGNMENT_PERCENT <-
  100 *
  summary_table$SECOND_MISASSIGNMENT_PROP


# Reorder columns.

summary_table <- summary_table[
  ,
  c(
    "SITE_CODE",
    "N_VALIDATION_PREDICTIONS",
    "N_CORRECT",
    "CV_SUCCESS",
    "CV_SUCCESS_PERCENT",
    "TOP_MISASSIGNMENT",
    "TOP_MISASSIGNMENT_PROP",
    "TOP_MISASSIGNMENT_PERCENT",
    "SECOND_MISASSIGNMENT",
    "SECOND_MISASSIGNMENT_PROP",
    "SECOND_MISASSIGNMENT_PERCENT"
  )
]


# ============================================================
# Save CSV
# ============================================================

write.csv(
  summary_table,
  file.path(
    results_dir,
    "dapc_cv_site_confusion_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Human-readable text summary
# ============================================================

lines <- c(
  "DAPC cross-validated site discrimination",
  "========================================",
  "",
  "Final DAPC:",
  "12 retained PCs",
  "9 a priori sampling sites",
  "100 stratified validation replicates",
  "",
  "Per-site results:"
)


for (
  i in seq_len(
    nrow(summary_table)
  )
) {

  row <- summary_table[
    i,
    ,
    drop = FALSE
  ]

  lines <- c(
    lines,
    sprintf(
      "%s: %.1f%% correct; main confusion with %s (%.1f%%), followed by %s (%.1f%%).",
      row$SITE_CODE,
      row$CV_SUCCESS_PERCENT,
      row$TOP_MISASSIGNMENT,
      row$TOP_MISASSIGNMENT_PERCENT,
      row$SECOND_MISASSIGNMENT,
      row$SECOND_MISASSIGNMENT_PERCENT
    )
  )
}


lines <- c(
  lines,
  "",
  "Important:",
  paste(
    "Validation counts are repeated predictions of the same",
    "individuals across cross-validation replicates and should",
    "not be interpreted as independent biological observations."
  )
)


writeLines(
  lines,
  file.path(
    results_dir,
    "dapc_cv_site_confusion_summary.txt"
  )
)


# ============================================================
# Console
# ============================================================

message("")
message(
  "=== DAPC cross-validated site summary ==="
)

for (
  i in seq_len(
    nrow(summary_table)
  )
) {

  row <- summary_table[
    i,
    ,
    drop = FALSE
  ]

  message(
    sprintf(
      "%s: %.1f%% correct | -> %s %.1f%% | -> %s %.1f%%",
      row$SITE_CODE,
      row$CV_SUCCESS_PERCENT,
      row$TOP_MISASSIGNMENT,
      row$TOP_MISASSIGNMENT_PERCENT,
      row$SECOND_MISASSIGNMENT,
      row$SECOND_MISASSIGNMENT_PERCENT
    )
  )
}

message("")
message(
  "Results written to:"
)

message(
  results_dir
)
