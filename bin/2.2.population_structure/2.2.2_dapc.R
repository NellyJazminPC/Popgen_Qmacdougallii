#!/usr/bin/env Rscript
# Purpose: supervised DAPC of nine predefined sampling-site groups, plus focused CV.
# Canonical analysis input: data/1.3.assembly_variant_calling/derived/structure/
# qmacd_T01_qrob_NS79_MAC3_LD500kb_R2_0.2.vcf and metadata/Qmacdougallii_79ind_metadata.csv.
# Dataset: 79 individuals, 2,056 complete biallelic SNPs; MAC >=3;
# LD pruning 500 kb, one-SNP step, r2 threshold 0.2; no additional filtering.
# Final configuration: 12 PCs, 8 discriminant functions; xvalDapc 1:30 PCs,
# 100 stratified replicates, training proportion 2/3, seed 999, groupMean;
# RMSE 0.3661004 and mean successful assignment 0.6474074.
# DAPC is supervised and uses predefined sampling-site groups; it does not
# independently identify nine genetic clusters.
# Default/--plot-only: read saved dapc_scores.csv, dapc_xval_focused.rds and
# dapc_cross_validation_summary.csv; write only new A=DAPC above B=CV figures.
# Portrait layout: 7 x 10 inches, suitable for a portrait Word page.
# Outputs: results/population_structure/dapc/
# population_structure_DAPC_CV.{png,pdf,tiff}, 600 dpi rasters.
# Packages: ggplot2, patchwork (plotting); vcfR, adegenet (explicit analysis).
# Run from project root. Override figure directory with DAPC_FIGURE_OUTPUT_DIR.
# --refit-analysis is an explicit reproduction mode, not needed for figures.
# It requires DAPC_ANALYSIS_OUTPUT_DIR pointing to a new directory; it never
# overwrites the canonical numerical outputs. The existing analysis is retained.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)
if (!file.exists(file.path(root,"metadata/Qmacdougallii_79ind_metadata.csv"))) stop("Run from the project root or set QMACD_PROJECT_ROOT")
render_dapc_figure <- function(root, out, results_dir=NULL) {
 suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
r<-file.path(root,'results/population_structure');sites<-c('CZ','MT','CY','MB','MC','LS','IT','CR','PZ')
cols<-c(CZ='#D55E00',MT='#000000',CY='#F0E442',MB='#009E73',MC='#56B4E9',LS='#999999',IT='#E69F00',CR='#CC79A7',PZ='#0072B2')
theme_set(theme_classic(base_size=12)+theme(plot.title=element_text(face='bold',size=13),plot.subtitle=element_text(size=10),legend.position='bottom',plot.margin=margin(10,12,10,12)))
saveall<-function(p,n,w,h){for(e in c('png','pdf','tiff')){f<-file.path(out,paste0(n,'.',e));if(file.exists(f))stop('Refusing overwrite: ',f);ex<-if(e=='tiff')list(compression='lzw')else list();do.call(ggsave,c(list(filename=f,plot=p,width=w,height=h,dpi=600,bg='white'),ex))}}

 if (!is.null(results_dir)) r <- results_dir
d<-read.csv(file.path(r,'dapc_scores.csv'));d$SITE_CODE<-factor(d$SITE_CODE,sites)
x<-readRDS(file.path(r,'dapc_xval_focused.rds'));cv<-x[['Cross-Validation Results']];su<-read.csv(file.path(r,'dapc_cross_validation_summary.csv'));chance<-x[['Median and Confidence Interval for Random Chance']]
stopifnot(abs(su$rmse[su$n_pca==12]-0.3661004)<1e-7,
 abs(su$mean_success[su$n_pca==12]-0.6474074)<1e-7, x$DAPC$n.da==8,
 x$DAPC$n.pca==12,nrow(cv)==3000,all(table(cv$n.pca)==100),isTRUE(all.equal(unname(as.matrix(d[,c('LD1','LD2')])),unname(x$DAPC$ind.coord[match(d$VCF_ID,rownames(x$DAPC$ind.coord)),1:2]),tolerance=1e-8)))
pd<-ggplot(d,aes(LD1,LD2,fill=SITE_CODE))+geom_hline(yintercept=0,color='grey90')+geom_vline(xintercept=0,color='grey90')+geom_point(shape=21,size=3.1,color='grey20',stroke=.35)+scale_fill_manual(values=cols,drop=FALSE)+labs(title='A',x='LD1 (64.35% of discrimination)',y='LD2 (11.90% of discrimination)',fill='Sampling site')+guides(fill=guide_legend(nrow=2,byrow=TRUE))
pc<-ggplot(cv,aes(n.pca,success))+geom_hline(yintercept=chance,linetype=c('dashed','solid','dashed'),color='grey45',linewidth=.35)+geom_point(size=.6,alpha=.19,color='#336B8A')+geom_line(data=su,aes(n_pca,mean_success),inherit.aes=FALSE,linewidth=.65)+geom_vline(xintercept=12,linetype='dotted',color='#A63603')+annotate('text',x=13,y=.97,label='12 PCs',hjust=0,color='#A63603',size=3.4)+scale_x_continuous(breaks=c(1,5,10,12,15,20,25,30))+scale_y_continuous(limits=c(0,1))+labs(title='B',x='Number of retained PCs',y='Mean assignment success across sites')
saveall(wrap_plots(pd,pc,ncol=1,heights=c(1.1,1)),'population_structure_DAPC_CV',7,10)

 inputs<-file.path(r,c("dapc_scores.csv","dapc_xval_focused.rds","dapc_cross_validation_summary.csv"))
 write.csv(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),file.path(out,"input_checksums.csv"),row.names=FALSE)
 capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
 message("Validated saved 12-PC DAPC; figure exports: ",out)
}

if (length(args)>1 || (length(args)==1 && !args %in% c("--plot-only","--refit-analysis"))) stop("Use --plot-only (default) or --refit-analysis")
figure_output_dir <- Sys.getenv("DAPC_FIGURE_OUTPUT_DIR", unset=file.path(root,"results/population_structure/dapc"))
if (!"--refit-analysis" %in% args) {
 render_dapc_figure(root,figure_output_dir)
 quit(save="no",status=0)
}
analysis_output_dir <- Sys.getenv("DAPC_ANALYSIS_OUTPUT_DIR",unset="")
if (!nzchar(analysis_output_dir) || file.exists(analysis_output_dir)) stop("Explicit refitting requires a new DAPC_ANALYSIS_OUTPUT_DIR; canonical outputs are protected")
# ============================================================
# Packages
# ============================================================

required_packages <- c(
  "vcfR",
  "adegenet",
  "ggplot2"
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


# ============================================================
# Repository root
# ============================================================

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

    if (
      has_git &&
      has_data &&
      has_metadata
    ) {
      return(current)
    }

    parent <- dirname(current)

    if (identical(parent, current)) {
      stop(
        "Repository root not found.",
        call. = FALSE
      )
    }

    current <- parent
  }
}


repo_root <- root


# ============================================================
# Paths
# ============================================================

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

output_dir <- analysis_output_dir

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


if (!file.exists(vcf_path)) {
  stop(
    "Missing VCF file: ",
    vcf_path,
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


# ============================================================
# Metadata
# ============================================================

metadata <- read.csv(
  metadata_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_metadata_columns <- c(
  "ID",
  "VCF_ID",
  "SITE_NAME",
  "SITE_ORDER_NS",
  "ZONE"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  colnames(metadata)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_metadata_columns, collapse = ", "),
    call. = FALSE
  )
}

if (nrow(metadata) != 79) {
  stop(
    "Expected 79 metadata rows; found ",
    nrow(metadata),
    ".",
    call. = FALSE
  )
}

if (anyDuplicated(metadata$ID)) {
  stop(
    "metadata$ID contains duplicates.",
    call. = FALSE
  )
}

if (anyDuplicated(metadata$VCF_ID)) {
  stop(
    "metadata$VCF_ID contains duplicates.",
    call. = FALSE
  )
}


# ============================================================
# Site codes and geographic plotting order
# ============================================================

metadata$SITE_CODE <- sub(
  "^[0-9]+",
  "",
  metadata$SITE_ORDER_NS
)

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
    "SITE_ORDER_NS must define exactly 9 unique sampling sites.",
    call. = FALSE
  )
}

metadata$SITE_CODE <- factor(
  metadata$SITE_CODE,
  levels = site_order
)

metadata$ZONE <- factor(
  toupper(metadata$ZONE),
  levels = c(
    "NORTH",
    "SOUTH"
  )
)

if (anyNA(metadata$SITE_CODE)) {
  stop(
    "One or more SITE_CODE values could not be assigned.",
    call. = FALSE
  )
}

if (anyNA(metadata$ZONE)) {
  stop(
    "ZONE must contain only NORTH or SOUTH.",
    call. = FALSE
  )
}


# ============================================================
# Read and validate VCF
# ============================================================

message(
  "Reading structure VCF:"
)

message(
  vcf_path
)

qmacd_vcf <- read.vcfR(
  vcf_path,
  verbose = FALSE
)

vcf_ids <- colnames(
  qmacd_vcf@gt
)[-1]

n_individuals <- length(
  vcf_ids
)

n_snps <- nrow(
  qmacd_vcf@fix
)

message(
  sprintf(
    "VCF contains %d individuals and %d SNPs.",
    n_individuals,
    n_snps
  )
)

if (n_individuals != 79) {
  stop(
    "Expected 79 individuals; found ",
    n_individuals,
    ".",
    call. = FALSE
  )
}

if (n_snps != 2056) {
  stop(
    "Expected 2,056 SNPs; found ",
    n_snps,
    ".",
    call. = FALSE
  )
}

if (anyDuplicated(vcf_ids)) {
  stop(
    "The VCF contains duplicate sample IDs.",
    call. = FALSE
  )
}


# ============================================================
# Match VCF samples to metadata using VCF_ID
# ============================================================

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
      "Sample IDs differ between VCF and metadata$VCF_ID.\n",
      "Only in VCF: ",
      paste(only_vcf, collapse = ", "),
      "\nOnly in metadata: ",
      paste(only_metadata, collapse = ", ")
    ),
    call. = FALSE
  )
}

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
    "Metadata order does not match VCF sample order.",
    call. = FALSE
  )
}

message(
  "Sample validation passed: all 79 VCF IDs match metadata$VCF_ID."
)


# ============================================================
# VCF -> genlight
# ============================================================

qmacd_genlight <- vcfR2genlight(
  qmacd_vcf
)

ploidy(
  qmacd_genlight
) <- 2

pop(
  qmacd_genlight
) <- metadata$SITE_CODE

if (
  nInd(qmacd_genlight) != 79 ||
  nLoc(qmacd_genlight) != 2056
) {
  stop(
    "Unexpected dimensions after VCF -> genlight conversion.",
    call. = FALSE
  )
}

message(
  sprintf(
    "Converted VCF to genlight: %d individuals and %d SNPs.",
    nInd(qmacd_genlight),
    nLoc(qmacd_genlight)
  )
)


# ============================================================
# Genotype matrix and a priori groups
# ============================================================

genotype_matrix <- tab(
  qmacd_genlight,
  NA.method = "mean"
)

site_groups <- factor(
  metadata$SITE_CODE,
  levels = site_order
)

if (
  length(site_groups) !=
  nrow(genotype_matrix)
) {
  stop(
    "DAPC groups do not match genotype-matrix rows.",
    call. = FALSE
  )
}

group_sizes <- table(
  site_groups
)

if (any(group_sizes < 2)) {
  stop(
    "All DAPC groups must contain at least two individuals.",
    call. = FALSE
  )
}


# ============================================================
# Cross-validation settings
# ============================================================

XVAL_SEED <- 999

REQUESTED_TRAINING_SET <- 0.90

MIN_GROUP_SIZE <- min(
  group_sizes
)

MAX_TRAINING_SET <- (
  MIN_GROUP_SIZE - 1
) / MIN_GROUP_SIZE

TRAINING_SET <- min(
  REQUESTED_TRAINING_SET,
  MAX_TRAINING_SET
)

N_DA <- nlevels(
  site_groups
) - 1L

message("")
message(
  "=== DAPC groups ==="
)

print(
  group_sizes
)

message(
  sprintf(
    "Requested training proportion: %.3f",
    REQUESTED_TRAINING_SET
  )
)

message(
  sprintf(
    "Effective training proportion: %.3f",
    TRAINING_SET
  )
)

message(
  sprintf(
    "Discriminant axes retained: %d",
    N_DA
  )
)


# ============================================================
# Broad cross-validation
# ============================================================

BROAD_PCS <- unique(
  c(
    1,
    seq(
      5,
      50,
      by = 5
    )
  )
)

set.seed(
  XVAL_SEED
)

png(
  filename = file.path(
    output_dir,
    "dapc_xval_broad.png"
  ),
  width = 8,
  height = 6,
  units = "in",
  res = 300
)

dapc_xval_broad <- xvalDapc(
  genotype_matrix,
  site_groups,
  n.pca = BROAD_PCS,
  n.rep = 30,
  n.da = N_DA,
  training.set = TRAINING_SET,
  result = "groupMean",
  center = TRUE,
  scale = FALSE,
  parallel = "no",
  xval.plot = TRUE
)

dev.off()

saveRDS(
  dapc_xval_broad,
  file.path(
    output_dir,
    "dapc_xval_broad.rds"
  )
)


# ============================================================
# Focused cross-validation: 1-30 PCs
# ============================================================

FOCUSED_PCS <- 1:30

set.seed(
  XVAL_SEED
)

message("")
message(
  "Running focused DAPC cross-validation:"
)

message(
  "1-30 PCs; 100 serial replicates."
)

png(
  filename = file.path(
    output_dir,
    "dapc_xval_focused.png"
  ),
  width = 8,
  height = 6,
  units = "in",
  res = 300
)

dapc_xval_focused <- xvalDapc(
  genotype_matrix,
  site_groups,
  n.pca = FOCUSED_PCS,
  n.rep = 100,
  n.da = N_DA,
  training.set = TRAINING_SET,
  result = "groupMean",
  center = TRUE,
  scale = FALSE,
  parallel = "no",
  xval.plot = TRUE
)

dev.off()

saveRDS(
  dapc_xval_focused,
  file.path(
    output_dir,
    "dapc_xval_focused.rds"
  )
)


# ============================================================
# Optimal number of retained PCs
# ============================================================

selected_n_pca <- as.integer(
  dapc_xval_focused[["Number of PCs Achieving Lowest MSE"]]
)

if (
  length(selected_n_pca) != 1L ||
  is.na(selected_n_pca) ||
  selected_n_pca < 1L
) {
  stop(
    "Optimal PC number could not be determined.",
    call. = FALSE
  )
}

focused_rmse <- dapc_xval_focused[[
  "Root Mean Squared Error by Number of PCs of PCA"
]]

focused_success <- dapc_xval_focused[[
  "Mean Successful Assignment by Number of PCs of PCA"
]]

cross_validation_summary <- data.frame(
  n_pca =
    as.integer(
      names(focused_rmse)
    ),

  mean_success =
    as.numeric(
      focused_success
    ),

  rmse =
    as.numeric(
      focused_rmse
    )
)

write.csv(
  cross_validation_summary,
  file.path(
    output_dir,
    "dapc_cross_validation_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Final DAPC returned by xvalDapc
# ============================================================

dapc_result <- dapc_xval_focused$DAPC

if (
  as.integer(
    dapc_result$n.pca
  ) != selected_n_pca
) {
  stop(
    "DAPC object does not use the selected number of PCs.",
    call. = FALSE
  )
}

saveRDS(
  dapc_result,
  file.path(
    output_dir,
    "dapc_final.rds"
  )
)


# ============================================================
# Discriminant eigenvalues
# ============================================================

discriminant_percent <-
  100 *
  dapc_result$eig /
  sum(
    dapc_result$eig
  )

discriminant_variance <- data.frame(
  axis =
    seq_along(
      discriminant_percent
    ),

  discriminant_percent =
    discriminant_percent,

  cumulative_percent =
    cumsum(
      discriminant_percent
    )
)

write.csv(
  discriminant_variance,
  file.path(
    output_dir,
    "dapc_discriminant_variance.csv"
  ),
  row.names = FALSE
)


# ============================================================
# DAPC scores
# ============================================================

dapc_scores <- as.data.frame(
  dapc_result$ind.coord
)

dapc_scores$VCF_ID <- rownames(
  dapc_result$ind.coord
)

if (
  !setequal(
    dapc_scores$VCF_ID,
    metadata$VCF_ID
  )
) {
  stop(
    "DAPC identifiers do not match metadata$VCF_ID.",
    call. = FALSE
  )
}

dapc_scores <- merge(
  dapc_scores,
  metadata,
  by = "VCF_ID",
  sort = FALSE
)

dapc_scores <- dapc_scores[
  match(
    vcf_ids,
    dapc_scores$VCF_ID
  ),
  ,
  drop = FALSE
]

dapc_scores$SITE_CODE <- factor(
  dapc_scores$SITE_CODE,
  levels = site_order
)

dapc_scores$ZONE <- factor(
  dapc_scores$ZONE,
  levels = c(
    "NORTH",
    "SOUTH"
  )
)

write.csv(
  dapc_scores,
  file.path(
    output_dir,
    "dapc_scores.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Posterior membership probabilities
#
# IMPORTANT:
# These are fitted-model probabilities for the same
# individuals used in the final DAPC.
# Cross-validation results, not these probabilities, should
# be used to describe predictive performance.
# ============================================================

membership_probabilities <- as.data.frame(
  dapc_result$posterior
)

membership_probabilities$VCF_ID <- rownames(
  dapc_result$posterior
)

membership_probabilities <- merge(
  membership_probabilities,
  metadata[
    ,
    c(
      "VCF_ID",
      "ID",
      "SITE_CODE",
      "SITE_ORDER_NS",
      "ZONE"
    )
  ],
  by = "VCF_ID",
  sort = FALSE
)

membership_probabilities <-
  membership_probabilities[
    match(
      vcf_ids,
      membership_probabilities$VCF_ID
    ),
    ,
    drop = FALSE
  ]

write.csv(
  membership_probabilities,
  file.path(
    output_dir,
    "dapc_membership_probabilities.csv"
  ),
  row.names = FALSE
)


# ============================================================
# In-sample assignment table
# ============================================================

assignment_table <- as.data.frame.matrix(
  table(
    observed_site =
      as.character(
        dapc_result$grp
      ),

    assigned_site =
      as.character(
        dapc_result$assign
      )
  )
)

assignment_table$observed_site <- rownames(
  assignment_table
)

rownames(
  assignment_table
) <- NULL

assignment_table <- assignment_table[
  ,
  c(
    "observed_site",
    setdiff(
      colnames(
        assignment_table
      ),
      "observed_site"
    )
  ),
  drop = FALSE
]

write.csv(
  assignment_table,
  file.path(
    output_dir,
    "dapc_in_sample_assignment_table.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Cross-validation text summary
# ============================================================

selected_index <- match(
  selected_n_pca,
  cross_validation_summary$n_pca
)

selected_success <-
  cross_validation_summary$mean_success[
    selected_index
  ]

selected_rmse <-
  cross_validation_summary$rmse[
    selected_index
  ]

summary_lines <- c(
  "DAPC cross-validation",
  "=====================",
  "",
  paste(
    "Individuals:",
    nrow(genotype_matrix)
  ),
  paste(
    "Biallelic SNPs:",
    nLoc(qmacd_genlight)
  ),
  paste(
    "A priori sampling-site groups:",
    nlevels(site_groups)
  ),
  paste(
    "Group sizes:",
    paste(
      names(group_sizes),
      as.integer(group_sizes),
      sep = "=",
      collapse = "; "
    )
  ),
  paste(
    "Random seed:",
    XVAL_SEED
  ),
  paste(
    "Requested training proportion:",
    REQUESTED_TRAINING_SET
  ),
  paste(
    "Effective training proportion:",
    round(TRAINING_SET, 4)
  ),
  paste(
    "Discriminant axes:",
    N_DA
  ),
  "",
  "Broad run",
  "---------",
  paste(
    "Candidate PCs:",
    paste(
      BROAD_PCS,
      collapse = ", "
    )
  ),
  "Replicates: 30",
  paste(
    "PCs selected by adegenet:",
    dapc_xval_broad[["Number of PCs Achieving Lowest MSE"]]
  ),
  "",
  "Focused run",
  "-----------",
  "Candidate PCs: 1-30",
  "Replicates: 100",
  paste(
    "Selected PCs:",
    selected_n_pca
  ),
  paste(
    "Mean cross-validated assignment success at selected PCs:",
    round(selected_success, 6)
  ),
  paste(
    "RMSE at selected PCs:",
    round(selected_rmse, 6)
  ),
  paste(
    "PCs with highest mean assignment success:",
    dapc_xval_focused[[
      "Number of PCs Achieving Highest Mean Success"
    ]]
  ),
  "",
  paste(
    "LD1 discrimination:",
    sprintf(
      "%.2f%%",
      discriminant_percent[1]
    )
  ),
  paste(
    "LD2 discrimination:",
    sprintf(
      "%.2f%%",
      discriminant_percent[2]
    )
  )
)

writeLines(
  summary_lines,
  file.path(
    output_dir,
    "dapc_cross_validation_summary.txt"
  )
)


# ============================================================
# Plot aesthetics
#
# Same palette and sector shapes used in the final PCA.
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

zone_shapes <- c(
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
    "Missing site colors for one or more sampling sites.",
    call. = FALSE
  )
}

if (
  !all(
    c(
      "LD1",
      "LD2"
    ) %in%
    colnames(dapc_scores)
  )
) {
  stop(
    "DAPC result does not contain LD1 and LD2.",
    call. = FALSE
  )
}


# ============================================================
# DAPC figure
# ============================================================

dapc_plot <- ggplot(
  dapc_scores,
  aes(
    x = LD1,
    y = LD2,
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
    breaks = site_order,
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
    x = sprintf(
      "LD1 (%.2f%%)",
      discriminant_percent[1]
    ),

    y = sprintf(
      "LD2 (%.2f%%)",
      discriminant_percent[2]
    ),

    fill =
      "Sampling site",

    shape =
      "Geographic sector"
  ) +

  theme_bw(
    base_size = 12
  ) +

  theme(
    panel.grid =
      element_blank(),

    legend.position =
      "right",

    axis.title =
      element_text(
        size = 14
      ),

    axis.text =
      element_text(
        size = 11
      )
  )


ggsave(
  filename = file.path(
    output_dir,
    "dapc_structure.png"
  ),
  plot = dapc_plot,
  width = 10,
  height = 8,
  dpi = 300
)

ggsave(
  filename = file.path(
    output_dir,
    "dapc_structure.tiff"
  ),
  plot = dapc_plot,
  width = 10,
  height = 8,
  dpi = 300,
  compression = "lzw"
)


# ============================================================
# Console summary
# ============================================================

message("")
message(
  "=== Final DAPC summary ==="
)

message(
  sprintf(
    "Individuals: %d",
    nInd(qmacd_genlight)
  )
)

message(
  sprintf(
    "SNPs: %d",
    nLoc(qmacd_genlight)
  )
)

message(
  sprintf(
    "A priori groups: %d sampling sites",
    nlevels(site_groups)
  )
)

message(
  sprintf(
    "Selected PCs: %d",
    selected_n_pca
  )
)

message(
  sprintf(
    "Discriminant axes: %d",
    N_DA
  )
)

message(
  sprintf(
    "Cross-validated mean assignment success: %.4f",
    selected_success
  )
)

message(
  sprintf(
    "Cross-validation RMSE: %.4f",
    selected_rmse
  )
)

message(
  sprintf(
    "LD1 = %.2f%% of discriminant eigenvalue sum",
    discriminant_percent[1]
  )
)

message(
  sprintf(
    "LD2 = %.2f%% of discriminant eigenvalue sum",
    discriminant_percent[2]
  )
)

message("")
message(
  "DAPC outputs were written to:"
)

message(
  output_dir
)

render_dapc_figure(root,figure_output_dir,output_dir)
