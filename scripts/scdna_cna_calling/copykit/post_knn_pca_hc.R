## ============================================================================
## Post-QC kNN object -> PCA -> HC clones -> heatmaps (one sample, one res)
## ----------------------------------------------------------------------------
##
## Loads a kNN-smoothed FINAL CopyKit object (knn_smooth_final.R), runs PCA,
## assigns hierarchical-clustering clones (silhouette-selected k, or forced k),
## builds the consensus phylogeny, writes CNV / integer heatmaps ordered by
## hclust and consensus tree, and saves the final processed object.
##
## Usage:
##   SAMPLE_ID=SAMPLE01 RESOLUTION=220kb Rscript post_knn_pca_hc.R
## ============================================================================

options(stringsAsFactors = FALSE)

## CopyKit custom library (optional): set COPYKIT_LIBPATH to prepend it
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

suppressPackageStartupMessages({
  library(copykit)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(BiocParallel)
  library(dplyr)
  library(cluster)
  library(circlize)
})

## ---------------------------
## USER SETTINGS
## ---------------------------

sample_id  <- Sys.getenv("SAMPLE_ID", "SAMPLE01")
resolution <- Sys.getenv("RESOLUTION", "220kb")

## which knnSmooth output to read (must match knn_smooth_final.R)
qc_mode <- Sys.getenv("QC_MODE", "resid")
knn_k   <- as.integer(Sys.getenv("KNN_K", "4"))

## kNN-smoothed objects base dir (from knn_smooth_final.R)
knn_base <- Sys.getenv(
  "KNN_BASE",
  file.path(getwd(), "preprocess_multiRes_knn_afterQC",
            paste0("mode_", qc_mode), paste0("k", knn_k))
)
rds_in <- file.path(
  knn_base, sample_id, resolution,
  sprintf("%s_%s_FINAL_mode_%s_knnSmoothed_k%d.rds", sample_id, resolution, qc_mode, knn_k)
)

## Output folder
outdir <- Sys.getenv(
  "POSTKNN_OUTDIR",
  file.path(getwd(), "post_knn", sample_id, paste0(sample_id, "_", resolution))
)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## Parallel
register(MulticoreParam(workers = as.integer(Sys.getenv("COPYKIT_WORKERS", "8")),
                        progressbar = FALSE), default = TRUE)

## PCA / clustering params
embedding   <- "PCA"
ncomponents <- 20
k_range     <- 2:20        # silhouette search range
sil_min     <- 0.10        # require this silhouette to accept >1 cluster
## k_force: set to an integer to force k (e.g. 1 = single clone), or NULL to
## auto-select k by silhouette over k_range. NOTE: the original runs forced k=1.
k_force     <- 1L

## Heatmap
n_threads_heatmap <- 100

## Which CNV assay to plot ("logr" or "segment_ratios")
cnv_assay <- "segment_ratios"

## Integer calling
do_calc_integer <- TRUE
ploidy_value_fixed <- 2.0

## Consensus tree plots (optional)
make_consensus_tree <- TRUE

## Color map for CNV heatmaps (log2-ish assays)
col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))

## ---------------------------
## Helper: HC clustering with silhouette (or forced k)
## ---------------------------

hc_clone_clustering <- function(
  sce,
  embedding      = "PCA",
  ncomponents    = 20,
  k_range        = 2:20,
  dist_method    = "euclidean",
  hclust_method  = "ward.D2",
  k_force        = NULL,    # set integer to force k (including 1)
  sil_min        = 0.1,     # min mean silhouette to accept >1 clone
  label_col      = "hc_clone"
) {
  stopifnot(inherits(sce, "SingleCellExperiment"))

  pcs <- reducedDim(sce, embedding)
  if (is.null(pcs)) stop("No reducedDim found for: ", embedding,
                         ". Did you run runPca() first?")
  pcs <- pcs[, seq_len(min(ncomponents, ncol(pcs))), drop = FALSE]

  d  <- dist(pcs, method = dist_method)
  hc <- hclust(d, method = hclust_method)

  if (!is.null(k_force)) {
    if (k_force == 1) {
      cl <- factor(rep("hc1", ncol(sce)), levels = "hc1")
    } else {
      cl_num <- cutree(hc, k = k_force)
      cl <- factor(paste0("hc", cl_num))
    }
    colData(sce)[[label_col]] <- droplevels(cl)
    metadata(sce)$hc_k_best <- k_force
    metadata(sce)$hc_sil_means <- NA
    return(list(sce = sce, hc = hc, dist = d, k_best = k_force, sil_means = NA))
  }

  k_range <- sort(unique(k_range))
  k_range <- k_range[k_range >= 2]
  if (!length(k_range)) stop("k_range must include at least one value >= 2")

  sil_means <- setNames(rep(NA_real_, length(k_range)), as.character(k_range))

  for (k in k_range) {
    cl_vec <- cutree(hc, k = k)
    if (any(tabulate(cl_vec) < 2)) next
    sil <- silhouette(cl_vec, d)
    sil_means[as.character(k)] <- mean(sil[, "sil_width"])
  }

  valid <- which(!is.na(sil_means))
  if (!length(valid)) {
    k_best <- 1L
    cl <- factor(rep("hc1", ncol(sce)), levels = "hc1")
  } else {
    k_best <- as.integer(names(sil_means)[which.max(sil_means[valid])])
    best_sil <- sil_means[as.character(k_best)]
    if (is.na(best_sil) || best_sil < sil_min) {
      k_best <- 1L
      cl <- factor(rep("hc1", ncol(sce)), levels = "hc1")
    } else {
      cl_num <- cutree(hc, k = k_best)
      cl <- factor(paste0("hc", cl_num))
    }
  }

  colData(sce)[[label_col]] <- droplevels(cl)
  metadata(sce)$hc_k_best <- k_best
  metadata(sce)$hc_sil_means <- sil_means

  list(sce = sce, hc = hc, dist = d, k_best = k_best, sil_means = sil_means)
}

## ---------------------------
## Load object
## ---------------------------

if (!file.exists(rds_in)) stop("Input RDS not found: ", rds_in)
sce <- readRDS(rds_in)
stopifnot(inherits(sce, "SingleCellExperiment"))

message("Loaded: ", rds_in)
message("Cells: ", ncol(sce), " | Bins: ", nrow(sce))

## ---------------------------
## (Optional) integer CN
## ---------------------------

if (isTRUE(do_calc_integer)) {
  if (!"integer" %in% assayNames(sce)) {
    message("Running calcInteger(method='fixed', ploidy_value=", ploidy_value_fixed, ") ...")
    sce <- calcInteger(sce, method = "fixed", ploidy_value = ploidy_value_fixed)
  }
}

## ---------------------------
## PCA (+ optional UMAP)
## ---------------------------

message("Running PCA...")
sce <- runPca(sce)

## If you want UMAP too, uncomment:
# message("Running UMAP...")
# sce <- runUmap(sce)

## ---------------------------
## HC clones (no subclone dependence)
## ---------------------------

res_hc <- hc_clone_clustering(
  sce,
  embedding   = embedding,
  ncomponents = ncomponents,
  k_range     = k_range,
  sil_min     = sil_min,
  k_force     = k_force,
  label_col   = "hc_clone"
)

sce <- res_hc$sce
message("HC k_best = ", res_hc$k_best)

write.csv(
  data.frame(cell = colnames(sce), hc_clone = as.character(colData(sce)$hc_clone)),
  file.path(outdir, sprintf("%s_%s_hc_clone_assignments.csv", sample_id, resolution)),
  row.names = FALSE
)

## ---------------------------
## Consensus + phylogeny (optional)
## ---------------------------

if (isTRUE(make_consensus_tree)) {
  message("Running calcConsensus(consensus_by='hc_clone') and runConsensusPhylo() ...")
  sce <- calcConsensus(sce, consensus_by = "hc_clone")
  sce <- runConsensusPhylo(sce)
}

## ---------------------------
## Heatmaps ordered by hclust
## ---------------------------

## CNV heatmap (chosen assay)
pdf_file <- file.path(outdir, sprintf("%s_%s_cnv_heatmap_%s_hclust.pdf",
                                      sample_id, resolution, cnv_assay))
pdf(pdf_file, width = 10, height = 8)
ht <- copykit::plotHeatmap(
  sce,
  assay       = cnv_assay,
  label       = c("hc_clone", "reads_assigned_bins"),
  order_cells = "hclust",
  col         = col_fun,
  n_threads   = n_threads_heatmap
)
if (inherits(ht, "Heatmap") || inherits(ht, "HeatmapList")) {
  ComplexHeatmap::draw(ht)
} else {
  print(ht)  # fallback
}
dev.off()

## Integer CNV heatmap
pdf_file <- file.path(outdir, sprintf("%s_%s_int_cnv_heatmap_hclust.pdf",
                                      sample_id, resolution))
pdf(pdf_file, width = 10, height = 8)
ht <- copykit::plotHeatmap(
  sce,
  assay       = "integer",
  label       = c("hc_clone", "reads_assigned_bins"),
  order_cells = "hclust",
  n_threads   = n_threads_heatmap
)
if (inherits(ht, "Heatmap") || inherits(ht, "HeatmapList")) {
  ComplexHeatmap::draw(ht)
} else {
  print(ht)
}
dev.off()

## Optional: consensus-tree ordered heatmaps
if (isTRUE(make_consensus_tree)) {

  ## CNV heatmap (consensus_tree)
  if (cnv_assay %in% assayNames(sce)) {
    pdf_file <- file.path(
      outdir,
      sprintf("%s_%s_cnv_heatmap_%s_consensus_tree.pdf", sample_id, resolution, cnv_assay)
    )
    pdf(pdf_file, width = 10, height = 8)
    ht <- copykit::plotHeatmap(
      sce,
      assay       = cnv_assay,
      label       = c("hc_clone", "reads_assigned_bins"),
      order_cells = "consensus_tree",
      col         = col_fun,
      n_threads   = n_threads_heatmap
    )
    if (inherits(ht, "Heatmap") || inherits(ht, "HeatmapList")) {
      ComplexHeatmap::draw(ht)
    } else {
      print(ht)  # fallback
    }
    dev.off()
  }

  ## Integer CNV heatmap (consensus_tree)
  if ("integer" %in% assayNames(sce)) {
    pdf_file <- file.path(
      outdir,
      sprintf("%s_%s_int_cnv_heatmap_consensus_tree.pdf", sample_id, resolution)
    )
    pdf(pdf_file, width = 10, height = 8)
    ht <- copykit::plotHeatmap(
      sce,
      assay       = "integer",
      label       = c("hc_clone", "reads_assigned_bins"),
      order_cells = "consensus_tree",
      n_threads   = n_threads_heatmap
    )
    if (inherits(ht, "Heatmap") || inherits(ht, "HeatmapList")) {
      ComplexHeatmap::draw(ht)
    } else {
      print(ht)
    }
    dev.off()
  }
}

## ---------------------------
## Save final processed object
## ---------------------------

rds_out <- file.path(outdir, sprintf("%s_%s_FINAL_knn_PCA_HC.rds", sample_id, resolution))
saveRDS(sce, rds_out)

message("\nDONE.\nSaved:\n  ", normalizePath(rds_out), "\nOutputs in:\n  ", normalizePath(outdir), "\n")
