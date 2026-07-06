## ============================================================================
## CopyKit preprocessing: QC, clustering, consensus (one sample, one resolution)
## ----------------------------------------------------------------------------
##
## Takes a runVarbin .rds (from run_varbin_multires.R) for one sample at one
## resolution and runs the CopyKit preprocessing chain: QC metrics, aneuploid /
## outlier detection, UMAP/PCA, fixed-ploidy integer copy number, clustering,
## consensus phylogeny, and diagnostic heatmaps. Saves the preprocessed object.
##
## Usage:
##   SAMPLE_ID=SAMPLE01 RESOLUTION=1Mb Rscript preprocess_one_sample.R
## ============================================================================

suppressPackageStartupMessages({
  library(copykit)
  library(BiocParallel)
  library(circlize)
})

## --------- parameters (per run) ---------
sample_id  <- Sys.getenv("SAMPLE_ID", "SAMPLE01")
resolution <- Sys.getenv("RESOLUTION", "1Mb")     # 220kb | 500kb | 1Mb | ...

## analysis knobs (tune per sample after inspecting the diagnostic plots)
ploidy_value  <- 2.0     # fixed ploidy for calcInteger
n_pcs         <- 20L
k_superclones <- 5L
k_subclones   <- 5L

## io locations
varbin_base <- Sys.getenv("VARBIN_BASE", file.path(getwd(), "runVarbin_multiRes"))
out_base    <- file.path(getwd(), "preprocess_multiRes", sample_id, resolution)

## parallel workers / heatmap threads
n_workers <- as.integer(Sys.getenv("COPYKIT_WORKERS", "20"))
n_threads <- as.integer(Sys.getenv("COPYKIT_THREADS", "40"))

## CopyKit custom library (optional): set COPYKIT_LIBPATH to prepend it
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

## --------- setup ---------
register(BiocParallel::MulticoreParam(workers = n_workers, progressbar = TRUE),
         default = TRUE)
dir.create(out_base, showWarnings = FALSE, recursive = TRUE)

rds_in <- file.path(varbin_base, sample_id,
                    sprintf("%s_varbin_%s.rds", sample_id, resolution))
rds_final <- file.path(out_base,
                       sprintf("%s_%s_no_knn_pca.rds", sample_id, resolution))

if (!file.exists(rds_in)) stop("Varbin RDS not found: ", rds_in)

sce <- readRDS(rds_in)
stopifnot(inherits(sce, "SingleCellExperiment"))
message("===== ", sample_id, " @ ", resolution,
        " | n_bins = ", nrow(sce), " | n_cells = ", ncol(sce), " =====")

## helper: open a per-step pdf named <sample>_<resolution>_<tag>.pdf
pdf_out <- function(tag, w = 10, h = 8) {
  pdf(file.path(out_base, sprintf("%s_%s_%s.pdf", sample_id, resolution, tag)),
      width = w, height = h)
}

## --------- QC: metrics, aneuploid, outliers ---------
sce <- runMetrics(sce)
sce <- findAneuploidCells(sce)
sce <- findOutliers(sce)

col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))

pdf_out("aneuploid_heatmap")
plotHeatmap(sce, label = "is_aneuploid", row_split = "is_aneuploid",
            col = col_fun, n_threads = n_threads)
dev.off()

pdf_out("outliers_heatmap")
plotHeatmap(sce, label = "outlier", row_split = "outlier",
            col = col_fun, n_threads = n_threads)
dev.off()

pdf_out("aneuploid_outliers_heatmap")
plotHeatmap(sce, label = c("outlier", "is_aneuploid"),
            col = col_fun, n_threads = n_threads)
dev.off()

## --------- metrics overview ---------
metrics_vec <- c("overdispersion", "breakpoint_count", "reads_total",
                 "reads_duplicates", "reads_assigned_bins",
                 "percentage_duplicates")

pdf_out("metrics")
plotMetrics(sce, metric = metrics_vec)
dev.off()

## --------- embedding + integer copy number ---------
sce <- runUmap(sce)
sce <- runPca(sce)

pdf_out("screeplot_pca")
plotScree(sce)
dev.off()

sce <- calcInteger(sce, method = "fixed", ploidy_value = ploidy_value)

## --------- suggested K (diagnostic only; clustering uses manual k below) ---------
sce <- findSuggestedK(sce, embedding = "PCA", ncomponents = n_pcs, k_range = 2)

pdf_out("suggestedK")
plotSuggestedK(sce)
dev.off()

## --------- clustering (manual k) ---------
sce <- findClusters(sce, embedding = "PCA", ncomponents = n_pcs,
                    k_superclones = k_superclones, k_subclones = k_subclones)

pdf_out("metrics_subclones")
plotMetrics(sce, metric = metrics_vec, label = "subclones")
dev.off()

pdf_out("subclone_UMAP")
plotUmap(sce, label = "subclones")
dev.off()

pdf_out("subclone_PCA")
plotPca(sce, label = "subclones")
dev.off()

## --------- consensus + phylogeny ---------
sce <- calcConsensus(sce)
sce <- runConsensusPhylo(sce)

heat_labels <- c("subclones", "reads_assigned_bins", "outlier", "is_aneuploid")

pdf_out("cnv_heatmap_consensusTree")
plotHeatmap(sce, label = heat_labels, order_cells = "consensus_tree",
            col = col_fun, n_threads = n_threads)
dev.off()

pdf_out("cnv_heatmap_hclust")
plotHeatmap(sce, label = heat_labels, order_cells = "hclust",
            col = col_fun, n_threads = n_threads)
dev.off()

pdf_out("int_cnv_heatmap_consensusTree")
plotHeatmap(sce, assay = "integer", label = heat_labels,
            order_cells = "consensus_tree")
dev.off()

pdf_out("int_cnv_heatmap_hclust")
plotHeatmap(sce, assay = "integer", label = heat_labels,
            order_cells = "hclust", n_threads = n_threads)
dev.off()

## --------- save preprocessed object ---------
saveRDS(sce, rds_final)
cat("Saved preprocessed CopyKit object for", sample_id, "at", resolution,
    "to:\n", normalizePath(rds_final), "\n")
