## ============================================================================
## CopyKit knnSmooth on FINAL (post-QC) cells
## ----------------------------------------------------------------------------
##
## Takes the QC keep-vectors (qc_sequential_filter.R output), subsets each
## preprocessed CopyKit object to its FINAL post-QC cells, runs
## copykit::knnSmooth(), and saves the smoothed objects plus a manifest.
##
## Usage:
##   QC_RESULTS_RDS=.../qc_results_keepStore_base_twoModes.rds \
##   QC_MODE=resid KNN_K=4 Rscript knn_smooth_final.R
## ============================================================================

options(stringsAsFactors = FALSE)

## CopyKit custom library (optional): set COPYKIT_LIBPATH to prepend it
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

suppressPackageStartupMessages({
  library(copykit)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(dplyr)
  library(BiocParallel)
})

## ---------------------------
## USER SETTINGS
## ---------------------------

## QC results RDS from the sequential QC filter (qc_sequential_filter.R)
qc_results_rds <- Sys.getenv(
  "QC_RESULTS_RDS",
  "./qc_multiRes/_QC_sequential_HiPSD_with_gc_two_modes_depthq010_frip25/qc_results_keepStore_base_twoModes.rds"
)

## Preprocessed CopyKit objects
preproc_base <- Sys.getenv("PREPROC_BASE", file.path(getwd(), "preprocess_multiRes"))
sce_filename_fun <- function(sample_id, res) sprintf("%s_%s_no_knn_pca.rds", sample_id, res)

## Which QC mode's FINAL cells to use ("resid" or "raw")
qc_mode <- Sys.getenv("QC_MODE", "resid")

## kNN smoothing parameter (CopyKit doc default is 4)
knn_k <- as.integer(Sys.getenv("KNN_K", "4"))

## Parallelization
n_threads <- as.integer(Sys.getenv("COPYKIT_WORKERS", "20"))
BPPARAM <- BiocParallel::MulticoreParam(workers = n_threads, progressbar = TRUE)

## Output
outdir_knn <- Sys.getenv(
  "KNN_OUTDIR",
  file.path(getwd(), "preprocess_multiRes_knn_afterQC",
            paste0("mode_", qc_mode), paste0("k", knn_k))
)
dir.create(outdir_knn, showWarnings = FALSE, recursive = TRUE)

## ---------------------------
## LOAD QC OUTPUTS
## ---------------------------
if (!file.exists(qc_results_rds)) stop("qc_results_rds not found: ", qc_results_rds)

qc_obj <- readRDS(qc_results_rds)
stopifnot(all(c("qc_base", "keep_store") %in% names(qc_obj)))

qc_base <- qc_obj$qc_base
keep_store <- qc_obj$keep_store

if (!qc_mode %in% names(keep_store)) {
  stop("qc_mode='", qc_mode, "' not found in keep_store. Available: ",
       paste(names(keep_store), collapse = ", "))
}

keep_final_vec <- keep_store[[qc_mode]]$keep_final
if (is.null(keep_final_vec) || length(keep_final_vec) != nrow(qc_base)) {
  stop("keep_final vector missing or not aligned to qc_base.")
}

qc_base <- qc_base %>% mutate(.keep_final = keep_final_vec)

## ---------------------------
## RUN: sample x resolution
## ---------------------------
samples_to_run <- sort(unique(as.character(qc_base$sample)))
resolutions_to_run <- sort(unique(as.character(qc_base$resolution)))

manifest_rows <- list()

for (s in samples_to_run) {
  for (res in resolutions_to_run) {

    qc_sr <- qc_base %>% filter(sample == s, resolution == res)
    if (!nrow(qc_sr)) next

    final_cells <- qc_sr$cell[qc_sr$.keep_final %in% TRUE]
    n_final <- length(final_cells)

    if (n_final < 2) {
      message("SKIP (too few FINAL cells): ", s, " | ", res, " | n=", n_final)
      next
    }

    rds_in <- file.path(preproc_base, s, res, sce_filename_fun(s, res))
    if (!file.exists(rds_in)) {
      message("SKIP (missing CopyKit RDS): ", rds_in)
      next
    }

    obj <- readRDS(rds_in)

    ## Most CopyKit objects inherit SCE; this check is safe.
    if (!inherits(obj, "SingleCellExperiment")) {
      message("SKIP (not a SingleCellExperiment/CopyKit object): ", rds_in)
      next
    }

    final_cells <- intersect(final_cells, colnames(obj))
    n_final_in_obj <- length(final_cells)

    if (n_final_in_obj < 2) {
      message("SKIP (FINAL cells not present in object): ", s, " | ", res)
      next
    }

    obj_final <- obj[, final_cells, drop = FALSE]

    ## knnSmooth requires raw bincounts present (usually assay 'bincounts')
    if (!"bincounts" %in% SummarizedExperiment::assayNames(obj_final)) {
      message("SKIP (no 'bincounts' assay found): ", s, " | ", res)
      next
    }

    message("kNN smoothing: ", s, " | ", res, " | FINAL n=", n_final_in_obj, " | k=", knn_k)

    obj_knn <- tryCatch({
      copykit::knnSmooth(obj_final, k = knn_k, BPPARAM = BPPARAM)
    }, error = function(e) {
      message("  ERROR knnSmooth(", s, ", ", res, "): ", conditionMessage(e))
      NULL
    })

    if (is.null(obj_knn)) next

    ## sanity check: smoothed_bincounts exists after knnSmooth
    if (!"smoothed_bincounts" %in% SummarizedExperiment::assayNames(obj_knn)) {
      message("  WARNING: 'smoothed_bincounts' assay missing after knnSmooth for ", s, " | ", res)
    }

    ## save
    outdir_sr <- file.path(outdir_knn, s, res)
    dir.create(outdir_sr, showWarnings = FALSE, recursive = TRUE)

    rds_out <- file.path(outdir_sr, sprintf("%s_%s_FINAL_mode_%s_knnSmoothed_k%d.rds", s, res, qc_mode, knn_k))
    saveRDS(obj_knn, rds_out)

    ## also save the final cell list used (helps reproducibility)
    write.csv(data.frame(cell = colnames(obj_knn)),
              file.path(outdir_sr, sprintf("%s_%s_FINAL_cells_mode_%s.csv", s, res, qc_mode)),
              row.names = FALSE)

    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
      sample = s,
      resolution = res,
      qc_mode = qc_mode,
      k = knn_k,
      n_final_cells = n_final_in_obj,
      rds_in = rds_in,
      rds_out = rds_out,
      stringsAsFactors = FALSE
    )

    message("  Saved: ", normalizePath(rds_out))

    rm(obj, obj_final, obj_knn)
    gc()
  }
}

manifest <- dplyr::bind_rows(manifest_rows)
manifest_csv <- file.path(outdir_knn, sprintf("MANIFEST_knnSmooth_FINAL_mode_%s_k%d.csv", qc_mode, knn_k))
write.csv(manifest, manifest_csv, row.names = FALSE)

message("\nDONE knnSmooth FINAL objects.\nOutput dir:\n  ", normalizePath(outdir_knn),
        "\nManifest:\n  ", normalizePath(manifest_csv), "\n")
