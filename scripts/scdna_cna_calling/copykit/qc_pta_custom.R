## ============================================================================
## Custom QC for the PTA sample (outside the HiPSD sequential QC)
## ----------------------------------------------------------------------------
##
## Works ONLY on the PTA sample. Does NOT apply the HiPSD sequential QC
## thresholds; keeps all QC metrics as computed earlier. Manually flags and
## excludes:
##   * known control cells (listed in a controls file)
##   * cells with clear chrY signal (the donor is chrY-negative, so chrY-positive
##     cells are contaminants, e.g. male control cells)
## Saves per-cell QC with flags + per-resolution keep lists.
##
## Inputs:
##   - <QC_ALL_FILE>  (qc_per_cell_allSamples_multiRes.rds)
##   - <PREPROC_BASE>/<sample>/<res>/<sample>_<res>_no_knn_pca.rds
##
## Usage:
##   PTA_SAMPLE_ID=<sample> PTA_CONTROLS_FILE=pta_control_cells.txt \
##     Rscript qc_pta_custom.R
## ============================================================================

options(stringsAsFactors = FALSE)

## CopyKit custom library (optional): set COPYKIT_LIBPATH to prepend it
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

suppressPackageStartupMessages({
  library(copykit)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(dplyr)
  library(ggplot2)
})

## ---------------------------
## USER SETTINGS
## ---------------------------

sample_id <- Sys.getenv("PTA_SAMPLE_ID", "PTA_SAMPLE")

## QC table with all samples & resolutions
qc_all_file <- Sys.getenv("QC_ALL_FILE", "./qc_multiRes/qc_per_cell_allSamples_multiRes.rds")

## Base dir of preprocessed SCEs (pre-knn)
sce_base <- Sys.getenv("PREPROC_BASE", file.path(getwd(), "preprocess_multiRes"))

## Output dir for this PTA-specific QC
outdir <- file.path("qc_multiRes", sprintf("_QC_%s_customPTA", sample_id))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## Control cells to drop (one cell ID per line; keep this file out of git).
controls_file <- Sys.getenv("PTA_CONTROLS_FILE", "pta_control_cells.txt")
controls_to_drop <- if (file.exists(controls_file)) {
  readLines(controls_file)
} else {
  message("No controls file found (", controls_file, "); no control cells dropped.")
  character(0)
}

## chrY filter: treat any cell with > min_prop_Y_nonzero fraction of Y bins with
## integer > 0 as Y-positive (to be dropped). Tunable (e.g. 0.1-0.3).
min_prop_Y_nonzero <- as.numeric(Sys.getenv("MIN_PROP_Y_NONZERO", "0.20"))

## ---------------------------
## LOAD QC & RESTRICT TO THE PTA SAMPLE
## ---------------------------

if (!file.exists(qc_all_file)) {
  stop("qc_all_file not found: ", qc_all_file)
}

qc_all <- readRDS(qc_all_file)

if (!"sample" %in% names(qc_all))
  stop("qc_all is missing 'sample' column.")
if (!"cell" %in% names(qc_all))
  stop("qc_all is missing 'cell' column.")
if (!"resolution" %in% names(qc_all))
  stop("qc_all is missing 'resolution' column.")

qc_pta <- qc_all %>%
  filter(sample == sample_id)

if (!nrow(qc_pta)) {
  stop("No rows found for sample ", sample_id, " in ", qc_all_file)
}

qc_pta$resolution <- factor(qc_pta$resolution)
resolutions_pta <- levels(qc_pta$resolution)

message(sample_id, " QC table: ", nrow(qc_pta), " rows, resolutions: ",
        paste(resolutions_pta, collapse = ", "))

## Flag control cells
qc_pta <- qc_pta %>%
  mutate(
    is_control = cell %in% controls_to_drop
  )

## ---------------------------
## FIND CELLS WITH chrY SIGNAL (per resolution)
## ---------------------------

find_chrY_cells_per_res <- function(resolution) {
  message("\n--- Checking chrY for resolution: ", resolution, " ---")

  sce_path <- file.path(
    sce_base,
    sample_id,
    resolution,
    sprintf("%s_%s_no_knn_pca.rds", sample_id, resolution)
  )

  if (!file.exists(sce_path)) {
    warning("  SCE file not found for ", sample_id, " / ", resolution,
            " at: ", sce_path, "  (skipping chrY check for this res)")
    return(NULL)
  }

  sce <- readRDS(sce_path)
  if (!inherits(sce, "SingleCellExperiment")) {
    warning("  Object at ", sce_path, " is not a SingleCellExperiment (skipping).")
    return(NULL)
  }

  cells <- colnames(sce)
  if (!length(cells)) {
    warning("  No cells in SCE for ", sample_id, " / ", resolution)
    return(NULL)
  }

  ## Ensure integer assay exists (for CN calling)
  if (!"integer" %in% assayNames(sce)) {
    message("  'integer' assay not found, running calcInteger(method='fixed', ploidy_value=2) ...")
    sce <- calcInteger(sce, method = "fixed", ploidy_value = 2)
  }

  rr <- rowRanges(sce)
  if (!"chrY" %in% seqlevels(rr) && !"Y" %in% seqlevels(rr)) {
    warning("  No chrY in rowRanges seqlevels for ", sample_id, " / ", resolution,
            ". Make sure genome style is UCSC (chrY).")
    return(
      data.frame(
        sample     = sample_id,
        resolution = resolution,
        cell       = cells,
        has_chrY   = FALSE,
        stringsAsFactors = FALSE
      )
    )
  }

  ## Harmonize seqlevels style to UCSC
  GenomeInfoDb::seqlevelsStyle(rr) <- "UCSC"

  y_idx <- which(as.character(seqnames(rr)) == "chrY")
  if (!length(y_idx)) {
    warning("  No chrY bins found for ", sample_id, " / ", resolution)
    return(
      data.frame(
        sample     = sample_id,
        resolution = resolution,
        cell       = cells,
        has_chrY   = FALSE,
        stringsAsFactors = FALSE
      )
    )
  }

  int_mat <- assay(sce, "integer")
  int_Y   <- int_mat[y_idx, , drop = FALSE]

  ## Proportion of Y bins with integer > 0
  prop_Y_nonzero <- colMeans(int_Y > 0, na.rm = TRUE)

  has_Y_flag <- prop_Y_nonzero > min_prop_Y_nonzero
  names(has_Y_flag) <- colnames(int_Y)

  data.frame(
    sample     = sample_id,
    resolution = resolution,
    cell       = names(has_Y_flag),
    has_chrY   = as.logical(has_Y_flag),
    prop_Y_nonzero = as.numeric(prop_Y_nonzero[names(has_Y_flag)]),
    stringsAsFactors = FALSE
  )
}

chrY_list <- lapply(resolutions_pta, find_chrY_cells_per_res)
chrY_list <- chrY_list[!vapply(chrY_list, is.null, logical(1))]
chrY_df   <- bind_rows(chrY_list)

if (!nrow(chrY_df)) {
  warning("No chrY info computed for ", sample_id, "; all has_chrY default to FALSE.")
  chrY_df <- data.frame(
    sample     = character(0),
    resolution = character(0),
    cell       = character(0),
    has_chrY   = logical(0),
    prop_Y_nonzero = numeric(0),
    stringsAsFactors = FALSE
  )
}

## Merge chrY flags into QC table
qc_pta <- qc_pta %>%
  left_join(chrY_df %>% select(resolution, cell, has_chrY, prop_Y_nonzero),
            by = c("resolution", "cell")) %>%
  mutate(
    has_chrY = ifelse(is.na(has_chrY), FALSE, has_chrY),
    prop_Y_nonzero = ifelse(is.na(prop_Y_nonzero), 0, prop_Y_nonzero)
  )

## ---------------------------
## FINAL KEEP FLAG (PTA CUSTOM)
## ---------------------------
qc_pta <- qc_pta %>%
  mutate(
    keep_PTA = (!is_control) & (!has_chrY)
  )

## Quick summary
summary_df <- qc_pta %>%
  group_by(resolution) %>%
  summarise(
    n_cells        = n(),
    n_controls     = sum(is_control, na.rm = TRUE),
    n_chrY         = sum(has_chrY, na.rm = TRUE),
    n_dropped      = sum(!keep_PTA, na.rm = TRUE),
    n_kept         = sum(keep_PTA, na.rm = TRUE),
    frac_kept      = n_kept / n_cells,
    .groups = "drop"
  )

print(summary_df)

## ---------------------------
## SAVE QC TABLE + KEEP LISTS
## ---------------------------

qc_rds_out    <- file.path(outdir, sprintf("qc_%s_perCell_customPTA.rds", sample_id))
qc_csv_out    <- file.path(outdir, sprintf("qc_%s_perCell_customPTA.csv", sample_id))
keep_meta_rds <- file.path(outdir, sprintf("qc_results_%s_customPTA.rds", sample_id))

saveRDS(qc_pta, qc_rds_out)
write.csv(qc_pta, qc_csv_out, row.names = FALSE)

message("\nSaved per-cell QC with PTA flags to:\n  ", normalizePath(qc_rds_out),
        "\n  ", normalizePath(qc_csv_out))

## Write per-resolution keep lists (one cell ID per line)
for (res in resolutions_pta) {
  keep_cells <- qc_pta %>%
    filter(resolution == res, keep_PTA) %>%
    pull(cell) %>%
    unique()

  if (!length(keep_cells)) next

  keep_file <- file.path(outdir,
                         sprintf("%s_%s_keepCells_PTA.txt", sample_id, res))
  write.table(
    keep_cells,
    file      = keep_file,
    quote     = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  message("Wrote keep-cell list for ", sample_id, " / ", res, " to: ",
          normalizePath(keep_file))
}

## ---------------------------
## OPTIONAL: small QC plot PDF
## ---------------------------

qc_plot_pdf <- file.path(outdir, sprintf("FIG_%s_QC_customPTA.pdf", sample_id))

pdf(qc_plot_pdf, width = 9, height = 7)

## Depth vs MAPD colored by keep_PTA
if (all(c("depthX_assigned","MAPD") %in% names(qc_pta))) {
  p1 <- ggplot(qc_pta,
               aes(x = depthX_assigned, y = MAPD, colour = keep_PTA)) +
    geom_point(alpha = 0.7, size = 0.8) +
    scale_x_log10() +
    facet_wrap(~ resolution, scales = "free") +
    theme_bw(base_size = 11) +
    labs(
      title = paste0(sample_id, " - MAPD vs depth (PTA custom keep_PTA)"),
      x = "depthX_assigned (log10)",
      y = "MAPD",
      colour = "keep_PTA"
    )
  print(p1)
}

## Histogram of depthX_assigned
if ("depthX_assigned" %in% names(qc_pta)) {
  p2 <- ggplot(qc_pta,
               aes(x = depthX_assigned, fill = keep_PTA)) +
    geom_histogram(bins = 40, alpha = 0.7, position = "identity") +
    scale_x_log10() +
    facet_wrap(~ resolution, scales = "free_y") +
    theme_bw(base_size = 11) +
    labs(
      title = paste0(sample_id, " - depthX_assigned distribution (kept vs dropped)"),
      x = "depthX_assigned (log10)",
      y = "Cell count",
      fill = "keep_PTA"
    )
  print(p2)
}

## chrY proportion distribution
if ("prop_Y_nonzero" %in% names(qc_pta)) {
  p3 <- ggplot(qc_pta,
               aes(x = prop_Y_nonzero, fill = has_chrY)) +
    geom_histogram(bins = 30, alpha = 0.8, position = "identity") +
    facet_wrap(~ resolution, scales = "free_y") +
    theme_bw(base_size = 11) +
    labs(
      title = paste0(sample_id, " - chrY signal (prop bins int>0), cutoff = ",
                     min_prop_Y_nonzero),
      x = "Proportion of Y bins with integer > 0",
      y = "Cell count",
      fill = "has_chrY"
    )
  print(p3)
}

dev.off()
message("Saved QC plots to: ", normalizePath(qc_plot_pdf))

## ---------------------------
## OPTIONAL: save a small meta RDS like the HiPSD scripts
## ---------------------------

qc_run_meta <- list(
  date        = as.character(Sys.time()),
  sample      = sample_id,
  resolutions = resolutions_pta,
  mode        = "PTA_custom",
  filters     = list(
    controls_to_drop      = controls_to_drop,
    min_prop_Y_nonzero    = min_prop_Y_nonzero
  )
)

## Minimal keep_store-like structure
keep_store_pta <- list(
  PTA_custom = list(
    keep_final = qc_pta$keep_PTA
  )
)

saveRDS(
  list(
    qc_base    = qc_pta,
    keep_store = keep_store_pta,
    thr_store  = NULL,
    qc_run_meta = qc_run_meta
  ),
  keep_meta_rds
)

message("Saved PTA meta RDS to: ",
        normalizePath(keep_meta_rds),
        "\n\nDONE.\n")
