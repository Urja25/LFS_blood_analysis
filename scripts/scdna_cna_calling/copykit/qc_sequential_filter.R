## ===========================================================
## Sequential HiPSD QC filtering (dual-mode: residual vs raw)
## -----------------------------------------------------------
##
## Runs sequential QC twice:
##   1) MODE="resid": depth-adjusted residuals -> noise_score from residuals,
##                    GC gate from gc_loess_mad_resid
##   2) MODE="raw"  : no residualization -> noise_score from raw MAPD/seg,
##                    GC gate from raw gc_loess_mad
## Gating order per mode: depth -> noise -> GC -> FRIP (fixed absolute cutoff),
## with sample-balanced thresholds. Heatmaps are produced as a final step.
## ===========================================================

options(stringsAsFactors = FALSE)

## CopyKit custom library (optional): set COPYKIT_LIBPATH to prepend it
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

suppressPackageStartupMessages({
  library(copykit)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Please install patchwork: install.packages('patchwork')")
}
library(patchwork)

## ---------------------------
## USER SETTINGS
## ---------------------------
qc_all_file <- Sys.getenv("QC_ALL_FILE", "./qc_multiRes/qc_per_cell_allSamples_multiRes.rds")

## Samples from the CopyKit sample sheet. HiPSD samples = those with an
## atac_metrics entry (the non-ATAC/PTA sample is excluded, exactly as before).
samples_tsv  <- Sys.getenv("COPYKIT_SAMPLES", "copykit_samples.tsv")
.samples_df  <- read.delim(samples_tsv, stringsAsFactors = FALSE)
samples_all  <- .samples_df$sampleid
samples_hips <- if ("atac_metrics" %in% names(.samples_df)) {
  .samples_df$sampleid[nzchar(.samples_df$atac_metrics) &
                       !is.na(.samples_df$atac_metrics)]
} else samples_all
resolutions  <- c("220kb","500kb","1Mb")

outdir_base <- Sys.getenv(
  "QC_FILTER_OUTDIR",
  "./qc_multiRes/_QC_sequential_HiPSD_with_gc_two_modes_depthq010_frip25"
)
fail_frac_threshold <- 0.02

## LOESS residuals (MODE="resid" only)
loess_span <- 0.5
min_points_fit <- 200

## Thresholding behavior
min_cells_per_sample <- 100

## Sample-balanced aggregation strictness:
global_agg_min <- 0.75  # min metrics (depth): p75 across samples -> stricter
global_agg_max <- 0.25  # max metrics (noise/gc/frip): p25 across samples -> stricter

frip_fixed_threshold <- 2.5

## Stage sweeps
depth_quantiles_test <- c(0.03, 0.05, 0.08, 0.10)
noise_quantiles_test <- c(0.80, 0.85, 0.90, 0.95)
gc_quantiles_test    <- c(0.80, 0.85, 0.90, 0.95)

## Selected operating points
q_depth_selected <- 0.10
q_noise_selected <- 0.90
q_gc_selected    <- 0.90

## Main QC figure + Lorenz settings
make_main_qc_pdf <- TRUE
sce_base <- file.path(getwd(), "preprocess_multiRes")
assay_name_lorenz <- "bincounts"
p_grid <- seq(0, 1, by = 0.01)
max_cells_before <- 10000
max_cells_final  <- 10000

## Heatmap settings (run at END)
make_heatmaps_at_end <- TRUE
n_threads_heatmap <- 40
col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
only_samples <- NULL
only_resolutions <- NULL

## Run both modes:
qc_metric_modes_to_run <- c("resid", "raw")

## ===========================================================
## HELPERS
## ===========================================================

add_depth_adjusted_residuals <- function(qc_df,
                                        depth_col = "depthX_assigned",
                                        metrics = c("MAPD","seg_sd_median","cv","gini","gc_loess_mad"),
                                        span = 0.5,
                                        min_points_fit = 200) {
  qc_df <- qc_df %>% mutate(.logDepth = log10(.data[[depth_col]] + 1e-12))
  for (m in metrics) qc_df[[paste0(m,"_resid")]] <- NA_real_

  for (res in levels(qc_df$resolution)) {
    idx_res <- which(qc_df$resolution == res)
    if (!length(idx_res)) next

    x <- qc_df$.logDepth[idx_res]
    ok_x <- is.finite(x)
    if (sum(ok_x) < min_points_fit) next

    for (m in metrics) {
      if (!(m %in% colnames(qc_df))) next
      y <- qc_df[[m]][idx_res]
      ok <- ok_x & is.finite(y)
      if (sum(ok) < min_points_fit) next

      fit <- try(loess(y[ok] ~ x[ok], span = span, degree = 1, family = "symmetric"),
                 silent = TRUE)
      if (inherits(fit, "try-error")) next

      yhat <- rep(NA_real_, length(idx_res))
      yhat[ok] <- predict(fit, newdata = data.frame(x = x[ok]))
      qc_df[[paste0(m,"_resid")]][idx_res] <- y - yhat
    }
  }

  qc_df$.logDepth <- NULL
  qc_df
}

add_noise_score <- function(qc_df, noise_metrics, score_name) {
  qc_df[[score_name]] <- NA_real_
  for (res in levels(qc_df$resolution)) {
    idx <- which(qc_df$resolution == res)
    if (!length(idx)) next

    Z <- sapply(noise_metrics, function(m) {
      if (!(m %in% colnames(qc_df))) return(rep(NA_real_, length(idx)))
      x <- qc_df[[m]][idx]
      med <- median(x, na.rm = TRUE)
      madv <- mad(x, constant = 1, na.rm = TRUE)
      if (!is.finite(madv) || madv < 1e-12) madv <- sd(x, na.rm = TRUE)
      if (!is.finite(madv) || madv < 1e-12) madv <- 1
      (x - med) / madv
    })
    if (is.vector(Z)) Z <- matrix(Z, ncol = 1)
    qc_df[[score_name]][idx] <- rowMeans(Z, na.rm = TRUE)
  }
  qc_df
}

aggregate_across_samples <- function(qs, direction, q_min = 0.75, q_max = 0.25) {
  qs <- qs[is.finite(qs)]
  if (!length(qs)) return(NA_real_)
  if (direction == "min") return(as.numeric(quantile(qs, probs = q_min, na.rm = TRUE)))
  if (direction == "max") return(as.numeric(quantile(qs, probs = q_max, na.rm = TRUE)))
  stop("Unknown direction: ", direction)
}

compute_threshold_sample_balanced <- function(qc_df, metric, direction, q_metric,
                                             min_cells_per_sample = 100,
                                             q_min = 0.75, q_max = 0.25) {
  thr_rows <- list()
  per_sample <- list()

  for (res in levels(qc_df$resolution)) {
    qc_res <- qc_df %>% filter(resolution == res)
    if (!nrow(qc_res)) next

    qs <- c()
    for (s in levels(qc_res$sample)) {
      x <- qc_res %>% filter(sample == s) %>% pull(.data[[metric]])
      x <- x[is.finite(x)]
      if (length(x) < min_cells_per_sample) next
      q_val <- as.numeric(quantile(x, q_metric, na.rm = TRUE, names = FALSE))
      qs <- c(qs, q_val)

      per_sample[[length(per_sample)+1L]] <- data.frame(
        metric = metric, resolution = res, sample = as.character(s),
        quantile = q_metric, q_sample = q_val, n_cells = length(x),
        stringsAsFactors = FALSE
      )
    }

    thr <- aggregate_across_samples(qs, direction, q_min = q_min, q_max = q_max)

    thr_rows[[length(thr_rows)+1L]] <- data.frame(
      metric = metric, resolution = res, direction = direction,
      quantile = q_metric, threshold = thr,
      n_samples_used = length(qs),
      stringsAsFactors = FALSE
    )
  }

  list(thresholds = bind_rows(thr_rows),
       per_sample = bind_rows(per_sample))
}

apply_threshold <- function(df, thr_table, metric) {
  out <- rep(FALSE, nrow(df))
  for (res in levels(df$resolution)) {
    idx <- which(df$resolution == res)
    tr <- thr_table %>% filter(metric == metric, resolution == res)
    if (!nrow(tr)) next

    thr <- tr$threshold[1]
    dir <- tr$direction[1]
    v <- df[[metric]][idx]

    keep <- if (dir == "min") (is.finite(v) & v >= thr) else (is.finite(v) & v <= thr)
    out[idx] <- keep
  }
  out
}

evaluate_retention <- function(df, keep_flag, fail_frac_threshold = 0.02) {
  df %>%
    mutate(keep = keep_flag) %>%
    group_by(sample, resolution) %>%
    summarise(
      n_total = n(),
      n_kept  = sum(keep, na.rm = TRUE),
      frac_kept = n_kept / n_total,
      .groups = "drop"
    ) %>%
    mutate(is_failed_sr = frac_kept < fail_frac_threshold)
}

summarise_by_resolution <- function(ret_df, label) {
  ret_df %>%
    group_by(resolution) %>%
    summarise(
      strategy_label = label,
      overall_frac_kept = sum(n_kept) / sum(n_total),
      worst_sample_frac_kept = min(frac_kept, na.rm = TRUE),
      best_sample_frac_kept  = max(frac_kept, na.rm = TRUE),
      worst_nonfailed_frac_kept = if (any(!is_failed_sr)) min(frac_kept[!is_failed_sr], na.rm = TRUE) else NA_real_,
      n_failed_sr = sum(is_failed_sr),
      .groups = "drop"
    )
}

theme_qc <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid  = element_blank(),
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey95"),
      plot.title = element_text(face = "bold", size = base_size + 1)
    )
}

## Lorenz helpers
get_col_numeric <- function(mat, j) {
  if (is.data.frame(mat)) mat[[j]] else mat[, j, drop = TRUE]
}
lorenz_one <- function(x, p_grid) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  x[x < 0] <- 0
  s <- sum(x)
  if (!is.finite(s) || s <= 0) return(rep(NA_real_, length(p_grid)))
  xs <- sort(x, decreasing = FALSE)
  L  <- cumsum(xs) / s
  p  <- seq_along(xs) / length(xs)
  approx(x = p, y = L, xout = p_grid, ties = "ordered", rule = 2)$y
}
lorenz_summary_median <- function(mat_bins_by_cells, p_grid) {
  nc <- ncol(mat_bins_by_cells)
  if (!is.finite(nc) || nc < 1) return(NULL)
  Lmat <- vapply(
    seq_len(nc),
    function(j) lorenz_one(get_col_numeric(mat_bins_by_cells, j), p_grid),
    FUN.VALUE = numeric(length(p_grid))
  )
  data.frame(p = p_grid, L = apply(Lmat, 1, median, na.rm = TRUE))
}

## Heatmap helper
draw_heatmap_with_title <- function(ht, title_line,
                                    title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
                                    title_height = grid::unit(2.4, "lines")) {
  grid::grid.newpage()
  lay <- grid::grid.layout(nrow = 2, ncol = 1,
                           heights = grid::unit.c(title_height, grid::unit(1, "null")))
  grid::pushViewport(grid::viewport(layout = lay))

  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid::grid.text(title_line, x = 0.5, y = 0.5, gp = title_gp)
  grid::popViewport()

  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  if (inherits(ht, "Heatmap") || inherits(ht, "HeatmapList")) {
    ComplexHeatmap::draw(ht, newpage = FALSE)
  } else {
    grid::grid.text("Heatmap object not returned.", x = 0.5, y = 0.5)
  }
  grid::popViewport()
  grid::popViewport()
}

## ===========================================================
## LOAD QC ONCE (shared)
## ===========================================================
qc_all <- readRDS(qc_all_file)
qc_base <- qc_all %>%
  filter(sample %in% samples_hips) %>%
  mutate(
    sample = factor(sample, levels = samples_hips),
    resolution = factor(resolution, levels = resolutions)
  )

if (!("gc_loess_mad" %in% colnames(qc_base))) {
  stop("gc_loess_mad is not present in qc_all_file. Rebuild qc_per_cell_allSamples_multiRes.rds with gc_loess_mad first.")
}

## ===========================================================
## Storage for heatmap step (per mode)
## ===========================================================
keep_store <- list()

## ===========================================================
## RUN QC MODES (NO HEATMAPS HERE)
## ===========================================================
for (qc_metric_mode in qc_metric_modes_to_run) {

  message("\n==============================\nRUN MODE: ", qc_metric_mode, "\n==============================\n")

  outdir <- file.path(outdir_base, paste0("_QC_sequential_HiPSD_with_gc_", qc_metric_mode))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  qc <- qc_base

  ## ---- choose which metrics feed noise + GC gate
  if (qc_metric_mode == "resid") {
    qc <- add_depth_adjusted_residuals(
      qc,
      span = loess_span,
      min_points_fit = min_points_fit,
      metrics = c("MAPD","seg_sd_median","cv","gini","gc_loess_mad")
    )
    qc <- add_noise_score(qc, noise_metrics = c("MAPD_resid","seg_sd_median_resid"), score_name = "noise_score")
    noise_metric_for_gate <- "noise_score"
    gc_metric_for_gate    <- "gc_loess_mad_resid"
    if (!(gc_metric_for_gate %in% colnames(qc))) stop("Expected residual column missing: ", gc_metric_for_gate)
  } else if (qc_metric_mode == "raw") {
    qc <- add_noise_score(qc, noise_metrics = c("MAPD","seg_sd_median"), score_name = "noise_score_raw")
    noise_metric_for_gate <- "noise_score_raw"
    gc_metric_for_gate    <- "gc_loess_mad"
  } else {
    stop("Unknown qc_metric_mode: ", qc_metric_mode)
  }

  ## ===========================================================
  ## STAGE 1) DEPTH SWEEP
  ## ===========================================================
  depth_ret_all <- list(); depth_summ_all <- list(); depth_thr_all <- list()

  for (q_depth in depth_quantiles_test) {
    thr_depth <- compute_threshold_sample_balanced(
      qc, metric = "depthX_assigned", direction = "min", q_metric = q_depth,
      min_cells_per_sample = min_cells_per_sample,
      q_min = global_agg_min, q_max = global_agg_max
    )

    keep_depth <- apply_threshold(qc, thr_depth$thresholds, "depthX_assigned")
    ret <- evaluate_retention(qc, keep_depth, fail_frac_threshold) %>% mutate(q_depth = q_depth)
    summ <- summarise_by_resolution(ret, "DEPTH ONLY") %>% mutate(q_depth = q_depth)

    depth_ret_all[[length(depth_ret_all)+1L]] <- ret
    depth_summ_all[[length(depth_summ_all)+1L]] <- summ
    depth_thr_all[[length(depth_thr_all)+1L]] <- thr_depth$thresholds %>% mutate(q_depth = q_depth)
  }

  depth_ret_df  <- bind_rows(depth_ret_all)
  depth_summ_df <- bind_rows(depth_summ_all)
  depth_thr_df  <- bind_rows(depth_thr_all)

  write.csv(depth_ret_df,  file.path(outdir, "DEPTH_ONLY_sweep_retention.csv"), row.names = FALSE)
  write.csv(depth_summ_df, file.path(outdir, "DEPTH_ONLY_sweep_summary.csv"), row.names = FALSE)
  write.csv(depth_thr_df,  file.path(outdir, "DEPTH_ONLY_sweep_thresholds.csv"), row.names = FALSE)

  thr_depth_fixed <- compute_threshold_sample_balanced(
    qc, "depthX_assigned", "min", q_depth_selected,
    min_cells_per_sample = min_cells_per_sample,
    q_min = global_agg_min, q_max = global_agg_max
  )
  keep_depth_fixed <- apply_threshold(qc, thr_depth_fixed$thresholds, "depthX_assigned")

  ## ===========================================================
  ## STAGE 2) NOISE SWEEP (after depth fixed)
  ## ===========================================================
  qc_depth_pass <- qc %>% mutate(keep_depth = keep_depth_fixed)

  thr_noise_fixed <- compute_threshold_sample_balanced(
    qc_depth_pass %>% filter(keep_depth),
    noise_metric_for_gate, "max", q_noise_selected,
    min_cells_per_sample = min_cells_per_sample,
    q_min = global_agg_min, q_max = global_agg_max
  )
  keep_noise_fixed <- apply_threshold(qc, thr_noise_fixed$thresholds, noise_metric_for_gate)

  ## ===========================================================
  ## STAGE 2b) GC gate (after depth fixed; AND with noise)
  ## ===========================================================
  thr_gc_fixed <- compute_threshold_sample_balanced(
    qc_depth_pass %>% filter(keep_depth),
    gc_metric_for_gate, "max", q_gc_selected,
    min_cells_per_sample = min_cells_per_sample,
    q_min = global_agg_min, q_max = global_agg_max
  )
  keep_gc_fixed <- apply_threshold(qc, thr_gc_fixed$thresholds, gc_metric_for_gate)

  keep_dng_fixed <- keep_depth_fixed & keep_noise_fixed & keep_gc_fixed

  ## ===========================================================
  ## STAGE 3) FRIP gate (after depth+noise+GC fixed)
  ##         — fixed absolute cutoff across all samples/res
  ## ===========================================================
  qc_dng_pass <- qc %>% mutate(keep_dng = keep_dng_fixed)

  ## Fixed FRIP threshold: keep cells with FRIP <= frip_fixed_threshold
  ## (HiPSD: high FRIP = bad / incomplete depletion)
  frip_thr_val <- if (exists("frip_fixed_threshold")) frip_fixed_threshold else 2.5

  ## Build a thresholds table compatible with apply_threshold()
  thr_frip_thresholds <- data.frame(
    metric        = "FRIP",
    resolution    = levels(qc$resolution),
    direction     = "max",          # keep v <= threshold
    quantile      = NA_real_,       # not used, but kept for consistency
    threshold     = frip_thr_val,
    n_samples_used = NA_integer_,
    stringsAsFactors = FALSE
  )

  thr_frip_fixed <- list(
    thresholds = thr_frip_thresholds,
    per_sample = NULL
  )

  ## Logical vector: one per row of qc
  keep_frip_fixed <- apply_threshold(qc, thr_frip_fixed$thresholds, "FRIP")

  keep_final_sample_balanced <- keep_dng_fixed & keep_frip_fixed

  ## ---- store thresholds for provenance ----
  if (!exists("thr_store")) thr_store <- list()

  thr_store[[qc_metric_mode]] <- list(
    depth = thr_depth_fixed,
    noise = thr_noise_fixed,
    gc    = thr_gc_fixed,
    frip  = thr_frip_fixed,
    noise_metric_for_gate = noise_metric_for_gate,
    gc_metric_for_gate    = gc_metric_for_gate
  )

  ## Save keep vectors for heatmap step
  keep_store[[qc_metric_mode]] <- list(
    keep_depth = keep_depth_fixed,
    keep_dng   = keep_dng_fixed,
    keep_final = keep_final_sample_balanced
  )

  ## Write thresholds table
  thr_final_sample_balanced <- bind_rows(
    thr_depth_fixed$thresholds %>%
      mutate(stage = "depth",
             threshold_mode = "quantile"),
    thr_noise_fixed$thresholds %>%
      mutate(stage = paste0("noise(", noise_metric_for_gate, ")"),
             threshold_mode = "quantile"),
    thr_gc_fixed$thresholds %>%
      mutate(stage = paste0("gc(", gc_metric_for_gate, ")"),
             threshold_mode = "quantile"),
    thr_frip_fixed$thresholds %>%
      mutate(stage = "frip",
             threshold_mode = "fixed_abs")   # FRIP explicitly marked as fixed
  )

  write.csv(
    thr_final_sample_balanced,
    file.path(outdir, "FINAL_thresholds_sampleBalanced.csv"),
    row.names = FALSE
  )

  ## Final retention CSV
  final_ret <- evaluate_retention(qc, keep_final_sample_balanced, fail_frac_threshold)
  write.csv(final_ret, file.path(outdir, "FINAL_retention_sampleBalanced.csv"), row.names = FALSE)

  ## ============================================================
  ## MAIN QC PDF (panels + Lorenz)
  ## ============================================================
  if (isTRUE(make_main_qc_pdf)) {

    thr_depth_df <- thr_depth_fixed$thresholds %>%
      select(resolution, threshold) %>% rename(depth_thr = threshold) %>%
      mutate(resolution = factor(resolution, levels = levels(qc$resolution)))

    thr_noise_df <- thr_noise_fixed$thresholds %>%
      select(resolution, threshold) %>% rename(noise_thr = threshold) %>%
      mutate(resolution = factor(resolution, levels = levels(qc$resolution)))

    thr_gc_df <- thr_gc_fixed$thresholds %>%
      select(resolution, threshold) %>% rename(gc_thr = threshold) %>%
      mutate(resolution = factor(resolution, levels = levels(qc$resolution)))

    thr_frip_df <- thr_frip_fixed$thresholds %>%
      select(resolution, threshold) %>% rename(frip_thr = threshold) %>%
      mutate(resolution = factor(resolution, levels = levels(qc$resolution)))

    qc_plot <- qc %>%
      mutate(
        keep_depth = keep_depth_fixed,
        keep_noise = keep_noise_fixed,
        keep_gc    = keep_gc_fixed,
        keep_dng   = keep_dng_fixed,
        keep_final = keep_final_sample_balanced
      )

    p_depth <- ggplot(qc_plot, aes(x = sample, y = depthX_assigned)) +
      geom_violin(scale = "width", trim = TRUE) +
      geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.5) +
      facet_wrap(~ resolution, scales = "free_y", nrow = 1) +
      geom_hline(data = thr_depth_df, aes(yintercept = depth_thr), linetype = 2, linewidth = 0.7) +
      scale_y_log10() +
      labs(title = "A  Depth per cell (min threshold; per resolution)",
           x = NULL, y = "depthX_assigned (log10)") +
      theme_qc(10)

    p_frip <- ggplot(qc_plot, aes(x = sample, y = FRIP)) +
      geom_violin(scale = "width", trim = TRUE) +
      geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.5) +
      facet_wrap(~ resolution, scales = "free_y", nrow = 1) +
      geom_hline(data = thr_frip_df, aes(yintercept = frip_thr), linetype = 2, linewidth = 0.7) +
      labs(title = "B  FRIP per cell (HiPSD: high FRIP = incomplete depletion; max threshold)",
           x = NULL, y = "FRIP (higher = worse)") +
      theme_qc(10)

    p_noise <- ggplot(qc_plot, aes(x = depthX_assigned, y = .data[[noise_metric_for_gate]])) +
      geom_point(aes(color = keep_dng), size = 0.55, alpha = 0.6) +
      facet_wrap(~ resolution, scales = "free", nrow = 1) +
      geom_vline(data = thr_depth_df, aes(xintercept = depth_thr), linetype = 2, linewidth = 0.6) +
      geom_hline(data = thr_noise_df, aes(yintercept = noise_thr), linetype = 2, linewidth = 0.6) +
      scale_x_log10() +
      labs(title = paste0("C  Noise vs depth (mode=", qc_metric_mode, "; coloring=pass depth+noise+GC)"),
           x = "depthX_assigned (log10)", y = noise_metric_for_gate,
           color = "Pass depth+noise+GC") +
      theme_qc(10)

    p_gc <- ggplot(qc_plot, aes(x = sample, y = .data[[gc_metric_for_gate]])) +
      geom_violin(scale = "width", trim = TRUE) +
      geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.5) +
      facet_wrap(~ resolution, scales = "free_y", nrow = 1) +
      geom_hline(data = thr_gc_df, aes(yintercept = gc_thr), linetype = 2, linewidth = 0.7) +
      labs(title = paste0("D  GC bias metric (mode=", qc_metric_mode, "; max threshold; per resolution)"),
           x = NULL, y = gc_metric_for_gate) +
      theme_qc(10)

    ## Cumulative retention bars (denominator = original BEFORE)
    ret_stage <- qc_plot %>%
      ungroup() %>%
      group_by(sample, resolution) %>%
      summarise(
        n_before = n(),
        frac_before = 1,
        frac_after_depth = sum(keep_depth, na.rm = TRUE) / n_before,
        frac_after_depth_noise_gc = sum(keep_dng, na.rm = TRUE) / n_before,
        frac_after_all = sum(keep_final, na.rm = TRUE) / n_before,
        .groups = "drop"
      ) %>%
      select(sample, resolution, frac_before, frac_after_depth, frac_after_depth_noise_gc, frac_after_all) %>%
      pivot_longer(-c(sample, resolution), names_to = "stage", values_to = "frac_kept") %>%
      mutate(
        stage = recode(stage,
          frac_before = "BEFORE",
          frac_after_depth = "AFTER_DEPTH",
          frac_after_depth_noise_gc = "AFTER_DEPTH+NOISE+GC",
          frac_after_all = "FINAL"
        ),
        stage = factor(stage, levels = c("BEFORE","AFTER_DEPTH","AFTER_DEPTH+NOISE+GC","FINAL"))
      )

    p_ret <- ggplot(ret_stage, aes(x = sample, y = frac_kept, fill = stage, group = stage)) +
      geom_col(position = position_dodge2(width = 0.8, preserve = "single"), width = 0.75) +
      facet_wrap(~ resolution, nrow = 1) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(title = "E  Cumulative QC retention (fraction of original BEFORE)",
           x = NULL, y = "Fraction kept",
           fill = "Stage") +
      theme_qc(10) +
      theme(legend.position = "right",
            legend.direction = "vertical",
            legend.box = "vertical") +
      guides(fill = guide_legend(ncol = 1))

    page1 <- (p_depth / p_frip / p_noise / p_gc / p_ret) +
      plot_layout(ncol = 1, heights = c(1.0, 1.0, 1.2, 1.0, 1.1), guides = "collect") +
      plot_annotation(
        title = paste0("HiPSD-seq QC overview (all resolutions; sample-balanced thresholds; mode=", qc_metric_mode, ")"),
        theme = theme(plot.title = element_text(face = "bold", size = 14))
      )

    ## Lorenz curves BEFORE vs FINAL
    lorenz_rows <- list()
    log_rows <- list()
    set.seed(1)

    for (s in levels(qc_plot$sample)) {
      for (res in levels(qc_plot$resolution)) {

        sce_path <- file.path(sce_base, s, res, sprintf("%s_%s_no_knn_pca.rds", s, res))
        if (!file.exists(sce_path)) {
          log_rows[[length(log_rows)+1L]] <- data.frame(sample=s, resolution=res, msg="SCE missing")
          next
        }
        sce <- readRDS(sce_path)
        if (!inherits(sce, "SingleCellExperiment")) {
          log_rows[[length(log_rows)+1L]] <- data.frame(sample=s, resolution=res, msg="Not an SCE")
          next
        }
        if (!assay_name_lorenz %in% SummarizedExperiment::assayNames(sce)) {
          log_rows[[length(log_rows)+1L]] <- data.frame(sample=s, resolution=res, msg=paste0("Assay missing: ", assay_name_lorenz))
          next
        }

        cells_before <- qc_plot %>%
          filter(sample == s, resolution == res) %>%
          pull(cell) %>% intersect(colnames(sce))

        cells_final <- qc_plot %>%
          filter(sample == s, resolution == res, keep_final) %>%
          pull(cell) %>% intersect(colnames(sce))

        if (length(cells_before) < 2) next
        if (length(cells_final) < 2)  next

        if (length(cells_before) > max_cells_before) cells_before <- sample(cells_before, max_cells_before)
        if (length(cells_final)  > max_cells_final)  cells_final  <- sample(cells_final,  max_cells_final)

        mat_b <- SummarizedExperiment::assay(sce, assay_name_lorenz)[, cells_before, drop = FALSE]
        mat_f <- SummarizedExperiment::assay(sce, assay_name_lorenz)[, cells_final,  drop = FALSE]

        cb <- lorenz_summary_median(mat_b, p_grid)
        cf <- lorenz_summary_median(mat_f, p_grid)
        if (is.null(cb) || is.null(cf)) next

        cb$sample <- s; cb$resolution <- res; cb$stage <- "BEFORE"
        cf$sample <- s; cf$resolution <- res; cf$stage <- "FINAL"
        lorenz_rows[[length(lorenz_rows)+1L]] <- cb
        lorenz_rows[[length(lorenz_rows)+1L]] <- cf
      }
    }

    lorenz_df <- dplyr::bind_rows(lorenz_rows)
    if (!nrow(lorenz_df)) {
      warning("No Lorenz curves created for mode=", qc_metric_mode)
      p_lorenz <- ggplot() + theme_void() + ggtitle("Lorenz curves: none created")
    } else {
      lorenz_df <- lorenz_df %>%
        mutate(
          sample = factor(sample, levels = levels(qc_plot$sample)),
          resolution = factor(resolution, levels = levels(qc_plot$resolution)),
          stage = factor(stage, levels = c("BEFORE","FINAL"))
        )

      p_lorenz <- ggplot(lorenz_df, aes(x = p, y = L, color = stage)) +
        geom_line(linewidth = 0.9) +
        geom_abline(slope = 1, intercept = 0, linetype = 2) +
        facet_grid(resolution ~ sample) +
        coord_equal() +
        theme_bw(base_size = 9) +
        theme(panel.grid = element_blank(),
              legend.position = "bottom") +
        labs(
          title = paste0("Lorenz curves BEFORE vs FINAL (mode=", qc_metric_mode, ")"),
          subtitle = paste0("Assay: ", assay_name_lorenz, " (raw bin counts). Closer to diagonal = more uniform coverage."),
          x = "Cumulative fraction of genomic bins",
          y = "Cumulative fraction of reads",
          color = NULL
        )
    }

    pdf_file <- file.path(outdir, paste0("FIG_QC_MAIN_allRes_sample_balanced_WITH_GC_", qc_metric_mode, ".pdf"))
    pdf(pdf_file, width = 20, height = 15)
    print(page1)
    print(p_lorenz)
    dev.off()

    message("Saved main QC figure PDF: ", normalizePath(pdf_file))
  }

  cat("\nMODE QC DONE: ", qc_metric_mode, "\n")
}

cat("\nQC DONE for both modes.\n")

## ===========================================================
## HEATMAPS (SEPARATE STEP AT END)
## ===========================================================
if (isTRUE(make_heatmaps_at_end)) {

  if (length(keep_store) == 0) stop("keep_store is empty; QC must run before heatmaps.")

  for (qc_metric_mode in names(keep_store)) {

    message("\n==============================\nHEATMAP STEP | MODE: ", qc_metric_mode, "\n==============================\n")

    outdir <- file.path(outdir_base, paste0("_QC_sequential_HiPSD_with_gc_", qc_metric_mode))

    keep_depth_fixed <- keep_store[[qc_metric_mode]]$keep_depth
    keep_dng_fixed   <- keep_store[[qc_metric_mode]]$keep_dng
    keep_final_fixed <- keep_store[[qc_metric_mode]]$keep_final

    ## stage mapping for heatmaps
    stage_names <- c("AFTER_DEPTH", "AFTER_DEPTH_NOISE_GC", "FINAL")

    get_keep_vector <- function(stage_name) {
      if (stage_name == "AFTER_DEPTH") return(keep_depth_fixed)
      if (stage_name == "AFTER_DEPTH_NOISE_GC") return(keep_dng_fixed)
      if (stage_name == "FINAL") return(keep_final_fixed)
      stop("Unknown stage: ", stage_name)
    }

    samples_to_run <- levels(qc_base$sample)
    if (!is.null(only_samples)) samples_to_run <- intersect(samples_to_run, only_samples)

    resolutions_to_run <- levels(qc_base$resolution)
    if (!is.null(only_resolutions)) resolutions_to_run <- intersect(resolutions_to_run, only_resolutions)

    for (s in samples_to_run) {
      for (res in resolutions_to_run) {

        sub <- qc_base %>% filter(sample == s, resolution == res)
        if (!nrow(sub)) next

        sce_path <- file.path(sce_base, s, res, sprintf("%s_%s_no_knn_pca.rds", s, res))
        if (!file.exists(sce_path)) {
          message("SCE not found, skipping: ", sce_path)
          next
        }

        sce <- readRDS(sce_path)
        if (!inherits(sce, "SingleCellExperiment")) {
          message("Not a SingleCellExperiment, skipping: ", sce_path)
          next
        }

        outd <- file.path(outdir, "HEATMAPS", s, res)
        dir.create(outd, showWarnings = FALSE, recursive = TRUE)

        pdf_file <- file.path(outd, sprintf("%s_%s_heatmaps_SEQUENTIAL_sample_balanced_WITH_GC_%s.pdf", s, res, qc_metric_mode))
        pdf(pdf_file, width = 10, height = 9)

        ## BEFORE
        tryCatch({
          ht0 <- copykit::plotHeatmap(
            sce,
            label       = c("reads_assigned_bins"),
            order_cells = "hclust",
            col         = col_fun,
            n_threads   = n_threads_heatmap
          )
          draw_heatmap_with_title(ht0, sprintf("%s | %s | BEFORE | N=%d | mode=%s", s, res, ncol(sce), qc_metric_mode))
        }, error = function(e) {
          grid::grid.newpage()
          grid::grid.text(conditionMessage(e), x = 0.5, y = 0.5)
        })

        ## AFTER stages
        for (stage in stage_names) {

          keep_vec <- get_keep_vector(stage)

          sub_stage <- qc_base %>%
            mutate(.keep_stage = keep_vec) %>%
            filter(sample == s, resolution == res)

          keep_cells <- intersect(sub_stage$cell[sub_stage$.keep_stage], colnames(sce))

          if (length(keep_cells) >= 2) {
            sce_sub <- sce[, keep_cells, drop = FALSE]
            tryCatch({
              ht <- copykit::plotHeatmap(
                sce_sub,
                label       = c("reads_assigned_bins"),
                order_cells = "hclust",
                col         = col_fun,
                n_threads   = n_threads_heatmap
              )
              draw_heatmap_with_title(
                ht,
                sprintf("%s | %s | %s | N=%d | mode=%s", s, res, stage, ncol(sce_sub), qc_metric_mode)
              )
            }, error = function(e) {
              grid::grid.newpage()
              grid::grid.text(conditionMessage(e), x = 0.5, y = 0.5)
            })
          } else {
            grid::grid.newpage()
            grid::grid.text(
              sprintf("%s | %s | %s | mode=%s\n<2 cells kept>", s, res, stage, qc_metric_mode),
              x = 0.5, y = 0.5
            )
          }
        }

        dev.off()
        message("Saved heatmaps: ", normalizePath(pdf_file))
      }
    }
  }

  cat("\nHEATMAP STEP DONE (both modes).\n")
}

cat("\nALL DONE.\n")

## ===========================================================
## SAVE OUTPUTS FOR DOWNSTREAM USE (RDS)
## ===========================================================
qc_results_rds <- file.path(outdir_base, "qc_results_keepStore_base_twoModes.rds")

qc_run_meta <- list(
  date = as.character(Sys.time()),
  samples_hips = samples_hips,
  resolutions = resolutions,
  fail_frac_threshold = fail_frac_threshold,
  q_selected = list(
    q_depth_selected = q_depth_selected,
    q_noise_selected = q_noise_selected,
    q_gc_selected    = q_gc_selected,
    q_frip_selected  = NA_real_   # not used anymore
  ),
  frip_settings = list(
    mode   = "fixed_abs",
    cutoff = if (exists("frip_fixed_threshold")) frip_fixed_threshold else 2.5
  ),
  modes = qc_metric_modes_to_run
)

## Save what's needed downstream:
##   qc_base    : per-cell table (sample/res/cell + original metrics)
##   keep_store : logical vectors aligned to qc_base rows (per mode)
##   thr_store  : thresholds per stage/mode
##   qc_run_meta: provenance
saveRDS(
  list(
    qc_base    = qc_base,
    keep_store = keep_store,
    thr_store  = thr_store,
    qc_run_meta = qc_run_meta
  ),
  qc_results_rds
)

message("Saved QC outputs for downstream use: ", normalizePath(qc_results_rds))
