## ============================================================================
## CopyKit QC (FRIP + Lorenz + per-cell metrics) across samples x resolutions
## ----------------------------------------------------------------------------
##
## Starting from the preprocess_multiRes .rds objects (preprocess_one_sample.R),
## computes an extended per-cell QC table (coverage/depth, uniformity, MAPD,
## autocorrelation, GC bias, integer-CN composition, seg.sd, silhouette, FRIP)
## plus Lorenz curves, per (sample, resolution), then a combined QC table.
##
## Usage:
##   COPYKIT_SAMPLES=copykit_samples.tsv Rscript qc_frip_lorenz.R
## ============================================================================

suppressPackageStartupMessages({
  library(copykit)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(ineq)
  library(matrixStats)
  library(cluster)
  library(dplyr)
})

## CopyKit custom library (optional): set COPYKIT_LIBPATH to prepend it
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

## ---------- config ----------
## Sample sheet (tab-separated). Columns used here: sampleid, read_len,
## atac_metrics. atac_metrics = path to the cellranger ATAC per-barcode metrics
## CSV (singlecell.csv / per_barcode_metrics.csv); leave blank to skip FRIP.
samples_tsv <- Sys.getenv("COPYKIT_SAMPLES", "copykit_samples.tsv")
samples_df  <- read.delim(samples_tsv, stringsAsFactors = FALSE)

samples     <- samples_df$sampleid
resolutions <- c("220kb", "500kb", "1Mb")

## per-sample read length (bp); default 100 where absent/blank
read_len_by_sample <- setNames(
  ifelse(is.na(samples_df$read_len) | samples_df$read_len == "",
         100, as.numeric(samples_df$read_len)),
  samples_df$sampleid
)

## per-sample ATAC metrics file for FRIP ("" / NA -> skip FRIP)
atac_metrics_by_sample <- setNames(
  if ("atac_metrics" %in% names(samples_df)) samples_df$atac_metrics
  else rep(NA_character_, nrow(samples_df)),
  samples_df$sampleid
)

## base paths (relative to working dir; override via env)
preproc_base <- Sys.getenv("PREPROC_BASE", file.path(getwd(), "preprocess_multiRes"))
qc_base      <- Sys.getenv("QC_BASE",      file.path(getwd(), "qc_multiRes"))
dir.create(qc_base, showWarnings = FALSE, recursive = TRUE)

## genome parameters
hg38_effbp <- 2.9e9    # effective genome size
paired     <- TRUE
clone_col  <- "subclones"

## ---------- helpers ----------
.safe_as_matrix <- function(x) if (is.matrix(x)) x else as.matrix(x)

get_clone_factor <- function(x, clone_col) {
  sub <- colData(x)[[clone_col]]
  droplevels(factor(sub))
}

## ---- MAPD helper (log2 ratios / logr / smoothed_bincounts) ----
compute_mapd <- function(sce) {
  log_mat <- NULL
  src <- NULL

  if ("ratios" %in% assayNames(sce)) {
    log_mat <- log2(assay(sce, "ratios"))
    src <- "log2(ratios)"
  } else if ("logr" %in% assayNames(sce)) {
    log_mat <- assay(sce, "logr")
    src <- "logr"
  } else if ("smoothed_bincounts" %in% assayNames(sce)) {
    log_mat <- log2(assay(sce, "smoothed_bincounts") + 1e-6)
    src <- "log2(smoothed_bincounts)"
  } else {
    warning("No suitable assay found for MAPD (ratios/logr/smoothed_bincounts). Returning NA.")
    return(rep(NA_real_, ncol(sce)))
  }

  message("    Computing MAPD using: ", src)

  L   <- .safe_as_matrix(log_mat)
  chr <- as.character(seqnames(rowRanges(sce)))

  mapd_vec <- vapply(seq_len(ncol(L)), function(j) {
    v <- L[, j]
    by_chr <- split(v, chr)
    vals <- unlist(lapply(by_chr, function(x) {
      x <- as.numeric(x)
      x <- x[is.finite(x)]
      if (length(x) < 3) return(NULL)
      abs(diff(x))
    }))
    if (!length(vals)) return(NA_real_)
    median(vals, na.rm = TRUE)
  }, numeric(1))

  mapd_vec
}

## ---- QDNAseq-style per-segment seg.sd ----
compute_seg_sd_per_segment <- function(
  sce,
  base_assay   = NULL,
  seg_assay    = "segment_ratios",
  round_digits = 3
) {
  if (is.null(base_assay)) {
    if ("ratios" %in% assayNames(sce)) {
      base_assay <- "ratios"
    } else if ("smoothed_bincounts" %in% assayNames(sce)) {
      base_assay <- "smoothed_bincounts"
    } else if ("bincounts" %in% assayNames(sce)) {
      base_assay <- "bincounts"
    } else {
      stop("Could not find a suitable bin-level assay (ratios/smoothed_bincounts/bincounts).")
    }
  }
  if (!(seg_assay %in% assayNames(sce))) {
    stop("seg_assay ", seg_assay, " not found in sce.")
  }

  X <- assay(sce, base_assay)
  S <- assay(sce, seg_assay)
  if (!is.matrix(X)) X <- as.matrix(X)
  if (!is.matrix(S)) S <- as.matrix(S)
  stopifnot(all(dim(X) == dim(S)))

  rr   <- rowRanges(sce)
  chr  <- as.character(seqnames(rr))
  st   <- start(rr)
  en   <- end(rr)

  seg_list <- vector("list", length = 0L)
  idx_seg  <- 1L

  for (j in seq_len(ncol(sce))) {
    seg_vals <- S[, j]
    x_vals   <- X[, j]

    r <- rle(round(seg_vals, round_digits))
    seg_end   <- cumsum(r$lengths)
    seg_start <- c(1L, head(seg_end, -1L) + 1L)

    for (k in seq_along(r$lengths)) {
      idx <- seg_start[k]:seg_end[k]
      v   <- as.numeric(x_vals[idx])
      v   <- v[is.finite(v)]
      if (length(v) < 2) next

      seg_list[[idx_seg]] <- data.frame(
        cell      = colnames(sce)[j],
        chr       = chr[seg_start[k]],
        start_bp  = st[seg_start[k]],
        end_bp    = en[seg_end[k]],
        n_bins    = length(idx),
        seg_mean  = mean(v, na.rm = TRUE),
        seg_sd    = sd(v,   na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      idx_seg <- idx_seg + 1L
    }
  }

  seg_df <- do.call(rbind, seg_list)
  seg_df
}

## ---- Lorenz curves (all cells + aggregate) ----
plot_all_lorenz <- function(sce,
                            assay_in = "smoothed_bincounts",
                            out_pdf  = file.path(getwd(), "lorenz_all_cells.pdf"),
                            n_per_page = 25,
                            order_by   = c("gini","depth","none"),
                            sample_max = NULL,
                            depth_equalize = FALSE,
                            seed = 17) {
  order_by <- match.arg(order_by)
  A <- assay(sce, assay_in)
  if (!is.matrix(A)) A <- as.matrix(A)
  colnames(A) <- if (!is.null(colnames(sce))) colnames(sce) else paste0("cell", seq_len(ncol(A)))

  if (depth_equalize) {
    set.seed(seed)
    tot <- colSums(A)
    tgt <- floor(min(tot[is.finite(tot)]))
    for (j in seq_len(ncol(A))) {
      if (tot[j] > tgt && tot[j] > 0) {
        p <- A[, j] / tot[j]; p[!is.finite(p)] <- 0
        s <- sum(p); if (s > 0) p <- p / s
        A[, j] <- as.vector(rmultinom(1, size = tgt, prob = p))
      }
    }
  }

  depth <- colSums(A)
  gini  <- apply(A, 2, function(v) ineq::Gini(as.numeric(v)))
  ord   <- seq_len(ncol(A))
  if (order_by == "gini")  ord <- order(gini,  decreasing = TRUE, na.last = NA)
  if (order_by == "depth") ord <- order(depth, decreasing = TRUE, na.last = NA)

  if (!is.null(sample_max) && length(ord) > sample_max) {
    ord <- ord[seq_len(sample_max)]
  }
  A     <- A[, ord, drop = FALSE]
  gini  <- gini[ord]
  depth <- depth[ord]
  labs  <- colnames(A)

  k    <- n_per_page
  side <- max(1L, as.integer(sqrt(k)))
  mf   <- c(side, ceiling(k/side))

  pdf(out_pdf, width = 12, height = 11)
  n <- ncol(A); i <- 1L
  while (i <= n) {
    par(mfrow = mf, mar = c(3.5, 3.5, 2.2, 1.0))
    for (p in 1:(mf[1]*mf[2])) {
      if (i > n) { plot.new(); next }
      v <- as.numeric(A[, i]); v[!is.finite(v)] <- 0
      lc <- ineq::Lc(v); class(lc) <- "Lc"
      plot(lc,
           xlab = "Cumulative bins",
           ylab = "Cumulative reads",
           main = sprintf("%s\nGini=%.3f  Reads=%.1fM",
                          labs[i], gini[i], depth[i]/1e6))
      abline(0, 1, lty = 2)
      i <- i + 1L
    }
  }
  dev.off()

  ## aggregate Lorenz
  grid_x  <- seq(0, 1, length.out = 1001)
  agg_mat <- matrix(NA_real_, nrow = length(grid_x), ncol = ncol(A))
  for (j in seq_len(ncol(A))) {
    v <- as.numeric(A[, j]); v[!is.finite(v)] <- 0
    lc <- ineq::Lc(v)
    agg_mat[, j] <- approx(x = lc$p, y = lc$L, xout = grid_x,
                           ties = "ordered", rule = 2)$y
  }
  mu  <- rowMeans(agg_mat, na.rm = TRUE)
  qlo <- apply(agg_mat, 1, function(x) stats::quantile(x, 0.05, na.rm = TRUE))
  qhi <- apply(agg_mat, 1, function(x) stats::quantile(x, 0.95, na.rm = TRUE))

  out_pdf2 <- sub("\\.pdf$", "_aggregate.pdf", out_pdf)
  pdf(out_pdf2, width = 6, height = 5)
  plot(grid_x, mu, type = "l", lwd = 2,
       xlab = "Cumulative bins", ylab = "Cumulative reads",
       main = sprintf("Aggregate Lorenz (n=%d%s)", ncol(A),
                      if (depth_equalize) ", depth-equalized" else ""))
  abline(0, 1, lty = 2)
  polygon(c(grid_x, rev(grid_x)), c(qlo, rev(qhi)),
          border = NA, col = grDevices::adjustcolor("grey70", alpha.f = 0.6))
  lines(grid_x, mu, lwd = 2)
  legend("topleft", bty = "n",
         legend = c("Mean Lorenz", "5-95% band", "Equality"),
         lwd = c(2, NA, 1), lty = c(1, NA, 2),
         pch = c(NA, 15, NA), pt.cex = 2,
         col = c("black", grDevices::adjustcolor("grey70", 0.6), "black"))
  dev.off()

  invisible(list(gini = gini, depth = depth, order = labs))
}

## ---------- core QC function for one sample x resolution ----------
run_qc_for_sample_res <- function(
  sample_id,
  resolution,
  read_len_by_sample,
  paired,
  hg38_effbp,
  clone_col,
  qc_base,
  atac_metrics_by_sample
) {
  message("===== QC for sample: ", sample_id,
          " | resolution: ", resolution, " =====")

  rds_path <- file.path(
    preproc_base,
    sample_id,
    resolution,
    sprintf("%s_%s_no_knn_pca.rds", sample_id, resolution)
  )

  if (!file.exists(rds_path)) {
    warning("  RDS not found, skipping: ", rds_path)
    return(NULL)
  }

  sce <- readRDS(rds_path)
  if (!inherits(sce, "SingleCellExperiment")) {
    warning("  Object is not a SingleCellExperiment: ", rds_path)
    return(NULL)
  }

  ## sample-specific read length
  read_len <- as.numeric(read_len_by_sample[sample_id])
  if (is.na(read_len)) {
    stop("No read length defined for sample ", sample_id)
  }
  message("  Using read length = ", read_len, " bp")

  outdir <- file.path(qc_base, sample_id, resolution)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  cd <- as.data.frame(colData(sce))
  cd$cell <- colnames(sce)

  ## ---------- coverage metrics ----------
  cd$assigned_prop <- with(cd, ifelse(reads_total > 0,
                                      reads_assigned_bins / reads_total,
                                      NA_real_))
  n_bins <- nrow(sce)
  cd$reads_per_bin <- cd$reads_assigned_bins / n_bins

  frag_factor <- if (paired) 2 else 1
  cd$depthX_assigned <- (cd$reads_assigned_bins * read_len * frag_factor) / hg38_effbp
  cd$depthX_total    <- (cd$reads_total         * read_len * frag_factor) / hg38_effbp

  ## ---------- uniformity on smoothed_bincounts ----------
  if (!("smoothed_bincounts" %in% assayNames(sce))) {
    stop("Assay 'smoothed_bincounts' not found in sce.")
  }
  A <- .safe_as_matrix(assay(sce, "smoothed_bincounts"))

  .col_stats <- function(v) {
    v <- as.numeric(v)
    v[!is.finite(v)] <- 0
    m  <- mean(v); s2 <- stats::var(v); sdv <- sqrt(s2)
    q  <- stats::quantile(v, c(.05,.10,.90,.95), names = FALSE, type = 7)
    c(mean     = m,
      sd       = sdv,
      cv       = sdv / (m + 1e-12),
      fano     = s2  / (m + 1e-12),
      p90_p10  = q[3] / (q[2] + 1e-12),
      p95_p05  = q[4] / (q[1] + 1e-12))
  }
  stats_mat <- apply(A, 2, .col_stats)
  stats_df  <- data.frame(t(stats_mat), check.names = FALSE)
  stats_df$cell <- colnames(sce)

  ## Gini
  gini_vec <- apply(A, 2, function(v) ineq::Gini(as.numeric(v)))
  stats_df$gini <- as.numeric(gini_vec)

  ## GC residual MAD
  gc_col <- NULL
  for (cand in c("gc", "gc_content", "GC", "GC_content")) {
    if (cand %in% colnames(rowData(sce))) { gc_col <- cand; break }
  }
  if (!is.null(gc_col)) {
    gc <- as.numeric(rowData(sce)[[gc_col]])
    loess_mad <- apply(A, 2, function(v) {
      v <- as.numeric(v)
      fit <- try(stats::loess(v ~ gc, span = 0.5, degree = 1,
                              family = "symmetric"), silent = TRUE)
      if (inherits(fit, "try-error")) return(NA_real_)
      resid <- v - stats::fitted(fit)
      stats::mad(resid, constant = 1)
    })
    stats_df$gc_loess_mad <- as.numeric(loess_mad)
  } else {
    stats_df$gc_loess_mad <- NA_real_
  }

  ## ---------- merge per-cell QC (base) ----------
  keep_cols <- c("cell",
                 "reads_total","reads_assigned_bins","assigned_prop","reads_per_bin",
                 "depthX_total","depthX_assigned",
                 "overdispersion","percentage_duplicates","breakpoint_count")
  have_cols <- intersect(keep_cols, c("cell", colnames(cd)))

  qc_cell <- cbind(
    cd[, have_cols, drop = FALSE],
    stats_df[, setdiff(colnames(stats_df), "cell"), drop = FALSE]
  )

  ## ---------- MAPD ----------
  qc_cell$MAPD <- compute_mapd(sce)

  ## ---------- Autocorrelation (lag-1) on raw bincounts ----------
  if ("bincounts" %in% assayNames(sce)) {
    A_raw <- .safe_as_matrix(assay(sce, "bincounts"))
    chr <- as.character(seqnames(rowRanges(sce)))
    lag1 <- function(v) {
      v <- as.numeric(v); v[!is.finite(v)] <- 0
      if (length(v) < 3) return(NA_real_)
      stats::cor(v[-length(v)], v[-1], use = "pairwise.complete.obs")
    }
    ac_lag1 <- vapply(seq_len(ncol(A_raw)), function(j) {
      by_chr <- split(A_raw[, j], chr)
      stats::median(vapply(by_chr, lag1, numeric(1)), na.rm = TRUE)
    }, numeric(1))
    qc_cell$autocorr_lag1 <- ac_lag1
  } else {
    qc_cell$autocorr_lag1 <- NA_real_
  }

  ## ---------- GC bias correlation + weighted mean GC ----------
  gc_col2 <- NULL
  for (cand in c("gc","gc_content","GC","GC_content"))
    if (cand %in% colnames(rowData(sce))) { gc_col2 <- cand; break }

  qc_cell$gc_corr          <- NA_real_
  qc_cell$gc_mean_weighted <- NA_real_

  if (!is.null(gc_col2)) {
    gc2 <- as.numeric(rowData(sce)[[gc_col2]])

    if (exists("A_raw")) {
      gc_cor <- apply(A_raw, 2, function(v)
        suppressWarnings(stats::cor(as.numeric(v), gc2,
                                    use = "pairwise.complete.obs")))
      qc_cell$gc_corr <- as.numeric(gc_cor)
    }

    base_for_gc <- NULL
    if ("ratios" %in% assayNames(sce)) {
      base_for_gc <- assay(sce, "ratios")
    } else if ("smoothed_bincounts" %in% assayNames(sce)) {
      base_for_gc <- assay(sce, "smoothed_bincounts")
    } else if ("bincounts" %in% assayNames(sce)) {
      base_for_gc <- assay(sce, "bincounts")
    }
    if (!is.null(base_for_gc)) {
      R_gc <- .safe_as_matrix(base_for_gc)  # bins x cells
      gc_mean_cell <- apply(R_gc, 2, function(w) {
        w <- as.numeric(w)
        ok <- is.finite(w) & is.finite(gc2)
        if (sum(ok) < 10) return(NA_real_)
        sum(w[ok] * gc2[ok]) / sum(w[ok])
      })
      qc_cell$gc_mean_weighted <- gc_mean_cell
    }
  }

  ## ---------- Integer CN composition / entropy / segments_per_mb ----------
  qc_cell$frac_diploid    <- NA_real_
  qc_cell$cnv_burden_bp   <- NA_real_
  qc_cell$integer_entropy <- NA_real_
  qc_cell$segments_per_mb <- NA_real_

  if ("integer" %in% assayNames(sce)) {
    I <- .safe_as_matrix(assay(sce, "integer"))
    bin_w <- as.numeric(width(rowRanges(sce)))

    qc_cell$frac_diploid   <- colMeans(I == 2, na.rm = TRUE)
    qc_cell$cnv_burden_bp  <- colSums((I != 2) * bin_w, na.rm = TRUE)

    ent <- apply(I, 2, function(v) {
      v <- v[is.finite(v)]
      p <- prop.table(table(v))
      -sum(p * log2(p + 1e-12))
    })
    qc_cell$integer_entropy <- as.numeric(ent)

    run_count <- function(x) {
      x <- as.integer(x)
      sum(c(1L, x[-1L] != x[-length(x)]), na.rm = TRUE)
    }
    runs <- apply(I, 2, run_count)
    genome_mb <- sum(as.numeric(width(rowRanges(sce)))) / 1e6
    qc_cell$segments_per_mb <- runs / genome_mb
  }

  ## ---------- seg.sd from segment_ratios + QDNA-style seg.sd ----------
  qc_cell$seg_sd_median <- NA_real_
  qc_cell$seg_sd_mean   <- NA_real_

  if ("segment_ratios" %in% assayNames(sce)) {
    S0 <- assay(sce, "segment_ratios")
    seg_sd  <- apply(S0, 2, sd,  na.rm = TRUE)
    seg_var <- apply(S0, 2, var, na.rm = TRUE)

    colData(sce)$segratio_sd_across_segments  <- seg_sd
    colData(sce)$segratio_var_across_segments <- seg_var

    seg_df <- compute_seg_sd_per_segment(
      sce,
      base_assay   = NULL,
      seg_assay    = "segment_ratios",
      round_digits = 3
    )

    seg_by_cell <- aggregate(seg_sd ~ cell, data = seg_df,
                             FUN = function(x) c(median = median(x, na.rm = TRUE),
                                                 mean   = mean(x,   na.rm = TRUE)))
    seg_by_cell$seg_sd_median <- seg_by_cell$seg_sd[, "median"]
    seg_by_cell$seg_sd_mean   <- seg_by_cell$seg_sd[, "mean"]
    seg_by_cell$seg_sd <- NULL

    idx <- match(qc_cell$cell, seg_by_cell$cell)
    qc_cell$seg_sd_median[!is.na(idx)] <- seg_by_cell$seg_sd_median[idx[!is.na(idx)]]
    qc_cell$seg_sd_mean[!is.na(idx)]   <- seg_by_cell$seg_sd_mean[idx[!is.na(idx)]]

    write.csv(seg_df,
              file = file.path(outdir, "seg_sd_per_segment.csv"),
              row.names = FALSE)
  }

  ## ---------- silhouette on PCA (original subclones) ----------
  sil_vals <- rep(NA_real_, nrow(qc_cell))
  if (clone_col %in% colnames(colData(sce)) &&
      "PCA" %in% reducedDimNames(sce)) {
    emb  <- as.matrix(reducedDim(sce, "PCA"))
    labs <- droplevels(colData(sce)[[clone_col]])
    if (ncol(emb) >= 2 && length(unique(labs)) > 1) {
      d   <- stats::dist(emb[, 1:min(10, ncol(emb)), drop = FALSE])
      sil <- cluster::silhouette(as.integer(labs), d)
      names_sil <- rownames(emb)
      sil_vals[match(names_sil, qc_cell$cell)] <- sil[, "sil_width"]
    }
  }
  qc_cell$silhouette <- sil_vals

  ## ---------- FRIP (when an ATAC metrics file is provided for the sample) ----------
  qc_cell$FRIP <- NA_real_

  metrics_file <- atac_metrics_by_sample[[sample_id]]
  do_frip <- !is.null(metrics_file) && !is.na(metrics_file) && nzchar(metrics_file)

  if (do_frip) {
    message("  Computing FRIP for sample ", sample_id, " ...")

    if (!file.exists(metrics_file)) {
      warning("  ATAC metrics file not found for ", sample_id, ": ", metrics_file,
              " - skipping FRIP.")
    } else {
      metrics <- try(read.csv(metrics_file, header = TRUE, stringsAsFactors = FALSE),
                     silent = TRUE)
      if (!inherits(metrics, "try-error")) {
        total_candidates <- c("passed_filters", "atac_fragments",
                              "fragments", "fragment_count")
        peaks_candidates <- c("peak_region_fragments", "atac_peak_region_fragments",
                              "fragments_in_peaks")
        total_col <- intersect(total_candidates, colnames(metrics))[1]
        peaks_col <- intersect(peaks_candidates, colnames(metrics))[1]

        if (!is.na(total_col) && !is.na(peaks_col) &&
            "barcode" %in% colnames(metrics)) {
          metrics$total_frags    <- metrics[[total_col]]
          metrics$frags_in_peaks <- metrics[[peaks_col]]

          metrics_bc     <- metrics$barcode
          metrics_bc_no1 <- sub("-1$", "", metrics_bc)

          ck_cells  <- colnames(sce)
          ck_bc     <- sub("\\.filtered\\.sorted$", "", ck_cells)
          ck_bc_no1 <- sub("-1$", "", ck_bc)

          mtch <- match(ck_bc, metrics_bc)
          need2 <- is.na(mtch)
          mtch[need2] <- match(ck_bc_no1[need2], metrics_bc_no1)

          colData(sce)$total_frags    <- metrics$total_frags[mtch]
          colData(sce)$frags_in_peaks <- metrics$frags_in_peaks[mtch]

          FRIP <- (colData(sce)$frags_in_peaks /
                   colData(sce)$total_frags) * 100
          colData(sce)$FRIP <- FRIP

          qc_cell$FRIP <- FRIP[match(qc_cell$cell, colnames(sce))]

          ## simple FRIP plots
          df_atac <- as.data.frame(colData(sce))
          x <- df_atac$total_frags
          y <- df_atac$frags_in_peaks
          cl <- if (clone_col %in% colnames(df_atac)) df_atac[[clone_col]] else NA

          ok  <- is.finite(x) & is.finite(y) & !is.na(cl)
          if (sum(ok) > 1) {
            clk <- droplevels(factor(cl[ok]))
            cols <- rainbow(nlevels(clk)); names(cols) <- levels(clk)

            pdf(file.path(outdir, paste0("frags_in_peaks_vs_total_", clone_col, ".pdf")),
                width = 10, height = 8)
            plot(x[ok], y[ok],
                 pch = 16, cex = 0.6,
                 col = cols[clk],
                 xlab = "Total fragments (passed filters)",
                 ylab = "Fragments in peaks",
                 main = "Fragments in peaks vs total fragments")
            grid()
            legend("topleft",
                   legend = levels(clk),
                   col    = cols,
                   pch    = 16,
                   bty    = "n",
                   title  = clone_col)
            dev.off()
          }

          ok_frip <- is.finite(FRIP) & is.finite(x)
          if (sum(ok_frip) > 1) {
            frip_f <- FRIP[ok_frip]
            x_f    <- x[ok_frip]

            pdf(file.path(outdir, paste0("perc_frags_in_peaks_vs_total_", clone_col, ".pdf")),
                width = 10, height = 8)
            plot(log10(x_f + 1),
                 frip_f,
                 pch = 16, cex = 0.6,
                 xlab = "log10 total fragments",
                 ylab = "FRIP (%)",
                 main = "Percent fragments in peaks vs total fragments")
            grid()
            dev.off()
          }
        } else {
          warning("  Could not auto-detect total/peak fragment columns for FRIP in ", metrics_file)
        }
      } else {
        warning("  Failed to read metrics file for FRIP: ", metrics_file)
      }
    }
  } else {
    message("  Skipping FRIP for sample ", sample_id, " (no atac_metrics).")
  }

  ## ---------- Lorenz curves (all cells + per-subclone) ----------
  message("  Plotting Lorenz curves ...")
  plot_all_lorenz(
    sce,
    assay_in      = "smoothed_bincounts",
    out_pdf       = file.path(outdir, "lorenz_all_cells.pdf"),
    n_per_page    = 25,
    order_by      = "gini",
    sample_max    = NULL,
    depth_equalize = FALSE
  )

  ## per-subclone Lorenz (if clone_col exists)
  if (clone_col %in% colnames(colData(sce))) {
    sub_all <- get_clone_factor(sce, clone_col)
    for (cl in levels(sub_all)) {
      message("    Lorenz for subclone: ", cl)
      sce_cl <- sce[, sub_all == cl]
      out_pdf_cl <- file.path(outdir,
                              sprintf("lorenz_all_cells_%s_%s.pdf", clone_col, cl))
      plot_all_lorenz(
        sce_cl,
        assay_in      = "smoothed_bincounts",
        out_pdf       = out_pdf_cl,
        n_per_page    = 25,
        order_by      = "gini",
        sample_max    = NULL,
        depth_equalize = FALSE
      )
    }
  }

  ## ---------- add sample + resolution columns ----------
  qc_cell$sample     <- sample_id
  qc_cell$resolution <- resolution

  ## ---------- save per-sample x res QC ----------
  write.csv(qc_cell,
            file = file.path(outdir, "qc_per_cell_extended.csv"),
            row.names = FALSE)
  saveRDS(qc_cell,
          file = file.path(outdir, "qc_per_cell_extended.rds"))

  ## quick global medians text
  num_cols_all <- names(qc_cell)[vapply(qc_cell, is.numeric, logical(1))]
  med_lines <- c(
    sprintf("== Global medians for %s (%s) ==", sample_id, resolution),
    sprintf("n_cells_total: %d", nrow(qc_cell))
  )
  for (nm in sort(num_cols_all)) {
    x <- qc_cell[[nm]]
    n_non_na <- sum(is.finite(x))
    if (n_non_na == 0) next
    med <- median(x, na.rm = TRUE)
    med_lines <- c(
      med_lines,
      sprintf("%-25s median = % .4f   n = %d", nm, med, n_non_na)
    )
  }
  writeLines(med_lines,
             con = file.path(outdir, "global_medians_all_qc.txt"))

  cat("  QC completed for", sample_id, "at", resolution,
      "\n  Output:", normalizePath(outdir), "\n")

  list(sce = sce, qc_cell = qc_cell)
}

## ---------- run QC for all sample x resolution ----------
qc_all_list <- list()

for (s in samples) {
  for (res in resolutions) {
    out <- try(
      run_qc_for_sample_res(
        sample_id          = s,
        resolution         = res,
        read_len_by_sample = read_len_by_sample,
        paired             = paired,
        hg38_effbp         = hg38_effbp,
        clone_col          = clone_col,
        qc_base            = qc_base,
        atac_metrics_by_sample = atac_metrics_by_sample
      ),
      silent = TRUE
    )

    if (inherits(out, "try-error") || is.null(out)) {
      message(">>> QC FAILED or skipped for ", s, " / ", res)
      next
    }

    key <- paste(s, res, sep = "__")
    qc_all_list[[key]] <- out$qc_cell
  }
}

if (!length(qc_all_list)) {
  stop("No QC data collected - check that preprocess_multiRes/*/*_no_knn_pca.rds exist.")
}

qc_all <- dplyr::bind_rows(qc_all_list)

## ---------- save combined QC table across all samples x resolutions ----------
qc_all_csv <- file.path(qc_base, "qc_per_cell_allSamples_multiRes.csv")
qc_all_rds <- file.path(qc_base, "qc_per_cell_allSamples_multiRes.rds")

write.csv(qc_all, qc_all_csv, row.names = FALSE)
saveRDS(qc_all, qc_all_rds)

cat("Collected QC metrics for", nrow(qc_all), "cells across",
    length(unique(qc_all$sample)), "samples and",
    length(unique(qc_all$resolution)), "resolutions.\n",
    "Combined QC table written to:\n  ",
    normalizePath(qc_all_csv), "\n")
