## ============================================================
## tp53_hypergeometric_test.R
##
## TP53 per-cell exact test (hypergeometric):
##   For each cell, tests whether the observed TP53 window loss
##   is enriched given the cell's total autosomal loss burden.
##
## Model:
##   N = total autosomal bins (non-NA)
##   K = bins with CN <= 1 (cell's total loss burden)
##   n = TP53 window bins (~18 at 220kb)
##   k = TP53 window bins with CN <= 1 (observed)
##
##   p = phyper(k-1, K, N-K, n, lower.tail=FALSE)
##     = P(X >= k) where X ~ Hypergeometric(N, K, n)
##
## This is exact, instantaneous, and handles frac_loss=1.0 cells
## correctly. No permutation needed. It is a supporting enrichment
## test (fold enrichment + call rate), NOT the permutation-validated
## TP53 call used for the main CIN figures.
##
## Outputs (per sample + combined), in tp53_hypergeometric_v1/:
##   TP53_hyper_perCell_{SAMPLE}.csv
##   TP53_hyper_allSamples_perCell.csv
##   TP53_hyper_perSample_summary.csv
##
## ------------------------------------------------------------
## CONFIGURATION (environment variables; see per_sample_permutation_test.R
## for the shared conventions across this folder):
##   COPYKIT_LIBPATH      extra .libPaths entry; prepended if set
##   SCDNA_ANALYSIS_DIR   base analysis dir; POST_KNN_DIR / PREPROCESS_DIR /
##                        COPYKIT_SAMPLESHEET default relative to it
##   POST_KNN_DIR         dir with per-sample post-kNN objects; outputs
##                        are written under it
##   PREPROCESS_DIR       dir with pre-kNN objects (PTA fallback)
##   COPYKIT_SAMPLESHEET  TSV with a `sampleid` column; blank `atac_metrics`
##                        marks the non-HiPSD (PTA) sample(s)
##   HIPSD_QC_RDS         sequential-QC keep-store RDS (HiPSD samples)
##   PTA_QC_RDS           per-cell PTA QC RDS (only if the sheet has a PTA sample)
## ------------------------------------------------------------
##
## CLUSTER SUBMISSION (or run interactively -- completes in < 1 min):
##   bsub -q short -n 1 -R "rusage[mem=16000]" \
##        -o tp53_hyper_%J.log \
##        Rscript tp53_hypergeometric_test.R
## ============================================================

options(stringsAsFactors = FALSE)

## Optional project R library (e.g. a shared CopyKit install).
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(IRanges)
  library(dplyr)
  library(readr)
})

## Fix IRanges/dplyr namespace conflicts
count     <- dplyr::count
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise

## ============================================================
## PATHS (environment-overridable; no hardcoded user paths)
## ============================================================

ANALYSIS_DIR   <- Sys.getenv("SCDNA_ANALYSIS_DIR", "/path/to/systematic_analysis")
POST_KNN_DIR   <- Sys.getenv("POST_KNN_DIR",   file.path(ANALYSIS_DIR, "post_knn_q10_frip25"))
PREPROCESS_DIR <- Sys.getenv("PREPROCESS_DIR", file.path(ANALYSIS_DIR, "preprocess_multiRes"))
SAMPLESHEET    <- Sys.getenv("COPYKIT_SAMPLESHEET", file.path(ANALYSIS_DIR, "copykit_samples.tsv"))
HIPSD_QC_RDS   <- Sys.getenv("HIPSD_QC_RDS", "/path/to/qc_results_keepStore_base_twoModes.rds")
PTA_QC_RDS     <- Sys.getenv("PTA_QC_RDS",   "/path/to/qc_pta_perCell.rds")

stopifnot(file.exists(SAMPLESHEET))
stopifnot(file.exists(HIPSD_QC_RDS))

## ============================================================
## SETTINGS
## ============================================================

## Sample set + PTA detection from the shared CopyKit sample sheet:
## a blank `atac_metrics` column marks the non-HiPSD (PTA) sample(s),
## exactly as in the upstream CopyKit steps.
ss <- readr::read_tsv(SAMPLESHEET, show_col_types = FALSE, progress = FALSE)
stopifnot("sampleid" %in% colnames(ss))

samples_all <- as.character(ss$sampleid)

pta_samples <- if ("atac_metrics" %in% colnames(ss)) {
  am <- as.character(ss$atac_metrics)
  as.character(ss$sampleid[is.na(am) | !nzchar(trimws(am))])
} else {
  character(0)
}
hipsd_samples <- setdiff(samples_all, pta_samples)

resolution <- "220kb"

## TP53 locus (hg38) + window definition
tp53_gr            <- GRanges("chr17", IRanges(start = 7661779, end = 7687546))
tp53_window_mb     <- 2
tp53_loss_frac_thr <- 0.5
tp53_mid           <- round((start(tp53_gr) + end(tp53_gr)) / 2)

## Both chr-prefixed and non-prefixed versions -- script auto-selects
tp53_win_chr   <- GRanges("chr17",
                           IRanges(tp53_mid - tp53_window_mb * 1e6,
                                   tp53_mid + tp53_window_mb * 1e6))
tp53_win_nochr <- GRanges("17",
                           IRanges(tp53_mid - tp53_window_mb * 1e6,
                                   tp53_mid + tp53_window_mb * 1e6))

## Output directory
outdir <- file.path(POST_KNN_DIR, "tp53_hypergeometric_v1")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

message("Samples       : ", paste(samples_all, collapse = ", "))
message("PTA sample(s) : ", ifelse(length(pta_samples), paste(pta_samples, collapse = ", "), "none"))
message("Output dir    : ", outdir)
message("Resolution    : ", resolution)

## ============================================================
## HELPER FUNCTIONS
## ============================================================

read_sce_for_sample <- function(sample_id, res, pta_samples = character(0)) {
  rds_final <- file.path(
    POST_KNN_DIR,
    sample_id,
    paste0(sample_id, "_", res),
    sprintf("%s_%s_FINAL_knn_PCA_HC.rds", sample_id, res)
  )
  if (file.exists(rds_final)) return(readRDS(rds_final))

  if (sample_id %in% pta_samples) {
    rds_pre <- file.path(
      PREPROCESS_DIR, sample_id, res,
      sprintf("%s_%s_no_knn_pca.rds", sample_id, res)
    )
    if (!file.exists(rds_pre)) stop("Missing PTA-sample SCE at both paths: ", sample_id)
    return(readRDS(rds_pre))
  }

  stop("SCE not found for sample: ", sample_id, "\nTried: ", rds_final)
}

.get_keep_mask_autosomes <- function(rr, drop_chrY = TRUE) {
  seqs  <- as.character(seqnames(rr))
  autos <- seqs %in% paste0("chr", 1:22) | seqs %in% as.character(1:22)
  chrY  <- seqs %in% c("chrY", "Y", "24")
  keep  <- autos
  if (isTRUE(drop_chrY)) keep <- keep & !chrY
  keep
}

.is_chr_style <- function(rr) {
  any(grepl("^chr", as.character(seqnames(rr))[seq_len(min(200L, length(rr)))]))
}

get_tp53_idx_in_autosomes <- function(rr_aut) {
  tp53_win <- if (.is_chr_style(rr_aut)) tp53_win_chr else tp53_win_nochr
  hits <- findOverlaps(rr_aut, tp53_win, ignore.strand = TRUE)
  unique(queryHits(hits))
}

## ============================================================
## 1) LOAD QC KEEP TABLE
## ============================================================

message("Loading QC keep table...")

qc_results <- readRDS(HIPSD_QC_RDS)
qc_base    <- qc_results$qc_base

stopifnot(all(c("sample", "resolution", "cell") %in% colnames(qc_base)))

## Attach .keep_final if not already present
if (!(".keep_final" %in% colnames(qc_base))) {
  keep_store <- qc_results$keep_store
  QC_MODE    <- "resid"

  if (!(QC_MODE %in% names(keep_store))) {
    stop("QC_MODE='", QC_MODE, "' not found in keep_store. Available: ",
         paste(names(keep_store), collapse = ", "))
  }

  keep_final_vec <- keep_store[[QC_MODE]]$keep_final

  if (length(keep_final_vec) != nrow(qc_base)) {
    stop("keep_final vector length (", length(keep_final_vec),
         ") != nrow(qc_base) (", nrow(qc_base), ").")
  }

  qc_base$.keep_final <- keep_final_vec
}

## NOTE: .env$resolution disambiguates the R variable `resolution`
## from the same-named column inside the dplyr filter.
qc_hips_220 <- qc_base %>%
  filter(
    sample     %in% hipsd_samples,
    resolution == .env$resolution,
    .keep_final
  ) %>%
  select(sample, resolution, cell)

## PTA sample(s): custom PTA QC object
if (length(pta_samples)) {
  stopifnot(file.exists(PTA_QC_RDS))
  qc_pta     <- readRDS(PTA_QC_RDS)
  qc_pta_220 <- qc_pta %>%
    filter(
      sample     %in% pta_samples,
      resolution == .env$resolution,
      keep_PTA
    ) %>%
    select(sample, resolution, cell)
} else {
  qc_pta_220 <- tibble(sample = character(0),
                       resolution = character(0),
                       cell = character(0))
}

qc_220_all <- bind_rows(qc_hips_220, qc_pta_220)

message("Total QC-kept cells: ", nrow(qc_220_all))
print(table(qc_220_all$sample))

## ============================================================
## 2) PER-SAMPLE HYPERGEOMETRIC TEST
## ============================================================

run_one_sample <- function(sid) {
  message("\n--- SAMPLE: ", sid, " ---")

  sce <- read_sce_for_sample(sid, resolution, pta_samples)

  qc_sub     <- qc_220_all %>% filter(sample == sid)
  keep_cells <- intersect(colnames(sce), qc_sub$cell)

  message("  QC-kept cells in table : ", nrow(qc_sub))
  message("  QC-kept cells in SCE   : ", length(keep_cells))

  if (!length(keep_cells)) {
    message("  No QC-kept cells found. Skipping.")
    return(NULL)
  }

  sce <- sce[, keep_cells, drop = FALSE]

  rr       <- rowRanges(sce)
  keep_aut <- .get_keep_mask_autosomes(rr, drop_chrY = TRUE)
  rr_aut   <- rr[keep_aut]
  w_aut    <- width(ranges(rr_aut))

  ## TP53 window bin indices and weights
  tp53_idx <- get_tp53_idx_in_autosomes(rr_aut)
  if (!length(tp53_idx)) {
    stop("No TP53 bins found for sample ", sid,
         ". Check chromosome naming (chr17 vs 17) and genome build.")
  }
  message("  TP53 window bins: ", length(tp53_idx))

  ## TP53 window size in bins (n)
  n_tp53 <- length(tp53_idx)

  ## Integer CN matrix restricted to autosomes
  cnm <- SummarizedExperiment::assay(sce, "integer")[keep_aut, , drop = FALSE]

  ## Per-cell hypergeometric test
  res_list <- lapply(colnames(cnm), function(cell) {
    cn_aut <- as.integer(cnm[, cell])

    ## Effective N: non-NA autosomal bins
    ok_aut <- !is.na(cn_aut)
    N_eff  <- sum(ok_aut)

    ## K: total autosomal bins with CN <= 1
    K <- sum(ok_aut & cn_aut <= 1L)

    ## k: TP53 window bins with CN <= 1
    cn_tp53 <- cn_aut[tp53_idx]
    ok_tp53 <- !is.na(cn_tp53)
    k       <- sum(ok_tp53 & cn_tp53 <= 1L)

    ## Observed TP53 loss fraction (weighted by bin width)
    w_tp53   <- w_aut[tp53_idx]
    frac_obs <- if (any(ok_tp53)) {
      sum(w_tp53[ok_tp53] * (cn_tp53[ok_tp53] <= 1L)) / sum(w_tp53[ok_tp53])
    } else {
      NA_real_
    }

    ## TP53 call
    call_obs <- if (is.na(frac_obs)) NA else (frac_obs >= tp53_loss_frac_thr)

    ## Expected TP53 loss fraction under null (= genome-wide loss rate)
    expected_frac <- if (N_eff > 0L) K / N_eff else NA_real_

    ## Fold enrichment: observed vs expected under null
    fold_enrichment <- if (!is.na(frac_obs) && !is.na(expected_frac) &&
                           expected_frac > 0) {
      frac_obs / expected_frac
    } else {
      NA_real_
    }

    ## Hypergeometric p-value: P(X >= k) where X ~ Hyper(N_eff, K, n_tp53)
    ## Returns NA when k=0 (no TP53 loss) or K=0 (no genome-wide loss) --
    ## these cells are not informative for enrichment testing.
    p_hyper <- if (is.na(frac_obs) || K == 0L || k == 0L) {
      NA_real_
    } else {
      phyper(k - 1L, K, N_eff - K, n_tp53, lower.tail = FALSE)
    }

    tibble(
      sample             = sid,
      cell               = cell,
      N_autosomal_bins   = N_eff,
      K_loss_bins_total  = K,
      n_tp53_bins        = n_tp53,
      k_tp53_loss_bins   = k,
      TP53_frac_loss_obs = frac_obs,
      TP53_call_obs      = call_obs,
      expected_frac_loss = expected_frac,
      fold_enrichment    = fold_enrichment,
      p_hypergeometric   = p_hyper
    )
  })

  df <- bind_rows(res_list) %>%
    mutate(
      q_BH_withinSample = p.adjust(p_hypergeometric, method = "BH")
    )

  ## Sanity checks
  message("  Rows written          : ", nrow(df))
  message("  TP53_call_obs=TRUE    : ", sum(df$TP53_call_obs %in% TRUE))
  message("  p not NA (called)     : ",
          sum(!is.na(df$p_hypergeometric) & df$TP53_call_obs %in% TRUE))
  message("  q < 0.05 (called)     : ",
          sum(df$q_BH_withinSample < 0.05 & df$TP53_call_obs %in% TRUE,
              na.rm = TRUE))

  out_csv <- file.path(outdir, paste0("TP53_hyper_perCell_", sid, ".csv"))
  write_csv(df, out_csv)
  message("  Saved: ", out_csv)

  ## Per-sample summary
  summ <- df %>%
    summarise(
      sample           = sid,
      n_cells          = n(),
      n_call_obs       = sum(TP53_call_obs %in% TRUE, na.rm = TRUE),
      frac_call_obs    = n_call_obs / n_cells,
      n_p_not_na       = sum(!is.na(p_hypergeometric)),
      n_sig_q05        = sum(q_BH_withinSample < 0.05, na.rm = TRUE),
      n_call_and_sig   = sum((TP53_call_obs %in% TRUE) &
                             (q_BH_withinSample < 0.05), na.rm = TRUE),
      median_frac_loss = median(TP53_frac_loss_obs[TP53_call_obs %in% TRUE],
                                na.rm = TRUE),
      median_K_burden  = median(K_loss_bins_total, na.rm = TRUE),
      median_fold_enr  = median(fold_enrichment[TP53_call_obs %in% TRUE],
                                na.rm = TRUE),
      median_p         = median(p_hypergeometric[TP53_call_obs %in% TRUE],
                                na.rm = TRUE),
      median_q         = median(q_BH_withinSample[TP53_call_obs %in% TRUE],
                                na.rm = TRUE)
    )

  list(per_cell = df, summary = summ)
}

## ============================================================
## 3) RUN ALL SAMPLES
## ============================================================

all_res        <- lapply(samples_all, run_one_sample)
names(all_res) <- samples_all
all_res        <- all_res[!vapply(all_res, is.null, logical(1))]

if (!length(all_res)) stop("No samples produced results.")

## ============================================================
## 4) SAVE COMBINED OUTPUTS
## ============================================================

per_sample_summary <- bind_rows(lapply(all_res, `[[`, "summary"))
write_csv(per_sample_summary,
          file.path(outdir, "TP53_hyper_perSample_summary.csv"))

all_per_cell <- bind_rows(lapply(all_res, `[[`, "per_cell"))
write_csv(all_per_cell,
          file.path(outdir, "TP53_hyper_allSamples_perCell.csv"))

message("\n========================================")
message("DONE. All outputs in:")
message("  ", outdir)
message("========================================\n")

message("Per-sample summary:")
print(as.data.frame(per_sample_summary), digits = 3)
