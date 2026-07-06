## ============================================================
## cin_permvalidated_combined.R
##
## CIN burden figures from PER-SAMPLE permutation-validated
## recurrent CNA events + strict (permutation-validated) TP53 calls.
##
## Reads the PER-SAMPLE recurrence outputs
## (perSample_permRecurrence_{del,gain}_...), NOT the pooled
## event-level test.
##
## Wave-artifact sample(s) (is_wave = TRUE in the sample sheet) are
## excluded from all FIGURES and STATISTICS, but still loaded during
## ingestion so the saved per-cell CSVs stay complete. (The excluded
## sample is now driven by the is_wave flag rather than hardcoded.)
##
## Figure aesthetics:
##   - Sample IDs relabelled via the sample sheet's display_name column
##     (e.g. SAMPLE01 -> SAMPLE01_t1)
##   - Sample order from the sheet's plot_order (control first)
##   - Panel A: "Recurrent CNA burden per sample"; del + gain side by
##     side per sample, each violin with its own boxplot; within-sample
##     paired Wilcoxon signed-rank test (del vs gain per cell)
##   - Panel B dropped (was redundant with C); TP53 loss % now annotated
##     on the Panel C x-axis under each sample tick
##   - Panel C: CIN burden by strict TP53 status; TP53 italicised
##
## OUTPUTS (in final_figures_220kb_CIN_permValidated/):
##   per_cell_metrics_220kb_permValidated.csv               (all samples)
##   per_cell_metrics_220kb_permValidated_strictTP53.csv    (all samples)
##   TP53_call_comparison_summary.csv                       (fig scope)
##   FIG_A_CIN_burden_per_sample.pdf                        (fig scope)
##   FIG_C1_CIN_by_TP53_rec_and_priv.pdf                    (fig scope)
##   FIG_C2_CIN_by_TP53_rec_only.pdf                        (fig scope)
##   FIG_combined_CIN_permValidated_final.pdf               (fig scope)
##   wilcoxon_recDelVsGain_within_sample.csv                (fig scope)
##   wilcoxon_TP53_CIN_results.csv                          (fig scope)
##
## ------------------------------------------------------------
## CONFIGURATION (environment variables):
##   COPYKIT_LIBPATH      extra .libPaths entry; prepended if set
##   SCDNA_ANALYSIS_DIR   base analysis dir
##   POST_KNN_DIR / PREPROCESS_DIR
##   PERM_DEL_DIR / PERM_GAIN_DIR   per-sample recurrence output dirs
##   COPYKIT_SAMPLESHEET  gitignored copykit_samples.tsv (sampleid, PTA via
##                        blank atac_metrics, + display_name / plot_order /
##                        is_control / is_wave display columns)
##   HIPSD_QC_RDS / PTA_QC_RDS
##   PERM_REF_SAMPLE      reference sample for the bin grid. MUST match the
##                        one used to generate the perSample_permRecurrence_*
##                        outputs, or bin coordinates will not align. Defaults
##                        to the control sample (is_control).
## ------------------------------------------------------------
## ============================================================

options(stringsAsFactors = FALSE)

copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(IRanges)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

filter    <- dplyr::filter
select    <- dplyr::select
mutate    <- dplyr::mutate
summarise <- dplyr::summarise

## ============================================================
## PATHS
## ============================================================

ANALYSIS_DIR   <- Sys.getenv("SCDNA_ANALYSIS_DIR", "/path/to/systematic_analysis")
POST_KNN_DIR   <- Sys.getenv("POST_KNN_DIR",   file.path(ANALYSIS_DIR, "post_knn_q10_frip25"))
PREPROCESS_DIR <- Sys.getenv("PREPROCESS_DIR", file.path(ANALYSIS_DIR, "preprocess_multiRes"))
SAMPLESHEET    <- Sys.getenv("COPYKIT_SAMPLESHEET", file.path(ANALYSIS_DIR, "copykit_samples.tsv"))
HIPSD_QC_RDS   <- Sys.getenv("HIPSD_QC_RDS", "/path/to/qc_results_keepStore_base_twoModes.rds")
PTA_QC_RDS     <- Sys.getenv("PTA_QC_RDS",   "/path/to/qc_pta_perCell.rds")

perm_del_base  <- Sys.getenv("PERM_DEL_DIR",
  file.path(POST_KNN_DIR, "perSample_permRecurrence_del_min2bins_tol1_N1000"))
perm_gain_base <- Sys.getenv("PERM_GAIN_DIR",
  file.path(POST_KNN_DIR, "perSample_permRecurrence_gain_min2bins_tol1_N1000"))

stopifnot(file.exists(SAMPLESHEET))
stopifnot(file.exists(HIPSD_QC_RDS))

## ============================================================
## SETTINGS -- sample set + display metadata from the sample sheet
## ============================================================

ss <- readr::read_tsv(SAMPLESHEET, show_col_types = FALSE, progress = FALSE)
stopifnot("sampleid" %in% colnames(ss))

.col <- function(name, default) if (name %in% colnames(ss)) ss[[name]] else default

## SAMPLES_ALL is used only for DATA INGESTION.
SAMPLES_ALL <- as.character(ss$sampleid)

pta_samples <- if ("atac_metrics" %in% colnames(ss)) {
  am <- as.character(ss$atac_metrics)
  as.character(ss$sampleid[is.na(am) | !nzchar(trimws(am))])
} else character(0)
hipsd_samples <- setdiff(SAMPLES_ALL, pta_samples)

## Per-sample display metadata
disp <- tibble(
  sampleid     = as.character(ss$sampleid),
  display_name = as.character(.col("display_name", ss$sampleid)),
  plot_order   = suppressWarnings(as.numeric(.col("plot_order", seq_len(nrow(ss))))),
  is_control   = as.logical(.col("is_control", FALSE)),
  is_wave      = as.logical(.col("is_wave", FALSE))
)
blank_dn <- is.na(disp$display_name) | !nzchar(trimws(disp$display_name))
disp$display_name[blank_dn] <- disp$sampleid[blank_dn]
disp$is_control[is.na(disp$is_control)] <- FALSE
disp$is_wave[is.na(disp$is_wave)]       <- FALSE
disp <- disp %>% arrange(plot_order)

## Figures + statistics exclude wave-artifact sample(s)
SAMPLES_FIG      <- disp$sampleid[!disp$is_wave]
disp_fig         <- disp %>% filter(!is_wave)
SAMPLE_ORDER_INT <- disp_fig$sampleid                        # figure samples, in order
SAMPLE_DISPLAY   <- setNames(disp$display_name, disp$sampleid)
SAMPLE_ORDER     <- unname(SAMPLE_DISPLAY[SAMPLE_ORDER_INT]) # display names, in order

## Relabel a sample column from internal IDs -> ordered display factor
to_display_factor <- function(x) {
  factor(unname(SAMPLE_DISPLAY[as.character(x)]), levels = SAMPLE_ORDER)
}

## Reference sample for the bin grid -- MUST match the one used to build
## the perSample_permRecurrence_* outputs (bin coordinates must align).
REF_SAMPLE <- Sys.getenv("PERM_REF_SAMPLE", "")
if (!nzchar(REF_SAMPLE)) {
  ctrl <- disp$sampleid[disp$is_control %in% TRUE]
  REF_SAMPLE <- if (length(ctrl)) ctrl[1] else hipsd_samples[1]
}
stopifnot(REF_SAMPLE %in% SAMPLES_ALL)

resolution <- "220kb"

## CN thresholds (must match permutation test settings)
LOSS_MAX_CN  <- 1L
GAIN_MIN_CN  <- 3L
MIN_SEG_BINS <- 2L
TOL_BINS     <- 1L

## TP53 locus (hg38)
TP53_CHR        <- "chr17"
TP53_START      <- 7661779
TP53_END        <- 7687546
TP53_MID        <- round((TP53_START + TP53_END) / 2)
TP53_WIN_MB     <- 2
TP53_WIN_START  <- TP53_MID - TP53_WIN_MB * 1e6
TP53_WIN_END    <- TP53_MID + TP53_WIN_MB * 1e6
TP53_LOSS_FRAC_THR <- 0.5

## Colour scheme (semantic, not sample-specific)
COL_REC_DEL   <- "#1f4e79"   # dark blue  - recurrent deletions
COL_PRIV_DEL  <- "#9dc3e6"   # light blue - private deletions
COL_REC_GAIN  <- "#a82b2b"   # dark red   - recurrent gains
COL_PRIV_GAIN <- "#f4a9a8"   # light red  - private gains
COL_TP53_LOSS   <- "#555555"
COL_TP53_NOLOSS <- "#cccccc"

outdir <- file.path(POST_KNN_DIR, "final_figures_220kb_CIN_permValidated")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
message("Output dir: ", outdir)
message("Reference : ", REF_SAMPLE)
message("Fig samples: ", paste(SAMPLES_FIG, collapse = ", "))

## ============================================================
## THEME
## ============================================================

theme_pub <- function(base_size = 16) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text        = element_text(colour = "black", size = base_size - 1),
      axis.title       = element_text(colour = "black", size = base_size),
      axis.line        = element_line(colour = "black", linewidth = 0.5),
      axis.ticks       = element_line(colour = "black", linewidth = 0.4),
      strip.background = element_blank(),
      strip.text       = element_text(colour = "black", size = base_size - 1,
                                      face = "bold"),
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.5, "cm"),
      panel.spacing    = unit(0.5, "lines"),
      plot.title       = element_text(size = base_size + 2, face = "bold")
    )
}

## ============================================================
## HELPER FUNCTIONS
## ============================================================

read_sce_for_sample <- function(sample_id, res, pta_samples = character(0)) {
  f_final <- file.path(
    POST_KNN_DIR, sample_id,
    paste0(sample_id, "_", res),
    sprintf("%s_%s_FINAL_knn_PCA_HC.rds", sample_id, res))
  if (file.exists(f_final)) return(readRDS(f_final))
  if (sample_id %in% pta_samples) {
    f_pre <- file.path(
      PREPROCESS_DIR, sample_id, res,
      sprintf("%s_%s_no_knn_pca.rds", sample_id, res))
    if (!file.exists(f_pre)) stop("Missing PTA-sample SCE: ", sample_id)
    return(readRDS(f_pre))
  }
  stop("SCE not found for: ", sample_id)
}

.get_keep_mask_autosomes <- function(rr) {
  seqs <- as.character(seqnames(rr))
  seqs %in% paste0("chr", 1:22) | seqs %in% as.character(1:22)
}

norm_chr <- function(x) {
  paste0("chr", sub("^chr", "", as.character(x), ignore.case = TRUE))
}

extract_segments_one_cell <- function(cn_vec, bin_map,
                                       state_mode   = "del",
                                       min_seg_bins = MIN_SEG_BINS) {
  classify <- function(v) {
    out <- rep("neu", length(v)); out[is.na(v)] <- "gap"
    ok <- !is.na(v)
    if (state_mode %in% c("del","both")) out[ok & v <= LOSS_MAX_CN] <- "del"
    if (state_mode %in% c("gain","both")) out[ok & v >= GAIN_MIN_CN] <- "gain"
    out
  }
  st  <- classify(cn_vec)
  out <- list()
  for (ch in unique(bin_map$chr)) {
    idx <- which(bin_map$chr == ch)
    if (!length(idx)) next
    r      <- rle(st[idx])
    ends   <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1L
    keep   <- r$values %in% c("del","gain") & r$lengths >= min_seg_bins
    if (!any(keep)) next
    out[[length(out) + 1L]] <- tibble(
      chr           = ch,
      state         = r$values[keep],
      start_bin_chr = as.integer(bin_map$bin_in_chr[idx[starts[keep]]]),
      end_bin_chr   = as.integer(bin_map$bin_in_chr[idx[ends[keep]]]),
      len_bins      = as.integer(r$lengths[keep])
    )
  }
  if (!length(out)) return(tibble(chr=character(0), state=character(0),
    start_bin_chr=integer(0), end_bin_chr=integer(0), len_bins=integer(0)))
  bind_rows(out)
}

match_segs_to_events <- function(segs, event_df, tol = TOL_BINS) {
  if (!nrow(segs) || !nrow(event_df)) return(integer(0))
  hit_ids <- integer(0)
  for (i in seq_len(nrow(segs))) {
    cand <- event_df %>%
      filter(chr   == segs$chr[i],
             state == segs$state[i],
             abs(start_bin_chr - segs$start_bin_chr[i]) <= tol,
             abs(end_bin_chr   - segs$end_bin_chr[i])   <= tol)
    if (nrow(cand)) hit_ids <- c(hit_ids, cand$event_id)
  }
  unique(hit_ids)
}

## ============================================================
## LOAD QC KEEP TABLE
## ============================================================

message("Loading QC keep table...")

qc_results <- readRDS(HIPSD_QC_RDS)
qc_base    <- qc_results$qc_base
if (!(".keep_final" %in% colnames(qc_base)))
  qc_base$.keep_final <- qc_results$keep_store[["resid"]]$keep_final

qc_hips_220 <- qc_base %>%
  filter(sample %in% hipsd_samples,
         resolution == "220kb", .keep_final) %>%
  select(sample, resolution, cell)

if (length(pta_samples)) {
  stopifnot(file.exists(PTA_QC_RDS))
  qc_pta     <- readRDS(PTA_QC_RDS)
  qc_pta_220 <- qc_pta %>%
    filter(sample %in% pta_samples, resolution == "220kb", keep_PTA) %>%
    select(sample, resolution, cell)
} else {
  qc_pta_220 <- tibble(sample = character(0), resolution = character(0),
                       cell = character(0))
}

qc_220_all <- bind_rows(qc_hips_220, qc_pta_220)

## ============================================================
## BUILD REFERENCE BIN GRID
## ============================================================

message("Building reference bin grid from: ", REF_SAMPLE)

sce_ref      <- read_sce_for_sample(REF_SAMPLE, resolution, pta_samples)
rr_ref       <- rowRanges(sce_ref)
rr_ref_aut   <- rr_ref[.get_keep_mask_autosomes(rr_ref)]

bin_map_ref <- tibble(
  global_bin = seq_along(rr_ref_aut),
  chr        = norm_chr(as.character(seqnames(rr_ref_aut))),
  start_bp   = start(rr_ref_aut),
  end_bp     = end(rr_ref_aut)
)
bin_map_ref$bin_in_chr <- as.integer(
  ave(seq_len(nrow(bin_map_ref)), bin_map_ref$chr, FUN = seq_along))

tp53_win_gr <- GRanges(TP53_CHR, IRanges(TP53_WIN_START, TP53_WIN_END))

rm(sce_ref); gc()
message("  Reference bins: ", nrow(bin_map_ref))

## ============================================================
## LOAD PERMUTATION TEST RESULTS (per-sample)
## ============================================================

message("Loading permutation results...")

load_perm_csv <- function(base_dir, state, type = "results") {
  fname <- if (type == "results") "candidate_events_permutationResults.csv"
           else "candidate_events_allSupport.csv"
  lapply(SAMPLES_ALL, function(sid) {
    f <- file.path(base_dir, sid, fname)
    if (!file.exists(f)) return(NULL)
    df <- read_csv(f, show_col_types = FALSE)
    if (!nrow(df)) return(NULL)
    if (type == "results") {
      df %>% filter(sig_fdr05 == TRUE) %>%
        mutate(sample = sid, state = state) %>%
        select(sample, state, event_id, chr,
               start_bin_chr, end_bin_chr, obs_support, fdr_bh)
    } else {
      df %>% mutate(sample = sid, state = state) %>%
        select(sample, state, event_id, chr,
               start_bin_chr, end_bin_chr, obs_support)
    }
  }) %>% bind_rows()
}

load_seg_assignments <- function(base_dir) {
  lapply(SAMPLES_ALL, function(sid) {
    f <- file.path(base_dir, sid,
                   "observed_segments_with_eventAssignments.csv")
    if (!file.exists(f)) return(NULL)
    read_csv(f, show_col_types = FALSE) %>%
      mutate(sample = sid)
  }) %>% bind_rows()
}

sig_del   <- load_perm_csv(perm_del_base,  "del",  "results")
sig_gain  <- load_perm_csv(perm_gain_base, "gain", "results")
sig_all   <- bind_rows(sig_del, sig_gain)

all_del   <- load_perm_csv(perm_del_base,  "del",  "all")
all_gain  <- load_perm_csv(perm_gain_base, "gain", "all")
priv_evts <- bind_rows(all_del, all_gain) %>% filter(obs_support == 1L)

seg_assign_del  <- load_seg_assignments(perm_del_base)
seg_assign_gain <- load_seg_assignments(perm_gain_base)

message("  Sig del events  : ", nrow(sig_del))
message("  Sig gain events : ", nrow(sig_gain))
message("  Private del     : ", sum(priv_evts$state == "del"))
message("  Private gain    : ", sum(priv_evts$state == "gain"))

## ============================================================
## STEP 1: PER-SAMPLE LOOP - CLASSIFY CELL SEGMENTS
## ============================================================

message("\n", strrep("=", 60))
message("STEP 1: Classifying per-cell segments...")
message(strrep("=", 60))

all_metrics <- list()

for (sid in SAMPLES_ALL) {

  message("  Processing: ", sid)

  sce        <- read_sce_for_sample(sid, resolution, pta_samples)
  qc_sub     <- qc_220_all %>% filter(sample == sid)
  keep_cells <- intersect(colnames(sce), qc_sub$cell)
  if (!length(keep_cells)) { message("    No kept cells - skipping."); next }

  sce <- sce[, keep_cells, drop = FALSE]
  rr  <- rowRanges(sce)
  rr_aut <- rr[.get_keep_mask_autosomes(rr)]

  bm_tmp <- tibble(
    global_bin = seq_along(rr_aut),
    chr        = norm_chr(as.character(seqnames(rr_aut))),
    start_bp   = start(rr_aut),
    end_bp     = end(rr_aut))
  bm_tmp$bin_in_chr <- as.integer(
    ave(seq_len(nrow(bm_tmp)), bm_tmp$chr, FUN = seq_along))

  map_tbl <- bin_map_ref %>%
    mutate(ref_idx = seq_len(n())) %>%
    left_join(bm_tmp %>% select(chr, start_bp, end_bp, sample_idx = global_bin),
              by = c("chr", "start_bp", "end_bp"))

  keep_aut <- .get_keep_mask_autosomes(rr)
  cnm_raw  <- as.matrix(assay(sce, "integer")[keep_aut, , drop = FALSE])
  cnm_full <- matrix(NA_integer_, nrow = nrow(bin_map_ref), ncol = ncol(cnm_raw))
  colnames(cnm_full) <- colnames(cnm_raw)
  pr <- which(!is.na(map_tbl$sample_idx))
  cnm_full[pr, ] <- cnm_raw[map_tbl$sample_idx[pr], , drop = FALSE]

  tp53_idx <- unique(queryHits(findOverlaps(rr_aut, tp53_win_gr,
                                             ignore.strand = TRUE)))

  sig_s_del   <- sig_all  %>% filter(sample == sid, state == "del")
  sig_s_gain  <- sig_all  %>% filter(sample == sid, state == "gain")
  priv_s_del  <- priv_evts %>% filter(sample == sid, state == "del")
  priv_s_gain <- priv_evts %>% filter(sample == sid, state == "gain")

  cell_results <- lapply(seq_len(ncol(cnm_full)), function(j) {
    cell <- colnames(cnm_full)[j]
    cn_j <- cnm_full[, j]

    segs_del  <- extract_segments_one_cell(cn_j, bin_map_ref, "del")
    segs_gain <- extract_segments_one_cell(cn_j, bin_map_ref, "gain")

    n_rec_del  <- if (nrow(sig_s_del)  && nrow(segs_del))
                    length(match_segs_to_events(segs_del,  sig_s_del))  else 0L
    n_rec_gain <- if (nrow(sig_s_gain) && nrow(segs_gain))
                    length(match_segs_to_events(segs_gain, sig_s_gain)) else 0L

    count_private <- function(segs, sig_s, priv_s) {
      if (!nrow(priv_s) || !nrow(segs)) return(0L)
      nonrec_segs <- segs
      if (nrow(sig_s)) {
        matched <- vapply(seq_len(nrow(segs)), function(i) {
          nrow(sig_s %>% filter(
            chr == segs$chr[i],
            abs(start_bin_chr - segs$start_bin_chr[i]) <= TOL_BINS,
            abs(end_bin_chr   - segs$end_bin_chr[i])   <= TOL_BINS)) > 0
        }, logical(1))
        nonrec_segs <- segs[!matched, , drop = FALSE]
      }
      length(match_segs_to_events(nonrec_segs, priv_s))
    }
    n_priv_del  <- count_private(segs_del,  sig_s_del,  priv_s_del)
    n_priv_gain <- count_private(segs_gain, sig_s_gain, priv_s_gain)

    TP53_loss <- NA; TP53_frac <- NA_real_
    if (length(tp53_idx)) {
      cn_tp53 <- cn_j[tp53_idx]; ok <- !is.na(cn_tp53)
      if (any(ok)) {
        TP53_frac <- mean(cn_tp53[ok] <= 1L)
        TP53_loss <- TP53_frac >= TP53_LOSS_FRAC_THR
      }
    }

    tibble(sample       = sid, cell = cell,
           n_rec_del    = as.integer(n_rec_del),
           n_rec_gain   = as.integer(n_rec_gain),
           n_priv_del   = as.integer(n_priv_del),
           n_priv_gain  = as.integer(n_priv_gain),
           n_total_rec  = as.integer(n_rec_del + n_rec_gain),
           n_total_priv = as.integer(n_priv_del + n_priv_gain),
           TP53_loss    = TP53_loss,
           TP53_loss_frac = TP53_frac)
  })

  all_metrics[[sid]] <- bind_rows(cell_results)
  rm(sce, cnm_raw, cnm_full); gc()
}

## Full per-cell metrics (all samples incl. wave -- saved as-is, internal IDs)
metrics_all_full <- bind_rows(all_metrics)

write_csv(metrics_all_full,
          file.path(outdir, "per_cell_metrics_220kb_permValidated.csv"))
message("Saved per_cell_metrics_220kb_permValidated.csv (all samples)")

## Filtered + relabelled version for plotting/stats
metrics_all <- metrics_all_full %>%
  filter(sample %in% SAMPLES_FIG) %>%
  mutate(sample = to_display_factor(sample))

## ============================================================
## STEP 2: BUILD STRICT TP53 CALLS
## ============================================================

message("\n", strrep("=", 60))
message("STEP 2: Building strict TP53 calls...")
message(strrep("=", 60))

get_tp53_sig_events <- function(sig_df) {
  sig_df %>%
    filter(chr == TP53_CHR,
           rep_start_bp <= TP53_WIN_END,
           rep_end_bp   >= TP53_WIN_START) %>%
    select(sample, state, event_id, rep_start_bp, rep_end_bp)
}

load_perm_with_coords <- function(base_dir, state_label) {
  lapply(SAMPLES_ALL, function(sid) {
    f <- file.path(base_dir, sid, "candidate_events_permutationResults.csv")
    if (!file.exists(f)) return(NULL)
    df <- read_csv(f, show_col_types = FALSE)
    if (!nrow(df)) return(NULL)
    df %>% filter(sig_fdr05 == TRUE) %>%
      mutate(sample = sid, state = state_label) %>%
      select(sample, state, event_id,
             chr, rep_start_bp, rep_end_bp, obs_support, fdr_bh)
  }) %>% bind_rows()
}

sig_del_coords  <- load_perm_with_coords(perm_del_base,  "del")
sig_gain_coords <- load_perm_with_coords(perm_gain_base, "gain")

tp53_sig_del  <- get_tp53_sig_events(sig_del_coords)
tp53_sig_gain <- get_tp53_sig_events(sig_gain_coords)

get_strict_calls <- function(seg_assign_df, tp53_sig_df, state_label) {
  lapply(SAMPLES_ALL, function(sid) {
    qc_cells <- metrics_all_full %>% filter(sample == sid) %>% pull(cell)
    tp53_s   <- tp53_sig_df %>% filter(sample == sid)

    if (!nrow(tp53_s)) {
      return(tibble(sample = sid, cell = qc_cells,
                    called = FALSE, n_tp53_sig = 0L))
    }

    message("    ", sid, " (", state_label, "): ",
            nrow(tp53_s), " sig TP53 events")

    seg_s <- seg_assign_df %>% filter(sample == sid)
    cells_with_tp53 <- seg_s %>%
      filter(event_id %in% tp53_s$event_id) %>%
      distinct(cell) %>% pull(cell)

    tibble(sample = sid, cell = qc_cells,
           called = qc_cells %in% cells_with_tp53,
           n_tp53_sig = nrow(tp53_s))
  }) %>% bind_rows()
}

strict_del_calls  <- get_strict_calls(seg_assign_del,  tp53_sig_del,  "del")
strict_gain_calls <- get_strict_calls(seg_assign_gain, tp53_sig_gain, "gain")

## Merge strict calls onto FULL metrics (saved CSV uses internal IDs)
metrics_strict_full <- metrics_all_full %>%
  left_join(strict_del_calls  %>% select(sample, cell,
    tp53_strict_del  = called, n_tp53_sig_del  = n_tp53_sig),
    by = c("sample", "cell")) %>%
  left_join(strict_gain_calls %>% select(sample, cell,
    tp53_strict_gain = called, n_tp53_sig_gain = n_tp53_sig),
    by = c("sample", "cell")) %>%
  mutate(
    tp53_strict_any = tp53_strict_del | tp53_strict_gain,
    TP53_status = factor(
      ifelse(tp53_strict_del %in% TRUE, "TP53 loss", "No TP53 loss"),
      levels = c("No TP53 loss", "TP53 loss")),
    n_rec_total  = n_rec_del  + n_rec_gain,
    n_priv_total = n_priv_del + n_priv_gain
  )

write_csv(metrics_strict_full,
          file.path(outdir,
                    "per_cell_metrics_220kb_permValidated_strictTP53.csv"))
message("Saved per_cell_metrics_220kb_permValidated_strictTP53.csv (all samples)")

## Filtered + relabelled version for plotting/stats
metrics_strict <- metrics_strict_full %>%
  filter(sample %in% SAMPLES_FIG) %>%
  mutate(sample = to_display_factor(sample))

## Comparison summary table (figures scope)
compare_calls <- metrics_strict %>%
  group_by(sample) %>%
  summarise(
    n_cells          = n(),
    n_orig           = sum(TP53_loss %in% TRUE, na.rm = TRUE),
    frac_orig        = n_orig / n_cells,
    n_strict_del     = sum(tp53_strict_del  %in% TRUE, na.rm = TRUE),
    frac_strict_del  = n_strict_del  / n_cells,
    n_strict_gain    = sum(tp53_strict_gain %in% TRUE, na.rm = TRUE),
    frac_strict_gain = n_strict_gain / n_cells,
    n_strict_any     = sum(tp53_strict_any  %in% TRUE, na.rm = TRUE),
    frac_strict_any  = n_strict_any  / n_cells,
    .groups = "drop")

write_csv(compare_calls,
          file.path(outdir, "TP53_call_comparison_summary.csv"))

message("\nTP53 call comparison (figures scope, display IDs):")
print(compare_calls %>%
        select(sample, n_cells, n_orig, n_strict_del,
               n_strict_gain, n_strict_any), n = Inf)

## ============================================================
## STEP 3: FIGURES
## ============================================================

message("\n", strrep("=", 60))
message("STEP 3: Producing figures (wave-artifact sample excluded)...")
message(strrep("=", 60))

n_cells_fig <- nrow(metrics_all)

## -- PANEL A: CIN burden per sample (RECURRENT ONLY) ----------
## Each sample: two side-by-side violins (del blue, gain red),
## dodged by state, each with its own boxplot. Within-sample paired
## Wilcoxon signed-rank test compares per-cell recurrent del vs gain.
## -------------------------------------------------------------

message("Building Panel A (recurrent events only)...")

panel_a_long <- metrics_all %>%
  select(sample, n_rec_del, n_rec_gain) %>%
  pivot_longer(cols = c(n_rec_del, n_rec_gain),
               names_to = "state", values_to = "n_events") %>%
  mutate(
    state = factor(
      ifelse(state == "n_rec_del",
             "Recurrent deletions", "Recurrent gains"),
      levels = c("Recurrent deletions", "Recurrent gains"))
  )

stat_a <- metrics_all %>%
  group_by(sample) %>%
  summarise(
    p_val = tryCatch(
      ifelse(n() >= 2,
             wilcox.test(n_rec_del, n_rec_gain,
                         paired = TRUE, exact = FALSE)$p.value,
             NA_real_),
      error = function(e) NA_real_),
    y_pos = max(c(n_rec_del, n_rec_gain), na.rm = TRUE) * 1.10,
    .groups = "drop"
  ) %>%
  mutate(
    fdr   = p.adjust(p_val, method = "BH"),
    label = case_when(
      is.na(fdr)  ~ "n/a",
      fdr < 0.001 ~ "***",
      fdr < 0.01  ~ "**",
      fdr < 0.05  ~ "*",
      TRUE        ~ "ns")
  )

pA <- ggplot(panel_a_long,
             aes(x = sample, y = n_events, fill = state)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85,
              position = position_dodge(width = 0.8),
              width    = 0.75) +
  geom_boxplot(aes(group = interaction(sample, state)),
               width = 0.12, outlier.shape = NA,
               linewidth = 0.4, colour = "black",
               fill = "white", alpha = 0.7,
               position = position_dodge(width = 0.8)) +
  geom_text(data = stat_a,
            aes(x = sample, y = y_pos, label = label),
            inherit.aes = FALSE,
            size = 4.5, fontface = "bold", colour = "black") +
  scale_fill_manual(
    values = c("Recurrent deletions" = COL_REC_DEL,
               "Recurrent gains"     = COL_REC_GAIN),
    name = NULL
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                     labels = scales::comma) +
  labs(
    x     = NULL,
    y     = "Recurrent events per cell",
    title = "A   Recurrent CNA burden per sample"
  ) +
  theme_pub() +
  theme(
    axis.text.x     = element_text(angle = 35, hjust = 1, size = 13),
    legend.position = "top"
  ) +
  guides(fill = guide_legend(override.aes = list(alpha = 1)))

ggsave(file.path(outdir, "FIG_A_CIN_burden_per_sample.pdf"),
       pA, width = 11, height = 6)
message("  Saved FIG_A")

write_csv(
  stat_a %>% select(sample, p_val, fdr, label) %>% arrange(sample),
  file.path(outdir, "wilcoxon_recDelVsGain_within_sample.csv"))

## -- TP53 LOSS PERCENTAGE PER SAMPLE (annotates Panel C x-axis) --

tp53_summary <- metrics_strict %>%
  group_by(sample) %>%
  summarise(n_cells     = n(),
            n_tp53_loss = sum(tp53_strict_del %in% TRUE, na.rm = TRUE),
            frac_tp53   = n_tp53_loss / n_cells,
            .groups     = "drop")

## -- PANEL C: CIN burden by strict TP53 status ----------------
## Sample on x-axis with TP53% annotation under each tick. Two violins
## per sample (No TP53 loss / TP53 loss) dodged by fill. C1 = recurrent
## + private (two stacked rows); C2 = recurrent only.
## -------------------------------------------------------------

message("Building Panel C (two versions)...")

make_wilcox_c_panel <- function(df, y_var, subpanel_label) {
  df %>%
    group_by(sample) %>%
    summarise(
      p_val = tryCatch(
        ifelse(
          sum(TP53_status == "TP53 loss") >= 2 &
            sum(TP53_status == "No TP53 loss") >= 2,
          wilcox.test(get(y_var) ~ TP53_status, exact = FALSE)$p.value,
          NA_real_),
        error = function(e) NA_real_),
      y_pos   = max(get(y_var), na.rm = TRUE) * 1.10,
      .groups = "drop"
    ) %>%
    mutate(
      fdr   = p.adjust(p_val, method = "BH"),
      label = case_when(
        is.na(fdr)  ~ "n/a",
        fdr < 0.001 ~ "***",
        fdr < 0.01  ~ "**",
        fdr < 0.05  ~ "*",
        TRUE        ~ "ns"),
      subpanel = factor(subpanel_label,
                        levels = c("Recurrent events (FDR<0.05)",
                                   "Private events"))
    )
}

## TP53 loss % label per sample. TP53 word stays out of axis annotations
## (kept italicised in the legend) to avoid clutter.
tp53_pct_label_lookup <- setNames(
  sprintf("%s\n(%d%% loss)",
          as.character(tp53_summary$sample),
          round(tp53_summary$frac_tp53 * 100)),
  as.character(tp53_summary$sample)
)

tp53_legend_labels <- c(
  "No TP53 loss" = expression("No " * italic("TP53") * " loss"),
  "TP53 loss"    = expression(italic("TP53") * " loss")
)

## -- C1 (Recurrent + Private) --
build_panel_c1 <- function(metrics_df) {

  df <- metrics_df %>%
    mutate(sample = factor(sample, levels = SAMPLE_ORDER))

  stat <- bind_rows(
    make_wilcox_c_panel(df, "n_rec_total",  "Recurrent events (FDR<0.05)"),
    make_wilcox_c_panel(df, "n_priv_total", "Private events")
  )

  panel_long <- df %>%
    select(sample, TP53_status,
           `Recurrent events (FDR<0.05)` = n_rec_total,
           `Private events`              = n_priv_total) %>%
    pivot_longer(
      cols      = c(`Recurrent events (FDR<0.05)`, `Private events`),
      names_to  = "subpanel", values_to = "n_events") %>%
    mutate(subpanel = factor(subpanel,
             levels = c("Recurrent events (FDR<0.05)", "Private events")))

  stat_pos <- panel_long %>%
    group_by(subpanel, sample) %>%
    summarise(y_pos = max(n_events, na.rm = TRUE) * 1.10, .groups = "drop") %>%
    left_join(stat %>% select(subpanel, sample, label),
              by = c("subpanel", "sample"))

  ggplot(panel_long,
         aes(x = sample, y = n_events, fill = TP53_status)) +
    geom_violin(scale = "width", colour = NA, alpha = 0.85,
                position = position_dodge(width = 0.8), width = 0.75) +
    geom_boxplot(aes(group = interaction(sample, TP53_status)),
                 width = 0.12, outlier.shape = NA,
                 linewidth = 0.35, colour = "black",
                 fill = "white", alpha = 0.75,
                 position = position_dodge(width = 0.8)) +
    geom_text(data = stat_pos,
              aes(x = sample, y = y_pos, label = label),
              inherit.aes = FALSE,
              size = 4, fontface = "bold", colour = "black") +
    scale_fill_manual(
      values = c("No TP53 loss" = COL_TP53_NOLOSS,
                 "TP53 loss"    = COL_TP53_LOSS),
      labels = tp53_legend_labels, name = NULL) +
    scale_x_discrete(labels = tp53_pct_label_lookup) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.22)),
                       labels = scales::comma) +
    facet_wrap(~ subpanel, ncol = 1, scales = "free_y") +
    labs(
      x     = NULL,
      y     = "Events per cell\n(del + gain combined)",
      title = bquote("C   CIN burden by " * italic("TP53") *
                     " loss \u2014 recurrent + private events")
    ) +
    theme_pub(base_size = 13) +
    theme(
      axis.text.x     = element_text(angle = 35, hjust = 1, size = 11,
                                     lineheight = 0.85),
      strip.text      = element_text(size = 11, face = "bold"),
      legend.position = "top"
    ) +
    guides(fill = guide_legend(override.aes = list(alpha = 1)))
}

## -- C2 (Recurrent only) --
build_panel_c2 <- function(metrics_df) {

  df <- metrics_df %>%
    mutate(sample = factor(sample, levels = SAMPLE_ORDER))

  stat <- make_wilcox_c_panel(df, "n_rec_total", "Recurrent events (FDR<0.05)")

  stat_pos <- df %>%
    group_by(sample) %>%
    summarise(y_pos = max(n_rec_total, na.rm = TRUE) * 1.10, .groups = "drop") %>%
    left_join(stat %>% select(sample, label), by = "sample")

  ggplot(df, aes(x = sample, y = n_rec_total, fill = TP53_status)) +
    geom_violin(scale = "width", colour = NA, alpha = 0.85,
                position = position_dodge(width = 0.8), width = 0.75) +
    geom_boxplot(aes(group = interaction(sample, TP53_status)),
                 width = 0.12, outlier.shape = NA,
                 linewidth = 0.35, colour = "black",
                 fill = "white", alpha = 0.75,
                 position = position_dodge(width = 0.8)) +
    geom_text(data = stat_pos,
              aes(x = sample, y = y_pos, label = label),
              inherit.aes = FALSE,
              size = 4.2, fontface = "bold", colour = "black") +
    scale_fill_manual(
      values = c("No TP53 loss" = COL_TP53_NOLOSS,
                 "TP53 loss"    = COL_TP53_LOSS),
      labels = tp53_legend_labels, name = NULL) +
    scale_x_discrete(labels = tp53_pct_label_lookup) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.18)),
                       labels = scales::comma) +
    labs(
      x     = NULL,
      y     = "Recurrent events per cell\n(del + gain combined)",
      title = bquote("C   CIN burden by " * italic("TP53") * " loss")
    ) +
    theme_pub(base_size = 13) +
    theme(
      axis.text.x     = element_text(angle = 35, hjust = 1, size = 11,
                                     lineheight = 0.85),
      legend.position = "top"
    ) +
    guides(fill = guide_legend(override.aes = list(alpha = 1)))
}

pC1 <- build_panel_c1(metrics_strict)
ggsave(file.path(outdir, "FIG_C1_CIN_by_TP53_rec_and_priv.pdf"),
       pC1, width = 11, height = 8)
message("  Saved FIG_C1 (recurrent + private)")

pC2 <- build_panel_c2(metrics_strict)
ggsave(file.path(outdir, "FIG_C2_CIN_by_TP53_rec_only.pdf"),
       pC2, width = 8, height = 5.5)
message("  Saved FIG_C2 (recurrent only)")

pC <- pC2

stat_c_full <- bind_rows(
  make_wilcox_c_panel(metrics_strict, "n_rec_total",  "Recurrent events (FDR<0.05)"),
  make_wilcox_c_panel(metrics_strict, "n_priv_total", "Private events")
)

## -- COMBINED FIGURE (A on top, C on bottom) --

message("Saving combined figure...")

combined <- pA / pC +
  patchwork::plot_layout(heights = c(1, 1.2)) +
  patchwork::plot_annotation(
    title = "CIN burden based on permutation-validated events",
    theme = theme(plot.title = element_text(size = 15, face = "bold"))
  )

ggsave(file.path(outdir, "FIG_combined_CIN_permValidated_final.pdf"),
       combined, width = 14, height = 12)
message("Saved FIG_combined_CIN_permValidated_final.pdf")

write_csv(
  stat_c_full %>% select(subpanel, sample, fdr, label) %>%
    arrange(subpanel, sample),
  file.path(outdir, "wilcoxon_TP53_CIN_results.csv"))

message("\nPanel C Wilcoxon (TP53 loss vs no-loss, BH-FDR; fig scope):")
print(stat_c_full %>% select(subpanel, sample, fdr, label) %>%
        arrange(subpanel, sample), n = Inf)

message("\n", strrep("=", 60))
message("ALL DONE. Outputs saved to: ", outdir)
message(strrep("=", 60))
