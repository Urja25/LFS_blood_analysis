## ============================================================
## per_sample_permutation_test.R
##
## Per-sample CNV recurrence permutation test for scDNA-seq
## (HiPSD-seq + PTA), 220kb resolution.
##
## WHAT THIS DOES:
##   For each sample independently:
##     1. Extract CNV segments (del/gain) from that sample's
##        QC-kept cells only
##     2. Collapse overlapping segments into candidate events
##        using +/-1 bin tolerance
##     3. Run N_PERM permutations: shuffle each segment to a
##        random position within its chromosome (preserving
##        length and chromosome identity), recount support
##        per candidate event
##     4. Compute empirical p-value and BH-FDR within sample
##     5. Write per-sample results + diagnostic plots
##
## WHY PER-SAMPLE:
##   Library complexity, cell count, and CIN level differ across
##   samples. Per-sample permutation means each sample's null is
##   built from its own cells only, so differences in CIN burden
##   between samples cannot inflate or deflate each other's results.
##   A sample flagged as a technical (wave) artifact only affects
##   its own null, never any other sample's.
##
## AFTER ALL SAMPLES RUN:
##   A cross-sample summary identifies loci significant (FDR<0.05)
##   in 2+ samples independently -- the strongest evidence for
##   genuine recurrent CNA hotspots.
##
## PRODUCES the inputs consumed by the downstream CIN /
## permutation-validated figure script (per-sample subfolders,
## candidate_events_permutationResults.csv +
## candidate_events_allSupport.csv +
## observed_segments_with_eventAssignments.csv).
##
## ------------------------------------------------------------
## CONFIGURATION (environment variables; all optional except
## where a real path is required):
##   COPYKIT_LIBPATH             extra .libPaths entry (e.g. a project
##                               R library); prepended if set
##   SCDNA_ANALYSIS_DIR          base analysis dir; default paths for
##                               POST_KNN_DIR / PREPROCESS_DIR /
##                               COPYKIT_SAMPLESHEET are derived from it
##   POST_KNN_DIR                dir holding per-sample post-kNN objects
##                               and where output folders are written
##   PREPROCESS_DIR              dir holding pre-kNN objects (PTA fallback)
##   COPYKIT_SAMPLESHEET         TSV with at least a `sampleid` column;
##                               a blank `atac_metrics` column marks the
##                               non-HiPSD (PTA) sample(s). Same sheet the
##                               rest of the CopyKit pipeline uses.
##   HIPSD_QC_RDS                sequential-QC keep-store RDS (HiPSD samples)
##   PTA_QC_RDS                  per-cell PTA QC RDS (only needed if the
##                               sheet contains a PTA sample)
##   PERM_REF_SAMPLE             sample used to build the reference bin
##                               grid; should have the most complete
##                               callable space (typically the control).
##                               Defaults to the first HiPSD sample.
##   PERM_WAVE_ARTIFACT_SAMPLES  comma-separated sample IDs to flag as
##                               wave artifacts (flagged in outputs and
##                               excluded from the cross-sample summary).
##                               Default: none.
## ------------------------------------------------------------
##
## USAGE:
##   Rscript per_sample_permutation_test.R del
##   Rscript per_sample_permutation_test.R gain
##   Rscript per_sample_permutation_test.R both
##   Rscript per_sample_permutation_test.R del <SAMPLE_ID>   # single sample
##
## CLUSTER SUBMISSION (one job per sample per state; sample IDs
## read from the sheet so no IDs are hardcoded here):
##   for SAMPLE in $(tail -n +2 "${COPYKIT_SAMPLESHEET}" | cut -f1); do
##     for STATE in del gain; do
##       bsub -q medium -n 1 -R "rusage[mem=16000]" \
##            -J "perm_${SAMPLE}_${STATE}" \
##            -o "logs/perm_${SAMPLE}_${STATE}_%J.log" \
##            Rscript per_sample_permutation_test.R ${STATE} ${SAMPLE}
##     done
##   done
##
## Or all samples serially in one job:
##   bsub -q verylong -n 1 -R "rusage[mem=32000]" \
##        -o perm_perSample_%J.log \
##        Rscript per_sample_permutation_test.R del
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
  library(ggplot2)
})

## Avoid namespace conflicts
filter    <- dplyr::filter
select    <- dplyr::select
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
rename    <- dplyr::rename

## ============================================================
## 0) COMMAND-LINE ARGUMENTS
##    Arg 1: STATE_MODE   -- "del", "gain", or "both"
##    Arg 2: SAMPLE_TARGET -- optional, run only this sample;
##                            if omitted, all samples run serially
## ============================================================

args <- commandArgs(trailingOnly = TRUE)

STATE_MODE <- if (length(args) >= 1 && args[1] %in% c("del", "gain", "both")) {
  args[1]
} else {
  message("No valid STATE_MODE supplied; defaulting to 'del'.")
  "del"
}

SAMPLE_TARGET <- if (length(args) >= 2 && nchar(args[2]) > 0) {
  args[2]
} else {
  NULL   # run all samples serially
}

message("STATE_MODE    = ", STATE_MODE)
message("SAMPLE_TARGET = ", ifelse(is.null(SAMPLE_TARGET), "ALL", SAMPLE_TARGET))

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

## Sample set + PTA detection come from the shared CopyKit sample
## sheet. A blank `atac_metrics` column marks the non-HiPSD (PTA)
## sample(s), exactly as in the upstream CopyKit steps.
ss <- readr::read_tsv(SAMPLESHEET, show_col_types = FALSE, progress = FALSE)
stopifnot("sampleid" %in% colnames(ss))

SAMPLES_ALL <- as.character(ss$sampleid)

pta_samples <- if ("atac_metrics" %in% colnames(ss)) {
  am <- as.character(ss$atac_metrics)
  as.character(ss$sampleid[is.na(am) | !nzchar(trimws(am))])
} else {
  character(0)
}
hipsd_samples <- setdiff(SAMPLES_ALL, pta_samples)

## Samples flagged as wave artifacts: still run, but flagged in
## outputs and excluded from the cross-sample recurrence summary.
wave_env <- Sys.getenv("PERM_WAVE_ARTIFACT_SAMPLES", "")
WAVE_ARTIFACT_SAMPLES <- if (nzchar(wave_env)) {
  trimws(strsplit(wave_env, ",")[[1]])
} else {
  character(0)
}

## Which samples to actually run this session
samples_to_run <- if (!is.null(SAMPLE_TARGET)) {
  stopifnot(SAMPLE_TARGET %in% SAMPLES_ALL)
  SAMPLE_TARGET
} else {
  SAMPLES_ALL
}

resolution <- "220kb"

## Reference sample for the autosomal bin grid. Should have the
## most complete callable space (typically the healthy control).
## Defaults to the first HiPSD sample; override with PERM_REF_SAMPLE.
REF_SAMPLE <- Sys.getenv("PERM_REF_SAMPLE", "")
if (!nzchar(REF_SAMPLE)) {
  REF_SAMPLE <- if (length(hipsd_samples)) hipsd_samples[1] else SAMPLES_ALL[1]
}
stopifnot(REF_SAMPLE %in% SAMPLES_ALL)

## CN thresholds
LOSS_MAX_CN <- 1L
GAIN_MIN_CN <- 3L

## Segment filtering
MIN_SEG_BINS <- 2L    # minimum 2 bins = 440kb, filters single-bin noise
TOL_BINS     <- 1L    # +/-1 bin tolerance for matching segments

## Permutation settings
N_PERM          <- 1000L
PERM_BATCH_SIZE <- 100L   # checkpoint every N perms

## Minimum cell support to retain a candidate event.
## Events hit in only 1 cell cannot demonstrate recurrence.
MIN_OBS_SUPPORT <- 2L

## TP53 locus (hg38) -- used for the chr17 zoom plot and the
## cross-sample TP53 recurrence flag. Public gene coordinates.
TP53_CHR    <- "chr17"
TP53_START  <- 7661779L
TP53_END    <- 7687546L
TP53_MID    <- as.integer(round((TP53_START + TP53_END) / 2))
TP53_WIN_BP <- 2e6      # +/- window around the gene for locus overlap

## Base output directory -- one subdirectory per sample.
## NOTE: this folder name is the exact input path the downstream
## CIN / permutation-validated figure script reads from; do not
## change the naming pattern without updating that script.
outdir_base <- file.path(
  POST_KNN_DIR,
  paste0(
    "perSample_permRecurrence_",
    STATE_MODE,
    "_min", MIN_SEG_BINS, "bins_tol", TOL_BINS,
    "_N", N_PERM
  )
)
dir.create(outdir_base, showWarnings = FALSE, recursive = TRUE)

message("Samples       : ", paste(SAMPLES_ALL, collapse = ", "))
message("PTA sample(s) : ", ifelse(length(pta_samples), paste(pta_samples, collapse = ", "), "none"))
message("Reference     : ", REF_SAMPLE)
message("Wave-artifact : ", ifelse(length(WAVE_ARTIFACT_SAMPLES),
                                    paste(WAVE_ARTIFACT_SAMPLES, collapse = ", "), "none"))
message("Output base   : ", outdir_base)
message("N_PERM        : ", N_PERM)

## ============================================================
## HELPER FUNCTIONS
## (segment logic identical to the pooled/whole-genome version)
## ============================================================

## Read the final SCE for a sample. PTA sample(s) have no post-kNN
## FINAL object and fall back to the pre-kNN preprocessed object.
read_sce_for_sample <- function(sample_id, resolution, pta_samples = character(0)) {
  sce_rds_final <- file.path(
    POST_KNN_DIR, sample_id,
    paste0(sample_id, "_", resolution),
    sprintf("%s_%s_FINAL_knn_PCA_HC.rds", sample_id, resolution)
  )
  if (file.exists(sce_rds_final)) return(readRDS(sce_rds_final))

  if (sample_id %in% pta_samples) {
    sce_rds_pre <- file.path(
      PREPROCESS_DIR, sample_id, resolution,
      sprintf("%s_%s_no_knn_pca.rds", sample_id, resolution)
    )
    if (!file.exists(sce_rds_pre))
      stop("Missing PTA-sample SCE at both FINAL and preprocess paths: ", sample_id)
    return(readRDS(sce_rds_pre))
  }

  stop("SCE not found for sample: ", sample_id)
}

.get_keep_mask_autosomes <- function(rr) {
  seqs <- as.character(seqnames(rr))
  seqs %in% paste0("chr", 1:22) | seqs %in% as.character(1:22)
}

norm_chr <- function(x) {
  x <- as.character(x)
  x <- sub("^chr", "", x, ignore.case = TRUE)
  paste0("chr", x)
}

build_bin_map <- function(rr_aut) {
  chr <- norm_chr(as.character(seqnames(rr_aut)))
  bin_map <- tibble(
    global_bin = seq_along(rr_aut),
    chr        = chr,
    start_bp   = start(rr_aut),
    end_bp     = end(rr_aut)
  )
  bin_map$bin_in_chr <- as.integer(
    ave(seq_len(nrow(bin_map)), bin_map$chr, FUN = seq_along)
  )
  chr_levels            <- paste0("chr", 1:22)
  chr_index_list        <- lapply(chr_levels,
                                  function(ch) which(bin_map$chr == ch))
  names(chr_index_list) <- chr_levels
  chr_nbins             <- vapply(chr_index_list, length, integer(1))
  list(bin_map        = bin_map,
       chr_index_list = chr_index_list,
       chr_nbins      = chr_nbins)
}

classify_cnv_state <- function(cn_vec, state_mode = "del") {
  cn  <- as.integer(cn_vec)
  out <- rep.int("neu", length(cn))
  out[is.na(cn)] <- "gap"
  keep <- !is.na(cn)
  if (state_mode %in% c("both", "del"))  out[keep & cn <= LOSS_MAX_CN] <- "del"
  if (state_mode %in% c("both", "gain")) out[keep & cn >= GAIN_MIN_CN] <- "gain"
  out
}

extract_segments_one_cell <- function(cn_vec, bin_map,
                                       state_mode   = "del",
                                       min_seg_bins = 2L) {
  st         <- classify_cnv_state(cn_vec, state_mode = state_mode)
  chr_levels <- unique(bin_map$chr)
  out_list   <- list()

  for (ch in chr_levels) {
    idx <- which(bin_map$chr == ch)
    if (!length(idx)) next
    r   <- rle(st[idx])

    run_ends   <- cumsum(r$lengths)
    run_starts <- run_ends - r$lengths + 1L
    keep       <- r$values %in% c("del", "gain") &
                  r$lengths >= min_seg_bins

    if (!any(keep)) next

    out_list[[length(out_list) + 1L]] <- tibble(
      chr           = ch,
      state         = r$values[keep],
      start_bin_chr = as.integer(bin_map$bin_in_chr[idx[run_starts[keep]]]),
      end_bin_chr   = as.integer(bin_map$bin_in_chr[idx[run_ends[keep]]]),
      len_bins      = as.integer(r$lengths[keep])
    )
  }

  if (!length(out_list)) {
    return(tibble(chr = character(0), state = character(0),
                  start_bin_chr = integer(0), end_bin_chr = integer(0),
                  len_bins = integer(0)))
  }
  bind_rows(out_list)
}

collapse_segments_to_candidates <- function(seg_df, tol_bins = 1L) {
  if (!nrow(seg_df)) {
    return(list(
      events = tibble(event_id = integer(0), chr = character(0),
                      state = character(0), start_bin_chr = integer(0),
                      end_bin_chr = integer(0), len_bins = integer(0),
                      obs_support = integer(0)),
      seg_assign = seg_df %>% mutate(event_id = integer(0))
    ))
  }

  seg_df <- seg_df %>%
    arrange(factor(chr, levels = paste0("chr", 1:22)),
            state, start_bin_chr, end_bin_chr)

  reps     <- tibble(event_id = integer(0), chr = character(0),
                     state = character(0), start_bin_chr = integer(0),
                     end_bin_chr = integer(0), len_bins = integer(0))
  assigned <- integer(nrow(seg_df))

  for (i in seq_len(nrow(seg_df))) {
    x_chr <- seg_df$chr[i]; x_state <- seg_df$state[i]
    x_s   <- seg_df$start_bin_chr[i]; x_e <- seg_df$end_bin_chr[i]

    hit_idx <- which(
      reps$chr   == x_chr   & reps$state == x_state &
      abs(reps$start_bin_chr - x_s) <= tol_bins &
      abs(reps$end_bin_chr   - x_e) <= tol_bins
    )

    if (length(hit_idx)) {
      assigned[i] <- reps$event_id[hit_idx[1]]
    } else {
      new_id <- nrow(reps) + 1L
      reps   <- bind_rows(reps,
                          tibble(event_id = new_id, chr = x_chr,
                                 state = x_state, start_bin_chr = x_s,
                                 end_bin_chr = x_e,
                                 len_bins = seg_df$len_bins[i]))
      assigned[i] <- new_id
    }
  }

  seg_assign  <- seg_df %>% mutate(event_id = assigned)
  obs_support <- seg_assign %>%
    distinct(event_id, cell) %>%
    count(event_id, name = "obs_support")

  events <- reps %>%
    left_join(obs_support, by = "event_id") %>%
    mutate(obs_support = replace(obs_support, is.na(obs_support), 0L))

  list(events = events, seg_assign = seg_assign)
}

build_event_index <- function(events) {
  keys <- paste(events$chr, events$state, sep = "|")
  split(events, keys)
}

match_segments_to_events <- function(seg_df_cell, event_index,
                                      tol_bins = 1L) {
  if (!nrow(seg_df_cell)) return(integer(0))
  hit_ids <- integer(0)
  for (i in seq_len(nrow(seg_df_cell))) {
    key  <- paste(seg_df_cell$chr[i], seg_df_cell$state[i], sep = "|")
    cand <- event_index[[key]]
    if (is.null(cand) || !nrow(cand)) next
    keep <- abs(cand$start_bin_chr - seg_df_cell$start_bin_chr[i]) <= tol_bins &
            abs(cand$end_bin_chr   - seg_df_cell$end_bin_chr[i])   <= tol_bins
    if (any(keep)) hit_ids <- c(hit_ids, cand$event_id[keep])
  }
  unique(hit_ids)
}

## Null model: reposition each segment uniformly at random within
## its own chromosome, preserving segment length and chromosome
## identity. Controls for chromosome size and segment length while
## destroying the specific positional information being tested.
permute_cell_simple <- function(seg_df_cell, chr_nbins) {
  if (!nrow(seg_df_cell)) return(seg_df_cell)
  result <- seg_df_cell
  for (i in seq_len(nrow(seg_df_cell))) {
    ch <- seg_df_cell$chr[i]
    L  <- seg_df_cell$len_bins[i]
    n  <- chr_nbins[[ch]]
    if (is.null(n) || is.na(n) || n < L) next
    new_start <- sample.int(n - L + 1L, 1L)
    result$start_bin_chr[i] <- new_start
    result$end_bin_chr[i]   <- new_start + L - 1L
  }
  result
}

running_mean_sd <- function(sum_x, sum_x2, n) {
  mu   <- sum_x / n
  varv <- (sum_x2 - (sum_x^2) / n) / max(n - 1L, 1L)
  varv[varv < 0] <- 0
  list(mean = mu, sd = sqrt(varv))
}

## ============================================================
## 1) LOAD QC KEEP TABLE (once, outside sample loop)
## ============================================================

message("\nLoading QC keep table...")

qc_results <- readRDS(HIPSD_QC_RDS)
qc_base    <- qc_results$qc_base

if (!(".keep_final" %in% colnames(qc_base))) {
  keep_store          <- qc_results$keep_store
  qc_base$.keep_final <- keep_store[["resid"]]$keep_final
}

qc_hips_220 <- qc_base %>%
  filter(sample %in% hipsd_samples,
         resolution == "220kb",
         .keep_final) %>%
  select(sample, resolution, cell)

## PTA sample(s) carry a separate, bespoke per-cell QC object.
if (length(pta_samples)) {
  stopifnot(file.exists(PTA_QC_RDS))
  qc_pta     <- readRDS(PTA_QC_RDS)
  qc_pta_220 <- qc_pta %>%
    filter(sample %in% pta_samples, resolution == "220kb", keep_PTA) %>%
    select(sample, resolution, cell)
} else {
  qc_pta_220 <- tibble(sample = character(0),
                       resolution = character(0),
                       cell = character(0))
}

qc_220_all <- bind_rows(qc_hips_220, qc_pta_220)

## ============================================================
## 2) BUILD REFERENCE BIN GRID (once)
## ============================================================

message("Building reference autosomal grid from: ", REF_SAMPLE)

sce_ref        <- read_sce_for_sample(REF_SAMPLE, resolution, pta_samples)
rr_ref         <- rowRanges(sce_ref)
keep_aut_ref   <- .get_keep_mask_autosomes(rr_ref)
rr_ref_aut     <- rr_ref[keep_aut_ref]
bm_ref         <- build_bin_map(rr_ref_aut)
bin_map_global <- bm_ref$bin_map

message("Reference autosome bins: ", nrow(bin_map_global))
rm(sce_ref); gc()

## ============================================================
## 3) PER-SAMPLE LOOP
## ============================================================

for (sid in samples_to_run) {

  is_wave <- sid %in% WAVE_ARTIFACT_SAMPLES

  message("\n", strrep("=", 60))
  message("SAMPLE: ", sid,
          if (is_wave) "  [WAVE ARTIFACT -- results flagged]" else "")
  message(strrep("=", 60))

  ## Per-sample output directory
  outdir_s <- file.path(outdir_base, sid)
  dir.create(outdir_s, showWarnings = FALSE, recursive = TRUE)

  ## Checkpoint: skip if this sample already completed
  done_flag <- file.path(outdir_s, "COMPLETED.flag")
  if (file.exists(done_flag)) {
    message("  Already completed -- skipping. Delete COMPLETED.flag to rerun.")
    next
  }

  ## ----------------------------------------------------------
  ## 3a) Load SCE and map to reference grid
  ## ----------------------------------------------------------

  message("  Loading SCE...")
  sce        <- read_sce_for_sample(sid, resolution, pta_samples)
  qc_sub     <- qc_220_all %>% filter(sample == sid)
  keep_cells <- intersect(colnames(sce), qc_sub$cell)

  if (length(keep_cells) < 2L) {
    message("  Fewer than 2 QC-kept cells -- skipping ", sid)
    next
  }

  message("  QC-kept cells: ", length(keep_cells))
  sce <- sce[, keep_cells, drop = FALSE]

  rr       <- rowRanges(sce)
  keep_aut <- .get_keep_mask_autosomes(rr)
  rr_aut   <- rr[keep_aut]
  bm_tmp   <- build_bin_map(rr_aut)

  ## Map sample bins to reference grid by chr + bp coordinates.
  map_tbl <- bin_map_global %>%
    mutate(ref_idx = seq_len(n())) %>%
    left_join(
      bm_tmp$bin_map %>% select(chr, start_bp, end_bp,
                                 sample_idx = global_bin),
      by = c("chr", "start_bp", "end_bp")
    )

  cnm_raw  <- as.matrix(assay(sce, "integer")[keep_aut, , drop = FALSE])
  cnm_full <- matrix(NA_integer_,
                     nrow = nrow(bin_map_global),
                     ncol = ncol(cnm_raw))
  colnames(cnm_full) <- colnames(cnm_raw)

  present_ref_idx    <- which(!is.na(map_tbl$sample_idx))
  present_sample_idx <- map_tbl$sample_idx[present_ref_idx]
  cnm_full[present_ref_idx, ] <- cnm_raw[present_sample_idx, , drop = FALSE]

  rm(sce, cnm_raw); gc()

  ## Use this sample's OWN chr_nbins for shuffling: the callable
  ## space (blacklist-filtered bins) can differ between samples, and
  ## the per-sample null must respect this sample's callable space.
  chr_nbins_sample <- bm_tmp$chr_nbins

  ## ----------------------------------------------------------
  ## 3b) Extract segments per cell -- this sample only
  ## ----------------------------------------------------------

  message("  Extracting segments...")

  seg_list      <- list()
  cell_seg_list <- list()   # for permutation: keyed by cell id

  for (j in seq_len(ncol(cnm_full))) {
    cell <- colnames(cnm_full)[j]
    segs <- extract_segments_one_cell(
      cn_vec       = cnm_full[, j],
      bin_map      = bin_map_global,
      state_mode   = STATE_MODE,
      min_seg_bins = MIN_SEG_BINS
    )
    if (nrow(segs)) {
      seg_list[[length(seg_list) + 1L]] <- segs %>%
        mutate(sample = sid, cell = cell)
    }
    ## Store even if empty so the permutation loop iterates all cells
    cell_seg_list[[cell]] <- segs %>%
      select(chr, state, start_bin_chr, end_bin_chr, len_bins)
  }

  all_segs_s <- bind_rows(seg_list)
  n_cells_s  <- ncol(cnm_full)

  message("  Cells with segments: ",
          sum(vapply(cell_seg_list, nrow, integer(1)) > 0),
          " / ", n_cells_s)
  message("  Total segments: ", nrow(all_segs_s))

  if (!nrow(all_segs_s)) {
    message("  No segments found for ", sid, " -- writing empty results.")
    write_csv(tibble(), file.path(outdir_s, "candidate_events_permutationResults.csv"))
    file.create(done_flag)
    next
  }

  write_csv(all_segs_s,
            file.path(outdir_s, "observed_segments_perCell.csv"))

  ## ----------------------------------------------------------
  ## 3c) Collapse into candidate events -- this sample only
  ## ----------------------------------------------------------

  message("  Collapsing into candidate events...")

  collapsed  <- collapse_segments_to_candidates(all_segs_s, tol_bins = TOL_BINS)
  events     <- collapsed$events
  seg_assign <- collapsed$seg_assign

  ## Annotate with bp coordinates
  rep_coords <- bin_map_global %>%
    select(chr, bin_in_chr, start_bp, end_bp)

  events <- events %>%
    left_join(rep_coords %>% rename(start_bin_chr = bin_in_chr,
                                     rep_start_bp  = start_bp) %>%
                select(-end_bp),
              by = c("chr", "start_bin_chr")) %>%
    left_join(rep_coords %>% rename(end_bin_chr = bin_in_chr,
                                     rep_end_bp  = end_bp) %>%
                select(-start_bp),
              by = c("chr", "end_bin_chr")) %>%
    mutate(width_bp = rep_end_bp - rep_start_bp + 1L)

  ## Only test events with obs_support >= MIN_OBS_SUPPORT;
  ## single-cell events cannot demonstrate recurrence.
  events_test <- events %>%
    filter(obs_support >= MIN_OBS_SUPPORT)

  message("  Candidate events (total)          : ", nrow(events))
  message("  Candidate events (support >= ",
          MIN_OBS_SUPPORT, ")    : ", nrow(events_test))

  write_csv(events,     file.path(outdir_s, "candidate_events_allSupport.csv"))
  write_csv(seg_assign, file.path(outdir_s, "observed_segments_with_eventAssignments.csv"))

  if (!nrow(events_test)) {
    message("  No events with support >= ", MIN_OBS_SUPPORT,
            " for ", sid, " -- writing empty results.")
    write_csv(tibble(), file.path(outdir_s, "candidate_events_permutationResults.csv"))
    file.create(done_flag)
    next
  }

  ## test_idx bookkeeping (important, do not remove):
  ## events_test is the support>=MIN_OBS_SUPPORT subset, but
  ## match_segments_to_events() returns ORIGINAL event_ids
  ## (1..nrow(events)). The permutation accumulators are sized to
  ## nrow(events_test). So we assign each tested event a sequential
  ## position 1..nrow(events_test) and build a lookup from original
  ## event_id -> that position, applied before indexing perm_support.
  events_test <- events_test %>%
    mutate(test_idx = seq_len(n()))

  event_id_to_test_idx <- setNames(events_test$test_idx,
                                    as.character(events_test$event_id))

  event_index <- build_event_index(events_test)

  ## ----------------------------------------------------------
  ## 3d) Permutation test -- using only this sample's cells
  ## ----------------------------------------------------------

  message("  Running ", N_PERM, " permutations...")

  checkpoint_rds <- file.path(outdir_s, "permutation_checkpoint.rds")

  if (file.exists(checkpoint_rds)) {
    message("  Resuming from checkpoint...")
    ckpt       <- readRDS(checkpoint_rds)
    ge_count   <- ckpt$ge_count
    null_sum   <- ckpt$null_sum
    null_sum2  <- ckpt$null_sum2
    perms_done <- ckpt$perms_done
    message("  Resuming from perm ", perms_done, "/", N_PERM)
  } else {
    ge_count   <- integer(nrow(events_test))
    null_sum   <- numeric(nrow(events_test))
    null_sum2  <- numeric(nrow(events_test))
    perms_done <- 0L
  }

  t_start <- proc.time()["elapsed"]

  for (b in seq(perms_done + 1L, N_PERM)) {
    set.seed(b * 7919L + nchar(sid))   # reproducible, sample-specific seed

    perm_support <- integer(nrow(events_test))

    for (cell in names(cell_seg_list)) {
      segs <- cell_seg_list[[cell]]
      if (!nrow(segs)) next

      ## Shuffle this cell's segments within chromosomes
      segs_perm <- permute_cell_simple(segs, chr_nbins_sample)

      ## match_segments_to_events returns original event_ids --
      ## convert to sequential test_idx positions before indexing
      hit_ids_raw <- match_segments_to_events(segs_perm, event_index,
                                               tol_bins = TOL_BINS)
      if (length(hit_ids_raw)) {
        hit_pos <- event_id_to_test_idx[as.character(hit_ids_raw)]
        hit_pos <- hit_pos[!is.na(hit_pos)]
        if (length(hit_pos))
          perm_support[hit_pos] <- perm_support[hit_pos] + 1L
      }
    }

    ## Accumulate: how often did permuted support >= observed support?
    ge_count   <- ge_count  + as.integer(perm_support >= events_test$obs_support)
    null_sum   <- null_sum  + as.numeric(perm_support)
    null_sum2  <- null_sum2 + as.numeric(perm_support)^2
    perms_done <- b

    ## Checkpoint and progress message every PERM_BATCH_SIZE perms
    if (b %% PERM_BATCH_SIZE == 0L || b == N_PERM) {
      elapsed <- proc.time()["elapsed"] - t_start
      rate    <- b / max(elapsed, 1e-6)
      eta_min <- (N_PERM - b) / rate / 60
      message("    Perm ", b, "/", N_PERM,
              " | elapsed: ", round(elapsed / 60, 1), "min",
              " | ETA: ", round(eta_min, 1), "min")
      saveRDS(list(ge_count   = ge_count,
                   null_sum   = null_sum,
                   null_sum2  = null_sum2,
                   perms_done = perms_done),
              checkpoint_rds)
    }
  }

  ## ----------------------------------------------------------
  ## 3e) Compute statistics
  ## ----------------------------------------------------------

  message("  Computing statistics...")

  ms <- running_mean_sd(null_sum, null_sum2, N_PERM)

  events_res <- events_test %>%
    mutate(
      sample             = sid,
      n_cells_sample     = n_cells_s,
      wave_artifact_flag = is_wave,
      null_mean          = ms$mean,
      null_sd            = ms$sd,
      ## Standard pseudocount: conservative, avoids p=0
      empirical_p_ge_obs = (ge_count + 1L) / (N_PERM + 1L),
      ## FDR correction within this sample only
      fdr_bh             = p.adjust(empirical_p_ge_obs, method = "BH"),
      enrichment         = ifelse(null_mean > 0,
                                  obs_support / null_mean, NA_real_),
      sig_fdr05          = fdr_bh < 0.05,
      sig_fdr10          = fdr_bh < 0.10
    ) %>%
    arrange(empirical_p_ge_obs, desc(obs_support))

  write_csv(events_res,
            file.path(outdir_s, "candidate_events_permutationResults.csv"))

  n_sig <- sum(events_res$sig_fdr05, na.rm = TRUE)
  message("  FDR<0.05 events: ", n_sig, " / ", nrow(events_res))

  ## Summary row
  summary_s <- tibble(
    sample             = sid,
    wave_artifact      = is_wave,
    state_mode         = STATE_MODE,
    n_cells            = n_cells_s,
    n_total_segments   = nrow(all_segs_s),
    n_candidate_events = nrow(events),
    n_events_tested    = nrow(events_test),
    n_sig_fdr05        = n_sig,
    n_sig_fdr10        = sum(events_res$sig_fdr10, na.rm = TRUE),
    seg_per_cell_total = nrow(all_segs_s) / n_cells_s
  )

  write_csv(summary_s, file.path(outdir_s, "sample_summary.csv"))

  ## ----------------------------------------------------------
  ## 3f) Diagnostic plots
  ## ----------------------------------------------------------

  message("  Generating plots...")

  ## P-value histogram
  p_hist <- ggplot(events_res,
                   aes(x = empirical_p_ge_obs,
                       fill = fdr_bh < 0.05)) +
    geom_histogram(breaks = seq(0, 1, by = 0.05),
                   colour = "white", linewidth = 0.2) +
    scale_fill_manual(
      values = c("TRUE" = "#D62728", "FALSE" = "grey70"),
      labels = c("TRUE" = "FDR<0.05", "FALSE" = "NS"),
      name   = NULL
    ) +
    scale_y_continuous(labels = scales::comma,
                       expand = expansion(mult = c(0, 0.05))) +
    labs(
      title    = paste0(sid, " -- permutation p-value histogram (", STATE_MODE, ")"),
      subtitle = paste0("n=", nrow(events_res), " events tested | ",
                        "FDR<0.05: ", n_sig,
                        if (is_wave) " [WAVE ARTIFACT SAMPLE]" else ""),
      x = "Empirical p-value",
      y = "Number of candidate events"
    ) +
    theme_bw(base_size = 12)

  ggsave(file.path(outdir_s, "FIG_pvalue_histogram.pdf"),
         p_hist, width = 6, height = 4)

  ## Obs vs null mean scatter
  p_scatter <- ggplot(events_res,
                      aes(x = null_mean, y = obs_support,
                          colour = fdr_bh < 0.05)) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", colour = "grey50") +
    geom_point(size = 1.0, alpha = 0.6) +
    scale_colour_manual(
      values = c("TRUE" = "#D62728", "FALSE" = "grey60"),
      labels = c("TRUE" = "FDR<0.05", "FALSE" = "NS"),
      name   = NULL
    ) +
    labs(
      title    = paste0(sid, " -- observed vs null support (", STATE_MODE, ")"),
      subtitle = "Points above diagonal = more recurrent than chance",
      x = "Null mean support (permutations)",
      y = "Observed support (cells)"
    ) +
    theme_bw(base_size = 12)

  ggsave(file.path(outdir_s, "FIG_obs_vs_null.pdf"),
         p_scatter, width = 5, height = 4.5)

  ## Chr17 zoom with TP53 highlighted (useful for every sample)
  chr17_res <- events_res %>%
    filter(chr == TP53_CHR) %>%
    mutate(
      mid_bp      = (rep_start_bp + rep_end_bp) / 2,
      in_tp53_win = rep_start_bp <= TP53_MID + TP53_WIN_BP &
                    rep_end_bp   >= TP53_MID - TP53_WIN_BP
    )

  if (nrow(chr17_res) > 0) {
    p_chr17 <- ggplot(chr17_res,
                      aes(x = mid_bp / 1e6, y = obs_support,
                          colour = fdr_bh < 0.05,
                          shape  = in_tp53_win)) +
      annotate("rect",
               xmin = (TP53_MID - TP53_WIN_BP) / 1e6,
               xmax = (TP53_MID + TP53_WIN_BP) / 1e6,
               ymin = -Inf, ymax = Inf,
               fill = "#FFCCCC", alpha = 0.5) +
      annotate("rect",
               xmin = TP53_START / 1e6, xmax = TP53_END / 1e6,
               ymin = -Inf, ymax = Inf,
               fill = "#D62728", alpha = 0.7) +
      geom_point(size = 2, alpha = 0.8) +
      annotate("text", x = TP53_MID / 1e6, y = Inf,
               label = "TP53", vjust = 1.5, size = 3.5,
               fontface = "bold", colour = "#D62728") +
      scale_colour_manual(
        values = c("TRUE" = "#D62728", "FALSE" = "grey60"),
        labels = c("TRUE" = "FDR<0.05", "FALSE" = "NS"),
        name   = NULL
      ) +
      scale_shape_manual(
        values = c("TRUE" = 18, "FALSE" = 16),
        labels = c("TRUE" = "TP53 window", "FALSE" = "Other"),
        name   = NULL
      ) +
      labs(
        title    = paste0(sid, " -- Chr17 recurrent events (", STATE_MODE, ")"),
        subtitle = "Pink = TP53 +/-2Mb window. Red bar = TP53 gene body.",
        x = "Chr17 position (Mb)",
        y = "Observed cell support"
      ) +
      theme_bw(base_size = 12)

    ggsave(file.path(outdir_s, "FIG_chr17_tp53_zoom.pdf"),
           p_chr17, width = 8, height = 4)
  }

  ## Genome-wide Manhattan plot
  chr_offsets <- bin_map_global %>%
    group_by(chr) %>%
    summarise(chr_nbins_local = max(bin_in_chr), .groups = "drop") %>%
    arrange(factor(chr, levels = paste0("chr", 1:22))) %>%
    mutate(
      chr    = as.character(chr),
      offset = cumsum(c(0L, head(chr_nbins_local, -1L)))
    )

  events_plot <- events_res %>%
    left_join(chr_offsets, by = "chr") %>%
    mutate(
      x    = offset + (start_bin_chr + end_bin_chr) / 2,
      logp = -log10(empirical_p_ge_obs + 1e-10)
    )

  chr_label_pos <- events_plot %>%
    group_by(chr) %>%
    summarise(x_mid = mean(x), .groups = "drop")

  p_manhattan <- ggplot(events_plot,
                        aes(x = x, y = logp,
                            colour = fdr_bh < 0.05,
                            size   = fdr_bh < 0.05)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    scale_colour_manual(
      values = c("TRUE" = "#D62728", "FALSE" = "grey70"),
      labels = c("TRUE" = "FDR<0.05", "FALSE" = "NS"),
      name   = NULL
    ) +
    scale_size_manual(
      values = c("TRUE" = 1.2, "FALSE" = 0.4),
      guide  = "none"
    ) +
    scale_x_continuous(
      breaks = chr_label_pos$x_mid,
      labels = sub("chr", "", chr_label_pos$chr)
    ) +
    labs(
      title    = paste0(sid, " -- genome-wide CNV recurrence (", STATE_MODE, ")"),
      subtitle = paste0(
        "n=", length(keep_cells), " cells | ",
        "FDR<0.05: ", n_sig, " events",
        if (is_wave) " | [WAVE ARTIFACT -- interpret with caution]" else ""
      ),
      x = "Chromosome",
      y = expression(-log[10](empirical~P))
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.x      = element_text(size = 7),
          panel.grid.minor = element_blank(),
          legend.position  = "top")

  ggsave(file.path(outdir_s, "FIG_manhattan_genome_wide.pdf"),
         p_manhattan, width = 14, height = 4)

  ## Clean up checkpoint
  if (file.exists(checkpoint_rds)) {
    file.rename(checkpoint_rds,
                sub(".rds", "_COMPLETED.rds", checkpoint_rds, fixed = TRUE))
  }

  ## Mark sample as done
  writeLines(as.character(Sys.time()), done_flag)
  message("  DONE: ", sid)

  rm(cnm_full, cell_seg_list, events, events_res,
     seg_list, all_segs_s); gc()

} # end per-sample loop

## ============================================================
## 4) CROSS-SAMPLE SUMMARY
##    Run after all samples complete.
##    Identifies loci significant in 2+ samples independently.
## ============================================================

message("\n", strrep("=", 60))
message("CROSS-SAMPLE SUMMARY")
message(strrep("=", 60))

## Load all per-sample results
all_results_list <- list()

for (sid in SAMPLES_ALL) {
  res_csv <- file.path(outdir_base, sid,
                       "candidate_events_permutationResults.csv")
  if (!file.exists(res_csv)) {
    message("  Missing results for ", sid, " -- skipping in summary.")
    next
  }
  res <- read_csv(res_csv, show_col_types = FALSE)
  if (!nrow(res)) next
  all_results_list[[sid]] <- res %>% mutate(sample = sid)
}

if (length(all_results_list) == 0) {
  message("No per-sample results found yet. Run all samples first.")
  quit(save = "no")
}

all_results <- bind_rows(all_results_list)

write_csv(all_results,
          file.path(outdir_base, "all_samples_permutationResults.csv"))

## ----------------------------------------------------------
## 4a) Per-sample summary table
## ----------------------------------------------------------

summary_all <- lapply(SAMPLES_ALL, function(sid) {
  f <- file.path(outdir_base, sid, "sample_summary.csv")
  if (file.exists(f)) read_csv(f, show_col_types = FALSE) else NULL
}) %>%
  bind_rows()

write_csv(summary_all,
          file.path(outdir_base, "per_sample_summary_table.csv"))

message("\nPer-sample summary:")
print(summary_all %>%
      select(sample, wave_artifact, n_cells,
             n_events_tested, n_sig_fdr05, seg_per_cell_total))

## ----------------------------------------------------------
## 4b) Cross-sample overlap: loci significant in 2+ samples
##
## For each pair of FDR<0.05 events from different samples, check
## whether they overlap on the same chromosome with the same state.
## Two events overlap if: same chr, same state,
##   |start_a - start_b| <= cross_tol AND |end_a - end_b| <= cross_tol
## where cross_tol = TOL_BINS * 4 -- a more lenient tolerance than the
## within-sample matching, to account for events being defined
## independently in each sample's own collapse step.
## ----------------------------------------------------------

message("\nFinding cross-sample recurrent loci...")

sig_events <- all_results %>%
  filter(sig_fdr05,
         !wave_artifact_flag)   # exclude wave-artifact sample(s) from cross-sample analysis

if (nrow(sig_events) == 0) {
  message("No FDR<0.05 events found across samples yet.")
} else {

  cross_tol <- TOL_BINS * 4L

  sig_a <- sig_events %>%
    select(sample_a = sample, event_id_a = event_id,
           chr, state,
           start_a = start_bin_chr, end_a = end_bin_chr,
           obs_a = obs_support, fdr_a = fdr_bh,
           start_bp_a = rep_start_bp, end_bp_a = rep_end_bp)

  sig_b <- sig_events %>%
    select(sample_b = sample, event_id_b = event_id,
           chr, state,
           start_b = start_bin_chr, end_b = end_bin_chr,
           obs_b = obs_support, fdr_b = fdr_bh,
           start_bp_b = rep_start_bp, end_bp_b = rep_end_bp)

  cross_hits <- inner_join(sig_a, sig_b,
                           by = c("chr", "state"),
                           relationship = "many-to-many") %>%
    filter(
      sample_a < sample_b,   # avoid duplicates and self-pairs
      abs(start_a - start_b) <= cross_tol,
      abs(end_a   - end_b)   <= cross_tol
    ) %>%
    mutate(
      rep_start_bp = pmin(start_bp_a, start_bp_b),
      rep_end_bp   = pmax(end_bp_a,   end_bp_b)
    )

  message("  Cross-sample overlapping event pairs: ", nrow(cross_hits))

  ## Collapse into unique recurrent loci with sample list
  recurrent_loci <- cross_hits %>%
    group_by(chr, state, start_a, end_a) %>%
    summarise(
      n_samples        = n_distinct(c(sample_a, sample_b)),
      samples          = paste(sort(unique(c(sample_a, sample_b))),
                               collapse = ", "),
      min_fdr          = min(c(fdr_a, fdr_b), na.rm = TRUE),
      max_obs_support  = max(c(obs_a, obs_b), na.rm = TRUE),
      rep_start_bp     = min(rep_start_bp),
      rep_end_bp       = max(rep_end_bp),
      .groups          = "drop"
    ) %>%
    filter(n_samples >= 2) %>%
    arrange(desc(n_samples), min_fdr, desc(max_obs_support))

  message("  Recurrent loci in 2+ samples: ", nrow(recurrent_loci))

  write_csv(recurrent_loci,
            file.path(outdir_base,
                      paste0("cross_sample_recurrent_loci_", STATE_MODE, ".csv")))

  ## Flag TP53 locus specifically (deletions)
  tp53_recurrent <- recurrent_loci %>%
    filter(chr == TP53_CHR,
           state == "del",
           rep_start_bp <= TP53_END   + TP53_WIN_BP,
           rep_end_bp   >= TP53_START - TP53_WIN_BP)

  if (nrow(tp53_recurrent)) {
    message("\n  *** TP53 locus is recurrent in ", STATE_MODE,
            " across ", tp53_recurrent$n_samples[1], " samples ***")
    message("  Samples: ", tp53_recurrent$samples[1])
    write_csv(tp53_recurrent,
              file.path(outdir_base,
                        paste0("tp53_recurrent_loci_", STATE_MODE, ".csv")))
  } else {
    message("\n  TP53 locus did not reach cross-sample recurrence threshold.")
  }

  ## ----------------------------------------------------------
  ## 4c) Cross-sample summary bar chart
  ##     (samples ordered non-wave first; wave-artifact samples
  ##      dimmed and marked with '*'. Fill is auto-generated so no
  ##      sample IDs are baked into a colour map.)
  ## ----------------------------------------------------------

  if (nrow(summary_all)) {
    bar_df <- summary_all %>%
      mutate(wave_artifact = as.logical(wave_artifact))

    sample_levels <- bar_df %>%
      arrange(wave_artifact, sample) %>%
      pull(sample)

    bar_df <- bar_df %>%
      mutate(
        sample    = factor(sample, levels = sample_levels),
        alpha_val = ifelse(wave_artifact, 0.4, 1.0),
        label_val = ifelse(wave_artifact,
                           paste0(n_sig_fdr05, "*"),
                           as.character(n_sig_fdr05))
      )

    any_wave <- any(bar_df$wave_artifact)

    p_summary_bar <- ggplot(bar_df,
                            aes(x = sample, y = n_sig_fdr05,
                                fill = sample, alpha = alpha_val)) +
      geom_col(width = 0.65, colour = "black", linewidth = 0.3) +
      geom_text(aes(label = label_val),
                vjust = -0.4, size = 3) +
      scale_fill_hue(guide = "none") +
      scale_alpha_identity() +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                         labels = scales::comma) +
      labs(
        title    = paste0("Significant recurrent events per sample (",
                          STATE_MODE, ", FDR<0.05)"),
        subtitle = paste0("Per-sample permutation test | N=", N_PERM,
                          if (any_wave) " | *wave-artifact sample" else ""),
        x = NULL, y = "Number of FDR<0.05 events"
      ) +
      theme_classic(base_size = 12) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1))

    ggsave(file.path(outdir_base,
                     paste0("FIG_per_sample_sig_events_", STATE_MODE, ".pdf")),
           p_summary_bar, width = 6, height = 4.5)
  }
}

message("\n", strrep("=", 60))
message("ALL DONE. Results in:")
message("  ", outdir_base)
message(strrep("=", 60))
