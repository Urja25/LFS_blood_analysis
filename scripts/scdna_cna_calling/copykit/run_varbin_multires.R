## ============================================================================
## CopyKit runVarbin at multiple resolutions
## ----------------------------------------------------------------------------
##
## Runs CopyKit::runVarbin for each sample in a sample sheet, at each requested
## resolution, and saves one CopyKit .rds per (sample, resolution). All
## non-essential runVarbin arguments are left at the package defaults.
##
## Usage:
##   COPYKIT_SAMPLES=copykit_samples.tsv Rscript run_varbin_multires.R
## ============================================================================

suppressPackageStartupMessages({
  library(copykit)
  library(BiocParallel)
})

## --------- config ---------

## Sample sheet: tab-separated, columns: sampleid, bam_dir, min_bincount
samples_tsv <- Sys.getenv("COPYKIT_SAMPLES", "copykit_samples.tsv")

## Resolutions to run. Must be one of copykit's supported values:
##   "55kb","110kb","195kb","220kb","280kb","500kb","1Mb","2.8Mb"
resolutions <- c("220kb", "500kb", "1Mb")

## Genome + read settings
genome_used    <- "hg38"
is_paired_flag <- TRUE
remove_Y_flag  <- FALSE

## Parallel workers and output directory
n_workers <- as.integer(Sys.getenv("COPYKIT_WORKERS", "40"))
out_base  <- Sys.getenv("COPYKIT_OUT", file.path(getwd(), "runVarbin_multiRes"))

## CopyKit may live in a custom R library on some systems: set COPYKIT_LIBPATH
## to prepend it (leave unset to use the default .libPaths()).
copykit_lib <- Sys.getenv("COPYKIT_LIBPATH", "")
if (nzchar(copykit_lib)) .libPaths(c(copykit_lib, .libPaths()))

## --------- setup ---------

register(MulticoreParam(workers = n_workers, progressbar = FALSE), default = TRUE)
dir.create(out_base, showWarnings = FALSE, recursive = TRUE)

samples_df <- read.delim(samples_tsv, stringsAsFactors = FALSE)

## --------- run helper ---------

run_one_varbin <- function(sample_id, bam_dir, mbc, resolution) {
  msg_prefix <- paste0("[", sample_id, " | ", resolution, "] ")
  message(msg_prefix, "Starting runVarbin...")

  bam_dir <- path.expand(bam_dir)
  if (!dir.exists(bam_dir)) {
    warning(msg_prefix, "BAM directory does not exist: ", bam_dir)
    return(invisible(NULL))
  }

  ck <- runVarbin(
    dir           = bam_dir,
    genome        = genome_used,
    resolution    = resolution,
    remove_Y      = remove_Y_flag,
    is_paired_end = is_paired_flag,
    min_bincount  = mbc
    ## method, vst, alpha, merge_levels_alpha, gamma, name, BPPARAM: defaults
  )

  message(msg_prefix, "runVarbin finished. n_bins = ", nrow(ck),
          " | n_cells = ", ncol(ck))

  sample_outdir <- file.path(out_base, sample_id)
  dir.create(sample_outdir, showWarnings = FALSE, recursive = TRUE)
  out_rds <- file.path(sample_outdir,
                       sprintf("%s_varbin_%s.rds", sample_id, resolution))
  saveRDS(ck, out_rds)
  message(msg_prefix, "Saved: ", out_rds)
  invisible(ck)
}

## --------- loop over samples x resolutions ---------

for (i in seq_len(nrow(samples_df))) {
  s   <- samples_df$sampleid[i]
  bd  <- samples_df$bam_dir[i]
  mbc <- samples_df$min_bincount[i]
  for (res in resolutions) {
    message("========================================")
    message("Sample: ", s, " | Resolution: ", res)
    message("========================================")
    try(run_one_varbin(s, bd, mbc, res), silent = FALSE)
  }
}

cat("\nAll runVarbin jobs finished.\nOutput in:\n",
    normalizePath(out_base), "\n")
