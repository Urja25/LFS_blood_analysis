#
# Description:
#   Builds a panel of normals (PoN) from a set of .wig read-count files and
#   saves it as PoN.rds under <path.out>/<bin.size>kb/.
#
# Arguments:
#   files         Paths to .wig files used for PoN generation
#   bin.size      Bin size (kb) used for genome segmentation (must match the
#                 bin size used during .wig file generation)
#   genome.build  'hg19' or 'hg38'
#   chromosomes   Chromosomes to consider, e.g. c(1:22) or c(1:22, "X")
#   path.out      Output directory
#   gc.wig        GC-content wig (optional; falls back to ichorCNA extdata)
#   map.wig       Mappability wig (optional; falls back to ichorCNA extdata)
# -----------------------------------------------------------------------------

Panel.of.normals <- function(files, bin.size, genome.build = "hg19", chromosomes,
                             path.out, gc.wig = NULL, map.wig = NULL) {

  library(HMMcopy)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(data.table)
  library(tidyr)
  library(dplyr)
  library(ichorCNA)

  # Output directory for this bin size
  if (!dir.exists(file.path(path.out, paste0(bin.size, "kb"))))
    dir.create(file.path(path.out, paste0(bin.size, "kb")))

  # Reference files (use provided wigs, else fall back to ichorCNA extdata)
  gcWig  <- if (!is.null(gc.wig))  gc.wig  else system.file("extdata", paste0("gc_",  genome.build, "_", bin.size, "kb.wig"), package = "ichorCNA")
  mapWig <- if (!is.null(map.wig)) map.wig else system.file("extdata", paste0("map_", genome.build, "_", bin.size, "kb.wig"), package = "ichorCNA")
  if (genome.build == "hg19") centromeres <- system.file("extdata", "GRCh37.p13_centromere_UCSC-gapTable.txt", package = "ichorCNA")
  if (genome.build == "hg38") centromeres <- system.file("extdata", "GRCh38.GCA_000001405.2_centromere_acen.txt", package = "ichorCNA")

  # Parameters
  exons.bed   <- NULL
  genomeStyle <- "Ensembl"
  method      <- "median"
  chrs        <- as.character(chromosomes)
  seqlevelsStyle(chrs) <- genomeStyle
  centromeres <- read.delim(centromeres, header = TRUE, stringsAsFactors = FALSE, sep = "\t")
  seqlevelsStyle(centromeres$Chr) <- genomeStyle
  normalGR <- NULL

  # Build panel of normals
  for (i in 1:length(files)) {

    sid <- gsub(".wig", "", basename(files[i]))
    message("Loading normal file:", files[i])
    normal_reads <- wigToGRanges(files[i])
    seqlevelsStyle(normal_reads) <- genomeStyle
    message("Reading GC and mappability files")

    if (is.null(gcWig)) {
      stop("GC Wig file required")
    } else {
      gc <- wigToGRanges(gcWig)
      seqlevelsStyle(gc) <- genomeStyle
    }
    if (is.null(mapWig)) {
      message("Normalizing without mappability Wig file.")
      map <- NULL
    } else {
      map <- wigToGRanges(mapWig)
      seqlevelsStyle(map) <- genomeStyle
    }

    ## FILTER BY EXONS IF PROVIDED / add gc and map to RangedData object
    if (!is.null(exons.bed)) {
      targetedSequences <- read.delim(exons.bed, header = F, sep = "\t", skip = 86)
    } else {
      targetedSequences <- NULL
    }
    normal_counts <- loadReadCountsFromWig(normal_reads, chrs = chrs, gc = gc, map = map,
                                           centromere = centromeres, targetedSequences = targetedSequences,
                                           genomeStyle = genomeStyle)

    gender <- normal_counts$gender

    ### CORRECT FOR GC CONTENT AND MAPPABILITY BIASES ###
    message("Correcting ", sid)
    if (is.null(normalGR)) {
      normalGR <- normal_counts$counts
      values(normalGR) <- values(normalGR)$copy
      colnames(values(normalGR)) <- sid
    } else {
      values(normalGR)[[sid]] <- normal_counts$counts$copy
    }

    chrXMedian <- gender$chrXMedian
    chrXStr <- grep("X", chrs, value = TRUE)
    chrXInd <- as.character(seqnames(normalGR)) == chrXStr
    ## Normalize chrX
    values(normalGR)[[sid]][chrXInd] <- values(normalGR)[[sid]][chrXInd] - chrXMedian
  }

  # Collapse to per-bin median (or mean) across normals
  mat <- values(normalGR)
  if (method == "median") {
    medianVal <- apply(mat, 1, median, na.rm = TRUE)
  } else if (method == "mean") {
    medianVal <- apply(mat, 1, mean, na.rm = TRUE)
  } else {
    stop("method is not specified as median or mean.")
  }
  values(normalGR)[["Median"]] <- medianVal

  saveRDS(normalGR, file = file.path(path.out, paste0(bin.size, "kb"), "PoN.rds"))
}
