# =============================================================================
# ichorCNA copy-number & tumour-fraction estimation for bulk WGS
# -----------------------------------------------------------------------------
#
# The core ichorCNA HMM loop below (section 5) is adapted from runIchorCNA.R in
# the ichorCNA package (Broad Institute, GPL-3):
#   https://github.com/broadinstitute/ichorCNA
#
# Pipeline:
#   1. Locate BAM files for the samples listed in samples.txt
#   2. Generate binned read-count .wig files (HMMcopy readCounter)
#   3. Build a panel of normals
#   4. Run ichorCNA -> copy-number profiles + tumour fraction
#   5. Summarise tumour fractions to TumorFraction.txt
# =============================================================================

# ---- Packages ---------------------------------------------------------------
library(HMMcopy)
library(GenomicRanges)
library(GenomeInfoDb)
library(rlang)
library(data.table)
library(ichorCNA)
library(tidyr)
library(dplyr)
library(stringr)

# ---- CONFIG -----------------------------------------------------------------
# All machine-specific paths and sample IDs live here. Keep the real paths and
# samples.txt OUT of version control (both are covered by .gitignore).

# Directory containing the input BAM files
path.bam <- "path/to/bam"

# Regex identifying which BAMs in path.bam to process
bam.pattern <- "_bulk\\.bam$"

# Output directories
path.wig      <- "path/to/output/wig"
path.ichorCNA <- "path/to/output/ichorCNA"

# Sample IDs: one per line in a gitignored file (see samples.txt.example)
submission.ids <- readLines("samples.txt")

# Bin size for genome segmentation (kb)
bin.size <- 220

# Genome build and chromosomes to analyse
genome.build <- "hg19"
chromosomes  <- c(1:22, "X")

# GC + mappability reference wigs (must match bin.size and genome.build)
gcWig  <- "path/to/references/GRCh37-lite.gc.ws_220000.wig"
mapWig <- "path/to/references/GRCh37-lite.map.ws_220000.wig"

# HMMcopy readCounter binary
#   build from https://github.com/shahcompbio/hmmcopy_utils
readCounter.bin <- "path/to/hmmcopy_utils/bin/readCounter"
# Chromosomes passed to readCounter (includes Y)
readCounter.chrs <- "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X,Y"

# Helper providing Panel.of.normals() (original author: F. Janke)
source("Panel-of-normals.R")
# -----------------------------------------------------------------------------


# ---- 1) Output directories --------------------------------------------------
if (!dir.exists(file.path(path.wig, paste0(bin.size, "kb"))))
  dir.create(file.path(path.wig, paste0(bin.size, "kb")), recursive = TRUE)
if (!dir.exists(file.path(path.ichorCNA, paste0(bin.size, "kb"))))
  dir.create(file.path(path.ichorCNA, paste0(bin.size, "kb")), recursive = TRUE)


# ---- 2) Locate BAM files ----------------------------------------------------
# NOTE: as written, tumour and normal are drawn from the same set of BAMs;
# the panel of normals is therefore built from these same samples.
cancer <- list.files(path.bam, pattern = bam.pattern, full.names = TRUE)
cancer <- grep(paste(submission.ids, collapse = "|"), cancer, value = TRUE)

normal <- list.files(path.bam, pattern = bam.pattern, full.names = TRUE)
normal <- grep(paste(submission.ids, collapse = "|"), normal, value = TRUE)


# ---- 3) Generate .wig files with readCounter --------------------------------
for (i in seq_along(cancer)) {

  # Skip if the .wig already exists
  if (file.exists(file.path(path.wig, paste0(bin.size, "kb"),
                            paste0(submission.ids[i], ".wig")))) next()

  options("scipen" = 10)  # avoid scientific notation in the bin width
  command <- paste0(
    readCounter.bin,
    " -w ", bin.size * 1000,
    " --chromosome '", readCounter.chrs, "' -q 10 ",
    cancer[i], " > ",
    file.path(path.wig, paste0(bin.size, "kb"),
              gsub(".bam", ".wig", basename(cancer[i])))
  )
  system(command, intern = FALSE, wait = TRUE)
}


# ---- 4) Build panel of normals ----------------------------------------------
normal <- list.files(file.path(path.wig, paste0(bin.size, "kb")), full.names = TRUE)
normal <- normal[grep(paste(submission.ids, collapse = "|"), normal)]

Panel.of.normals(
  files        = normal,
  bin.size     = bin.size,
  gc.wig       = gcWig,
  map.wig      = mapWig,
  genome.build = genome.build,
  chromosomes  = chromosomes,
  path.out     = file.path(path.ichorCNA)
)


# ---- 5) Run ichorCNA --------------------------------------------------------
# Adapted from runIchorCNA.R (Broad Institute, GPL-3).
files <- list.files(file.path(path.wig, paste0(bin.size, "kb")), full.names = TRUE)
files <- files[grep(paste(submission.ids, collapse = "|"), files)]

for (i in 1:length(files)) {
  # Loading required reference files
  if (genome.build == "hg19") centromeres <- system.file("extdata", "GRCh37.p13_centromere_UCSC-gapTable.txt", package = "ichorCNA")
  if (genome.build == "hg38") centromeres <- system.file("extdata", "GRCh38.GCA_000001405.2_centromere_acen.txt", package = "ichorCNA")

  # Parameters
  exons.bed <- NULL
  genomeStyle <- "Ensembl"
  method <- "median"
  maleChrXLogRThres <- 0.80
  chrs <- as.character(chromosomes)
  chrNormalize <- as.character(chromosomes)
  chrTrain <- as.character(c(1:22))
  chrNormalize <- as.character(c(1:22))
  seqlevelsStyle(chrs) <- genomeStyle
  seqlevelsStyle(chrNormalize) <- genomeStyle
  centromeres <- read.delim(centromeres, header = TRUE, stringsAsFactors = FALSE, sep = "\t")
  seqlevelsStyle(centromeres$Chr) <- genomeStyle
  seqlevelsStyle(chrTrain) <- genomeStyle
  normalGR <- NULL
  normal_file <- NULL
  exons.bed <- NULL
  minMapScore <- 0.9
  flankLength <- 100000
  normal <- c(0.8, 0.9, 0.95, 0.99, 0.995)
  scStates <- c()
  lambda <- NULL
  lambdaScaleHyperParam <- 3
  estimateNormal <- TRUE
  estimatePloidy <- TRUE
  estimateScPrevalence <- TRUE
  maxFracCNASubclone <- 0.7
  maxFracGenomeSubclone <- 0.5
  minSegmentBins <- 50
  altFracThreshold <- 0.05
  ploidy <- c(2,3)
  coverage <- TRUE
  maxCN <- 3
  txnE <- 0.9999
  txnStrength <- 10000
  normalizeMaleX <- FALSE
  includeHOMD <- FALSE
  minTumFracToCorrect <- 0.1
  fracReadsInChrYForMale <- 0.001
  chrXMedianForMale <- -0.1
  libdir <- NULL
  plotFileType <- "pdf"
  plotYLim <- c(-2, 2)
  gender <- NULL
  normal_panel <- file.path(file.path(path.ichorCNA, paste0(bin.size, "kb")), paste0("PoN.rds"))

  patientID <- gsub(".wig", "", basename(files[i]))
  tumour_file <- files[i]

  if (!file.exists(file.path(file.path(path.ichorCNA, paste0(bin.size, "kb")), patientID))) {
    dir.create(file.path(file.path(path.ichorCNA, paste0(bin.size, "kb")), patientID))
  }
  outDir <- file.path(file.path(path.ichorCNA, paste0(bin.size, "kb")), patientID)
  outImage <- paste0(file.path(path.ichorCNA, paste0(bin.size, "kb")), "/", patientID, ".RData")

  ## load ichorCNA library or source R scripts
  if (!is.null(libdir) && libdir != "None") {
    source(paste0(libdir, "/R/utils.R"))
    source(paste0(libdir, "/R/segmentation.R"))
    source(paste0(libdir, "/R/EM.R"))
    source(paste0(libdir, "/R/output.R"))
    source(paste0(libdir, "/R/plotting.R"))
  } else {
    library(ichorCNA)
  }

  ## load seqinfo
  seqinfo <- getSeqInfo(genome.build, genomeStyle)

  if (substr(tumour_file, nchar(tumour_file) - 2, nchar(tumour_file)) == "wig") {
    wigFiles <- data.frame(cbind(patientID, tumour_file))
  } else {
    wigFiles <- read.delim(tumour_file, header = F, as.is = T)
  }

  ## FILTER BY EXONS IF PROVIDED / add gc and map to GRanges object
  if (is.null(exons.bed) || exons.bed == "None" || exons.bed == "NULL") {
    targetedSequences <- NULL
  } else {
    targetedSequences <- read.delim(exons.bed, header = T, sep = "\t")
  }

  ## LOAD IN WIG FILES
  numSamples <- nrow(wigFiles)

  tumour_copy <- list()
  for (i in 1:numSamples) {
    id <- wigFiles[i, 1]
    dir.create(paste0(outDir, "/", id, "/"), recursive = TRUE)
    message("Loading tumour file:", wigFiles[i, 1])
    tumour_reads <- ichorCNA::wigToGRanges(as.character(wigFiles[i, 2]))

    ## LOAD GC/MAP WIG FILES
    binSize <- as.data.frame(tumour_reads[1, ])$width
    message("Reading GC and mappability files")
    if (is.null(gcWig) || gcWig == "None" || gcWig == "NULL") {
      stop("GC wig file is required")
    }
    gc <- ichorCNA::wigToGRanges(gcWig)
    if (is.null(mapWig) || mapWig == "None" || mapWig == "NULL") {
      message("No mappability wig file input, excluding from correction")
      map <- NULL
    } else {
      map <- ichorCNA::wigToGRanges(mapWig)
    }
    message("Correcting Tumour")

    counts <- ichorCNA::loadReadCountsFromWig(tumour_reads, chrs = chrs, gc = gc, map = map,
                                              centromere = centromeres, flankLength = flankLength,
                                              targetedSequences = targetedSequences, chrXMedianForMale = chrXMedianForMale,
                                              genomeStyle = genomeStyle, fracReadsInChrYForMale = fracReadsInChrYForMale,
                                              chrNormalize = chrNormalize, mapScoreThres = minMapScore)
    tumour_copy[[id]] <- counts$counts
    gender <- counts$gender
    ## load in normal file if provided
    if (!is.null(normal_file) && normal_file != "None" && normal_file != "NULL") {
      message("Loading normal file:", normal_file)
      normal_reads <- ichorCNA::wigToGRanges(normal_file)
      message("Correcting Normal")
      counts <- loadReadCountsFromWig(normal_reads, chrs = chrs, gc = gc, map = map,
                                      centromere = centromeres, flankLength = flankLength, targetedSequences = targetedSequences,
                                      genomeStyle = genomeStyle, chrNormalize = chrNormalize, mapScoreThres = minMapScore)
      normal_copy <- counts$counts
      gender.normal <- counts$gender
    } else {
      normal_copy <- NULL
    }

    ### DETERMINE GENDER ###
    message("Determining gender...", appendLF = FALSE)
    gender.mismatch <- FALSE
    if (!is.null(normal_copy)) {
      if (gender$gender != gender.normal$gender) {
        gender.mismatch <- TRUE
      }
    }
    message("Gender ", gender$gender)

    ## NORMALIZE GENOME-WIDE BY MATCHED NORMAL OR NORMAL PANEL (MEDIAN)
    tumour_copy[[id]] <- ichorCNA::normalizeByPanelOrMatchedNormal(tumour_copy[[id]], chrs = chrs,
                                                                   normal_panel = normal_panel, normal_copy = normal_copy,
                                                                   gender = gender$gender, normalizeMaleX = normalizeMaleX)

    ### OUTPUT FILE ###
    outMat <- as.data.frame(tumour_copy[[id]])
    outMat <- outMat[, c("seqnames", "start", "end", "copy")]
    colnames(outMat) <- c("chr", "start", "end", "log2_TNratio_corrected")
    outFile <- paste0(outDir, "/", id, ".correctedDepth.txt")
    message(paste("Outputting to:", outFile))
    write.table(outMat, file = outFile, row.names = F, col.names = T, quote = F, sep = "\t")

  } ## end of for each sample

  chrInd <- as.character(seqnames(tumour_copy[[1]])) %in% chrTrain
  ## get positions that are valid
  valid <- tumour_copy[[1]]$valid
  if (length(tumour_copy) >= 2) {
    for (i in 2:length(tumour_copy)) {
      valid <- valid & tumour_copy[[i]]$valid
    }
  }

  ### RUN HMM ###
  ptmTotalSolutions <- proc.time()
  results <- list()
  loglik <- as.data.frame(matrix(NA, nrow = length(normal) * length(ploidy), ncol = 7,
                                 dimnames = list(c(), c("init", "n_est", "phi_est", "BIC",
                                                        "Frac_genome_subclonal", "Frac_CNA_subclonal", "loglik"))))
  counter <- 1
  compNames <- rep(NA, nrow(loglik))
  mainName <- rep(NA, length(normal) * length(ploidy))
  #### restart for purity and ploidy values ####
  for (n in normal) {
    for (p in ploidy) {
      if (n == 0.95 & p != 2) {
        next
      }
      logR <- as.data.frame(lapply(tumour_copy, function(x) { x$copy }))
      param <- getDefaultParameters(logR[valid & chrInd, , drop = F], maxCN = maxCN, includeHOMD = includeHOMD,
                                    ct.sc = scStates, ploidy = floor(p), e = txnE, e.same = 50, strength = txnStrength)
      param$phi_0 <- rep(p, numSamples)
      param$n_0 <- rep(n, numSamples)

      ############################################
      ######## CUSTOM PARAMETER SETTINGS #########
      ############################################
      # 0.1x cfDNA
      if (is.null(lambda)) {
        logR.var <- 1 / ((apply(logR, 2, sd, na.rm = TRUE) / sqrt(length(param$ct))) ^ 2)
        param$lambda <- rep(logR.var, length(param$ct))
        param$lambda[param$ct %in% c(2)] <- logR.var
        param$lambda[param$ct %in% c(1, 3)] <- logR.var
        param$lambda[param$ct >= 4] <- logR.var / 5
        param$lambda[param$ct == max(param$ct)] <- logR.var / 15
        param$lambda[param$ct.sc.status] <- logR.var / 10
      } else {
        param$lambda[param$ct %in% c(2)] <- lambda[2]
        param$lambda[param$ct %in% c(1)] <- lambda[1]
        param$lambda[param$ct %in% c(3)] <- lambda[3]
        param$lambda[param$ct >= 4] <- lambda[4]
        param$lambda[param$ct == max(param$ct)] <- lambda[2] / 15
        param$lambda[param$ct.sc.status] <- lambda[2] / 10
      }
      param$alphaLambda <- rep(lambdaScaleHyperParam, length(param$ct))

      #############################################
      ################ RUN HMM ####################
      #############################################
      hmmResults.cor <- HMMsegment(tumour_copy, valid, dataType = "copy",
                                   param = param, chrTrain = chrTrain, maxiter = 50,
                                   estimateNormal = estimateNormal, estimatePloidy = estimatePloidy,
                                   estimateSubclone = estimateScPrevalence, verbose = TRUE)

      for (s in 1:numSamples) {
        iter <- hmmResults.cor$results$iter
        id <- names(hmmResults.cor$cna)[s]

        ## convert full diploid solution to have 1.0 normal / 0.0 purity
        segsS <- hmmResults.cor$results$segs[[s]]
        segsS <- segsS[segsS$chr %in% chrTrain, ]
        segAltInd <- which(segsS$event != "NEUT")
        maxBinLength = -Inf
        if (sum(segAltInd) > 0) {
          maxInd <- which.max(segsS$end[segAltInd] - segsS$start[segAltInd] + 1)
          maxSegRD <- GRanges(seqnames = segsS$chr[segAltInd[maxInd]],
                              ranges = IRanges(start = segsS$start[segAltInd[maxInd]], end = segsS$end[segAltInd[maxInd]]))
          hits <- findOverlaps(query = maxSegRD, subject = tumour_copy[[s]][valid, ])
          maxBinLength <- length(subjectHits(hits))
        }
        ## proportion of total bins altered
        cnaS <- hmmResults.cor$cna[[s]]
        altInd <- cnaS[cnaS$chr %in% chrTrain, "event"] == "NEUT"
        altFrac <- sum(!altInd, na.rm = TRUE) / length(altInd)
        if ((maxBinLength <= minSegmentBins) & (altFrac <= altFracThreshold)) {
          hmmResults.cor$results$n[s, iter] <- 1.0
        }

        # correct integer copy number based on estimated purity and ploidy
        correctedResults <- correctIntegerCN(cn = hmmResults.cor$cna[[s]],
                                             segs = hmmResults.cor$results$segs[[s]],
                                             purity = 1 - hmmResults.cor$results$n[s, iter], ploidy = hmmResults.cor$results$phi[s, iter],
                                             cellPrev = 1 - hmmResults.cor$results$sp[s, iter],
                                             maxCNtoCorrect.autosomes = maxCN, maxCNtoCorrect.X = maxCN, minPurityToCorrect = minTumFracToCorrect,
                                             gender = gender$gender, chrs = chrs, correctHOMD = includeHOMD)
        hmmResults.cor$results$segs[[s]] <- correctedResults$segs
        hmmResults.cor$cna[[s]] <- correctedResults$cn

        ## plot solution
        outPlotFile <- paste0(outDir, "/", id, "/", id, "_genomeWide_", "n", n, "-p", p)
        mainName[counter] <- paste0(id, ", n: ", n, ", p: ", p, ", log likelihood: ", signif(hmmResults.cor$results$loglik[hmmResults.cor$results$iter], digits = 4))
        plotGWSolution(hmmResults.cor, s = s, outPlotFile = outPlotFile, plotFileType = plotFileType,
                       logR.column = "logR", call.column = "Corrected_Call",
                       plotYLim = plotYLim, estimateScPrevalence = estimateScPrevalence, seqinfo = seqinfo, main = mainName[counter])
      }
      iter <- hmmResults.cor$results$iter
      results[[counter]] <- hmmResults.cor
      loglik[counter, "loglik"] <- signif(hmmResults.cor$results$loglik[iter], digits = 4)
      subClonalBinCount <- unlist(lapply(hmmResults.cor$cna, function(x) { sum(x$subclone.status) }))
      fracGenomeSub <- subClonalBinCount / unlist(lapply(hmmResults.cor$cna, function(x) { nrow(x) }))
      fracAltSub <- subClonalBinCount / unlist(lapply(hmmResults.cor$cna, function(x) { sum(x$copy.number != 2) }))
      fracAltSub <- lapply(fracAltSub, function(x) { if (is.na(x)) { 0 } else { x } })
      loglik[counter, "Frac_genome_subclonal"] <- paste0(signif(fracGenomeSub, digits = 2), collapse = ",")
      loglik[counter, "Frac_CNA_subclonal"] <- paste0(signif(as.numeric(fracAltSub), digits = 2), collapse = ",")
      loglik[counter, "init"] <- paste0("n", n, "-p", p)
      loglik[counter, "n_est"] <- paste(signif(hmmResults.cor$results$n[, iter], digits = 2), collapse = ",")
      loglik[counter, "phi_est"] <- paste(signif(hmmResults.cor$results$phi[, iter], digits = 4), collapse = ",")

      counter <- counter + 1
    }
  }
  elapsedTimeSolutions <- proc.time() - ptmTotalSolutions
  message("Total ULP-WGS HMM Runtime: ", format(elapsedTimeSolutions[3] / 60, digits = 2), " min.")

  ### SELECT SOLUTION WITH LARGEST LIKELIHOOD ###
  loglik <- loglik[!is.na(loglik$init), ]
  if (estimateScPrevalence) {
    fracInd <- which(loglik[, "Frac_CNA_subclonal"] <= maxFracCNASubclone &
                       loglik[, "Frac_genome_subclonal"] <= maxFracGenomeSubclone)
    if (length(fracInd) > 0) {
      ind <- fracInd[order(loglik[fracInd, "loglik"], decreasing = TRUE)]
    } else {
      ind <- order(as.numeric(loglik[, "loglik"]), decreasing = TRUE)
    }
  } else {
    ind <- order(as.numeric(loglik[, "loglik"]), decreasing = TRUE)
  }

  # new loop by order of solutions (ind)
  outPlotFile <- paste0(outDir, "/", id, "/", id, "_genomeWide_all_sols")
  for (i in 1:length(ind)) {
    hmmResults.cor <- results[[ind[i]]]
    turnDevOff <- FALSE
    turnDevOn <- FALSE
    if (i == 1) {
      turnDevOn <- TRUE
    }
    if (i == length(ind)) {
      turnDevOff <- TRUE
    }
    plotGWSolution(hmmResults.cor, s = s, outPlotFile = outPlotFile, plotFileType = "pdf",
                   logR.column = "logR", call.column = "Corrected_Call",
                   plotYLim = plotYLim, estimateScPrevalence = estimateScPrevalence,
                   seqinfo = seqinfo,
                   turnDevOn = turnDevOn, turnDevOff = turnDevOff, main = mainName[ind[i]])
  }

  hmmResults.cor <- results[[ind[1]]]
  hmmResults.cor$results$loglik <- as.data.frame(loglik)
  hmmResults.cor$results$gender <- gender$gender
  hmmResults.cor$results$chrYCov <- gender$chrYCovRatio
  hmmResults.cor$results$chrXMedian <- gender$chrXMedian
  hmmResults.cor$results$coverage <- coverage

  outputHMM(cna = hmmResults.cor$cna, segs = hmmResults.cor$results$segs,
            results = hmmResults.cor$results, patientID = patientID, outDir = outDir)
  outFile <- paste0(outDir, "/", patientID, ".params.txt")
  outputParametersToFile(hmmResults.cor, file = outFile)

  ## plot solutions for all samples
  plotSolutions(hmmResults.cor, tumour_copy, chrs, outDir, numSamples = numSamples,
                logR.column = "logR", call.column = "Corrected_Call",
                plotFileType = plotFileType, plotYLim = plotYLim, seqinfo = seqinfo,
                estimateScPrevalence = estimateScPrevalence, maxCN = maxCN)


  # ---- 6) Summarise tumour fraction + ploidy across samples -----------------
  if (i == length(files)) {

    for (i in 1:length(files)) {
      name <- gsub(".wig", "", basename(files[i]))

      file <- data.frame(fread(file.path(file.path(path.ichorCNA, paste0(bin.size, "kb")), name, paste0(name, ".params.txt")), sep = ";"))
      file <- file[c(6:7), ]
      file <- data.frame(do.call("rbind", strsplit(as.character(file), "\t", fixed = TRUE)))
      file[, 1] <- gsub(":", "", file[, 1])
      file[, 2] <- as.numeric(as.character(file[, 2]))
      file <- data.frame(Sample_ID = name, Tumor.fraction = file[1, 2], Ploidy = file[2, 2])

      if (i == 1) TFx <- file
      if (i != 1) TFx <- rbind(TFx, file)
    }

    fwrite(TFx, file = file.path(file.path(path.ichorCNA, paste0(bin.size, "kb")), "TumorFraction.txt"))
  }
}
