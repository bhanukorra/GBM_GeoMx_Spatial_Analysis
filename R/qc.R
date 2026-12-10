# GeoMx WTA preprocessing with GeomxTools: read the DCC files, segment QC, probe QC, aggregation to
# genes, LOQ gene filter and Q3 normalization.

suppressPackageStartupMessages({
  library(GeomxTools)
  library(NanoStringNCTools)
  library(Biobase)
})

# Annotation sheet -> one row per ROI with SampleID, Block and the variables named in the config
read_annotation <- function(cfg) {
  a <- as.data.frame(readxl::read_excel(input_path(cfg, "annotation_file")))
  a <- a[!is.na(a[[cfg$annotation$sample_column]]), ]
  out <- data.frame(SampleID = sub("\\.dcc$", "", a[[cfg$annotation$sample_column]]),
                    Block = as.character(a[[cfg$annotation$block_column]]))
  for (v in names(cfg$annotation$variables)) {
    def <- cfg$annotation$variables[[v]]
    raw <- as.character(a[[def$column]])
    if (!all(raw %in% names(def$values))) stop("Unmapped values in ", def$column, ": ",
                                              paste(setdiff(raw, names(def$values)), collapse = ", "))
    out[[v]] <- unlist(def$values)[raw]
  }
  out
}

# Read all DCC files with the PKC and the annotation into a NanoStringGeoMxSet
read_geomx <- function(cfg, annotation) {
  sheet <- tempfile(fileext = ".xlsx")
  on.exit(unlink(sheet))
  # annotation columns become protocol data; SampleID stays in the phenoData (aggregateCounts() needs a column there)
  writexl::write_xlsx(data.frame(Sample_ID = annotation$SampleID, annotation), sheet)
  readNanoStringGeoMxSet(
    dccFiles = list.files(input_path(cfg, "dcc_dir"), pattern = "\\.dcc$", full.names = TRUE),
    pkcFiles = input_path(cfg, "pkc_file"),
    phenoDataFile = sheet, phenoDataSheet = NULL, phenoDataDccColName = "Sample_ID",
    protocolDataColNames = setdiff(names(annotation), "SampleID"))
}

# Flag segments with setSegmentQCFlags() and drop those failing any flag in cfg$qc$remove_flags.
# Returns the filtered object and a table of the flags for every segment.
segment_qc <- function(gx, cfg) {
  gx <- shiftCountsOne(gx, useDALogic = TRUE)
  gx <- setSegmentQCFlags(gx, qcCutoffs = cfg$qc$segment)
  flags <- protocolData(gx)[["QCFlags"]]
  fail <- rowSums(as.matrix(flags[, intersect(cfg$qc$remove_flags, colnames(flags)), drop = FALSE])) > 0
  report <- data.frame(SampleID = sub("\\.dcc$", "", colnames(gx)), flags, Removed = fail, check.names = FALSE)
  list(gx = gx[, !fail], report = report)
}

# Background for SpatialDecon: geometric mean of the negative probe counts listed in each ROI's DCC file
# (probes with zero counts are not listed). Negative probes are those of the PKC's "Negative" code classes.
negative_background <- function(cfg, sample_ids) {
  pkc <- jsonlite::fromJSON(input_path(cfg, "pkc_file"))
  neg <- pkc$Targets[grepl("^Negative", pkc$Targets$CodeClass), ]
  neg_ids <- unlist(lapply(neg$Probes, `[[`, "RTS_ID"))
  sapply(sample_ids, function(id) {
    lines <- readLines(file.path(input_path(cfg, "dcc_dir"), paste0(id, ".dcc")))
    codes <- lines[(grep("^<Code_Summary>$", lines) + 1):(grep("^</Code_Summary>$", lines) - 1)]
    counts <- do.call(rbind, strsplit(codes, ","))
    x <- as.numeric(counts[counts[, 1] %in% neg_ids, 2])
    exp(mean(log(pmax(x, 1))))
  })
}

# Drop probes flagged LowProbeRatio by setBioProbeQCFlags(), then aggregate probes to genes
probe_qc_and_aggregate <- function(gx, cfg) {
  gx <- setBioProbeQCFlags(gx, qcCutoffs = cfg$qc$probe)
  gx <- gx[!fData(gx)[["QCFlags"]]$LowProbeRatio, ]
  pData(gx)$slide_name <- "slide"      # aggregateCounts() needs a slide name
  aggregateCounts(gx)
}

# Keep genes whose count is above the ROI's LOQ in at least min_detection_fraction of the ROIs.
# LOQ = loq_multiplier x the aggregated negative probe count (geometric mean of the negative probes).
loq_filter <- function(target, cfg) {
  neg <- exprs(target)[fData(target)$CodeClass == "Negative", , drop = FALSE]
  if (nrow(neg) != 1) stop("expected one aggregated negative control row, found ", nrow(neg))
  loq <- neg[1, ] * cfg$qc$loq_multiplier
  counts <- exprs(target)[fData(target)$CodeClass == "Endogenous", ]
  above <- sweep(counts, 2, loq, ">")
  detection <- rowMeans(above)
  keep <- detection >= cfg$qc$min_detection_fraction
  list(counts = counts[keep, ], loq = loq,
       detection = data.frame(Gene = rownames(counts), Detection_fraction = detection, Kept = keep),
       genes_above_loq = colSums(above[keep, ]))
}

# Upper-quartile (Q3) normalization: divide each ROI by its 75th percentile and rescale to the
# geometric mean of the Q3 values. Returns log2(normalized + 1).
q3_normalize <- function(counts) {
  q3 <- apply(counts, 2, quantile, probs = 0.75)
  norm <- t(t(counts) / q3) * exp(mean(log(q3)))
  log2(norm + 1)
}
