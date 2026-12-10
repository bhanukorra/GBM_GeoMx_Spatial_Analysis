# Cell-type deconvolution of the GeoMx ROIs: SpatialDecon (with SafeTME or a profile matrix built from
# single-cell data), CIBERSORT with LM22 and ESTIMATE (both through IOBR).
# All functions take the log2 Q3 expression matrix (genes x ROIs) and return one row per ROI.

suppressPackageStartupMessages(library(SpatialDecon))

# Turn a cell types x ROIs matrix into a table with one row per ROI
per_roi_table <- function(m) data.frame(SampleID = colnames(m), t(m), check.names = FALSE, row.names = NULL)

# Proportions from a spatialdecon() fit: prop_of_all when available, otherwise beta rescaled to sum to 1
fit_proportions <- function(fit) {
  if (is.matrix(fit$prop_of_all)) fit$prop_of_all else apply(fit$beta, 2, function(x) x / sum(x))
}

# SpatialDecon with the SafeTME matrix. The background is a constant per ROI: a low quantile of the
# ROI's expression over the signature genes. Returns the 18 SafeTME cell types and the 14 broader
# types obtained by merging subtypes with SpatialDecon's safeTME.matches (rescaled to sum to 1).
deconvolve_safetme <- function(expr_log2, background_quantile) {
  data("safeTME", package = "SpatialDecon", envir = environment())
  data("safeTME.matches", package = "SpatialDecon", envir = environment())
  norm <- 2^expr_log2[intersect(rownames(expr_log2), rownames(safeTME)), ]
  bg <- matrix(apply(norm, 2, quantile, probs = background_quantile), nrow(norm), ncol(norm),
               byrow = TRUE, dimnames = dimnames(norm))
  fit <- spatialdecon(norm = norm, bg = bg, X = safeTME[rownames(norm), ])
  merged <- collapseCellTypes(fit = fit, matching = safeTME.matches)
  merged <- apply(fit_proportions(merged), 2, function(x) x / sum(x))
  list(granular = per_roi_table(fit_proportions(fit)), merged = per_roi_table(merged))
}

# Profile matrix (genes x cell types) from single-cell counts with SpatialDecon::create_profile_matrix().
# Cells listed in `subtype_for` are labelled with their subtype (for example the malignant state).
single_cell_profile <- function(counts_file, metadata_file, settings) {
  counts <- data.table::fread(counts_file)
  mtx <- as.matrix(counts[, -1])
  rownames(mtx) <- counts[[1]]
  storage.mode(mtx) <- "double"
  meta <- as.data.frame(data.table::fread(metadata_file))
  meta <- meta[match(colnames(mtx), meta[[settings$cell_id_column]]), ]
  label <- ifelse(meta[[settings$cell_type_column]] == settings$subtype_for,
                  meta[[settings$subtype_column]], meta[[settings$cell_type_column]])
  message("Cells per type: ", paste(names(table(label)), table(label), sep = " = ", collapse = ", "))
  create_profile_matrix(mtx = mtx, cellAnnots = data.frame(cell_id = colnames(mtx), cell_type = label),
                        cellTypeCol = "cell_type", cellNameCol = "cell_id", matrixName = "single_cell_reference",
                        outDir = NULL, normalize = FALSE, minCellNum = settings$min_cells, minGenes = settings$min_genes)
}

# SpatialDecon with a profile matrix; background per ROI = negative probe geometric mean
deconvolve_with_profile <- function(expr_log2, profile, background) {
  genes <- intersect(rownames(expr_log2), rownames(profile))
  norm <- 2^expr_log2[genes, ]
  bg <- matrix(background[colnames(norm)], length(genes), ncol(norm), byrow = TRUE, dimnames = dimnames(norm))
  fit <- spatialdecon(norm = norm, bg = bg, X = profile[genes, ])
  per_roi_table(fit_proportions(fit))
}

# CIBERSORT (relative mode) with a signature matrix such as LM22, on linear-scale expression.
# The output keeps the cell fractions and CIBERSORT's P-value, Correlation and RMSE columns.
deconvolve_cibersort <- function(expr_log2, signature, permutations, quantile_normalization, seed) {
  set.seed(seed)
  res <- IOBR::CIBERSORT(sig_matrix = signature, mixture_file = as.data.frame(2^expr_log2),
                         perm = permutations, QN = quantile_normalization, absolute = FALSE)
  data.frame(SampleID = rownames(res), res, check.names = FALSE, row.names = NULL)
}

# ESTIMATE stromal, immune and combined scores and tumour purity. ESTIMATE ranks genes within each
# sample, so log2 or linear input gives the same scores.
estimate_scores <- function(expr_log2) {
  e <- as.data.frame(suppressMessages(suppressWarnings(IOBR::deconvo_tme(eset = expr_log2, method = "estimate"))))
  names(e) <- sub("_estimate$", "", names(e))
  data.frame(SampleID = e$ID, e[, setdiff(names(e), "ID")], check.names = FALSE)
}
