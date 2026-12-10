# Shared helpers: configuration, file locations, reading and writing tables, and selecting the
# ROIs of a comparison. Every script in analysis/ sources this file first.

suppressPackageStartupMessages(library(yaml))

REPO_DIR <- normalizePath(file.path(dirname(sys.frame(1)$ofile), ".."))

# Read config/study.yml (or the file named by GEOMX_CONFIG) and resolve the data and results folders.
load_config <- function(file = Sys.getenv("GEOMX_CONFIG", file.path(REPO_DIR, "config", "study.yml"))) {
  cfg <- read_yaml(file)
  resolve <- function(path) if (grepl("^(/|~)", path)) path.expand(path) else file.path(REPO_DIR, path)
  cfg$data_dir <- resolve(Sys.getenv("GEOMX_DATA_DIR", cfg$data_dir))
  cfg$results_dir <- resolve(Sys.getenv("GEOMX_RESULTS_DIR", cfg$results_dir))
  cfg
}

# Path to an input file listed under `inputs:` in the config
input_path <- function(cfg, key) file.path(cfg$data_dir, cfg$inputs[[key]])

# Path inside the results folder; the folder is created if needed
result_path <- function(cfg, ...) {
  path <- file.path(cfg$results_dir, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

# Folder inside the results folder, created if needed
result_dir <- function(cfg, ...) {
  path <- file.path(cfg$results_dir, ...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

# Tables are CSV files with decimal numbers written to 16 significant digits.
write_table <- function(x, path, digits = 16) {
  x <- as.data.frame(x)
  for (j in seq_along(x)) if (is.double(x[[j]])) x[[j]] <- sprintf(paste0("%.", digits, "g"), x[[j]])
  data.table::fwrite(x, path, na = "NA")
  message("wrote ", path)
}

read_table <- function(path) as.data.frame(data.table::fread(path, check.names = FALSE, na.strings = "NA"))

# Gene x ROI matrices are stored as a table with a Gene column, in an .xlsx or .csv file.
# The count and expression matrices of step 1 are .xlsx files, as in the published analysis: SpatialDecon
# output changes slightly with the last digits of its input, and this format reproduces it exactly.
write_matrix <- function(m, path) {
  x <- data.frame(Gene = rownames(m), m, check.names = FALSE)
  if (grepl("\\.xlsx$", path)) { writexl::write_xlsx(x, path); message("wrote ", path) } else write_table(x, path)
}
read_matrix <- function(path) {
  x <- if (grepl("\\.xlsx$", path)) as.data.frame(readxl::read_excel(path)) else read_table(path)
  m <- as.matrix(x[, -1])
  rownames(m) <- x$Gene
  m
}

# Outputs of the QC step, used by every later step
read_counts <- function(cfg) read_matrix(result_path(cfg, "qc", "filtered_counts.xlsx"))
read_expression <- function(cfg) read_matrix(result_path(cfg, "qc", "log2_q3_expression.xlsx"))
read_samples <- function(cfg) {
  s <- read_table(result_path(cfg, "qc", "samples.csv"))
  s$Block <- as.character(s$Block)
  rownames(s) <- s$SampleID
  s
}

# The comparisons in the config, each with its id and a file stem such as "C1"
comparisons <- function(cfg) {
  Map(function(id, cmp) c(cmp, id = id), names(cfg$comparisons), cfg$comparisons)
}

# ROIs of one comparison and their group. With a fixed block effect, blocks that do not have ROIs in
# both groups are dropped, because their effect cannot be estimated.
comparison_samples <- function(samples, cmp) {
  keep <- samples[[cmp$variable]] %in% c(cmp$reference, cmp$test)
  for (v in names(cmp$subset)) keep <- keep & samples[[v]] == cmp$subset[[v]]
  s <- samples[keep, ]
  s <- s[order(s[[cmp$variable]] != cmp$reference), ]          # reference ROIs first, original order kept
  s$Group <- factor(s[[cmp$variable]], levels = c(cmp$reference, cmp$test))
  if (cmp$block == "fixed") {
    both <- names(which(colSums(table(s$Group, s$Block) > 0) == 2))
    if (length(both) < length(unique(s$Block)))
      message(cmp$id, ": dropping blocks without ROIs in both groups: ",
              paste(setdiff(unique(s$Block), both), collapse = ", "))
    s <- s[s$Block %in% both, ]
  }
  s$Block <- droplevels(factor(s$Block))
  s
}

# Two-sided Wilcoxon rank-sum test of each feature between the two groups of every comparison, with
# BH adjustment across features within a comparison. scores: one row per ROI, SampleID plus feature columns.
# difference = mean(test) - mean(reference).
group_tests <- function(scores, features, samples, cfg) {
  rows <- lapply(comparisons(cfg), function(cmp) {
    s <- comparison_samples(samples, cmp)
    x <- scores[match(s$SampleID, scores$SampleID), ]
    ref <- s$Group == cmp$reference
    res <- do.call(rbind, lapply(features, function(f) {
      a <- x[[f]][ref]; b <- x[[f]][!ref]
      p <- if (length(a) >= 2 && length(b) >= 2 && var(c(a, b)) > 1e-12)
        suppressWarnings(wilcox.test(b, a)$p.value) else NA_real_
      data.frame(Comparison = cmp$id, Feature = f, Mean_reference = mean(a), Mean_test = mean(b),
                 Difference = mean(b) - mean(a), P_value = p)
    }))
    res$FDR <- p.adjust(res$P_value, method = "BH")
    res
  })
  do.call(rbind, rows)
}

# Attach sample annotation columns to a per-ROI score table
add_annotation <- function(scores, samples) merge(scores, samples, by = "SampleID", sort = FALSE)
