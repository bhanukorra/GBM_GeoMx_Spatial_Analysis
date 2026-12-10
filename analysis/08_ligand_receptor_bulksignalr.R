#!/usr/bin/env Rscript
# Step 8. BulkSignalR differential ligand-receptor inference for every comparison and every max_pval
# in the config. Run with R >= 4.5 (BulkSignalR 1.5.0); needs the limma-voom tables from step 2.
# Output (results/bulksignalr/maxp_<value>/<id>_pairs.csv): one row per ligand-receptor-pathway hit;
#   Up_in = group in which the pair is higher; L.logFC and R.logFC are on that group's scale.
#   results/bulksignalr/summary.csv: number of hits and unique pairs per comparison and cutoff.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
cfg <- load_config()
source(file.path(REPO_DIR, "R", "ligand_receptor.R"))
register_offline_resources()
suppressPackageStartupMessages(library(BulkSignalR))

expr <- read_expression(cfg)
samples <- read_samples(cfg)
settings <- cfg$bulksignalr

summary <- list()
for (cmp in comparisons(cfg)) {
  s <- comparison_samples(samples, cmp)
  deg <- read_table(result_path(cfg, "differential_expression", paste0(cmp$id, "_DEG.csv")))
  genes <- rownames(expr)[rownames(expr) %in% deg$Gene]        # genes tested by limma-voom
  for (p in settings$max_pval) {
    hits <- bsr_comparison(expr[genes, ], deg, s, cmp, p, settings)
    if (is.null(hits)) hits <- data.frame(L = character(0), R = character(0), Up_in = character(0))
    write_table(hits, result_path(cfg, "bulksignalr", paste0("maxp_", p), paste0(cmp$id, "_pairs.csv")))
    summary[[length(summary) + 1]] <- data.frame(
      Comparison = cmp$id, max_pval = p, Hits = nrow(hits),
      Unique_pairs = length(unique(paste(hits$L, hits$R))),
      Up_in_test = sum(hits$Up_in == cmp$test), Up_in_reference = sum(hits$Up_in == cmp$reference))
  }
}
summary <- do.call(rbind, summary)
write_table(summary, result_path(cfg, "bulksignalr", "summary.csv"))
print(summary, row.names = FALSE)
