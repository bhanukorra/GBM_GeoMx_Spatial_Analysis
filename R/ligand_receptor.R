# Differential ligand-receptor inference with BulkSignalR (v1.5.0, needs R >= 4.5).
# The gene statistics come from the limma-voom table of the same comparison (step 2): each gene's
# BH-adjusted P value is passed to BulkSignalR as its P value, so max_pval acts as an FDR cutoff on genes.
# BulkSignalR's own qval column is a second BH adjustment, across ligand-receptor pairs.
# Call register_offline_resources() before library(BulkSignalR) (see the end of this file).

# One direction of a comparison. `up` is the group whose higher expression is tested: cluster B = `up`,
# cluster A = the other group, logFC = up - other, expr = mean log2 expression in cluster A.
bsr_direction <- function(model, deg, expr, cols_up, cols_other, sign, name, max_pval, settings) {
  stats <- data.frame(pval = deg$adj.P.Val, logFC = sign * deg$logFC,
                      expr = rowMeans(expr[, cols_other, drop = FALSE]), row.names = deg$Gene)
  cc <- BSRClusterComp(model, as.integer(cols_other), as.integer(cols_up), stats)
  model <- addClusterComp(model, cc, name)
  inf <- BSRInferenceComp(model, cmp.name = name, reference = settings$reference, fdr.proc = "BH",
                          max.pval = max_pval, min.logFC = settings$min_log2fc)
  LRinter(inf)
}

# Both directions of one comparison at one max_pval. Returns one row per ligand-receptor-pathway hit
# with Up_in = the group in which the pair is higher.
bsr_comparison <- function(expr_log2, deg, s, cmp, max_pval, settings) {
  deg <- deg[match(rownames(expr_log2), deg$Gene), ]
  model <- BSRDataModelComp(expr_log2[, s$SampleID], normalize = FALSE, log.transformed = TRUE,
                            method = "UQ", min.LR.found = settings$min_lr_found)
  ref <- which(s$Group == cmp$reference); test <- which(s$Group == cmp$test)
  run <- function(cols_up, cols_other, sign, group) {
    r <- tryCatch(bsr_direction(model, deg, expr_log2[, s$SampleID], cols_up, cols_other, sign,
                                paste(cmp$id, group, max_pval, sep = "_"), max_pval, settings),
                  error = function(e) { message("  ", cmp$id, " up in ", group, ": ", conditionMessage(e)); NULL })
    if (is.null(r) || nrow(r) == 0) return(NULL)
    r$Up_in <- group
    r
  }
  rbind(run(test, ref, 1, cmp$test), run(ref, test, -1, cmp$reference))
}

# BulkSignalR downloads four reference files (GO-BP, Reactome, Network, LRdb) into its cache the first
# time it is used. The server was not reachable when we ran the analysis, so copies are shipped in
# resources/bulksignalr_offline/ (see build_resources.R there) and put into the cache here.
# Entries already in the cache are left as they are.
register_offline_resources <- function(dir = file.path(REPO_DIR, "resources", "bulksignalr_offline"),
                                       cache = Sys.getenv("BSR_CACHE_DIR",
                                                          file.path(tools::R_user_dir("BulkSignalR", "cache"), "resources"))) {
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  bfc <- BiocFileCache::BiocFileCache(cache, ask = FALSE)
  files <- c("GO-BP" = "gobp.rds", "Reactome" = "reactome.rds", "Network" = "Network.rds", "LRdb" = "LRdb.txt")
  for (name in names(files)) {
    if (nrow(BiocFileCache::bfcquery(bfc, name, field = "rname", exact = TRUE)) > 0) next
    BiocFileCache::bfcadd(bfc, rname = name, fpath = file.path(dir, files[[name]]), rtype = "local", action = "copy")
    message("registered ", name, " from ", files[[name]])
  }
}
