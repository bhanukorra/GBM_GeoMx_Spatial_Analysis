# Differential expression with edgeR filterByExpr and limma-voom, and gene set enrichment
# (fgsea pre-ranked GSEA, clusterProfiler/ReactomePA over-representation).

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
})

# Design matrix of a comparison: group only, or group plus block when the block is a fixed effect
comparison_design <- function(s, cmp) {
  if (cmp$block == "fixed") model.matrix(~ 0 + Group + Block, data = s) else model.matrix(~ 0 + Group, data = s)
}

# Genes that pass filterByExpr for a comparison
testable_genes <- function(counts, s, cmp) {
  dge <- DGEList(counts = counts[, s$SampleID])
  rownames(counts)[filterByExpr(dge, comparison_design(s, cmp))]
}

# limma-voom for one comparison. Returns the full topTable with logFC = test - reference.
#   block = duplicate_correlation: voom, duplicateCorrelation() on the block, voom again with the correlation
#   block = fixed: voom with the block in the design
run_limma_voom <- function(counts, s, cmp) {
  des <- comparison_design(s, cmp)
  colnames(des)[1:2] <- c("reference", "test")
  dge <- DGEList(counts = counts[, s$SampleID])
  dge <- calcNormFactors(dge[filterByExpr(dge, des), , keep.lib.sizes = FALSE])
  contrast <- makeContrasts(test - reference, levels = des)
  if (cmp$block == "duplicate_correlation") {
    v <- voom(dge, des)
    cor <- duplicateCorrelation(v, des, block = s$Block)$consensus
    v <- voom(dge, des, block = s$Block, correlation = cor)
    fit <- lmFit(v, des, block = s$Block, correlation = cor)
  } else {
    fit <- lmFit(voom(dge, des), des)
  }
  fit <- eBayes(contrasts.fit(fit, contrast), robust = TRUE)
  res <- topTable(fit, coef = 1, number = Inf, sort.by = "P", adjust.method = "BH")
  data.frame(Gene = rownames(res), res[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")], row.names = NULL)
}

# Add the DEG call: adj.P.Val < fdr and |logFC| >= lfc
call_degs <- function(res, cmp, lfc, fdr) {
  sig <- res$adj.P.Val < fdr & abs(res$logFC) >= lfc
  res$Significant <- sig
  res$Direction <- ifelse(!sig, "Not significant",
                          ifelse(res$logFC > 0, paste("Up in", cmp$test), paste("Up in", cmp$reference)))
  res
}

# MSigDB gene sets as a named list per collection
msigdb_sets <- function(collections) {
  lapply(collections, function(cl) {
    d <- msigdbr::msigdbr(species = "Homo sapiens", collection = cl$collection,
                          subcollection = if (is.null(cl$subcollection)) NULL else cl$subcollection)
    split(d$gene_symbol, d$gs_name)
  })
}

# Pre-ranked GSEA on the moderated t statistic; NES > 0 = enriched in the test group
run_gsea <- function(res, sets, settings, seed) {
  ranks <- sort(setNames(res$t, res$Gene), decreasing = TRUE)
  ranks <- ranks[!duplicated(names(ranks))]
  set.seed(seed)
  g <- suppressWarnings(fgsea::fgseaMultilevel(sets, ranks, minSize = settings$min_size, maxSize = settings$max_size,
                                               nPermSimple = settings$permutations, eps = 1e-10))
  g$leadingEdge <- vapply(g$leadingEdge, paste, character(1), collapse = ", ")
  as.data.frame(g[order(g$padj), ])
}

# Over-representation of one gene list (symbols) in one database. universe: Entrez IDs of all tested genes.
run_ora <- function(genes, universe, db, fdr) {
  suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
  ids <- suppressMessages(bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))$ENTREZID
  args <- list(gene = ids, universe = universe, pAdjustMethod = "BH", pvalueCutoff = fdr, qvalueCutoff = fdr)
  res <- tryCatch(suppressMessages(switch(db,
    GO_BP = do.call(enrichGO, c(args, OrgDb = org.Hs.eg.db, ont = "BP", readable = TRUE)),
    GO_MF = do.call(enrichGO, c(args, OrgDb = org.Hs.eg.db, ont = "MF", readable = TRUE)),
    GO_CC = do.call(enrichGO, c(args, OrgDb = org.Hs.eg.db, ont = "CC", readable = TRUE)),
    KEGG = do.call(enrichKEGG, c(args, organism = "hsa")),
    Reactome = do.call(ReactomePA::enrichPathway, c(args, organism = "human", readable = TRUE)))),
    error = function(e) { message("  ", db, ": ", conditionMessage(e)); NULL })
  if (is.null(res)) return(NULL)
  out <- res@result
  out[out$p.adjust < fdr, ]
}
