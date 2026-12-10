#!/usr/bin/env Rscript
# How the four BulkSignalR reference files in this folder were built (optional; the analysis uses the
# shipped copies). Needs msigdbr, SingleCellSignalR and, for the ligand-receptor list, BulkSignalR 0.0.9.
# Writes gobp.rds, reactome.rds, Network.rds and LRdb.txt to resources/bulksignalr_offline_rebuilt/.
# With msigdbr 26.1.0 the result is identical to the shipped files (GO-BP 621,035 rows, Reactome 102,437,
# Network 343,230, LRdb 3,251 pairs). Other MSigDB releases change gene-set membership.
suppressPackageStartupMessages({library(msigdbr); library(SingleCellSignalR)})

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
repo_root <- normalizePath(file.path(here, "..", ".."))
out_dir <- file.path(repo_root, "resources", "bulksignalr_offline_rebuilt")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Newer msigdbr uses collection/subcollection, older releases category/subcategory
get_sets <- function(collection, subcollection)
  tryCatch(msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
           error = function(e) msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection))

# GO biological process gene sets. Kept as a plain data.frame because BulkSignalR fails on a tibble.
go <- get_sets("C5", "GO:BP")
gobp <- unique(data.frame(`GO ID` = go$gs_exact_source, `Gene name` = go$gene_symbol, `GO name` = go$gs_name,
                          check.names = FALSE, stringsAsFactors = FALSE))
saveRDS(gobp, file.path(out_dir, "gobp.rds"))

re <- get_sets("C2", "CP:REACTOME")
reactome <- unique(data.frame(`Reactome ID` = re$gs_exact_source, `Gene name` = re$gene_symbol, `Reactome name` = re$gs_name,
                              check.names = FALSE, stringsAsFactors = FALSE))
saveRDS(reactome, file.path(out_dir, "reactome.rds"))

# Gene interaction network: SingleCellSignalR Pathway Commons (Reactome and KEGG)
data("PwC_ReactomeKEGG", package = "SingleCellSignalR")
saveRDS(PwC_ReactomeKEGG[, c("a.gn", "type", "b.gn")], file.path(out_dir, "Network.rds"))

# Ligand-receptor database: the internal LRdb of an installed BulkSignalR 0.0.9,
# otherwise the shipped copy
lrdb <- tryCatch(get("LRdb", envir = get("LRdbEnv", envir = asNamespace("BulkSignalR"))),
                 error = function(e) {
                   message("BulkSignalR v0.0.9 internals not available; using the shipped LRdb.txt")
                   read.table(file.path(repo_root, "resources", "bulksignalr_offline", "LRdb.txt"),
                              header = TRUE, sep = "\t", stringsAsFactors = FALSE)
                 })
write.table(as.data.frame(lrdb), file.path(out_dir, "LRdb.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("GO-BP %d rows | Reactome %d rows | Network %d rows | LRdb %d pairs\n",
            nrow(gobp), nrow(reactome), nrow(PwC_ReactomeKEGG), nrow(lrdb)))
cat("[DONE] ->", out_dir, "\n")
