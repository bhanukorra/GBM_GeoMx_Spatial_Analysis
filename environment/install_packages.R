#!/usr/bin/env Rscript
# Installs the packages used by analysis steps 1-7 (we used R 4.3.3; versions in session_info.txt).
cran <- c("yaml", "data.table", "readxl", "writexl", "jsonlite", "msigdbr", "BiocManager", "remotes")
install.packages(setdiff(cran, rownames(installed.packages())))

bioc <- c("GeomxTools", "NanoStringNCTools", "SpatialDecon", "limma", "edgeR", "fgsea", "clusterProfiler",
          "ReactomePA", "org.Hs.eg.db", "progeny", "BiocFileCache")
BiocManager::install(setdiff(bioc, rownames(installed.packages())), update = FALSE, ask = FALSE)

# IOBR (CIBERSORT and ESTIMATE) is installed from GitHub
if (!requireNamespace("IOBR", quietly = TRUE)) remotes::install_github("IOBR/IOBR")

# Step 8 needs BulkSignalR 1.5.0, which requires R >= 4.5 (we used R 4.6.1). In that R:
#   install.packages(c("BiocManager", "yaml", "data.table"))
#   BiocManager::install(c("BiocFileCache", "limma", "edgeR"))
#   install.packages("https://bioc.r-universe.dev/src/contrib/BulkSignalR_1.5.0.tar.gz", repos = NULL, type = "source")
