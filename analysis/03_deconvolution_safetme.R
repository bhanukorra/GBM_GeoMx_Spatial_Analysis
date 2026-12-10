#!/usr/bin/env Rscript
# Step 3. SpatialDecon with the SafeTME immune/stromal matrix (Danaher et al. 2022).
# Settings: deconvolution$safetme in config/study.yml.
# Output (results/deconvolution/):
#   safetme_proportions.csv            14 cell types (subtypes merged with safeTME.matches), one row per ROI
#   safetme_granular_proportions.csv   all 18 SafeTME cell types
#   safetme_group_tests.csv            Wilcoxon test per cell type for every comparison (BH within comparison)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
source(file.path(REPO_DIR, "R", "deconvolution.R"))
cfg <- load_config()

expr <- read_expression(cfg)
samples <- read_samples(cfg)
res <- deconvolve_safetme(expr, cfg$deconvolution$safetme$background_quantile)

write_table(res$merged, result_path(cfg, "deconvolution", "safetme_proportions.csv"))
write_table(res$granular, result_path(cfg, "deconvolution", "safetme_granular_proportions.csv"))
tests <- group_tests(res$merged, setdiff(names(res$merged), "SampleID"), samples, cfg)
write_table(tests, result_path(cfg, "deconvolution", "safetme_group_tests.csv"))
