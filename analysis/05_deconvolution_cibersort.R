#!/usr/bin/env Rscript
# Step 5. CIBERSORT with the LM22 signature (22 immune cell types; Newman et al. 2015) through IOBR.
# Settings: inputs$lm22_matrix and deconvolution$cibersort in config/study.yml.
# Output (results/deconvolution/):
#   cibersort_lm22_fractions.csv   22 fractions plus CIBERSORT P-value, Correlation and RMSE per ROI
#   cibersort_lm22_group_tests.csv
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
source(file.path(REPO_DIR, "R", "deconvolution.R"))
cfg <- load_config()

expr <- read_expression(cfg)
samples <- read_samples(cfg)
lm22 <- readRDS(input_path(cfg, "lm22_matrix"))
settings <- cfg$deconvolution$cibersort

fractions <- deconvolve_cibersort(expr, lm22, settings$permutations, settings$quantile_normalization, cfg$seed)
write_table(fractions, result_path(cfg, "deconvolution", "cibersort_lm22_fractions.csv"))
tests <- group_tests(fractions, colnames(lm22), samples, cfg)
write_table(tests, result_path(cfg, "deconvolution", "cibersort_lm22_group_tests.csv"))
