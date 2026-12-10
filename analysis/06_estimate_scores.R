#!/usr/bin/env Rscript
# Step 6. ESTIMATE stromal, immune and ESTIMATE scores and tumour purity (Yoshihara et al. 2013) through IOBR.
# Output (results/deconvolution/): estimate_scores.csv, estimate_group_tests.csv
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
source(file.path(REPO_DIR, "R", "deconvolution.R"))
cfg <- load_config()

expr <- read_expression(cfg)
samples <- read_samples(cfg)
scores <- estimate_scores(expr)
write_table(scores, result_path(cfg, "deconvolution", "estimate_scores.csv"))
tests <- group_tests(scores, setdiff(names(scores), "SampleID"), samples, cfg)
write_table(tests, result_path(cfg, "deconvolution", "estimate_group_tests.csv"))
