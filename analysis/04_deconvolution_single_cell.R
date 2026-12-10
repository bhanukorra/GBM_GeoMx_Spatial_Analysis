#!/usr/bin/env Rscript
# Step 4. SpatialDecon with a profile matrix built from single-cell data (here GBM, GSE229779:
# AC-, MES-, NPC- and OPC-like malignant states plus non-malignant cell types).
# The background of each ROI is the geometric mean of its negative probes (from step 1).
# Settings: inputs single_cell_counts / single_cell_metadata and deconvolution$single_cell in config/study.yml.
# Output (results/deconvolution/):
#   single_cell_profile_matrix.csv, single_cell_proportions.csv, single_cell_group_tests.csv
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
source(file.path(REPO_DIR, "R", "deconvolution.R"))
cfg <- load_config()
set.seed(cfg$seed)

expr <- read_expression(cfg)
samples <- read_samples(cfg)
bg <- read_table(result_path(cfg, "qc", "negative_background.csv"))
background <- setNames(bg$Negative_geomean, bg$SampleID)

profile <- single_cell_profile(input_path(cfg, "single_cell_counts"), input_path(cfg, "single_cell_metadata"),
                               cfg$deconvolution$single_cell)
write_matrix(profile, result_path(cfg, "deconvolution", "single_cell_profile_matrix.csv"))

props <- deconvolve_with_profile(expr, profile, background)
write_table(props, result_path(cfg, "deconvolution", "single_cell_proportions.csv"))
tests <- group_tests(props, setdiff(names(props), "SampleID"), samples, cfg)
write_table(tests, result_path(cfg, "deconvolution", "single_cell_group_tests.csv"))
