#!/usr/bin/env Rscript
# Step 7. PROGENy pathway activity per ROI (Schubert et al. 2018): human model, top genes per pathway
# from the config, scores scaled across ROIs.
# Output (results/progeny/): progeny_scores.csv, progeny_group_tests.csv
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
cfg <- load_config()

expr <- read_expression(cfg)
samples <- read_samples(cfg)
scores <- progeny::progeny(expr, scale = TRUE, organism = "Human", top = cfg$progeny$top_genes)
scores <- data.frame(SampleID = rownames(scores), scores, check.names = FALSE, row.names = NULL)

write_table(scores, result_path(cfg, "progeny", "progeny_scores.csv"))
tests <- group_tests(scores, setdiff(names(scores), "SampleID"), samples, cfg)
write_table(tests, result_path(cfg, "progeny", "progeny_group_tests.csv"))
