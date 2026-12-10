#!/usr/bin/env Rscript
# Step 1. Read the GeoMx DCC files, run segment, probe and gene QC, and Q3-normalize.
# Settings: `inputs`, `annotation` and `qc` in config/study.yml.
# Output (results/qc/):
#   filtered_counts.xlsx        raw counts of the genes that pass the LOQ filter (input to limma-voom)
#   log2_q3_expression.xlsx     the same genes, Q3-normalized, log2(x + 1)
#   samples.csv                ROIs that pass QC: SampleID, Block and the annotation variables
#   negative_background.csv    geometric mean of the negative probes per ROI (SpatialDecon background)
#   segment_qc_flags.csv, gene_detection.csv, loq.csv
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "R", "utils.R"))
source(file.path(REPO_DIR, "R", "qc.R"))
cfg <- load_config()

annotation <- read_annotation(cfg)
gx <- read_geomx(cfg, annotation)
message(sprintf("Read %d segments x %d probes", ncol(gx), nrow(gx)))

seg <- segment_qc(gx, cfg)
write_table(seg$report, result_path(cfg, "qc", "segment_qc_flags.csv"))
message(sprintf("Segment QC removed %d of %d segments", sum(seg$report$Removed), nrow(seg$report)))

target <- probe_qc_and_aggregate(seg$gx, cfg)
genes <- loq_filter(target, cfg)
message(sprintf("LOQ filter kept %d of %d genes", sum(genes$detection$Kept), nrow(genes$detection)))

counts <- genes$counts
colnames(counts) <- sub("\\.dcc$", "", colnames(counts))
expression <- q3_normalize(counts)

samples <- annotation[match(colnames(counts), annotation$SampleID), ]
write_matrix(counts, result_path(cfg, "qc", "filtered_counts.xlsx"))
write_matrix(expression, result_path(cfg, "qc", "log2_q3_expression.xlsx"))
write_table(samples, result_path(cfg, "qc", "samples.csv"))
write_table(data.frame(SampleID = colnames(counts), Negative_geomean = negative_background(cfg, colnames(counts))),
            result_path(cfg, "qc", "negative_background.csv"), digits = 17)
write_table(genes$detection, result_path(cfg, "qc", "gene_detection.csv"))
write_table(data.frame(SampleID = colnames(counts), LOQ = genes$loq, Genes_above_LOQ = genes$genes_above_loq),
            result_path(cfg, "qc", "loq.csv"))
message(sprintf("Final matrix: %d genes x %d ROIs", nrow(counts), ncol(counts)))
