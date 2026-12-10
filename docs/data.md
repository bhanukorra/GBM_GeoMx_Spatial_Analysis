# Data

Patient data are not in this repository. The GeoMx DCC files, the probe kit file and the ROI annotation will be available from GEO (accession in the paper).

## Input files

Paths are relative to `data_dir` in `config/study.yml` (default `data/`) and can be changed under `inputs:`.

```
data/
  dcc/                          one .dcc file per ROI
  Hs_R_NGS_WTA_v1.0.pkc         GeoMx Human Whole Transcriptome Atlas probe kit
  annotation.xlsx               one row per ROI
  LM22_signature_matrix.RDS     CIBERSORT LM22 matrix (547 genes x 22 cell types), as distributed with IOBR
  GSE229779/                    GBM single-cell data (GEO GSE229779), subsampled
    GSE229779_countsMatrix_sampled.tsv.gz    genes x cells
    GSE229779_cellMetadata_sampled.tsv.gz    one row per cell: cellID, CellType, Neftel_State
```

The annotation sheet needs a sample column (the DCC file name without `.dcc`), a block column and one column per sample variable. For this study:

| Column | Values | Used as |
|---|---|---|
| Sample_ID | `DSP-1001660038140-A-C06` etc. | ROI ID |
| Patient_ID | 3, 4, 4_2, 5, 6 | block (tissue core) |
| Biological_Group | One_Surg, Two_Surg | Condition: Primary, Recurrent |
| Niche | Glut+, panCK+ | Niche (GLUT1+, GLUT1-) |

## Results

Every step writes CSV tables to `results/` (or `GEOMX_RESULTS_DIR`); the count and expression matrices of step 1 are .xlsx files.

| Folder | Files | Written by |
|---|---|---|
| `qc/` | `filtered_counts.xlsx` (5,925 genes x 23 ROIs), `log2_q3_expression.xlsx`, `samples.csv`, `negative_background.csv`, `segment_qc_flags.csv`, `gene_detection.csv`, `loq.csv` | step 1 |
| `differential_expression/` | `<id>_DEG.csv`, `gsea/<id>_<collection>.csv`, `ora/<id>_<database>_up_in_<group>.csv`, `deg_summary.csv` | step 2 |
| `deconvolution/` | `safetme_proportions.csv`, `safetme_granular_proportions.csv`, `single_cell_profile_matrix.csv`, `single_cell_proportions.csv`, `cibersort_lm22_fractions.csv`, `estimate_scores.csv`, and a `*_group_tests.csv` for each | steps 3-6 |
| `progeny/` | `progeny_scores.csv`, `progeny_group_tests.csv` | step 7 |
| `bulksignalr/` | `maxp_<cutoff>/<id>_pairs.csv`, `summary.csv` | step 8 |

`<id>_DEG.csv` has one row per tested gene: logFC (test minus reference), AveExpr, t, P.Value, adj.P.Val (BH), B, Significant (adj.P.Val < 0.1 and |logFC| >= 0.5) and Direction.
