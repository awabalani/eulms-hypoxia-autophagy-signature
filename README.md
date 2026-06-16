# Hypoxia-Autophagy Gene Signature in Extra-Uterine Leiomyosarcoma

Companion code for:

**"An Externally Validated Hypoxia-Autophagy Gene Signature Predicts Survival and Metastasis in Extra-Uterine Leiomyosarcoma"**

Al-Ani A, Al Saady R. *The Oncologist* (2026).

## Overview

This repository contains the R code to reproduce the analyses in the manuscript, including:

- Cross-platform batch correction (ComBat) of microarray (GEO) and RNA-seq (TCGA, GTEx) data
- Differential expression analysis of 476 hypoxia/autophagy genes (tumor vs. normal smooth muscle)
- Elastic Net Cox regression for an 8-gene overall survival signature
- LASSO logistic regression for a 45-gene distant metastasis classifier
- External validation on an independent cohort
- All manuscript figures

## Data Sources

All data used in this study are publicly available:

| Source | Description | Access |
|--------|-------------|--------|
| [GSE21050](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21050) | GEO training cohort (n = 75 EULMS), Affymetrix HG-U133 Plus 2.0 | GEO |
| [TCGA-SARC](https://portal.gdc.cancer.gov/projects/TCGA-SARC) | TCGA validation cohort (n = 52 EULMS), Illumina HiSeq RNA-seq | GDC |
| [GTEx v10](https://gtexportal.org) | Normal smooth muscle tissues (n = 75) | GTEx Portal |
| [MSigDB](https://www.gsea-msigdb.org) | 199 hypoxia pathway genes | Broad Institute |
| [HADb v2.0](http://autophagy.lu) | 371 autophagy genes | HADb |

## Repository Structure

```
├── 01_analysis.R       # Data processing, batch correction, survival & metastasis modeling
├── 02_figures.R        # Publication-ready figure generation
├── data/               # Place downloaded input files here (not included)
│   ├── GSE21050_series_matrix.txt
│   ├── supplementary.xlsx
│   ├── Hypoxia_genes.xlsx
│   ├── HADB.csv
│   └── gene_tpm_v10_*.gct.gz  (GTEx TPM files)
└── README.md
```

## Requirements

R ≥ 4.3.0 with the following packages:

**Bioconductor:**
GEOquery, limma, TCGAbiolinks, SummarizedExperiment, sva, hgu133plus2.db, AnnotationDbi, biomaRt, ComplexHeatmap

**CRAN:**
glmnet, survival, survminer, pROC, caret, WGCNA, Rtsne, ggplot2, ggpubr, patchwork, dplyr, stringr, data.table, readxl, RColorBrewer, viridis, gridExtra, forestplot, circlize, EnhancedVolcano

## Usage

1. Clone this repository
2. Download the input data files listed above into the `data/` directory
3. In `01_analysis.R`, set `data_dir` to your local data path
4. Run `01_analysis.R` first (produces all model objects and results)
5. Run `02_figures.R` second (requires objects from step 4 in the R environment)

## Citation

If you use this code, please cite the accompanying manuscript.

## License

This code is provided under the [MIT License](https://opensource.org/licenses/MIT).
