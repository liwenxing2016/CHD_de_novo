# CHD_de_novo

Code to reproduce the main figures of:

> **Large-scale exome sequencing integrating research and clinical genetic testing cohorts identifies novel risk genes for congenital heart disease**

Each script in `scripts/` regenerates one main figure (Figures 2 to 7) from the processed data provided in `data/`. The scripts do not start from raw sequencing data; they take the gene-level and summary-level results of the analysis pipeline as input and produce the published figure panels as PDF files.

## Repository structure

```
CHD_de_novo/
├── data/        Processed input data for the figures
├── figures/     Output PDF files (created by the scripts)
├── scripts/     One R script per main figure
└── README.md
```

## Requirements

R 4.x (tested with R 4.2 to 4.5).

| Package | Source | Version |
| --- | --- | --- |
| `pheatmap` | CRAN | 1.0.13 |
| `trackViewer` | Bioconductor | 1.44.0 |
| `ComplexHeatmap` | Bioconductor | 2.24.1 |
| `circlize` | CRAN | 0.4.17 |

## Usage

All paths inside the scripts are relative to the repository root. Set the working directory there first, then run any script:

```r
setwd("/path/to/CHD_de_novo");
source("scripts/Fig_2.R");
```

The scripts are independent of one another and can be run in any order. Output PDFs are written to `figures/`.

## Scripts, figures and input data

| Script | Output | Input data |
| --- | --- | --- |
| `Fig_2.R` | `Fig_2.pdf` | `burden_overall.txt` |
| `Fig_3.R` | `Fig_3a.pdf`, `Fig_3b.pdf`, `Fig_3c.pdf` | `relative_risk_shared_known_genes.txt`, `HPO_freq_clinical.txt`, `HPO_freq_research.txt`, `HPO_matrix_combined.rds`, `sample_subtype.rds` |
| `Fig_4.R` | `Fig_4a.pdf`, `Fig_4b.pdf`, `Fig_4c.pdf`, `Fig_4d.putative_new_CHD_genes.pdf`, `Fig_4d.known_CHD_genes.pdf` | `gene_function_group.txt`, `burden_CHD_genes.txt`, `carriers_phenotype_similarity.txt`, `gene_subtype_ratio.txt` |
| `Fig_5.R` | `Fig_5a.lollipop.pdf`, `Fig_5a.tracks.pdf`, `Fig_5b.pdf`, `Fig_5c.pdf` | `PIK3CA_lollipop.txt`, `PIK3CA_protein_domain.txt`, `PIK3CA_cancer_hotspots.txt`, `PIK3CA_NDD_sites.txt`, `PIK3CA_AF_vs_DP.txt`, `PIK3CA_carriers_HPO.txt` |
| `Fig_6.R` | `Fig_6a.left.pdf`, `Fig_6a.middle.pdf`, `Fig_6a.right.pdf`, `Fig_6b.pdf`, `Fig_6c.pdf` | `Estimated_PAR.rds` |
| `Fig_7.R` | `Fig_7a.pdf` to `Fig_7e.pdf` | `CHD_genes.txt`, `snRNA_expr_mean.txt`, `snRNA_enrichment.rds`, `snRNA_heatmap_dendrogram.rds`, `GOBP_isolated.txt`, `GOBP_syndromic.txt` |

## Contact

For questions about the data or the code, please contact Wenxing Li (wl2907@cumc.columbia.edu) or Yufeng Shen (ys2411@cumc.columbia.edu).
