# CHD_de_novo

Code for:

> **Large-scale exome sequencing integrating research and clinical genetic testing cohorts identifies novel risk genes for congenital heart disease**

`Fig_2.R` to `Fig_7.R` regenerate the main figures from the processed data in `data/`. `1_burden_PAR_estimation.R` to `5_single_cell_enrichment.R` provide example code for the core analysis steps.

## Repository structure

```
CHD_de_novo/
├── data/        Processed input data for the figures
├── figures/     Output PDF files (created by the figure scripts)
├── scripts/     Analysis scripts and one script per main figure
└── README.md
```

## Requirements

R 4.x (tested with R 4.2 to 4.5). The code has been tested on Windows 11 and Ubuntu 24.04.

| Package | Source | Version |
| --- | --- | --- |
| `xgboost` | [CRAN](https://cran.r-project.org/web/packages/xgboost/index.html) | 1.7.11.1 |
| `pheatmap` | [CRAN](https://cran.r-project.org/web/packages/pheatmap/index.html) | 1.0.13 |
| `trackViewer` | [Bioconductor](https://bioconductor.org/packages/release/bioc/html/trackViewer.html) | 1.44.0 |
| `ComplexHeatmap` | [Bioconductor](https://bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html) | 2.24.1 |
| `grid` | Base R | 4.5.0 |

## Usage

All paths inside the figure scripts are relative to the repository root. Set the working directory there first, then run any script:

```r
setwd("/path/to/CHD_de_novo");
source("scripts/Fig_2.R");
```

The figure scripts are independent of one another and can be run in any order. Output PDFs are written to `figures/`.

## Figure scripts

| Script | Input data | Output |
| --- | --- | --- |
| `Fig_2.R` | `burden_overall.txt` | `Fig_2.pdf` |
| `Fig_3.R` | `relative_risk_shared_known_genes.txt`, `HPO_freq_clinical.txt`, `HPO_freq_research.txt`, `HPO_matrix_combined.rds`, `sample_subtype.rds` | `Fig_3a.pdf`, `Fig_3b.pdf`, `Fig_3c.pdf` |
| `Fig_4.R` | `gene_function_group.txt`, `burden_CHD_genes.txt`, `carriers_phenotype_similarity.txt`, `gene_subtype_ratio.txt` | `Fig_4a.pdf`, `Fig_4b.pdf`, `Fig_4c.pdf`, `Fig_4d.putative_new_CHD_genes.pdf`, `Fig_4d.known_CHD_genes.pdf` |
| `Fig_5.R` | `PIK3CA_lollipop.txt`, `PIK3CA_protein_domain.txt`, `PIK3CA_cancer_hotspots.txt`, `PIK3CA_NDD_sites.txt`, `PIK3CA_AF_vs_DP.txt`, `PIK3CA_carriers_HPO.txt` | `Fig_5a.lollipop.pdf`, `Fig_5a.tracks.pdf`, `Fig_5b.pdf`, `Fig_5c.pdf` |
| `Fig_6.R` | `Estimated_PAR.rds` | `Fig_6a.left.pdf`, `Fig_6a.middle.pdf`, `Fig_6a.right.pdf`, `Fig_6b.pdf`, `Fig_6c.pdf` |
| `Fig_7.R` | `CHD_genes.txt`, `snRNA_expr_mean.txt`, `snRNA_enrichment.rds`, `snRNA_heatmap_dendrogram.rds`, `GOBP_isolated.txt`, `GOBP_syndromic.txt` | `Fig_7a.pdf` to `Fig_7e.pdf` |

## Analysis scripts

Example code for the core analysis steps. Each script documents its required input and returned results in the header. The corresponding data will be made available upon publication. Risk gene discovery was performed with [extTADA](https://github.com/hoangtn/extTADA).

| Script | Analysis |
| --- | --- |
| `1_burden_PAR_estimation.R` | De novo variant enrichment against controls and against the background mutation rate, and estimation of the population attributable risk |
| `2_CHD_subtype_prediction.R` | Gradient boosted regression trees predicting CHD subtypes from HPO terms |
| `3_phenotype_similarity.R` | Entropy weighted Jaccard similarity of HPO profiles among carriers of variants in the same gene |
| `4_subtype_enriched_genes.R` | Enrichment ratio of each candidate gene across CHD subtypes, and definition of broad-spectrum and subtype-enriched genes |
| `5_single_cell_enrichment.R` | Per-cell odds ratio of CHD gene sets against a detection-rate matched background, aggregated by cell type and developmental stage |

## Contact

For questions about the data or the code, please contact Wenxing Li (wl2907@cumc.columbia.edu) or Yufeng Shen (ys2411@cumc.columbia.edu).
