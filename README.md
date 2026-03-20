# evaR <img src="https://img.shields.io/badge/R-package-276DC3?logo=r" align="right"/>

<!-- badges: start -->
<!-- badges: end -->

A personal collection of R functions for visualisation and analysis in 
RNA-seq and transcriptomic research. Includes raincloud plots, volcano plots, 
GSEA and ORA workflows, heatmaps, Sankey diagrams, and cell type scoring.

## Installation

Install from GitHub with:
``` r
# install.packages("devtools")
devtools::install_github("Efjensby/evaR")
```

## Functions

| Function | Description |
|---|---|
| `raincloud_plot()` | Raincloud plot with statistical comparisons |
| `deseq_raincloud_plot()` | Raincloud plot with DESeq2 adjusted p-values |
| `deseq_volcano()` | Volcano plot for DESeq2 results |
| `correlation_scatter()` | Scatter plot with correlation statistics |
| `prepare_gsea_ranks()` | Prepare ranked gene list for GSEA |
| `run_gsea()` | Run fgsea and tidy results |
| `plot_gsea()` | Dot plot of GSEA results |
| `extract_deg_genes()` | Extract up- and down-regulated gene lists |
| `plot_ora()` | Dot plot of ORA results |
| `expression_heatmap()` | Expression heatmap using ComplexHeatmap |
| `plot_sankey()` | Sankey diagram for sample flow |
| `calculate_cell_scores()` | Calculate cell type scores for tissue samples |
