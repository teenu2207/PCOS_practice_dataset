# Bulk RNA-seq Differential Expression Pipeline (PMOS vs Control)

An R pipeline for differential expression analysis of bulk RNA-seq data using DESeq2. It compares PMOS samples against controls, annotates the results from a GTF file, produces the standard plots, and draws dot plots from pathway enrichment results.

The pipeline is four scripts, run in order. Each script saves its results to disk, and the next script reads them.

## Folder layout


```
project/
├── scripts/            <- run everything from here
│   ├── 01_prepare_inputs.R
│   ├── 02_run_deseq2.R
│   ├── 03_plots.R
│   └── 04_enrichment_dotplots.R
├── R_objects/          <- created automatically (intermediate .rds files)
└── results/            <- created automatically (tables and PDFs)
```



## Requirements

R with these packages.

| Used by | Packages |
|---|---|
| Script 1 | rtracklayer |
| Script 2 | DESeq2 |
| Script 3 | DESeq2, ggplot2, ComplexHeatmap, circlize, ggrepel, grid, patchwork |
| Script 4 | ggplot2 |

Install:

```r
install.packages(c("ggplot2", "ggrepel", "patchwork", "circlize", "readxl"))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "rtracklayer", "ComplexHeatmap"))
```


## How to run

From the scripts/ folder:

```bash
Rscript 01_prepare_inputs.R counts.csv metadata.csv annotation.gtf

Rscript 02_run_deseq2.R

Rscript 03_plots.R

Rscript 04_enrichment_dotplots.R \
  reactome_up.csv reactome_down.csv \
  msigdb_up.csv   msigdb_down.csv \
  go_up.csv       go_down.csv
```

Scripts 2 and 3 take no arguments. They read the .rds files saved by the earlier steps.

## What each script does

### 1. Prepare inputs
- Reads the counts and metadata, and puts the samples in a fixed order.
- Saves R_objects/input_data.rds and R_objects/gene_annot.rds.

### 2. Run DESeq2
- Builds the DESeq2 dataset with the design ~ condition.
- Removes genes with fewer than 10 total counts across all samples.
- Saves dds.rds, vsd.rds, res.rds, res_df.rds and res_filtered.rds in R_objects/, plus CSV tables in results/.

### 3. Plots
Saves the following PDFs in results/:

- the PCA plot
- the volcano plot, with the top 12 up and top 12 down genes labelled
- heatmaps of the top 50 genes, the top 100 genes and all significant genes

### 4. Enrichment dot plots
- Reads the six enrichment tables and keeps terms with p < 0.05.
- Plots the top 15 terms for each direction, sorted by p-value and then by overlap.
- Dot size shows the number of genes, and colour shows -log10(p-value).


## Thresholds and settings

| Setting | Value |
|---|---|
| Low-count filter | total counts >= 10 per gene |
| Significance | adjusted p-value < 0.05 |
| Fold-change cutoff | abs(log2 fold change) >= 1 |



