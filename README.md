## Covid19-scRNA-Seurat-1
Single-cell RNA-seq immune profiling of severe COVID-19 PBMCs (GSE150728) in R using Seurat v5.

## Overview
An end-to-end single-cell RNA-sequencing (scRNA-seq) analysis in **R (Seurat v5)** profiling peripheral blood mononuclear cells (PBMCs) from a hospitalized COVID-19 patient (`COVID_555_1`, GEO accession `GSE150728`). This workflow covers quality control, normalization, PCA/UMAP dimensionality reduction, graph-based clustering, canonical marker annotation, and cell-type proportion analysis.

## Key Biological Findings
* **Prominent Plasmablast Population:** Combined `IgG+` and `IgA+` antibody-secreting plasmablasts accounted for **~8.0%** of total captured cells (and **>12%** of intact immune cells).
* **Largest Population of Inflammatory Monocytes:** `CD14+` and `CD16+` monocytes made up the largest intact immune compartment, with expression of antiviral interferon  (`IFI27`) and inflammatory (`S100A8`, `S100A9`) genes.
* **Low Proportion of CD4+ T Cells:** `CD4+` helper T cells were only **4.59%** of total cells (7.25% of intact immune cells).
* **Technical QC Insight:** Combining spliced (`exon`) and unspliced (`intron`) count matrices revealed an intron-rich low quality cell fraction (`Low-quality / Damaged`), which was identified via canonical lineage dot plots and filtered to produce an intact-only immune profile, removing 36.61% of total cells.

## Repository Contents
* `covid_555_1.R` — Complete reproducible R script from raw count matrix to annotated UMAP.
* `covid_555_1_annotated_umap.png` — Full UMAP showing all 12 clusters mapped to immune cell identities.
* `covid_555_1_clean_umap.png` — Filtered UMAP displaying intact immune populations.
* `covid_555_1_annotated_dotplot.png` — Canonical immune marker expression across annotated cell types.
* `covid_555_1_clean_cell_counts.csv` — Cell counts and percentages for intact immune populations.
* `covid_555_1_markers.csv` — Differentially expressed marker genes across all clusters.

## Tools & Packages
* **R** (`Seurat` v5, `dplyr`, `ggplot2`)

## Data Source and Reference
Wilk, A. J., Rustagi, A., Zhao, N. Q., et al. (2020). A single-cell atlas of the peripheral immune response in patients with severe COVID-19. Nature Medicine, 26(7), 1070–1076. [DOI: 10.1038/s41591-020-0944-y](https://doi.org/10.1038/s41591-020-0944-y) (GEO: GSE150728)
