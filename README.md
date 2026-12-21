## Covid19-scRNA-Seurat-1
Single-cell RNA-seq immune profiling of severe COVID-19 PBMCs (GSE150728) in R using Seurat v5.

## Overview
An end-to-end single-cell RNA-sequencing (scRNA-seq) analysis in **R (Seurat v5)** profiling peripheral blood mononuclear cells (PBMCs) from a hospitalized COVID-19 patient (`COVID_555_1`, GEO accession `GSE150728`). This workflow covers quality control, normalization, PCA/UMAP dimensionality reduction, graph-based clustering, canonical marker annotation, and cell-type proportion analysis.

## Key Biological Findings
* **Acute Plasmablast Expansion:** Combined `IgG+` and `IgA+` antibody-secreting plasmablasts accounted for **~8.0%** of total captured cells (and **>12%** of intact immune cells)—a classic hallmark of acute humoral response to SARS-CoV-2.
* **Inflammatory Monocyte Dominance:** `CD14+` and `CD16+` monocytes made up the largest intact immune compartment, driven by strong antiviral interferon gene expression (`IFI27`, `S100A8`, `S100A9`).
* **Severe T-Cell Depletion (Lymphopenia):** `CD4+` helper T cells dropped to **4.59%** of total cells, reflecting clinical COVID-19 lymphopenia.
* **Technical QC Insight:** Merging spliced (`exon`) and unspliced (`intron`) layers revealed an intron-rich, membrane-damaged cell fraction (`Low-quality / Damaged`), which was identified via canonical lineage dot plots and filtered to produce an intact-only immune profile.

## Repository Contents
* `covid_555_1.R` — Complete reproducible R script from raw count matrix to annotated UMAP.
* `covid_555_1_annotated_umap.png` — Full UMAP showing all 12 clusters mapped to immune cell identities.
* `covid_555_1_clean_umap.png` — Filtered UMAP displaying intact immune populations.
* `covid_555_1_annotated_dotplot.png` — Canonical immune marker expression across annotated cell types.
* `covid_555_1_clean_cell_counts.csv` — Cell counts and percentages for intact immune populations.
* `covid_555_1_markers.csv` — Differentially expressed marker genes across all clusters.

## Tools & Packages
* **R** (`Seurat` v5, `dplyr`, `ggplot2`)
