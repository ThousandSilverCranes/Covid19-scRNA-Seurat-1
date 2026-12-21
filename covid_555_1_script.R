library(Seurat)
library(dplyr)
library(ggplot2)

#1. Load COVID-19 PBMC count matrix (GSE150728 - COVID_555_1)


#Update filename below to match your local GEO .rds matrix file

counts <- readRDS("GSM4557327_555_1_cell.counts.matrices.rds")
covid <- CreateSeuratObject(counts = counts, project = "COVID_555_1", min.cells = 3, min.features = 200)

#2. Quality control & normalization

covid[["percent.mt"]] <- PercentageFeatureSet(covid, pattern = "^MT-")
covid <- subset(covid, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
covid <- NormalizeData(covid)
covid <- FindVariableFeatures(covid, selection.method = "vst", nfeatures = 2000)
covid <- ScaleData(covid)

#3. PCA, clustering & UMAP

covid <- RunPCA(covid, features = VariableFeatures(object = covid))
covid <- FindNeighbors(covid, dims = 1:15)
covid <- FindClusters(covid, resolution = 0.5)
covid <- RunUMAP(covid, dims = 1:15)

#4. Merge exon/intron layers & find cluster marker genes

covid <- JoinLayers(covid)
covid.markers <- FindAllMarkers(covid, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(covid.markers, file = "covid_555_1_markers.csv", row.names = FALSE)

#5. Annotate immune cell types

new.cluster.ids <- c(
  "0"  = "CD14+ Monocytes",
  "1"  = "CD8+ T / NK cells",
  "2"  = "Low-quality / Damaged",
  "3"  = "Low-quality / Damaged",
  "4"  = "Low-quality / Damaged",
  "5"  = "CD16+ Monocytes",
  "6"  = "IgG+ Plasmablasts",
  "7"  = "CD4+ T cells",
  "8"  = "B cells",
  "9"  = "IgA+ Plasmablasts",
  "10" = "Neutrophils",
  "11" = "Platelets"
)
covid <- RenameIdents(covid, new.cluster.ids)

#6. Generate final figures & intact-only cell counts

final_umap <- DimPlot(covid, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 0.5)
ggsave("covid_555_1_annotated_umap.png", plot = final_umap, width = 10, height = 7, dpi = 300)
final_dot <- DotPlot(covid, features = c("CD14", "FCGR3A", "CD3D", "CD4", "IL7R", "CD8A", "NKG7", "MS4A1", "MZB1", "FCGR3B", "GP9")) + RotatedAxis()
ggsave("covid_555_1_annotated_dotplot.png", plot = final_dot, width = 11, height = 6, dpi = 300)
covid_clean <- subset(covid, idents = "Low-quality / Damaged", invert = TRUE)
clean_umap <- DimPlot(covid_clean, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 0.5)
ggsave("covid_555_1_clean_umap.png", plot = clean_umap, width = 10, height = 7, dpi = 300)
clean_counts <- table(Idents(covid_clean))
clean_summary <- data.frame(
  Cell_Type = names(clean_counts),
  Count = as.numeric(clean_counts),
  Percentage = round(as.numeric(prop.table(clean_counts) * 100), 2)
)
write.csv(clean_summary, file = "covid_555_1_clean_cell_counts.csv", row.names = FALSE)