# ==============================================================================
# Colorectal Cancer & Liver Metastasis scRNA-seq Analysis (GEO: GSE315534)
# Author: Ali Emir Gulerde
# ==============================================================================
# Module 02: Graph-Based Clustering, UMAP Visualization & SingleR Cell Type Annotation

library(Seurat)
library(SingleR)
library(celldex)
library(clustree)
library(ggplot2)
library(patchwork)
library(dplyr)

# Load intermediate object if running this script standalone:
# seurat_obj <- readRDS("seurat_harmony_qc.rds")

seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:15)

for(r in c(0.2,0.4,0.6,0.8,1.0)){
  seurat_obj <- FindClusters(
    seurat_obj,
    resolution=r
  )
}

clustree(seurat_obj)

seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:15)

VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.0001)
plot01 <- FeatureScatter(seurat_obj, raster = FALSE, feature1 = "nCount_RNA", feature2 = "percent.mt") + theme(legend.position = "none")
plot02 <- FeatureScatter(seurat_obj, raster = FALSE, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + theme(legend.position = "none")
plot01 + plot02
FeatureScatter(seurat_obj, raster = FALSE, feature1 = "nFeature_RNA", feature2 = "nCount_RNA") + ggtitle("nFeature_RNA vs nCount_RNA")

# Heatmap
DimHeatmap(seurat_obj, dims = 1:15, cells = 500, balanced = TRUE)

cluster.all.markers <- FindAllMarkers(seurat_obj, logfc.threshold = 0.25, only.pos = TRUE, min.pct = 0.25)
seurat_obj$patient_tissue <- paste(seurat_obj$patient, seurat_obj$tissue, sep = "_")

# tSNE
# seurat_obj <- RunTSNE(seurat_obj, dims = 1:15, reduction = "harmony", check_duplicates = FALSE)
# DimPlot(seurat_obj, reduction = "tsne", pt.size = 0.1, group.by = "patient_tissue")
# DimPlot(seurat_obj, reduction = "tsne", label = TRUE, pt.size = 0.5, group.by = "tissue")
# DimPlot(seurat_obj, reduction = "tsne", label = TRUE, pt.size = 0.5, group.by = "COL")

#####
p1 <- DimPlot(seurat_obj, reduction = "umap", raster = FALSE, label = TRUE, pt.size = 0.25, group.by = "tissue") +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))
p1$layers[[1]]$aes_params$alpha <- 0.7

p2 <- DimPlot(seurat_obj, reduction = "umap", raster = FALSE, label = TRUE, pt.size = 0.25, group.by = "patient") +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))
p2$layers[[1]]$aes_params$alpha <- 0.7

p3 <- DimPlot(seurat_obj, reduction = "umap", raster = FALSE, label = TRUE, pt.size = 0.25, group.by = "sample") +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))
p3$layers[[1]]$aes_params$alpha <- 0.7

p4 <- DimPlot(seurat_obj, reduction = "umap", raster = FALSE, label = TRUE, pt.size = 0.25) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))
p4$layers[[1]]$aes_params$alpha <- 0.7

p1 + p2 + p3 + p4

####
table(seurat_obj@meta.data$seurat_clusters, seurat_obj@meta.data$patient_tissue)

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# Cell tissue Annotation
seurat_obj <- JoinLayers(seurat_obj)
Layers(seurat_obj[["RNA"]])
refHPCA <- HumanPrimaryCellAtlasData()
sce <- GetAssayData(object = seurat_obj, assay = "RNA", layer = "data")
prediction_HPCA_main <- SingleR(test = sce, ref = refHPCA, clusters = Idents(seurat_obj), labels = refHPCA$label.main)
prediction_HPCA_fine <- SingleR(test = sce, ref = refHPCA, clusters = Idents(seurat_obj), labels = refHPCA$label.fine)
seurat_obj$HPCA_main <- prediction_HPCA_main$labels[Idents(seurat_obj)]
seurat_obj$HPCA_fine <- prediction_HPCA_fine$labels[Idents(seurat_obj)]

DimPlot(seurat_obj, group.by = "HPCA_main", raster = FALSE, label = TRUE, pt.size = 0.5) + NoLegend()
DimPlot(seurat_obj, group.by = "HPCA_fine", raster = FALSE, label = TRUE, pt.size = 0.5) + NoLegend()
DimPlot(seurat_obj, raster = FALSE, reduction = "umap")
p1 <- DimPlot(seurat_obj, raster = FALSE, reduction = "umap", label = TRUE)
p1

#saveRDS(seurat_obj, file = "seurat_with_celltissues.rds") # for cnv use

# Immune Cell annotation
refMonaco <- MonacoImmuneData()
sce <- GetAssayData(object = seurat_obj, assay = "RNA", layer = "data")
prediction_Monaco_fine <- SingleR(test = sce, ref = refMonaco, clusters = Idents(seurat_obj), labels = refMonaco$label.fine)
prediction_Monaco_main <- SingleR(test = sce, ref = refMonaco, clusters = Idents(seurat_obj), labels = refMonaco$label.main)
seurat_obj$Monaco_main <- prediction_Monaco_main$labels[Idents(seurat_obj)]
seurat_obj$Monaco_fine <- prediction_Monaco_fine$labels[Idents(seurat_obj)]

DimPlot(seurat_obj, group.by = "Monaco_main", raster = FALSE, label = TRUE, pt.size = 0.5) + NoLegend()
DimPlot(seurat_obj, group.by = "Monaco_fine", raster = FALSE, label = TRUE, pt.size = 0.5) + NoLegend()

saveRDS(seurat_obj, file = "seuratpreprocessedfinal15PC_hpca_immune.rds")

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# to directly use the seurat object:
# seurat_obj <- readRDS("seuratpreprocessedfinal15PC_hpca_immune.rds")


# ------------------------------------------------------------------------------
# Canonical Marker DotPlot, Tissue Composition Bar Plots & FeaturePlots
# ------------------------------------------------------------------------------
# Ek Plotlar

# 1. kod satiri:
  markers <- c(
    "TCL1A","MS4A1","LRMP","HLA-DRA","S100A11",
    "MZB1","DERL3","JCHAIN",
    "CD3D","TRBC2","TRAC",
    "STMN1","HMGB2",
    "COL3A1","COL1A1","CXCR4",
    "TPSAB1","CPA3","TPSB2",
    "AIF1","TYROBP","FCER1G",
    "S100A9","BCL2A1","G0S2",
    "KRT18","KRT8","KRT19",
    "GNG11","PECAM1","RAMP2",
    "OGN","CCDC80","FBLN1",
    "CRYAB","CLU","GPM6B",
    "NDUFA4L2","RGS5","TK1",
    "CALD1","A2M","MYL9",
    "LUM","DCN","COL6A3",
    "PCLAF","PDPN"
  )

DotPlot(
  seurat_obj,
  features = markers,
  group.by = "HPCA_main"
) +
  RotatedAxis() 

# 2. kod satiri:
  library(ggplot2)

df <- as.data.frame(table(
  Tissue = seurat_obj$tissue,
  CellType = seurat_obj$HPCA_main
))

ggplot(df,
       aes(x = Tissue,
           y = Freq,
           fill = CellType)) +
  geom_bar(stat = "identity")

# 3. kod satiri:
  ggplot(df,
         aes(x=Tissue,
             y=Freq,
             fill=CellType))+
  geom_bar(position="fill",stat="identity")

# 4. kod satiri:
dir.create("FeaturePlots_HPCA_main", showWarnings = FALSE)

marker_list <- list(
  B_cell = c(
    "TCL1A","MS4A1","LRMP",
    "HLA-DRA","S100A11",
    "MZB1","DERL3","JCHAIN"
  ),
  
  T_cells = c(
    "CD3D","TRBC2","TRAC",
    "STMN1","HMGB2"
  ),
  
  NK_cell = c(
    "COL3A1","COL1A1","CXCR4"
  ),
  
  Monocyte = c(
    "S100A9","BCL2A1","G0S2",
    "TPSAB1","CPA3","TPSB2"
  ),
  
  Macrophage = c(
    "AIF1","TYROBP","FCER1G"
  ),
  
  Epithelial_cells = c(
    "KRT18","KRT8","KRT19"
  ),
  
  Endothelial_cells = c(
    "GNG11","PECAM1","RAMP2"
  ),
  
  Smooth_muscle_cells = c(
    "OGN","CCDC80","FBLN1"
  ),
  
  Neurons = c(
    "CRYAB","CLU","GPM6B"
  ),
  
  Fibroblasts = c(
    "NDUFA4L2","RGS5","TK1"
  ),
  
  Tissue_stem_cells = c(
    "CALD1","A2M","MYL9",
    "LUM","DCN","COL6A3",
    "PCLAF","PDPN"
  )
)

for(i in names(marker_list)){
  
  genes <- marker_list[[i]]
  genes <- genes[genes %in% rownames(seurat_obj)]
  genes <- unique(genes)
  
  p <- FeaturePlot(
    seurat_obj,
    features = genes,
    raster = FALSE,
    order = TRUE
  )
  
  ggsave(
    filename = file.path(
      "FeaturePlots_HPCA_main",
      paste0(i, ".pdf")
    ),
    plot = p,
    width = 20,
    height = 20,
    units = "in"
  )
}

format(Sys.time(), "%Y-%m-%d %H:%M:%S")
