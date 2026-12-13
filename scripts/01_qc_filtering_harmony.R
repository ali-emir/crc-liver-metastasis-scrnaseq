# ==============================================================================
# Colorectal Cancer & Liver Metastasis scRNA-seq Analysis (GEO: GSE315534)
# Author: Ali Emir Gulerde
# ==============================================================================
# Module 01: Raw Matrix Loading, Quality Control, Doublet Removal & Harmony Integration

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

library(AnnotationDbi)
library(BiocManager)
library(CellChat)
library(celldex)
library(clusterProfiler)
library(dplyr)
library(enrichplot)
library(ggalluvial)
library(ggplot2)
library(hdf5r)
library(harmony)
library(limma)
library(Matrix)
library(NMF)
library(patchwork)
library(scrapper)
library(scDblFinder)
library(Seurat)
library(SingleCellExperiment)
library(SingleR)
library(org.Hs.eg.db)
library(presto)
library(clustree)
library(ggplot2)
library(ggrepel)

#preprocess filtration
# ----------------------------- 
# Read raw data
# ----------------------------- 
path <- getwd()
matrix_files <- list.files(
  path,
  pattern = "_matrix\\.mtx\\.gz$",
  full.names = TRUE
)

sample_list <- list()

for (mat in matrix_files) {
  prefix <- sub("_matrix\\.mtx\\.gz$", "", basename(mat))
  counts <- ReadMtx(
    mtx = mat,
    cells = file.path(path, paste0(prefix, "_barcodes.tsv.gz")),
    features = file.path(path, paste0(prefix, "_genes.tsv.gz")),
    feature.column = 2
  )
  obj <- CreateSeuratObject(
    counts = counts,
    project = prefix,
    min.cells = 3,
    min.features = 200
  )
  sample <- sub("GSM[0-9]+_CRC_", "", prefix)
  obj$sample <- sample
  obj$patient <- paste0("P", gsub("[A-Z]", "", sample))
  obj$tissue <- gsub("[0-9]", "", sample)
  sample_list[[sample]] <- obj
}

# ----------------------------- 
# Merge samples
# ----------------------------- 
seurat_obj <- merge(
  sample_list[[1]],
  y = sample_list[-1],
  add.cell.ids = names(sample_list),
  project = "CRC"
)

cat("Toplam hucre sayisi:", ncol(seurat_obj), "\n")
table(seurat_obj$tissue)
table(seurat_obj$patient)

# ----------------------------- 
# Duplicate gene kontrol<
# ----------------------------- 
duplicate_rows <- rownames(seurat_obj)[duplicated(rownames(seurat_obj))]
if (length(duplicate_rows) > 0) {
  seurat_obj <- seurat_obj[!rownames(seurat_obj) %in% duplicate_rows, ]
}

any(duplicated(rownames(seurat_obj)))

seurat_obj <- subset(
  seurat_obj,
  subset =
    nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    nCount_RNA > 15 &
    nCount_RNA < 25000
)
table(seurat_obj$tissue)
cat("Toplam hucre sayisi -min cell feature:", ncol(seurat_obj), "\n")

#Calculation
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-") #mt percentage
seurat_obj <- subset(seurat_obj, subset = percent.mt < 15) #mt filt.
table(seurat_obj$tissue)
cat("Toplam hucre sayisi -mt filt:", ncol(seurat_obj), "\n")

seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2500) #Top 2500 gen
seurat_obj <- ScaleData(
  seurat_obj,
  vars.to.regress = c("nCount_RNA", "percent.mt"),
  features = VariableFeatures(seurat_obj),
  verbose = TRUE
)

DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- JoinLayers(
  seurat_obj,
  assay = "RNA"
)
sce <- as.SingleCellExperiment(seurat_obj)
colData(sce)$sample <- seurat_obj$sample
sce <- scDblFinder(
  sce,
  samples = "sample",
  verbose = TRUE
)

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# Removing dublets
seurat_obj$doublet_scores <- sce$scDblFinder.score
seurat_obj$doublet_class <- sce$scDblFinder.class
seurat_obj <- subset(seurat_obj, subset = doublet_class == "singlet")
table(seurat_obj$tissue)
cat("Toplam hucre sayisi: -dublet", ncol(seurat_obj), "\n")

seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(
  seurat_obj,
  selection.method = "vst",
  nfeatures = 2500
)
seurat_obj <- ScaleData(
  seurat_obj,
  vars.to.regress = c("nCount_RNA", "percent.mt")
)

#Top 20
top20 <- head(VariableFeatures(seurat_obj), 20)

#plot
plot1 <- VariableFeaturePlot(seurat_obj) + theme(legend.position = "top")
plot2 <- LabelPoints(plot = plot1, points = top20, repel = TRUE) + theme(legend.position = "none")
plot1 + plot2

#PCA & Elbow plot
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj), verbose = TRUE)
seurat_obj <- RunHarmony(object = seurat_obj, group.by.vars = "patient")
DimPlot(seurat_obj, reduction = "pca", raster = FALSE, label = TRUE)
DimPlot(seurat_obj, reduction = "harmony", raster = FALSE, group.by = "patient", , label = TRUE)
ElbowPlot(seurat_obj, ndims = 35)


# Save intermediate Harmony-integrated Seurat object for Module 02
saveRDS(seurat_obj, file = "seurat_harmony_qc.rds")
