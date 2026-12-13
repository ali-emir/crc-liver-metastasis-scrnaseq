# ==============================================================================
# Colorectal Cancer & Liver Metastasis scRNA-seq Analysis (GEO: GSE315534)
# Author: Ali Emir Gulerde
# ==============================================================================
# Module 04: Cell-Cell Communication Network Inference with CellChat (T vs. N & LM vs. T)

library(Seurat)
library(CellChat)
library(patchwork)
library(NMF)
library(ggalluvial)
library(ggplot2)

# Load annotated Seurat object generated in Module 02:
# seurat_obj <- readRDS("seuratpreprocessedfinal15PC_hpca_immune.rds")

###################################################
# Cell-Chat T vs N
seurat_t <- subset(seurat_obj, subset = tissue == "T")
seurat_n <- subset(seurat_obj, subset = tissue == "N")

cat("T hucre sayisi:", ncol(seurat_t), "\n")
table(seurat_t$HPCA_main)
cat("N hucre sayisi:", ncol(seurat_n), "\n")
table(seurat_n$HPCA_main)

cellchat <- createCellChat(object = seurat_t, group.by = "HPCA_main")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 5)
available_pathways <- unique(CellChatDB.human$interaction$pathway_name)
df.net <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# eger cellchat object varsa:
# cellchat <- readRDS("CellChat_T_vs_N_T.rds")

groupSize <- as.numeric(table(cellchat@idents))
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Number of interactions")

cellchat <- netAnalysis_computeCentrality(cellchat)
p1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
p2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
p1 + p2

netVisual_heatmap(
  cellchat,
  measure = "count"
)

netVisual_heatmap(
  cellchat,
  measure = "weight"
)

netVisual_bubble(
  cellchat,
  sources.use = 1:5,
  targets.use = 1:5
)

netAnalysis_signalingRole_scatter(cellchat)

# Identification of major signaling roles of cell groups T
pathways.show <- cellchat@netP$pathways[1:5]
for (i in pathways.show) {
  netAnalysis_signalingRole_network(
    cellchat,
    signaling = i,
    width = 8,
    height = 2.5,
    font.size = 10
  )
}

saveRDS(cellchat, "CellChat_T_vs_N_T.rds")

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

cellchat2 <- createCellChat(object = seurat_n, group.by = "HPCA_main")
CellChatDB <- CellChatDB.human
cellchat2@DB <- CellChatDB
cellchat2 <- subsetData(cellchat2)
cellchat2 <- identifyOverExpressedGenes(cellchat2)
cellchat2 <- identifyOverExpressedInteractions(cellchat2)
cellchat2 <- computeCommunProb(cellchat2, type = "triMean")
cellchat2 <- filterCommunication(cellchat2, min.cells = 5)
available_pathways <- unique(CellChatDB.human$interaction$pathway_name)
df.net <- subsetCommunication(cellchat2)
cellchat2 <- computeCommunProbPathway(cellchat2)
cellchat2 <- aggregateNet(cellchat2)

# eger cellchat2 object varsa:
# cellchat2 <- readRDS("CellChat_T_vs_N_N.rds")

groupSize <- as.numeric(table(cellchat2@idents))
netVisual_circle(cellchat2@net$count, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Number of interactions")

cellchat2 <- netAnalysis_computeCentrality(cellchat2)
p1 <- netAnalysis_signalingRole_heatmap(cellchat2, pattern = "outgoing")
p2 <- netAnalysis_signalingRole_heatmap(cellchat2, pattern = "incoming")
p1 + p2

netVisual_heatmap(
  cellchat2,
  measure = "count"
)

netVisual_heatmap(
  cellchat2,
  measure = "weight"
)

netVisual_bubble(
  cellchat2,
  sources.use = 1:5,
  targets.use = 1:5
)

netAnalysis_signalingRole_scatter(cellchat2)

# Identification of major signaling roles of cell groups N
pathways.show2 <- cellchat2@netP$pathways[1:5]
for (i in pathways.show2) {
  netAnalysis_signalingRole_network(
    cellchat2,
    signaling = i,
    width = 8,
    height = 2.5,
    font.size = 10
  )
}

saveRDS(cellchat2, "CellChat_T_vs_N_N.rds")

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

###

cat("\n===== HPCA MAIN =====\n")
cat("T hucre sayisi:", ncol(seurat_t), "\n")
table(seurat_t$HPCA_main)
cat("\nN hucre sayisi:", ncol(seurat_n), "\n")
table(seurat_n$HPCA_main)

cat("\n===== HPCA FINE =====\n")
cat("T hucre sayisi:", ncol(seurat_t), "\n")
table(seurat_t$HPCA_fine)
cat("\nN hucre sayisi:", ncol(seurat_n), "\n")
table(seurat_n$HPCA_fine)

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# Cell-Chat LM vs T

seurat_lm <- subset(seurat_obj, subset = tissue == "LM")
seurat_t <- subset(seurat_obj, subset = tissue == "T")

cat("LM hucre sayisi:", ncol(seurat_lm), "\n")
table(seurat_lm$HPCA_main)

cat("T hucre sayisi:", ncol(seurat_t), "\n")
table(seurat_t$HPCA_main)

cellchat <- createCellChat(object = seurat_lm, group.by = "HPCA_main")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 5)
available_pathways <- unique(CellChatDB.human$interaction$pathway_name)
df.net <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# eger cellchat object varsa:
# cellchat <- readRDS("CellChat_LM_vs_T_LM.rds")

groupSize <- as.numeric(table(cellchat@idents))
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
cellchat <- netAnalysis_computeCentrality(cellchat)
p1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
p2<- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
p1+p2

netVisual_heatmap(
  cellchat,
  measure = "count"
)

netVisual_heatmap(
  cellchat,
  measure = "weight"
)

netVisual_bubble(
  cellchat,
  sources.use = 1:5,
  targets.use = 1:5
)

netAnalysis_signalingRole_scatter(cellchat)

# Identification of major signaling roles of cell groups T 
pathways.show2 <- cellchat2@netP$pathways[1:5]

for (i in pathways.show2) {
  netAnalysis_signalingRole_network(
    cellchat2,
    signaling = i,
    width = 8,
    height = 2.5,
    font.size = 10
  )
}

saveRDS(cellchat, "CellChat_LM_vs_T_LM.rds")

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

cellchat2 <- createCellChat(object = seurat_t, group.by = "HPCA_main")
CellChatDB <- CellChatDB.human
cellchat2@DB <- CellChatDB
cellchat2 <- subsetData(cellchat2)
cellchat2 <- identifyOverExpressedGenes(cellchat2)
cellchat2 <- identifyOverExpressedInteractions(cellchat2)
cellchat2 <- computeCommunProb(cellchat2, type = "triMean")
cellchat2 <- filterCommunication(cellchat2, min.cells = 5)
available_pathways <- unique(CellChatDB.human$interaction$pathway_name)
df.net <- subsetCommunication(cellchat2)
cellchat2 <- computeCommunProbPathway(cellchat2)
cellchat2 <- aggregateNet(cellchat2)

# eger cellchat2 object varsa:
# cellchat2 <- readRDS("CellChat_LM_vs_T_T.rds")

groupSize <- as.numeric(table(cellchat2@idents))
netVisual_circle(cellchat2@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
cellchat2 <- netAnalysis_computeCentrality(cellchat2)
p1 <- netAnalysis_signalingRole_heatmap(cellchat2, pattern = "outgoing")
p2<- netAnalysis_signalingRole_heatmap(cellchat2, pattern = "incoming")
p1+p2

netVisual_heatmap(
  cellchat2,
  measure = "count"
)

netVisual_heatmap(
  cellchat2,
  measure = "weight"
)

netVisual_bubble(
  cellchat2,
  sources.use = 1:5,
  targets.use = 1:5
)

netAnalysis_signalingRole_scatter(cellchat2)

# Identification of major signaling roles of cell groups LM
pathways.show <- cellchat@netP$pathways[1:5]

for (i in pathways.show) {
  netAnalysis_signalingRole_network(
    cellchat,
    signaling = i,
    width = 8,
    height = 2.5,
    font.size = 10
  )
}

saveRDS(cellchat2, "CellChat_LM_vs_T_T.rds")

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

###

cat("\n===== HPCA MAIN =====\n")
cat("LM hucre sayisi:", ncol(seurat_lm), "\n")
table(seurat_lm$HPCA_main)

cat("\nT hucre sayisi:", ncol(seurat_t), "\n")
table(seurat_t$HPCA_main)

cat("\n===== HPCA FINE =====\n")
cat("LM hucre sayisi:", ncol(seurat_lm), "\n")
table(seurat_lm$HPCA_fine)

cat("\nT hucre sayisi:", ncol(seurat_t), "\n")
table(seurat_t$HPCA_fine)

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

