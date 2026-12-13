# ==============================================================================
# Colorectal Cancer & Liver Metastasis scRNA-seq Analysis (GEO: GSE315534)
# Author: Ali Emir Gulerde
# ==============================================================================
# Module 03: Cell-Type-Specific Differential Expression (DEG) & GO/KEGG Enrichment

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)
library(presto)

# Load annotated Seurat object generated in Module 02:
# seurat_obj <- readRDS("seuratpreprocessedfinal15PC_hpca_immune.rds")

##########
# T vs N
##########

# if we have the degs already:
# files <- list.files(
#   "T_vs_N_HPCA_main",
#   pattern = "\\.csv$",
#   full.names = TRUE
# )
# 
# for(f in files){
#   
#   message("Processing: ", basename(f))
#   
#   deg <- read.csv(f,row.names=1)
#   
#   genes <- rownames(deg)
#   
#   entrez <- bitr(
#     genes,
#     fromType="SYMBOL",
#     toType="ENTREZID",
#     OrgDb=org.Hs.eg.db
#   )
#   
#   entrez_ids <- unique(entrez$ENTREZID)
#   
#   if(length(entrez_ids)<5) next
#   
#   ego <- enrichGO(
#     gene=entrez_ids,
#     OrgDb=org.Hs.eg.db,
#     keyType="ENTREZID",
#     ont="BP"
#   )
#   
#   if(nrow(as.data.frame(ego))>0){
#     
#     p <- dotplot(ego)+ggtitle(
#       paste0(
#         tools::file_path_sans_ext(basename(f)),
#         "_GO"
#       )
#     )
#     
#     ggsave(
#       paste0(
#         "T_vs_N_HPCA_main/",
#         tools::file_path_sans_ext(basename(f)),
#         "_GO.pdf"
#       ),
#       p,
#       width=10,
#       height=10,
#       units="in"
#     )
#     
#   }
#   
#   ekegg <- enrichKEGG(
#     gene=entrez_ids,
#     organism="hsa"
#   )
#   
#   if(nrow(as.data.frame(ekegg))>0){
#     
#     p <- dotplot(ekegg)+ggtitle(
#       paste0(
#         tools::file_path_sans_ext(basename(f)),
#         "_KEGG"
#       )
#     )
#     
#     ggsave(
#       paste0(
#         "T_vs_N_HPCA_main/",
#         tools::file_path_sans_ext(basename(f)),
#         "_KEGG.pdf"
#       ),
#       p,
#       width=10,
#       height=10,
#       units="in"
#     )
#     
#   }
#   
# }
# until here

####################
# Volcano T vs N
####################

input_folder  <- "T_vs_N_HPCA_main"
output_folder <- "VolcanoPlots_T_vs_N"

dir.create(output_folder, showWarnings = FALSE)

width_plot  <- 10
height_plot <- 10

csv_files <- list.files(
  input_folder,
  pattern = "\\.csv$",
  full.names = TRUE
)

for(file in csv_files){
  
  deg <- read.csv(file, row.names = 1)
  
  if(!"gene" %in% colnames(deg)){
    deg$gene <- rownames(deg)
  }
  
  deg <- deg[!is.na(deg$p_val_adj), ]
  
  deg$minusLog10 <- -log10(pmax(deg$p_val_adj, 1e-300))
  
  deg$status <- "Not Significant"
  
  deg$status[
    deg$avg_log2FC >= 1 &
      deg$p_val_adj < 0.05
  ] <- "Up"
  
  deg$status[
    deg$avg_log2FC <= -1 &
      deg$p_val_adj < 0.05
  ] <- "Down"
  
  labels_up <- deg %>%
    filter(status == "Up") %>%
    arrange(p_val_adj) %>%
    head(10)
  
  labels_down <- deg %>%
    filter(status == "Down") %>%
    arrange(p_val_adj) %>%
    head(10)
  
  labels <- rbind(labels_up, labels_down)
  
  xmax <- max(abs(deg$avg_log2FC), na.rm = TRUE) * 1.1
  ymax <- max(deg$minusLog10[is.finite(deg$minusLog10)], na.rm = TRUE) * 1.08
  
  p <- ggplot(
    deg,
    aes(avg_log2FC, minusLog10)
  ) +
    
    geom_point(
      aes(color = status),
      size = 1.8,
      alpha = 0.8
    ) +
    
    scale_color_manual(
      values = c(
        "Up" = "#D73027",
        "Down" = "#4575B4",
        "Not Significant" = "grey80"
      )
    ) +
    
    geom_vline(
      xintercept = c(-1, 1),
      linetype = 2,
      linewidth = 0.4
    ) +
    
    geom_hline(
      yintercept = -log10(0.05),
      linetype = 2,
      linewidth = 0.4
    ) +
    
    geom_text_repel(
      data = labels,
      aes(label = gene),
      size = 3.5,
      box.padding = 0.5,
      point.padding = 0.4,
      segment.size = 0.35,
      max.overlaps = Inf,
      force = 2,
      force_pull = 0.5
    ) +
    
    coord_cartesian(
      xlim = c(-xmax, xmax),
      ylim = c(0, ymax),
      clip = "off"
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      legend.title = element_blank(),
      plot.title = element_text(hjust = 0.5),
      plot.margin = margin(15, 35, 15, 15)
    ) +
    
    labs(
      title = tools::file_path_sans_ext(basename(file)),
      x = expression(log[2]~Fold~Change),
      y = expression(-log[10]~Adjusted~P)
    )
  
  ggsave(
    filename = file.path(
      output_folder,
      paste0(
        tools::file_path_sans_ext(basename(file)),
        "_Volcano.pdf"
      )
    ),
    plot = p,
    width = width_plot,
    height = height_plot,
    units = "in",
    device = cairo_pdf
  )
  
}

#GO&KEGG Analysis
#Corrected DEG
celltissue_col <- "HPCA_main"
Idents(seurat_obj) <- "tissue"
dir.create("T_vs_N_HPCA_main", showWarnings = FALSE)

celltissues <- sort(unique(na.omit(seurat_obj$HPCA_main)))

for (ct in celltissues) {
  message("Processing: ", ct)
  
  cells_ct <- rownames(seurat_obj@meta.data)[
    seurat_obj@meta.data$HPCA_main == ct & 
      !is.na(seurat_obj@meta.data$HPCA_main)
  ]
  
  if (length(cells_ct) == 0) {
    message(ct, ": skipped (not found)")
    next
  }
  
  obj_ct <- subset(seurat_obj, cells = cells_ct)
  
  if (!all(c("T", "N") %in% unique(obj_ct$tissue))) {
    message(ct, ": skipped (missing T or N)")
    next
  }
  
  tab <- table(obj_ct$tissue)
  if (tab["T"] < 10 || tab["N"] < 10) {
    message(ct, ": skipped (too few cells)")
    next
  }
  
  Idents(obj_ct) <- "tissue"
  
  # -----------------------------
  # DEG (T vs N)
  # -----------------------------
  deg <- FindMarkers(
    obj_ct,
    ident.1 = "T",
    ident.2 = "N",
    logfc.threshold = 1,
    min.pct = 0.1
  )
  deg <- deg %>% filter(p_val_adj < 0.05)
  
  if (nrow(deg) == 0) {
    message(ct, ": no DEGs")
    next
  }
  
  label <- paste0("T_vs_N_in_", ct)
  write.csv(
    deg,
    file = paste0("T_vs_N_HPCA_main/DEGs_", label, ".csv")
  )
  
  # -----------------------------
  # SYMBOL -> ENTREZ
  # -----------------------------
  genes <- rownames(deg)
  entrez <- bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  entrez_ids <- unique(entrez$ENTREZID)
  
  if (length(entrez_ids) < 5) {
    message(ct, ": too few genes for enrichment")
    next
  }
  
  # -----------------------------
  # GO (BP)
  # -----------------------------
  ego <- enrichGO(
    gene = entrez_ids,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    p1 <- dotplot(ego) + ggtitle(paste("GO BP - T vs N -", ct))
    print(p1) # show in console
    ggsave(
      filename = paste0("T_vs_N_HPCA_main/GO_", label, ".pdf"),
      plot = p1,
      width = 10,
      height = 10,
      units = "in"
    )
  }
  
  # -----------------------------
  # KEGG
  # -----------------------------
  ekegg <- enrichKEGG(
    gene = entrez_ids,
    organism = "hsa",
    pvalueCutoff = 0.05
  )
  
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    p2 <- dotplot(ekegg) + ggtitle(paste("KEGG - T vs N -", ct))
    print(p2) # show in console
    ggsave(
      filename = paste0("T_vs_N_HPCA_main/KEGG_", label, ".pdf"),
      plot = p2,
      width = 10,
      height = 10,
      units = "in"
    )
  }
  
  message(ct, ": done")
}

##########
# LM vs T
##########

# if we have the degs already:
# files <- list.files(
#   "LM_vs_T_HPCA_main",
#   pattern = "\\.csv$",
#   full.names = TRUE
# )
# 
# for(f in files){
#   
#   message("Processing: ", basename(f))
#   
#   deg <- read.csv(f,row.names=1)
#   
#   genes <- rownames(deg)
#   
#   entrez <- bitr(
#     genes,
#     fromType="SYMBOL",
#     toType="ENTREZID",
#     OrgDb=org.Hs.eg.db
#   )
#   
#   entrez_ids <- unique(entrez$ENTREZID)
#   
#   if(length(entrez_ids)<5) next
#   
#   ego <- enrichGO(
#     gene=entrez_ids,
#     OrgDb=org.Hs.eg.db,
#     keyType="ENTREZID",
#     ont="BP"
#   )
#   
#   if(nrow(as.data.frame(ego))>0){
#     
#     p <- dotplot(ego)+ggtitle(
#       paste0(
#         tools::file_path_sans_ext(basename(f)),
#         "_GO"
#       )
#     )
#     
#     ggsave(
#       paste0(
#         "LM_vs_T_HPCA_main/",
#         tools::file_path_sans_ext(basename(f)),
#         "_GO.pdf"
#       ),
#       p,
#       width=10,
#       height=10,
#       units="in"
#     )
#     
#   }
#   
#   ekegg <- enrichKEGG(
#     gene=entrez_ids,
#     organism="hsa"
#   )
#   
#   if(nrow(as.data.frame(ekegg))>0){
#     
#     p <- dotplot(ekegg)+ggtitle(
#       paste0(
#         tools::file_path_sans_ext(basename(f)),
#         "_KEGG"
#       )
#     )
#     
#     ggsave(
#       paste0(
#         "LM_vs_T_HPCA_main/",
#         tools::file_path_sans_ext(basename(f)),
#         "_KEGG.pdf"
#       ),
#       p,
#       width=10,
#       height=10,
#       units="in"
#     )
# 
#   }
# 
# }
# until here

####################
# Volcano LM vs T
####################

input_folder  <- "LM_vs_T_HPCA_main"
output_folder <- "VolcanoPlots_LM_vs_T"

dir.create(output_folder, showWarnings = FALSE)

width_plot  <- 10
height_plot <- 10

csv_files <- list.files(
  input_folder,
  pattern = "\\.csv$",
  full.names = TRUE
)

for(file in csv_files){
  
  deg <- read.csv(file, row.names = 1)
  
  if(!"gene" %in% colnames(deg)){
    deg$gene <- rownames(deg)
  }
  
  deg <- deg[!is.na(deg$p_val_adj), ]
  
  deg$minusLog10 <- -log10(pmax(deg$p_val_adj, 1e-300))
  
  deg$status <- "Not Significant"
  
  deg$status[
    deg$avg_log2FC >= 1 &
      deg$p_val_adj < 0.05
  ] <- "Up"
  
  deg$status[
    deg$avg_log2FC <= -1 &
      deg$p_val_adj < 0.05
  ] <- "Down"
  
  labels_up <- deg %>%
    filter(status == "Up") %>%
    arrange(p_val_adj) %>%
    head(10)
  
  labels_down <- deg %>%
    filter(status == "Down") %>%
    arrange(p_val_adj) %>%
    head(10)
  
  labels <- rbind(labels_up, labels_down)
  
  xmax <- max(abs(deg$avg_log2FC), na.rm = TRUE) * 1.1
  ymax <- max(deg$minusLog10[is.finite(deg$minusLog10)], na.rm = TRUE) * 1.08
  
  p <- ggplot(
    deg,
    aes(avg_log2FC, minusLog10)
  ) +
    
    geom_point(
      aes(color = status),
      size = 1.8,
      alpha = 0.8
    ) +
    
    scale_color_manual(
      values = c(
        "Up" = "#D73027",
        "Down" = "#4575B4",
        "Not Significant" = "grey80"
      )
    ) +
    
    geom_vline(
      xintercept = c(-1, 1),
      linetype = 2,
      linewidth = 0.4
    ) +
    
    geom_hline(
      yintercept = -log10(0.05),
      linetype = 2,
      linewidth = 0.4
    ) +
    
    geom_text_repel(
      data = labels,
      aes(label = gene),
      size = 3.5,
      box.padding = 0.5,
      point.padding = 0.4,
      segment.size = 0.35,
      max.overlaps = Inf,
      force = 2,
      force_pull = 0.5
    ) +
    
    coord_cartesian(
      xlim = c(-xmax, xmax),
      ylim = c(0, ymax),
      clip = "off"
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      legend.title = element_blank(),
      plot.title = element_text(hjust = 0.5),
      plot.margin = margin(15, 35, 15, 15)
    ) +
    
    labs(
      title = tools::file_path_sans_ext(basename(file)),
      x = expression(log[2]~Fold~Change),
      y = expression(-log[10]~Adjusted~P)
    )
  
  ggsave(
    filename = file.path(
      output_folder,
      paste0(
        tools::file_path_sans_ext(basename(file)),
        "_Volcano.pdf"
      )
    ),
    plot = p,
    width = width_plot,
    height = height_plot,
    units = "in",
    device = cairo_pdf
  )
  
}

#GO&KEGG Analysis
#Corrected DEG
celltissue_col <- "HPCA_main"
Idents(seurat_obj) <- "tissue"
dir.create("LM_vs_T_HPCA_main", showWarnings = FALSE)

celltissues <- sort(unique(na.omit(seurat_obj$HPCA_main)))

for (ct in celltissues) {
  message("Processing: ", ct)
  
  cells_ct <- rownames(seurat_obj@meta.data)[
    seurat_obj@meta.data$HPCA_main == ct & 
      !is.na(seurat_obj@meta.data$HPCA_main)
  ]
  
  if (length(cells_ct) == 0) {
    message(ct, ": skipped (not found)")
    next
  }
  
  obj_ct <- subset(seurat_obj, cells = cells_ct)
  
  if (!all(c("LM", "T") %in% unique(obj_ct$tissue))) {
    message(ct, ": skipped (missing LM or T)")
    next
  }
  
  tab <- table(obj_ct$tissue)
  if (tab["LM"] < 10 || tab["T"] < 10) {
    message(ct, ": skipped (too few cells)")
    next
  }
  
  Idents(obj_ct) <- "tissue"
  
  # -----------------------------
  # DEG (LM vs T)
  # -----------------------------
  deg <- FindMarkers(
    obj_ct,
    ident.1 = "LM",
    ident.2 = "T",
    logfc.threshold = 1,
    min.pct = 0.1
  )
  deg <- deg %>% filter(p_val_adj < 0.05)
  
  if (nrow(deg) == 0) {
    message(ct, ": no DEGs")
    next
  }
  
  label <- paste0("LM_vs_T_in_", ct)
  write.csv(
    deg,
    file = paste0("LM_vs_T_HPCA_main/DEGs_", label, ".csv")
  )
  
  # -----------------------------
  # SYMBOL -> ENTREZ
  # -----------------------------
  genes <- rownames(deg)
  entrez <- bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  entrez_ids <- unique(entrez$ENTREZID)
  
  if (length(entrez_ids) < 5) {
    message(ct, ": too few genes for enrichment")
    next
  }
  
  # -----------------------------
  # GO (BP)
  # -----------------------------
  ego <- enrichGO(
    gene = entrez_ids,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    p1 <- dotplot(ego) + ggtitle(paste("GO BP - LM vs T -", ct))
    print(p1) # show in console
    ggsave(
      filename = paste0("LM_vs_T_HPCA_main/GO_", label, ".pdf"),
      plot = p1,
      width = 10,
      height = 10,
      units = "in"
    )
  }
  
  # -----------------------------
  # KEGG
  # -----------------------------
  ekegg <- enrichKEGG(
    gene = entrez_ids,
    organism = "hsa",
    pvalueCutoff = 0.05
  )
  
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    p2 <- dotplot(ekegg) + ggtitle(paste("KEGG - LM vs T -", ct))
    print(p2) # show in console
    ggsave(
      filename = paste0("LM_vs_T_HPCA_main/KEGG_", label, ".pdf"),
      plot = p2,
      width = 10,
      height = 10,
      units = "cm"
    )
  }
  
  message(ct, ": done")
}

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

##################################################
cluster.all.markers <- FindAllMarkers(seurat_obj, logfc.threshold = 0.25, only.pos = TRUE, min.pct = 0.25)
degs <- cluster.all.markers$gene

#ENSEMBLID Ver GeneID yerine
convert_to_ensembl <- function(genes) {
  AnnotationDbi::mapIds(
    x = org.Hs.eg.db,
    keys = genes,
    column = "ENSEMBL",
    keytype = "SYMBOL",
    multiVals = "first"
  )
}

degs_ensembl <- convert_to_ensembl(degs)

ego <- clusterProfiler::enrichGO(
  gene = degs,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)
p1 <- dotplot(ego) + ggtitle("GO Biological Processes")

print(p1)

ggsave(
  filename = "GO_Biological_Processes.pdf",
  plot = p1,
  width = 10,
  height = 10,
  units = "in",
  dpi = 300
)

convert_to_entrez <- function(ensg_ids) {
  entrez_ids <- mapIds(
    org.Hs.eg.db,
    keys = ensg_ids,
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )
  return(entrez_ids)
}

degs_entrez <- convert_to_entrez(degs)
degs_entrez <- degs_entrez[!is.na(degs_entrez)]
print(degs_entrez)

ekegg <- enrichKEGG(
  gene = degs_entrez,
  organism = "hsa",
  keyType = "kegg",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

if (!is.null(ekegg)) {
  p2 <- dotplot(ekegg) + ggtitle("KEGG Descriptions")
  print(p2)
  ggsave(
    filename = "KEGG_Descriptions.pdf",
    plot = p2,
    width = 10,
    height = 10,
    units = "in",
    dpi = 300
  )
} else {
  print("No Descriptions were enriched.")
}

Idents(seurat_obj) <- "HPCA_fine"
celltissues <- levels(Idents(seurat_obj))
deg_list <- list()

for (ct in celltissues) {
  deg_list[[ct]] <- FindMarkers(
    seurat_obj,
    ident.1 = ct,
    ident.2 = NULL,
    logfc.threshold = 0.25,
    min.pct = 0.1
  )
  safe_ct <- gsub("[^A-Za-z0-9_-]", "_", ct)
  write.csv(
    deg_list[[ct]],
    paste0("DEGs_", safe_ct, ".csv")
  )
}

####unused####
# extract_significant_genes <- function(deg_results, p_val_thresh = 0.05, logfc_thresh = 0.25) {
#   significant_genes <- deg_results[deg_results$p_val_adj < p_val_thresh & abs(deg_results$avg_log2FC) > logfc_thresh, ]
#   gene_symbols <- rownames(significant_genes)
#   entrez_ids <- bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
#   return(entrez_ids$ENTREZID)}
##############

celltissue_col <- "HPCA_main"
condition_col <- "tissue"
dir.create("DEG_by_celltissue", showWarnings = FALSE)

meta <- seurat_obj@meta.data
colnames(meta)
table(meta[[condition_col]])
table(meta[[celltissue_col]])
celltissues <- na.omit(unique(meta[[celltissue_col]]))

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

##########
# T vs N
##########
for (ct in celltissues) {
  cells_ct <- rownames(meta)[meta[[celltissue_col]] == ct & !is.na(meta[[celltissue_col]])]
  obj_ct <- subset(seurat_obj, cells = cells_ct)
  tab <- table(obj_ct@meta.data[[condition_col]])
  
  if (!all(c("T", "N") %in% names(tab))) {
    message("Skipping ", ct, ": T or N missing")
    next
  }
  
  # Minimum hucre kontrolu
  if (tab["T"] < 3 || tab["N"] < 3) {
    message("Skipping ", ct, ": too few cells in T or N")
    next
  }
  
  Idents(obj_ct) <- obj_ct@meta.data[[condition_col]]
  deg <- FindMarkers(
    obj_ct,
    ident.1 = "T",
    ident.2 = "N",
    logfc.threshold = 1,
    min.pct = 0.25,
    test.use = "wilcox"
  )
  deg$gene <- rownames(deg)
  safe_ct <- gsub("[^A-Za-z0-9_-]", "_", ct)
  write.csv(
    deg,
    paste0("DEG_by_celltissue/DEGs_", safe_ct, "_T_vs_N.csv"),
    row.names = FALSE
  )
}

##########
# LM vs T
##########

for (ct in celltissues) {
  
  cells_ct <- rownames(meta)[meta[[celltissue_col]] == ct & !is.na(meta[[celltissue_col]])]
  
  obj_ct <- subset(seurat_obj, cells = cells_ct)
  
  tab <- table(obj_ct@meta.data[[condition_col]])
  
  if (!all(c("LM","T") %in% names(tab))) {
    message("Skipping ", ct, ": LM or T missing")
    next
  }
  
  # Minimum hucre kontrolu
  if (tab["T"] < 3 || tab["LM"] < 3) {
    message("Skipping ", ct, ": too few cells in T or LM")
    next
  }
  
  Idents(obj_ct) <- obj_ct@meta.data[[condition_col]]
  
  deg <- FindMarkers(
    obj_ct,
    ident.1 = "LM",
    ident.2 = "T",
    logfc.threshold = 1,
    min.pct = 0.25,
    test.use = "wilcox"
  )
  
  deg$gene <- rownames(deg)
  
  safe_ct <- gsub("[^A-Za-z0-9_-]", "_", ct)
  
  write.csv(
    deg,
    paste0("DEG_by_celltissue/DEGs_", safe_ct, "_LM_vs_T.csv"),
    row.names = FALSE
  )
}

format(Sys.time(), "%Y-%m-%d %H:%M:%S")

