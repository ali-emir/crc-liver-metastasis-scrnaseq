# Single-Cell RNA-Seq Analysis of Colorectal Cancer and Liver Metastasis (`GSE315534`)

An end-to-end single-cell transcriptomics (`scRNA-seq`) analysis workflow in **R** (`Seurat`, `scDblFinder`, `Harmony`, `SingleR`, `clusterProfiler`, and `CellChat`) investigating cellular heterogeneity, transcriptional shifts, and intercellular signaling across adjacent normal colon (`N`), primary colorectal tumor (`T`), and matched liver metastasis (`LM`) tissues.

---

## Dataset Overview

* **Accession:** NCBI GEO [`GSE315534`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315534)
* **Cohort Design:** 15 human tissue samples derived from 6 colorectal cancer patients:
  * **Adjacent Normal Colon (`N`):** 6 samples (`P1N`–`P6N`)
  * **Primary Colorectal Tumor (`T`):** 6 samples (`P1T`–`P6T`)
  * **Liver Metastasis (`LM`):** 3 samples (`P1LM`, `P2LM`, `P3LM`)
* **Detected Genes:** 33,694 features after merging sample matrices and removing duplicate gene symbols.

---

## Quality Control & Cell Filtering Summary

Raw 10x Genomics count matrices (`*_matrix.mtx.gz`, `*_barcodes.tsv.gz`, `*_genes.tsv.gz`) were loaded with `min.cells = 3` and `min.features = 200`, filtered for feature/UMI bounds (`200 < nFeature_RNA < 6000`, `15 < nCount_RNA < 25000`) and mitochondrial content (`percent.mt < 15%`), and screened per sample for doublets using `scDblFinder`:

| Filtering Stage | Adjacent Normal (`N`) | Primary Tumor (`T`) | Liver Metastasis (`LM`) | Total Cells |
| :--- | :---: | :---: | :---: | :---: |
| **Raw Merged Dataset** | 118,437 | 127,328 | 64,898 | **310,663** |
| **Post Gene & UMI Bounds** | — | — | — | **309,266** |
| **Post Mitochondrial Filter (`percent.mt < 15%`)** | — | — | — | **174,057** |
| **Post `scDblFinder` Singlet Retention (Final)** | **50,568** | **67,888** | **38,221** | **156,677** |

---

## Pipeline Architecture

```text
crc-liver-metastasis-scrnaseq/
├── README.md
├── .gitignore
├── figures/                                   # Key summary visualizations from the workflow
│   ├── 01_umap_overview_4panel.jpg
│   ├── 02_umap_cell_types_hpca.jpg
│   ├── 03_marker_genes_dotplot.png
│   ├── 04_cell_type_proportions_by_tissue.jpg
│   ├── 05_deg_volcano_macrophages_T_vs_N.jpg
│   ├── 06_go_enrichment_macrophages_T_vs_N.jpg
│   └── 07_cellchat_spp1_network_LM.jpg
└── scripts/
    ├── 01_qc_filtering_harmony.R              # Matrix ingestion, QC filtering, scDblFinder, PCA & Harmony
    ├── 02_clustering_annotation.R             # Multi-resolution clustering, UMAP, SingleR (HPCA & Monaco)
    ├── 03_deg_enrichment.R                    # Wilcoxon DEG (T vs. N & LM vs. T), Volcano, GO BP & KEGG
    └── 04_cellchat_communication.R            # CellChat ligand-receptor inference & pathway networks
```

### Analytical Steps
1. **Preprocessing & Integration (`scripts/01_qc_filtering_harmony.R`):** Log-normalization (`scale.factor = 10000`), selection of the top 2,500 highly variable genes (`vst`), regression of `nCount_RNA` and `percent.mt`, sample-aware doublet removal (`scDblFinder`), PCA, and patient-level batch correction via `Harmony` (`group.by.vars = "patient"`).
2. **Clustering & Reference Annotation (`scripts/02_clustering_annotation.R`):** Shared nearest neighbor (SNN) graph construction on the first 15 Harmony dimensions, stability inspection across resolutions `0.2`–`1.0` (`clustree`), Louvain clustering at `resolution = 0.5` (**21 clusters**, `0–20`), UMAP embedding, and cluster-level automated annotation via `SingleR` using `HumanPrimaryCellAtlasData()` (`HPCA_main` / `HPCA_fine`) and `MonacoImmuneData()` (`Monaco_main` / `Monaco_fine`), cross-checked with canonical lineage markers.
3. **Differential Expression & Functional Enrichment (`scripts/03_deg_enrichment.R`):** Cell-type-stratified Wilcoxon rank-sum testing (`FindMarkers`, `|avg_log2FC| > 0.25`, `p_val_adj < 0.05`) for `T vs. N` and `LM vs. T`, visualized via `ggplot2`/`ggrepel` volcano plots and followed by `clusterProfiler` Gene Ontology Biological Process (`enrichGO`) and KEGG (`enrichKEGG`) enrichment.
4. **Intercellular Communication Inference (`scripts/04_cellchat_communication.R`):** Independent condition-specific `CellChat` models (`N`, `T`, and `LM`) quantifying interaction counts, communication weights, sender/receiver centrality roles, and pathway-specific ligand–receptor networks.

---

## Key Results & Visualizations

### 1. Harmony Integration, Clustering & Cell-Type Annotation
After patient-level Harmony correction, the 156,677 singlets resolved into 21 clusters spanning 11 broad `HPCA_main` compartments (`B_cell`, `T_cells`, `NK_cell`, `Monocyte`, `Macrophage`, `Epithelial_cells`, `Endothelial_cells`, `Smooth_muscle_cells`, `Neurons`, `Fibroblasts`, and `Tissue_stem_cells`).

| 2×2 UMAP Overview (Tissue, Patient, Sample, Clusters) | `HPCA_main` Cell-Type Projection |
| :---: | :---: |
| ![UMAP Overview](figures/01_umap_overview_4panel.jpg) | ![HPCA Cell Types](figures/02_umap_cell_types_hpca.jpg) |

| Canonical Marker Expression Across `HPCA_main` Labels | Cell-Type Proportions Across `N`, `T`, and `LM` |
| :---: | :---: |
| ![Marker DotPlot](figures/03_marker_genes_dotplot.png) | ![Cell Proportions](figures/04_cell_type_proportions_by_tissue.jpg) |

---

### 2. Differential Expression & Pathway Enrichment Highlights
* **Primary Tumor vs. Adjacent Normal (`T vs. N`):**
  * Largest transcriptional shifts occurred in **Epithelial cells** (683 DEGs), **Fibroblasts** (473 DEGs; upregulation of extracellular matrix remodeling genes such as `SFRP4`, `CTHRC1`, and `CYR61`), and **Macrophages** (421 DEGs; upregulation of `SPP1` and `S100A9` alongside reduced antigen-presentation transcripts such as `HLA-DRB5`).
* **Liver Metastasis vs. Primary Tumor (`LM vs. T`):**
  * Prominent transcriptional remodeling was observed in **Epithelial cells** (453 DEGs; upregulation of `IDO1`, `LY6D`, and `ISG15`), **Tissue stem cells** (379 DEGs; enrichment of hepatic microenvironment-associated transcripts such as `ALB`, `FGA/B/G`, and `ORM1/2`), and **Macrophages** (182 DEGs; increased `APOC1` and `HLA-DRB5`).

| Macrophage DEG Volcano Plot (`T vs. N`) | Macrophage GO Biological Process Enrichment (`T vs. N`) |
| :---: | :---: |
| ![Macrophage Volcano](figures/05_deg_volcano_macrophages_T_vs_N.jpg) | ![Macrophage GO](figures/06_go_enrichment_macrophages_T_vs_N.jpg) |

---

### 3. Cell–Cell Communication Shifts (`CellChat`)
* **`T vs. N`:** Inferred `MHC-II` signaling centrality was prominent in adjacent normal (`N`) tissue, whereas primary tumor (`T`) networks showed stronger fibroblast-centered `COLLAGEN` and `CypA` signaling centrality.
* **`LM vs. T`:** Liver metastasis (`LM`) networks highlighted macrophage-centered `SPP1` signaling directed toward endothelial and tissue-stem-cell compartments, alongside broad `MHC-I` signaling directed toward `T_cells`.

<p align="center">
  <img src="figures/07_cellchat_spp1_network_LM.jpg" alt="CellChat SPP1 Network in LM" width="650"/>
</p>

---

## Methodological Notes & Limitations

* **Reference-Based Annotations:** `SingleR` (`HPCA` and `Monaco`) provides reference-guided cluster labels rather than definitive lineage proof; ambiguous clusters (such as stromal-like transcripts co-occurring within the `HPCA` `NK_cell` cluster) were flagged during marker inspection.
* **Statistical Granularity:** Cell-level Wilcoxon tests (`FindMarkers`) evaluate cell-population shifts across pooled singlets and do not substitute for patient-level pseudobulk replication (`n = 6` patients for `N`/`T`, `n = 3` for `LM`).
* **Descriptive Network Comparisons:** Separate `CellChat` objects were constructed per tissue condition (`N`, `T`, `LM`); therefore, cross-condition differences reflect relative network centrality rather than formal differential interaction testing.

---

## How to Reproduce

1. Download the raw count matrices (`*_matrix.mtx.gz`, `*_barcodes.tsv.gz`, `*_genes.tsv.gz`) for **`GSE315534`** from NCBI GEO into your working directory.
2. Install required CRAN and Bioconductor packages (`Seurat`, `scDblFinder`, `harmony`, `SingleR`, `celldex`, `clustree`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`, `CellChat`, `ggplot2`, `ggrepel`, `patchwork`, `dplyr`).
3. Execute the scripts in numerical order (`scripts/01_qc_filtering_harmony.R` through `scripts/04_cellchat_communication.R`). Intermediate `.rds` checkpoints are saved locally and ignored by `.gitignore`.
