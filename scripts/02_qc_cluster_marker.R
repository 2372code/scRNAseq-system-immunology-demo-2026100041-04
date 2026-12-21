# 02_qc_cluster_marker.R
# Purpose:
#   Perform quality control, normalization, dimensional reduction, clustering,
#   UMAP visualization, marker gene analysis and immune marker visualization.
#
# Input:
#   results/objects/01_raw_seurat_object.rds
#
# Output:
#   results/objects/02_processed_seurat_object.rds
#   results/tables/cluster_markers.csv
#   figures/figure1/QC_violin_before_filtering.pdf
#   figures/figure1/UMAP_clusters.pdf
#   figures/figure1/marker_dotplot.pdf
#   figures/figure1/featureplot_marker_genes.pdf
#   docs/session_info_02.txt

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ---------------------------------------------------------------------------
# 0. Parameters
#   All thresholds live here, so that a parameter change is a one-line diff
#   and can be described clearly in the commit message and Pull Request.
# ---------------------------------------------------------------------------
set.seed(2026100041)

qc <- list(
  min_features_cell = 200,    # nFeature_RNA lower bound
  max_features_cell = 6000,   # nFeature_RNA upper bound
  max_percent_mt    = 10      # mitochondrial percentage upper bound
)

dr <- list(
  n_variable_features = 3000,
  n_pcs               = 50,
  dims                = 1:30,
  resolution          = 0.8
)

mk <- list(
  only_positive   = TRUE,
  min_pct         = 0.25,
  logfc_threshold = 0.25
)

# ---------------------------------------------------------------------------
# 1. Load the raw Seurat object
# ---------------------------------------------------------------------------
seu <- readRDS("results/objects/01_raw_seurat_object.rds")

dir.create("figures/figure1",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables",   recursive = TRUE, showWarnings = FALSE)
dir.create("results/objects",  recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 2. QC visualization before filtering
# ---------------------------------------------------------------------------
pdf("figures/figure1/QC_violin_before_filtering.pdf", width = 10, height = 5)
print(
  VlnPlot(
    seu,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol     = 3
  )
)
dev.off()

# ---------------------------------------------------------------------------
# 3. Filter low-quality cells
# ---------------------------------------------------------------------------
seu <- subset(
  seu,
  subset =
    nFeature_RNA > qc$min_features_cell &
    nFeature_RNA < qc$max_features_cell &
    percent.mt   < qc$max_percent_mt
)

message("Cells retained after QC: ", ncol(seu))

# ---------------------------------------------------------------------------
# 4. Normalization and variable features
# ---------------------------------------------------------------------------
seu <- NormalizeData(seu)

seu <- FindVariableFeatures(
  seu,
  selection.method = "vst",
  nfeatures        = dr$n_variable_features
)

# ---------------------------------------------------------------------------
# 5. Scaling and PCA
# ---------------------------------------------------------------------------
seu <- ScaleData(seu)

seu <- RunPCA(seu, npcs = dr$n_pcs)

# ---------------------------------------------------------------------------
# 6. Neighbor graph, clustering and UMAP
# ---------------------------------------------------------------------------
seu <- FindNeighbors(seu, dims = dr$dims)

seu <- FindClusters(seu, resolution = dr$resolution)

seu <- RunUMAP(seu, dims = dr$dims)

pdf("figures/figure1/UMAP_clusters.pdf", width = 6, height = 5)
print(
  DimPlot(seu, reduction = "umap", label = TRUE)
)
dev.off()

# ---------------------------------------------------------------------------
# 7. Marker genes for every cluster
# ---------------------------------------------------------------------------
markers <- FindAllMarkers(
  seu,
  only.pos        = mk$only_positive,
  min.pct         = mk$min_pct,
  logfc.threshold = mk$logfc_threshold
)

write.csv(
  markers,
  file      = "results/tables/cluster_markers.csv",
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 8. Immune marker panel
# ---------------------------------------------------------------------------
marker_genes <- c(
  "CD3D", "CD3E", "TRAC",        # T cells
  "CD4", "CD8A",                 # CD4+ / CD8+ T cell subsets
  "MS4A1", "CD79A",              # B cells
  "NKG7", "GNLY",                # NK cells
  "LYZ", "LST1",                 # Myeloid cells
  "S100A8", "S100A9",            # Neutrophils / inflammatory myeloid cells
  "FCGR3A", "MS4A7",             # Monocytes / macrophages
  "CD68", "CD163",               # Macrophages
  "MKI67", "TOP2A"               # Proliferating cells
)

pdf("figures/figure1/marker_dotplot.pdf", width = 12, height = 6)
print(
  DotPlot(seu, features = marker_genes) + RotatedAxis()
)
dev.off()

pdf("figures/figure1/featureplot_marker_genes.pdf", width = 10, height = 8)
print(
  FeaturePlot(
    seu,
    features = c("CD3D", "MS4A1", "LYZ", "NKG7"),
    ncol     = 2
  )
)
dev.off()

# ---------------------------------------------------------------------------
# 9. Save the processed object and the session information
# ---------------------------------------------------------------------------
saveRDS(
  seu,
  file = "results/objects/02_processed_seurat_object.rds"
)

writeLines(capture.output(sessionInfo()), "docs/session_info_02.txt")

message("Clusters detected: ", length(levels(seu$seurat_clusters)))
