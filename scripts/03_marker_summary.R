# 03_marker_summary.R
# Purpose:
#   Summarize the marker genes of every cluster, write a compact table and
#   draw a marker heatmap for a quick cluster annotation check.
#
# Input:
#   results/tables/cluster_markers.csv
#   results/objects/02_processed_seurat_object.rds
#
# Output:
#   results/tables/cluster_markers_top5.csv
#   results/tables/cluster_cell_counts.csv
#   figures/figure1/marker_heatmap_top3.pdf

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

# ---------------------------------------------------------------------------
# 0. Parameters
# ---------------------------------------------------------------------------
top_n_table   <- 5   # marker genes written to the compact table
top_n_heatmap <- 3   # marker genes per cluster shown in the heatmap

# ---------------------------------------------------------------------------
# 1. Read the marker table
# ---------------------------------------------------------------------------
markers <- read.csv("results/tables/cluster_markers.csv")

if (nrow(markers) == 0) {
  stop("No marker genes found, check the marker analysis step in 02 script.")
}

# ---------------------------------------------------------------------------
# 2. Top marker genes per cluster
# ---------------------------------------------------------------------------
markers_top <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), p_val_adj, .by_group = TRUE) %>%
  slice_head(n = top_n_table) %>%
  ungroup() %>%
  select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj)

write.csv(
  markers_top,
  file      = "results/tables/cluster_markers_top5.csv",
  row.names = FALSE
)

print(
  markers_top %>%
    count(cluster, name = "n_top_markers")
)

# ---------------------------------------------------------------------------
# 3. Cell number per cluster
# ---------------------------------------------------------------------------
seu <- readRDS("results/objects/02_processed_seurat_object.rds")

cluster_counts <- as.data.frame(table(cluster = seu$seurat_clusters))
colnames(cluster_counts) <- c("cluster", "n_cells")

write.csv(
  cluster_counts,
  file      = "results/tables/cluster_cell_counts.csv",
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 4. Heatmap of the top markers
# ---------------------------------------------------------------------------
top_genes <- markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = top_n_heatmap) %>%
  ungroup() %>%
  pull(gene) %>%
  unique()

pdf("figures/figure1/marker_heatmap_top3.pdf", width = 10, height = 8)
print(
  DoHeatmap(seu, features = top_genes) + NoLegend()
)
dev.off()

message("Marker summary finished: ", nrow(markers_top), " marker records saved.")
