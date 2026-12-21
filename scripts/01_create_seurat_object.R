# 01_create_seurat_object.R
# Purpose:
#   Load 10X Genomics scRNA-seq data and create a Seurat object.
#
# Input:
#   data/raw/filtered_feature_bc_matrix/
#
# Output:
#   results/objects/01_raw_seurat_object.rds
#   results/tables/01_cell_counts_raw.csv
#   docs/session_info_01.txt

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

# ---------------------------------------------------------------------------
# 0. Parameters
# ---------------------------------------------------------------------------
set.seed(2026100041)          # keep the analysis reproducible

project_name <- "scRNAseq_system_immunology_advanced_2026100041"
data_dir     <- "data/raw/filtered_feature_bc_matrix"

min_cells    <- 3             # a gene must be detected in at least 3 cells
min_features <- 200           # a cell must express at least 200 genes

# Human mitochondrial genes start with "MT-", mouse with "mt-".
mt_pattern <- "^MT-"

# ---------------------------------------------------------------------------
# 1. Check input
# ---------------------------------------------------------------------------
if (!dir.exists(data_dir)) {
  stop("Input directory not found: ", data_dir)
}

# ---------------------------------------------------------------------------
# 2. Read the 10X matrix
# ---------------------------------------------------------------------------
counts <- Read10X(data.dir = data_dir)

# ---------------------------------------------------------------------------
# 3. Create the Seurat object
# ---------------------------------------------------------------------------
seu <- CreateSeuratObject(
  counts       = counts,
  project      = project_name,
  min.cells    = min_cells,
  min.features = min_features
)

# ---------------------------------------------------------------------------
# 4. Mitochondrial content
# ---------------------------------------------------------------------------
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = mt_pattern)

# ---------------------------------------------------------------------------
# 5. Record the object size, save the object and the session information
# ---------------------------------------------------------------------------
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/objects", recursive = TRUE, showWarnings = FALSE)
dir.create("docs",            recursive = TRUE, showWarnings = FALSE)

cell_counts <- data.frame(
  sample    = project_name,
  n_cells   = ncol(seu),
  n_genes   = nrow(seu),
  min_cells = min_cells,
  min_features = min_features
)

write.csv(
  cell_counts,
  file      = "results/tables/01_cell_counts_raw.csv",
  row.names = FALSE
)

saveRDS(
  seu,
  file = "results/objects/01_raw_seurat_object.rds"
)

writeLines(capture.output(sessionInfo()), "docs/session_info_01.txt")

message(
  "Raw Seurat object saved: ",
  ncol(seu), " cells x ", nrow(seu), " genes"
)
