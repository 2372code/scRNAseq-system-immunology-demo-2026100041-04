# scRNAseq-system-immunology-advanced-2026100041

## Project overview

This repository contains R scripts for a basic-to-intermediate scRNA-seq analysis workflow using Seurat, prepared for the course assignment **作业_04 (GitHub 进阶使用)**.

The project is designed for medical omics and systems immunology research, especially for immune cell heterogeneity analysis, quality control, clustering, marker gene discovery and immune marker visualization.

## Author

- Name: 杨佳欣
- Student ID: 2026100041
- Course assignment: 作业_04
- Repository scope: scRNA-seq analysis workflow, code and parameter records only

## Research field

Medical omics and systems immunology.

## Analysis workflow

This repository contains three R scripts, run in the following order:

1. `scripts/01_create_seurat_object.R`
   Load 10X Genomics scRNA-seq data and create a Seurat object.

2. `scripts/02_qc_cluster_marker.R`
   Perform quality control, normalization, dimensional reduction, clustering, UMAP visualization, marker gene analysis and immune marker visualization.

3. `scripts/03_marker_summary.R`
   Summarize the top marker genes of every cluster, write a compact table and draw a marker heatmap.

## Directory structure

```text
scRNAseq-system-immunology-advanced-2026100041/
│
├── README.md
├── .gitignore
│
├── scripts/
│   ├── 01_create_seurat_object.R
│   ├── 02_qc_cluster_marker.R
│   └── 03_marker_summary.R
│
├── data/
│   ├── raw/
│   └── metadata/
│
├── results/
│   ├── objects/
│   └── tables/
│
├── figures/
│   └── figure1/
│
└── docs/
    └── analysis_notes.md
```

Empty directories are kept in Git with a `.gitkeep` file, so the structure stays identical after cloning on another machine.

## Input data

The expected input data are 10X Genomics formatted files stored locally in:

```text
data/raw/filtered_feature_bc_matrix/
```

This folder usually contains:

```text
barcodes.tsv.gz
features.tsv.gz
matrix.mtx.gz
```

Raw sequencing data and large Seurat objects are **not** uploaded to GitHub; see `.gitignore`.

## Running order

```bash
Rscript scripts/01_create_seurat_object.R
Rscript scripts/02_qc_cluster_marker.R
Rscript scripts/03_marker_summary.R
```

## Output files

```text
results/objects/01_raw_seurat_object.rds
results/objects/02_processed_seurat_object.rds
results/tables/01_cell_counts_raw.csv
results/tables/cluster_markers.csv
results/tables/cluster_markers_top5.csv
figures/figure1/QC_violin_before_filtering.pdf
figures/figure1/UMAP_clusters.pdf
figures/figure1/marker_dotplot.pdf
figures/figure1/featureplot_marker_genes.pdf
figures/figure1/marker_heatmap_top3.pdf
docs/session_info_01.txt
```

## Parameter summary

| Step | Parameter | Value |
| --- | --- | --- |
| Create object | `min.cells` | 3 |
| Create object | `min.features` | 200 |
| QC | `nFeature_RNA` | > 200 and < 6000 |
| QC | `percent.mt` | < 10 |
| Normalization | method | LogNormalize (default) |
| Variable genes | `nfeatures` | 3000 |
| PCA | `npcs` | 50 |
| Clustering | `dims` | 1:30 |
| Clustering | `resolution` | 0.8 |
| Marker analysis | `only.pos / min.pct / logfc.threshold` | TRUE / 0.25 / 0.25 |

All thresholds are recorded in `docs/analysis_notes.md` and should be adjusted according to species, tissue type and sequencing depth.

## Version history

| Version | Branch | Date | Notes |
| --- | --- | --- | --- |
| v1.0 | `main` | 2026-12-21 | Initial workflow: object creation, QC, clustering and marker analysis |
| v1.1 | `revision_1` → `main` (Pull Request #1) | 2026-12-21 | QC threshold tightened: `percent.mt < 15` → `percent.mt < 10` |
| v1.2 | `revision_2` → `main` (Pull Request #2) | 2026-12-21 | Clustering resolution 0.5 → 0.8; immune marker panel extended with CD4, CD8A, CD68, CD163 |

## Branch conventions

- `main`: keeps the stable, reproducible version only.
- Feature or revision branches (for example `revision_1`) are pushed separately and merged into `main` through a Pull Request.

## Notes

Large sequencing data and large Seurat objects are not uploaded to GitHub.

This repository is used to store code, documentation and small result files only.
