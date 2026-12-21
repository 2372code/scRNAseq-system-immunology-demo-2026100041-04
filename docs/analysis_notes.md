# Analysis notes

## Project

scRNAseq-system-immunology-advanced-2026100041

## Author

- Name: 杨佳欣
- Student ID: 2026100041
- Course assignment: 作业_04

## Research field

Medical omics and systems immunology

## Data type

Single-cell RNA-seq (10X Genomics)

## Main software

- R
- Seurat
- dplyr
- ggplot2
- patchwork

## Input data

The input data should be stored locally in:

```text
data/raw/filtered_feature_bc_matrix/
```

The folder is ignored by Git and only exists on the analysis machine or the lab server.

## QC parameters

```text
min.cells = 3
min.features = 200
nFeature_RNA > 200
nFeature_RNA < 6000
percent.mt < 10
```

## Dimensional reduction and clustering parameters

```text
Variable genes = 3000
PCA dimensions = 1:30 (npcs = 50)
Resolution = 0.8
UMAP dimensions = 1:30
```

## Marker gene analysis

```text
only.pos = TRUE
min.pct = 0.25
logfc.threshold = 0.25
```

## Marker summary

```text
Top markers per cluster (table) = 5
Top markers per cluster (heatmap) = 3
```

## Reproducibility

```text
set.seed(2026100041) is set in every script.
R session information is written to docs/session_info_01.txt and docs/session_info_02.txt.
All thresholds are declared in the parameter block at the top of each script.
```

## Version log

| Version | Date | Change |
| --- | --- | --- |
| v1.0 | 2026-12-21 | Initial workflow: object creation, QC, clustering, marker analysis |
| v1.1 | 2026-12-21 | QC threshold tightened: `percent.mt < 15` → `percent.mt < 10` (PR #1) |
| v1.2 | 2026-12-21 | Clustering resolution 0.5 → 0.8; immune marker panel extended with CD4, CD8A, CD68, CD163 (PR #2) |

## Notes

These parameters should be adjusted according to species, tissue source, sequencing depth and biological question.

For human data, mitochondrial genes usually start with MT-.

For mouse data, mitochondrial genes usually start with mt-.
