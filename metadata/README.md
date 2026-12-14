# metadata/

Small tables the scripts need in addition to the GEO count matrices.

## `cell_annotations.tsv.gz`

One row per cell that passed the per-sample quality control, with the cluster it was
assigned in the per-sample analysis (`code/01_per_sample/`). The labels were taken from the
Seurat objects of the original analysis.

| Column | Content |
|---|---|
| `sample` | `ABM`, `ALU`, `Fetal-Liver` or `Fetal-Lung` |
| `barcode` | 10x cell barcode, without the `-1` suffix of the h5 file |
| `cluster_column` | the per-sample clustering the label comes from: `res.0.25` (fetal, Seurat 2), `RNA_snn_res.0.75` (ABM), `RNA_snn_res.0.5` (ALU) |
| `cluster` | cluster id at that resolution |
| `percent.mito` | mitochondrial fraction of the UMIs, as computed in the per-sample analysis |
| `mk_cluster` | megakaryocyte-lineage cluster used in the paper (`<sample>_<cluster>`), empty otherwise |
| `paper_label` | name of that cluster in the paper (FLiv-1, FLiv-2, FLu, ABM-1, ABM-2, ABM-3, ALu) |
| `in_combined` | whether the cell is part of the four-tissue object behind supplemental Fig S8 |

The table exists because the fetal libraries were clustered with Seurat 2.3.4, whose
clusters later Seurat versions do not reproduce. With it, every figure script selects
exactly the cells that were analysed for the paper.

## `popescu_fetal_liver_markers.tsv`

Top 20 marker genes of each of the 28 annotated cell types of the human fetal liver atlas
of Popescu et al., *Nature* 2019 (ArrayExpress E-MTAB-7407), used as signatures for
module scores when annotating clusters. Computed for this project from the atlas count
matrices and the authors' cell labels: Seurat `FindAllMarkers` (Wilcoxon test, positive
markers, `min.pct = 0.25`, `logfc.threshold = 0.25`) after SCTransform, keeping the 20
genes with the largest fold change per cell type at adjusted p < 0.05. Gene symbols are
human; the scripts convert them to mouse-style capitalisation (no orthologue mapping).
`signature_order` is the order in which the signatures are scored.

## `regev_lab_cell_cycle_genes.txt`

The 97 S-phase (first 43) and G2/M-phase cell-cycle genes of Tirosh et al., *Science* 2016,
as distributed with the Seurat 2 cell-cycle vignette. Read only by the Seurat 2 per-sample
notebook.
