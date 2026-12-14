Per-library quality control, clustering and cluster markers; defines the megakaryocyte-lineage clusters.

# code/01_per_sample

| File | Libraries | Seurat |
|---|---|---|
| `adult_seurat3.Rmd` | ABM, ALU | 3.1.x |
| `fetal_seurat2.Rmd` | Fetal-Liver, Fetal-Lung | 2.3.4 |
| `h5_to_mtx.R` | converts a GEO h5 file to the matrix folder Seurat 2 reads | |
| `run_per_sample.sh` | renders the notebooks with the parameters of the original runs | |

The two notebooks are the original per-sample notebooks, changed only in their paths and
input format. They differ on purpose, because the fetal and adult libraries were analysed
four months apart with different Seurat versions:

| | Fetal (May 2019) | Adult (September 2019) |
|---|---|---|
| Genes kept | detected in ≥ 5 barcodes | detected in ≥ 5 barcodes |
| Cells kept: genes detected | > 500 | > 800 |
| Cells kept: mitochondrial UMIs | < 10% | < 12% |
| Doublet cut (genes and UMIs) | below the (100 − n/1000)th percentile, n = barcodes | below the (100 − (n/2)/1000)th percentile |
| Normalisation | log-normalise, regress mitochondrial fraction | same |
| Variable genes | mean/dispersion cut-offs (Seurat 2) | 2000, vst (Seurat 3) |
| Clustering | Louvain, resolutions 0.25 to 1.5 | Louvain on 20 PCs, resolutions 0.25 to 1.5 |
| Resolution used for the MK clusters | 0.25 | 0.75 (bone marrow), 0.5 (lung) |

The clusters these notebooks produced for the paper are recorded in
`metadata/cell_annotations.tsv.gz`, which is what the rest of the repository uses. The
fetal notebook has not been re-run for this repository (it needs Seurat 2.3.4).
