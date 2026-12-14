# code/

Upstream processing shared by the figures, in the order it ran.

```
code/
  00_preprocessing/   # Cell Ranger demultiplexing and counting (provenance; output = the GEO h5 files)
  01_per_sample/      # per-library QC, clustering and markers (provenance; output = metadata/cell_annotations.tsv.gz)
  02_mk_subsets/      # GEO h5 files + cluster labels -> the Seurat objects the figure scripts read
```

Only `02_mk_subsets/` has to be run to reproduce the figures. Scripts that make
manuscript panels are in `figures/`.
