# =============================================================================
# code/02_mk_subsets/build_mk_inputs.R -- megakaryocyte-lineage inputs of the figures
#
#   Rscript code/02_mk_subsets/build_mk_inputs.R
#
# Input : data/*.filtered_feature_bc_matrix.h5 (GEO GSE152574, see the README)
#         metadata/cell_annotations.tsv.gz     (QC-passing cells and per-sample clusters)
# Output: results/mk_inputs/rds/<sample>.rds   (one Seurat object per library)
#
# Each object holds the raw counts of the QC-passing cells of one library with its
# per-sample cluster labels, which is what the figure notebooks took from the per-sample
# analysis (code/01_per_sample/). Starting from the label table makes the cell selection
# independent of re-running that clustering, which for the fetal samples needs Seurat 2.3.4.
# =============================================================================
source("config.R")
source("R/functions.R")

paths <- analysis_paths("mk_inputs")
annotations <- read_annotations()

for (s in samples$sample) {
  sc <- load_sample(s, annotations)
  cat(s, ":", ncol(sc), "QC-passing cells,", nrow(sc), "genes\n")
  print(table(sc[[samples$cluster_column[samples$sample == s]]][[1]]))
  saveRDS(sc, paste0(paths$rds, s, ".rds"))
}

save_session("build_mk_inputs")
