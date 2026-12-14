# config.R -- paths, samples and megakaryocyte (MK) cluster selections.
#
# Every script sources this file and is run from the repository root:
#   Rscript figures/fetal_mk.R

data_dir    <- "data"       # folder with the four GEO h5 files (GSE152574; not tracked by git)
results_dir <- "results"    # everything the scripts write (not tracked by git)
n_workers   <- as.integer(Sys.getenv("NSLOTS", "8"))   # future workers: 8 in the original runs; NSLOTS on an SGE cluster

# The four libraries of GSE152574. `cluster_column` is the per-sample clustering used to
# pick the MK-lineage clusters: Louvain resolution 0.25 for the fetal samples (Seurat 2
# naming) and 0.75 / 0.5 for adult bone marrow / lung (Seurat 3 naming).
samples <- data.frame(
  sample         = c("ABM", "ALU", "Fetal-Liver", "Fetal-Lung"),
  tissue         = c("Week 10 adult bone marrow", "Week 10 adult lung",
                     "E13 fetal liver", "E13 fetal lung"),
  gsm            = c("GSM4618377", "GSM4618378", "GSM4618379", "GSM4618380"),
  h5             = c("GSM4618377_GM_AY_ABM.filtered_feature_bc_matrix.h5",
                     "GSM4618378_GM_AY_ALU.filtered_feature_bc_matrix.h5",
                     "GSM4618379_GM_AY_Fetal-Liver.filtered_feature_bc_matrix.h5",
                     "GSM4618380_GM_AY_Fetal-Lung.filtered_feature_bc_matrix.h5"),
  cluster_column = c("RNA_snn_res.0.75", "RNA_snn_res.0.5", "res.0.25", "res.0.25"),
  stringsAsFactors = FALSE
)

# Per-sample cluster labels of every QC-passing cell (see metadata/README.md).
annotation_file <- "metadata/cell_annotations.tsv.gz"
# Top markers of the human fetal liver atlas cell types (Popescu et al. 2019), used as
# module-score signatures.
popescu_file    <- "metadata/popescu_fetal_liver_markers.tsv"

# MK-lineage clusters analysed in the paper (per-sample cluster ids).
mk_clusters <- list(
  fetal = list(`Fetal-Liver` = c("0", "1"), `Fetal-Lung` = c("1")),
  adult = list(ABM = c("3", "4", "15"), ALU = c("7"))
)

# Clusters merged for the fetal-lung versus adult-lung MK comparison (suppl. Fig S8).
# NULL = every QC-passing cell of the sample. The notebook asked for fetal liver clusters
# 0, 1 and 5, but cluster 5 does not exist at resolution 0.25 and the object that was
# saved and used holds all fetal liver cells, so that is what is reproduced here.
combined_clusters <- list(ABM = c("3", "4", "15"), ALU = c("3", "7"),
                          `Fetal-Liver` = NULL, `Fetal-Lung` = c("0", "1"))

# Cluster names: analysis label -> name used in the paper.
paper_labels <- c(`Fetal-Liver_0` = "FLiv-1", `Fetal-Liver_1` = "FLiv-2", `Fetal-Lung_1` = "FLu",
                  ABM_15 = "ABM-1", ABM_3 = "ABM-2", ABM_4 = "ABM-3", ALU_7 = "ALu")
