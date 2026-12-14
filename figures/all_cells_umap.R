# =============================================================================
# figures/all_cells_umap.R -- unsupervised clustering of all sequenced cells
#
#   Rscript figures/all_cells_umap.R fetal      # default
#   Rscript figures/all_cells_umap.R adult      # see the note on Fig S3B below
#
# Refactored from 19_05_14_anthony/figure.S1.sctransform.Rmd, as it was run
# (params: resDEG = "SCT_snn_res.0.25", regress.batch = FALSE, sc.transform = TRUE).
# Input : results/mk_inputs/rds/<sample>.rds of the two libraries of the pair
# Output: results/all_cells_<pair>/  (plots/, rds/, cluster markers as xlsx, SPRING files)
#
# NOTE on Fig S3B: the published adult panel was made from two adult libraries sequenced
# in May 2019 that are NOT part of GSE152574. The adult libraries in GEO, used for every
# megakaryocyte analysis of the paper, were sequenced in September 2019. With "adult" this
# script applies the same steps to the GEO adult libraries; the result is a different
# UMAP from the published panel.
#
# The original notebook also scored lung and pathway gene sets kept in lab reference
# files. Those scores are not part of the published figure and do not enter the
# clustering or the marker test, and are left out.
# =============================================================================
source("figures/_setup.R")
options(future.globals.maxSize = 40000 * 1024^2)

pair <- commandArgs(trailingOnly = TRUE)
pair <- if (length(pair) == 0) "fetal" else match.arg(pair[1], c("fetal", "adult"))
sample.names <- list(fetal = c("Fetal-Liver", "Fetal-Lung"), adult = c("ABM", "ALU"))[[pair]]
paths <- analysis_paths(paste0("all_cells_", pair))
inputs <- analysis_paths("mk_inputs")
resDEG <- "SCT_snn_res.0.25"

# ---- all QC-passing cells of the two libraries --------------------------------------
seu.list <- lapply(sample.names, function(s) readRDS(paste0(inputs$rds, s, ".rds")))
sc <- merge(seu.list[[1]], y = seu.list[-1], project = "sc")

sc[["percent.mito"]] <- PercentageFeatureSet(sc, pattern = "^mt-") # range 0 to 100
Idents(sc) <- "orig.ident"

# ---- normalisation, dimensionality reduction, clustering ----------------------------
sc <- SCTransform(sc, vars.to.regress="percent.mito", verbose = FALSE)
sc <- RunPCA(sc)
sc <- ProjectDim(sc, verbose = F)
ElbowPlot(sc)
ggsave(paste0(paths$plots, "elbow.pdf"))

sc <- FindNeighbors(sc, dims = 1:20)
sc <- FindClusters(sc, resolution = seq(0.20, 0.05, -0.05)) # reverse order, seurat_clusters takes last run's value
sc <- FindClusters(sc, resolution = seq(1.5, 0.25, -0.25)) # reverse order, seurat_clusters takes last run's value
sc <- RunUMAP(sc, dims = 1:20)

Idents(sc) <- "orig.ident"
DimPlot(sc, reduction = "umap") + theme_void() + labs(title ="UMAP")
ggsave(paste0(paths$plots, "rdim.orig.ident.pdf"), width = 5, height = 5)

# Panel: S3A | UMAP of all cells from E13 fetal liver and fetal lung, coloured by cluster
# Panel: S3B | UMAP of all cells from adult bone marrow and lung (published panel used libraries not in GEO)
Idents(sc) <- resDEG
DimPlot(sc, reduction = "umap") + theme_void() + labs(title ="UMAP")
ggsave(paste0(paths$plots, "rdim.cluster.pdf"), width = 5, height = 5)

saveRDS(sc, paste0(paths$rds, "sc.Rds"))

# ---- cell-cycle phase ---------------------------------------------------------------
s.genes <- firstup(cc.genes$s.genes)
g2m.genes <- firstup(cc.genes$g2m.genes)
sc <- CellCycleScoring(sc, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

grouping <- "SCT_snn_res.0.1"; p00 <- DimPlot(sc, group.by =  grouping, pt.size = 2) + theme_void() + labs(title = grouping)
grouping <- "SCT_snn_res.0.15"; p01 <- DimPlot(sc, group.by =  grouping, pt.size = 2) + theme_void() + labs(title = grouping)
grouping <- "SCT_snn_res.0.2"; p02 <-  DimPlot(sc, group.by =  grouping, pt.size = 2) + theme_void() + labs(title = grouping)
grouping <- "SCT_snn_res.0.25"; p1 <- DimPlot(sc, group.by =  grouping, pt.size = 2) + theme_void() + labs(title = grouping)
grouping <- "SCT_snn_res.0.5"; p2 <-  DimPlot(sc, group.by =  grouping, pt.size = 2) + theme_void() + labs(title = grouping)
grouping <- "SCT_snn_res.0.75"; p3 <- DimPlot(sc, group.by =  grouping, pt.size = 2) + theme_void() + labs(title = grouping)
CombinePlots(plots = list(p00, p01, p02, p1, p2, p3))
ggsave(paste0(paths$plots, "rdim.clust.pdf"), width = 10, height = 7)

# ---- markers of each cluster (MAST), used to name the clusters ----------------------
sc.markers.mas.res <- fmas(sc, resDEG, paste0(paths$base, resDEG, ".DEG.clusterMarkers.xlsx"))
saveRDS(sc.markers.mas.res, paste0(paths$rds, "sc.markers.mas.", resDEG, ".Rds"))

Idents(sc) <- resDEG
sc <- scale_rna_for_plots(sc, all_genes = TRUE)
g <- DoHeatmap(sc, features = sc.markers.mas.res[[2]]$gene) + scale_fill_gradientn(colors = c("blue", "white", "red"))
ggsave(paste0(paths$plots, "heatmap_DEG.pdf"), g, width = 9, height = 15)

saveRDS(sc, paste0(paths$rds, "sc.Rds"))

export_spring(sc, paths$base,
              groupings = c("orig.ident", "Phase", "SCT_snn_res.0.05", "SCT_snn_res.0.1", "SCT_snn_res.0.15", "SCT_snn_res.0.2","SCT_snn_res.0.25", "SCT_snn_res.0.5", "SCT_snn_res.0.75", "SCT_snn_res.1"))

save_session(paste0("all_cells_", pair))
