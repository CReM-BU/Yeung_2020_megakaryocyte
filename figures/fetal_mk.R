# =============================================================================
# figures/fetal_mk.R -- fetal liver and fetal lung megakaryocytes
#
#   Rscript figures/fetal_mk.R
#
# Refactored from 19_05_14_anthony/figure.1.analysis.Rmd.
# Input : results/mk_inputs/rds/Fetal-Liver.rds, Fetal-Lung.rds
# Output: results/fetal_mk/  (plots/, rds/, DEG tables as xlsx)
#
# MK-lineage clusters at per-sample resolution 0.25:
#   Fetal-Liver_0 = FLiv-1, Fetal-Liver_1 = FLiv-2, Fetal-Lung_1 = FLu
# =============================================================================
source("figures/_setup.R")
paths <- analysis_paths("fetal_mk")
inputs <- analysis_paths("mk_inputs")

# ---- select the MK clusters of each library and merge ------------------------------
seu.list <- list()
for (s in names(mk_clusters$fetal)) {
  x <- readRDS(paste0(inputs$rds, s, ".rds"))
  Idents(x) <- "res.0.25"
  x$orig.cluster <- paste0(s, "_", x$res.0.25)
  seu.list[[s]] <- subset(x, idents = mk_clusters$fetal[[s]])
}
sc <- merge(seu.list[[1]], y = seu.list[-1], project = "sc")

# ---- normalisation, dimensionality reduction ----------------------------------------
# FindClusters() runs at its default resolution here; the paper uses the per-sample
# labels (orig.cluster), not this clustering.
sc <- SCTransform(sc, vars.to.regress="percent.mito") %>% RunPCA() %>% FindNeighbors(dims = 1:20) %>% RunUMAP(dims = 1:20) %>% FindClusters()

# ---- fetal liver atlas signatures ---------------------------------------------------
msig <- popescu_signatures()
sc <- add_module_scores(sc, msig)

sc <- scale_rna_for_plots(sc)   # for violins and heat maps; SCT stays the default assay

# ---- differential expression (MAST, on the SCT assay) -------------------------------
# Markers of each MK cluster (supplemental Data 1).
resDEG <- "orig.cluster"
sc.markers.mas.res <- fmas(sc, resDEG, paste0(paths$base, resDEG, ".DEG.clusterMarkers.xlsx"))
saveRDS(sc.markers.mas.res, paste0(paths$rds, "sc.markers.mas.", resDEG, ".Rds"))

# Panel: 2A | UMAP of fetal liver and fetal lung MK-lineage clusters
grouping <- "orig.cluster"; p1 <- DimPlot(sc, group.by =  grouping, pt.size = 0.5, label = F) + theme_void() + labs(title = grouping)
ggsave(paste0(paths$plots, "UMAP.", grouping, ".pdf"), width = 12, height = 10, p1)
ggsave(paste0(paths$plots, "UMAP.", grouping, ".png"), width = 12, height = 10, dpi = "print", p1)

# Panel: 2B | Violin plots of key MK genes in the fetal MK clusters
genes <- c("Fli1","Itga2b","Itgb3","Mpl","Vwf","Pf4","Gp1ba","Gp6","Gp9", "Tubb1", "Gp1bb","Gp5")
g <- VlnPlot(sc, features = genes, group.by = "orig.cluster", pt.size = 0.1, assay = "RNA", combine = T) + NoLegend()
ggsave(paste0(paths$plots, "Violin.MK.genes.by.orig.cluster.pdf"), width = 10, height = 10, g)
g <- bare_violins(sc, genes, ncol = 12)
ggsave(paste0(paths$plots, "Violin.MK.genes.by.orig.cluster.alternative.pdf"), width = 9, height = 2.5, g)

# Panel: 3C | Violin plots of cytokines and growth factors in the fetal MK clusters
genes <- c("Ppbp","Selenop","Tgfb1","Pdgfb","Vegfa","Igf1","Nrgn","Ppdpf","Il5","Hdgfl3","Ostf1","Ostm1","Igfbp4","Ccn2")
g <- VlnPlot(sc, features = genes, group.by = "orig.cluster", pt.size = 0.1, assay = "RNA", combine = T) + NoLegend()
ggsave(paste0(paths$plots, "Violin.growth.factors.by.orig.cluster.pdf"), width = 13, height = 15, g)
g <- bare_violins(sc, genes, ncol = 14)
ggsave(paste0(paths$plots, "Violin.growth.factors.by.orig.cluster.alternative.pdf"), width = 11, height = 2.5, g)
table(sc$orig.cluster)

# Pairwise comparisons between the fetal MK clusters (p-values of panels 2B and 3C).
Idents(sc) <- "orig.cluster"
pairs <- list(c("Fetal-Lung_1", "Fetal-Liver_0", "FLung1vsFLiver0"),
              c("Fetal-Lung_1", "Fetal-Liver_1", "FLung1vsFLiver1"),
              c("Fetal-Liver_1", "Fetal-Liver_0", "FLiver1vsFLiver0"))
mas.pair <- lapply(pairs, function(p)
  fmas_pair(sc, "orig.cluster", id1 = p[1], id2 = p[2],
            file_out = paste0(paths$base, "DEG.pairwise.", p[3], ".orig.cluster.", p[1], ".", p[2], ".xlsx")))
# The same tests restricted to the cytokine / growth-factor genes, without expression or
# fold-change filters. (The original files were named "onlyTF"; the genes are not
# transcription factors.)
genes <- c("Ppbp","Selenop","Tgfb1","Pdgfb","Vegfa","Igf1","Nrgn","Ppdpf","Hdgfl3","Ostf1","Ostm1","Igfbp4")
mas.pair.genes <- lapply(pairs, function(p)
  fmas_pair(sc, "orig.cluster", id1 = p[1], id2 = p[2], features = genes, min.pct = 0, logfc.threshold = 0,
            file_out = paste0(paths$base, "DEG.pairwise.selected.genes.", p[3], ".orig.cluster.", p[1], ".", p[2], ".xlsx")))

# Panel: 5 | Heat map of the top 20 differentially expressed genes per fetal MK cluster
g <- DoHeatmap(sc, features = sc.markers.mas.res[[2]]$gene, group.by = "orig.cluster", assay = "RNA", raster = F) + scale_fill_gradientn(colors = c("blue", "white", "red"))
ggsave(paste0(paths$plots, "Heatmap.DEG.clusters.pdf"), width = 8, height = 10, g)

# Fetal liver atlas signature scores on the UMAP (used to annotate the clusters).
plots <- FeaturePlot(sc, features = names(msig), cols = c("#f0f0f0", brewer.pal(9,"OrRd")), pt.size = 1, combine=F)
plots <- lapply(X = plots, FUN = function(p) {
  blank <- element_blank()
  p + theme(axis.line.x = blank, axis.line.y = blank,
            axis.text.x = blank, axis.text.y = blank,
            axis.title.x = blank, axis.title.y = blank,
            axis.ticks.x = blank, axis.ticks.y = blank)})
g <- CombinePlots(plots = plots, legend = "bottom", ncol = 5)
ggsave(paste0(paths$plots, "UMAP.msig.png"), width = 30, height = 35, dpi = "print", g)

grouping <- "seurat_clusters"; p1 <- DimPlot(sc, group.by =  grouping, pt.size = 0.5, label = FALSE) + theme_void() + labs(title = grouping)
ggsave(paste0(paths$plots, "UMAP.", grouping, ".pdf"), width = 11, height = 10, p1)

saveRDS(sc, paste0(paths$rds, "sc.Rds"))

save_session("fetal_mk")
