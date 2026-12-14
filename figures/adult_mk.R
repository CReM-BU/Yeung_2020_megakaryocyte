# =============================================================================
# figures/adult_mk.R -- adult bone marrow and adult lung megakaryocytes
#
#   Rscript figures/adult_mk.R
#
# Refactored from 19_09_04_anthony/figure.2.analysis.Rmd.
# Input : results/mk_inputs/rds/ABM.rds, ALU.rds
# Output: results/adult_mk/  (plots/, rds/, DEG tables as xlsx)
#
# MK-lineage clusters, bone marrow at per-sample resolution 0.75 and lung at 0.5:
#   ABM_15 = ABM-1, ABM_3 = ABM-2, ABM_4 = ABM-3, ALU_7 = ALu
# =============================================================================
source("figures/_setup.R")
paths <- analysis_paths("adult_mk")
inputs <- analysis_paths("mk_inputs")

# ---- select the MK clusters of each library and merge ------------------------------
seu.list <- list()
for (s in names(mk_clusters$adult)) {
  x <- readRDS(paste0(inputs$rds, s, ".rds"))
  res <- samples$cluster_column[samples$sample == s]
  Idents(x) <- res
  x$orig.cluster <- paste0(s, "_", x[[res]][[1]])
  seu.list[[s]] <- subset(x, idents = mk_clusters$adult[[s]])
}
sc <- merge(seu.list[[1]], y = seu.list[-1], project = "sc")

# ---- normalisation, dimensionality reduction ----------------------------------------
sc <- SCTransform(sc, vars.to.regress="percent.mito") %>% RunPCA() %>% FindNeighbors(dims = 1:20) %>% RunUMAP(dims = 1:20) %>% FindClusters(resolution = seq(1.5, 0.25, -0.25))

# ---- fetal liver atlas signatures ---------------------------------------------------
msig <- popescu_signatures()
sc <- add_module_scores(sc, msig)

sc <- scale_rna_for_plots(sc)   # for violins and heat maps; SCT stays the default assay

# ---- differential expression (MAST, on the SCT assay) -------------------------------
# Markers of each MK cluster (supplemental Data 2).
resDEG <- "orig.cluster"
sc.markers.mas.res <- fmas(sc, resDEG, paste0(paths$base, resDEG, ".DEG.clusterMarkers.xlsx"))
saveRDS(sc.markers.mas.res, paste0(paths$rds, "sc.markers.mas.", resDEG, ".Rds"))

# Fetal liver atlas signature scores on the UMAP (used to annotate the clusters).
plots <- FeaturePlot(sc, features = names(msig), cols = c("#f0f0f0", brewer.pal(9,"OrRd")), pt.size = 2, combine=F)
plots <- lapply(X = plots, FUN = function(p) {
  blank <- element_blank()
  p + theme(axis.line.x = blank, axis.line.y = blank,
            axis.text.x = blank, axis.text.y = blank,
            axis.title.x = blank, axis.title.y = blank,
            axis.ticks.x = blank, axis.ticks.y = blank)})
g <- CombinePlots(plots = plots, legend = "bottom", ncol = 5)
ggsave(paste0(paths$plots, "UMAP.msig.png"), width = 30, height = 35, dpi = "print", g)

saveRDS(sc, paste0(paths$rds, "sc.Rds"))

# Pairwise comparisons between the adult MK clusters (p-values of panel 2D).
table(sc$orig.cluster)
Idents(sc) <- "orig.cluster"
pairs <- list(c("ABM_15", "ABM_3"), c("ABM_15", "ABM_4"), c("ABM_15", "ALU_7"),
              c("ABM_3", "ABM_4"), c("ABM_3", "ALU_7"), c("ABM_4", "ALU_7"))
mas.pair <- lapply(pairs, function(p)
  fmas_pair(sc, "orig.cluster", id1 = p[1], id2 = p[2],
            file_out = paste0(paths$base, "DEG.pairwise.orig.cluster.", p[1], ".vs.", p[2], ".xlsx")))
# The same tests restricted to the cytokine / growth-factor genes, without expression or
# fold-change filters. (The original files were named "onlyTF"; the genes are not
# transcription factors.)
genes <- c("Ppbp","Selenop","Tgfb1","Pdgfb","Vegfa","Igf1","Nrgn","Ppdpf","Hdgfl3","Ostf1","Ostm1","Igfbp4")
mas.pair.genes <- lapply(pairs, function(p)
  fmas_pair(sc, "orig.cluster", id1 = p[1], id2 = p[2], features = genes, min.pct = 0, logfc.threshold = 0,
            file_out = paste0(paths$base, "DEG.pairwise.selected.genes.orig.cluster.", p[1], ".vs.", p[2], ".xlsx")))

# Cluster colours of the published panels: ABM_15 (ABM-1) in dark orange.
cols <- scales::hue_pal()(4)
cols <- c("darkorange", cols[2:4])
names(cols) <- names(table(sc$orig.cluster))
cols

# Panel: 6 | Heat map of the top 20 differentially expressed genes per adult MK cluster
g <- DoHeatmap(sc, group.colors = cols, features = sc.markers.mas.res[[2]]$gene, group.by = "orig.cluster", assay = "RNA", raster = F) + scale_fill_gradientn(colors = c("blue", "white", "red"))
ggsave(paste0(paths$plots, "Heatmap.DEG.clusters.pdf"), g, width = 8, height = 10)

# Panel: 2C | UMAP of adult bone marrow and adult lung MK-lineage clusters
grouping <- "orig.cluster"; p1 <- DimPlot(sc, cols = cols, group.by =  grouping, label = F) + ggmin::theme_powerpoint()
ggsave(paste0(paths$plots, "UMAP.", grouping, ".pdf"), p1, width = 7, height = 6)

# Panel: 2D | Violin plots of key MK genes in the adult MK clusters
genes <- c("Fli1","Itga2b","Itgb3","Mpl","Vwf","Pf4","Gp1ba","Gp6","Gp9", "Tubb1", "Gp1bb","Gp5")
p <- VlnPlot(sc, cols = cols, features = genes, group.by = "orig.cluster", pt.size = 0, assay = "RNA") + plot_layout(ncol = 12)
p <- p & ggmin::theme_powerpoint()  & RotatedAxis() + NoLegend() & theme(axis.title.x = element_blank(), axis.title.y = element_blank(), plot.margin = unit(c(0.1,0.1,0.1,1), "cm"))
ggsave(paste0(paths$plots, "Violin.MK.genes.by.orig.cluster.pdf"), p, width = 20, height = 3)
p <- VlnPlot(sc, cols = cols, features = genes, group.by = "orig.cluster", pt.size = 0, assay = "RNA") + plot_layout(ncol = 12)
p <- p & theme_void()  & RotatedAxis() + NoLegend() & theme(axis.title.x = element_blank(), axis.title.y = element_blank(), plot.margin = unit(c(0.1,0.1,0.4,1), "cm"))
ggsave(paste0(paths$plots, "Violin.MK.genes.by.orig.cluster.alternative.pdf"), p, width = 18, height = 3)

save_session("adult_mk")
