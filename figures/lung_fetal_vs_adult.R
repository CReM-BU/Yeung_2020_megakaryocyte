# =============================================================================
# figures/lung_fetal_vs_adult.R -- four tissues combined; fetal lung vs adult lung MKs
#
#   Rscript figures/lung_fetal_vs_adult.R
#
# Refactored from 19_09_04_anthony/10x.combined.July2020.Rmd, as it was run
# (params: resDEG = "SCT_snn_res.0.2", cell.source = "mouse", harmonize = FALSE).
# Input : results/mk_inputs/rds/*.rds (all four libraries)
# Output: results/lung_fetal_vs_adult/  (plots/, rds/, DEG tables as xlsx, SPRING files)
#
# The four libraries are merged and normalised together with SCTransform. No batch
# correction is applied: the notebook had a Harmony option, which was switched off.
# =============================================================================
source("figures/_setup.R")
options(future.globals.maxSize = 40000 * 1024^2)
library(MAST)
paths <- analysis_paths("lung_fetal_vs_adult")
inputs <- analysis_paths("mk_inputs")
resDEG <- "SCT_snn_res.0.2"

# ---- select clusters of each library and merge (see combined_clusters in config.R) ---
seu.list <- list()
for (s in names(combined_clusters)) {
  x <- readRDS(paste0(inputs$rds, s, ".rds"))
  res <- samples$cluster_column[samples$sample == s]
  Idents(x) <- res
  if (!is.null(combined_clusters[[s]])) x <- subset(x, idents = combined_clusters[[s]])
  x$old.cluster <- paste0(s, x[[res]][[1]])
  seu.list[[s]] <- x
}
sc <- merge(seu.list[[1]], y = seu.list[-1], project = "sc")
table(sc$orig.ident)

sc[["percent.mito"]] <- PercentageFeatureSet(sc, pattern = "^mt-")   # here a percentage (0-100)

Idents(sc) <- "orig.ident"
p <- VlnPlot(sc, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), pt.size = 0.1)
p <- p & ggmin::theme_powerpoint() & theme(axis.title.x = element_blank()) & NoLegend() & RotatedAxis()
ggsave(paste0(paths$plots, "Vln.qc.after.pdf"), p)

meg.shifted.hspc <- c("Cd34","Vwf","Itga2b")
meg.erythoid.prog <- c("Cd34","Cd38","Kit")
meg.blast <- c("Itgb3","Cd9","Mill2","Slamf1","Fli1","Flii")
meg.mature <- c("Gp1ba","Vwf","Pf4","Gp6", "Gp9")
canonical.blood.markers <- c("Cd34","Kit","Ly6a","Cd4","Cd8a","Cd19","Cd14","Cd33","Enpp3","Fcgr3","Fcgr4","Mme","Itgax","Il3ra","Ncam1")
interesting_genes <- unique(c(meg.shifted.hspc, meg.erythoid.prog, meg.blast, meg.mature, canonical.blood.markers))
interesting_genes <- interesting_genes[interesting_genes %in% rownames(sc)]

# ---- normalisation, dimensionality reduction, clustering ----------------------------
sc <- SCTransform(sc, vars.to.regress="percent.mito", verbose = FALSE) %>% RunPCA(verbose = FALSE)
ElbowPlot(sc, 50)
ggsave(paste0(paths$plots, "elbow.pdf"))

sc <- FindNeighbors(sc, dims = 1:30)
sc <- FindClusters(sc, resolution = seq(0.20, 0.05, -0.05)) # reverse order, seurat_clusters takes last run's value
sc <- FindClusters(sc, resolution = seq(1.5, 0.25, -0.25)) # reverse order, seurat_clusters takes last run's value
sc <- RunUMAP(sc, dims = 1:30)

g <- DimPlot(sc, group.by = "orig.ident") + ggmin::theme_powerpoint()
ggsave(paste0(paths$plots, "UMAP.color.by.orig.ident.pdf"), g, width = 8, height = 7)
g <- DimPlot(sc, group.by = "old.cluster") + ggmin::theme_powerpoint()
ggsave(paste0(paths$plots, "UMAP.color.by.old.cluster.pdf"), g, width = 8, height = 7)

# ---- cell-cycle phase ---------------------------------------------------------------
s.genes <- firstup(cc.genes.updated.2019$s.genes)
g2m.genes <- firstup(cc.genes.updated.2019$g2m.genes)
sc <- CellCycleScoring(sc, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# ---- molecular signatures: MK stages + fetal liver atlas ----------------------------
msig <- list(meg.shifted.hspc, meg.erythoid.prog, meg.blast, meg.mature)
names(msig) <- c("meg.shifted.hspc", "meg.erythoid.prog", "meg.blast", "meg.mature")
msig <- c(msig, popescu_signatures())
names(msig) <- sub("\\+", "pos", names(msig))
names(msig) <- sub("-", "neg", names(msig))
names(msig) <- make.names(names(msig))
msig <- lapply(msig, firstup)
# search = T looks up synonyms of unmatched symbols in the HGNC web service, so this
# call needs internet access (as in the original run).
sc <- add_module_scores(sc, msig, search = T)

grouping <- "SCT_snn_res.0.1";  p1 <- DimPlot(sc, group.by = grouping, label = T) + labs(title = grouping)
grouping <- "SCT_snn_res.0.15"; p2 <- DimPlot(sc, group.by = grouping, label = T) + labs(title = grouping)
grouping <- "SCT_snn_res.0.2";  p3 <- DimPlot(sc, group.by = grouping, label = T) + labs(title = grouping)
grouping <- "SCT_snn_res.0.25"; p4 <- DimPlot(sc, group.by = grouping, label = T) + labs(title = grouping)
grouping <- "SCT_snn_res.0.5";  p5 <- DimPlot(sc, group.by = grouping, label = T) + labs(title = grouping)
grouping <- "SCT_snn_res.0.75"; p6 <- DimPlot(sc, group.by = grouping, label = T) + labs(title = grouping)
p <- p1 + p2 + p3 + p4 + p5 + p6
p <- p & ggmin::theme_powerpoint() & NoAxes() & NoLegend()
ggsave(paste0(paths$plots, "UMAP.clust.pdf"), p, width = 10, height = 7)

interesting_feats <- c("nFeature_RNA", "nCount_RNA", "percent.mito",  names(msig), interesting_genes)
p <- FeaturePlot(sc, features = interesting_feats, cols = c("#f0f0f0", brewer.pal(9,"OrRd")) )
p <- p & ggmin::theme_powerpoint() & NoAxes() & NoLegend()
ggsave(paste0(paths$plots, "UMAP.preselected.feats.pdf"), p, width = 10, height = 40)

# ---- markers of the clusters of the combined object (MAST) --------------------------
sc.markers.mas.res <- fmas(sc, resDEG, paste0(paths$base, "DEG.", resDEG, ".xlsx"))
saveRDS(sc.markers.mas.res, paste0(paths$rds, "sc.markers.mas.", resDEG, ".Rds"))

Idents(sc) <- resDEG
sc <- scale_rna_for_plots(sc, all_genes = TRUE)
saveRDS(sc, paste0(paths$rds, "sc.Rds"))

export_spring(sc, paths$base,
              groupings = c("orig.ident", "old.cluster", "Phase", grep("^SCT", colnames(sc[[]]), value = T)),
              color.tracks = names(msig))

# ---- fetal lung MKs versus adult lung MKs -------------------------------------------
# MK = adult lung cluster 7 (ALU7, "ALu") and fetal lung cluster 1 (Fetal-Lung1, "FLu").
table(sc$orig.ident, sc$old.cluster)
sc$age <- plyr::mapvalues(sc$orig.ident, c("ABM","ALU","Fetal-Liver","Fetal-Lung"), c(rep("adult", 2), rep("fetal",2)))
sc$celltype <- plyr::mapvalues(sc$old.cluster,
  c("ABM15","ABM3","ABM4","ALU3","ALU7","Fetal-Liver0","Fetal-Liver1","Fetal-Liver2","Fetal-Liver3","Fetal-Lung0","Fetal-Lung1"),
  c(rep("other", 4), "MK", rep("other",5), "MK"))
table(sc$celltype, sc$old.cluster)

# Genes marking MKs in both the adult and the fetal cells (Wilcoxon, combined p-values).
Idents(sc) <- "celltype"
mark.conserved <- FindConservedMarkers(sc, ident.1 = "MK", grouping.var = "age", assay = "SCT")
openxlsx::write.xlsx(mark.conserved, paste0(paths$base, "DEG.conserved.markers.xlsx"), zoom = 100, asTable = TRUE, tableStyle = "none", rowNames = T)
top20conserved <- mark.conserved %>% rownames_to_column("row.names") %>% head(20) %>% pull(row.names)

# Adult lung MKs versus fetal lung MKs (MAST); the 10 most up- and down-regulated genes.
Idents(sc) <- "old.cluster"
mas.pair1 <- fmas_pair(sc, "old.cluster", id1 = "ALU7", id2 = "Fetal-Lung1", top_n = 10,
                       file_out = paste0(paths$base, "DEG.pairwise.ALU7_vs_Fetal-Lung1.old.cluster.xlsx"))
top20MKfetalvsadult <- mas.pair1[[2]]$gene

Idents(sc) <- "old.cluster"
scs <- subset(sc, idents = c("Fetal-Lung1", "ALU7"))
saveRDS(scs, paste0(paths$rds, "scs.Rds"))

# Panel: S8 | Heat map of MK genes, conserved MK markers and fetal-vs-adult lung MK genes
feats <- c("Fli1", "Itga2b", "Pf4", "Tubb1", "Gp1ba", top20conserved, top20MKfetalvsadult)
cols <- c("#C77CFF", "#619CFF")
names(cols) <- c("ALU7","Fetal-Lung1")
DefaultAssay(scs) <- "RNA"
g <- DoHeatmap(scs, features = feats, group.by = "old.cluster", group.colors = cols, raster = F) + scale_fill_gradientn(colors = c("blue", "white", "red"))
ggsave(paste0(paths$plots, "Hm.selection.conserved.DEG.pdf"), g, width = 10, height = 7)

save_session("lung_fetal_vs_adult")
