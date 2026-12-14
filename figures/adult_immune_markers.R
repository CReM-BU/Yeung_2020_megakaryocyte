# =============================================================================
# figures/adult_immune_markers.R -- immune markers in the adult MK clusters
#
#   Rscript figures/adult_immune_markers.R        (after figures/adult_mk.R)
#
# Refactored from 19_09_04_anthony/figure.NEW.analysis.Rmd (its final version, "v2":
# clusters ABM_3, ABM_4, ABM_15 and ALU_7).
# Input : results/adult_mk/rds/sc.Rds
# Output: results/adult_immune_markers/plots/
#
# The original notebook rebuilt the object with the same cells and the same steps as the
# adult MK analysis. The violins show log-normalised RNA expression, which does not
# depend on that rebuild, so this script reuses the object of figures/adult_mk.R.
# =============================================================================
source("figures/_setup.R")
paths <- analysis_paths("adult_immune_markers")

sc <- readRDS(paste0(analysis_paths("adult_mk")$rds, "sc.Rds"))
table(sc$orig.cluster)

cols <- scales::hue_pal()(4)
cols <- c("darkorange", cols[2:4])
names(cols) <- names(table(sc$orig.cluster))
cols

# Panel: 7A | Violin plots of Toll-like receptors, chemokines and Cd74 in the adult MK clusters
genes <- c("Tlr1","Tlr2","Tlr3","Tlr4","Tlr5","Tlr6","Tlr7","Tlr12","Ticam2","Ccl2","Ccl3","Ccl4","Ccl6","Ccl7","Ccl8","Ccl9","Ccl12","Ccl24","Cxcl1","Cxcl1","Cxcl2","Cxcl5","Cxcl10","Cxcl13","Cxcl16", "Cd74")
p <- VlnPlot(sc, cols = cols, features = genes, group.by = "orig.cluster", pt.size = 0, assay = "RNA") + plot_layout(ncol = 26)
p <- p & theme_void()  & RotatedAxis() + NoLegend() & theme(axis.title.x = element_blank(), axis.title.y = element_blank(), plot.margin = unit(c(0.1,0.1,0.4,1), "cm"))
ggsave(paste0(paths$plots, "Violin.immune.markers.by.orig.cluster.pdf"), p, width = 41.6, height = 3)

save_session("adult_immune_markers")
