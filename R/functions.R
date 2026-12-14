# R/functions.R -- helpers shared by the figure scripts (Seurat 3.1.x API).
#
# Each function is a block that was repeated in the original notebooks, lifted without
# changing its arguments. Where the notebooks differed, the difference is an argument.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

# Output folders of one analysis: results/<name>/{plots,rds}.
analysis_paths <- function(name, root = results_dir) {
  p <- list(base  = file.path(root, name, ""),
            plots = file.path(root, name, "plots", ""),
            rds   = file.path(root, name, "rds", ""))
  for (d in p) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  p
}

read_annotations <- function(file = annotation_file) {
  read.delim(file, stringsAsFactors = FALSE, colClasses = c(cluster = "character"))
}

# One GEO library as the figure notebooks received it from the per-sample analysis:
# raw counts of the QC-passing cells, genes detected in at least 5 barcodes, the
# mitochondrial fraction, and the per-sample cluster label.
#   min.cells = 5 and percent.mito (a fraction of the UMIs, computed on the gene-filtered
#   matrix before cell filtering) are the per-sample notebooks' own steps.
#   The QC-passing barcodes and their clusters come from metadata/cell_annotations.tsv.gz.
load_sample <- function(sample, annotations = read_annotations()) {
  info <- samples[samples$sample == sample, ]
  counts <- Read10X_h5(file.path(data_dir, info$h5))
  colnames(counts) <- sub("-1$", "", colnames(counts))   # barcodes are stored without the suffix
  sc <- CreateSeuratObject(counts = counts, min.cells = 5, min.features = 0, project = sample)
  mito.features <- grep(pattern = "^mt-", rownames(sc), value = TRUE)
  sc[["percent.mito"]] <- Matrix::colSums(GetAssayData(sc, slot = "counts")[mito.features, ]) /
    Matrix::colSums(GetAssayData(sc, slot = "counts"))
  ann <- annotations[annotations$sample == sample, ]
  if (!all(ann$barcode %in% colnames(sc)))
    stop("Barcodes of ", sample, " in the annotation table are missing from ", info$h5)
  sc <- sc[, colnames(sc)[colnames(sc) %in% ann$barcode]]   # QC-passing cells, matrix order
  sc$orig.ident <- sample
  sc[[info$cluster_column]] <- setNames(ann$cluster[match(colnames(sc), ann$barcode)], colnames(sc))
  sc
}

# Convert human symbols (upper case) to mouse-style case. This is a case conversion,
# not an orthologue mapping.
firstup <- function(x) {
  x <- tolower(x)
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}

# Signatures from the Popescu et al. fetal liver atlas: top 20 markers per cell type.
# The list is in the order of the `signature_order` column (the order of the cell types
# in the original marker table), because AddModuleScore draws its control genes
# signature by signature.
popescu_signatures <- function(file = popescu_file) {
  top <- read.delim(file, stringsAsFactors = FALSE, strip.white = FALSE, quote = "")
  top <- top[order(top$signature_order), ]
  top$gene <- firstup(top$gene)
  split(top$gene, factor(top$cluster, levels = unique(top$cluster)))
}

# Module scores (Tirosh et al. 2016), stored under the signature names.
# AddModuleScore() names its columns <name><index>; Seurat 3.1.4 also makes those names
# syntactic ("Kupffer Cell1" becomes "Kupffer.Cell1"), which 3.1.0 did not. The score
# columns are therefore taken by position (the last ones added) and renamed.
add_module_scores <- function(sc, msig, ...) {
  n0 <- ncol(sc[[]])
  sc <- AddModuleScore(sc, features = msig, name = names(msig), ...)
  added <- colnames(sc[[]])[(n0 + 1):(n0 + length(msig))]
  sc <- AddMetaData(sc, sc[[added]], col.name = names(msig))
  for (i in added) {
    sc[[i]] <- NULL
  }
  sc
}

# Markers of every cluster with MAST, plus the top 20 per cluster (adjusted p < 0.05).
fmas <- function(sc, res, file_out) {
  Idents(sc) <- res
  seurat.markers <- FindAllMarkers(sc, test.use = "MAST", only.pos = TRUE, min.pct = 0.25,
                                   logfc.threshold = 0.25, verbose = F)
  seurat.markers.summary <- as.data.frame(seurat.markers %>% group_by(cluster) %>%
    dplyr::filter(p_val_adj < 0.05) %>% top_n(20, abs(avg_logFC)))
  openxlsx::write.xlsx(seurat.markers, file_out, zoom = 100, asTable = TRUE, tableStyle = "none", rowNames = F)
  return(list(all = seurat.markers, top = seurat.markers.summary))
}

# Pairwise MAST test between two clusters, plus the `top_n` most up- and down-regulated
# genes (adjusted p < 0.05).
#   features = NULL: all genes passing min.pct / logfc.threshold (0.10 / 0.25 in the paper).
#   features = a gene list with min.pct = 0 and logfc.threshold = 0: statistics for a
#   fixed set of genes (used for the cytokine / growth-factor violins).
fmas_pair <- function(sc, res, id1, id2, file_out, features = NULL, min.pct = 0.10,
                      logfc.threshold = 0.25, top_n = 20) {
  seurat.markers <- FindMarkers(sc, features = features, test.use = "MAST", only.pos = FALSE,
                                min.pct = min.pct, logfc.threshold = logfc.threshold, verbose = F,
                                group.by = res, ident.1 = id1, ident.2 = id2, subset.ident = NULL)
  seurat.markers.summary <- as.data.frame(seurat.markers) %>% rownames_to_column('gene') %>%
    dplyr::filter(p_val_adj < 0.05) %>% dplyr::arrange(desc(avg_logFC)) %>%
    dplyr::filter(row_number() %in% 1:top_n | row_number() %in% (n() - (top_n - 1)):n())
  openxlsx::write.xlsx(seurat.markers, file_out, zoom = 100, asTable = TRUE, tableStyle = "none", rowNames = T)
  return(list(all = seurat.markers, top = seurat.markers.summary))
}

# Log-normalised, scaled RNA assay for violins and heat maps; SCT stays the default assay.
#   all_genes = FALSE: ScaleData() default features (MK figure notebooks).
#   all_genes = TRUE : ScaleData(features = rownames(sc)) (combined and whole-sample notebooks).
scale_rna_for_plots <- function(sc, all_genes = FALSE) {
  DefaultAssay(sc) <- "RNA"
  if (all_genes) {
    sc <- NormalizeData(sc)
    sc <- ScaleData(sc, features = rownames(sc), vars.to.regress = "percent.mito", verbose = F)
  } else {
    sc <- NormalizeData(sc) %>% ScaleData(vars.to.regress = "percent.mito")
  }
  DefaultAssay(sc) <- "SCT"
  sc
}

# Violin panels without axes ("alternative" layout of the original notebooks).
bare_violins <- function(sc, genes, group.by = "orig.cluster", ncol = length(genes)) {
  plots <- VlnPlot(sc, features = genes, group.by = group.by, pt.size = 0, assay = "RNA", combine = F)
  plots <- lapply(X = plots, FUN = function(p) {
    blank <- element_blank()
    p + theme(axis.line.x = blank, axis.line.y = blank,
              axis.text.x = blank, axis.text.y = blank,
              axis.title.x = blank, axis.title.y = blank,
              axis.ticks.x = blank, axis.ticks.y = blank)})
  CombinePlots(plots = plots, legend = "bottom", ncol = ncol)
}

# Files for the SPRING viewer (https://kleintools.hms.harvard.edu/tools/spring.html).
export_spring <- function(sc, dir, groupings, color.tracks = NULL) {
  export.data <- GetAssayData(sc, slot = "counts")  # for SCT, counts are corrected for depth
  write.table(as.matrix(export.data), gzfile(paste0(dir, "spring.data.tsv.gz")), sep = "\t", quote = F, col.names = T, row.names = T)
  write.table(rownames(sc), paste0(dir, "spring.genes.tsv"), sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(t(sc[[groupings]]), paste0(dir, "spring.groupings.csv"), sep = ",", quote = F, col.names = F, row.names = T)
  if (!is.null(color.tracks))
    write.table(t(sc[[color.tracks]]), paste0(dir, "spring.custom.color.tracks.csv"), sep = ",", quote = F, col.names = F, row.names = T)
}

# Record the R and package versions a script ran with: env/sessionInfo_<name>.txt.
save_session <- function(name, dir = "env") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(dir, paste0("sessionInfo_", name, ".txt"))
  info <- utils::capture.output(utils::sessionInfo())
  info <- sub("^(BLAS|LAPACK|BLAS/LAPACK): .*/", "\\1: ", info)   # drop the local library path
  writeLines(info, path)
  message("Saved package versions to ", path)
  invisible(path)
}
