# code/01_per_sample/h5_to_mtx.R -- Cell Ranger 3 h5 file -> matrix folder for Seurat 2.3.4
#
#   Rscript code/01_per_sample/h5_to_mtx.R <file.h5> <output folder>
#
# Seurat 2.3.4 cannot read the Cell Ranger 3 h5 format. This writes the same content as a
# Cell Ranger 2 style folder (matrix.mtx, genes.tsv, barcodes.tsv), which is what the
# fetal notebook read originally (the Cell Ranger 3 folder, unzipped, with features.tsv
# renamed to genes.tsv). Needs the hdf5r and Matrix packages; no Seurat.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
library(Matrix)
h5 <- hdf5r::H5File$new(args[1], mode = "r")
m  <- h5[["matrix"]]
mat <- sparseMatrix(i = m[["indices"]][] + 1, p = m[["indptr"]][], x = as.numeric(m[["data"]][]),
                    dims = m[["shape"]][], giveCsparse = TRUE)
genes <- data.frame(id = m[["features/id"]][], name = m[["features/name"]][], stringsAsFactors = FALSE)
barcodes <- m[["barcodes"]][]
h5$close_all()
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
writeMM(mat, file.path(args[2], "matrix.mtx"))
write.table(genes, file.path(args[2], "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
writeLines(barcodes, file.path(args[2], "barcodes.tsv"))
cat("wrote", nrow(mat), "genes x", ncol(mat), "barcodes to", args[2], "\n")
