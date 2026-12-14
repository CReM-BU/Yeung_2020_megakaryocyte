#!/bin/bash
# code/01_per_sample/run_per_sample.sh -- per-sample QC, clustering and markers.
# Run from the repository root, with the four GEO h5 files in data/.
#
#   bash code/01_per_sample/run_per_sample.sh adult    # Seurat 3 environment
#   bash code/01_per_sample/run_per_sample.sh fetal    # Seurat 2.3.4 environment
#
# The parameters are those of the original runs. Output: results/per_sample/<sample>/
# (rds/sc.Rds with the cluster labels, keep.cells.Rds, marker tables, plots, SPRING files)
# and an html report per sample.
#
# The figure scripts do not need this step: they take the QC-passing cells and their
# cluster labels from metadata/cell_annotations.tsv.gz.
set -euo pipefail
out=results/per_sample
mkdir -p "$out"

render () {   # render <notebook> <sample> <R list of params>
  Rscript -e "rmarkdown::render(input = 'code/01_per_sample/$1', knit_root_dir = getwd(), \
    output_file = '$2.html', output_dir = '$out', params = list($3, out_dir = '$out'))"
}

case "${1:-}" in
  adult)
    render adult_seurat3.Rmd ABM "prefix = 'ABM', resDEG = 'RNA_snn_res.0.25', percent.mito = 0.12, h5 = 'data/GSM4618377_GM_AY_ABM.filtered_feature_bc_matrix.h5'"
    render adult_seurat3.Rmd ALU "prefix = 'ALU', resDEG = 'RNA_snn_res.0.25', percent.mito = 0.12, h5 = 'data/GSM4618378_GM_AY_ALU.filtered_feature_bc_matrix.h5'"
    ;;
  fetal)
    Rscript code/01_per_sample/h5_to_mtx.R data/GSM4618379_GM_AY_Fetal-Liver.filtered_feature_bc_matrix.h5 "$out/mtx/Fetal-Liver"
    Rscript code/01_per_sample/h5_to_mtx.R data/GSM4618380_GM_AY_Fetal-Lung.filtered_feature_bc_matrix.h5  "$out/mtx/Fetal-Lung"
    render fetal_seurat2.Rmd Fetal-Liver "prefix = 'Fetal-Liver', resDEG = 'res.0.5', percent.mito = 0.10, matrix_dir = '$out/mtx/Fetal-Liver', cc_genes = 'metadata/regev_lab_cell_cycle_genes.txt'"
    render fetal_seurat2.Rmd Fetal-Lung  "prefix = 'Fetal-Lung', resDEG = 'res.0.5', percent.mito = 0.10, matrix_dir = '$out/mtx/Fetal-Lung', cc_genes = 'metadata/regev_lab_cell_cycle_genes.txt'"
    ;;
  *) echo "usage: $0 adult|fetal" >&2; exit 1 ;;
esac
