# Yeung_2020_megakaryocyte

Analysis code for:

> **Lung megakaryocytes display distinct transcriptional and phenotypic properties**
> Yeung AK, Villacorta-Martin C, Hon S, Rock JR, Murphy GJ
> *Blood Advances* 2020;4(24):6204-6217
> DOI: [10.1182/bloodadvances.2020002843](https://doi.org/10.1182/bloodadvances.2020002843) · PMID: [33351116](https://pubmed.ncbi.nlm.nih.gov/33351116/)

Megakaryocytes (MKs) make platelets, classically in the adult bone marrow and, during
development, in the fetal liver. The lung also harbours MKs. This study profiled CD41+
sorted cells from four mouse tissues by single-cell RNA-seq (embryonic day 13 fetal liver
and fetal lung, week 10 adult bone marrow and adult lung) and found that lung MKs, fetal
and adult, are transcriptionally distinct from their hematopoietic counterparts, with a
more mature profile and an immune signature.

This repository holds the single-cell analysis of the paper, refactored from the Core's
project folders. The analysis itself is unchanged.

---

## 1. CReM Project ID(s)

| CReM Project ID | Dataset | Contact |
|---|---|---|
| `19_05_14_anthony` | scRNA-seq of CD41+ cells from E13 fetal liver and fetal lung (10x 3' v3) | Anthony K. Yeung (Murphy Lab) |
| `19_09_04_anthony` | scRNA-seq of CD41+ cells from week 10 adult bone marrow and lung (10x 3' v3) | Anthony K. Yeung (Murphy Lab) |

These are the keys used in the CReM Bioinformatics Core project index, so anyone
starting from the internal tracker can find this code and vice versa.

## 2. Data availability

| Data | Repository | Accession | Samples | Status |
|---|---|---|---|---|
| single-cell RNA-seq | NCBI GEO | [GSE152574](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152574) | 4 | public since 2021/01/04 |

**No data files are stored in this repository.** Scripts expect the four
`filtered_feature_bc_matrix.h5` files of the GEO series (one per sample, GSM4618377 to
GSM4618380) in a folder named `data/` at the repository root. Two small tables
that the scripts also need ship in [`metadata/`](metadata/README.md): the per-sample
cluster label of every cell, and the fetal liver atlas signatures used for annotation.

**Statement for the manuscript** (copy into "Data and code availability"):

> The single-cell RNA-seq data generated in this study have been deposited in the Gene Expression Omnibus (GEO) under accession number GSE152574. All original code is available at https://github.com/CReM-BU/Yeung_2020_megakaryocyte. Any additional information required to reanalyze the data reported in this paper is available from the lead contact upon request.

## 3. Figure-to-code map

The table below is the fastest way into this repository: find the figure, get the script.

| Figure | Script | Produces |
|---|---|---|
| Fig 2A | `figures/fetal_mk.R` | UMAP of fetal liver and fetal lung MK-lineage clusters |
| Fig 2B | `figures/fetal_mk.R` | Violin plots of key MK genes in the fetal MK clusters |
| Fig 2C | `figures/adult_mk.R` | UMAP of adult bone marrow and adult lung MK-lineage clusters |
| Fig 2D | `figures/adult_mk.R` | Violin plots of key MK genes in the adult MK clusters |
| Fig 3C | `figures/fetal_mk.R` | Violin plots of cytokines and growth factors in the fetal MK clusters |
| Fig 5 | `figures/fetal_mk.R` | Heat map of the top 20 differentially expressed genes per fetal MK cluster |
| Fig 6 | `figures/adult_mk.R` | Heat map of the top 20 differentially expressed genes per adult MK cluster |
| Fig 7A | `figures/adult_immune_markers.R` | Violin plots of Toll-like receptors, chemokines and Cd74 in the adult MK clusters |
| Fig S3A | `figures/all_cells_umap.R` | UMAP of all cells from E13 fetal liver and fetal lung, coloured by cluster |
| Fig S3B | `figures/all_cells_umap.R` | UMAP of all cells from adult bone marrow and lung (published panel used libraries not in GEO) |
| Fig S8 | `figures/lung_fetal_vs_adult.R` | Heat map of MK genes, conserved MK markers and fetal-vs-adult lung MK genes |

Scripts write to `results/<analysis>/` (plots, Seurat objects, DEG tables as xlsx).
Supplemental Data 1 and 2 of the paper are the DEG tables of `figures/fetal_mk.R` and
`figures/adult_mk.R`; Data 3 and 4 are those of `figures/lung_fetal_vs_adult.R`.

Not in this repository:

- **SPRING plots** (Fig 3A, Fig S4): imported from the [SPRING](https://kleintools.hms.harvard.edu/tools/spring.html)
  web viewer from the fetal MK clusters.
- **Pathway enrichment** (Fig 3B, tables of Figs 5 and 6, Figs S6 and S7): run on the
  [Enrichr](https://maayanlab.cloud/Enrichr/) website. Per the paper, Fig 3B used the top
  150 genes of the mature clusters selected in SPRING against WikiPathways 2019 Mouse, and
  Figs 5 and 6 the top 40 differentially expressed genes of each cluster against GO
  Biological Process. The gene lists come from the DEG tables above.
- **Fig S3B** from Supplementary: it was built from two previous adult libraries that are not in GEO.
- Flow cytometry, ploidy and imaging panels (Figs 1, 4, 7B-C, S1, S2, S5).

Upstream processing that feeds every figure lives in `code/`:

| Step | Script | Purpose |
|---|---|---|
| 00 | `code/00_preprocessing/` | Cell Ranger demultiplexing and counting, kept for provenance; their output is the four GEO count matrices. |
| 01 | `code/01_per_sample/` | Per-library quality control, clustering and cluster markers; defines the megakaryocyte-lineage clusters. |
| 02 | `code/02_mk_subsets/` | Builds one Seurat object per library from the GEO h5 file and the per-sample cluster labels; input of every figure script. |

## 4. Environment

- R `3.6.3`
- Key packages: MAST `1.12.0`, sctransform `0.2.1`, Seurat `3.1.4`
- Recorded environment: [`env/sessionInfo_adult_immune_markers.txt`](env/sessionInfo_adult_immune_markers.txt), [`env/sessionInfo_adult_mk.txt`](env/sessionInfo_adult_mk.txt), [`env/sessionInfo_build_mk_inputs.txt`](env/sessionInfo_build_mk_inputs.txt), [`env/sessionInfo_fetal_mk.txt`](env/sessionInfo_fetal_mk.txt)

The figure scripts use the Seurat 3 API and need Seurat 3.1.x: later versions report
log2 instead of natural-log fold changes and do not run this code unchanged.

```bash
conda env create -p ./conda_env -f env/environment_seurat3.yml
conda activate ./conda_env
Rscript -e 'remotes::install_github("sjessa/ggmin")'   # plot theme used in some panels
```

The original runs used Seurat 3.1.0 and 3.1.4 (recorded in the saved objects); no full
record of the other package versions survives, so `env/environment_seurat3.yml` pins
R 3.6 and Seurat 3.1.4 and the `env/sessionInfo_*.txt` files record what the scripts in
this repository were last run with. The fetal per-sample notebook alone needs Seurat 2.3.4
(`env/environment_seurat2.yml`, untested).

## 5. How to reproduce

```bash
git clone https://github.com/CReM-BU/Yeung_2020_megakaryocyte.git
cd Yeung_2020_megakaryocyte
# restore the environment (section 4), then:
# the four filtered_feature_bc_matrix.h5 files of GSE152574 into data/
mkdir -p data
for f in GSM4618377/suppl/GSM4618377_GM_AY_ABM GSM4618378/suppl/GSM4618378_GM_AY_ALU \
         GSM4618379/suppl/GSM4618379_GM_AY_Fetal-Liver GSM4618380/suppl/GSM4618380_GM_AY_Fetal-Lung; do
  curl -fL -o data/$(basename $f).filtered_feature_bc_matrix.h5 \
    https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4618nnn/$f.filtered_feature_bc_matrix.h5
done
Rscript code/02_mk_subsets/build_mk_inputs.R   # QC-passing cells + per-sample cluster labels
Rscript figures/fetal_mk.R                     # Fig 2A-B, 3C, 5
Rscript figures/adult_mk.R                     # Fig 2C-D, 6
Rscript figures/adult_immune_markers.R         # Fig 7A (needs adult_mk.R first)
Rscript figures/lung_fetal_vs_adult.R          # Fig S8
Rscript figures/all_cells_umap.R fetal         # Fig S3A
```

All scripts run from the repository root. `code/00_preprocessing/` (alignment) and
`code/01_per_sample/` (per-sample clustering) are kept for provenance and are not needed
for the commands above: the count matrices come from GEO, and the per-sample cluster
labels from `metadata/cell_annotations.tsv.gz`.

## 6. Contact

- Analysis: Carlos Villacorta-Martin
- Corresponding author: George J. Murphy
- Bioinformatics Core: https://crem-bu.shinyapps.io/CReM-BioinformaticsCore/

## 7. How to cite

If you use this code, please cite the paper above. To cite the code itself, use the
`Cite this repository` button in the sidebar (from [`CITATION.cff`](CITATION.cff)).

---

Produced by the [CReM Bioinformatics Core](https://crem.bu.edu/), Center for
Regenerative Medicine, Boston University.
