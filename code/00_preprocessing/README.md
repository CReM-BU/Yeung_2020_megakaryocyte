# code/00_preprocessing

Cell Ranger demultiplexing and counting, kept for provenance; their output is the four GEO count matrices.

These scripts are **not needed** to reproduce the analysis: the count matrices they
produced are the `filtered_feature_bc_matrix.h5` files in GEO (GSE152574), which is where
the rest of the repository starts.

| Script | Step |
|---|---|
| `generate_fastq.sh` | `cellranger mkfastq` (Cell Ranger 3.0.2, bcl2fastq 2.20) on one NextSeq 500 run |
| `cellranger_count.sh` | `cellranger count` (Cell Ranger 3.0.2, default options) per library, against the 10x Genomics mm10 (GRCm38) reference |

The libraries come from two sequencing runs:

| Run (flow cell) | Date | Libraries in GEO |
|---|---|---|
| HGGMCBGXB | May 2019 | `GM_AY_Fetal-Liver`, `GM_AY_Fetal-Lung` |
| H77VWBGXC | September 2019 | `GM-AY_ABM`, `GM-AY_ALU` |

The scripts were written for an SGE cluster (`qsub`) with environment modules. Set the
variables at the top of each script to your own paths before use.
