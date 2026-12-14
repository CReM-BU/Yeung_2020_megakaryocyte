#!/bin/bash
# cellranger mkfastq for one sequencing run (run once per flow cell).
#   RUN_DIR       Illumina run folder (BCL files)
#   SAMPLE_SHEET  10x sample sheet (CSV) of that run
#   OUT_DIR       where the <flowcell>/outs/fastq_path folder is written
RUN_DIR=${RUN_DIR:?set RUN_DIR to the Illumina run folder}
SAMPLE_SHEET=${SAMPLE_SHEET:?set SAMPLE_SHEET to the 10x sample sheet}
OUT_DIR=${OUT_DIR:-$PWD/calculations}
num_cores=16
localmem=256

module load bcl2fastq/2.20
module load cellranger/3.0.2

mkdir -p "$OUT_DIR" && cd "$OUT_DIR"
cellranger mkfastq \
    --run="$RUN_DIR" \
    --csv="$SAMPLE_SHEET" \
    --localcores=$num_cores \
    --localmem=$localmem
