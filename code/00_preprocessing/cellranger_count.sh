#!/bin/bash
# cellranger count for every library of one sequencing run, one qsub job per library.
#   FASTQ_DIR   <flowcell>/outs/fastq_path/<flowcell> written by generate_fastq.sh
#               (one sub-folder per library)
#   GENOME_DIR  10x Genomics mouse reference (mm10 / GRCm38)
#   OUT_DIR     where the per-library cellranger output folders are written
FASTQ_DIR=${FASTQ_DIR:?set FASTQ_DIR to the fastq_path/<flowcell> folder}
GENOME_DIR=${GENOME_DIR:?set GENOME_DIR to the 10x mm10 reference}
OUT_DIR=${OUT_DIR:-$PWD/calculations/cellranger_count}
num_cores=8
localmem=128

mkdir -p "$OUT_DIR/qsub_scripts" "$OUT_DIR/logs"
for sample_dir in "$FASTQ_DIR"/*/ ; do
  name=$(basename "$sample_dir")
  script=$OUT_DIR/qsub_scripts/${name}.qsub
  cat > "$script" <<JOB
#!/bin/bash -l
module load bcl2fastq/2.20
module load cellranger/3.0.2
cd $OUT_DIR
cellranger count \\
  --id=$name \\
  --transcriptome=$GENOME_DIR \\
  --fastqs=$sample_dir \\
  --localcores=$num_cores \\
  --localmem=$localmem
JOB
  qsub -N "$name" -j y -o "$OUT_DIR/logs/${name}.log" -pe omp $num_cores -l mem_total="${localmem}G" "$script"
done
