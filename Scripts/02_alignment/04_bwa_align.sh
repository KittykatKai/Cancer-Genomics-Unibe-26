#!/bin/bash
#SBATCH --job-name=bwa
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/bwa_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/bwa_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --array=0-1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load modules
module load BWA-MEM2/2.2.1-GCC-10.3.0
module load SAMtools/1.13-GCC-10.3.0

# Set paths
DATA_DIR="/data/courses/cancergenomics/VAR_CALLING"
REF="${DATA_DIR}/bwa_idx/genome.fa"
INPUT_DIR="${DATA_DIR}/fastq"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/02_alignment"

mkdir -p "$OUTPUT_DIR"

# Array of sample IDs
samples=(
    normal
    tumor
)

# Get sample for array
sample=${samples[$SLURM_ARRAY_TASK_ID]}

# Define read files for this sample
R1="${INPUT_DIR}/${sample}.R1.fq.gz"
R2="${INPUT_DIR}/${sample}.R2.fq.gz"

# Check if files exist
if [[ ! -s ${R1} ]] || [[ ! -s ${R2} ]]; then
    echo "Missing reads for ${sample}"
    exit 1
fi

# Align with bwa-mem2 (read groups needed for GATK) and write BAM
bwa-mem2 mem -t ${SLURM_CPUS_PER_TASK} \
    -R "@RG\tID:${sample}\tSM:${sample}\tLB:${sample}\tPL:ILLUMINA" \
    ${REF} ${R1} ${R2} \
    | samtools view -@ 2 -b -o ${OUTPUT_DIR}/${sample}_aligned.bam -

# Check BAM is intact
samtools quickcheck ${OUTPUT_DIR}/${sample}_aligned.bam

echo "bwa-mem2 ${sample} alignment complete!"
