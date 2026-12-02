#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/fastp_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/fastp_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --array=0-1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load fastp/0.23.4-GCC-10.3.0

# Set paths
INPUT_DIR="/data/courses/cancergenomics/VAR_CALLING/fastq"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/01_qc/fastp"

mkdir -p "$OUTPUT_DIR"

# Array of sample IDs
samples=(
    normal
    tumor
)

# Get sample for array
sample=${samples[$SLURM_ARRAY_TASK_ID]}

# Run fastp trimming and QC report
fastp \
    -i "$INPUT_DIR"/${sample}.R1.fq.gz \
    -I "$INPUT_DIR"/${sample}.R2.fq.gz \
    -o "$OUTPUT_DIR"/${sample}.trimmed.R1.fq.gz \
    -O "$OUTPUT_DIR"/${sample}.trimmed.R2.fq.gz \
    -h "$OUTPUT_DIR"/${sample}.fastp.html \
    -j "$OUTPUT_DIR"/${sample}.fastp.json \
    --thread $SLURM_CPUS_PER_TASK

echo "fastp ${sample} analysis complete!"
