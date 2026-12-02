#!/bin/bash
#SBATCH --job-name=fastqc
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/fastqc_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/fastqc_%A_%a.err
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --array=0-1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load FastQC/0.11.9-Java-11

# Set paths
INPUT_DIR="/data/courses/cancergenomics/VAR_CALLING/fastq"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/01_qc/fastqc"

# Array of sample IDs
samples=(
    normal
    tumor
)

# Get sample for array
sample=${samples[$SLURM_ARRAY_TASK_ID]}

mkdir -p "$OUTPUT_DIR"/${sample}

# Run FastQC on raw reads
fastqc \
    "$INPUT_DIR"/${sample}.R1.fq.gz \
    "$INPUT_DIR"/${sample}.R2.fq.gz \
    -o "$OUTPUT_DIR"/${sample} \
    -t $SLURM_CPUS_PER_TASK

echo "FastQC ${sample} analysis complete!"
