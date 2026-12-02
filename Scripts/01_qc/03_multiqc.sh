#!/bin/bash
#SBATCH --job-name=multiqc
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/multiqc_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/multiqc_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load MultiQC/1.11-foss-2021a

# Set paths
INPUT_DIR="/data/users/ksales/cancer_genomics/output"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/01_qc/multiqc"

# Run MultiQC on everything in output (FastQC, fastp, GATK metrics, flagstat)
# Run again after 05 and 06 so the alignment metrics are included
multiqc \
    "$INPUT_DIR" \
    --ignore "$OUTPUT_DIR" \
    --outdir "$OUTPUT_DIR" \
    --filename multiqc_report.html \
    --force

echo "MultiQC analysis complete!"
