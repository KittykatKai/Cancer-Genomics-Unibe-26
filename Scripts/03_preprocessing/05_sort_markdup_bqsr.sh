#!/bin/bash
#SBATCH --job-name=process_bam
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/process_bam_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/process_bam_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --array=0-1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load modules
module load SAMtools/1.13-GCC-10.3.0
module load GATK/4.2.6.1-GCCcore-10.3.0-Java-11
module load R/4.3.2-foss-2021a

# Set paths
DATA_DIR="/data/courses/cancergenomics/VAR_CALLING"
INPUT_DIR="/data/users/ksales/cancer_genomics/output/02_alignment"
BAM_DIR="/data/users/ksales/cancer_genomics/output/03_preprocessing"
REF="${DATA_DIR}/bwa_idx/genome.fa"
DBSNP="${DATA_DIR}/dbsnp/GCF_000001405.40_alias.vcf.gz"
MILLS="${DATA_DIR}/known_indels/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"

mkdir -p "$BAM_DIR"

# Array of sample IDs
samples=(
    normal
    tumor
)

# Get sample for array
sample=${samples[$SLURM_ARRAY_TASK_ID]}

# Sort and index BAM
samtools sort -@ ${SLURM_CPUS_PER_TASK} \
    -o ${BAM_DIR}/${sample}_sorted.bam \
    ${INPUT_DIR}/${sample}_aligned.bam
samtools index ${BAM_DIR}/${sample}_sorted.bam

# Mark PCR duplicates
gatk MarkDuplicates \
    -I ${BAM_DIR}/${sample}_sorted.bam \
    -O ${BAM_DIR}/${sample}_marked.bam \
    -M ${BAM_DIR}/${sample}_duplicate_metrics.txt \
    --CREATE_INDEX true

# Alignment metrics (insert size etc.) for MultiQC
gatk CollectMultipleMetrics \
    -R ${REF} \
    -I ${BAM_DIR}/${sample}_marked.bam \
    -O ${BAM_DIR}/${sample}_multiple_metrics

# Build base recalibration table
gatk BaseRecalibrator \
    -R ${REF} \
    -I ${BAM_DIR}/${sample}_marked.bam \
    --known-sites ${DBSNP} \
    --known-sites ${MILLS} \
    -O ${BAM_DIR}/${sample}_recal.table

# Apply base recalibration
gatk ApplyBQSR \
    -R ${REF} \
    -I ${BAM_DIR}/${sample}_marked.bam \
    --bqsr-recal-file ${BAM_DIR}/${sample}_recal.table \
    -O ${BAM_DIR}/${sample}_bqsr.bam

echo "BAM processing ${sample} complete!"
