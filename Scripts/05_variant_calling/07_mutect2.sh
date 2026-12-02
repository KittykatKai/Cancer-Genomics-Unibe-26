#!/bin/bash
#SBATCH --job-name=mutect2
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/mutect2_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/mutect2_%j.err
#SBATCH --time=03:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load GATK/4.2.6.1-GCCcore-10.3.0-Java-11

# Set paths
DATA_DIR="/data/courses/cancergenomics/VAR_CALLING"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/05_variant_calling"

REF="/data/courses/cancergenomics/VAR_CALLING/reference/ref_genome.fa"
INTERVALS="/data/courses/cancergenomics/VAR_CALLING/reference/exome_regions.bed.interval_list"
NORMAL="/data/courses/cancergenomics/VAR_CALLING/alignments/normal.recal.bam"
TUMOR="/data/courses/cancergenomics/VAR_CALLING/alignments/tumor.recal.bam"
GNOMAD="${DATA_DIR}/resources/af-only-gnomad.hg38.subset.vcf.gz"
PON="${DATA_DIR}/resources/1000g_pon.hg38.subset.vcf.gz"

mkdir -p "$OUTPUT_DIR"

# Run Mutect2 on tumour/normal pair
gatk --java-options "-Xmx24g" Mutect2 \
    -R ${REF} \
    -L ${INTERVALS} \
    -I ${TUMOR} \
    -I ${NORMAL} \
    -normal normal \
    --germline-resource ${GNOMAD} \
    --panel-of-normals ${PON} \
    -O ${OUTPUT_DIR}/somatic.vcf.gz

echo "Mutect2 analysis complete!"
