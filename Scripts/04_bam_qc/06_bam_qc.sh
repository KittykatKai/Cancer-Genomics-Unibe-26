#!/bin/bash
#SBATCH --job-name=bam_qc
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/bam_qc_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/bam_qc_%A_%a.err
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --array=0-1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load modules
module load SAMtools/1.13-GCC-10.3.0
module load GATK/4.2.6.1-GCCcore-10.3.0-Java-11

# Set paths
DATA_DIR="/data/courses/cancergenomics/VAR_CALLING"
BAM_DIR="/data/courses/cancergenomics/VAR_CALLING/alignments"
REF="/data/courses/cancergenomics/VAR_CALLING/reference/ref_genome.fa"
INTERVALS="/data/courses/cancergenomics/VAR_CALLING/reference/exome_regions.bed.interval_list"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/04_bam_qc"

mkdir -p "$OUTPUT_DIR"

# Array of sample IDs
samples=(
    normal
    tumor
)

# Get sample for array
sample=${samples[$SLURM_ARRAY_TASK_ID]}

BAM="${BAM_DIR}/${sample}.recal.bam"

# Check BAM is intact
samtools quickcheck -v ${BAM}

# Header (sort order, chromosomes, read groups, programs) and first reads
samtools view -H ${BAM} > ${OUTPUT_DIR}/${sample}_header.txt
samtools view ${BAM} | head -3 > ${OUTPUT_DIR}/${sample}_first_reads.txt || true

# Alignment statistics
samtools flagstat -@ ${SLURM_CPUS_PER_TASK} ${BAM} \
    > ${OUTPUT_DIR}/${sample}_flagstat.txt
samtools stats -@ ${SLURM_CPUS_PER_TASK} ${BAM} \
    > ${OUTPUT_DIR}/${sample}_stats.txt

# Exome capture metrics
gatk CollectHsMetrics \
    -R ${REF} \
    -I ${BAM} \
    -O ${OUTPUT_DIR}/${sample}_hs_metrics.txt \
    --BAIT_INTERVALS ${INTERVALS} \
    --TARGET_INTERVALS ${INTERVALS}

echo "BAM QC ${sample} complete!"
