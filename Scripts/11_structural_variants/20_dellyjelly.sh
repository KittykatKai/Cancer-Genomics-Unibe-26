#!/bin/bash
#SBATCH --job-name=DellyJelly
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/DellyJelly_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/DellyJelly_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=6
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

# I've called it DellyJelly because it sounds cuter just deal with it
set -euo pipefail

# Load module (to read sample names from the BAM headers)
module load SAMtools/1.13-GCC-10.3.0

# Set paths
COURSE_DIR="/data/courses/cancergenomics/2026"
CONTAINER="${COURSE_DIR}/containers/delly.sif"
REF="${COURSE_DIR}/references/Homo_sapiens_assembly38.fasta"
TUMOR="${COURSE_DIR}/bam/AD2881.recal.bam"
NORMAL="${COURSE_DIR}/bam/AD2882.recal.bam"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/11_structural_variants/dellyjelly"

SAMPLES_TSV="${OUTPUT_DIR}/samples.tsv"
RAW_BCF="${OUTPUT_DIR}/AD2881_AD2882.delly.bcf"
SOMATIC_BCF="${OUTPUT_DIR}/AD2881.somatic.delly.bcf"

# Delly runs one thread per sample, so 2 for a tumour/normal pair
export OMP_NUM_THREADS=2

# Check inputs exist
for f in ${TUMOR} ${NORMAL} ${REF}; do
    if [[ ! -s ${f} ]]; then
        echo "Missing input: ${f}"
        exit 1
    fi
done

mkdir -p ${OUTPUT_DIR}

# Sample names = the SM tag in each BAM header (delly filter needs them to match)
TUMOR_SM=$(samtools view -H ${TUMOR} | awk -F'\t' '/^@RG/ {for (i = 1; i <= NF; i++) if ($i ~ /^SM:/) {print substr($i, 4); exit}}')
NORMAL_SM=$(samtools view -H ${NORMAL} | awk -F'\t' '/^@RG/ {for (i = 1; i <= NF; i++) if ($i ~ /^SM:/) {print substr($i, 4); exit}}')
printf "%s\ttumor\n%s\tcontrol\n" ${TUMOR_SM} ${NORMAL_SM} > ${SAMPLES_TSV}
echo "Samples: tumour ${TUMOR_SM}, normal ${NORMAL_SM}"

# Call SVs jointly in tumour and normal (split reads and read pairs)
echo "Running DellyJelly sr on tumor and normal samples..."
apptainer exec --bind /data ${CONTAINER} delly sr \
    -g ${REF} \
    -o ${RAW_BCF} \
    ${TUMOR} ${NORMAL}

# Keep SVs found in the tumour but not the normal
echo "Running DellyJelly filter for somatic variants..."
apptainer exec --bind /data ${CONTAINER} delly filter \
    -f somatic \
    -s ${SAMPLES_TSV} \
    -o ${SOMATIC_BCF} \
    ${RAW_BCF}

echo "DellyJelly finished."
echo "Somatic SVs: ${SOMATIC_BCF}"
