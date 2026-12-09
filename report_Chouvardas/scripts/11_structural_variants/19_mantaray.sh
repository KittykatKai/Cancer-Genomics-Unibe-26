#!/bin/bash
#SBATCH --job-name=mantaray
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/mantaray_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/mantaray_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=8
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Set paths
COURSE_DIR="/data/courses/cancergenomics/2026"
CONTAINER="${COURSE_DIR}/containers/manta_1.6.0.sif"
REF="${COURSE_DIR}/references/Homo_sapiens_assembly38.fasta"
TUMOR="${COURSE_DIR}/bam/AD2881.recal.bam"
NORMAL="${COURSE_DIR}/bam/AD2882.recal.bam"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/11_structural_variants"
RUN_DIR="${OUTPUT_DIR}/mantaray_run"

# Check inputs exist
for f in ${TUMOR} ${NORMAL} ${REF}; do
    if [[ ! -s ${f} ]]; then
        echo "Missing input: ${f}"
        exit 1
    fi
done

# MantaRay needs an empty run folder, so remove only the previous run
rm -rf ${RUN_DIR}
mkdir -p ${OUTPUT_DIR}

# Configure MantaRay for a tumour/normal pair
echo "Configuring MantaRay...."
apptainer exec --bind /data ${CONTAINER} configManta.py \
    --normalBam ${NORMAL} \
    --tumorBam ${TUMOR} \
    --referenceFasta ${REF} \
    --runDir ${RUN_DIR}

# Run the workflow
echo "Executing MantaRay workflow..."
apptainer exec --bind /data ${CONTAINER} python2 ${RUN_DIR}/runWorkflow.py \
    -m local \
    -j ${SLURM_CPUS_PER_TASK} \
    -g 45

echo "MantaRay finished :)"
echo "Somatic SVs: ${RUN_DIR}/results/variants/somaticSV.vcf.gz"
