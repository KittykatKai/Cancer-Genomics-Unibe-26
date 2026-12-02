#!/bin/bash
#SBATCH --job-name=vep_annotation
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/vep_annotation_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/vep_annotation_%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Set paths
DATA_DIR="/data/courses/cancergenomics/VAR_CALLING"
VEP_DIR="/data/courses/cancergenomics/2026/VEP"
CLINVAR="${DATA_DIR}/resources/clinvar/clinvar.vcf.gz"
INPUT="/data/users/ksales/cancer_genomics/output/05_variant_calling/somatic.filtered.PASS.vcf.gz"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/06_annotation"

mkdir -p "$OUTPUT_DIR"

# Check if input exists
if [[ ! -s ${INPUT} ]]; then
    echo "Missing PASS VCF: ${INPUT}"
    exit 1
fi

# Run VEP offline with the cache, all annotations and ClinVar
apptainer exec --bind /data ${VEP_DIR}/vep.sif vep \
    --dir ${VEP_DIR}/vep_data --cache --offline \
    --species homo_sapiens \
    --assembly GRCh38 \
    --format vcf \
    --input_file ${INPUT} \
    --output_file ${OUTPUT_DIR}/somatic_PASS_vep_clinvar.txt \
    --force_overwrite \
    --fork ${SLURM_CPUS_PER_TASK} \
    --everything \
    --pick \
    --custom ${CLINVAR},ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN

echo "VEP annotation complete!"
