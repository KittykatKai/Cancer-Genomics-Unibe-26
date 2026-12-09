#!/bin/bash
#SBATCH --job-name=sbs_profiles
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/sbs_profiles_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/sbs_profiles_%j.err
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load SAMtools/1.13-GCC-10.3.0

# Set paths
PROJECT_DIR="/data/users/ksales/cancer_genomics"
SCRIPT_DIR="${PROJECT_DIR}/scripts/helpers"
VCF="${PROJECT_DIR}/output/05_variant_calling/somatic.filtered.PASS.vcf.gz"
REF="/data/courses/cancergenomics/VAR_CALLING/reference/ref_genome.fa"
OUTPUT_DIR="${PROJECT_DIR}/output/07_signatures"

mkdir -p "$OUTPUT_DIR"

# Trinucleotide context and SBS6 / SBS96 counts
bash ${SCRIPT_DIR}/sbs_counts.sh ${VCF} ${REF} ${OUTPUT_DIR}/HCC1395 HCC1395


echo "SBS tables complete! Plot them locally with plot_sbs.R and fit_cosmic_signatures.R"
