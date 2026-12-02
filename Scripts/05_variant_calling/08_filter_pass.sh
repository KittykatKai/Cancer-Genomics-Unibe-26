#!/bin/bash
#SBATCH --job-name=filter_variants
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/filter_variants_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/filter_variants_%j.err
#SBATCH --time=01:00:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=2
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load modules
module load GATK/4.2.6.1-GCCcore-10.3.0-Java-11
module load BCFtools/1.12-GCC-10.3.0

# Set paths
REF="/data/courses/cancergenomics/VAR_CALLING/reference/ref_genome.fa"
VARIANT_DIR="/data/users/ksales/cancer_genomics/output/05_variant_calling"
RAW_VCF="${VARIANT_DIR}/somatic.vcf.gz"
FILTERED_VCF="${VARIANT_DIR}/somatic.filtered.vcf.gz"
PASS_VCF="${VARIANT_DIR}/somatic.filtered.PASS.vcf.gz"
SUMMARY="${VARIANT_DIR}/variant_counts.txt"

# Check if input exists
if [[ ! -s ${RAW_VCF} ]]; then
    echo "Missing Mutect2 VCF: ${RAW_VCF}"
    exit 1
fi

# Run FilterMutectCalls
gatk --java-options "-Xmx8g" FilterMutectCalls \
    -R ${REF} \
    -V ${RAW_VCF} \
    -O ${FILTERED_VCF}

# Keep only PASS variants and index
bcftools view \
    --apply-filters PASS \
    --output-type z \
    --output ${PASS_VCF} \
    ${FILTERED_VCF}
bcftools index --tbi ${PASS_VCF}

# Count variants before and after
echo "Total filtered VCF records: $(bcftools view -H ${FILTERED_VCF} | wc -l)" > ${SUMMARY}
echo "PASS VCF records: $(bcftools view -H ${PASS_VCF} | wc -l)" >> ${SUMMARY}
cat ${SUMMARY}

echo "Variant filtering complete!"
