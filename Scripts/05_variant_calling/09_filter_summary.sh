#!/bin/bash
#SBATCH --job-name=filter_summary
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/filter_summary_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/filter_summary_%j.err
#SBATCH --time=00:15:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load BCFtools/1.12-GCC-10.3.0

# Set paths
VARIANT_DIR="/data/users/ksales/cancer_genomics/output/05_variant_calling"
INPUT="${VARIANT_DIR}/somatic.filtered.vcf.gz"
OUT_COMBINED="${VARIANT_DIR}/filter_reasons_combined.tsv"
OUT_SINGLE="${VARIANT_DIR}/filter_reasons_individual.tsv"
OUT_TYPES="${VARIANT_DIR}/pass_variant_types.tsv"

# Check if input exists
if [[ ! -s ${INPUT} ]]; then
    echo "Missing filtered VCF: ${INPUT}"
    exit 1
fi

# Count each FILTER combination
{
    printf "count\tfilter_combination\n"
    bcftools query -f '%FILTER\n' ${INPUT} \
        | sort | uniq -c | sort -k1,1nr \
        | awk '{printf "%s\t%s\n", $1, $2}'
} > ${OUT_COMBINED}

# Count each individual filter flag
{
    printf "count\tfilter\n"
    bcftools query -f '%FILTER\n' ${INPUT} \
        | tr ';' '\n' | sort | uniq -c | sort -k1,1nr \
        | awk '{printf "%s\t%s\n", $1, $2}'
} > ${OUT_SINGLE}

# Count SNVs and indels among PASS calls
{
    printf "type\tcount\n"
    printf "SNV\t%s\n" "$(bcftools view -H -f PASS -v snps ${INPUT} | wc -l)"
    printf "indel\t%s\n" "$(bcftools view -H -f PASS -v indels ${INPUT} | wc -l)"
    printf "other\t%s\n" "$(bcftools view -H -f PASS -V snps,indels ${INPUT} | wc -l)"
} > ${OUT_TYPES}

# Print results to log
echo "Total records: $(bcftools view -H ${INPUT} | wc -l)"
echo "Individual filter flags:"
cat ${OUT_SINGLE}
echo "Filter combinations (top 15):"
head -16 ${OUT_COMBINED}
echo "PASS variant types:"
cat ${OUT_TYPES}

echo "Filter summary complete!"
