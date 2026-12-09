#!/bin/bash
#SBATCH --job-name=check_reference
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/check_reference_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/check_reference_%j.err
#SBATCH --time=00:30:00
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
DATA_DIR="/data/courses/cancergenomics/VAR_CALLING"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/07_signatures"
VCF="/data/users/ksales/cancer_genomics/output/05_variant_calling/somatic.filtered.PASS.vcf.gz"

# References to test (hg19 is only checked if you have downloaded it)
references=(
    /data/courses/cancergenomics/VAR_CALLING/reference/ref_genome.fa
    /data/users/ksales/cancer_genomics/data/hg19/hg19.fa
)

mkdir -p "$OUTPUT_DIR"

# SNV positions from the VCF
zcat -f ${VCF} \
    | awk -F'\t' '!/^#/ && length($4) == 1 && length($5) == 1 {print $1":"$2"-"$2"\t"toupper($4)}' \
    > ${OUTPUT_DIR}/check_snvs.tsv
cut -f1 ${OUTPUT_DIR}/check_snvs.tsv > ${OUTPUT_DIR}/check_regions.txt

# Compare the VCF REF base with the base in each reference
for ref in "${references[@]}"; do
    if [[ ! -s ${ref} ]]; then
        echo "Skipping ${ref} (not found)"
        continue
    fi

    samtools faidx -r ${OUTPUT_DIR}/check_regions.txt ${ref} > ${OUTPUT_DIR}/check_bases.fa 2> /dev/null || true

    awk 'NR == FNR { if (/^>/) k = substr($0, 2); else base[k] = toupper($0); next }
         { total++; if (($1 in base) && base[$1] == $2) match_n++ }
         END { printf "%s\t%d of %d REF bases match (%.1f%%)\n", ref, match_n, total, (total ? 100 * match_n / total : 0) }' \
        ref=${ref} ${OUTPUT_DIR}/check_bases.fa ${OUTPUT_DIR}/check_snvs.tsv
done | tee ${OUTPUT_DIR}/reference_validation.txt

rm ${OUTPUT_DIR}/check_snvs.tsv ${OUTPUT_DIR}/check_regions.txt ${OUTPUT_DIR}/check_bases.fa

echo "Reference check complete! Use the reference with ~100% matches."
