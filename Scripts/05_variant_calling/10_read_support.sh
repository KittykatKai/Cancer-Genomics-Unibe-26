#!/bin/bash
#SBATCH --job-name=read_support
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/read_support_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/read_support_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load modules
module load BCFtools/1.12-GCC-10.3.0
module load SAMtools/1.13-GCC-10.3.0

# Set paths
PASS_VCF="/data/users/ksales/cancer_genomics/output/05_variant_calling/somatic.filtered.PASS.vcf.gz"
BAM_DIR="/data/courses/cancergenomics/VAR_CALLING/alignments"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/05_variant_calling/read_support"

# Prioritised variant (GRCh38): TP53 missense, ClinVar 12374
TARGET_CHROM="chr17"
TARGET_POS=7675088
FLANK=300
REGION="${TARGET_CHROM}:${TARGET_POS}-${TARGET_POS}"
SLICE="${TARGET_CHROM}:$((TARGET_POS - FLANK))-$((TARGET_POS + FLANK))"

mkdir -p "$OUTPUT_DIR"/igv

# Check if input exists
if [[ ! -s ${PASS_VCF} ]]; then
    echo "Missing PASS VCF: ${PASS_VCF}"
    exit 1
fi

echo "VCF samples: $(bcftools query -l ${PASS_VCF} | paste -sd ',' -)"

# Read support (DP, AD, AF) for every PASS call
{
    printf "chrom\tpos\tref\talt\tTLOD"
    for s in $(bcftools query -l ${PASS_VCF}); do
        printf "\t%s_DP\t%s_AD\t%s_AF" "$s" "$s" "$s"
    done
    printf "\n"
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/TLOD[\t%DP\t%AD\t%AF]\n' \
        ${PASS_VCF}
} > ${OUTPUT_DIR}/pass_read_support.tsv

# Read support for the TP53 variant only
{
    head -1 ${OUTPUT_DIR}/pass_read_support.tsv
    bcftools query -r ${REGION} \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/TLOD[\t%DP\t%AD\t%AF]\n' \
        ${PASS_VCF}
} > ${OUTPUT_DIR}/tp53_candidate_read_support.tsv
cat ${OUTPUT_DIR}/tp53_candidate_read_support.tsv

# Pileup check from BAMs (BQ >= 20, MQ >= 20, no duplicates)
for sample in tumor normal; do
    echo "samtools mpileup: ${sample}"
    samtools mpileup -r ${REGION} -Q 20 -q 20 \
        --ff UNMAP,SECONDARY,QCFAIL,DUP \
        ${BAM_DIR}/${sample}.recal.bam 2>/dev/null \
        | tee ${OUTPUT_DIR}/${sample}_tp53_pileup.txt
done

# Small BAM slices to open in IGV
for sample in tumor normal; do
    samtools view -b -o ${OUTPUT_DIR}/igv/${sample}_TP53_slice.bam \
        ${BAM_DIR}/${sample}.recal.bam ${SLICE}
    samtools index ${OUTPUT_DIR}/igv/${sample}_TP53_slice.bam
done

# Tumour VAF distribution across PASS calls
if bcftools query -l ${PASS_VCF} | grep -qx 'tumor'; then
    bcftools query -s tumor -f '[%AF]\n' ${PASS_VCF} \
        | awk '{ split($1, a, ","); v = a[1];
                 b = int(v * 10); if (b > 9) b = 9; n[b]++ ; s += v; c++ }
               END { print "bin\tcount";
                     for (i = 0; i < 10; i++)
                         printf "%.1f-%.1f\t%d\n", i/10, (i+1)/10, n[i];
                     printf "mean_tumor_AF\t%.3f\n", s / c }' \
        > ${OUTPUT_DIR}/tumor_vaf_histogram.tsv
    cat ${OUTPUT_DIR}/tumor_vaf_histogram.tsv
else
    echo "No sample named 'tumor' in VCF, skipped VAF histogram"
fi

echo "Read support analysis complete!"
echo "Load ${OUTPUT_DIR}/igv/*.bam in IGV at ${SLICE}"
