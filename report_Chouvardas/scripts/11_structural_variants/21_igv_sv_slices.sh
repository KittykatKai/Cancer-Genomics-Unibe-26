#!/bin/bash
#SBATCH --job-name=igv_sv
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/igv_sv_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/igv_sv_%j.err
#SBATCH --time=00:20:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load modules
module load SAMtools/1.13-GCC-10.3.0
module load BCFtools/1.12-GCC-10.3.0

# Set paths
COURSE_DIR="/data/courses/cancergenomics/2026"
TUMOR="${COURSE_DIR}/bam/AD2881.recal.bam"
NORMAL="${COURSE_DIR}/bam/AD2882.recal.bam"
SV_DIR="/data/users/ksales/cancer_genomics/output/11_structural_variants"
SOMATIC_BCF="${SV_DIR}/dellyjelly/AD2881.somatic.delly.bcf"
OUTPUT_DIR="${SV_DIR}/igv"

# SV to check (an ID from the Delly somatic calls) and reads kept around each breakpoint
SV_ID="INV00046615"
FLANK=1000

mkdir -p "$OUTPUT_DIR"

# Remove temporary files left by an earlier run that stopped part way
rm -f ${OUTPUT_DIR}/*.tmp.*.bam

# Check input exists
if [[ ! -s ${SOMATIC_BCF} ]]; then
    echo "Missing Delly somatic calls: ${SOMATIC_BCF}"
    exit 1
fi

# Somatic calls as an indexed VCF, to load in IGV as a track
bcftools view -Oz -o ${OUTPUT_DIR}/AD2881.somatic.delly.vcf.gz ${SOMATIC_BCF}
bcftools index -t ${OUTPUT_DIR}/AD2881.somatic.delly.vcf.gz

# Breakpoints of the chosen SV: start = CHROM:POS, end = CHR2:END
read -r CHR1 POS1 CHR2 POS2 SVTYPE < <(bcftools query -i "ID=\"${SV_ID}\"" \
    -f '%CHROM\t%POS\t%INFO/CHR2\t%INFO/END\t%INFO/SVTYPE\n' ${SOMATIC_BCF}) || true

if [[ -z ${CHR1:-} ]]; then
    echo "SV ${SV_ID} not found in ${SOMATIC_BCF}"
    exit 1
fi

REGION1="${CHR1}:$((POS1 - FLANK))-$((POS1 + FLANK))"
REGION2="${CHR2}:$((POS2 - FLANK))-$((POS2 + FLANK))"
echo "${SV_ID} (${SVTYPE}): breakpoint 1 ${CHR1}:${POS1}, breakpoint 2 ${CHR2}:${POS2}"

# Reads around both breakpoints, tumour and normal (-M: no duplicate reads if the regions overlap)
samtools view -M -bh ${TUMOR} ${REGION1} ${REGION2} \
    | samtools sort -o ${OUTPUT_DIR}/AD2881_${SV_ID}.bam
samtools view -M -bh ${NORMAL} ${REGION1} ${REGION2} \
    | samtools sort -o ${OUTPUT_DIR}/AD2882_${SV_ID}.bam
samtools index ${OUTPUT_DIR}/AD2881_${SV_ID}.bam
samtools index ${OUTPUT_DIR}/AD2882_${SV_ID}.bam

echo "IGV slices complete!"
echo "Download ${OUTPUT_DIR} and load the two BAMs and the VCF in IGV (hg38)."
echo "Look at ${REGION1} and ${REGION2}"
