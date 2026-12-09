#!/bin/bash
#SBATCH --job-name=vep_prioritisation
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/vep_prioritisation_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/vep_prioritisation_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --partition=pibu_el8
#SBATCH --array=0-1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Set paths
VEP_DIR="/data/courses/cancergenomics/2026/VEP"
VEP_SIF="${VEP_DIR}/vep.sif"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/09_prioritisation"

# Array of sample IDs and their VCFs
samples=(
    HCC1395
    AD2881
)
vcfs=(
    /data/users/ksales/cancer_genomics/output/05_variant_calling/somatic.filtered.vcf.gz
    /path/to/AD2881.vcf.gz
)

# Get sample for array
sample=${samples[$SLURM_ARRAY_TASK_ID]}
VCF=${vcfs[$SLURM_ARRAY_TASK_ID]}

PASS_VCF="${OUTPUT_DIR}/${sample}_PASS.vcf"
ANNOTATED="${OUTPUT_DIR}/${sample}_PASS_annotated.txt"

# Filters from the slides
RARE="(gnomADe_AF < 0.01 or not gnomADe_AF) and (gnomADg_AF < 0.01 or not gnomADg_AF)"
DAMAGING="(IMPACT is HIGH or IMPACT is MODERATE) or (SIFT match deleterious or PolyPhen match probably_damaging) or (ClinVar_CLNSIG match athogenic)"

mkdir -p "$OUTPUT_DIR"

# Check if input exists
if [[ ! -s ${VCF} ]]; then
    echo "Missing VCF for ${sample}: ${VCF}"
    exit 1
fi

# Keep only PASS variants
zcat -f ${VCF} | awk -F'\t' '/^#/ || $7 == "PASS"' > ${PASS_VCF}

# Annotate with VEP (Ensembl 116 cache) and ClinVar
apptainer exec --bind /data ${VEP_SIF} vep \
    --dir ${VEP_DIR}/vep_data --cache --offline \
    --assembly GRCh38 \
    --format vcf \
    --input_file ${PASS_VCF} \
    --output_file ${ANNOTATED} \
    --force_overwrite \
    --fork ${SLURM_CPUS_PER_TASK} \
    --everything \
    --pick \
    --custom ${VEP_DIR}/vep_data/clinvar/clinvar.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN

# Filter: rare, damaging, and both
apptainer exec --bind /data ${VEP_SIF} filter_vep \
    -i ${ANNOTATED} -o ${OUTPUT_DIR}/${sample}_rare.txt --force_overwrite \
    --filter "${RARE}"
apptainer exec --bind /data ${VEP_SIF} filter_vep \
    -i ${ANNOTATED} -o ${OUTPUT_DIR}/${sample}_damaging.txt --force_overwrite \
    --filter "${DAMAGING}"
apptainer exec --bind /data ${VEP_SIF} filter_vep \
    -i ${ANNOTATED} -o ${OUTPUT_DIR}/${sample}_prioritised.txt --force_overwrite \
    --filter "${RARE}" --filter "${DAMAGING}"

# Genes in the prioritised set that are known cancer genes
{ grep -v '^#' ${OUTPUT_DIR}/${sample}_prioritised.txt || true; } \
    | grep -o 'SYMBOL=[^;]*' | cut -d= -f2 | sort -u \
    > ${OUTPUT_DIR}/${sample}_prioritised_genes.txt || true
cut -f1 ${VEP_DIR}/cancerGeneList.txt | sort -u \
    | comm -12 ${OUTPUT_DIR}/${sample}_prioritised_genes.txt - \
    > ${OUTPUT_DIR}/${sample}_cancer_gene_hits.txt

# Counts at each step
for step in PASS.vcf rare.txt damaging.txt prioritised.txt; do
    echo "${step%.*}: $(grep -vc '^#' ${OUTPUT_DIR}/${sample}_${step} || true)"
done
echo "Cancer gene hits: $(paste -sd, ${OUTPUT_DIR}/${sample}_cancer_gene_hits.txt)"

