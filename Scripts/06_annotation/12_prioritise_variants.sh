#!/bin/bash
#SBATCH --job-name=variant_priority
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/variant_priority_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/variant_priority_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Set paths
VEP_DIR="/data/courses/cancergenomics/2026/VEP"
CANCER_GENES="${VEP_DIR}/cancerGeneList.txt"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/06_annotation"
ANNOTATED="${OUTPUT_DIR}/somatic_PASS_vep_clinvar.txt"
FILTERED="${OUTPUT_DIR}/somatic_PASS_vep_clinvar_filtered.txt"
TABLE="${OUTPUT_DIR}/prioritised_variants.tsv"
SUMMARY="${OUTPUT_DIR}/prioritised_summary.txt"

# Check if input exists
if [[ ! -s ${ANNOTATED} ]]; then
    echo "Missing VEP output: ${ANNOTATED}"
    exit 1
fi

# Keep damaging, MODERATE/HIGH impact or ClinVar pathogenic variants
# ("athogenic" catches both Pathogenic and Likely_pathogenic)
apptainer exec --bind /data ${VEP_DIR}/vep.sif filter_vep \
    -i ${ANNOTATED} \
    -o ${FILTERED} \
    --force_overwrite \
    --filter "(IMPACT is HIGH or IMPACT is MODERATE) or (SIFT match deleterious or PolyPhen match probably_damaging) or (ClinVar_CLNSIG match athogenic)"

# Known cancer genes (first column of the course list)
tail -n +2 ${CANCER_GENES} | cut -f1 | sort -u > ${OUTPUT_DIR}/cancer_genes.txt

# One row per variant with the key annotations
{ grep -v '^#' ${FILTERED} || true; } \
    | awk -F'\t' -v genes=${OUTPUT_DIR}/cancer_genes.txt '
        BEGIN {
            while ((getline g < genes) > 0) known[g] = 1
            n = split("SYMBOL IMPACT VARIANT_CLASS SIFT PolyPhen gnomADe_AF ClinVar_CLNSIG ClinVar_CLNDN", keys, " ")
            printf "location\tallele\tconsequence"
            for (i = 1; i <= n; i++) printf "\t%s", keys[i]
            printf "\tknown_cancer_gene\n"
        }
        {
            delete f
            m = split($14, extra, ";")
            for (i = 1; i <= m; i++) {
                split(extra[i], kv, "=")
                f[kv[1]] = kv[2]
            }
            printf "%s\t%s\t%s", $2, $3, $7
            for (i = 1; i <= n; i++) printf "\t%s", ((keys[i] in f) ? f[keys[i]] : "-")
            printf "\t%s\n", (("SYMBOL" in f) && (f["SYMBOL"] in known)) ? "yes" : "no"
        }' > ${TABLE}

# Summary counts
{
    echo "Variants annotated: $(grep -vc '^#' ${ANNOTATED})"
    echo "Variants after filter: $(grep -vc '^#' ${FILTERED})"
    echo
    echo "Mutation type summary:"
    { grep -v '^#' ${FILTERED} || true; } | cut -f7 | sort | uniq -c | sort -nr
    echo
    echo "Impact summary:"
    cut -f5 ${TABLE} | tail -n +2 | sort | uniq -c | sort -nr
    echo
    echo "ClinVar summary:"
    cut -f10 ${TABLE} | tail -n +2 | sort | uniq -c | sort -nr
    echo
    echo "Genes after filter: $(cut -f4 ${TABLE} | tail -n +2 | grep -v '^-$' | sort -u | wc -l)"
    echo "Known cancer genes hit:"
    awk -F'\t' 'NR > 1 && $12 == "yes" {print $4}' ${TABLE} | sort -u
} > ${SUMMARY}

cat ${SUMMARY}

echo "Variant prioritisation complete!"
