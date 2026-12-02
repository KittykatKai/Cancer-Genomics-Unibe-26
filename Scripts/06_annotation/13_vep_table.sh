#!/bin/bash
#SBATCH --job-name=vep_table
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/vep_table_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/vep_table_%j.err
#SBATCH --time=00:15:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Set paths
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/06_annotation"
INPUT="${OUTPUT_DIR}/somatic_PASS_vep_clinvar.txt"
OUTPUT="${OUTPUT_DIR}/vep_table.tsv"

# Check if input exists
if [[ ! -s ${INPUT} ]]; then
    echo "Missing VEP output: ${INPUT}"
    exit 1
fi

# One row per variant with the fields needed for plotting (plot locally with plot_vep.R)
{ grep -v '^#' ${INPUT} || true; } \
    | awk -F'\t' '
        BEGIN {
            n = split("IMPACT SYMBOL VARIANT_CLASS BIOTYPE SIFT PolyPhen gnomADe_AF ClinVar_CLNSIG", keys, " ")
            printf "chr\tposition\tConsequence"
            for (i = 1; i <= n; i++) printf "\t%s", keys[i]
            printf "\n"
        }
        {
            delete f
            m = split($14, extra, ";")
            for (i = 1; i <= m; i++) {
                split(extra[i], kv, "=")
                f[kv[1]] = kv[2]
            }
            split($2, loc, ":")
            consequence = $7
            sub(/,.*/, "", consequence)
            printf "%s\t%s\t%s", loc[1], loc[2], consequence
            for (i = 1; i <= n; i++) printf "\t%s", ((keys[i] in f) ? f[keys[i]] : "NA")
            printf "\n"
        }' > ${OUTPUT}

echo "Variants in table: $(tail -n +2 ${OUTPUT} | wc -l)"
echo "VEP table complete! Plot it locally with plot_vep.R"
