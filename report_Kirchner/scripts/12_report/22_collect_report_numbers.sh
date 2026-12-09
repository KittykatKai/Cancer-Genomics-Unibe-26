#!/bin/bash
#SBATCH --job-name=report_numbers
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/report_numbers_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/report_numbers_%j.err
#SBATCH --time=00:15:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

# No set -e: a step that has not been run yet is reported as missing instead of stopping the job
set -uo pipefail

# Load module
module load BCFtools/1.12-GCC-10.3.0

# Set paths
OUT="/data/users/ksales/cancer_genomics/output"
LOGS="/data/users/ksales/cancer_genomics/logs"
COURSE_DIR="/data/courses/cancergenomics/2026"
REPORT="${OUT}/12_report/report_numbers.txt"

mkdir -p "$OUT"/12_report

# Print a file, or say it is missing
show () {
    for f in "$@"; do
        if [[ -s ${f} ]]; then
            echo "--- ${f#${OUT}/}"
            cat ${f}
        else
            echo "--- MISSING: ${f#${OUT}/}"
        fi
    done
}

{
echo "########## SOFTWARE VERSIONS"
echo "Delly: $(apptainer exec ${COURSE_DIR}/containers/delly.sif delly --version 2>&1 | head -3)"
echo "Manta: $(apptainer exec ${COURSE_DIR}/containers/manta_1.6.0.sif configManta.py --version 2>&1 | head -1)"
echo "VEP: $(grep -m1 '^## ENSEMBL VARIANT EFFECT PREDICTOR' ${OUT}/06_annotation/somatic_PASS_vep_clinvar.txt 2>/dev/null || echo 'MISSING')"

echo; echo "########## 01 QC (MultiQC general stats)"
show ${OUT}/01_qc/multiqc/multiqc_report_data/multiqc_general_stats.txt

echo; echo "########## 03 PREPROCESSING (duplicates, insert size)"
for f in ${OUT}/03_preprocessing/*_duplicate_metrics.txt; do
    [[ -s ${f} ]] && { echo "--- ${f#${OUT}/}"; grep -A1 '^LIBRARY' ${f}; } || echo "--- MISSING: duplicate metrics"
done
for f in ${OUT}/03_preprocessing/*_multiple_metrics.insert_size_metrics; do
    [[ -s ${f} ]] && { echo "--- ${f#${OUT}/}"; grep -A1 '^MEDIAN_INSERT_SIZE' ${f}; } || echo "--- MISSING: insert size metrics"
done

echo; echo "########## 04 BAM QC (flagstat, capture metrics)"
for sample in normal tumor; do
    f=${OUT}/04_bam_qc/${sample}_flagstat.txt
    [[ -s ${f} ]] && { echo "--- ${f#${OUT}/}"; head -13 ${f}; } || echo "--- MISSING: ${sample} flagstat"
    f=${OUT}/04_bam_qc/${sample}_hs_metrics.txt
    [[ -s ${f} ]] && { echo "--- ${f#${OUT}/}"; grep -A1 '^BAIT_SET' ${f}; } || echo "--- MISSING: ${sample} hs metrics"
done

echo; echo "########## 05 VARIANT CALLING"
show ${OUT}/05_variant_calling/variant_counts.txt \
     ${OUT}/05_variant_calling/filter_reasons_individual.tsv \
     ${OUT}/05_variant_calling/pass_variant_types.tsv \
     ${OUT}/05_variant_calling/read_support/tp53_candidate_read_support.tsv \
     ${OUT}/05_variant_calling/read_support/tumor_vaf_histogram.tsv

echo; echo "########## 06 ANNOTATION"
show ${OUT}/06_annotation/prioritised_summary.txt

echo; echo "########## 07 SIGNATURES"
show ${OUT}/07_signatures/reference_validation.txt \
     ${OUT}/07_signatures/HCC1395_sbs_counts_log.txt \
     ${OUT}/07_signatures/HCC1395_sbs6.tsv

echo; echo "########## 08 SIMULATION (mutations simulated per run)"
for n in 100 500 1000; do
    f=${OUT}/08_simulation/${n}/simulated.vcf
    [[ -s ${f} ]] && echo "${n}: $(grep -vc '^#' ${f}) mutations in simulated.vcf" || echo "${n}: MISSING"
done

echo; echo "########## 09 PRIORITISATION (HCC1395 and AD2881)"
for task in 0 1; do
    f=$(ls -t ${LOGS}/vep_prioritisation_*_${task}.out 2>/dev/null | head -1)
    [[ -n ${f} ]] && { echo "--- $(basename ${f})"; tail -7 ${f}; } || echo "--- MISSING: log for task ${task}"
done
show ${OUT}/09_prioritisation/HCC1395_cancer_gene_hits.txt \
     ${OUT}/09_prioritisation/AD2881_cancer_gene_hits.txt

echo; echo "########## 10 CNV"
show ${OUT}/10_cnv_calling/cnv_summary.txt
f=${OUT}/10_cnv_calling/cnv_genes.tsv
[[ -s ${f} ]] && echo "Genes in changed segments: $(($(wc -l < ${f}) - 1))"

echo; echo "########## 11 STRUCTURAL VARIANTS"
f=${OUT}/11_structural_variants/mantaray_run/results/variants/somaticSV.vcf.gz
if [[ -s ${f} ]]; then
    echo "--- Manta somatic SVs by type (all / PASS)"
    zcat ${f} | grep -v '^#' | grep -o 'SVTYPE=[A-Z]*' | sort | uniq -c
    zcat ${f} | grep -v '^#' | awk -F'\t' '$7 == "PASS"' | grep -o 'SVTYPE=[A-Z]*' | sort | uniq -c
else
    echo "--- MISSING: Manta somaticSV.vcf.gz"
fi
f=${OUT}/11_structural_variants/dellyjelly/AD2881.somatic.delly.bcf
if [[ -s ${f} ]]; then
    echo "--- Delly somatic SVs by type (all / PASS)"
    bcftools query -f '%SVTYPE\n' ${f} | sort | uniq -c
    bcftools query -i 'FILTER="PASS"' -f '%SVTYPE\n' ${f} | sort | uniq -c
else
    echo "--- MISSING: Delly somatic BCF"
fi
f=$(ls -t ${LOGS}/igv_sv_*.out 2>/dev/null | head -1)
[[ -n ${f} ]] && { echo "--- IGV slices log"; cat ${f}; } || echo "--- MISSING: IGV slices log"
} > ${REPORT} 2>&1

echo "Report numbers collected: ${REPORT}"
echo "Missing items: $(grep -c 'MISSING' ${REPORT})"
