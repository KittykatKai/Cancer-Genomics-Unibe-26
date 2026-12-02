#!/bin/bash
#SBATCH --job-name=cnvkit_results
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/cnvkit_results_%j.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/cnvkit_results_%j.err
#SBATCH --time=00:15:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Set paths
CNVKIT_TAR="/data/courses/cancergenomics/VAR_CALLING/resources/CNVkit_data/cnvkit.tar.gz"
OUTPUT_DIR="/data/users/ksales/cancer_genomics/output/10_cnv_calling"
CALLS="${OUTPUT_DIR}/cnvkit/tumor.rg.md.call.cns"
SEGMENTS="${OUTPUT_DIR}/cnv_segments.tsv"
GENES="${OUTPUT_DIR}/cnv_genes.tsv"
SUMMARY="${OUTPUT_DIR}/cnv_summary.txt"

mkdir -p "$OUTPUT_DIR"

# Unpack the course's precomputed CNVkit results (HCC1395 tumour vs normal, chr6 and chr17)
# The ._ files are macOS metadata, not results
tar -xzf ${CNVKIT_TAR} -C ${OUTPUT_DIR} --exclude='._*' --warning=no-unknown-keyword

# Check the called segments exist
if [[ ! -s ${CALLS} ]]; then
    echo "Missing CNVkit calls: ${CALLS}"
    exit 1
fi

# Segments whose called copy number is not 2 (columns found by name in the header)
awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i
              print "chromosome\tstart\tend\tsize_Mb\tlog2\tcn\tprobes\tstatus"; next }
    $col["cn"] != 2 {
        status = ($col["cn"] < 2) ? "loss" : "gain"
        if ($col["cn"] == 0) status = "deep loss"
        if ($col["cn"] >= 5) status = "amplification"
        printf "%s\t%s\t%s\t%.2f\t%s\t%s\t%s\t%s\n", $col["chromosome"], $col["start"], $col["end"],
            ($col["end"] - $col["start"]) / 1e6, $col["log2"], $col["cn"], $col["probes"], status
    }' ${CALLS} > ${SEGMENTS}

# One row per gene inside those segments (losses first)
echo -e "gene\tchromosome\tcn\tlog2" > ${GENES}
awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    $col["cn"] != 2 {
        n = split($col["gene"], g, ",")
        for (i = 1; i <= n; i++)
            if (g[i] != "-" && g[i] != "Antitarget" && !seen[g[i]]++)
                print g[i]"\t"$col["chromosome"]"\t"$col["cn"]"\t"$col["log2"]
    }' ${CALLS} | sort -t$'\t' -k3,3n -k1,1 >> ${GENES}

# Summary
{
    echo "Segments called: $(($(wc -l < ${CALLS}) - 1))"
    echo "Segments with copy number change: $(($(wc -l < ${SEGMENTS}) - 1))"
    echo "Genes in changed segments: $(($(wc -l < ${GENES}) - 1))"
    echo
    echo "Changed segments by type:"
    tail -n +2 ${SEGMENTS} | cut -f8 | sort | uniq -c
    echo
    echo "Copy number per chromosome (Mb at each copy number):"
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        { mb[$col["chromosome"]"\tcn="$col["cn"]] += ($col["end"] - $col["start"]) / 1e6 }
        END { for (k in mb) printf "%s\t%.1f Mb\n", k, mb[k] }' ${CALLS} | sort
    echo
    echo "Changed segments:"
    cat ${SEGMENTS}
} > ${SUMMARY}

cat ${SUMMARY}

echo "CNVkit results complete!"
echo "Plots: ${OUTPUT_DIR}/cnvkit/tumor.rg.md-scatter.png and tumor.rg.md-diagram.pdf"
