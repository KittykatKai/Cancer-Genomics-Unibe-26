#!/bin/bash
# Trinucleotide context and SBS6 / SBS96 counts for one VCF
# Usage: bash sbs_counts.sh <input.vcf(.gz)> <reference.fa> <output_prefix> <sample_name>

set -euo pipefail

VCF=$1
REF=$2
PREFIX=$3
NAME=${4:-sample}

# Keep SNVs only (single base REF and ALT) that passed filters
zcat -f ${VCF} \
    | awk -F'\t' '!/^#/ && length($4) == 1 && length($5) == 1 && $2 > 1 && ($7 == "PASS" || $7 == ".") {
          print $1"\t"$2"\t"toupper($4)"\t"toupper($5) }' \
    > ${PREFIX}_snvs.tsv

if [[ ! -s ${PREFIX}_snvs.tsv ]]; then
    echo "No SNVs found in ${VCF}"
    exit 1
fi

# One samtools region per mutation: pos-1 to pos+1
awk -F'\t' '{print $1":"$2-1"-"$2+1}' ${PREFIX}_snvs.tsv > ${PREFIX}_regions.txt
samtools faidx -r ${PREFIX}_regions.txt ${REF} > ${PREFIX}_contexts.fa

# Pair each mutation with its context: CHROM POS REF ALT TRINUC
awk -F'\t' 'NR == FNR { if (/^>/) k = substr($0, 2); else seq[k] = seq[k] toupper($0); next }
    { k = $1":"$2-1"-"$2+1; print $0"\t"((k in seq) ? seq[k] : "NNN") }' \
    ${PREFIX}_contexts.fa ${PREFIX}_snvs.tsv \
    | awk 'BEGIN {print "CHROM\tPOS\tREF\tALT\tTRINUC"} {print}' > ${PREFIX}_mutations.tsv

# Count SBS6 and SBS96 channels (pyrimidine convention, reverse complement purines)
awk -F'\t' -v name=${NAME} -v out6=${PREFIX}_sbs6.tsv -v out96=${PREFIX}_sbs96.tsv '
    BEGIN {
        comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
        split("C>A C>G C>T T>A T>C T>G", subs, " ")
        split("A C G T", bases, " ")
    }
    NR > 1 {
        ref = $3; alt = $4; ctx = $5
        if (substr(ctx, 2, 1) != ref) { mismatch++; next }
        if (ref == "C" || ref == "T") {
            r = ref; a = alt; l = substr(ctx, 1, 1); rt = substr(ctx, 3, 1)
        } else {
            r = comp[ref]; a = comp[alt]; l = comp[substr(ctx, 3, 1)]; rt = comp[substr(ctx, 1, 1)]
        }
        if (!(l in comp) || !(rt in comp) || !(a in comp)) { skipped++; next }
        c6[r">"a]++
        c96[l"["r">"a"]"rt]++
        used++
    }
    END {
        print "channel\t"name > out6
        for (s = 1; s <= 6; s++) print subs[s]"\t"(c6[subs[s]] + 0) > out6
        print "channel\t"name > out96
        for (s = 1; s <= 6; s++)
            for (i = 1; i <= 4; i++)
                for (j = 1; j <= 4; j++) {
                    lab = bases[i]"["subs[s]"]"bases[j]
                    print lab"\t"(c96[lab] + 0) > out96
                }
        printf "SNVs counted: %d\nCentre base did not match REF: %d\nSkipped (N in context): %d\n", used, mismatch, skipped
    }' ${PREFIX}_mutations.tsv | tee ${PREFIX}_sbs_counts_log.txt

rm ${PREFIX}_snvs.tsv ${PREFIX}_regions.txt ${PREFIX}_contexts.fa
