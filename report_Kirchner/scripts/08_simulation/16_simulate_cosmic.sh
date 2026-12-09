#!/bin/bash
#SBATCH --job-name=simulate_cosmic
#SBATCH --output=/data/users/ksales/cancer_genomics/logs/simulate_cosmic_%A_%a.out
#SBATCH --error=/data/users/ksales/cancer_genomics/logs/simulate_cosmic_%A_%a.err
#SBATCH --time=01:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --array=0-2
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kai.sales@students.unibe.ch

set -euo pipefail

# Load module
module load SAMtools/1.13-GCC-10.3.0

# Set paths
PROJECT_DIR="/data/users/ksales/cancer_genomics"
SCRIPT_DIR="${PROJECT_DIR}/scripts/helpers"
REF="/data/courses/cancergenomics/VAR_CALLING/reference/ref_genome.fa"
INTERVALS="/data/courses/cancergenomics/VAR_CALLING/reference/exome_regions.bed.interval_list"
COSMIC_DIR="${PROJECT_DIR}/data/cosmic"

# Simulation settings (change these to explore mixes and noise)
SIGNATURES="SBS1,SBS7c"
WEIGHTS="0.7,0.3"
N_SITES=200000
SEED=42

# Array of mutation counts
mutation_counts=(
    100
    500
    1000
)

# Get mutation count for array
N_MUT=${mutation_counts[$SLURM_ARRAY_TASK_ID]}

OUTPUT_DIR="${PROJECT_DIR}/output/08_simulation/${N_MUT}"
mkdir -p "$OUTPUT_DIR"

# Step 1: exonic BED (0-based) from the interval list, only chromosomes in the reference
if [[ ! -s ${REF}.fai ]]; then
    echo "Missing reference index: ${REF}.fai"
    exit 1
fi
awk -F'\t' 'NR == FNR {chrom[$1] = 1; next} !/^@/ && ($1 in chrom) {print $1"\t"$2-1"\t"$3}' \
    ${REF}.fai ${INTERVALS} > ${OUTPUT_DIR}/exome_regions.bed

# Step 2: random exonic positions, written as pos-1 to pos+1 for samtools
awk -F'\t' -v n=${N_SITES} -v seed=${SEED} '
    { s[NR] = $2; e[NR] = $3; c[NR] = $1; total += $3 - $2; cum[NR] = total }
    END {
        srand(seed)
        for (i = 1; i <= n; i++) {
            r = int(rand() * total)
            lo = 1; hi = NR
            while (lo < hi) { mid = int((lo + hi) / 2); if (cum[mid] > r) hi = mid; else lo = mid + 1 }
            pos = e[lo] - (cum[lo] - r) + 1
            if (pos > 1) print c[lo]":"pos-1"-"pos+1
        }
    }' ${OUTPUT_DIR}/exome_regions.bed | sort -u > ${OUTPUT_DIR}/random_regions.txt

# Step 3: trinucleotide context for each position (chrom, pos, context)
samtools faidx -r ${OUTPUT_DIR}/random_regions.txt ${REF} \
    | awk '/^>/ {split(substr($0, 2), a, /[:-]/); chrom = a[1]; pos = a[2] + 1; next}
           { ctx = toupper($0); if (ctx ~ /^[ACGT]{3}$/) print chrom"\t"pos"\t"ctx }' \
    > ${OUTPUT_DIR}/random_sites.tsv

# Step 4 and 5: COSMIC profiles as two-column files (channel, probability) in data/cosmic
# Make them locally with export_cosmic.R and copy them to the cluster
IFS=',' read -r -a sig_names <<< "${SIGNATURES}"
for sig in "${sig_names[@]}"; do
    if [[ ! -s ${COSMIC_DIR}/${sig}.txt ]]; then
        echo "Missing COSMIC profile: ${COSMIC_DIR}/${sig}.txt"
        exit 1
    fi
done

# Mix the signatures with the chosen weights (each profile normalised to 1)
IFS=',' read -r -a sig_weights <<< "${WEIGHTS}"
for i in "${!sig_names[@]}"; do
    awk -F'\t' -v w=${sig_weights[$i]} '$1 ~ /\[/ {n++; p[n] = $2; ch[n] = $1; sum += $2}
        END {for (j = 1; j <= n; j++) print ch[j]"\t"w * p[j] / sum}' \
        ${COSMIC_DIR}/${sig_names[$i]}.txt
done | awk -F'\t' '!($1 in p) {order[++n] = $1} {p[$1] += $2}
        END {for (j = 1; j <= n; j++) print order[j]"\t"p[order[j]]}' \
    > ${OUTPUT_DIR}/mixed_profile.tsv

# Ground truth for the evaluation
paste <(tr ',' '\n' <<< "${SIGNATURES}") <(tr ',' '\n' <<< "${WEIGHTS}") > ${OUTPUT_DIR}/truth.tsv

# Step 6: draw mutations from the mixed profile and place them on matching sites
# Sites are matched on the pyrimidine context, then REF/ALT written on the forward strand
awk -F'\t' -v n=${N_MUT} -v seed=${SEED} '
    BEGIN { comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A" }
    NR == FNR { k++; ch[k] = $1; cum += $2; cp[k] = cum; next }
    {
        t = $3; m = substr(t, 2, 1)
        if (m == "C" || m == "T") key = t
        else key = comp[substr(t, 3, 1)] comp[m] comp[substr(t, 1, 1)]
        ns[key]++; sc[key, ns[key]] = $1; sp[key, ns[key]] = $2; sm[key, ns[key]] = m
    }
    END {
        srand(seed + n)
        while (made < n && tries < n * 100) {
            tries++
            r = rand() * cum
            for (i = 1; i < k; i++) if (r <= cp[i]) break
            c = ch[i]
            key = substr(c, 1, 1) substr(c, 3, 1) substr(c, 7, 1)
            alt = substr(c, 5, 1)
            if (!(key in ns)) { missing[c]++; continue }
            j = int(rand() * ns[key]) + 1
            id = sc[key, j]":"sp[key, j]
            if (id in used) continue
            used[id] = 1
            ref = sm[key, j]
            if (ref != substr(c, 3, 1)) alt = comp[alt]
            print sc[key, j]"\t"sp[key, j]"\t.\t"ref"\t"alt"\t.\tPASS\t."
            made++
        }
        for (c in missing) print "No site with context for " c " (" missing[c] " draws)" > "/dev/stderr"
        print "Simulated " made " mutations" > "/dev/stderr"
    }' ${OUTPUT_DIR}/mixed_profile.tsv ${OUTPUT_DIR}/random_sites.tsv \
    | sort -k1,1V -k2,2n > ${OUTPUT_DIR}/body.tmp

# Write the VCF
{
    echo "##fileformat=VCFv4.2"
    echo "##source=MutSigSimulator"
    echo "##simulation=${SIGNATURES} weights ${WEIGHTS}, ${N_MUT} mutations, seed ${SEED}"
    printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    cat ${OUTPUT_DIR}/body.tmp
} > ${OUTPUT_DIR}/simulated.vcf
rm ${OUTPUT_DIR}/body.tmp

# SBS96 profile of the simulated VCF (plot and evaluate locally with plot_sbs.R and evaluate_simulation.R)
bash ${SCRIPT_DIR}/sbs_counts.sh ${OUTPUT_DIR}/simulated.vcf ${REF} ${OUTPUT_DIR}/simulated sim_${N_MUT}

echo "COSMIC simulation with ${N_MUT} mutations complete!"
