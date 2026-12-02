# Mutational signatures with MutationalPatterns
# Part 1: load SNVs from the 9 cancer VCFs and build the 96 channel matrix

# Run these installs ONCE in the console, not every time you source the script
# install.packages(c("BiocManager", "tidyverse"))
# BiocManager::install("MutationalPatterns")
# BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")

library(MutationalPatterns)
library(tidyverse)

# Reference genome
ref_genome <- "BSgenome.Hsapiens.UCSC.hg19"
library(ref_genome, character.only = TRUE)

# Load SNVs --------------------------------------------------------------

# Point to the course data, not the package example data.
# If you copied the files to your own machine, change this path.
vcf_dir <- "/data/courses/cancergenomics/2026/mutational_signatures/input"

vcf_files <- list.files(vcf_dir,
                        pattern = "\\.vcf(\\.gz)?$",
                        full.names = TRUE)
vcf_files   # check you see 9 files

# Take sample names from the file names so they always match the files
sample_names <- basename(vcf_files) |>
  str_remove("\\.vcf(\\.gz)?$")
sample_names

# predefined_dbs_mbs is an ARGUMENT of read_vcfs_as_granges().
# TRUE means neighbouring SNVs are kept as separate SNVs instead of
# being merged into double/multi base substitutions.
# type = "snv" (the default) keeps only single nucleotide variants.
grl <- read_vcfs_as_granges(vcf_files,
                            sample_names,
                            ref_genome,
                            type = "snv",
                            predefined_dbs_mbs = TRUE)

# Read the warnings (optional task)
warnings()

grl            # a GRangesList, one GRanges per sample
lengths(grl)   # number of SNVs per sample

# Look at the mutations ----------------------------------------------------

# One sample is enough to see what is happening
muts_raw <- mutations_from_vcf(grl[[1]])  # as written in the VCF, e.g. "G>T"
muts_std <- mut_type(grl[[1]])            # standardised, e.g. "C>A"

head(data.frame(raw = muts_raw, standardised = muts_std), 20)

# 12 raw substitution types collapse into 6 standardised types
table(muts_raw)
table(muts_std)

# Trinucleotide context around each mutation
head(mut_context(grl[[1]], ref_genome))

# Counts of the 6 base substitution types per sample
type_occ <- mut_type_occurrences(grl, ref_genome)
type_occ
plot_spectrum(type_occ, CT = TRUE)  # CT = TRUE splits C>T at CpG sites

# 96 channel mutation matrix --------------------------------------------------

mut_mat <- mut_matrix(vcf_list = grl, ref_genome = ref_genome)

dim(mut_mat)     # should be 96 rows x 9 columns
head(mut_mat)

plot_96_profile(mut_mat)
