# software packages
install.packages(c("BiocManager", "tidyverse"))
BiocManager::install("MutationalPatterns")
library(MutationalPatterns)
library(tidyverse)

# reference genome packages (ing BSgenome format)
# list all available genomes and filter for human annotations
genomes = BSgenome::available.genomes()
genomes[grepl("sapiens", genomes)]

# NOTE: these data packages are rather large (~1GB)
BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
BiocManager::install("BSgenome.Hsapiens.UCSC.hg38")


#Reference Genome
ref_genome <- "BSgenome.Hsapiens.UCSC.hg19"
library(ref_genome, character.only = TRUE)

#Load SNVs
vcf_dir <- "/Users/kaifrances/Cancergaynomics/input"

vcf_files <- list.files(vcf_dir,
                        pattern = "\\.vcf(\\.gz)?$",
                        full.names = TRUE)
vcf_files

sample_names <- basename(vcf_files) |>
  str_remove("\\.vcf(\\.gz)?$")
sample_names

grl <- read_vcfs_as_granges(vcf_files, sample_names,
                            ref_genome,
                            type = "snv",
                            predefined_dbs_mbs = TRUE)

# Mutations 
muts_raw <- mutations_from_vcf(grl[[1]])
muts_std <- mut_type(grl[[1]])

head(data.frame(raw = muts_raw, standardised = muts_std), 20)

table(muts_raw)
table(muts_std)

head(mut_context(grl[[1]], ref_genome))

type_occ <- mut_type_occurrences(grl, ref_genome)
type_occ
plot_spectrum(type_occ, CT = TRUE)

# 96 channel mutation matrix

mut_mat <- mut_matrix(vcf_list = grl, ref_genome = ref_genome)

dim(mut_mat)
head(mut_mat)

plot_96_profile(mut_mat)