# Mutational signatures with MutationalPatterns
# Part 2: de novo extraction, COSMIC fitting and overfitting checks (guide sections 5 and 6)
# Uses the same 9 VCFs as mutational_signatures.R (part 1)

# Run these installs ONCE in the console, not every time you source the script
# install.packages("NMF")          # needed for de novo extraction
# BiocManager::install("MutationalPatterns")
# BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")

library(MutationalPatterns)
library(tidyverse)
library(NMF)

ref_genome <- "BSgenome.Hsapiens.UCSC.hg19"
library(ref_genome, character.only = TRUE)

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Load SNVs and build the 96 channel matrix (as in part 1) -----------------

vcf_files <- list.files("input", pattern = "\\.vcf(\\.gz)?$", full.names = TRUE)
sample_names <- basename(vcf_files) |> str_remove("\\.vcf(\\.gz)?$")

grl <- read_vcfs_as_granges(vcf_files, sample_names, ref_genome,
                            type = "snv", predefined_dbs_mbs = TRUE)
mut_mat <- mut_matrix(vcf_list = grl, ref_genome = ref_genome)

# Save the profiles for the report
type_occ <- mut_type_occurrences(grl, ref_genome)
ggsave("figures/sbs6_spectrum.pdf", plot_spectrum(type_occ, CT = TRUE, by = sample_names),
       width = 12, height = 8)
ggsave("figures/sbs96_profiles.pdf", plot_96_profile(mut_mat),
       width = 12, height = 2 * ncol(mut_mat))
write.table(mut_mat, "results/sbs96_matrix.tsv", sep = "\t", quote = FALSE, col.names = NA)

snv_counts <- colSums(mut_mat)
snv_counts

# De novo extraction (guide 5) --------------------------------------------

# 1. Choose the number of signatures: run NMF for a range of ranks and look for the
#    rank where the cophenetic correlation starts to drop (pseudocount avoids zeros)
ranks <- 2:5
estimate <- nmf(mut_mat + 0.0001, rank = ranks, method = "brunet",
                nrun = 10, seed = 123456, .opt = "v")
pdf("figures/nmf_rank_estimate.pdf", width = 8, height = 6)
plot(estimate)
dev.off()

# 2. Extract signatures at the chosen rank (change after looking at the plot)
chosen_rank <- 4
nmf_res <- extract_signatures(mut_mat, rank = chosen_rank, nrun = 50, single_core = TRUE)
colnames(nmf_res$signatures) <- paste0("Signature_", LETTERS[1:chosen_rank])
rownames(nmf_res$contribution) <- paste0("Signature_", LETTERS[1:chosen_rank])

ggsave("figures/denovo_signatures.pdf", plot_96_profile(nmf_res$signatures, condensed = TRUE),
       width = 12, height = 2 * chosen_rank)
ggsave("figures/denovo_contribution.pdf",
       plot_contribution(nmf_res$contribution, nmf_res$signatures, mode = "relative"),
       width = 10, height = 6)

# 3. Which COSMIC signature does each de novo signature look like?
cosmic <- get_known_signatures(muttype = "snv", source = "COSMIC",
                               genome = "GRCh37", incl_poss_artifacts = FALSE)

# get_known_signatures() returns no row names in some versions; the channels are in the
# same order as mut_matrix(), so take the labels from it
rownames(cosmic) <- rownames(mut_mat)
cos_denovo <- cos_sim_matrix(nmf_res$signatures, cosmic)
denovo_match <- tibble(
  signature   = rownames(cos_denovo),
  best_cosmic = colnames(cos_denovo)[apply(cos_denovo, 1, which.max)],
  cosine      = round(apply(cos_denovo, 1, max), 3)
)
denovo_match
write.table(denovo_match, "results/denovo_vs_cosmic.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Fit to COSMIC (guide 5) -----------------------------------------------------

# Plain fit uses all signatures; strict fit removes signatures that barely improve
# the reconstruction, which limits overfitting
fit_all <- fit_to_signatures(mut_mat, cosmic)
strict_refit <- fit_to_signatures_strict(mut_mat, cosmic, max_delta = 0.004)
fit_strict <- strict_refit$fit_res

write.table(fit_all$contribution, "results/cosmic_contribution_all.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(fit_strict$contribution, "results/cosmic_contribution_strict.tsv",
            sep = "\t", quote = FALSE, col.names = NA)

used <- fit_strict$contribution[rowSums(fit_strict$contribution) > 0, , drop = FALSE]
ggsave("figures/cosmic_contribution_strict.pdf",
       plot_contribution(used, mode = "relative"), width = 10, height = 6)
ggsave("figures/cosmic_contribution_strict_absolute.pdf",
       plot_contribution(used, mode = "absolute"), width = 10, height = 6)
ggsave("figures/original_vs_reconstructed.pdf",
       plot_original_vs_reconstructed(mut_mat, fit_strict$reconstructed, y_intercept = 0.95),
       width = 8, height = 6)

# Overfitting checks (guide 6) ---------------------------------------------------

# For each sample: number of signatures, low exposures (< 5% of the sample's SNVs),
# reconstruction quality, and the three largest strict exposures
top3 <- function(x) {
  p <- sort(x[x > 0] / sum(x), decreasing = TRUE)[1:min(3, sum(x > 0))]
  paste0(names(p), " ", round(100 * p), "%", collapse = ", ")
}
fit_quality <- tibble(
  sample           = colnames(mut_mat),
  snvs             = colSums(mut_mat),
  signatures_all   = colSums(fit_all$contribution > 0),
  signatures_strict = colSums(fit_strict$contribution > 0),
  low_exposures_all = colSums(sweep(fit_all$contribution, 2, colSums(mut_mat), "/") > 0 &
                              sweep(fit_all$contribution, 2, colSums(mut_mat), "/") < 0.05),
  cosine_all       = round(diag(cos_sim_matrix(mut_mat, fit_all$reconstructed)), 3),
  cosine_strict    = round(diag(cos_sim_matrix(mut_mat, fit_strict$reconstructed)), 3),
  top_strict       = apply(fit_strict$contribution, 2, top3)
)
print(fit_quality, width = Inf)
write.table(fit_quality, "results/fit_quality.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

sessionInfo()
