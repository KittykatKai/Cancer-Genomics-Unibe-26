# Fit an SBS96 profile to COSMIC v3.2 signatures with MutationalPatterns
# Usage: Rscript fit_cosmic_signatures.R <sbs96.tsv> <output_prefix> <GRCh37|GRCh38>

suppressPackageStartupMessages(library(MutationalPatterns))
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
prefix <- args[2]
genome <- ifelse(length(args) >= 3, args[3], "GRCh38")

# Read the 96-channel table (channels as rows, samples as columns)
mut_matrix <- as.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))

# COSMIC reference signatures, rows put in the same order as the matrix
cosmic <- get_known_signatures(muttype = "snv", source = "COSMIC",
                               genome = genome, incl_poss_artifacts = FALSE)
mut_matrix <- mut_matrix[rownames(cosmic), , drop = FALSE]

# Plain fit (all signatures) and strict fit (drops signatures that barely help, less overfitting)
fit_res <- fit_to_signatures(mut_matrix, cosmic)
strict <- fit_to_signatures_strict(mut_matrix, cosmic, max_delta = 0.004)
strict_res <- strict$fit_res

# Exposures
write.table(fit_res$contribution, paste0(prefix, "_contribution_all.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(strict_res$contribution, paste0(prefix, "_contribution_strict.tsv"), sep = "\t", quote = FALSE, col.names = NA)

# Reconstruction quality (cosine similarity, 1 = perfect)
cos_all <- diag(cos_sim_matrix(mut_matrix, fit_res$reconstructed))
cos_strict <- diag(cos_sim_matrix(mut_matrix, strict_res$reconstructed))
cat("Mutations:", colSums(mut_matrix), "\n")
cat("Cosine similarity, all signatures:", round(cos_all, 3), "\n")
cat("Cosine similarity, strict fit:", round(cos_strict, 3), "\n")
cat("Signatures used (strict):", rownames(strict_res$contribution)[rowSums(strict_res$contribution) > 0], "\n")

# Plots
used <- strict_res$contribution[rowSums(strict_res$contribution) > 0, , drop = FALSE]
pdf(paste0(prefix, "_cosmic_fit.pdf"), width = 12, height = 6)
print(plot_96_profile(mut_matrix))
print(plot_contribution(used, mode = "absolute") + ggtitle("Strict fit: signature exposures"))
print(plot_original_vs_reconstructed(mut_matrix, strict_res$reconstructed, y_intercept = 0.95))
print(plot_compare_profiles(mut_matrix[, 1], strict_res$reconstructed[, 1],
                            profile_names = c("Original", "Reconstructed")))
dev.off()
