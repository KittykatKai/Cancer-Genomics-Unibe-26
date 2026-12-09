# Compare COSMIC fit of a simulated profile with the true signature mix
# Usage: Rscript evaluate_simulation.R <sim_sbs96.tsv> <truth.tsv> <output_prefix> <GRCh37|GRCh38>

suppressPackageStartupMessages(library(MutationalPatterns))
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
prefix <- args[3]
genome <- ifelse(length(args) >= 4, args[4], "GRCh38")

mut_matrix <- as.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))
truth <- read.delim(args[2], header = FALSE, col.names = c("signature", "true_weight"))

cosmic <- get_known_signatures(muttype = "snv", source = "COSMIC",
                               genome = genome, incl_poss_artifacts = TRUE)
mut_matrix <- mut_matrix[rownames(cosmic), , drop = FALSE]

# Expected profile from the true mix vs the simulated profile
expected <- cosmic[, truth$signature, drop = FALSE] %*% (truth$true_weight / sum(truth$true_weight))
cos_expected <- cos_sim_matrix(mut_matrix, expected)[1, 1]

# Fit (all signatures and strict)
fit_all <- fit_to_signatures(mut_matrix, cosmic)
fit_strict <- fit_to_signatures_strict(mut_matrix, cosmic, max_delta = 0.004)$fit_res

prop_all <- fit_all$contribution[, 1] / sum(fit_all$contribution[, 1])
prop_strict <- fit_strict$contribution[, 1] / sum(fit_strict$contribution[, 1])

# Table: true signatures plus anything the fit gave more than 5%
show <- union(truth$signature, names(which(prop_all > 0.05 | prop_strict > 0.05)))
result <- data.frame(
  signature = show,
  true_weight = ifelse(show %in% truth$signature, truth$true_weight[match(show, truth$signature)], 0),
  fitted_all = round(prop_all[show], 3),
  fitted_strict = round(prop_strict[show], 3)
)
write.table(result, paste0(prefix, "_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("Mutations simulated:", sum(mut_matrix), "\n")
cat("Cosine similarity simulated vs expected profile:", round(cos_expected, 3), "\n")
print(result, row.names = FALSE)

# Plot true vs fitted weights
long <- rbind(
  data.frame(signature = result$signature, method = "true", weight = result$true_weight),
  data.frame(signature = result$signature, method = "fit (all)", weight = result$fitted_all),
  data.frame(signature = result$signature, method = "fit (strict)", weight = result$fitted_strict)
)
p <- ggplot(long, aes(x = signature, y = weight, fill = method)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(title = paste("True vs fitted signature weights,", sum(mut_matrix), "mutations"),
       x = "Signature", y = "Proportion of mutations")
ggsave(paste0(prefix, "_comparison.pdf"), p, width = 8, height = 4)
