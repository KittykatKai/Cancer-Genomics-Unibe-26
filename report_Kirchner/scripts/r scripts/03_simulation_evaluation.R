# Evaluate the simulated VCFs from the cluster (guide 7.3 and 7.4)
# Expects input/from_cluster/08_simulation/<mix>/<n>/simulated_sbs96.tsv and truth.tsv

library(MutationalPatterns)
library(tidyverse)

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

sim_dir <- "input/from_cluster/08_simulation"
runs <- dirname(list.files(sim_dir, pattern = "^simulated_sbs96\\.tsv$",
                           recursive = TRUE, full.names = TRUE))
runs   # should list 12 folders (4 mixes x 100, 500, 1000)

# Same COSMIC version the profiles were exported from (00_export_cosmic.R)
cosmic <- get_known_signatures(muttype = "snv", source = "COSMIC",
                               genome = "GRCh38", incl_poss_artifacts = FALSE)

# get_known_signatures() returns no row names in some versions, so add the 96 channel
# labels in MutationalPatterns' standard order (substitution, then 5' base, then 3' base)
bases <- c("A", "C", "G", "T")
subs <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
rownames(cosmic) <- paste0(rep(rep(bases, each = 4), 6), "[", rep(subs, each = 16), "]",
                           rep(bases, 24))

evaluate_run <- function(run) {
  mut <- as.matrix(read.delim(file.path(run, "simulated_sbs96.tsv"),
                              row.names = 1, check.names = FALSE))
  mut <- mut[rownames(cosmic), , drop = FALSE]
  truth <- read.delim(file.path(run, "truth.tsv"), header = FALSE,
                      col.names = c("signature", "true_weight"))

  # Simulated profile vs the profile expected from the true mix
  expected <- cosmic[, truth$signature, drop = FALSE] %*% truth$true_weight

  fit_all <- fit_to_signatures(mut, cosmic)$contribution[, 1]
  fit_strict <- fit_to_signatures_strict(mut, cosmic, max_delta = 0.004)$fit_res$contribution[, 1]
  prop_all <- fit_all / sum(fit_all)
  prop_strict <- fit_strict / sum(fit_strict)

  # Every signature that is true or got at least 5% in either fit
  shown <- union(truth$signature, names(which(prop_all >= 0.05 | prop_strict >= 0.05)))
  true_w <- setNames(rep(0, length(shown)), shown)
  true_w[truth$signature] <- truth$true_weight

  tibble(
    mix           = basename(dirname(run)),
    mutations     = as.integer(basename(run)),
    snvs_counted  = sum(mut),
    cosine_expected = round(cos_sim_matrix(mut, expected)[1, 1], 3),
    signature     = shown,
    true_weight   = true_w[shown],
    fit_all       = round(prop_all[shown], 3),
    fit_strict    = round(prop_strict[shown], 3)
  )
}

evaluation <- map_dfr(runs, evaluate_run) |>
  arrange(mix, mutations, desc(true_weight))
print(evaluation, n = Inf)
write.table(evaluation, "results/simulation_evaluation.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Accuracy per run: share of mutations assigned to the wrong signatures (0 = perfect),
# and how many extra signatures got at least 5%
accuracy <- evaluation |>
  group_by(mix, mutations, cosine_expected) |>
  summarise(error_all    = round(sum(abs(fit_all - true_weight)) / 2, 3),
            error_strict = round(sum(abs(fit_strict - true_weight)) / 2, 3),
            false_signatures_strict = sum(true_weight == 0 & fit_strict >= 0.05),
            .groups = "drop")
print(accuracy, n = Inf)
write.table(accuracy, "results/simulation_accuracy.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# True vs fitted weights, one panel per mix, bars per mutation count
p_weights <- evaluation |>
  pivot_longer(c(true_weight, fit_strict), names_to = "source", values_to = "weight") |>
  mutate(source = recode(source, true_weight = "true", fit_strict = "strict fit"),
         mutations = factor(mutations)) |>
  ggplot(aes(x = signature, y = weight, fill = source)) +
  geom_col(position = "dodge") +
  facet_grid(mix ~ mutations, scales = "free_x") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Signature", y = "Proportion of mutations", fill = NULL,
       title = "True vs fitted signature weights by mix and number of mutations")
ggsave("figures/simulation_weights.pdf", p_weights, width = 12, height = 10)

# Error against number of mutations, one line per mix
p_error <- ggplot(accuracy, aes(x = mutations, y = error_strict, colour = mix)) +
  geom_line() +
  geom_point() +
  scale_x_continuous(breaks = c(100, 500, 1000)) +
  theme_minimal() +
  labs(x = "Simulated mutations", y = "Share of mutations misassigned (strict fit)",
       colour = "Mix", title = "Signature fitting accuracy improves with more mutations")
ggsave("figures/simulation_error.pdf", p_error, width = 8, height = 5)
