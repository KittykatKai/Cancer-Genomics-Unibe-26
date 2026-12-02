# SBS6 and SBS96 bar plots
# Usage: Rscript plot_sbs.R <sbs6.tsv> <sbs96.tsv> <output_prefix>

library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
sbs6 <- read.delim(args[1], check.names = FALSE)
sbs96 <- read.delim(args[2], check.names = FALSE)
prefix <- args[3]

sample_name <- colnames(sbs6)[2]
colnames(sbs6)[2] <- "count"
colnames(sbs96)[2] <- "count"

colours <- c("C>A" = "#1f77b4", "C>G" = "#ff7f0e", "C>T" = "#2ca02c",
             "T>A" = "#d62728", "T>C" = "#9467bd", "T>G" = "#8c564b")

# 6 channels
sbs6$channel <- factor(sbs6$channel, levels = sbs6$channel)
p6 <- ggplot(sbs6, aes(x = channel, y = count, fill = channel)) +
  geom_col() +
  scale_fill_manual(values = colours, guide = "none") +
  theme_minimal() +
  labs(title = paste("6-channel mutational spectrum:", sample_name),
       x = "Substitution class", y = "Mutation counts")
ggsave(paste0(prefix, "_sbs6.pdf"), p6, width = 7, height = 4)

# 96 channels, one panel per substitution class
sbs96$sub <- substr(sbs96$channel, 3, 5)
sbs96$context <- paste0(substr(sbs96$channel, 1, 1), substr(sbs96$channel, 3, 3), substr(sbs96$channel, 7, 7))
sbs96$channel <- factor(sbs96$channel, levels = sbs96$channel)
p96 <- ggplot(sbs96, aes(x = channel, y = count, fill = sub)) +
  geom_col() +
  facet_grid(~ sub, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = setNames(sbs96$context, sbs96$channel)) +
  scale_fill_manual(values = colours, guide = "none") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, size = 5, vjust = 0.5, family = "mono"),
        panel.grid.major.x = element_blank()) +
  labs(title = paste("96-channel mutational spectrum:", sample_name),
       x = "Trinucleotide context", y = "Mutation counts")
ggsave(paste0(prefix, "_sbs96.pdf"), p96, width = 14, height = 4)
