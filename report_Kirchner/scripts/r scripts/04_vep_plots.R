# Plots of the HCC1395 VEP annotation (variant calling guide, section 11)
# Expects input/from_cluster/06_annotation/vep_table.tsv (made by 13_vep_table.sh)

library(tidyverse)

dir.create("figures", showWarnings = FALSE)

vep_data <- read.delim("input/from_cluster/06_annotation/vep_table.tsv",
                       stringsAsFactors = FALSE, na.strings = "NA") |>
  mutate(chr = factor(chr, levels = unique(chr)),
         ClinVar = replace_na(ClinVar_CLNSIG, "not in ClinVar"))

# 1. Consequences
p1 <- ggplot(vep_data, aes(x = fct_infreq(Consequence))) +
  geom_bar() +
  coord_flip() +
  theme_minimal() +
  labs(title = "Distribution of Variant Consequences", x = "Consequence Type", y = "Count")
ggsave("figures/vep_consequences.pdf", p1, width = 8, height = 5)

# 2. Split by chromosome
ggsave("figures/vep_consequences_by_chr.pdf", p1 + facet_grid(~ chr), width = 10, height = 5)

# 3. Coloured by impact
p3 <- ggplot(vep_data, aes(x = fct_infreq(Consequence), fill = IMPACT)) +
  geom_bar() +
  coord_flip() +
  theme_minimal() +
  scale_fill_brewer(palette = "Set1") +
  labs(title = "Variant Consequences by Impact", x = "Consequence Type", y = "Count") +
  theme(legend.position = "bottom")
ggsave("figures/vep_consequences_by_impact.pdf", p3, width = 8, height = 6)

# 4. Variant classes
p4 <- ggplot(vep_data, aes(x = fct_infreq(VARIANT_CLASS))) +
  geom_bar(fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Distribution of Variant Classes", x = "Variant Class", y = "Count")
ggsave("figures/vep_variant_classes.pdf", p4, width = 7, height = 4)

# 5. Biotypes
p5 <- ggplot(vep_data, aes(x = fct_infreq(BIOTYPE))) +
  geom_bar(fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Distribution of Biotypes", x = "Biotype", y = "Count")
ggsave("figures/vep_biotypes.pdf", p5, width = 7, height = 4)

# 6. ClinVar interpretations
p6 <- ggplot(vep_data, aes(x = fct_infreq(ClinVar), fill = IMPACT)) +
  geom_bar() +
  coord_flip() +
  theme_minimal() +
  scale_fill_brewer(palette = "Set1") +
  labs(title = "ClinVar Interpretations", x = "ClinVar significance", y = "Count")
ggsave("figures/vep_clinvar.pdf", p6, width = 8, height = 5)

# Counts for the report
count(vep_data, IMPACT, sort = TRUE)
count(vep_data, Consequence, sort = TRUE)
