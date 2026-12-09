# Plots of the VEP output (guide section 11)
# Usage: Rscript plot_vep.R <vep_output.txt> <output.pdf>

library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)

vep_data <- read.table(args[1], header = FALSE, sep = "\t", comment.char = "#",
                       quote = "", fill = TRUE)
colnames(vep_data) <- c("Uploaded_variation", "Location", "Allele", "Gene",
  "Feature", "Feature_type", "Consequence", "cDNA_position", "CDS_position",
  "Protein_position", "Amino_acids", "Codons", "Existing_variation", "Extra")

# Pull a field out of the Extra column (NA when missing)
extract_field <- function(extra, field) {
  hit <- regexpr(paste0("(^|;)", field, "=[^;]+"), extra)
  out <- rep(NA_character_, length(extra))
  out[hit > 0] <- sub(".*=", "", regmatches(extra, hit))
  out
}

vep_data <- vep_data %>%
  separate(Location, into = c("chr", "position"), sep = ":", extra = "drop") %>%
  mutate(
    chr           = factor(chr, levels = unique(chr)),
    Consequence   = sub(",.*", "", Consequence),
    IMPACT        = extract_field(Extra, "IMPACT"),
    SYMBOL        = extract_field(Extra, "SYMBOL"),
    VARIANT_CLASS = extract_field(Extra, "VARIANT_CLASS"),
    BIOTYPE       = extract_field(Extra, "BIOTYPE"),
    ClinVar       = replace_na(extract_field(Extra, "ClinVar_CLNSIG"), "not in ClinVar")
  )

pdf(args[2], width = 9, height = 6)

# 1. Distribution of consequences
p <- ggplot(vep_data, aes(x = fct_infreq(Consequence))) +
  geom_bar() +
  coord_flip() +
  theme_minimal() +
  labs(title = "Distribution of Variant Consequences", x = "Consequence Type", y = "Count")
print(p)

# 2. Split by chromosome
print(p + facet_grid(~ chr))

# 3. Coloured by impact
print(ggplot(vep_data, aes(x = fct_infreq(Consequence), fill = IMPACT)) +
  geom_bar() +
  coord_flip() +
  theme_minimal() +
  scale_fill_brewer(palette = "Set1") +
  labs(title = "Variant Consequences by Impact", x = "Consequence Type", y = "Count") +
  theme(legend.position = "bottom"))

# 4. Variant classes
print(vep_data %>%
  count(VARIANT_CLASS) %>%
  ggplot(aes(x = reorder(VARIANT_CLASS, n), y = n)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Distribution of Variant Classes", x = "Variant Class", y = "Count"))

# 5. Biotypes
print(ggplot(vep_data, aes(x = fct_infreq(BIOTYPE))) +
  geom_bar(fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Distribution of Biotypes", x = "Biotype", y = "Count"))

# 6. ClinVar interpretations
print(ggplot(vep_data, aes(x = fct_infreq(ClinVar), fill = IMPACT)) +
  geom_bar() +
  coord_flip() +
  theme_minimal() +
  scale_fill_brewer(palette = "Set1") +
  labs(title = "ClinVar Interpretations", x = "ClinVar significance", y = "Count"))

dev.off()
