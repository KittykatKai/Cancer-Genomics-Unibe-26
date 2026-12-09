# Write COSMIC SBS96 profiles as two-column files (channel, probability)
# Usage: Rscript export_cosmic.R <GRCh37|GRCh38> <output_dir> <SBS1,SBS7c,...>

suppressPackageStartupMessages(library(MutationalPatterns))

args <- commandArgs(trailingOnly = TRUE)
genome <- args[1]
out_dir <- args[2]
signatures <- strsplit(args[3], ",")[[1]]

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cosmic <- get_known_signatures(muttype = "snv", source = "COSMIC",
                               genome = genome, incl_poss_artifacts = TRUE)

for (sig in signatures) {
  if (!sig %in% colnames(cosmic)) stop("Signature not found in COSMIC: ", sig)
  write.table(data.frame(channel = rownames(cosmic), probability = cosmic[, sig]),
              file.path(out_dir, paste0(sig, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
