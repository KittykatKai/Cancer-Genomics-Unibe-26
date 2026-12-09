# Export COSMIC SBS profiles for the simulation on the cluster (guide 7.2, steps 4 and 5)
# Writes two-column files (channel, probability) to input/cosmic/, one per signature.
# Copy the input/cosmic/ folder to /data/users/ksales/cancer_genomics/data/cosmic on the cluster.

library(MutationalPatterns)

# The simulation uses the hg38 course reference, so take the GRCh38 versions
cosmic <- get_known_signatures(muttype = "snv", source = "COSMIC",
                               genome = "GRCh38", incl_poss_artifacts = FALSE)

# get_known_signatures() returns no row names in some versions, so add the 96 channel
# labels in MutationalPatterns' standard order (substitution, then 5' base, then 3' base)
bases <- c("A", "C", "G", "T")
subs <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
rownames(cosmic) <- paste0(rep(rep(bases, each = 4), 6), "[", rep(subs, each = 16), "]",
                           rep(bases, 24))

signatures <- c("SBS1", "SBS7c", "SBS5", "SBS13")

dir.create("input/cosmic", showWarnings = FALSE, recursive = TRUE)
for (sig in signatures) {
  write.table(data.frame(channel = rownames(cosmic), probability = cosmic[, sig]),
              file.path("input/cosmic", paste0(sig, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

list.files("input/cosmic")
head(read.delim("input/cosmic/SBS1.txt", header = FALSE))
