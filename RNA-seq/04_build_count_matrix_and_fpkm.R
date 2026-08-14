#!/usr/bin/env Rscript

# Build the count matrix from featureCounts output and calculate FPKM values.
# Usage: Rscript 04_build_count_matrix_and_fpkm.R A2B1.KD.featureCounts.txt output_prefix

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[1] else "A2B1.KD.featureCounts.txt"
prefix <- if (length(args) >= 2) args[2] else "A2B1.KD"

fc <- fread(input_file, header = TRUE, data.table = FALSE, skip = 1)
rownames(fc) <- fc$Geneid

sample_names <- c(
  "A2B1.CON.SH.rep1", "A2B1.CON.SH.rep2",
  "A2B1.KD1.rep1", "A2B1.KD1.rep2",
  "A2B1.KD2.rep1", "A2B1.KD2.rep2"
)

if (ncol(fc) < 12) {
  stop("Expected a featureCounts table with six sample columns.")
}

counts <- fc[, 7:12, drop = FALSE]
colnames(counts) <- sample_names

# FPKM = fragments / (gene length in kb) / (library size in millions)
gene_length_bp <- fc$Length
names(gene_length_bp) <- fc$Geneid

counts_to_fpkm <- function(x, gene_length_bp) {
  library_size_million <- sum(x) / 1e6
  fpm <- x / library_size_million
  fpm / (gene_length_bp / 1000)
}

fpkm <- as.data.frame(apply(counts, 2, counts_to_fpkm, gene_length_bp = gene_length_bp))
rownames(fpkm) <- rownames(counts)

write.csv(counts, paste0(prefix, ".counts.csv"), quote = FALSE)
write.csv(fpkm, paste0(prefix, ".FPKM.csv"), quote = FALSE)
