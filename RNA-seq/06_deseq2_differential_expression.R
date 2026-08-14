#!/usr/bin/env Rscript

# Differential expression analysis with DESeq2.
# Control: A2B1.CON.SH.rep1/rep2
# Knockdown: A2B1.KD1.rep1/rep2 and A2B1.KD2.rep1/rep2
# DEG threshold used in the manuscript: |log2FC| > 1 and adjusted P < 0.05.
# Usage: Rscript 06_deseq2_differential_expression.R A2B1.KD.counts.csv output_dir

suppressPackageStartupMessages({
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[1] else "A2B1.KD.counts.csv"
out_dir <- if (length(args) >= 2) args[2] else "DESeq2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

count_df <- read.csv(input_file, row.names = 1, check.names = FALSE)
count_mat <- as.matrix(round(count_df))
storage.mode(count_mat) <- "integer"

expected_samples <- c(
  "A2B1.CON.SH.rep1", "A2B1.CON.SH.rep2",
  "A2B1.KD1.rep1", "A2B1.KD1.rep2",
  "A2B1.KD2.rep1", "A2B1.KD2.rep2"
)
count_mat <- count_mat[, expected_samples, drop = FALSE]

coldata <- data.frame(
  condition = factor(
    c("Control", "Control", "Knockdown", "Knockdown", "Knockdown", "Knockdown"),
    levels = c("Control", "Knockdown")
  ),
  row.names = expected_samples
)

dds <- DESeqDataSetFromMatrix(countData = count_mat, colData = coldata, design = ~ condition)
dds <- dds[rowSums(counts(dds)) > 1, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Knockdown", "Control"))
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

res_df$change <- "Not_significant"
res_df$change[!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange > 1] <- "Up"
res_df$change[!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Down"

norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$gene_id <- rownames(norm_counts)

write.csv(res_df, file.path(out_dir, "A2B1.KD.DESeq2_results.csv"), row.names = FALSE, quote = FALSE)
write.csv(norm_counts, file.path(out_dir, "A2B1.KD.DESeq2_normalized_counts.csv"), row.names = FALSE, quote = FALSE)
write.csv(subset(res_df, change == "Up"), file.path(out_dir, "A2B1.KD.DEG_up.csv"), row.names = FALSE, quote = FALSE)
write.csv(subset(res_df, change == "Down"), file.path(out_dir, "A2B1.KD.DEG_down.csv"), row.names = FALSE, quote = FALSE)

cat("Upregulated genes:", sum(res_df$change == "Up"), "\n")
cat("Downregulated genes:", sum(res_df$change == "Down"), "\n")
