#!/usr/bin/env Rscript

# Sample-level RNA-seq correlation and PCA based on log2(FPKM + 1).
# Usage: Rscript 05_sample_correlation_and_pca.R A2B1.KD.FPKM.csv output_dir

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[1] else "A2B1.KD.FPKM.csv"
out_dir <- if (length(args) >= 2) args[2] else "RNA_QC"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

x <- read.csv(input_file, row.names = 1, check.names = FALSE)

# Preserve the filtering rule used in the original analysis.
x <- x[rowSums(x) >= 10, , drop = FALSE]
x_log2 <- log2(x + 1)

# Pearson sample correlation
sample_cor <- cor(x_log2, method = "pearson")
svg(file.path(out_dir, "sample_correlation_heatmap.svg"), width = 8, height = 8)
pheatmap(
  sample_cor,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  display_numbers = round(sample_cor, 2),
  border_color = NA,
  fontsize_number = 8,
  angle_col = 45,
  main = "RNA-seq sample correlation"
)
dev.off()

# PCA
pca <- prcomp(t(x_log2), center = TRUE, scale. = FALSE)
variance_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

pca_df <- data.frame(
  Sample = rownames(pca$x),
  Group = ifelse(grepl("CON\\.SH", rownames(pca$x)), "Control", "Knockdown"),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  check.names = FALSE
)

p <- ggplot(pca_df, aes(PC1, PC2, label = Sample, shape = Group)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3.5, max.overlaps = Inf) +
  labs(
    x = paste0("PC1 (", variance_pct[1], "%)"),
    y = paste0("PC2 (", variance_pct[2], "%)"),
    title = "RNA-seq sample PCA"
  ) +
  theme_classic(base_size = 12)

ggsave(file.path(out_dir, "sample_PCA.svg"), p, width = 7, height = 6)
write.csv(pca_df, file.path(out_dir, "sample_PCA_coordinates.csv"), row.names = FALSE)
