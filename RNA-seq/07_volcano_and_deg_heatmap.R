#!/usr/bin/env Rscript

# Volcano plot and DEG expression heatmap.
# Usage: Rscript 07_volcano_and_deg_heatmap.R DESeq2/A2B1.KD.DESeq2_results.csv A2B1.KD.FPKM.csv output_dir

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
res_file <- if (length(args) >= 1) args[1] else "DESeq2/A2B1.KD.DESeq2_results.csv"
fpkm_file <- if (length(args) >= 2) args[2] else "A2B1.KD.FPKM.csv"
out_dir <- if (length(args) >= 3) args[3] else "DEG_plots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- read.csv(res_file, check.names = FALSE)
res$change <- factor(res$change, levels = c("Up", "Down", "Not_significant"))

# Avoid infinite values for genes with NA/zero adjusted P values.
res$minus_log10_padj <- -log10(pmax(res$padj, .Machine$double.xmin))

p_volcano <- ggplot(res, aes(log2FoldChange, minus_log10_padj, shape = change)) +
  geom_point(alpha = 0.65, size = 1.2, na.rm = TRUE) +
  geom_vline(xintercept = c(-1, 1), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  labs(x = "log2 fold change", y = "-log10 adjusted P", shape = NULL) +
  theme_classic(base_size = 12)

ggsave(file.path(out_dir, "DEG_volcano.svg"), p_volcano, width = 7, height = 6)

fpkm <- read.csv(fpkm_file, row.names = 1, check.names = FALSE)
deg_ids <- res$gene_id[res$change %in% c("Up", "Down")]
deg_ids <- intersect(deg_ids, rownames(fpkm))

if (length(deg_ids) > 1) {
  mat <- log2(fpkm[deg_ids, , drop = FALSE] + 1)
  svg(file.path(out_dir, "DEG_heatmap.svg"), width = 7, height = 9)
  pheatmap(
    mat,
    scale = "row",
    show_rownames = FALSE,
    cluster_cols = TRUE,
    border_color = NA,
    main = "Differentially expressed genes"
  )
  dev.off()
}
