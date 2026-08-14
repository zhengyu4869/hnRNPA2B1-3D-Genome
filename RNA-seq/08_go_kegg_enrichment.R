#!/usr/bin/env Rscript

# GO and KEGG enrichment analysis for significantly differentially expressed genes.
# This script assumes that gene_id contains human gene symbols (SYMBOL).
# Usage: Rscript 08_go_kegg_enrichment.R DESeq2/A2B1.KD.DESeq2_results.csv output_dir

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
res_file <- if (length(args) >= 1) args[1] else "DESeq2/A2B1.KD.DESeq2_results.csv"
out_dir <- if (length(args) >= 2) args[2] else "enrichment"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- read.csv(res_file, check.names = FALSE)
deg_symbols <- unique(res$gene_id[res$change %in% c("Up", "Down")])

id_map <- bitr(
  deg_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
entrez <- unique(id_map$ENTREZID)

kegg <- enrichKEGG(
  gene = entrez,
  organism = "hsa",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

go <- enrichGO(
  gene = entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

write.csv(as.data.frame(go), file.path(out_dir, "GO_enrichment.csv"), row.names = FALSE)
write.csv(as.data.frame(kegg), file.path(out_dir, "KEGG_enrichment.csv"), row.names = FALSE)

if (nrow(as.data.frame(go)) > 0) {
  p_go <- dotplot(go, showCategory = 20, split = "ONTOLOGY") +
    facet_grid(ONTOLOGY ~ ., scales = "free")
  ggsave(file.path(out_dir, "GO_dotplot.svg"), p_go, width = 8, height = 10)
}

if (nrow(as.data.frame(kegg)) > 0) {
  p_kegg <- dotplot(kegg, showCategory = 20)
  ggsave(file.path(out_dir, "KEGG_dotplot.svg"), p_kegg, width = 8, height = 7)
}
