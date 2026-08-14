# RNA-seq analysis

This directory contains the RNA-seq analysis scripts used for the hnRNPA2B1 knockdown study in HeLa S3 cells.

## Samples

- Control: `A2B1.CON.SH.rep1`, `A2B1.CON.SH.rep2`
- hnRNPA2B1 knockdown: `A2B1.KD1.rep1`, `A2B1.KD1.rep2`, `A2B1.KD2.rep1`, `A2B1.KD2.rep2`

## Workflow

1. `01_fastqc.sh` — FASTQ quality control with FastQC.
2. `02_hisat2_mapping.sh` — alignment to hg38 with HISAT2, BAM sorting/indexing, and optional RPKM-normalized bigWig generation.
3. `03_featurecounts.sh` — gene-level quantification with featureCounts.
4. `04_build_count_matrix_and_fpkm.R` — count-matrix construction and FPKM calculation from the featureCounts output.
5. `05_sample_correlation_and_pca.R` — Pearson sample correlation and PCA based on log2(FPKM + 1).
6. `06_deseq2_differential_expression.R` — DESeq2 analysis comparing the combined knockdown group with control. Significant DEGs are defined as `|log2FC| > 1` and adjusted `P < 0.05`.
7. `07_volcano_and_deg_heatmap.R` — volcano plot and DEG heatmap.
8. `08_go_kegg_enrichment.R` — GO and KEGG enrichment using `clusterProfiler`.

## Required software

Command-line tools:

- FastQC
- HISAT2
- SAMtools
- Subread/featureCounts
- deepTools (only for optional bigWig generation)

R/Bioconductor packages:

- DESeq2
- data.table
- ggplot2
- ggrepel
- pheatmap
- svglite
- clusterProfiler
- enrichplot
- org.Hs.eg.db

## Notes

- The scripts use relative/input arguments rather than the original local server and Windows paths.
- Only scripts relevant to the HeLa S3 hnRNPA2B1 knockdown RNA-seq dataset are included here. Scripts from unrelated AID/IAA, Tetrahymena, or older S12/S56 workflows were intentionally excluded.
- The HISAT2 option `-5 10`, paired-end featureCounts mode (`-p`), and the DEG threshold (`|log2FC| > 1`, adjusted `P < 0.05`) were retained from the analysis scripts used for this study.
- `08_go_kegg_enrichment.R` assumes that the gene identifiers in the DESeq2 output are human gene symbols. If a different identifier type was used, change the `fromType` setting accordingly.
