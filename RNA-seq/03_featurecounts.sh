#!/usr/bin/env bash
set -euo pipefail

# Gene-level quantification with featureCounts for paired-end RNA-seq.
# Usage: bash 03_featurecounts.sh <hg38_gtf> <bam_dir> <output_file> [threads]

GTF=${1:?Please provide the hg38 GTF annotation file}
BAM_DIR=${2:-hisat2}
OUT_FILE=${3:-A2B1.KD.featureCounts.txt}
THREADS=${4:-24}

featureCounts -p -T "$THREADS" -a "$GTF" -o "$OUT_FILE" \
  "$BAM_DIR"/A2B1.CON.SH.rep1.hisat2.hg38.bam \
  "$BAM_DIR"/A2B1.CON.SH.rep2.hisat2.hg38.bam \
  "$BAM_DIR"/A2B1.KD1.rep1.hisat2.hg38.bam \
  "$BAM_DIR"/A2B1.KD1.rep2.hisat2.hg38.bam \
  "$BAM_DIR"/A2B1.KD2.rep1.hisat2.hg38.bam \
  "$BAM_DIR"/A2B1.KD2.rep2.hisat2.hg38.bam
