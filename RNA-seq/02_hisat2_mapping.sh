#!/usr/bin/env bash
set -euo pipefail

# HISAT2 mapping of paired-end RNA-seq reads to hg38.
# The original analysis trimmed 10 nt from the 5' end using HISAT2 -5 10.
# Usage: bash 02_hisat2_mapping.sh <hisat2_index_prefix> <fastq_dir> <bam_dir> [threads] [bigwig_dir]

HISAT2_INDEX=${1:?Please provide the HISAT2 hg38 index prefix}
FASTQ_DIR=${2:-fastq}
BAM_DIR=${3:-hisat2}
THREADS=${4:-12}
BIGWIG_DIR=${5:-bigwig}

SAMPLES=(
  A2B1.CON.SH.rep1
  A2B1.CON.SH.rep2
  A2B1.KD1.rep1
  A2B1.KD1.rep2
  A2B1.KD2.rep1
  A2B1.KD2.rep2
)

mkdir -p "$BAM_DIR" "$BIGWIG_DIR"

for sample in "${SAMPLES[@]}"; do
  hisat2 -p "$THREADS" -5 10 -x "$HISAT2_INDEX" \
    -1 "$FASTQ_DIR/${sample}.R1.fastq.gz" \
    -2 "$FASTQ_DIR/${sample}.R2.fastq.gz" \
    -S "$BAM_DIR/${sample}.hisat2.hg38.sam"

  samtools sort -@ "$THREADS" \
    -o "$BAM_DIR/${sample}.hisat2.hg38.bam" \
    "$BAM_DIR/${sample}.hisat2.hg38.sam"
  samtools index "$BAM_DIR/${sample}.hisat2.hg38.bam"
  rm -f "$BAM_DIR/${sample}.hisat2.hg38.sam"

  # Optional genome-browser track used in the original workflow.
  bamCoverage \
    --bam "$BAM_DIR/${sample}.hisat2.hg38.bam" \
    --normalizeUsing RPKM \
    --outFileName "$BIGWIG_DIR/${sample}.RPKM.bigwig" \
    -p "$THREADS"
done
