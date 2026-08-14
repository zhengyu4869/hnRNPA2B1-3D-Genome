#!/usr/bin/env bash
set -euo pipefail

# Quality control for paired-end RNA-seq FASTQ files.
# Usage: bash 01_fastqc.sh <fastq_dir> <output_dir> [threads]

FASTQ_DIR=${1:-fastq}
OUT_DIR=${2:-fastqc_results}
THREADS=${3:-12}

SAMPLES=(
  A2B1.CON.SH.rep1
  A2B1.CON.SH.rep2
  A2B1.KD1.rep1
  A2B1.KD1.rep2
  A2B1.KD2.rep1
  A2B1.KD2.rep2
)

mkdir -p "$OUT_DIR"

for sample in "${SAMPLES[@]}"; do
  fastqc -q -t "$THREADS" -o "$OUT_DIR" \
    "$FASTQ_DIR/${sample}.R1.fastq.gz" \
    "$FASTQ_DIR/${sample}.R2.fastq.gz"
done
