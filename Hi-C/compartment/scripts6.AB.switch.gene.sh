#!/bin/bash

# =================================================================
# Input Files Definition
# =================================================================
GTF_FILE="hg38.refGene.gtf"          # Transcriptome GTF file
RAW_SWITCH_BED="CON_KD.50kb.BA.bed"  # Raw switch BED file

# Temporary and Output Files
switch_BED="temp_clean_switch.bed"
GENE_BED="temp_converted_gene.bed"
PROM_GB_BED="temp_promoter_genebody.bed"
PROM_ONLY_BED="temp_promoter_2kb.bed"
RESULT_A="overlap_promoter_plus_genebody.bed"
RESULT_B="overlap_promoter_NOT_body.bed"

# =================================================================
# Step 0: Clean BED file and fix 'chr' prefix
# =================================================================
echo "Step 0: Checking and formatting the input BED file..."

if [ ! -f "$RAW_SWITCH_BED" ]; then
    echo "ERROR: Cannot find $RAW_SWITCH_BED!"
    exit 1
fi

# Clean CR characters, force TABs, and smartly add 'chr' prefix if missing
cat "$RAW_SWITCH_BED" | tr -d '\r' | awk 'BEGIN{OFS="\t"} {
    if ($2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/) {
        # Add 'chr' prefix if column 1 does not start with 'chr'
        if ($1 !~ /^chr/) {
            $1 = "chr" $1
        } else {
            $1 = $1 # Force awk to rebuild the line with tabs
        }
        print $0
    }
}' > $switch_BED

# =================================================================
# Main Pipeline
# =================================================================
echo "Step 1: Converting GTF to BED and extracting TSS..."

awk -F '\t' 'BEGIN {OFS="\t"} $3 == "transcript" {
    gene_id = "Unknown";
    if ($9 ~ /gene_name "[^"]+"/) {
        match($9, /gene_name "([^"]+)"/, a);
        gene_id = a[1];
    } else if ($9 ~ /gene_id "[^"]+"/) {
        match($9, /gene_id "([^"]+)"/, a);
        gene_id = a[1];
    }
    print $1, $4-1, $5, gene_id, ".", $7
}' $GTF_FILE | sort -k1,1 -k2,2n > $GENE_BED

# Generate Promoter + Gene Body (TSS-2kb to TTS)
awk -F '\t' 'BEGIN {OFS="\t"} {
    if ($6 == "+") {
        start = $2 - 2000; if (start < 0) start = 0;
        print $1, start, $3, $4, $5, $6
    } else if ($6 == "-") {
        end = $3 + 2000;
        print $1, $2, end, $4, $5, $6
    }
}' $GENE_BED > $PROM_GB_BED

# Generate Promoter Only (TSS +/- 2kb)
awk -F '\t' 'BEGIN {OFS="\t"} {
    if ($6 == "+") {
        start = $2 - 2000; if (start < 0) start = 0;
        end = $2 + 2000;
        print $1, start, end, $4, $5, $6
    } else if ($6 == "-") {
        start = $3 - 2000; if (start < 0) start = 0;
        end = $3 + 2000;
        print $1, start, end, $4, $5, $6
    }
}' $GENE_BED > $PROM_ONLY_BED

echo "Step 2: Calculating Task A (Promoter + Gene Body overlap)..."
bedtools intersect -a $PROM_GB_BED -b $switch_BED -wa -u > $RESULT_A

echo "Step 3: Calculating Task B (Promoter ONLY overlap)..."
bedtools intersect -a $PROM_ONLY_BED -b $switch_BED -wa -u | cut -f4 | LC_ALL=C sort -u > id_prom_overlap.txt
bedtools intersect -a $GENE_BED -b $switch_BED -wa -u | cut -f4 | LC_ALL=C sort -u > id_body_overlap.txt

LC_ALL=C comm -23 id_prom_overlap.txt id_body_overlap.txt > id_only_promoter.txt

awk 'NR==FNR {ids[$1]; next} $4 in ids' id_only_promoter.txt $GENE_BED > $RESULT_B

# =================================================================
# Cleanup
# =================================================================
rm $switch_BED $GENE_BED $PROM_GB_BED $PROM_ONLY_BED id_prom_overlap.txt id_body_overlap.txt id_only_promoter.txt

echo "SUCCESS! Analysis completed."
echo "Result A saved to: $RESULT_A"
echo "Result B saved to: $RESULT_B"