#!/bin/bash

# 1. Define input files and output prefix
CON_FILE="A2B1.CON.merge.ds.cispairs_eigs.cis.vecs.tsv"
KD_FILE="A2B1.KD.merge.ds.cispairs_eigs.cis.vecs.tsv"
PREFIX="CON_KD.50kb"

echo "Step 1: Robustly merging files..."
# Extract Chr, Start, End, CON_E1 (cols 1,2,3,9) and KD_E1 (col 9) separately, then paste
paste <(awk -F'\t' 'BEGIN {OFS="\t"} {print $1, $2, $3, $9}' "$CON_FILE") \
      <(awk -F'\t' 'BEGIN {OFS="\t"} {print $9}' "$KD_FILE") > "${PREFIX}.E1.raw.tsv"

echo "Step 2: Filtering out NaN and empty values..."
# Add header and keep only rows where both E1 values are valid numbers
awk -F'\t' 'BEGIN {OFS="\t"} 
NR==1 {print "Chr", "Start", "End", "CON_E1", "KD_E1"; next} 
{
    # Check if cols 4 and 5 are not empty and not "NaN" (case-insensitive)
    if ($4 != "" && $5 != "" && toupper($4) != "NAN" && toupper($5) != "NAN") {
        print $0
    }
}' "${PREFIX}.E1.raw.tsv" > "${PREFIX}.E1.filtered.tsv"

echo "Step 3: Generating AA, AB, BA, BB compartment switch files..."
# Generate the BED files (keeping the header for each)
awk -F'\t' 'BEGIN {OFS="\t"} NR==1 || ($4 > 0 && $5 > 0)' "${PREFIX}.E1.filtered.tsv" > "${PREFIX}.AA.bed"
awk -F'\t' 'BEGIN {OFS="\t"} NR==1 || ($4 > 0 && $5 < 0)' "${PREFIX}.E1.filtered.tsv" > "${PREFIX}.AB.bed"
awk -F'\t' 'BEGIN {OFS="\t"} NR==1 || ($4 < 0 && $5 > 0)' "${PREFIX}.E1.filtered.tsv" > "${PREFIX}.BA.bed"
awk -F'\t' 'BEGIN {OFS="\t"} NR==1 || ($4 < 0 && $5 < 0)' "${PREFIX}.E1.filtered.tsv" > "${PREFIX}.BB.bed"

# Clean up the intermediate raw file
rm "${PREFIX}.E1.raw.tsv"

echo "Processing complete! Your filtered A/B switch BED files are ready."