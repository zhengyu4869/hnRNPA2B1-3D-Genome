#!/bin/bash

# ==========================================
# 1. Define input files (Change these for CON or KD accordingly)
# ==========================================
FILE_5KB="A2B1.CON.merge.ds.cispairs.mcool_mustache_loops_5kb.tsv"
FILE_10KB="A2B1.CON.merge.ds.cispairs.mcool_mustache_loops_10kb.tsv"
FILE_25KB="A2B1.CON.merge.ds.cispairs.mcool_mustache_loops_25kb.tsv"
FINAL_OUTPUT="CON.master_loops_merged.tsv"

# ==========================================
# 2. Separate headers and raw data to prevent bedtools crash
# ==========================================
echo "Extracting headers and raw numerical data..."
# Save the header from the 5kb file
head -n 1 $FILE_5KB > header.txt

# Use 'tail -n +2' to skip the 1st line (header) and extract only data
tail -n +2 $FILE_5KB > data_5kb.tsv
tail -n +2 $FILE_10KB > data_10kb.tsv
tail -n +2 $FILE_25KB > data_25kb.tsv

# ==========================================
# 3. Initialize master pool with 5kb data
# ==========================================
echo "Initializing: Using 5kb loops as the baseline..."
cat data_5kb.tsv > master_pool.tsv

# ==========================================
# 4. Filter 10kb loops and add to the pool
# ==========================================
echo "Comparing: Extracting unique 10kb loops..."
bedtools pairtopair \
  -a data_10kb.tsv \
  -b master_pool.tsv \
  -type notboth \
  -slop 10000 > unique_10kb.tsv

cat unique_10kb.tsv >> master_pool.tsv

# ==========================================
# 5. Filter 25kb loops and add to the pool
# ==========================================
echo "Comparing: Extracting unique 25kb loops..."
bedtools pairtopair \
  -a data_25kb.tsv \
  -b master_pool.tsv \
  -type notboth \
  -slop 25000 > unique_25kb.tsv

cat unique_25kb.tsv >> master_pool.tsv

# ==========================================
# 6. Cleanup, Sort and restore the header
# ==========================================
echo "Merge complete! Sorting and restoring header..."
# Sort numerically by chrom1, start1, chrom2, start2
sort -k1,1 -k2,2n -k4,4 -k5,5n master_pool.tsv > sorted_master_pool.tsv

# Staple the header back on top of the sorted data
cat header.txt sorted_master_pool.tsv > $FINAL_OUTPUT

# Remove all temporary processing files
rm header.txt data_5kb.tsv data_10kb.tsv data_25kb.tsv master_pool.tsv unique_10kb.tsv unique_25kb.tsv sorted_master_pool.tsv

echo "Successfully merged! Final output: $FINAL_OUTPUT"