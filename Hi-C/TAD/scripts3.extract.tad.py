# -*- coding: utf-8 -*-
import pandas as pd

def extract_tads(ins_file, out_bed, window=125000):
    # Load data
    df = pd.read_csv(ins_file, sep='\t', dtype={'chrom': str}, low_memory=False)
    
    # Extract strong boundaries
    bnd = df[df[f'is_boundary_{window}'] == True]
    
    tads = []
    for chrom, group in bnd.groupby('chrom'):
        # Calculate the midpoint of each boundary
        mids = group[['start', 'end']].mean(axis=1).astype(int).values
        mids = sorted(mids)
        
        # A TAD is defined as the interval between two adjacent boundary midpoints
        for i in range(len(mids) - 1):
            t_start = mids[i]
            t_end = mids[i+1]
            size = t_end - t_start
            
            # Filter standard mammalian TAD sizes (100kb to 2Mb)
            if 100000 <= size <= 2000000:
                tads.append([chrom, t_start, t_end])
                
    tad_df = pd.DataFrame(tads)
    tad_df.to_csv(out_bed, sep='\t', header=False, index=False)
    print(f"Extracted {len(tad_df)} TADs. Saved to {out_bed}")

# Run extraction for both conditions
print("Processing CON...")
extract_tads('CON_Full_Insulation_Table.tsv', 'CON.TADs.bed')

print("Processing KD...")
extract_tads('KD_Full_Insulation_Table.tsv', 'KD.TADs.bed')

print("Processing CON...")
extract_tads('NC.CON_Full_Insulation_Table.tsv', 'NC.CON.TADs.bed')

print("Processing KD...")
extract_tads('NC.IAA_Full_Insulation_Table.tsv', 'NC.IAA_TADs.bed')