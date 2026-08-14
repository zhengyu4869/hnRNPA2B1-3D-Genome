# -*- coding: utf-8 -*-
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# ================= 1. Data Loading and Parameters =================
ins_df = pd.read_csv('CON_Full_Insulation_Table.tsv', sep='\t', dtype={'chrom': str, 'region': str})


# Set your target window size here
target_window = 125000
score_col = f'log2_insulation_score_{target_window}'
strength_col = f'boundary_strength_{target_window}'
boundary_col = f'is_boundary_{target_window}'

boundaries_df = ins_df[ins_df[boundary_col] == True].copy()

# ================= 2. Plot Boundary Strength Distribution =================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

sns.violinplot(y=boundaries_df[strength_col], ax=ax1, color="skyblue", inner="box")
ax1.set_title(f'Global Boundary Strength Distribution\n(Window: {target_window//1000}kb)')
ax1.set_ylabel('Boundary Strength')
ax1.grid(axis='y', linestyle='--', alpha=0.7)

# ================= 3. Plot Meta-boundary Profile =================
flank_bins = 20  
meta_profiles = []

for chrom, group in ins_df.groupby('chrom'):
    group = group.reset_index(drop=True)
    bnd_indices = group[group[boundary_col] == True].index
    
    for idx in bnd_indices:
        if (idx >= flank_bins) and (idx + flank_bins < len(group)):
            profile = group.loc[idx - flank_bins : idx + flank_bins, score_col].values
            meta_profiles.append(profile)

meta_matrix = np.array(meta_profiles)
mean_profile = np.nanmean(meta_matrix, axis=0)

x_axis = np.arange(-flank_bins, flank_bins + 1)

ax2.plot(x_axis, mean_profile, color='red', linewidth=2)
ax2.axvline(0, color='black', linestyle='--', alpha=0.5)
ax2.set_title(f'Meta-boundary Insulation Profile\n(n={len(meta_matrix)} boundaries)')
ax2.set_xlabel('Distance from boundary (bins)')
ax2.set_ylabel('Mean log2(Insulation Score)')
ax2.grid(True, linestyle=':', alpha=0.6)

plt.tight_layout()
plt.savefig('Global_TAD_Strength_Evaluation.svg', bbox_inches='tight')
print(f"Evaluation finished! Profile aligned for {len(meta_matrix)} valid boundaries. Saved as Global_TAD_Strength_Evaluation.svg")