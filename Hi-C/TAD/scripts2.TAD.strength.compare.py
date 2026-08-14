# -*- coding: utf-8 -*-
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# ================= 1. Data Loading and Parameters =================
# Define file names
con_file = 'NC.CON_Full_Insulation_Table.tsv'
kd_file = 'NC.IAA_Full_Insulation_Table.tsv'

# Load data with dtype specified to avoid mixed types warning
df_con = pd.read_csv(con_file, sep='\t', dtype={'chrom': str, 'region': str})
df_kd = pd.read_csv(kd_file, sep='\t', dtype={'chrom': str, 'region': str})

# Set your target window size
target_window = 125000
score_col = f'log2_insulation_score_{target_window}'
strength_col = f'boundary_strength_{target_window}'
boundary_col = f'is_boundary_{target_window}'

# ================= 2. Prepare Data for Violin Plot =================
con_bnd = df_con[df_con[boundary_col] == True].copy()
kd_bnd = df_kd[df_kd[boundary_col] == True].copy()

# Assign group labels
con_bnd['Group'] = 'CON'
kd_bnd['Group'] = 'KD'

# Combine for plotting
combined_bnd = pd.concat([con_bnd, kd_bnd], ignore_index=True)

# ================= 3. Function for Meta-boundary Profile =================
def get_meta_profile(df, bnd_col, score_col, flank_bins=20):
    meta_profiles = []
    for chrom, group in df.groupby('chrom'):
        group = group.reset_index(drop=True)
        bnd_indices = group[group[bnd_col] == True].index
        
        for idx in bnd_indices:
            if (idx >= flank_bins) and (idx + flank_bins < len(group)):
                profile = group.loc[idx - flank_bins : idx + flank_bins, score_col].values
                meta_profiles.append(profile)
                
    meta_matrix = np.array(meta_profiles)
    mean_profile = np.nanmean(meta_matrix, axis=0)
    return mean_profile, len(meta_matrix)

# Calculate profiles for both groups
con_profile, con_n = get_meta_profile(df_con, boundary_col, score_col)
kd_profile, kd_n = get_meta_profile(df_kd, boundary_col, score_col)

# ================= 4. Plotting =================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# --- Left: Violin Plot ---
# Colors: Blue for CON, Red for KD
sns.violinplot(data=combined_bnd, x='Group', y=strength_col, ax=ax1, 
               palette=['#1f77b4', '#d62728'], inner="box")
ax1.set_title(f'Global Boundary Strength\n(Window: {target_window//1000}kb)')
ax1.set_ylabel('Boundary Strength')
ax1.grid(axis='y', linestyle='--', alpha=0.7)

# --- Right: Meta-boundary Profile ---
x_axis = np.arange(-20, 21)
ax2.plot(x_axis, con_profile, color='#1f77b4', linewidth=2, label=f'CON (n={con_n})')
ax2.plot(x_axis, kd_profile, color='#d62728', linewidth=2, label=f'KD (n={kd_n})')

ax2.axvline(0, color='black', linestyle='--', alpha=0.5)
ax2.set_title('Meta-boundary Insulation Profile')
ax2.set_xlabel('Distance from boundary (bins)')
ax2.set_ylabel('Mean log2(Insulation Score)')
ax2.legend(loc='lower right')
ax2.grid(True, linestyle=':', alpha=0.6)

plt.tight_layout()
plt.savefig('TAD_Comparison_CON_vs_KD.svg', bbox_inches='tight')

print(f"Comparison finished! Image saved as TAD_Comparison_CON_vs_KD.svg")
print(f"CON boundaries: {con_n} | KD boundaries: {kd_n}")