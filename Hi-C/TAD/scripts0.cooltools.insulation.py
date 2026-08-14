# -*- coding: utf-8 -*-
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import cooler
import cooltools
from cooltools import insulation
import bioframe
from matplotlib.ticker import EngFormatter
from matplotlib.colors import LogNorm
from mpl_toolkits.axes_grid1 import make_axes_locatable

# ================= configuration =================
# 1. Ensure resolution matches the variable
cool_file = 'A2B1.NC.IAA.merge.ds.cispairs.mcool'
res_str = '25000'  
clr = cooler.Cooler(f'{cool_file}::/resolutions/{res_str}')
resolution = clr.binsize

# 2. Define insulation windows 
windows = [5*resolution, 10*resolution, 25*resolution]
# =================================================

# Calculate Insulation Score
insulation_table = insulation(clr, windows, verbose=True)

# Plotting helper function
def pcolormesh_45deg(ax, matrix_c, start=0, resolution=1, *args, **kwargs):
    start_pos_vector = [start + resolution * i for i in range(len(matrix_c) + 1)]
    import itertools
    n = matrix_c.shape[0]
    t = np.array([[1, 0.5], [-1, 0.5]])
    matrix_a = np.dot(np.array([(i[1], i[0])
                                for i in itertools.product(start_pos_vector[::-1],
                                                           start_pos_vector)]), t)
    x = matrix_a[:, 1].reshape(n + 1, n + 1)
    y = matrix_a[:, 0].reshape(n + 1, n + 1)
    im = ax.pcolormesh(x, y, np.flipud(matrix_c), *args, **kwargs)
    im.set_rasterized(True)
    return im

bp_formatter = EngFormatter('b')
def format_ticks(ax, x=True, y=True, rotate=True):
    if y: ax.yaxis.set_major_formatter(bp_formatter)
    if x:
        ax.xaxis.set_major_formatter(bp_formatter)
        ax.xaxis.tick_bottom()
    if rotate: ax.tick_params(axis='x', rotation=45)

# Plotting region setup 
plt.rcParams['font.size'] = 12
start = 45_500_000
end = start + 4_000_000  
region = ('2', start, end)
norm = LogNorm(vmax=0.1, vmin=0.001)

# Fetch matrix data
data = clr.matrix(balance=True).fetch(region)

# Create figure
f, ax = plt.subplots(figsize=(18, 10))
im = pcolormesh_45deg(ax, data, start=region[1], resolution=resolution, norm=norm, cmap='YlOrRd')

# Set triangular heatmap appearance
ax.set_aspect(0.5)
ax.set_ylim(0, (end - start) // 5) 
format_ticks(ax, rotate=False)
ax.xaxis.set_visible(False)

# Add colorbar
divider = make_axes_locatable(ax)
cax = divider.append_axes("right", size="1%", pad=0.1)
plt.colorbar(im, cax=cax, label='Balanced Counts')

# Extract Insulation data for the region
insul_region = bioframe.select(insulation_table, region)

# Add Insulation Score track
ins_ax = divider.append_axes("bottom", size="40%", pad=0.2, sharex=ax)
window_to_plot = windows[0] 

# Plot curves for different windows
colors = ['#1f77b4', '#ff7f0e', '#2ca02c']
for i, w in enumerate(windows):
    ins_ax.plot(insul_region[['start', 'end']].mean(axis=1),
                insul_region[f'log2_insulation_score_{w}'], 
                label=f'Window {w//1000}kb', color=colors[i])

# Mark strong boundaries
boundaries = insul_region[~np.isnan(insul_region[f'boundary_strength_{window_to_plot}'])]
strong_b = boundaries[boundaries[f'is_boundary_{window_to_plot}']]

ins_ax.scatter(strong_b[['start', 'end']].mean(axis=1),
               strong_b[f'log2_insulation_score_{window_to_plot}'], 
               color='red', label='Strong boundaries', zorder=5)

ins_ax.set_ylabel('log2(Insulation)')
ins_ax.legend(loc='upper right', ncol=2)
ins_ax.axhline(0, color='grey', lw=1, ls='--')

format_ticks(ins_ax, y=False, rotate=False)
ax.set_xlim(region[1], region[2])

# Save figure
plt.savefig('NC.IAA_TAD_Insulation_Final.svg', bbox_inches='tight')
# plt.show() # Disabled to prevent GUI errors on headless servers

# ================= File Saving =================
target_w = windows[0]
strong_df = insulation_table[insulation_table[f'is_boundary_{target_w}']]
weak_df = insulation_table[(~insulation_table[f'is_boundary_{target_w}']) & 
                           (~np.isnan(insulation_table[f'boundary_strength_{target_w}']))]

strong_df[['chrom', 'start', 'end']].to_csv(f'NC.IAA.Strong_Boundaries_{target_w}.bed', sep='\t', index=False, header=False)
weak_df[['chrom', 'start', 'end']].to_csv(f'NC.IAA_Weak.Boundaries_{target_w}.bed', sep='\t', index=False, header=False)
insulation_table.to_csv('NC.IAA_Full_Insulation_Table.tsv', sep='\t', index=False)

print("Analysis finished. SVG and BED files saved.")