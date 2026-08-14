import cooler
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
import matplotlib.ticker as ticker
import pyBigWig
import argparse

# ================= Helper Functions =================

def get_valid_chrom(query_chrom, avail_chroms):
    """Robust chromosome name matching to handle '1' vs 'chr1' discrepancies."""
    query_chrom = str(query_chrom)
    avail_chroms_str = [str(x) for x in avail_chroms]
    if query_chrom in avail_chroms_str:
        return query_chrom
    if f"chr{query_chrom}" in avail_chroms_str:
        return f"chr{query_chrom}"
    if query_chrom.startswith("chr") and query_chrom[3:] in avail_chroms_str:
        return query_chrom[3:]
    return query_chrom

# ================= Data Extraction =================

def get_matrix(cool_path, chrom, start, end, data_type='balance'):
    """Extract observed matrix directly (raw or balanced)."""
    clr = cooler.Cooler(cool_path)
    use_balance = True if data_type == 'balance' else False
    
    # Force cast to float to prevent "cannot convert float NaN to integer" error
    mat = clr.matrix(balance=use_balance, sparse=False).fetch(f'{chrom}:{start}-{end}').astype(float)
    
    # Check if ICE balancing heavily masked the data (sparse regions)
    if use_balance:
        valid_bal_ratio = np.count_nonzero(~np.isnan(mat)) / (mat.size + 1e-9)
        if valid_bal_ratio < 0.05:
            # Also cast to float if falling back to raw data
            mat_raw = clr.matrix(balance=False, sparse=False).fetch(f'{chrom}:{start}-{end}').astype(float)
            if np.sum(mat_raw) > 0:
                print(f"INFO: ICE balanced matrix is heavily masked for {chrom}:{start}-{end}. Falling back to RAW counts.")
                mat = mat_raw

    mat = np.nan_to_num(mat)
    
    # Keep only upper triangle and mask zeros
    mat = np.triu(mat)
    # Since mat is guaranteed to be float, assigning np.nan is safe
    mat[np.isnan(mat) | (mat == 0) | np.isinf(mat)] = np.nan
    return mat

# ================= Plotting Functions =================

def create_rotated_mesh(n, start, resolution):
    i, j = np.indices((n + 1, n + 1))
    X = start + (j + i) / 2.0 * resolution
    Y = (j - i) / 2.0 * resolution
    return X, Y

def plot_butterfly_hic(ax, mat_top, mat_bottom, start, end, resolution, max_y=None, cmap='YlOrRd', vmax=0.05):
    n = mat_top.shape[0]
    X, Y = create_rotated_mesh(n, start, resolution)
    
    # Use vmin=1e-4 for log scale to avoid log(0) issues
    norm = LogNorm(vmin=1e-4, vmax=vmax)
    
    mat_top_masked = np.ma.masked_invalid(mat_top)
    mat_bot_masked = np.ma.masked_invalid(mat_bottom)
    
    # 【修改点 1】：在这里加入 rasterized=True 
    im_top = ax.pcolormesh(X, Y, mat_top_masked, cmap=cmap, norm=norm, rasterized=True)
    im_bottom = ax.pcolormesh(X, -Y, mat_bot_masked, cmap=cmap, norm=norm, rasterized=True)
    
    ax.axhline(0, color='black', linewidth=1.5)
    ax.set_xlim(start, end)
    ax.set_ylim(-max_y if max_y else -(end - start)/2, max_y if max_y else (end - start)/2)
    
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    return im_top

def plot_triangle_hic(ax, mat, start, end, resolution, max_y=None, cmap='RdBu_r', limit=2.0):
    n = mat.shape[0]
    X, Y = create_rotated_mesh(n, start, resolution)
    norm = TwoSlopeNorm(vcenter=0, vmin=-limit, vmax=limit)
    
    mat_masked = np.ma.masked_invalid(mat)
    
    # 【修改点 2】：在这里加入 rasterized=True
    im = ax.pcolormesh(X, Y, mat_masked, cmap=cmap, norm=norm, rasterized=True)
    
    ax.axhline(0, color='black', linewidth=1.5)
    ax.set_xlim(start, end)
    ax.set_ylim(0, max_y if max_y else (end - start)/2)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    return im

def add_tad_triangles(ax, tad_file, chrom, start, end, direction='top', color='black', label=None, linestyle='-'):
    """Draw TAD domains directly from TAD region bed files."""
    tads = pd.read_csv(tad_file, sep='\t', header=None, usecols=[0,1,2], names=['chrom', 'start', 'end'])
    valid_chrom = get_valid_chrom(chrom, tads['chrom'].unique())
    tads = tads[tads['chrom'].astype(str) == valid_chrom].copy()
    
    if tads.empty:
        return
        
    added_label = False
    for _, row in tads.iterrows():
        tad_start = row['start']
        tad_end = row['end']
        
        if tad_end >= start and tad_start <= end:
            peak_y = (tad_end - tad_start) / 2.0
            if direction == 'bottom':
                peak_y = -peak_y
                
            current_label = label if not added_label else "_nolegend_"
            ax.plot([tad_start, (tad_start + tad_end) / 2.0, tad_end], 
                    [0, peak_y, 0], color=color, linewidth=1.5, linestyle=linestyle, label=current_label)
            added_label = True

def plot_rna_bw(ax, rna_file, chrom, start, end, color, nBins=1000):
    try:
        bw = pyBigWig.open(rna_file)
        valid_chrom = get_valid_chrom(chrom, bw.chroms().keys())
        stats = bw.stats(valid_chrom, start, end, nBins=nBins, type="mean")
        values = [v if v is not None else 0 for v in stats]
        bw.close()
        
        x = np.linspace(start, end, nBins)
        ax.fill_between(x, values, color=color, step='mid')
    except Exception as e:
        print(f"Warning: Error reading {rna_file} - {e}")
        
    ax.set_xlim(start, end)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

# ================= Main Execution =================

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot mirrored Hi-C maps, Ratio map, and RNA-seq tracks.")
    
    # Required parameters
    parser.add_argument('--chrom', required=True, type=str)
    parser.add_argument('--start', required=True, type=int)
    parser.add_argument('--end', required=True, type=int)
    parser.add_argument('--resolution', required=True, type=int)
    parser.add_argument('--cool_con', required=True, type=str)
    parser.add_argument('--cool_kd', required=True, type=str)
    parser.add_argument('--rna_con', required=True, type=str)
    parser.add_argument('--rna_kd', required=True, type=str)
    
    # Optional file parameters
    parser.add_argument('--tad_con', required=False, type=str, default=None, help="TAD file for Control/Normal.")
    parser.add_argument('--tad_kd', required=False, type=str, default=None, help="TAD file for KD/Cold.")
    parser.add_argument('--exp_con', required=False, type=str, help="Ignored in this version")
    parser.add_argument('--exp_kd', required=False, type=str, help="Ignored in this version")
    
    # Toggle parameters for data type and visibility
    parser.add_argument('--data_type', type=str, choices=['raw', 'balance'], default='balance', 
                        help="Choose 'raw' for raw counts or 'balance' for ICE normalized data (default).")
    parser.add_argument('--hide_tads', action='store_true', 
                        help="Add this flag to hide TAD triangles entirely.")
    
    # Plotting configuration parameters
    parser.add_argument('--max_depth', type=int, default=None, help="Maximum Y-axis depth in bp for the Hi-C triangles.")
    parser.add_argument('--vmax', type=float, default=None, 
                        help="Maximum color scale value for Hi-C. Auto-calculated based on data type if not specified.")
    parser.add_argument('--out', default='HiC_Butterfly_Ratio_RNAseq.svg', type=str)
    
    args = parser.parse_args()

    cool_con_path = f"{args.cool_con}::/resolutions/{args.resolution}"
    cool_kd_path  = f"{args.cool_kd}::/resolutions/{args.resolution}"

    print(f"\nProcessing region {args.chrom}:{args.start}-{args.end} using '{args.data_type}' data...")

    # Load matrices based on data_type selection
    mat_con = get_matrix(cool_con_path, args.chrom, args.start, args.end, data_type=args.data_type)
    mat_kd  = get_matrix(cool_kd_path, args.chrom, args.start, args.end, data_type=args.data_type)

    # Auto-adjust pseudocount: Raw counts have integer values (use 1.0), Balanced have small fractions (use 0.001)
    pseudo = 0.001 if args.data_type == 'balance' else 1.0 
    ratio_mat = np.log2((mat_kd + pseudo) / (mat_con + pseudo))

    # Auto-calculate vmax if not provided by the user
    if args.vmax is not None:
        vmax_val = args.vmax
    else:
        if args.data_type == 'balance':
            vmax_val = 0.05
        else:
            # For raw data, use 98th percentile to prevent a few extreme pixels from over-darkening the plot
            valid_vals = mat_con[~np.isnan(mat_con)]
            vmax_val = np.percentile(valid_vals, 98) if len(valid_vals) > 0 else 100.0

    fig, axs = plt.subplots(nrows=4, ncols=1, figsize=(12, 12), 
                            gridspec_kw={'height_ratios': [4, 2, 1, 1], 'hspace': 0.1})

    max_y = args.max_depth if args.max_depth else (args.end - args.start) / 2.0

    # ---------------- Hi-C Heatmap ----------------
    im_hic = plot_butterfly_hic(axs[0], mat_con, mat_kd, args.start, args.end, args.resolution, max_y=max_y, cmap='YlOrRd', vmax=vmax_val)
    
    # Conditionally draw TADs on the top plot
    if not args.hide_tads and args.tad_con and args.tad_kd:
        add_tad_triangles(axs[0], args.tad_con, args.chrom, args.start, args.end, direction='top', color='black')
        add_tad_triangles(axs[0], args.tad_kd, args.chrom, args.start, args.end, direction='bottom', color='black')
    
    axs[0].text(args.start, max_y*0.8, 'Normal', fontsize=12, va='top', ha='left', fontweight='bold')
    axs[0].text(args.start, -max_y*0.8, 'Cold', fontsize=12, va='bottom', ha='left', fontweight='bold')
    
    axs[0].xaxis.tick_top()
    axs[0].xaxis.set_label_position('top')
    axs[0].xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, pos: f"{x / 1000000:.2f}"))
    axs[0].set_xlabel(f"Genomic Position on Chr {args.chrom} (Mb)", fontsize=12, labelpad=10)
    axs[0].set_yticks([]) 

    # ---------------- Ratio Heatmap ----------------
    im_ratio = plot_triangle_hic(axs[1], ratio_mat, args.start, args.end, args.resolution, max_y=max_y, cmap='RdBu_r')
    
    # Conditionally draw TADs on the ratio plot
    if not args.hide_tads and args.tad_con and args.tad_kd:
        add_tad_triangles(axs[1], args.tad_con, args.chrom, args.start, args.end, direction='top', color='blue', label='Normal TADs')
        add_tad_triangles(axs[1], args.tad_kd, args.chrom, args.start, args.end, direction='top', color='red', label='Cold TADs', linestyle='--')
        axs[1].legend(loc='upper right', frameon=False)
    
    axs[1].text(args.start, max_y*0.8, 'Log2 (Cold / Normal)', fontsize=12, va='top', ha='left', fontweight='bold')
    axs[1].set_xticks([]) 
    axs[1].set_yticks([])

    # ---------------- RNA-seq Tracks ----------------
    plot_rna_bw(axs[2], args.rna_con, args.chrom, args.start, args.end, color='#5A9CA4')
    axs[2].set_ylabel('RNA-seq\nNormal', fontsize=10)
    axs[2].set_xticks([]) 
    
    plot_rna_bw(axs[3], args.rna_kd, args.chrom, args.start, args.end, color='#F08080')
    axs[3].set_ylabel('RNA-seq\nCold', fontsize=10)
    axs[3].xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, pos: f"{x / 1000000:.2f}"))

    ymax1, ymax2 = axs[2].get_ylim()[1], axs[3].get_ylim()[1]
    unified_ymax = max(ymax1, ymax2) if max(ymax1, ymax2) > 0 else 1
    axs[2].set_ylim(0, unified_ymax)
    axs[3].set_ylim(0, unified_ymax)

    # ---------------- Colorbars ----------------
    cbar_ax1 = fig.add_axes([0.92, 0.7, 0.015, 0.15]) 
    fig.colorbar(im_hic, cax=cbar_ax1, label=f'Contact Frequency ({args.data_type.capitalize()})')
    
    cbar_ax2 = fig.add_axes([0.92, 0.45, 0.015, 0.1])
    fig.colorbar(im_ratio, cax=cbar_ax2, label='Log2 Ratio')

    # 【修改点 3】：在这里加入 dpi=300，确保内部的位图足够高清
    plt.savefig(args.out, format='svg', bbox_inches='tight', dpi=300)
    print(f"Success! Final SVG plot saved as: {args.out}\n")