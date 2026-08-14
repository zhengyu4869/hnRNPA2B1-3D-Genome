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

def get_oe_matrix(cool_path, exp_file, chrom, start, end, resolution):
    """Extract observed matrix and calculate O/E matrix using specific cooltools headers."""
    clr = cooler.Cooler(cool_path)
    mat = clr.matrix(balance=True, sparse=False).fetch(f'{chrom}:{start}-{end}')
    
    valid_bal_ratio = np.count_nonzero(~np.isnan(mat)) / (mat.size + 1e-9)
    use_raw = False
    if valid_bal_ratio < 0.05:
        mat_raw = clr.matrix(balance=False, sparse=False).fetch(f'{chrom}:{start}-{end}')
        if np.sum(mat_raw) > 0:
            print(f"INFO: ICE balanced matrix is heavily masked for {chrom}:{start}-{end}. Falling back to RAW counts.")
            mat = mat_raw
            use_raw = True

    mat = np.nan_to_num(mat)
    exp_df = pd.read_csv(exp_file, sep='\t', low_memory=False)
    
    reg_col = 'region1' if 'region1' in exp_df.columns else 'region'
    valid_chrom = get_valid_chrom(chrom, exp_df[reg_col].unique())
    exp_df = exp_df[exp_df[reg_col].astype(str) == valid_chrom]
    
    dist_col = 'dist' if 'dist' in exp_df.columns else 'diag'
    val_col = 'count.avg' if use_raw else 'balanced.avg'
            
    exp_dict = dict(zip(exp_df[dist_col], exp_df[val_col]))
    
    size = mat.shape[0]
    exp_mat = np.zeros_like(mat)
    
    for i in range(size):
        for j in range(size):
            dist_bin = abs(i - j)
            exp_mat[i, j] = exp_dict.get(dist_bin, np.nan)
            
    with np.errstate(divide='ignore', invalid='ignore'):
        oe_mat = mat / exp_mat
    
    oe_mat = np.triu(oe_mat)
    oe_mat[np.isnan(oe_mat) | (oe_mat == 0) | np.isinf(oe_mat)] = np.nan
    return oe_mat

# ================= Plotting Functions =================

def create_rotated_mesh(n, start, resolution):
    i, j = np.indices((n + 1, n + 1))
    X = start + (j + i) / 2.0 * resolution
    Y = (j - i) / 2.0 * resolution
    return X, Y

def plot_butterfly_hic(ax, mat_top, mat_bottom, start, end, resolution, max_y=None, cmap='YlOrRd', vmax=3.0):
    n = mat_top.shape[0]
    X, Y = create_rotated_mesh(n, start, resolution)
    norm = LogNorm(vmin=0.1, vmax=vmax)
    
    mat_top_masked = np.ma.masked_invalid(mat_top)
    mat_bot_masked = np.ma.masked_invalid(mat_bottom)
    
    im_top = ax.pcolormesh(X, Y, mat_top_masked, cmap=cmap, norm=norm)
    im_bottom = ax.pcolormesh(X, -Y, mat_bot_masked, cmap=cmap, norm=norm)
    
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
    im = ax.pcolormesh(X, Y, mat_masked, cmap=cmap, norm=norm)
    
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
    parser = argparse.ArgumentParser()
    parser.add_argument('--chrom', required=True, type=str)
    parser.add_argument('--start', required=True, type=int)
    parser.add_argument('--end', required=True, type=int)
    parser.add_argument('--resolution', required=True, type=int)
    parser.add_argument('--cool_con', required=True, type=str)
    parser.add_argument('--cool_kd', required=True, type=str)
    parser.add_argument('--exp_con', required=True, type=str)
    parser.add_argument('--exp_kd', required=True, type=str)
    parser.add_argument('--rna_con', required=True, type=str)
    parser.add_argument('--rna_kd', required=True, type=str)
    
    # Made TAD files optional and added a hide_tads flag
    parser.add_argument('--tad_con', required=False, type=str, default=None)
    parser.add_argument('--tad_kd', required=False, type=str, default=None)
    parser.add_argument('--hide_tads', action='store_true', help="Add this flag to hide TAD triangles entirely.")
    
    parser.add_argument('--max_depth', type=int, default=None)
    parser.add_argument('--out', default='HiC_Butterfly_Ratio_RNAseq.svg', type=str)
    
    args = parser.parse_args()

    cool_con_path = f"{args.cool_con}::/resolutions/{args.resolution}"
    cool_kd_path  = f"{args.cool_kd}::/resolutions/{args.resolution}"

    print(f"\nProcessing region {args.chrom}:{args.start}-{args.end}...")

    oe_con = get_oe_matrix(cool_con_path, args.exp_con, args.chrom, args.start, args.end, args.resolution)
    oe_kd  = get_oe_matrix(cool_kd_path, args.exp_kd, args.chrom, args.start, args.end, args.resolution)

    pseudo = 0.05 
    ratio_mat = np.log2((oe_kd + pseudo) / (oe_con + pseudo))

    fig, axs = plt.subplots(nrows=4, ncols=1, figsize=(12, 12), 
                            gridspec_kw={'height_ratios': [4, 2, 1, 1], 'hspace': 0.1})

    max_y = args.max_depth if args.max_depth else (args.end - args.start) / 2.0

    # ---------------- Color Modification Area: Hi-C Heatmap ----------------
    im_hic = plot_butterfly_hic(axs[0], oe_con, oe_kd, args.start, args.end, args.resolution, max_y=max_y, cmap='YlOrRd',vmax=5.0)
    
    # Conditionally draw TADs on the Hi-C plot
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

    # ---------------- Color Modification Area: Ratio Heatmap ----------------
    im_ratio = plot_triangle_hic(axs[1], ratio_mat, args.start, args.end, args.resolution, max_y=max_y, cmap='RdBu_r')
    
    # Conditionally draw TADs on the Ratio plot
    if not args.hide_tads and args.tad_con and args.tad_kd:
        add_tad_triangles(axs[1], args.tad_con, args.chrom, args.start, args.end, direction='top', color='blue', label='Normal TADs')
        add_tad_triangles(axs[1], args.tad_kd, args.chrom, args.start, args.end, direction='top', color='red', label='Cold TADs', linestyle='--')
        axs[1].legend(loc='upper right', frameon=False)
    
    axs[1].text(args.start, max_y*0.8, 'Log2 (Cold / Normal)', fontsize=12, va='top', ha='left', fontweight='bold')
    axs[1].set_xticks([]) 
    axs[1].set_yticks([])

    # ---------------- Color Modification Area: RNA-seq Tracks ----------------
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

    cbar_ax1 = fig.add_axes([0.92, 0.7, 0.015, 0.15]) 
    fig.colorbar(im_hic, cax=cbar_ax1, label='Hi-C O/E')
    
    cbar_ax2 = fig.add_axes([0.92, 0.45, 0.015, 0.1])
    fig.colorbar(im_ratio, cax=cbar_ax2, label='Log2 Ratio')

    plt.savefig(args.out, format='svg', bbox_inches='tight')
    print(f"Success! Final SVG plot saved as: {args.out}\n")