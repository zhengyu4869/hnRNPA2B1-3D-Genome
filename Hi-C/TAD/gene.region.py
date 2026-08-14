import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.ticker as ticker
import re
import argparse
import numpy as np

def parse_gtf_attributes(attr_string):
    """Extract gene_name or gene_id from the attributes column of a GTF file."""
    gene_name = re.search(r'gene_name "([^"]+)"', attr_string)
    gene_id = re.search(r'gene_id "([^"]+)"', attr_string)
    
    if gene_name:
        return gene_name.group(1)
    elif gene_id:
        return gene_id.group(1)
    return "Unknown"

def plot_gene_track(ax, gtf_file, chrom, start, end, font_size, exon_height, y_offset):
    """Plot the gene structure model with adjustable parameters."""
    
    # 1. Read and filter the GTF file
    cols = ['chrom', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame', 'attribute']
    try:
        df = pd.read_csv(gtf_file, sep='\t', comment='#', header=None, names=cols)
    except Exception as e:
        print(f"Error reading GTF: {e}")
        return

    # Filter data for the specific genomic region
    df['chrom'] = df['chrom'].astype(str)
    chrom_str = str(chrom)
    df = df[(df['chrom'] == chrom_str) | (df['chrom'] == f"chr{chrom_str}")]
    df = df[(df['start'] <= end) & (df['end'] >= start)]
    
    if df.empty:
        print("Warning: No genes found in this region.")
        ax.set_xlim(start, end)
        ax.axis('off')
        return

    # Extract gene names and filter for exons
    df['gene_name'] = df['attribute'].apply(parse_gtf_attributes)
    exons_df = df[df['feature'] == 'exon']
    
    # Get global boundaries for each gene
    genes = df.groupby('gene_name').agg({
        'start': 'min',
        'end': 'max',
        'strand': 'first'
    }).reset_index()

    # 2. Start plotting
    for i, (_, gene) in enumerate(genes.iterrows()):
        # Calculate the Y-axis base position for the current gene (staggering logic)
        # If y_offset is 0, all genes will be drawn on the same horizontal line.
        current_y = 0 - (i % 2) * y_offset
        
        g_start = max(gene['start'], start)
        g_end = min(gene['end'], end)
        g_name = gene['gene_name']
        strand = gene['strand']
        
        # Draw the gene backbone (representing Introns or full transcript span)
        ax.plot([g_start, g_end], [current_y, current_y], color='#333333', linewidth=1.5, zorder=1)
        
        # Draw direction arrows (> for positive strand, < for negative)
        arrow_spacing = (end - start) / 30.0 
        num_arrows = int((g_end - g_start) / arrow_spacing)
        marker = '>' if strand == '+' else '<'
        
        if num_arrows > 0:
            arrow_x = np.linspace(g_start, g_end, num_arrows + 2)[1:-1]
            ax.scatter(arrow_x, [current_y]*len(arrow_x), marker=marker, color='#333333', s=20, zorder=2)
        elif (g_end - g_start) > (end - start) / 100.0:
            # Draw a single arrow in the center for shorter genes
            ax.scatter([(g_start + g_end) / 2], [current_y], marker=marker, color='#333333', s=20, zorder=2)

        # Label gene name (adjusted based on current Y position)
        text_x = (g_start + g_end) / 2
        ax.text(text_x, current_y - exon_height/2 - 0.1, g_name, 
                fontsize=font_size, ha='center', va='top', fontstyle='italic')

        # Draw the exons belonging to this specific gene
        gene_exons = exons_df[exons_df['gene_name'] == g_name]
        for _, exon in gene_exons.iterrows():
            e_start = max(exon['start'], start)
            e_end = min(exon['end'], end)
            e_width = e_end - e_start
            
            if e_width > 0:
                rect = patches.Rectangle((e_start, current_y - exon_height/2), e_width, exon_height, 
                                         linewidth=0.5, edgecolor='#333333', facecolor='#2c2c2c', zorder=3)
                ax.add_patch(rect)

    # 3. Aesthetic adjustments
    ax.set_xlim(start, end)
    # Dynamically adjust Y-axis limits based on staggering depth
    ax.set_ylim(-y_offset - 1.0, 1.0)
    
    # Hide borders and Y-axis, keep a clean X-axis
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_linewidth(1.0)
    ax.spines['bottom'].set_color('#888888')
    
    ax.set_yticks([])
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, pos: f"{x / 1000:,.0f} kb"))
    ax.tick_params(axis='x', direction='in', length=5, color='#888888', labelsize=10)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot elegant gene tracks from GTF files.")
    parser.add_argument('--gtf', required=True, type=str, help="Input GTF file.")
    parser.add_argument('--chrom', required=True, type=str, help="Chromosome name.")
    parser.add_argument('--start', required=True, type=int, help="Start coordinate (bp).")
    parser.add_argument('--end', required=True, type=int, help="End coordinate (bp).")
    parser.add_argument('--out', default='Gene_Track.svg', type=str, help="Output filename (e.g., .svg, .png).")
    
    # Adjustable styling parameters
    parser.add_argument('--font_size', default=9, type=float, help="Font size for gene name labels.")
    parser.add_argument('--exon_height', default=0.4, type=float, help="Height of the exon blocks.")
    parser.add_argument('--y_offset', default=0.0, type=float, help="Vertical spacing for staggered gene labels.")
    parser.add_argument('--fig_height', default=1.5, type=float, help="Total vertical height of the figure canvas.")
    
    args = parser.parse_args()

    # Set up the figure canvas with the specified height
    fig, ax = plt.subplots(figsize=(10, args.fig_height)) 
    
    plot_gene_track(ax, args.gtf, args.chrom, args.start, args.end, 
                    args.font_size, args.exon_height, args.y_offset)
    
    plt.tight_layout()
    plt.savefig(args.out, format='svg', bbox_inches='tight')
    print(f"Success: Gene track saved to {args.out}")
    print(f"Settings: Figure Height={args.fig_height}, Font Size={args.font_size}, Exon Height={args.exon_height}")