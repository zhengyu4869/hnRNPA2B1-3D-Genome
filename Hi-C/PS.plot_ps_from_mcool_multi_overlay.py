#!/usr/bin/env python3
"""
Overlay P(s) with slope from multiple .mcool/.cool files

Enhanced version:
- Multi-sample overlay
- Min/max distance filtering
- Slope mean ± std shading
- SVG/PNG output suitable for Adobe Illustrator
- Outputs TSV per sample
"""

import argparse, os, warnings
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import cooler
import cooltools

# --------- Matplotlib 全局设置：更适合 AI 编辑的 SVG ----------
# 字体：无衬线，AI 里都容易找到
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

# SVG 中字体保留为文字，而不是路径（AI 中可直接改字）
matplotlib.rcParams['svg.fonttype'] = 'none'

# 适度简化路径，减少 SVG 体积（不会改变可见形状）
matplotlib.rcParams['path.simplify'] = True
matplotlib.rcParams['path.simplify_threshold'] = 0.5

# ----------------------------- Utilities ---------------------------------
def get_chrom_lengths(clr):
    try:
        cs = clr.chromsizes
        if isinstance(cs, pd.Series):
            df = cs.reset_index().rename(columns={'index':'chrom', 0:'length'})
        elif isinstance(cs, pd.DataFrame) and 'length' in cs.columns:
            df = cs.reset_index().rename(columns={'index':'chrom'})[['chrom','length']]
        else:
            raise ValueError
        df['chrom'] = df['chrom'].astype(str)
        return df[['chrom','length']]
    except Exception:
        pass
    try:
        bins = clr.bins()[:]
        if 'chrom' in bins.columns and 'start' in bins.columns and 'end' in bins.columns:
            df = bins.groupby('chrom')['end'].max().reset_index().rename(columns={'end':'length'})
            return df[['chrom','length']]
    except Exception:
        pass
    raise RuntimeError('Could not get chromosome lengths from Cooler.')

def build_viewframe(clr):
    chrom_lengths = get_chrom_lengths(clr)
    vf = chrom_lengths.copy()
    vf['start'] = 0
    vf['end'] = vf['length']
    vf['name'] = vf.apply(lambda r: f"{r['chrom']}:{int(r['start'])}-{int(r['end'])}", axis=1)
    return vf[['chrom','start','end','name']]

def compute_expected(clr, args):
    view_df = build_viewframe(clr)
    try:
        cvd = cooltools.expected_cis(
            clr=clr,
            view_df=view_df,
            smooth=args.smooth,
            aggregate_smoothed=args.aggregate,
            smooth_sigma=args.smooth_sigma,
            nproc=args.nproc,
        )
    except Exception as e:
        warnings.warn(f"expected_cis failed: {e}. Trying fallback without view_df.")
        cvd = cooltools.expected_cis(
            clr=clr,
            smooth=args.smooth,
            aggregate_smoothed=args.aggregate,
            smooth_sigma=args.smooth_sigma,
            nproc=args.nproc,
        )
    return cvd

def pick_column(cvd):
    candidates = [
        'balanced.avg.smoothed.agg',
        'balanced.avg.smoothed',
        'balanced.avg',
        'contact_frequency'
    ]
    for c in candidates:
        if c in cvd.columns:
            return c
    numeric_cols = cvd.select_dtypes(include=[np.number]).columns.tolist()
    if numeric_cols:
        return numeric_cols[0]
    raise ValueError('No numeric column found for plotting')

def prepare_xy(cvd, args):
    col = pick_column(cvd)
    df = cvd[['dist_bp', col]].drop_duplicates().sort_values('dist_bp')
    x = df['dist_bp'].values
    y = df[col].values
    mask = np.ones_like(x, dtype=bool)
    if args.mask_bins > 0:
        mask[:args.mask_bins] = False
    if args.min_dist:
        mask &= x >= args.min_dist
    if args.max_dist:
        mask &= x <= args.max_dist
    x_plot = x[mask]
    y_plot = y[mask]
    valid = (~np.isnan(y_plot)) & (y_plot > 0) & (x_plot > 0)
    x_plot = x_plot[valid]
    y_plot = y_plot[valid]
    slope = np.gradient(np.log10(y_plot), np.log10(x_plot))
    return x_plot, y_plot, slope

# ----------------------------- Plotting ---------------------------------
def plot_ps_multi(cvd_list, labels, args, out_prefix):
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(6, 6),
        gridspec_kw={'height_ratios': [3, 1]},
        sharex=True
    )

    slopes = []
    x_ref = None

    # P(s) 部分
    for cvd, label in zip(cvd_list, labels):
        x, y, slope = prepare_xy(cvd, args)
        slopes.append(slope)
        if x_ref is None:
            x_ref = x
        # 小点 + 细线，既保留点又减小 SVG 大小
        ax1.loglog(
            x, y,
            marker='.', markersize=1.5,
            linestyle='-', linewidth=0.7,
            label=label
        )

    slopes = np.array(slopes)
    # slope 均值 ± SD 阴影
    if len(slopes) > 1 and x_ref is not None:
        mean_slope = np.mean(slopes, axis=0)
        std_slope = np.std(slopes, axis=0)
        ax2.fill_between(
            x_ref, mean_slope - std_slope, mean_slope + std_slope,
            color='gray', alpha=0.25, label='Mean ± SD'
        )

    # 每个样品的 slope 曲线
    for cvd, label in zip(cvd_list, labels):
        x, y, slope = prepare_xy(cvd, args)
        ax2.plot(
            x, slope,
            marker='.', markersize=1.5,
            linestyle='-', linewidth=0.7,
            label=label
        )

    ax1.set_ylabel('Contact frequency (P(s))')
    ax1.grid(True, lw=0.2)
    ax1.legend(fontsize=7)
    ax1.set_title('P(s) overlay', fontsize=9)

    ax2.set_xscale('log')
    ax2.set_xlabel('Separation (bp)')
    ax2.set_ylabel('Slope')
    ax2.grid(True, lw=0.2)
    ax2.legend(fontsize=7)

    plt.tight_layout()

    svg_file = out_prefix + '.svg'
    png_file = out_prefix + '.png'
    fig.savefig(svg_file, bbox_inches='tight', pad_inches=0.05)
    fig.savefig(png_file, dpi=200, bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)
    print(f"Saved: {svg_file} and {png_file}")

    # 每个样品输出 TSV
    for cvd, label in zip(cvd_list, labels):
        x, y, slope = prepare_xy(cvd, args)
        df_out = pd.DataFrame({'dist_bp': x, 'P(s)': y, 'slope': slope})
        tsv_file = f"{out_prefix}_{label}.tsv"
        df_out.to_csv(tsv_file, sep='\t', index=False)
        print(f"Saved TSV: {tsv_file}")

# ----------------------------- Main --------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="Overlay P(s) with slope from multiple .mcool files")
    p.add_argument('--mcool', required=True, nargs='+', help='List of .mcool or .cool files')
    p.add_argument('--res', type=int, required=True, help='Resolution in bp')
    p.add_argument('--smooth', action='store_true')
    p.add_argument('--aggregate', action='store_true')
    p.add_argument('--smooth-sigma', type=float, default=0.1)
    p.add_argument('--mask-bins', type=int, default=2)
    p.add_argument('--nproc', type=int, default=1)
    p.add_argument('--out', default='ps_output', help='Output prefix')
    p.add_argument('--min-dist', type=int, default=None)
    p.add_argument('--max-dist', type=int, default=None)
    return p.parse_args()

def main():
    args = parse_args()
    cvd_list = []
    labels = []
    for f in args.mcool:
        uri = f"{f}::/resolutions/{args.res}"
        print("Opening:", uri)
        clr = cooler.Cooler(uri)
        cvd = compute_expected(clr, args)
        cvd_list.append(cvd)
        labels.append(os.path.basename(f))
    plot_ps_multi(cvd_list, labels, args, args.out)

if __name__ == '__main__':
    main()
