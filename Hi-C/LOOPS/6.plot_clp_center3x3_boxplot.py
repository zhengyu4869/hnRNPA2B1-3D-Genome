#!/usr/bin/env python3
# -*- coding: utf-8 -*-
###python 6.plot_clp_center3x3_boxplot.py   --clp1 oe.CON.5kb.loop.union.flank100kb.clp   --clp2 oe.KD.5kb.loop.union.flank100kb.clp   --label1 DMSO   --label2 TSA   --flank 100000   --vmin 0.5   --vmax 4   --test wilcoxon   --prefix all_loops_center3x3



import argparse
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.stats import wilcoxon, mannwhitneyu

from coolpuppy.lib.io import load_pileup_df


def parse_args():
    parser = argparse.ArgumentParser(
        description="Read two coolpuppy .clp files, extract center 3x3 values, "
                    "plot heatmaps + boxplot, and perform statistical test."
    )
    parser.add_argument("--clp1", required=True, help="First .clp file, e.g. oe.CON.5kb.loop.union.flank100kb.clp")
    parser.add_argument("--clp2", required=True, help="Second .clp file, e.g. oe.KD.5kb.loop.union.flank100kb.clp")
    parser.add_argument("--label1", default="CON", help="Label for first condition")
    parser.add_argument("--label2", default="KD", help="Label for second condition")
    parser.add_argument("--row1", type=int, default=0, help="Row index to use in clp1 (default: 0)")
    parser.add_argument("--row2", type=int, default=0, help="Row index to use in clp2 (default: 0)")
    parser.add_argument("--flank", type=int, default=100000, help="Flank in bp, for axis labels only (default: 100000)")
    parser.add_argument("--vmin", type=float, default=0.33, help="Heatmap colorbar min (default: 0.33)")
    parser.add_argument("--vmax", type=float, default=3.0, help="Heatmap colorbar max (default: 3.0)")
    parser.add_argument(
        "--test",
        choices=["wilcoxon", "mannwhitney"],
        default="wilcoxon",
        help="Statistical test for the 9 center values (default: wilcoxon)"
    )
    parser.add_argument(
        "--log10-boxplot",
        action="store_true",
        help="Use log10-transformed center 3x3 values for boxplot/statistics"
    )
    parser.add_argument(
        "--ylabel",
        default=None,
        help="Custom y-axis label for boxplot. Default is chosen automatically."
    )
    parser.add_argument(
        "--title",
        default="All loops",
        help="Panel title shown above heatmaps and boxplot (default: All loops)"
    )
    parser.add_argument(
        "--prefix",
        default="pileup_center3x3",
        help="Output prefix (default: pileup_center3x3)"
    )
    return parser.parse_args()


def load_one_matrix(clp_file, row_idx=0):
    df = load_pileup_df(clp_file)

    if df.shape[0] == 0:
        raise ValueError(f"No rows found in {clp_file}")

    if row_idx < 0 or row_idx >= df.shape[0]:
        raise IndexError(f"row index {row_idx} out of range for {clp_file} (nrows={df.shape[0]})")

    row = df.iloc[row_idx]
    mat = np.array(row["data"], dtype=float)

    if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
        raise ValueError(f"Pileup matrix in {clp_file} row {row_idx} is not square: shape={mat.shape}")

    n_loops = row["n"] if "n" in df.columns else np.nan
    return df, row, mat, n_loops


def center3x3_values(mat):
    n = mat.shape[0]
    if n < 3:
        raise ValueError(f"Pileup matrix too small for center 3x3 extraction: shape={mat.shape}")

    c = n // 2
    block = mat[c-1:c+2, c-1:c+2]
    if block.shape != (3, 3):
        raise ValueError(f"Failed to extract 3x3 center block: got {block.shape}")
    return block, block.flatten()


def format_p(p):
    if p < 1e-4:
        return f"{p:.1e}"
    return f"{p:.3g}"


def p_to_stars(p):
    if p < 1e-4:
        return "****"
    elif p < 1e-3:
        return "***"
    elif p < 1e-2:
        return "**"
    elif p < 0.05:
        return "*"
    else:
        return "ns"


def run_test(vals1, vals2, test="wilcoxon"):
    vals1 = np.asarray(vals1, dtype=float)
    vals2 = np.asarray(vals2, dtype=float)

    if test == "wilcoxon":
        stat, p = wilcoxon(vals1, vals2, alternative="two-sided", zero_method="wilcox")
        test_name = "Wilcoxon signed-rank test"
    elif test == "mannwhitney":
        stat, p = mannwhitneyu(vals1, vals2, alternative="two-sided")
        test_name = "Mann-Whitney U test"
    else:
        raise ValueError(f"Unsupported test: {test}")

    return stat, p, test_name


def make_boxplot_values(vals, use_log10=False):
    vals = np.asarray(vals, dtype=float)
    if use_log10:
        if np.any(vals <= 0):
            raise ValueError("Found non-positive values; cannot apply log10 to boxplot data.")
        return np.log10(vals)
    return vals


def add_pvalue_annotation(ax, x1, x2, y, h, text_top, text_bottom):
    ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], lw=1.2, c="black")
    ax.text((x1+x2)/2, y+h*1.45, text_top, ha="center", va="bottom", fontsize=10)
    ax.text((x1+x2)/2, y+h*0.15, text_bottom, ha="center", va="bottom", fontsize=12, fontweight="bold")


def save_center_values_table(prefix, label1, label2, vals1_raw, vals2_raw, vals1_plot, vals2_plot):
    out = pd.DataFrame({
        "condition": [label1]*len(vals1_raw) + [label2]*len(vals2_raw),
        "pixel_id": [f"center3x3_{i+1}" for i in range(len(vals1_raw))] + [f"center3x3_{i+1}" for i in range(len(vals2_raw))],
        "value_raw": np.concatenate([vals1_raw, vals2_raw]),
        "value_for_boxplot": np.concatenate([vals1_plot, vals2_plot]),
    })
    out.to_csv(f"{prefix}.center3x3_values.tsv", sep="\t", index=False)


def save_stats_table(prefix, label1, label2, vals1_raw, vals2_raw, vals1_plot, vals2_plot, stat, p, test_name):
    summary = pd.DataFrame({
        "group": [label1, label2],
        "n_pixels": [len(vals1_raw), len(vals2_raw)],
        "center3x3_mean_raw": [np.mean(vals1_raw), np.mean(vals2_raw)],
        "center3x3_median_raw": [np.median(vals1_raw), np.median(vals2_raw)],
        "boxplot_mean": [np.mean(vals1_plot), np.mean(vals2_plot)],
        "boxplot_median": [np.median(vals1_plot), np.median(vals2_plot)],
    })
    summary.to_csv(f"{prefix}.summary.tsv", sep="\t", index=False)

    stat_df = pd.DataFrame({
        "test": [test_name],
        "statistic": [stat],
        "p_value": [p]
    })
    stat_df.to_csv(f"{prefix}.stats.tsv", sep="\t", index=False)


def main():
    args = parse_args()

    df1, row1, mat1, n1 = load_one_matrix(args.clp1, args.row1)
    df2, row2, mat2, n2 = load_one_matrix(args.clp2, args.row2)

    block1, vals1_raw = center3x3_values(mat1)
    block2, vals2_raw = center3x3_values(mat2)

    vals1_plot = make_boxplot_values(vals1_raw, use_log10=args.log10_boxplot)
    vals2_plot = make_boxplot_values(vals2_raw, use_log10=args.log10_boxplot)

    stat, p, test_name = run_test(vals1_plot, vals2_plot, test=args.test)

    mean1 = np.mean(vals1_raw)
    mean2 = np.mean(vals2_raw)

    save_center_values_table(args.prefix, args.label1, args.label2, vals1_raw, vals2_raw, vals1_plot, vals2_plot)
    save_stats_table(args.prefix, args.label1, args.label2, vals1_raw, vals2_raw, vals1_plot, vals2_plot, stat, p, test_name)

    # Figure layout
    fig = plt.figure(figsize=(5.2, 4.6))
    gs = fig.add_gridspec(
        nrows=2, ncols=2,
        width_ratios=[1.05, 0.75],
        height_ratios=[1, 1],
        wspace=0.55, hspace=0.18
    )

    ax_h1 = fig.add_subplot(gs[0, 0])
    ax_h2 = fig.add_subplot(gs[1, 0])
    ax_bx = fig.add_subplot(gs[:, 1])

    # Heatmaps
    norm = LogNorm(vmin=args.vmin, vmax=args.vmax)

    im1 = ax_h1.imshow(mat1, cmap="coolwarm", norm=norm, interpolation="nearest")
    im2 = ax_h2.imshow(mat2, cmap="coolwarm", norm=norm, interpolation="nearest")

    for ax, label, nloops, meanv in [(ax_h1, args.label1, n1, mean1), (ax_h2, args.label2, n2, mean2)]:
        ax.set_title(f"{args.title}\n$n$ = {int(nloops):,}" if not pd.isna(nloops) else args.title, fontsize=12, pad=4)
        ax.text(0.03, 0.86, f"{meanv:.2f}", transform=ax.transAxes, fontsize=15, color="black")
        ax.set_xticks([0, mat1.shape[1]//2, mat1.shape[1]-1])
        ax.set_xticklabels([f"-{args.flank//1000} kb", "0 kb", f"{args.flank//1000} kb"], rotation=45, ha="right")
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_linewidth(1.1)

    ax_h1.set_ylabel(args.label1, fontsize=14)
    ax_h2.set_ylabel(args.label2, fontsize=14)

    # Only keep x tick labels on bottom heatmap
    ax_h1.set_xticklabels([])

    # individual colorbars
    cbar1 = fig.colorbar(im1, ax=ax_h1, fraction=0.046, pad=0.02)
    cbar1.set_ticks([args.vmin, 1, args.vmax])
    cbar1.set_ticklabels([str(args.vmin), "1", str(args.vmax)])
    cbar1.ax.set_title(r"$\log_{10}$" + "\n(obs/exp)", pad=10)

    cbar2 = fig.colorbar(im2, ax=ax_h2, fraction=0.046, pad=0.02)
    cbar2.set_ticks([args.vmin, 1, args.vmax])
    cbar2.set_ticklabels([str(args.vmin), "1", str(args.vmax)])

    # Boxplot
    positions = [1, 2]
    bp = ax_bx.boxplot(
        [vals1_plot, vals2_plot],
        positions=positions,
        widths=0.52,
        patch_artist=True,
        showfliers=False,
        medianprops=dict(color="black", linewidth=1.2),
        boxprops=dict(linewidth=1.2),
        whiskerprops=dict(linewidth=1.2),
        capprops=dict(linewidth=1.2),
    )

    box_colors = ["#d9d9d9", "#e6c9a8"]
    for patch, color in zip(bp["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_edgecolor("black")

    # overlay 9 center-pixel values
    x1 = np.linspace(1 - 0.08, 1 + 0.08, len(vals1_plot))
    x2 = np.linspace(2 - 0.08, 2 + 0.08, len(vals2_plot))
    ax_bx.scatter(x1, vals1_plot, s=18, alpha=0.9, zorder=3)
    ax_bx.scatter(x2, vals2_plot, s=18, alpha=0.9, zorder=3)

    ax_bx.set_xticks([])
    ax_bx.set_title(args.title, fontsize=13)

    if args.ylabel is not None:
        ylabel = args.ylabel
    else:
        ylabel = "log10(center 3×3 obs/exp)" if args.log10_boxplot else "center 3×3 obs/exp"
    ax_bx.set_ylabel(ylabel, fontsize=14)

    # p-value annotation
    y_max = max(np.max(vals1_plot), np.max(vals2_plot))
    y_min = min(np.min(vals1_plot), np.min(vals2_plot))
    yr = y_max - y_min
    if yr == 0:
        yr = max(abs(y_max), 1.0) * 0.1

    y_line = y_max + 0.10 * yr
    h = 0.05 * yr
    add_pvalue_annotation(
        ax_bx,
        1, 2,
        y=y_line,
        h=h,
        text_top=rf"$P$ = {format_p(p)}",
        text_bottom=p_to_stars(p),
    )

    ax_bx.set_ylim(y_min - 0.10*yr, y_max + 0.32*yr)
    ax_bx.spines["top"].set_visible(False)
    ax_bx.spines["right"].set_visible(False)

    # Legend
    ax_bx.scatter([], [], s=80, marker="s", color=box_colors[0], edgecolor="black", label=args.label1)
    ax_bx.scatter([], [], s=80, marker="s", color=box_colors[1], edgecolor="black", label=args.label2)
    ax_bx.legend(frameon=False, loc="upper left", bbox_to_anchor=(-0.02, 1.18), handlelength=0.8, handletextpad=0.4)

    plt.savefig(f"{args.prefix}.svg", format="svg", bbox_inches="tight")
    plt.close()

    print("Done.")
    print(f"Figure: {args.prefix}.svg")
    print(f"Center 3x3 values: {args.prefix}.center3x3_values.tsv")
    print(f"Summary: {args.prefix}.summary.tsv")
    print(f"Statistics: {args.prefix}.stats.tsv")
    print("")
    print(f"{args.label1} center3x3 mean (raw obs/exp): {mean1:.6f}")
    print(f"{args.label2} center3x3 mean (raw obs/exp): {mean2:.6f}")
    print(f"Test: {test_name}")
    print(f"P-value: {p:.6g}")


if __name__ == "__main__":
    main()
