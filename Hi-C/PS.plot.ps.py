#!/usr/bin/env python3
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
import itertools

# ------------------------
# Argument parser
# ------------------------
parser = argparse.ArgumentParser(
    description="Plot multi-sample P(s) with simplified reference lines and color-coded samples."
)
parser.add_argument("-i", "--input", required=True, help="Input P(s) file")
parser.add_argument("-o", "--output", default="ps_plot.svg", help="Output SVG filename")
parser.add_argument("--min-dist", type=float, default=None, help="Minimum distance to plot (bp)")
parser.add_argument("--max-dist", type=float, default=None, help="Maximum distance to plot (bp)")
parser.add_argument("--max-dist-trim", type=float, default=3e6, help="Trim distances above this value (bp)")
parser.add_argument("--ylabel", default="Contact density", help="Y-axis label")
parser.add_argument("--ymin", type=float, default=None, help="Y-axis minimum value")
parser.add_argument("--ymax", type=float, default=None, help="Y-axis maximum value")
parser.add_argument("--smooth-window", type=int, default=1, help="Rolling mean window (default=1, no smoothing)")
args = parser.parse_args()

# ------------------------
# Read and preprocess data
# ------------------------
df = pd.read_csv(args.input, sep="\t")
df['Distance'] = pd.to_numeric(df['Distance'], errors='coerce')
df['Contacts'] = pd.to_numeric(df['Contacts'], errors='coerce')
df = df.dropna(subset=['Distance', 'Contacts'])

# Apply min/max distance filter
if args.min_dist is not None:
    df = df[df['Distance'] >= args.min_dist]
if args.max_dist is not None:
    df = df[df['Distance'] <= args.max_dist]

# High-distance trimming
df = df[df['Distance'] <= args.max_dist_trim]

# ------------------------
# Plotting setup
# ------------------------
plt.figure(figsize=(6,5))

# Define colors for different samples
colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f']
color_cycle = itertools.cycle(colors)

for matrix_name, group in df.groupby('Matrix'):
    group = group.sort_values('Distance')
    contacts = group['Contacts'].values
    if args.smooth_window > 1:
        contacts = pd.Series(contacts).rolling(window=args.smooth_window, center=True, min_periods=1).mean().values
    plt.loglog(group['Distance'], contacts, lw=2, label=matrix_name,
               color=next(color_cycle))

# ------------------------
# Axis labels and formatting
# ------------------------
plt.xlabel("Genomic distance (bp)")
plt.ylabel(args.ylabel)

# Set X axis limits according to min/max distance
plt.xlim(args.min_dist, args.max_dist)

# Set Y axis limits if specified
if args.ymin is not None or args.ymax is not None:
    plt.ylim(args.ymin, args.ymax)

# Minimal grid: only show main X and Y axes
plt.grid(False)

plt.legend(frameon=True, fontsize=9)
plt.tight_layout()
plt.savefig(args.output, format='svg')
print(f"P(s) plot saved as {args.output}")
