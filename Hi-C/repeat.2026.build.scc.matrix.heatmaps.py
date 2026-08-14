#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Build SCC (HiCRep) mean-per-file, then construct SCC matrices across samples
from files like: sampleA_vs_sampleB_10000_scc.txt

Per binSize group outputs:
  - <out_prefix>.<bin>.matrix.tsv
  - <out_prefix>.<bin>.heatmap.alpha.svg     (alphabetical order)
  - <out_prefix>.<bin>.heatmap.cluster.svg   (hierarchical clustering order; fallback to alpha if scipy missing)

Example:
  python 2026.build.scc.matrix.heatmaps.py \
    --indir SCC.results.10kb \
    --pattern "*_scc.txt" \
    --out-prefix SCC.10kb \
    --cmap coolwarm \
    --vmin 0.85 --vmax 1.0 \
    --annotate
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def read_scc_values(path: Path) -> np.ndarray:
    """Read SCC values from hicrep output file; skip comments; parse floats."""
    vals = []
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            tok = line.split()[0]
            try:
                vals.append(float(tok))
            except ValueError:
                continue
    return np.array(vals, dtype=float)


def mean_scc_excluding_nan(vals: np.ndarray) -> float:
    """Exclude NaN/Inf and return mean; return NaN if no finite values."""
    if vals.size == 0:
        return float("nan")
    finite = vals[np.isfinite(vals)]
    if finite.size == 0:
        return float("nan")
    return float(np.mean(finite))


def parse_pair_filename(name: str):
    """
    Parse filenames like:
      sample1_vs_sample2_10000_scc.txt
    Return (sample1, sample2, binsize_str)
    """
    m = re.match(r"(.+?)_vs_(.+?)_(\d+)_scc\.txt$", name)
    if m:
        return m.group(1), m.group(2), m.group(3)

    # fallback: no binsize in filename
    m = re.match(r"(.+?)_vs_(.+?)_scc\.txt$", name)
    if m:
        return m.group(1), m.group(2), "NA"

    raise ValueError(f"Unrecognized SCC filename pattern: {name}")


def try_cluster_order(df: pd.DataFrame):
    """
    Optional clustering to reorder samples.
    Return (order_list, used_scipy_bool).
    If scipy unavailable, return alphabetical order and used_scipy_bool=False.
    """
    try:
        from scipy.cluster.hierarchy import linkage, leaves_list
        from scipy.spatial.distance import squareform
    except Exception:
        return sorted(df.index), False

    m = df.copy()

    # Fill NaNs conservatively: use row/col means then fallback to 0
    row_mean = m.mean(axis=1, skipna=True)
    col_mean = m.mean(axis=0, skipna=True)

    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            if pd.isna(m.iat[i, j]):
                candidates = []
                if not pd.isna(row_mean.iat[i]):
                    candidates.append(row_mean.iat[i])
                if not pd.isna(col_mean.iat[j]):
                    candidates.append(col_mean.iat[j])
                m.iat[i, j] = float(np.mean(candidates)) if candidates else 0.0

    # distance = 1 - scc
    dist = 1.0 - m.values
    dist = np.clip(dist, 0.0, 1.0)

    # ensure symmetry
    dist = (dist + dist.T) / 2.0
    np.fill_diagonal(dist, 0.0)

    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    order_idx = leaves_list(Z)
    return [df.index[i] for i in order_idx], True


def plot_heatmap(
    df: pd.DataFrame,
    out_svg: Path,
    title: str,
    cmap: str = "coolwarm",
    vmin: float = 0.0,
    vmax: float = 1.0,
    annotate: bool = False,
):
    n = df.shape[0]

    # dynamic figure size
    cell = 0.35
    fig_w = max(6.0, cell * n + 2.8)
    fig_h = max(5.0, cell * n + 2.2)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(df.values, vmin=vmin, vmax=vmax, aspect="equal", cmap=cmap)

    ax.set_title(title)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(df.columns, rotation=90, fontsize=8)
    ax.set_yticklabels(df.index, fontsize=8)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("SCC (HiCRep mean across chromosomes)")

    if annotate and n <= 60:
        for i in range(n):
            for j in range(n):
                v = df.iat[i, j]
                s = "NA" if pd.isna(v) else f"{v:.3f}"
                ax.text(j, i, s, ha="center", va="center", fontsize=6)

    fig.tight_layout()
    fig.savefig(out_svg, format="svg")
    plt.close(fig)


def normalize_pattern(pat: str) -> str:
    """
    Make pattern more user-friendly:
      ".txt" -> "*.txt"
    """
    pat = pat.strip()
    if pat.startswith(".") and "*" not in pat and "/" not in pat:
        return f"*{pat}"
    return pat


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=".", help="Directory containing *_scc.txt")
    ap.add_argument("--pattern", default="*_scc.txt", help="Glob pattern, e.g. '*_scc.txt' or '*.txt' or '.txt'")
    ap.add_argument("--recursive", action="store_true", help="Recursively search subdirectories (rglob)")
    ap.add_argument("--out-prefix", default="SCC", help="Output prefix")
    ap.add_argument("--annotate", action="store_true", help="Annotate values on heatmap (auto-off if >60 samples)")
    ap.add_argument("--cmap", default="coolwarm", help="Matplotlib colormap (default: coolwarm)")
    ap.add_argument("--vmin", type=float, default=0.0, help="Heatmap color scale min (default: 0.0)")
    ap.add_argument("--vmax", type=float, default=1.0, help="Heatmap color scale max (default: 1.0)")
    ap.add_argument("--no-cluster", action="store_true", help="Do not output clustered heatmap (still outputs alpha)")
    args = ap.parse_args()

    indir = Path(args.indir).resolve()
    if not indir.exists():
        raise SystemExit(f"[ERROR] indir not found: {indir}")

    pattern = normalize_pattern(args.pattern)

    files = sorted(indir.rglob(pattern) if args.recursive else indir.glob(pattern))
    if not files:
        raise SystemExit(f"[ERROR] No files matched: {indir}/{pattern}")

    records = []
    for fp in files:
        # only process files (skip directories etc.)
        if not fp.is_file():
            continue
        try:
            s1, s2, binsize = parse_pair_filename(fp.name)
        except ValueError:
            # not a pairwise scc file; skip quietly
            continue

        vals = read_scc_values(fp)
        mean_scc = mean_scc_excluding_nan(vals)

        records.append(
            {
                "file": str(fp),
                "sample1": s1,
                "sample2": s2,
                "binsize": binsize,
                "mean_scc": mean_scc,
                "n_values": int(vals.size),
                "n_finite": int(np.isfinite(vals).sum()) if vals.size else 0,
            }
        )

    if not records:
        raise SystemExit("[ERROR] No valid SCC pair files parsed (check filename pattern like '*_vs_*_scc.txt').")

    df_rec = pd.DataFrame.from_records(records)

    # write summary
    summary_path = indir / f"{args.out_prefix}.mean_per_pair.tsv"
    df_rec.sort_values(["binsize", "sample1", "sample2"]).to_csv(summary_path, sep="\t", index=False)
    print(f"[INFO] Wrote summary: {summary_path}")

    # per binsize
    for binsize, sub in df_rec.groupby("binsize", sort=True):
        samples = sorted(set(sub["sample1"]).union(set(sub["sample2"])))

        mat = pd.DataFrame(np.nan, index=samples, columns=samples, dtype=float)
        np.fill_diagonal(mat.values, 1.0)

        for _, r in sub.iterrows():
            a, b, v = r["sample1"], r["sample2"], r["mean_scc"]
            mat.loc[a, b] = v
            mat.loc[b, a] = v

        # save matrix (alphabetical base)
        out_tsv = indir / f"{args.out_prefix}.{binsize}.matrix.tsv"
        mat.to_csv(out_tsv, sep="\t", na_rep="NA")
        print(f"[INFO] Wrote matrix: {out_tsv}")

        # alpha heatmap
        mat_alpha = mat.loc[samples, samples]
        out_svg_alpha = indir / f"{args.out_prefix}.{binsize}.heatmap.alpha.svg"
        plot_heatmap(
            mat_alpha,
            out_svg_alpha,
            title=f"SCC heatmap (bin={binsize}, order=alphabetical)",
            cmap=args.cmap,
            vmin=args.vmin,
            vmax=args.vmax,
            annotate=args.annotate,
        )
        print(f"[INFO] Wrote heatmap (alpha): {out_svg_alpha}")

        # cluster heatmap
        if not args.no_cluster:
            order, used_scipy = try_cluster_order(mat)
            mat_cluster = mat.loc[order, order]
            out_svg_cluster = indir / f"{args.out_prefix}.{binsize}.heatmap.cluster.svg"

            suffix = "clustered" if used_scipy else "clustered (scipy not found; alphabetical fallback)"
            plot_heatmap(
                mat_cluster,
                out_svg_cluster,
                title=f"SCC heatmap (bin={binsize}, order={suffix})",
                cmap=args.cmap,
                vmin=args.vmin,
                vmax=args.vmax,
                annotate=args.annotate,
            )
            print(f"[INFO] Wrote heatmap (cluster): {out_svg_cluster}")

        missing = int(np.isnan(mat.values).sum())
        if missing > 0:
            print(f"[WARN] bin={binsize}: matrix has {missing} NA cells (missing pair files or mean_scc=NaN)")

    print("[INFO] Done.")


if __name__ == "__main__":
    main()
