#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
plot_compartment_rescaled_cis_pileup.py

Make cis AA / BB compartment average plots in a TAD-like / rescaled-pileup style.

Input per sample:
  - balanced .cool or .mcool URI
  - cooltools eigs-cis vecs.tsv
  - cooltools expected-cis expected.tsv

Sample sheet TSV columns:
sample          sample name shown on plot
mcool_uri       e.g. /path/sample.mcool::resolutions/50000
                or /path/sample.cool
eigs_tsv        cooltools eigs-cis vecs.tsv
expected_tsv    cooltools expected-cis output
flip_e1         optional, 0 or 1; if 1, multiply E1 by -1
"""

import argparse
import math
import os
import sys
from collections import defaultdict

import cooler
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colors


# -----------------------------
# IO / detection helpers
# -----------------------------
def detect_e1_column(df: pd.DataFrame) -> str:
    candidates = ["E1", "e1", "eig1", "EV1", "PC1", "vector1"]
    for c in candidates:
        if c in df.columns:
            return c
    for c in df.columns:
        lc = c.lower()
        if lc in {"e1", "eig1", "ev1", "pc1", "vector1"}:
            return c
        if ("eig" in lc or "vector" in lc or "pc" in lc or lc.startswith("e")) and "1" in lc:
            return c
    raise ValueError("Cannot find E1-like column in eigs.tsv")


def detect_expected_value_column(df: pd.DataFrame) -> str:
    preferred = [
        "balanced.avg.smoothed",
        "balanced.avg",
        "balanced_average",
        "balanced.avg.avg",
    ]
    for c in preferred:
        if c in df.columns:
            return c

    fallback = [
        "count.avg",
        "count_average",
    ]
    for c in fallback:
        if c in df.columns:
            return c

    raise ValueError("Cannot find expected value column in expected.tsv")


def load_expected(expected_tsv: str):
    """
    Return:
      expected_dict[chrom] = 1D array indexed by diagonal distance in bins
    """
    exp = pd.read_csv(expected_tsv, sep="\t", comment="#")

    if "region1" in exp.columns and "region2" in exp.columns:
        exp = exp[exp["region1"] == exp["region2"]].copy()
        chrom_col = "region1"
    elif "chrom" in exp.columns:
        chrom_col = "chrom"
    else:
        raise ValueError("Cannot detect chromosome column in expected.tsv")

    if "dist" not in exp.columns:
        raise ValueError("expected.tsv must contain 'dist' column")

    value_col = detect_expected_value_column(exp)

    out = {}
    for chrom, sub in exp.groupby(chrom_col, sort=False):
        sub = sub[["dist", value_col]].copy()
        sub["dist"] = sub["dist"].astype(int)
        max_dist = int(sub["dist"].max())
        arr = np.full(max_dist + 1, np.nan, dtype=float)
        arr[sub["dist"].values] = sub[value_col].astype(float).values
        out[str(chrom)] = arr

    return out


# -----------------------------
# Bin classification / domain calling
# -----------------------------
def load_bins_and_e1(clr: cooler.Cooler, eigs_tsv: str, flip_e1: bool = False) -> pd.DataFrame:
    bins = clr.bins()[:][["chrom", "start", "end"]].copy()
    eigs = pd.read_csv(eigs_tsv, sep="\t", comment="#")

    if "#chrom" in eigs.columns and "chrom" not in eigs.columns:
        eigs = eigs.rename(columns={"#chrom": "chrom"})

    required = {"chrom", "start", "end"}
    if not required.issubset(eigs.columns):
        raise ValueError(f"eigs.tsv must contain columns: {required}")

    e1_col = detect_e1_column(eigs)
    eigs = eigs[["chrom", "start", "end", e1_col]].copy()
    eigs = eigs.rename(columns={e1_col: "E1"})

    merged = bins.merge(eigs, on=["chrom", "start", "end"], how="left", validate="1:1")
    if flip_e1:
        merged["E1"] = -merged["E1"]

    if merged["E1"].notna().sum() == 0:
        raise ValueError("No valid E1 values after merging bins with eigs.tsv")

    return merged


def classify_bins(merged: pd.DataFrame, weak_abs_e1_quantile: float = 0.0) -> pd.DataFrame:
    """
    Assign states:
      A : E1 > 0 and |E1| >= cutoff
      B : E1 < 0 and |E1| >= cutoff
      N : weak / NA bins
    """
    out = merged.copy()
    e1 = out["E1"].astype(float).values

    valid = np.isfinite(e1)
    if valid.sum() == 0:
        raise ValueError("No finite E1 values found")

    if weak_abs_e1_quantile > 0:
        cutoff = np.nanquantile(np.abs(e1[valid]), weak_abs_e1_quantile)
    else:
        cutoff = 0.0

    state = np.array(["N"] * len(out), dtype=object)
    strong = valid & (np.abs(e1) >= cutoff)

    state[strong & (e1 > 0)] = "A"
    state[strong & (e1 < 0)] = "B"
    out["state"] = state
    return out


def call_domains_from_states(df: pd.DataFrame, min_domain_bins: int = 3):
    """
    Call contiguous A/B runs as domains.
    Coordinates are chromosome-local bin indices: [start_bin, end_bin).
    """
    domains_by_chrom = defaultdict(list)

    for chrom, sub in df.groupby("chrom", sort=False):
        sub = sub.reset_index(drop=True)
        states = sub["state"].tolist()

        run_state = None
        run_start = None

        def flush_run(end_idx):
            nonlocal run_state, run_start
            if run_state in {"A", "B"} and run_start is not None:
                run_len = end_idx - run_start
                if run_len >= min_domain_bins:
                    rec = {
                        "chrom": chrom,
                        "state": run_state,
                        "start_bin": int(run_start),
                        "end_bin": int(end_idx),
                        "len_bins": int(run_len),
                        "start_bp": int(sub.loc[run_start, "start"]),
                        "end_bp": int(sub.loc[end_idx - 1, "end"]),
                    }
                    domains_by_chrom[chrom].append(rec)
            run_state = None
            run_start = None

        for i, s in enumerate(states):
            if s in {"A", "B"}:
                if run_state is None:
                    run_state = s
                    run_start = i
                elif s != run_state:
                    flush_run(i)
                    run_state = s
                    run_start = i
            else:
                flush_run(i)

        flush_run(len(states))

    return domains_by_chrom


# -----------------------------
# Pair building
# -----------------------------
def build_same_state_pairs(
    domains_by_chrom,
    binsize: int,
    which: str,
    min_gap_bp: int = 0,
    max_gap_bp: int = None,
):
    """
    Build cis same-state domain pairs on each chromosome.
    Pair distance is defined as genomic gap between domain edges:
      gap_bp = start2 - end1
    """
    assert which in {"A", "B"}

    pairs_by_chrom = defaultdict(list)

    for chrom, domains in domains_by_chrom.items():
        dd = [d for d in domains if d["state"] == which]
        dd = sorted(dd, key=lambda x: x["start_bin"])
        n = len(dd)
        if n < 2:
            continue

        for i in range(n - 1):
            d1 = dd[i]
            for j in range(i + 1, n):
                d2 = dd[j]
                gap_bins = d2["start_bin"] - d1["end_bin"]
                gap_bp = gap_bins * binsize

                if gap_bp < min_gap_bp:
                    continue
                if max_gap_bp is not None and gap_bp > max_gap_bp:
                    break

                pairs_by_chrom[chrom].append((d1, d2))

    return pairs_by_chrom


# -----------------------------
# Rescaling utilities
# -----------------------------
def bilinear_resize(arr: np.ndarray, out_h: int, out_w: int) -> np.ndarray:
    in_h, in_w = arr.shape
    if in_h == out_h and in_w == out_w:
        return arr.copy()

    y = np.linspace(0, in_h - 1, out_h)
    x = np.linspace(0, in_w - 1, out_w)

    y0 = np.floor(y).astype(int)
    x0 = np.floor(x).astype(int)
    y1 = np.clip(y0 + 1, 0, in_h - 1)
    x1 = np.clip(x0 + 1, 0, in_w - 1)

    wy = y - y0
    wx = x - x0

    Ia = arr[y0[:, None], x0[None, :]]
    Ib = arr[y0[:, None], x1[None, :]]
    Ic = arr[y1[:, None], x0[None, :]]
    Id = arr[y1[:, None], x1[None, :]]

    wa = (1 - wy)[:, None] * (1 - wx)[None, :]
    wb = (1 - wy)[:, None] * wx[None, :]
    wc = wy[:, None] * (1 - wx)[None, :]
    wd = wy[:, None] * wx[None, :]

    return Ia * wa + Ib * wb + Ic * wc + Id * wd


def resize_nan_aware(arr: np.ndarray, out_size: int) -> np.ndarray:
    mask = np.isfinite(arr).astype(float)
    num = np.nan_to_num(arr, nan=0.0)

    num_r = bilinear_resize(num, out_size, out_size)
    den_r = bilinear_resize(mask, out_size, out_size)

    out = np.full((out_size, out_size), np.nan, dtype=float)
    good = den_r > 1e-12
    out[good] = num_r[good] / den_r[good]
    return out


# -----------------------------
# O/E extraction and averaging
# -----------------------------
def extract_oe_block_rescaled(
    mat: np.ndarray,
    expected_1d: np.ndarray,
    d1: dict,
    d2: dict,
    out_size: int = 51,
    flank_frac: float = 1.0,
    skip_edge_domains: bool = True,
):
    """
    Extract a same-compartment domain-pair block, with domain-size-scaled flanks,
    convert to obs/exp, then resize to out_size x out_size.
    """
    n = mat.shape[0]

    len1 = d1["len_bins"]
    len2 = d2["len_bins"]

    pad1 = max(1, int(round(len1 * flank_frac)))
    pad2 = max(1, int(round(len2 * flank_frac)))

    rs_desired = d1["start_bin"] - pad1
    re_desired = d1["end_bin"] + pad1
    cs_desired = d2["start_bin"] - pad2
    ce_desired = d2["end_bin"] + pad2

    if skip_edge_domains:
        if rs_desired < 0 or re_desired > n or cs_desired < 0 or ce_desired > n:
            return None

    rs = max(0, rs_desired)
    re = min(n, re_desired)
    cs = max(0, cs_desired)
    ce = min(n, ce_desired)

    obs = mat[rs:re, cs:ce]
    if obs.size == 0:
        return None

    row_idx = np.arange(rs, re)
    col_idx = np.arange(cs, ce)
    dmat = np.abs(row_idx[:, None] - col_idx[None, :])

    exp_block = np.full(obs.shape, np.nan, dtype=float)
    valid = dmat < len(expected_1d)
    exp_block[valid] = expected_1d[dmat[valid]]

    with np.errstate(divide="ignore", invalid="ignore"):
        oe = obs / exp_block

    oe[~np.isfinite(oe)] = np.nan
    oe[exp_block <= 0] = np.nan

    return resize_nan_aware(oe, out_size=out_size)


def average_rescaled_blocks_for_group(
    clr: cooler.Cooler,
    expected_dict,
    pairs_by_chrom,
    out_size: int = 51,
    flank_frac: float = 1.0,
    skip_edge_domains: bool = True,
    max_pairs_per_group: int = 50000,
    random_seed: int = 12345,
):
    rng = np.random.default_rng(random_seed)

    flat_pairs = []
    for chrom, plist in pairs_by_chrom.items():
        for p in plist:
            flat_pairs.append((chrom, p[0], p[1]))

    if len(flat_pairs) == 0:
        return np.full((out_size, out_size), np.nan), 0

    if max_pairs_per_group is not None and len(flat_pairs) > max_pairs_per_group:
        idx = rng.choice(len(flat_pairs), size=max_pairs_per_group, replace=False)
        flat_pairs = [flat_pairs[i] for i in idx]

    pairs_by_chrom2 = defaultdict(list)
    for chrom, d1, d2 in flat_pairs:
        pairs_by_chrom2[chrom].append((d1, d2))

    sum_mat = np.zeros((out_size, out_size), dtype=float)
    cnt_mat = np.zeros((out_size, out_size), dtype=float)
    used_pairs = 0

    for chrom in clr.chromnames:
        plist = pairs_by_chrom2.get(chrom, None)
        if not plist:
            continue

        expected_1d = expected_dict.get(chrom, None)
        if expected_1d is None:
            print(f"[WARN] {chrom} not found in expected.tsv, skipped", file=sys.stderr)
            continue

        mat = clr.matrix(balance=True).fetch(chrom)

        for d1, d2 in plist:
            block = extract_oe_block_rescaled(
                mat=mat,
                expected_1d=expected_1d,
                d1=d1,
                d2=d2,
                out_size=out_size,
                flank_frac=flank_frac,
                skip_edge_domains=skip_edge_domains,
            )
            if block is None:
                continue

            good = np.isfinite(block)
            if good.sum() == 0:
                continue

            sum_mat[good] += block[good]
            cnt_mat[good] += 1.0
            used_pairs += 1

    avg = np.full((out_size, out_size), np.nan, dtype=float)
    ok = cnt_mat > 0
    avg[ok] = sum_mat[ok] / cnt_mat[ok]
    return avg, used_pairs


# -----------------------------
# Plotting
# -----------------------------
def set_plot_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 10,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.linewidth": 0.8,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def plot_panel(
    result_dict,
    sample_order,
    pair_counts,
    out_svg,
    vmin=0.5,
    vmax=2.0,
    cmap="coolwarm",
):
    n = len(sample_order)
    fig_w = max(4.5, 1.9 * n + 1.2)
    fig_h = 3.5

    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(
        nrows=2,
        ncols=n + 1,
        width_ratios=[1] * n + [0.08],
        wspace=0.16,
        hspace=0.14
    )

    axes = np.empty((2, n), dtype=object)
    cax = fig.add_subplot(gs[:, -1])

    norm = colors.TwoSlopeNorm(vmin=vmin, vcenter=1.0, vmax=vmax)
    im = None

    for c, sample in enumerate(sample_order):
        mats = [result_dict[sample]["AA"], result_dict[sample]["BB"]]

        for r, mat in enumerate(mats):
            ax = fig.add_subplot(gs[r, c])
            axes[r, c] = ax

            im = ax.imshow(
                mat,
                origin="lower",
                cmap=cmap,
                norm=norm,
                interpolation="nearest",
                aspect="equal",
            )

            ax.set_xticks([])
            ax.set_yticks([])

            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_linewidth(0.8)

            if r == 0:
                ax.set_title(sample, pad=4)

        if c == 0:
            axes[0, c].set_ylabel("AA\ncis", rotation=0, labelpad=18, va="center", fontsize=10)
            axes[1, c].set_ylabel("BB\ncis", rotation=0, labelpad=18, va="center", fontsize=10)

    cbar = fig.colorbar(im, cax=cax, ticks=[vmin, 1.0, vmax])
    cbar.ax.set_yticklabels([str(vmin), "1", str(vmax)])
    cbar.set_label("Average obs/exp contact frequency", rotation=270, labelpad=16)

    fig.savefig(out_svg, format="svg", dpi=300, bbox_inches="tight")
    plt.close(fig)

    pair_tsv = os.path.splitext(out_svg)[0] + ".pair_counts.tsv"
    rows = []
    for sample in sample_order:
        rows.append([sample, "AA", pair_counts[sample]["AA"]])
        rows.append([sample, "BB", pair_counts[sample]["BB"]])
    pd.DataFrame(rows, columns=["sample", "group", "n_pairs"]).to_csv(pair_tsv, sep="\t", index=False)


# -----------------------------
# Main
# -----------------------------
def main():
    parser = argparse.ArgumentParser(
        description="Plot cis AA/BB compartment average plots in TAD-like rescaled obs/exp style"
    )
    parser.add_argument(
        "--samples",
        required=True,
        help="Sample sheet TSV with columns: sample, mcool_uri, eigs_tsv, expected_tsv, flip_e1(optional)"
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output SVG path"
    )
    parser.add_argument(
        "--weak-abs-e1-quantile",
        type=float,
        default=0.1,
        help="Drop weakest bins by abs(E1) before calling domains (default: 0.1)"
    )
    parser.add_argument(
        "--min-domain-bins",
        type=int,
        default=3,
        help="Minimum contiguous A/B run length in bins to call a domain (default: 3)"
    )
    parser.add_argument(
        "--min-gap-bp",
        type=int,
        default=0,
        help="Minimum gap between paired domains in bp (default: 0)"
    )
    parser.add_argument(
        "--max-gap-bp",
        type=int,
        default=None,
        help="Maximum gap between paired domains in bp (default: None)"
    )
    parser.add_argument(
        "--flank-frac",
        type=float,
        default=1.0,
        help="Flank size as a fraction of domain size on each side (default: 1.0)"
    )
    parser.add_argument(
        "--out-size",
        type=int,
        default=51,
        help="Output matrix size after rescaling, e.g. 51 means 51x51 (default: 51)"
    )
    parser.add_argument(
        "--max-pairs-per-group",
        type=int,
        default=50000,
        help="Maximum number of domain pairs per sample per group after random subsampling (default: 50000)"
    )
    parser.add_argument(
        "--random-seed",
        type=int,
        default=12345,
        help="Random seed for pair subsampling (default: 12345)"
    )
    parser.add_argument(
        "--keep-edge-domains",
        action="store_true",
        help="Keep domain pairs near chromosome edges instead of skipping incomplete flank windows"
    )
    parser.add_argument(
        "--vmin",
        type=float,
        default=0.5,
        help="Color scale min for obs/exp (default: 0.5)"
    )
    parser.add_argument(
        "--vmax",
        type=float,
        default=2.0,
        help="Color scale max for obs/exp (default: 2.0)"
    )

    args = parser.parse_args()
    set_plot_style()

    sample_df = pd.read_csv(args.samples, sep="\t")
    required_cols = {"sample", "mcool_uri", "eigs_tsv", "expected_tsv"}
    if not required_cols.issubset(sample_df.columns):
        raise ValueError(f"Sample sheet must contain columns: {required_cols}")

    if "flip_e1" not in sample_df.columns:
        sample_df["flip_e1"] = 0

    result_dict = {}
    pair_counts = {}
    sample_order = []

    for _, row in sample_df.iterrows():
        sample = str(row["sample"])
        mcool_uri = str(row["mcool_uri"])
        eigs_tsv = str(row["eigs_tsv"])
        expected_tsv = str(row["expected_tsv"])
        flip_e1 = bool(int(row["flip_e1"]))

        print(f"[INFO] Processing {sample}", file=sys.stderr)
        print(f"[INFO]   cooler   : {mcool_uri}", file=sys.stderr)
        print(f"[INFO]   eigs     : {eigs_tsv}", file=sys.stderr)
        print(f"[INFO]   expected : {expected_tsv}", file=sys.stderr)
        print(f"[INFO]   flip_e1  : {flip_e1}", file=sys.stderr)

        clr = cooler.Cooler(mcool_uri)
        if clr.binsize is None:
            raise ValueError(f"Cannot infer binsize from {mcool_uri}")

        merged = load_bins_and_e1(clr, eigs_tsv, flip_e1=flip_e1)
        merged = classify_bins(merged, weak_abs_e1_quantile=args.weak_abs_e1_quantile)
        domains_by_chrom = call_domains_from_states(
            merged,
            min_domain_bins=args.min_domain_bins,
        )
        expected_dict = load_expected(expected_tsv)

        aa_pairs = build_same_state_pairs(
            domains_by_chrom=domains_by_chrom,
            binsize=clr.binsize,
            which="A",
            min_gap_bp=args.min_gap_bp,
            max_gap_bp=args.max_gap_bp,
        )
        bb_pairs = build_same_state_pairs(
            domains_by_chrom=domains_by_chrom,
            binsize=clr.binsize,
            which="B",
            min_gap_bp=args.min_gap_bp,
            max_gap_bp=args.max_gap_bp,
        )

        aa_avg, aa_n = average_rescaled_blocks_for_group(
            clr=clr,
            expected_dict=expected_dict,
            pairs_by_chrom=aa_pairs,
            out_size=args.out_size,
            flank_frac=args.flank_frac,
            skip_edge_domains=not args.keep_edge_domains,
            max_pairs_per_group=args.max_pairs_per_group,
            random_seed=args.random_seed,
        )
        bb_avg, bb_n = average_rescaled_blocks_for_group(
            clr=clr,
            expected_dict=expected_dict,
            pairs_by_chrom=bb_pairs,
            out_size=args.out_size,
            flank_frac=args.flank_frac,
            skip_edge_domains=not args.keep_edge_domains,
            max_pairs_per_group=args.max_pairs_per_group,
            random_seed=args.random_seed + 1,
        )

        result_dict[sample] = {"AA": aa_avg, "BB": bb_avg}
        pair_counts[sample] = {"AA": aa_n, "BB": bb_n}
        sample_order.append(sample)

        print(f"[INFO]   used AA pairs: {aa_n}", file=sys.stderr)
        print(f"[INFO]   used BB pairs: {bb_n}", file=sys.stderr)

    plot_panel(
        result_dict=result_dict,
        sample_order=sample_order,
        pair_counts=pair_counts,
        out_svg=args.out,
        vmin=args.vmin,
        vmax=args.vmax,
    )

    print(f"[INFO] Done. Output: {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()