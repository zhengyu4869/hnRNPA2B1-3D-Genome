#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import sys
import tempfile
import subprocess
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional, TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, ttest_rel

if TYPE_CHECKING:
    import cooler


@dataclass
class DomainFeature:
    feature_id: str
    chrom: str
    start: int
    end: int
    bin_start: int
    bin_end: int
    nbins: int


@dataclass
class InterFeature:
    feature_id: str
    chrom: str
    left_id: str
    right_id: str
    left_bin_start: int
    left_bin_end: int
    right_bin_start: int
    right_bin_end: int
    left_start: int
    left_end: int
    right_start: int
    right_end: int
    npixels: int


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Compare intra-TAD and inter-TAD interaction strengths between two groups of .cool/.mcool files. "
            "Recommended workflow: provide two TAD files and build a shared consensus TAD set first. "
            "The script computes balanced observed/expected by default and produces TSV tables plus SVG plots."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--group1", nargs="+", required=True,
                        help="Group 1 cooler paths. Accepts .cool or .mcool. For .mcool, use --resolution unless URI already contains '::'.")
    parser.add_argument("--group2", nargs="+", required=True,
                        help="Group 2 cooler paths. Accepts .cool or .mcool. For .mcool, use --resolution unless URI already contains '::'.")
    parser.add_argument("--group1-name", default="group1", help="Name for group 1.")
    parser.add_argument("--group2-name", default="group2", help="Name for group 2.")
    parser.add_argument("--sample-names1", nargs="*", default=None,
                        help="Optional sample names for group 1, same order as --group1.")
    parser.add_argument("--sample-names2", nargs="*", default=None,
                        help="Optional sample names for group 2, same order as --group2.")
    parser.add_argument("--resolution", type=int, default=None,
                        help="Resolution to read from .mcool. Ignored when input path already contains '::'.")

    dom = parser.add_argument_group("domain input")
    dom.add_argument("--tads", default=None,
                     help="A precomputed shared/consensus TAD BED-like file. First 3 columns must be chrom, start, end.")
    dom.add_argument("--tads-a", default=None,
                     help="TAD BED-like file for condition A / group 1, used to build a shared consensus TAD set together with --tads-b.")
    dom.add_argument("--tads-b", default=None,
                     help="TAD BED-like file for condition B / group 2, used to build a shared consensus TAD set together with --tads-a.")
    dom.add_argument("--boundaries", default=None,
                     help="Boundary file. Can be BED3-like filtered boundaries, or a cooltools insulation table. Use only if TAD files are not available.")
    dom.add_argument("--boundary-column", default=None,
                     help="When --boundaries is a cooltools insulation table, use this boolean column to select boundaries, e.g. is_boundary_100000.")
    dom.add_argument("--include-chrom-edges", action="store_true",
                     help="When reconstructing domains from boundaries, also create edge domains from chromosome start/end.")

    merge = parser.add_argument_group("consensus TAD merge options")
    merge.add_argument("--consensus-method", choices=["mean", "intersection", "union", "referenceA", "referenceB"], default="mean",
                       help="How to convert matched TAD pairs into a consensus/shared TAD interval.")
    merge.add_argument("--min-reciprocal-overlap", type=float, default=0.5,
                       help="Minimum reciprocal overlap for matching TADs between --tads-a and --tads-b.")
    merge.add_argument("--boundary-tol-bins", type=int, default=2,
                       help="Alternative matching rule: both start and end boundaries must be within this many bins.")

    calc = parser.add_argument_group("calculation")
    calc.add_argument("--ignore-diags", type=int, default=2,
                      help="Number of diagonals to ignore, matching cooltools expected-cis convention.")
    calc.add_argument("--min-tad-bins", type=int, default=3,
                      help="Minimum number of bins required for a TAD to be kept.")
    calc.add_argument("--min-inter-pixels", type=int, default=9,
                      help="Minimum number of valid pixels required for an inter-TAD block.")
    calc.add_argument("--use-raw", action="store_true",
                      help="Use raw counts instead of balanced values. By default balanced values are used.")
    calc.add_argument("--weight-name", default="weight",
                      help="Cooler weight column to use when balanced values are used.")
    calc.add_argument("--nproc", type=int, default=4,
                      help="Threads/processes passed to cooltools expected-cis.")
    calc.add_argument("--stat-test", choices=["wilcoxon", "ttest"], default="wilcoxon",
                      help="Statistical test used on matched feature means between groups.")

    plot = parser.add_argument_group("plots")
    plot.add_argument("--no-plots", action="store_true", help="Do not generate plots.")
    plot.add_argument("--plot-format", choices=["svg", "png", "pdf"], default="svg", help="Plot format.")
    plot.add_argument("--plot-dpi", type=int, default=300, help="DPI for raster formats.")

    parser.add_argument("--outprefix", required=True, help="Output prefix.")
    return parser.parse_args()


def get_cooler_module():
    try:
        import cooler
        return cooler
    except ImportError as e:
        raise SystemExit(
            "ERROR: Python package 'cooler' is not available in the current environment.\n"
            "Please install cooler (and cooltools) first, for example:\n"
            "  conda install -c conda-forge -c bioconda cooler cooltools matplotlib\n"
            "or:\n"
            "  pip install cooler cooltools matplotlib"
        ) from e


def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def resolve_cooler_uri(path: str, resolution: Optional[int]) -> str:
    if "::" in path:
        return path
    if path.endswith(".mcool"):
        if resolution is None:
            raise ValueError(f"Input {path} is .mcool but --resolution was not provided.")
        return f"{path}::resolutions/{resolution}"
    return path


def infer_sample_names(paths: List[str], custom_names: Optional[List[str]]) -> List[str]:
    if custom_names is not None and len(custom_names) > 0:
        if len(custom_names) != len(paths):
            raise ValueError("Length of custom sample names does not match number of files.")
        return custom_names
    names = []
    for p in paths:
        base = os.path.basename(p.split("::")[0])
        for suf in [".mcool", ".cool", ".hic"]:
            if base.endswith(suf):
                base = base[:-len(suf)]
        names.append(base)
    return names


def open_clr(uri: str):
    cooler = get_cooler_module()
    return cooler.Cooler(uri)


def choose_expected_column(df: pd.DataFrame, use_raw: bool) -> str:
    if use_raw:
        candidates = ["count.avg", "count.avg.smoothed.agg", "count.avg.smoothed"]
    else:
        candidates = ["balanced.avg.smoothed.agg", "balanced.avg.smoothed", "balanced.avg"]
    for c in candidates:
        if c in df.columns:
            return c
    raise ValueError(f"Could not find a usable expected column. Available columns: {list(df.columns)}")


def parse_bool_like(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    s = series.astype(str).str.strip().str.lower()
    return s.isin(["true", "1", "t", "yes", "y"])


def read_bed3_or_header_tsv(path: str) -> pd.DataFrame:
    try:
        df = pd.read_csv(path, sep="\t", comment="#")
        if {"chrom", "start", "end"}.issubset(df.columns):
            return df
    except Exception:
        pass
    df = pd.read_csv(path, sep="\t", comment="#", header=None)
    if df.shape[1] < 3:
        raise ValueError(f"{path} has fewer than 3 columns.")
    df = df.iloc[:, :3].copy()
    df.columns = ["chrom", "start", "end"]
    return df


def load_domains_from_tads(path: str) -> pd.DataFrame:
    df = read_bed3_or_header_tsv(path)[["chrom", "start", "end"]].copy()
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    df = df[df["end"] > df["start"]].copy()
    df = df.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    return df


def load_domains_from_boundaries(boundary_path: str,
                                 boundary_column: Optional[str],
                                 ref_clr,
                                 include_chrom_edges: bool) -> pd.DataFrame:
    df_head = pd.read_csv(boundary_path, sep="\t", comment="#")
    if {"chrom", "start", "end"}.issubset(df_head.columns):
        if boundary_column is not None:
            if boundary_column not in df_head.columns:
                raise ValueError(f"--boundary-column {boundary_column} not found in {boundary_path}")
            bdf = df_head.loc[parse_bool_like(df_head[boundary_column]), ["chrom", "start", "end"]].copy()
        else:
            bdf = df_head[["chrom", "start", "end"]].copy()
    else:
        df = pd.read_csv(boundary_path, sep="\t", comment="#", header=None)
        if df.shape[1] < 3:
            raise ValueError(f"{boundary_path} has fewer than 3 columns.")
        bdf = df.iloc[:, :3].copy()
        bdf.columns = ["chrom", "start", "end"]

    bdf["start"] = bdf["start"].astype(int)
    bdf["end"] = bdf["end"].astype(int)
    bdf = bdf[bdf["end"] > bdf["start"]].copy()
    bdf = bdf.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    chromsizes = ref_clr.chromsizes.to_dict()
    domains = []
    for chrom, sub in bdf.groupby("chrom", sort=False):
        sub = sub.sort_values(["start", "end"]).reset_index(drop=True)
        if len(sub) < 2 and not include_chrom_edges:
            continue

        if include_chrom_edges and len(sub) >= 1:
            first_start = 0
            first_end = int(sub.iloc[0]["start"])
            if first_end > first_start:
                domains.append((chrom, first_start, first_end))

        for i in range(len(sub) - 1):
            start = int(sub.iloc[i]["end"])
            end = int(sub.iloc[i + 1]["start"])
            if end > start:
                domains.append((chrom, start, end))

        if include_chrom_edges and len(sub) >= 1:
            last_start = int(sub.iloc[-1]["end"])
            last_end = int(chromsizes.get(chrom, 0))
            if last_end > last_start:
                domains.append((chrom, last_start, last_end))

    ddf = pd.DataFrame(domains, columns=["chrom", "start", "end"])
    ddf = ddf.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
    return ddf


def overlap_len(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def snap_to_bin(x: int, binsize: int) -> int:
    return int(round(float(x) / float(binsize)) * binsize)


def make_consensus_interval(a_row, b_row, method: str, binsize: int, chromsize: int) -> Optional[Tuple[int, int]]:
    a_start, a_end = int(a_row.start), int(a_row.end)
    b_start, b_end = int(b_row.start), int(b_row.end)

    if method == "mean":
        start = snap_to_bin(int(round((a_start + b_start) / 2.0)), binsize)
        end = snap_to_bin(int(round((a_end + b_end) / 2.0)), binsize)
    elif method == "intersection":
        start = max(a_start, b_start)
        end = min(a_end, b_end)
    elif method == "union":
        start = min(a_start, b_start)
        end = max(a_end, b_end)
    elif method == "referenceA":
        start, end = a_start, a_end
    elif method == "referenceB":
        start, end = b_start, b_end
    else:
        raise ValueError(f"Unsupported consensus method: {method}")

    start = max(0, start)
    end = min(chromsize, end)
    if end <= start:
        return None
    return start, end


def build_shared_consensus_tads(tads_a: pd.DataFrame,
                                tads_b: pd.DataFrame,
                                binsize: int,
                                chromsizes: Dict[str, int],
                                min_reciprocal_overlap: float,
                                boundary_tol_bins: int,
                                consensus_method: str) -> pd.DataFrame:
    tol_bp = int(boundary_tol_bins) * int(binsize)
    rows = []

    shared_chroms = [c for c in tads_a["chrom"].unique() if c in set(tads_b["chrom"].unique())]
    for chrom in shared_chroms:
        a_sub = tads_a[tads_a["chrom"] == chrom].reset_index(drop=True)
        b_sub = tads_b[tads_b["chrom"] == chrom].reset_index(drop=True)
        candidates = []
        for ia, a in a_sub.iterrows():
            a_len = int(a.end) - int(a.start)
            if a_len <= 0:
                continue
            for ib, b in b_sub.iterrows():
                b_len = int(b.end) - int(b.start)
                if b_len <= 0:
                    continue
                ov = overlap_len(int(a.start), int(a.end), int(b.start), int(b.end))
                rec_a = ov / a_len if a_len > 0 else 0.0
                rec_b = ov / b_len if b_len > 0 else 0.0
                start_diff = abs(int(a.start) - int(b.start))
                end_diff = abs(int(a.end) - int(b.end))
                boundary_ok = (start_diff <= tol_bp) and (end_diff <= tol_bp)
                overlap_ok = (rec_a >= min_reciprocal_overlap) and (rec_b >= min_reciprocal_overlap)
                if not (boundary_ok or overlap_ok):
                    continue
                candidates.append({
                    "ia": ia,
                    "ib": ib,
                    "boundary_ok": int(boundary_ok),
                    "min_rec": min(rec_a, rec_b),
                    "ov": ov,
                    "boundary_diff": start_diff + end_diff,
                })

        candidates = sorted(
            candidates,
            key=lambda x: (x["boundary_ok"], x["min_rec"], x["ov"], -x["boundary_diff"]),
            reverse=True,
        )
        used_a = set()
        used_b = set()
        for cand in candidates:
            if cand["ia"] in used_a or cand["ib"] in used_b:
                continue
            a = a_sub.iloc[cand["ia"]]
            b = b_sub.iloc[cand["ib"]]
            interval = make_consensus_interval(a, b, consensus_method, binsize, int(chromsizes[chrom]))
            if interval is None:
                continue
            start, end = interval
            rows.append((chrom, start, end,
                         int(a.start), int(a.end), int(b.start), int(b.end),
                         cand["min_rec"], cand["ov"], cand["boundary_diff"]))
            used_a.add(cand["ia"])
            used_b.add(cand["ib"])

    out = pd.DataFrame(rows, columns=[
        "chrom", "start", "end",
        "sourceA_start", "sourceA_end", "sourceB_start", "sourceB_end",
        "min_reciprocal_overlap", "overlap_bp", "boundary_diff_bp"
    ])
    if out.empty:
        return out[["chrom", "start", "end"]]

    out = out[out["end"] > out["start"]].copy()
    out = out.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    dedup = []
    for chrom, sub in out.groupby("chrom", sort=False):
        prev = None
        for row in sub.itertuples(index=False):
            cur = (row.chrom, int(row.start), int(row.end))
            if prev is not None and cur[1] < prev[2]:
                continue
            dedup.append(cur)
            prev = cur
    ddf = pd.DataFrame(dedup, columns=["chrom", "start", "end"])
    return ddf


def build_domain_features(domains_df: pd.DataFrame, ref_clr, min_tad_bins: int) -> List[DomainFeature]:
    features = []
    bins_selector = ref_clr.bins()
    chromsizes = ref_clr.chromsizes.to_dict()

    for row in domains_df.itertuples(index=False):
        if row.chrom not in chromsizes:
            continue
        region_start = max(0, int(row.start))
        region_end = min(int(chromsizes[row.chrom]), int(row.end))
        if region_end <= region_start:
            continue
        region = f"{row.chrom}:{region_start}-{region_end}"
        bins = bins_selector.fetch(region)
        if bins.empty:
            continue
        bstart = int(bins.index[0])
        bend = int(bins.index[-1]) + 1
        nbins = bend - bstart
        if nbins < min_tad_bins:
            continue
        fstart = int(bins.iloc[0]["start"])
        fend = int(bins.iloc[-1]["end"])
        if fend <= fstart:
            continue
        fid = f"{row.chrom}:{fstart}-{fend}"
        features.append(DomainFeature(
            feature_id=fid,
            chrom=row.chrom,
            start=fstart,
            end=fend,
            bin_start=bstart,
            bin_end=bend,
            nbins=nbins,
        ))
    return features


def build_inter_features(domain_features: List[DomainFeature], min_inter_pixels: int) -> List[InterFeature]:
    inter = []
    by_chrom: Dict[str, List[DomainFeature]] = {}
    for f in domain_features:
        by_chrom.setdefault(f.chrom, []).append(f)
    for chrom, feats in by_chrom.items():
        feats = sorted(feats, key=lambda x: (x.start, x.end))
        feats = [x for x in feats if x.end > x.start]
        for i in range(len(feats) - 1):
            left = feats[i]
            right = feats[i + 1]
            if right.start < left.end:
                continue
            npix = (left.bin_end - left.bin_start) * (right.bin_end - right.bin_start)
            if npix < min_inter_pixels:
                continue
            fid = f"{left.feature_id}__{right.feature_id}"
            inter.append(InterFeature(
                feature_id=fid,
                chrom=chrom,
                left_id=left.feature_id,
                right_id=right.feature_id,
                left_bin_start=left.bin_start,
                left_bin_end=left.bin_end,
                right_bin_start=right.bin_start,
                right_bin_end=right.bin_end,
                left_start=left.start,
                left_end=left.end,
                right_start=right.start,
                right_end=right.end,
                npixels=npix,
            ))
    return inter


def run_expected_cis(cool_uri: str,
                     out_tsv: str,
                     ignore_diags: int,
                     nproc: int,
                     use_raw: bool,
                     weight_name: str):
    cmd = [
        "cooltools", "expected-cis",
        cool_uri,
        "-o", out_tsv,
        "--ignore-diags", str(ignore_diags),
        "--nproc", str(nproc),
    ]
    if use_raw:
        cmd.extend(["--clr-weight-name", ""])
    else:
        cmd.extend(["--clr-weight-name", weight_name])

    eprint("Running:", " ".join([repr(x) if x == "" else x for x in cmd]))
    try:
        subprocess.run(cmd, check=True)
    except FileNotFoundError as e:
        raise SystemExit(
            "ERROR: 'cooltools' command was not found in PATH.\n"
            "Please install cooltools in the current environment, for example:\n"
            "  conda install -c conda-forge -c bioconda cooltools\n"
            "or:\n"
            "  pip install cooltools"
        ) from e


def build_expected_map(expected_tsv: str, use_raw: bool) -> Dict[str, np.ndarray]:
    df = pd.read_csv(expected_tsv, sep="\t")
    col = choose_expected_column(df, use_raw=use_raw)
    region_col = None
    for c in ["region1", "region"]:
        if c in df.columns:
            region_col = c
            break
    if region_col is None:
        raise ValueError("Expected table must contain column 'region1' or 'region'.")
    exp_map = {}
    for region, sub in df.groupby(region_col, sort=False):
        sub = sub.sort_values("dist")
        maxdist = int(sub["dist"].max())
        arr = np.full(maxdist + 1, np.nan, dtype=float)
        arr[sub["dist"].to_numpy(dtype=int)] = sub[col].to_numpy(dtype=float)
        exp_map[str(region)] = arr
    return exp_map


def get_expected_values_for_diag(diag: np.ndarray, exp_vec: np.ndarray) -> np.ndarray:
    out = np.full(diag.shape, np.nan, dtype=float)
    valid = diag < len(exp_vec)
    out[valid] = exp_vec[diag[valid]]
    return out


def compute_intra_score(clr,
                        feature: DomainFeature,
                        exp_map: Dict[str, np.ndarray],
                        ignore_diags: int,
                        use_raw: bool,
                        weight_name: str) -> Tuple[float, int]:
    matrix = clr.matrix(balance=(False if use_raw else weight_name))[feature.bin_start:feature.bin_end,
                                                                     feature.bin_start:feature.bin_end]
    idx = np.arange(feature.bin_start, feature.bin_end)
    diag = np.abs(idx[None, :] - idx[:, None])
    exp = get_expected_values_for_diag(diag, exp_map[feature.chrom])
    with np.errstate(divide="ignore", invalid="ignore"):
        oe = matrix / exp
    mask = np.isfinite(oe)
    mask &= np.triu(np.ones_like(mask, dtype=bool), k=ignore_diags)
    n_valid = int(mask.sum())
    if n_valid == 0:
        return np.nan, 0
    return float(np.nanmean(oe[mask])), n_valid


def compute_inter_score(clr,
                        feature: InterFeature,
                        exp_map: Dict[str, np.ndarray],
                        ignore_diags: int,
                        use_raw: bool,
                        weight_name: str) -> Tuple[float, int]:
    matrix = clr.matrix(balance=(False if use_raw else weight_name))[feature.left_bin_start:feature.left_bin_end,
                                                                     feature.right_bin_start:feature.right_bin_end]
    left_idx = np.arange(feature.left_bin_start, feature.left_bin_end)
    right_idx = np.arange(feature.right_bin_start, feature.right_bin_end)
    diag = np.abs(right_idx[None, :] - left_idx[:, None])
    exp = get_expected_values_for_diag(diag, exp_map[feature.chrom])
    with np.errstate(divide="ignore", invalid="ignore"):
        oe = matrix / exp
    mask = np.isfinite(oe)
    mask &= (diag >= ignore_diags)
    n_valid = int(mask.sum())
    if n_valid == 0:
        return np.nan, 0
    return float(np.nanmean(oe[mask])), n_valid


def compare_bins_compatibility(ref, other):
    if ref.binsize != other.binsize:
        raise ValueError(f"Binsize mismatch: {ref.binsize} vs {other.binsize}")
    if list(ref.chromnames) != list(other.chromnames):
        raise ValueError("Chromosome names/order differ between coolers.")


def paired_test(x: np.ndarray, y: np.ndarray, method: str) -> Tuple[float, float]:
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    if len(x) == 0:
        return np.nan, np.nan
    if method == "wilcoxon":
        if np.allclose(x, y, equal_nan=True):
            return 0.0, 1.0
        stat, p = wilcoxon(x, y, alternative="two-sided", zero_method="wilcox")
        return float(stat), float(p)
    stat, p = ttest_rel(x, y, nan_policy="omit")
    return float(stat), float(p)


def summarize_and_test(feature_values: pd.DataFrame,
                       group1_name: str,
                       group2_name: str,
                       stat_test: str):
    grp = (
        feature_values
        .groupby(["metric_type", "feature_id", "chrom", "group"], as_index=False)["value"]
        .mean()
    )
    wide = (
        grp.pivot_table(index=["metric_type", "feature_id", "chrom"],
                        columns="group", values="value")
        .reset_index()
    )
    for col in [group1_name, group2_name]:
        if col not in wide.columns:
            wide[col] = np.nan
    wide = wide.rename(columns={
        group1_name: "group1_mean",
        group2_name: "group2_mean"
    })
    wide["delta_group2_minus_group1"] = wide["group2_mean"] - wide["group1_mean"]

    stats_rows = []
    for metric in ["intra", "inter"]:
        sub = wide[wide["metric_type"] == metric].copy()
        x = sub["group1_mean"].to_numpy(dtype=float)
        y = sub["group2_mean"].to_numpy(dtype=float)
        stat, p = paired_test(x, y, stat_test)
        mask = np.isfinite(x) & np.isfinite(y)
        stats_rows.append({
            "level": "feature",
            "metric_type": metric,
            "n": int(mask.sum()),
            "test": stat_test,
            "statistic": stat,
            "pvalue": p,
            "mean_delta_group2_minus_group1": float(np.nanmean(y[mask] - x[mask])) if mask.sum() > 0 else np.nan,
            "median_delta_group2_minus_group1": float(np.nanmedian(y[mask] - x[mask])) if mask.sum() > 0 else np.nan,
        })

        chrom_sub = (
            sub.groupby("chrom", as_index=False)[["group1_mean", "group2_mean"]]
            .mean()
        )
        x2 = chrom_sub["group1_mean"].to_numpy(dtype=float)
        y2 = chrom_sub["group2_mean"].to_numpy(dtype=float)
        stat2, p2 = paired_test(x2, y2, stat_test)
        mask2 = np.isfinite(x2) & np.isfinite(y2)
        stats_rows.append({
            "level": "chromosome",
            "metric_type": metric,
            "n": int(mask2.sum()),
            "test": stat_test,
            "statistic": stat2,
            "pvalue": p2,
            "mean_delta_group2_minus_group1": float(np.nanmean(y2[mask2] - x2[mask2])) if mask2.sum() > 0 else np.nan,
            "median_delta_group2_minus_group1": float(np.nanmedian(y2[mask2] - x2[mask2])) if mask2.sum() > 0 else np.nan,
        })

    stats_df = pd.DataFrame(stats_rows)

    sample_summary = (
        feature_values
        .groupby(["group", "sample", "metric_type"], as_index=False)["value"]
        .mean()
        .rename(columns={"value": "sample_mean"})
    )
    return wide, stats_df, sample_summary


def format_pvalue(p: float) -> str:
    if not np.isfinite(p):
        return "p=NA"
    if p < 1e-4:
        return "p<1e-4"
    return f"p={p:.3g}"


def make_plot(feature_summary: pd.DataFrame,
              sample_summary: pd.DataFrame,
              stats_df: pd.DataFrame,
              group1_name: str,
              group2_name: str,
              outprefix: str,
              plot_format: str,
              plot_dpi: int,
              use_raw: bool):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as e:
        raise SystemExit(
            "ERROR: matplotlib is required for plotting. Install it or run with --no-plots."
        ) from e

    def save_fig(fig, path):
        if plot_format in ["png"]:
            fig.savefig(path, dpi=plot_dpi, bbox_inches="tight")
        else:
            fig.savefig(path, bbox_inches="tight")
        plt.close(fig)

    for metric in ["intra", "inter"]:
        sub = feature_summary[feature_summary["metric_type"] == metric].copy()
        g1 = sub["group1_mean"].dropna().to_numpy(dtype=float)
        g2 = sub["group2_mean"].dropna().to_numpy(dtype=float)
        stat_row = stats_df[(stats_df["level"] == "feature") & (stats_df["metric_type"] == metric)]
        ptxt = format_pvalue(float(stat_row.iloc[0]["pvalue"])) if not stat_row.empty else "p=NA"

        fig, ax = plt.subplots(figsize=(4.8, 5.2))
        data = [g1, g2]
        parts = ax.violinplot(data, positions=[1, 2], widths=0.75, showmeans=False, showmedians=False, showextrema=False)
        for body in parts["bodies"]:
            body.set_alpha(0.35)
        ax.boxplot(data, positions=[1, 2], widths=0.28, patch_artist=False, showfliers=False)

        rng = np.random.default_rng(123)
        for i, arr in enumerate(data, start=1):
            if len(arr) == 0:
                continue
            jitter = rng.uniform(-0.08, 0.08, size=len(arr))
            ax.scatter(np.full(len(arr), i) + jitter, arr, s=8, alpha=0.35)

        ax.set_xticks([1, 2])
        ax.set_xticklabels([group1_name, group2_name])
        ax.set_ylabel("Mean contact / expected" if use_raw else "Mean observed/expected")
        ax.set_title(f"{metric}-TAD feature means ({ptxt})")
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        path = f"{outprefix}.feature_means.{metric}.{plot_format}"
        save_fig(fig, path)

    for metric in ["intra", "inter"]:
        sub = sample_summary[sample_summary["metric_type"] == metric].copy()
        g1 = sub[sub["group"] == group1_name]["sample_mean"].dropna().to_numpy(dtype=float)
        g2 = sub[sub["group"] == group2_name]["sample_mean"].dropna().to_numpy(dtype=float)

        fig, ax = plt.subplots(figsize=(4.8, 5.2))
        data = [g1, g2]
        ax.boxplot(data, positions=[1, 2], widths=0.34, patch_artist=False, showfliers=False)
        rng = np.random.default_rng(456)
        for i, arr in enumerate(data, start=1):
            if len(arr) == 0:
                continue
            jitter = rng.uniform(-0.08, 0.08, size=len(arr))
            ax.scatter(np.full(len(arr), i) + jitter, arr, s=30, alpha=0.8)
        ax.set_xticks([1, 2])
        ax.set_xticklabels([group1_name, group2_name])
        ax.set_ylabel("Per-sample mean contact/expected" if use_raw else "Per-sample mean observed/expected")
        ax.set_title(f"{metric}-TAD sample means")
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        path = f"{outprefix}.sample_means.{metric}.{plot_format}"
        save_fig(fig, path)

    delta_rows = []
    for metric in ["intra", "inter"]:
        sub = feature_summary[feature_summary["metric_type"] == metric].copy()
        vals = sub["delta_group2_minus_group1"].dropna().to_numpy(dtype=float)
        if len(vals) == 0:
            continue
        fig, ax = plt.subplots(figsize=(5.4, 4.6))
        ax.hist(vals, bins=40)
        ax.axvline(0, linestyle="--", linewidth=1)
        ax.set_xlabel(f"{group2_name} - {group1_name}")
        ax.set_ylabel("Number of features")
        ax.set_title(f"Delta distribution: {metric}-TAD")
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        path = f"{outprefix}.delta_hist.{metric}.{plot_format}"
        save_fig(fig, path)
        delta_rows.append((metric, path))


def validate_domain_input(args):
    n = sum([
        int(args.tads is not None),
        int(args.boundaries is not None),
        int((args.tads_a is not None) or (args.tads_b is not None)),
    ])
    if n != 1:
        raise ValueError("Use exactly one of: --tads ; --tads-a/--tads-b ; --boundaries")
    if (args.tads_a is None) ^ (args.tads_b is None):
        raise ValueError("--tads-a and --tads-b must be provided together.")


def main():
    args = parse_args()
    validate_domain_input(args)

    group1_uris = [resolve_cooler_uri(x, args.resolution) for x in args.group1]
    group2_uris = [resolve_cooler_uri(x, args.resolution) for x in args.group2]

    sample_names1 = infer_sample_names(group1_uris, args.sample_names1)
    sample_names2 = infer_sample_names(group2_uris, args.sample_names2)

    ref_clr = open_clr(group1_uris[0])
    binsize = int(ref_clr.binsize)
    chromsizes = ref_clr.chromsizes.to_dict()

    consensus_path = None
    if args.tads is not None:
        domains_df = load_domains_from_tads(args.tads)
        domain_source = "shared_tads"
    elif args.tads_a is not None and args.tads_b is not None:
        tads_a = load_domains_from_tads(args.tads_a)
        tads_b = load_domains_from_tads(args.tads_b)
        domains_df = build_shared_consensus_tads(
            tads_a=tads_a,
            tads_b=tads_b,
            binsize=binsize,
            chromsizes=chromsizes,
            min_reciprocal_overlap=args.min_reciprocal_overlap,
            boundary_tol_bins=args.boundary_tol_bins,
            consensus_method=args.consensus_method,
        )
        domain_source = f"consensus_from_two_tad_files:{args.consensus_method}"
        consensus_path = f"{args.outprefix}.consensus_tads.bed"
    else:
        domains_df = load_domains_from_boundaries(
            args.boundaries, args.boundary_column, ref_clr, args.include_chrom_edges
        )
        domain_source = "boundaries_reconstructed"

    if domains_df.empty:
        raise ValueError("No domains were loaded or built from the provided input.")

    domain_features = build_domain_features(domains_df, ref_clr, args.min_tad_bins)
    inter_features = build_inter_features(domain_features, args.min_inter_pixels)

    if len(domain_features) == 0:
        raise ValueError("No valid TAD/domain features retained after bin mapping and filtering.")
    if len(inter_features) == 0:
        raise ValueError("No valid adjacent inter-TAD features retained after filtering.")

    eprint(f"Loaded {len(domain_features)} intra-TAD features and {len(inter_features)} inter-TAD features.")

    all_records = []
    all_inputs = [(args.group1_name, sample_names1, group1_uris),
                  (args.group2_name, sample_names2, group2_uris)]

    with tempfile.TemporaryDirectory(prefix="compare_tad_expected_") as tmpdir:
        for group_name, sample_names, uris in all_inputs:
            for sample_name, uri in zip(sample_names, uris):
                eprint(f"[{group_name}] Processing {sample_name}: {uri}")
                clr = open_clr(uri)
                compare_bins_compatibility(ref_clr, clr)

                expected_tsv = os.path.join(tmpdir, f"{sample_name}.expected.tsv")
                run_expected_cis(
                    cool_uri=uri,
                    out_tsv=expected_tsv,
                    ignore_diags=args.ignore_diags,
                    nproc=args.nproc,
                    use_raw=args.use_raw,
                    weight_name=args.weight_name,
                )
                exp_map = build_expected_map(expected_tsv, use_raw=args.use_raw)

                missing_chroms = sorted(set([f.chrom for f in domain_features]) - set(exp_map))
                if missing_chroms:
                    raise ValueError(
                        f"Expected table for sample {sample_name} is missing chromosomes/regions: {missing_chroms}"
                    )

                for feat in domain_features:
                    score, n_valid = compute_intra_score(
                        clr, feat, exp_map, args.ignore_diags, args.use_raw, args.weight_name
                    )
                    all_records.append({
                        "group": group_name,
                        "sample": sample_name,
                        "metric_type": "intra",
                        "feature_id": feat.feature_id,
                        "chrom": feat.chrom,
                        "start": feat.start,
                        "end": feat.end,
                        "value": score,
                        "n_valid_pixels": n_valid,
                        "nbins": feat.nbins,
                    })

                for feat in inter_features:
                    score, n_valid = compute_inter_score(
                        clr, feat, exp_map, args.ignore_diags, args.use_raw, args.weight_name
                    )
                    all_records.append({
                        "group": group_name,
                        "sample": sample_name,
                        "metric_type": "inter",
                        "feature_id": feat.feature_id,
                        "chrom": feat.chrom,
                        "start": feat.left_start,
                        "end": feat.right_end,
                        "value": score,
                        "n_valid_pixels": n_valid,
                        "nbins": (feat.left_bin_end - feat.left_bin_start) + (feat.right_bin_end - feat.right_bin_start),
                    })

    feature_values = pd.DataFrame(all_records)
    feature_summary, stats_df, sample_summary = summarize_and_test(
        feature_values, args.group1_name, args.group2_name, args.stat_test
    )

    if os.path.dirname(args.outprefix):
        os.makedirs(os.path.dirname(args.outprefix), exist_ok=True)

    feature_values_path = f"{args.outprefix}.feature_values.tsv"
    feature_summary_path = f"{args.outprefix}.feature_summary.tsv"
    sample_summary_path = f"{args.outprefix}.sample_summary.tsv"
    stats_path = f"{args.outprefix}.stats.tsv"
    meta_path = f"{args.outprefix}.run_info.txt"

    if consensus_path is not None:
        domains_df.to_csv(consensus_path, sep="\t", header=False, index=False)

    feature_values.to_csv(feature_values_path, sep="\t", index=False, na_rep="NA")
    feature_summary.to_csv(feature_summary_path, sep="\t", index=False, na_rep="NA")
    sample_summary.to_csv(sample_summary_path, sep="\t", index=False, na_rep="NA")
    stats_df.to_csv(stats_path, sep="\t", index=False, na_rep="NA")

    if not args.no_plots:
        make_plot(
            feature_summary=feature_summary,
            sample_summary=sample_summary,
            stats_df=stats_df,
            group1_name=args.group1_name,
            group2_name=args.group2_name,
            outprefix=args.outprefix,
            plot_format=args.plot_format,
            plot_dpi=args.plot_dpi,
            use_raw=args.use_raw,
        )

    with open(meta_path, "w", encoding="utf-8") as f:
        f.write("compare_tad_interactions_v2.py run information\n")
        f.write(f"domain_source\t{domain_source}\n")
        f.write(f"group1_name\t{args.group1_name}\n")
        f.write(f"group2_name\t{args.group2_name}\n")
        f.write(f"group1_files\t{','.join(group1_uris)}\n")
        f.write(f"group2_files\t{','.join(group2_uris)}\n")
        f.write(f"ignore_diags\t{args.ignore_diags}\n")
        f.write(f"min_tad_bins\t{args.min_tad_bins}\n")
        f.write(f"min_inter_pixels\t{args.min_inter_pixels}\n")
        f.write(f"use_raw\t{args.use_raw}\n")
        f.write(f"weight_name\t{args.weight_name}\n")
        f.write(f"stat_test\t{args.stat_test}\n")
        f.write(f"n_intra_features\t{len(domain_features)}\n")
        f.write(f"n_inter_features\t{len(inter_features)}\n")
        if consensus_path is not None:
            f.write(f"consensus_tad_file\t{consensus_path}\n")
            f.write(f"consensus_method\t{args.consensus_method}\n")
            f.write(f"min_reciprocal_overlap\t{args.min_reciprocal_overlap}\n")
            f.write(f"boundary_tol_bins\t{args.boundary_tol_bins}\n")

    print("Done.")
    if consensus_path is not None:
        print(f"Consensus TADs : {consensus_path}")
    print(f"Feature values : {feature_values_path}")
    print(f"Feature summary: {feature_summary_path}")
    print(f"Sample summary : {sample_summary_path}")
    print(f"Stats          : {stats_path}")
    print(f"Run info       : {meta_path}")
    if not args.no_plots:
        print(f"Plots          : {args.outprefix}.feature_means.intra.{args.plot_format} ; {args.outprefix}.feature_means.inter.{args.plot_format}")
        print(f"                 {args.outprefix}.sample_means.intra.{args.plot_format} ; {args.outprefix}.sample_means.inter.{args.plot_format}")
        print(f"                 {args.outprefix}.delta_hist.intra.{args.plot_format} ; {args.outprefix}.delta_hist.inter.{args.plot_format}")


if __name__ == "__main__":
    main()
