#!/usr/bin/env python3
# compute_compartment_strength_batch.py

"""
Compute compartment strength from one or multiple cooltools/coolpuppy saddle .npz files.

Default assumption:
  A compartment = high E1 / active bins = lower-right corner
  B compartment = low E1 / inactive bins = upper-left corner

Usage examples:
  # single file
  python compute_compartment_strength_batch.py sample1.npz --out summary.tsv

  # multiple files
  python compute_compartment_strength_batch.py sample1.npz sample2.npz sample3.npz --out summary.tsv

  # glob pattern
  python compute_compartment_strength_batch.py "results/*.npz" --out summary.tsv

  # directory
  python compute_compartment_strength_batch.py results/ --out summary.tsv

  # recursive scan directories
  python compute_compartment_strength_batch.py results/ another_dir/ --recursive --out summary.tsv

  # write one summary table + per-file result tables
  python compute_compartment_strength_batch.py "results/*.npz" --out summary.tsv --per-file-dir per_file_results

Notes:
  1. Default A/A block is lower-right, B/B block is upper-left.
  2. If your E1 sign is reversed or not phased, use:
       --a-corner upper-left
  3. If binedges indicate an (n+2)x(n+2) saddle matrix with outlier flanks,
     the script trims [1:-1, 1:-1] by default.
"""

import argparse
import csv
import glob
import math
import os
import sys
from pathlib import Path

import numpy as np


def first_existing_key(npz_obj, candidates):
    for key in candidates:
        if key in npz_obj:
            return key
    return None


def load_saddle_npz(path, need_counts=False):
    data = np.load(path, allow_pickle=True)

    saddle_key = first_existing_key(
        data,
        ["saddledata", "saddle", "data", "matrix"]
    )
    if saddle_key is None:
        raise KeyError(
            "No saddle matrix key found. Tried: saddledata, saddle, data, matrix"
        )

    counts_key = first_existing_key(
        data,
        ["saddlecounts", "counts", "count", "interaction_count"]
    )

    binedges_key = first_existing_key(
        data,
        ["binedges", "bin_edges", "edges"]
    )

    saddle = np.asarray(data[saddle_key], dtype=float)
    counts = None
    if counts_key is not None:
        counts = np.asarray(data[counts_key], dtype=float)

    binedges = None
    if binedges_key is not None:
        binedges = np.asarray(data[binedges_key], dtype=float)

    if saddle.ndim != 2 or saddle.shape[0] != saddle.shape[1]:
        raise ValueError(f"Saddle matrix must be square 2D, got shape {saddle.shape}")

    if counts is not None and counts.shape != saddle.shape:
        raise ValueError(
            f"Counts matrix shape {counts.shape} does not match saddle shape {saddle.shape}"
        )

    if need_counts and counts is None:
        print(
            f"Warning: {path}: counts requested but no counts matrix found; proceeding without counts.",
            file=sys.stderr
        )

    return data, saddle, counts, binedges, saddle_key, counts_key, binedges_key


def maybe_trim_outlier_bins(saddle, counts=None, binedges=None, trim_outliers=True):
    trimmed = False

    if not trim_outliers:
        return saddle, counts, trimmed

    if binedges is None:
        return saddle, counts, trimmed

    n_bins = len(binedges) - 1
    if saddle.shape == (n_bins + 2, n_bins + 2):
        saddle = saddle[1:-1, 1:-1]
        if counts is not None:
            counts = counts[1:-1, 1:-1]
        trimmed = True

    return saddle, counts, trimmed


def region_indices(n, a_fraction=0.25, b_fraction=0.25):
    if not (0 < a_fraction < 1):
        raise ValueError("--a-fraction must be between 0 and 1")
    if not (0 < b_fraction < 1):
        raise ValueError("--b-fraction must be between 0 and 1")

    a_size = int(round(n * a_fraction))
    b_size = int(round(n * b_fraction))

    a_size = max(1, min(a_size, n - 1))
    b_start = n - max(1, min(b_size, n - 1))

    if a_size >= b_start:
        a_size = max(1, n // 4)
        b_start = min(n - 1, (3 * n) // 4)

    return a_size, b_start


def region_mean(values, counts=None, weighted=False, min_count=1):
    mask = np.isfinite(values)

    if counts is not None:
        c = np.asarray(counts, dtype=float)
        mask &= np.isfinite(c)
        if min_count is not None and min_count > 0:
            mask &= (c >= min_count)

    if not np.any(mask):
        return np.nan

    vals = values[mask]

    if weighted and counts is not None:
        ww = counts[mask].astype(float)
        denom = ww.sum()
        if denom <= 0:
            return np.nan
        return float(np.sum(vals * ww) / denom)

    return float(np.nanmean(vals))


def safe_log2_ratio(num, den):
    if np.isnan(num) or np.isnan(den):
        return np.nan
    if num <= 0 or den <= 0:
        return np.nan
    return float(math.log2(num / den))


def compute_strength(
    saddle,
    counts=None,
    a_fraction=0.25,
    b_fraction=0.25,
    a_corner="lower-right",
    use_weighted=False,
    min_count=1,
):
    n = saddle.shape[0]
    a_size, b_start = region_indices(n, a_fraction=a_fraction, b_fraction=b_fraction)

    if a_corner == "lower-right":
        A = (slice(b_start, n), slice(b_start, n))   # lower-right
        B = (slice(0, a_size), slice(0, a_size))     # upper-left
        AB1 = (slice(0, a_size), slice(b_start, n))  # upper-right
        AB2 = (slice(b_start, n), slice(0, a_size))  # lower-left
    elif a_corner == "upper-left":
        A = (slice(0, a_size), slice(0, a_size))     # upper-left
        B = (slice(b_start, n), slice(b_start, n))   # lower-right
        AB1 = (slice(0, a_size), slice(b_start, n))  # upper-right
        AB2 = (slice(b_start, n), slice(0, a_size))  # lower-left
    else:
        raise ValueError("--a-corner must be one of: lower-right, upper-left")

    AA = saddle[A[0], A[1]]
    BB = saddle[B[0], B[1]]
    AB_upper_right = saddle[AB1[0], AB1[1]]
    AB_lower_left = saddle[AB2[0], AB2[1]]

    cAA = cBB = cAB1 = cAB2 = None
    if counts is not None:
        cAA = counts[A[0], A[1]]
        cBB = counts[B[0], B[1]]
        cAB1 = counts[AB1[0], AB1[1]]
        cAB2 = counts[AB2[0], AB2[1]]

    AA_mean = region_mean(AA, counts=cAA, weighted=use_weighted, min_count=min_count)
    BB_mean = region_mean(BB, counts=cBB, weighted=use_weighted, min_count=min_count)
    AB1_mean = region_mean(AB_upper_right, counts=cAB1, weighted=use_weighted, min_count=min_count)
    AB2_mean = region_mean(AB_lower_left, counts=cAB2, weighted=use_weighted, min_count=min_count)

    ab_vals = np.array([x for x in [AB1_mean, AB2_mean] if np.isfinite(x)], dtype=float)
    AB_mean = float(np.nanmean(ab_vals)) if ab_vals.size > 0 else np.nan

    same_vals = np.array([x for x in [AA_mean, BB_mean] if np.isfinite(x)], dtype=float)
    SAME_mean = float(np.nanmean(same_vals)) if same_vals.size > 0 else np.nan

    ratio = np.nan
    log2ratio = np.nan
    if np.isfinite(SAME_mean) and np.isfinite(AB_mean) and AB_mean != 0:
        ratio = SAME_mean / AB_mean
        if ratio > 0:
            log2ratio = float(math.log2(ratio))

    contrast_AA_vs_AB = np.nan
    if np.isfinite(AA_mean) and np.isfinite(AB_mean) and (AA_mean + AB_mean) != 0:
        contrast_AA_vs_AB = float((AA_mean - AB_mean) / (AA_mean + AB_mean))

    AA_log2_strength = safe_log2_ratio(AA_mean, AB_mean)
    BB_log2_strength = safe_log2_ratio(BB_mean, AB_mean)

    return {
        "n_binned_used": n,
        "a_corner": a_corner,
        "a_size": a_size,
        "b_start": b_start,
        "AA_mean": AA_mean,
        "BB_mean": BB_mean,
        "AB_mean": AB_mean,
        "AB_upper_right_mean": AB1_mean,
        "AB_lower_left_mean": AB2_mean,
        "same_mean": SAME_mean,
        "ratio": ratio,
        "log2ratio": log2ratio,
        "contrast_AA_vs_AB": contrast_AA_vs_AB,
        "AA_log2_strength": AA_log2_strength,
        "BB_log2_strength": BB_log2_strength,
    }


def collect_npz_files(inputs, recursive=False):
    files = []

    for item in inputs:
        p = Path(item)

        # existing file
        if p.is_file():
            if p.suffix == ".npz":
                files.append(str(p.resolve()))
            continue

        # existing directory
        if p.is_dir():
            if recursive:
                found = sorted(str(x.resolve()) for x in p.rglob("*.npz"))
            else:
                found = sorted(str(x.resolve()) for x in p.glob("*.npz"))
            files.extend(found)
            continue

        # glob pattern
        matched = glob.glob(item, recursive=recursive)
        for m in matched:
            mp = Path(m)
            if mp.is_file() and mp.suffix == ".npz":
                files.append(str(mp.resolve()))
            elif mp.is_dir():
                if recursive:
                    found = sorted(str(x.resolve()) for x in mp.rglob("*.npz"))
                else:
                    found = sorted(str(x.resolve()) for x in mp.glob("*.npz"))
                files.extend(found)

    # 去重并排序
    files = sorted(set(files))
    return files


def write_tsv(path, rows, fieldnames):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_per_file_result(outdir, row):
    os.makedirs(outdir, exist_ok=True)
    sample = row["sample"]
    out_path = os.path.join(outdir, f"{sample}.compartment_strength.tsv")
    with open(out_path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["metric", "value"])
        for k, v in row.items():
            writer.writerow([k, v])


def main():
    parser = argparse.ArgumentParser(
        description="Compute compartment strength from one or multiple cooltools/coolpuppy saddle .npz files"
    )

    parser.add_argument(
        "inputs",
        nargs="+",
        help="Input .npz files, directories, or glob patterns"
    )

    parser.add_argument(
        "--a-fraction", "--aa-fraction",
        dest="a_fraction",
        type=float,
        default=0.25,
        help="Fraction from the A corner used to define A/A block (default 0.25)"
    )
    parser.add_argument(
        "--b-fraction", "--bb-fraction",
        dest="b_fraction",
        type=float,
        default=0.25,
        help="Fraction from the B corner used to define B/B block (default 0.25)"
    )
    parser.add_argument(
        "--a-corner",
        choices=["lower-right", "upper-left"],
        default="lower-right",
        help="Which corner represents A/A (default: lower-right)"
    )
    parser.add_argument(
        "--use-weighted",
        action="store_true",
        help="Use counts as weights when computing region means"
    )
    parser.add_argument(
        "--min-count",
        type=int,
        default=1,
        help="Ignore matrix cells with counts < INT when counts are available (default 1)"
    )

    trim_group = parser.add_mutually_exclusive_group()
    trim_group.add_argument(
        "--trim-outliers",
        dest="trim_outliers",
        action="store_true",
        help="Trim flanking outlier bins when binedges indicate an n+2 matrix (default)"
    )
    trim_group.add_argument(
        "--keep-outliers",
        dest="trim_outliers",
        action="store_false",
        help="Keep flanking outlier bins even if present"
    )
    parser.set_defaults(trim_outliers=True)

    parser.add_argument(
        "--recursive",
        action="store_true",
        help="Recursively scan input directories"
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Output merged summary TSV"
    )
    parser.add_argument(
        "--per-file-dir",
        default=None,
        help="Optional directory to save one result TSV per input npz"
    )

    args = parser.parse_args()

    npz_files = collect_npz_files(args.inputs, recursive=args.recursive)
    if len(npz_files) == 0:
        print("Error: no .npz files found.", file=sys.stderr)
        sys.exit(1)

    need_counts = args.use_weighted or (args.min_count is not None and args.min_count > 0)
    results = []

    for npz_path in npz_files:
        try:
            data, saddle, counts, binedges, saddle_key, counts_key, binedges_key = load_saddle_npz(
                npz_path,
                need_counts=need_counts
            )

            orig_shape = saddle.shape
            saddle, counts, trimmed = maybe_trim_outlier_bins(
                saddle,
                counts=counts,
                binedges=binedges,
                trim_outliers=args.trim_outliers
            )

            res = compute_strength(
                saddle,
                counts=counts,
                a_fraction=args.a_fraction,
                b_fraction=args.b_fraction,
                a_corner=args.a_corner,
                use_weighted=args.use_weighted,
                min_count=args.min_count
            )

            row = {
                "file": npz_path,
                "sample": Path(npz_path).stem,
                "saddle_key": saddle_key,
                "counts_key": counts_key if counts_key is not None else "NA",
                "binedges_key": binedges_key if binedges_key is not None else "NA",
                "original_shape": "x".join(map(str, orig_shape)),
                "used_shape": "x".join(map(str, saddle.shape)),
                "outliers_trimmed": trimmed,
                "weighted": args.use_weighted,
                "min_count": args.min_count,
            }
            row.update(res)
            results.append(row)

            if args.per_file_dir:
                write_per_file_result(args.per_file_dir, row)

        except Exception as e:
            print(f"Warning: failed to process {npz_path}: {e}", file=sys.stderr)

    if len(results) == 0:
        print("Error: no valid .npz files were processed successfully.", file=sys.stderr)
        sys.exit(1)

    fieldnames = [
        "file",
        "sample",
        "saddle_key",
        "counts_key",
        "binedges_key",
        "original_shape",
        "used_shape",
        "outliers_trimmed",
        "weighted",
        "min_count",
        "n_binned_used",
        "a_corner",
        "a_size",
        "b_start",
        "AA_mean",
        "BB_mean",
        "AB_mean",
        "AB_upper_right_mean",
        "AB_lower_left_mean",
        "same_mean",
        "ratio",
        "log2ratio",
        "contrast_AA_vs_AB",
        "AA_log2_strength",
        "BB_log2_strength",
    ]

    if args.out:
        write_tsv(args.out, results, fieldnames)
        print(f"Wrote merged summary to: {args.out}")
    else:
        writer = csv.DictWriter(sys.stdout, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in results:
            writer.writerow(row)

    print(f"Processed {len(results)} / {len(npz_files)} file(s).", file=sys.stderr)


if __name__ == "__main__":
    main()
