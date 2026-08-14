#!/usr/bin/env python3
# -*- coding: utf-8 -*-


######python 4.compare_loops_union.py   --con CON.master_loops_merged.tsv   --kd KD.master_loops_merged.tsv   --slack 25000   --prefix CON_vs_KD.25kb.shift


import argparse
from bisect import bisect_left, bisect_right
import pandas as pd


def read_loops(path, cond):
    """
    Read loop table.
    Required columns:
    chrom1 start1 end1 chrom2 start2 end2
    Optional columns:
    FDR DETECTION_SCALE
    """
    df = pd.read_csv(path, sep=r"\s+", engine="python")
    df.columns = [str(c).strip() for c in df.columns]

    required = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"[{path}] Missing required columns: {missing}\n"
            f"Detected columns: {list(df.columns)}"
        )

    for c in ["start1", "end1", "start2", "end2"]:
        df[c] = pd.to_numeric(df[c], errors="raise").astype(int)

    for c in ["chrom1", "chrom2"]:
        df[c] = df[c].astype(str).str.replace(r"^chr", "", regex=True)

    # standardize anchor order
    swap = (df["chrom1"] > df["chrom2"]) | (
        (df["chrom1"] == df["chrom2"]) & (df["start1"] > df["start2"])
    )
    cols1 = ["chrom1", "start1", "end1"]
    cols2 = ["chrom2", "start2", "end2"]
    tmp = df.loc[swap, cols1].copy()
    df.loc[swap, cols1] = df.loc[swap, cols2].to_numpy()
    df.loc[swap, cols2] = tmp.to_numpy()

    df["mid1"] = ((df["start1"] + df["end1"]) // 2).astype(int)
    df["mid2"] = ((df["start2"] + df["end2"]) // 2).astype(int)
    df["cond"] = cond
    df["loop_id"] = [f"{cond}_{i+1}" for i in range(len(df))]

    return df


def reorder_loop_columns(df):
    """
    Ensure first 6 columns are:
    chrom1 start1 end1 chrom2 start2 end2
    """
    first6 = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
    rest = [c for c in df.columns if c not in first6]
    return df[first6 + rest]


class UnionFind:
    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        p = self.parent[x]
        if p != x:
            self.parent[x] = self.find(p)
        return self.parent[x]

    def union(self, a, b):
        ra = self.find(a)
        rb = self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def build_group_dict(df):
    groups = {}
    for key, sub in df.groupby(["chrom1", "chrom2"], sort=False):
        sub = sub.sort_values("mid1").reset_index(drop=True)
        groups[key] = sub
    return groups


def match_loops(con_df, kd_df, slack=10000):
    """
    Match loops between CON and KD:
    same (chrom1, chrom2),
    abs(mid1_con - mid1_kd) <= slack,
    abs(mid2_con - mid2_kd) <= slack
    """
    all_ids = list(con_df["loop_id"]) + list(kd_df["loop_id"])
    uf = UnionFind(all_ids)

    con_groups = build_group_dict(con_df)
    kd_groups = build_group_dict(kd_df)

    common_keys = set(con_groups.keys()) & set(kd_groups.keys())

    for key in common_keys:
        a = con_groups[key]
        b = kd_groups[key]

        b_mid1 = b["mid1"].tolist()

        for _, ra in a.iterrows():
            left = bisect_left(b_mid1, ra["mid1"] - slack)
            right = bisect_right(b_mid1, ra["mid1"] + slack)

            for j in range(left, right):
                rb = b.iloc[j]
                if abs(int(ra["mid2"]) - int(rb["mid2"])) <= slack:
                    uf.union(ra["loop_id"], rb["loop_id"])

    return uf


def summarize_components(all_df, uf):
    roots = [uf.find(x) for x in all_df["loop_id"]]
    all_df = all_df.copy()
    all_df["cluster_id"] = roots

    rows = []
    for cid, sub in all_df.groupby("cluster_id", sort=False):
        conds = set(sub["cond"])
        if conds == {"CON", "KD"}:
            support = "shared"
        elif conds == {"CON"}:
            support = "CON_only"
        elif conds == {"KD"}:
            support = "KD_only"
        else:
            support = "unknown"

        row = {
            "chrom1": sub["chrom1"].iloc[0],
            "start1": int(sub["start1"].min()),
            "end1": int(sub["end1"].max()),
            "chrom2": sub["chrom2"].iloc[0],
            "start2": int(sub["start2"].min()),
            "end2": int(sub["end2"].max()),
            "cluster_id": cid,
            "support": support,
            "n_members": len(sub),
            "n_CON": int((sub["cond"] == "CON").sum()),
            "n_KD": int((sub["cond"] == "KD").sum()),
            "member_ids": ",".join(sub["loop_id"].tolist()),
        }

        if "FDR" in sub.columns:
            row["FDR_min"] = pd.to_numeric(sub["FDR"], errors="coerce").min()
        if "DETECTION_SCALE" in sub.columns:
            row["DETECTION_SCALE_max"] = pd.to_numeric(
                sub["DETECTION_SCALE"], errors="coerce"
            ).max()

        rows.append(row)

    summary_df = pd.DataFrame(rows)
    summary_df = reorder_loop_columns(summary_df)
    return all_df, summary_df


def main():
    parser = argparse.ArgumentParser(
        description="Generate union/shared/specific loop files for CON and KD."
    )
    parser.add_argument("--con", required=True, help="CON loop file")
    parser.add_argument("--kd", required=True, help="KD loop file")
    parser.add_argument(
        "--slack",
        type=int,
        default=10000,
        help="max midpoint distance allowed for each anchor (default: 10000)",
    )
    parser.add_argument(
        "--prefix",
        default="CON_KD",
        help="output prefix (default: CON_KD)",
    )
    args = parser.parse_args()

    con_df = read_loops(args.con, "CON")
    kd_df = read_loops(args.kd, "KD")

    uf = match_loops(con_df, kd_df, slack=args.slack)

    all_df = pd.concat([con_df, kd_df], ignore_index=True)
    all_df, union_df = summarize_components(all_df, uf)

    # mark shared original loops
    shared_cluster_ids = set(
        union_df.loc[union_df["support"] == "shared", "cluster_id"].tolist()
    )
    all_df["is_shared"] = all_df["cluster_id"].isin(shared_cluster_ids)

    # union
    union_out = reorder_loop_columns(
        union_df.sort_values(["chrom1", "start1", "chrom2", "start2"])
    )
    union_out.to_csv(f"{args.prefix}.union_loops.tsv", sep="\t", index=False)

    # shared union
    shared_union_out = reorder_loop_columns(
        union_df.loc[union_df["support"] == "shared"]
        .sort_values(["chrom1", "start1", "chrom2", "start2"])
    )
    shared_union_out.to_csv(
        f"{args.prefix}.shared_union_loops.tsv", sep="\t", index=False
    )

    # CON specific
    con_specific_out = all_df.loc[
        (all_df["cond"] == "CON") & (~all_df["is_shared"])
    ].drop(columns=["mid1", "mid2", "cluster_id", "is_shared"], errors="ignore")
    con_specific_out = reorder_loop_columns(
        con_specific_out.sort_values(["chrom1", "start1", "chrom2", "start2"])
    )
    con_specific_out.to_csv(
        f"{args.prefix}.CON_specific_loops.tsv", sep="\t", index=False
    )

    # KD specific
    kd_specific_out = all_df.loc[
        (all_df["cond"] == "KD") & (~all_df["is_shared"])
    ].drop(columns=["mid1", "mid2", "cluster_id", "is_shared"], errors="ignore")
    kd_specific_out = reorder_loop_columns(
        kd_specific_out.sort_values(["chrom1", "start1", "chrom2", "start2"])
    )
    kd_specific_out.to_csv(
        f"{args.prefix}.KD_specific_loops.tsv", sep="\t", index=False
    )

    # shared original loops from CON
    con_shared_out = all_df.loc[
        (all_df["cond"] == "CON") & (all_df["is_shared"])
    ].drop(columns=["mid1", "mid2", "cluster_id", "is_shared"], errors="ignore")
    con_shared_out = reorder_loop_columns(
        con_shared_out.sort_values(["chrom1", "start1", "chrom2", "start2"])
    )
    con_shared_out.to_csv(
        f"{args.prefix}.CON_shared_original_loops.tsv", sep="\t", index=False
    )

    # shared original loops from KD
    kd_shared_out = all_df.loc[
        (all_df["cond"] == "KD") & (all_df["is_shared"])
    ].drop(columns=["mid1", "mid2", "cluster_id", "is_shared"], errors="ignore")
    kd_shared_out = reorder_loop_columns(
        kd_shared_out.sort_values(["chrom1", "start1", "chrom2", "start2"])
    )
    kd_shared_out.to_csv(
        f"{args.prefix}.KD_shared_original_loops.tsv", sep="\t", index=False
    )

    print("Done.")
    print(f"Total union loops       : {len(union_df)}")
    print(f"Shared union loops      : {(union_df['support'] == 'shared').sum()}")
    print(f"CON-specific loops      : {len(con_specific_out)}")
    print(f"KD-specific loops       : {len(kd_specific_out)}")
    print("")
    print("Output files:")
    print(f"  {args.prefix}.union_loops.tsv")
    print(f"  {args.prefix}.shared_union_loops.tsv")
    print(f"  {args.prefix}.CON_specific_loops.tsv")
    print(f"  {args.prefix}.KD_specific_loops.tsv")
    print(f"  {args.prefix}.CON_shared_original_loops.tsv")
    print(f"  {args.prefix}.KD_shared_original_loops.tsv")


if __name__ == "__main__":
    main()