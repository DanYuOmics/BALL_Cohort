#!/usr/bin/env python3
"""
code_nc173_within_state_baalc_audit.py
Formal patient-level statistical audit for within-state BAALC vs Day 46 Dual MRD
across five B-lineage developmental states in the 42-patient paired cohort.
"""

import math
import os
import numpy as np
import pandas as pd

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
STRATA_TSV = os.path.join(BASE_DIR, "fig5_feasibility_audit", "Fig5_01_Patient_Strata.tsv")
STAGE_TSV = os.path.join(BASE_DIR, "final_tables", "tmp_nc105", "B_BAALC_patient_by_stage.tsv")
OUT_DIR = os.path.join(BASE_DIR, "prelock_tests_nc173")
os.makedirs(OUT_DIR, exist_ok=True)

STAGES = [
    "HSC-like_Blast",
    "Pro-B_Blast",
    "Pre-B_Blast",
    "Cycling_BALL_Blast",
    "Mature_B",
]


def norm_cdf(x: float) -> float:
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def mw_rank_biserial(pos: np.ndarray, neg: np.ndarray):
    pos = pos[np.isfinite(pos)]
    neg = neg[np.isfinite(neg)]
    n1, n0 = len(pos), len(neg)
    if n1 == 0 or n0 == 0:
        return np.nan, np.nan
    comb = np.concatenate([pos, neg])
    ranks = pd.Series(comb).rank(method="average").to_numpy()
    u1 = float(ranks[:n1].sum() - n1 * (n1 + 1) / 2.0)
    rb = (2.0 * u1) / (n1 * n0) - 1.0
    mu = n1 * n0 / 2.0
    _, counts = np.unique(comb, return_counts=True)
    n = n1 + n0
    tie_term = np.sum(counts ** 3 - counts) / (n * (n - 1)) if n > 1 else 0.0
    var = n1 * n0 * (n + 1 - tie_term) / 12.0
    if var <= 0:
        return rb, 1.0
    z = (u1 - mu) / math.sqrt(var)
    return rb, float(2.0 * (1.0 - norm_cdf(abs(z))))


def strata_weighted_diff(df: pd.DataFrame, strata_col: str = "VAF_Group") -> float:
    tot_w = 0.0
    acc = 0.0
    for _, sub in df.groupby(strata_col, observed=False):
        p = sub.loc[sub["Dual_MRD_bin"] == 1.0, "BAALC_Mean"].to_numpy(dtype=float)
        n = sub.loc[sub["Dual_MRD_bin"] == 0.0, "BAALC_Mean"].to_numpy(dtype=float)
        if len(p) == 0 or len(n) == 0:
            continue
        w = float(len(p) + len(n))
        acc += w * (float(np.mean(p)) - float(np.mean(n)))
        tot_w += w
    return acc / tot_w if tot_w > 0 else np.nan


def restricted_perm_p(df: pd.DataFrame, n_perm: int = 3000, seed: int = 42) -> float:
    sub = df[df["Dual_MRD_bin"].isin([0.0, 1.0])].copy()
    obs = strata_weighted_diff(sub, "VAF_Group")
    if not np.isfinite(obs):
        return np.nan
    rng = np.random.default_rng(seed)
    groups = [idx.to_numpy() for _, idx in sub.groupby("VAF_Group", observed=False).groups.items()]
    y_base = sub["Dual_MRD_bin"].to_numpy(dtype=float)
    ge = 0
    for _ in range(n_perm):
        perm_y = y_base.copy()
        for idxs in groups:
            pos = np.where(sub.index.isin(idxs))[0]
            perm_y[pos] = rng.permutation(perm_y[pos])
        tmp = sub[["BAALC_Mean", "VAF_Group"]].copy()
        tmp["Dual_MRD_bin"] = perm_y
        d_perm = strata_weighted_diff(tmp, "VAF_Group")
        if np.isfinite(d_perm) and abs(d_perm) >= abs(obs) - 1e-12:
            ge += 1
    return float((ge + 1) / (n_perm + 1))


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan)
    mask = np.isfinite(p)
    if not mask.any():
        return out
    pm = p[mask]
    order = np.argsort(pm)
    m = len(pm)
    adj = np.empty(m, dtype=float)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        val = min(prev, pm[order[i]] * m / (i + 1))
        adj[order[i]] = val
        prev = val
    out[mask] = adj
    return out


def main():
    strata = pd.read_csv(STRATA_TSV, sep="\t")[["Patient_ID", "Dual_MRD_bin", "VAF_Group"]]
    stg_df = pd.read_csv(STAGE_TSV, sep="\t")
    stg_df["Patient_ID"] = stg_df["Patient_ID"].astype(str).str.strip()
    stg_df["Stage_Cells"] = pd.to_numeric(stg_df["Stage_Cells"], errors="coerce")
    stg_df["BAALC_Mean"] = pd.to_numeric(stg_df["BAALC_Mean"], errors="coerce")

    m = stg_df.merge(strata, on="Patient_ID", how="inner")
    m = m[m["Dual_MRD_bin"].isin([0.0, 1.0]) & m["BAALC_Mean"].notna()].copy()

    # Cell-count sensitivity & primary (>=10 cells) audit
    summary_rows = []
    loo_rows = []
    for min_c in [5, 10, 20]:
        for stg in STAGES:
            sub = m[(m["Stage"] == stg) & (m["Stage_Cells"] >= min_c)].copy()
            pos = sub.loc[sub["Dual_MRD_bin"] == 1.0, "BAALC_Mean"].to_numpy(dtype=float)
            neg = sub.loc[sub["Dual_MRD_bin"] == 0.0, "BAALC_Mean"].to_numpy(dtype=float)
            rb, p_mw = mw_rank_biserial(pos, neg)
            mean_diff = float(np.mean(pos) - np.mean(neg)) if (len(pos) and len(neg)) else np.nan
            w_diff = strata_weighted_diff(sub, "VAF_Group")
            p_perm = restricted_perm_p(sub, n_perm=3000, seed=100 + min_c) if min_c == 10 else np.nan

            zero_pos = int((pos == 0.0).sum()) if len(pos) else 0
            zero_neg = int((neg == 0.0).sum()) if len(neg) else 0
            summary_rows.append({
                "Min_Cells": min_c,
                "Stage": stg,
                "MRD_Pos_N": len(pos),
                "MRD_Neg_N": len(neg),
                "Pos_Median": float(np.median(pos)) if len(pos) else np.nan,
                "Neg_Median": float(np.median(neg)) if len(neg) else np.nan,
                "Mean_Diff_Pos_minus_Neg": mean_diff,
                "VAF3_Weighted_Diff": w_diff,
                "Rank_Biserial_r": rb,
                "MW_P": p_mw,
                "Restricted_Perm_P": p_perm,
                "Zero_BAALC_Pos": zero_pos,
                "Zero_BAALC_Neg": zero_neg,
            })

            if min_c == 10:
                pos_pids = sub.loc[sub["Dual_MRD_bin"] == 1.0, "Patient_ID"].tolist()
                for drop_pid in pos_pids:
                    loo_sub = sub[sub["Patient_ID"] != drop_pid].copy()
                    lp = loo_sub.loc[loo_sub["Dual_MRD_bin"] == 1.0, "BAALC_Mean"].to_numpy(dtype=float)
                    ln = loo_sub.loc[loo_sub["Dual_MRD_bin"] == 0.0, "BAALC_Mean"].to_numpy(dtype=float)
                    l_rb, l_pmw = mw_rank_biserial(lp, ln)
                    loo_rows.append({
                        "Stage": stg,
                        "Dropped_MRD_Pos_ID": drop_pid,
                        "LOO_Mean_Diff": float(np.mean(lp) - np.mean(ln)) if len(lp) else np.nan,
                        "LOO_Weighted_Diff": strata_weighted_diff(loo_sub, "VAF_Group"),
                        "LOO_Rank_Biserial_r": l_rb,
                        "LOO_MW_P": l_pmw,
                    })

    sum_df = pd.DataFrame(summary_rows)
    mask10 = sum_df["Min_Cells"] == 10
    sum_df.loc[mask10, "BH_FDR_MW_P"] = bh_fdr(sum_df.loc[mask10, "MW_P"].to_numpy())
    sum_df.loc[mask10, "BH_FDR_Perm_P"] = bh_fdr(sum_df.loc[mask10, "Restricted_Perm_P"].to_numpy())

    loo_df = pd.DataFrame(loo_rows)
    sum_df.to_csv(os.path.join(OUT_DIR, "WithinStage_BAALC_Summary.tsv"), sep="\t", index=False)
    loo_df.to_csv(os.path.join(OUT_DIR, "WithinStage_BAALC_LOO.tsv"), sep="\t", index=False)

    print("=== Primary (Min_Cells >= 10) ===")
    print(sum_df[mask10].to_string(index=False))
    print("\n=== LOO Direction & P Range (Min_Cells >= 10) ===")
    print(loo_df.groupby("Stage")[["LOO_Mean_Diff", "LOO_Weighted_Diff", "LOO_MW_P"]].agg(["min", "median", "max"]).to_string())
    print("\n=== Cell-Count Sensitivity (Mean_Diff across 5/10/20) ===")
    print(sum_df.pivot(index="Stage", columns="Min_Cells", values="Mean_Diff_Pos_minus_Neg").to_string())


if __name__ == "__main__":
    main()
