#!/usr/bin/env python3
"""
1. Permutation test check for LowVAF_Subclonal_Mut_Count vs Relapse_Binary
   (replaces narrow bootstrap CI that conflicted with MWU P = 0.1089).
2. Breakdown of low-VAF-only subclonal clusters into multi-variant (>=2)
   vs singleton (1 variant) clusters and their configuration shifts.
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
MUT_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_mutations_output.tsv")
PILOT_SUM = os.path.join(BASE_DIR, "tpm", "low_vaf_ablation_pilot", "pilot_full_vs_ablated_summary.tsv")
OUT_DIR = os.path.join(BASE_DIR, "tpm", "low_vaf_ablation_pilot")

CLONAL_CCF_CUTOFF = 0.85
LOW_VAF_CUTOFF = 0.05
N_PERM_REL = 10000


def two_sided_mwu_permutation(x, y, n_perm=10000, seed=42):
    """Two-sided permutation test using Mann-Whitney U statistic on exact labels."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=int)
    m = np.isfinite(x) & np.isin(y, [0, 1])
    x, y = x[m], y[m]
    n1 = int((y == 1).sum())
    n0 = int((y == 0).sum())
    u_obs, p_asymp = stats.mannwhitneyu(x[y == 1], x[y == 0], alternative="two-sided")
    rb_obs = float((2.0 * u_obs) / (n1 * n0) - 1.0)
    diff_obs = abs(float(np.median(x[y == 1]) - np.median(x[y == 0])))

    # Centered U deviation under null
    u_center_obs = abs(float(u_obs) - (n1 * n0) / 2.0)
    rng = np.random.default_rng(seed)
    ge_cnt = 0
    for _ in range(n_perm):
        yp = rng.permutation(y)
        up, _ = stats.mannwhitneyu(x[yp == 1], x[yp == 0], alternative="two-sided")
        if abs(float(up) - (n1 * n0) / 2.0) >= u_center_obs - 1e-12:
            ge_cnt += 1
    p_perm = (ge_cnt + 1.0) / (n_perm + 1.0)
    return {
        "N": int(len(x)),
        "Relapse_N": n1,
        "EventFree_N": n0,
        "Relapse_Med_IQR": f"{np.median(x[y==1]):.3f} [{np.percentile(x[y==1],25):.3f}-{np.percentile(x[y==1],75):.3f}]",
        "EF_Med_IQR": f"{np.median(x[y==0]):.3f} [{np.percentile(x[y==0],25):.3f}-{np.percentile(x[y==0],75):.3f}]",
        "Rank_Biserial_r": round(rb_obs, 4),
        "Asymptotic_MWU_P": float(p_asymp),
        "Permutation_TwoSided_P": float(p_perm),
    }


def main():
    mut_df = pd.read_csv(MUT_TSV, sep="\t")
    mut_df["sample_id"] = mut_df["sample_id"].astype(str).str.strip()
    mut_df["vaf_num"] = pd.to_numeric(mut_df["vaf"], errors="coerce")
    mut_df["is_low_vaf"] = mut_df["vaf_num"] < LOW_VAF_CUTOFF
    mut_df["is_subclonal"] = mut_df["Cluster_Mean_CCF"] < CLONAL_CCF_CUTOFF
    mut_df["is_low_vaf_subclonal"] = mut_df["is_subclonal"] & mut_df["is_low_vaf"]

    pil_df = pd.read_csv(PILOT_SUM, sep="\t")
    pil_df["Sample_ID"] = pil_df["Full_Sample_ID"].astype(str).str.strip()

    # 1. Permutation check for LowVAF_Subclonal_Mut_Count vs Relapse
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    ev = pd.to_numeric(clin["Event"], errors="coerce")
    rel_s = clin["Relapse_Status"].fillna("").astype(str).str.strip()
    clin["Relapse_Binary"] = np.where(ev.isna(), np.nan, np.where((ev == 1.0) & (rel_s == "Relapsed"), 1.0, 0.0))

    low_sub_cnt = mut_df.groupby("sample_id")["is_low_vaf_subclonal"].sum().rename("LowVAF_Subclonal_Mut_Count")
    df_rel = clin[["Patient_ID", "Relapse_Binary"]].merge(low_sub_cnt, left_on="Patient_ID", right_index=True, how="inner")
    df_rel["LowVAF_Subclonal_Mut_Count"] = df_rel["LowVAF_Subclonal_Mut_Count"].fillna(0).astype(int)

    perm_res = two_sided_mwu_permutation(df_rel["LowVAF_Subclonal_Mut_Count"], df_rel["Relapse_Binary"], n_perm=N_PERM_REL, seed=42)
    print("=== 1. PERMUTATION CHECK: LOW-VAF SUBCLONAL MUTATION COUNT vs RELAPSE ===")
    for k, v in perm_res.items():
        print(f"  {k:24s}: {v}")
    print("  Note: Narrow bootstrap CI from earlier screen is omitted due to discrete zero-inflation / ties.")

    # 2. Breakdown of low-VAF-only subclonal clusters (multi-variant >=2 vs singleton =1)
    sub_clusters = mut_df[mut_df["is_subclonal"]].groupby(["sample_id", "cluster_id"])
    rows = []
    for (sid, cid), cdf in sub_clusters:
        if bool(cdf["is_low_vaf"].all()):
            n_v = int(len(cdf))
            rows.append({
                "Sample_ID": sid,
                "Cluster_ID": int(cid),
                "Cluster_Size": n_v,
                "Cluster_Type": "Multi_Variant (>=2)" if n_v >= 2 else "Singleton (1)",
                "Genes": ",".join(cdf["gene"].astype(str)),
                "Cluster_Mean_CCF": float(cdf["Cluster_Mean_CCF"].iloc[0]),
            })
    cl_df = pd.DataFrame(rows).merge(
        pil_df[["Sample_ID", "Full_Config_4Class", "Abl_Config_4Class"]], on="Sample_ID", how="left"
    )
    cl_df["Config_Shifted"] = cl_df["Full_Config_4Class"] != cl_df["Abl_Config_4Class"]

    print("\n=== 2. BREAKDOWN OF 27 LOW-VAF-ONLY SUBCLONAL CLUSTERS ===")
    for ctype, grp in cl_df.groupby("Cluster_Type", sort=False):
        print(f"\n[{ctype}] clusters={len(grp)}, unique_patients={grp['Sample_ID'].nunique()}, config_shifted={int(grp['Config_Shifted'].sum())}/{len(grp)}")
        print(grp[["Sample_ID", "Cluster_Size", "Cluster_Mean_CCF", "Full_Config_4Class", "Abl_Config_4Class", "Genes"]].to_string(index=False))

    out_cl = os.path.join(OUT_DIR, "low_vaf_only_subclonal_clusters_breakdown.tsv")
    cl_df.to_csv(out_cl, sep="\t", index=False)
    print(f"\nSaved breakdown -> {out_cl}")


if __name__ == "__main__":
    main()
