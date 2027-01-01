#!/usr/bin/env python3
"""
Fix BAALC merging in Fig5_Integrated_Patient_Matrix.tsv and execute Phase 2:
- Phase 2A: Within the fixed Panel_87 ∩ scRNA52 paired cohort (with non-missing Dual_MRD_Pos),
  evaluate individual associations of Clonal_Config_4Class, Subclonal_Mut_Count, B_State_Shannon_Entropy,
  ProB_Blast_Pct, Quiescent_C0_Pct, and BAALC_Mean with Day 46 Dual MRD.
- Phase 2B: Penalized (L2-regularized) logistic regression models comparing:
  Model 1: Genetic feature alone (Subclonal_Mut_Count)
  Model 2: Cellular feature alone (BAALC_Mean, and separately ProB_Blast_Pct)
  Model 3: Joint (Genetic + Cellular)
  Reports log-odds / OR, 95% bootstrap CIs, and effect direction stability on identical MRD-evaluable subset.
"""

import os
import subprocess
import warnings
import numpy as np
import pandas as pd
from scipy import stats, optimize

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
PHASE1_DIR = os.path.join(BASE_DIR, "tpm", "fig5_phase0_phase1")
MAT_TSV = os.path.join(PHASE1_DIR, "Fig5_Integrated_Patient_Matrix.tsv")
BAALC_OV_TSV = os.path.join(BASE_DIR, "final_tables", "tmp_nc105", "B_BAALC_patient_overall.tsv")
R_105A = os.path.join(BASE_DIR, "code", "code_nc105a_extract_stage_baalc.R")
R_BIN = "/home/dyu/miniconda3/envs/seurat_env/bin/Rscript"
OUT_PHASE2_TSV = os.path.join(PHASE1_DIR, "Fig5_Phase2_MRD_Complementary_Results.tsv")


def fix_baalc_in_matrix():
    if not os.path.exists(BAALC_OV_TSV):
        assert os.path.exists(R_105A), f"Missing {R_105A}"
        subprocess.run([R_BIN, R_105A], check=True)

    b_df = pd.read_csv(BAALC_OV_TSV, sep="\t")
    b_df["Patient_ID"] = b_df["Patient_ID"].astype(str).str.strip()

    # Locate BAALC column in B_BAALC_patient_overall.tsv
    cand_cols = [c for c in b_df.columns if "baalc" in c.lower() and ("mean" in c.lower() or "avg" in c.lower() or c.lower() == "baalc")]
    if not cand_cols:
        cand_cols = [c for c in b_df.columns if "baalc" in c.lower()]
    assert cand_cols, f"No BAALC column found in {BAALC_OV_TSV}: {list(b_df.columns)}"
    src_col = cand_cols[0]

    mat = pd.read_csv(MAT_TSV, sep="\t")
    mat["Patient_ID"] = mat["Patient_ID"].astype(str).str.strip()
    if "BAALC_Mean" in mat.columns:
        mat = mat.drop(columns=["BAALC_Mean"])

    sub_b = b_df[["Patient_ID", src_col]].drop_duplicates("Patient_ID").rename(columns={src_col: "BAALC_Mean"})
    sub_b["BAALC_Mean"] = pd.to_numeric(sub_b["BAALC_Mean"], errors="coerce")

    mat = mat.merge(sub_b, on="Patient_ID", how="left")
    n_valid = int(mat["BAALC_Mean"].notna().sum())
    assert n_valid >= 40, f"BAALC_Mean still mostly missing after merge ({n_valid}/{len(mat)}); check IDs or columns."

    mat.to_csv(MAT_TSV, sep="\t", index=False)
    print(f"[BAALC Fixed] Merged '{src_col}' -> 'BAALC_Mean' ({n_valid}/{len(mat)} non-null; range=[{mat['BAALC_Mean'].min():.4f}, {mat['BAALC_Mean'].max():.4f}])")
    return mat


def fit_l2_logit(X, y, l2_penalty=1.0):
    """Fit L2-penalized logistic regression with intercept (penalize slopes only)."""
    n, p = X.shape
    # Standardize predictors for consistent L2 penalty
    mu = np.mean(X, axis=0)
    sd = np.std(X, axis=0, ddof=0)
    sd = np.where(sd < 1e-12, 1.0, sd)
    Xs = (X - mu) / sd
    D = np.column_stack([np.ones(n), Xs])
    pen_vec = np.concatenate([[0.0], np.full(p, l2_penalty)])

    def obj(w):
        z = np.clip(D @ w, -30.0, 30.0)
        # Stable log-loss: sum(log(1 + exp(z)) - y*z) + 0.5 * pen * w^2
        loss = np.sum(np.logaddexp(0.0, z) - y * z) + 0.5 * np.sum(pen_vec * (w ** 2))
        grad = D.T @ (1.0 / (1.0 + np.exp(-z)) - y) + pen_vec * w
        return float(loss), grad

    res = optimize.minimize(obj, np.zeros(p + 1), jac=True, method="BFGS")
    w_std = res.x[1:]
    # Convert back to original-scale per-SD standardized odds ratio (OR per 1 SD)
    or_per_sd = np.exp(np.clip(w_std, -10.0, 10.0))
    return or_per_sd


def bootstrap_l2_logit(X, y, n_boot=1000, l2_penalty=1.0, seed=42):
    est = fit_l2_logit(X, y, l2_penalty=l2_penalty)
    rng = np.random.default_rng(seed)
    n = len(y)
    boots = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        if yb.sum() >= 2 and (len(yb) - yb.sum()) >= 2:
            boots.append(fit_l2_logit(X[idx], yb, l2_penalty=l2_penalty))
    if len(boots) >= 50:
        b_arr = np.vstack(boots)
        lo = np.percentile(b_arr, 2.5, axis=0)
        hi = np.percentile(b_arr, 97.5, axis=0)
    else:
        lo = np.full_like(est, np.nan)
        hi = np.full_like(est, np.nan)
    return est, lo, hi


def main():
    mat = fix_baalc_in_matrix()
    mrd_df = mat[mat["Dual_MRD_Pos"].notna()].copy()
    mrd_df["y"] = pd.to_numeric(mrd_df["Dual_MRD_Pos"], errors="coerce").astype(int)

    print("\n=================================================================")
    print("PHASE 2A: MRD ASSOCIATIONS WITHIN PAIRED COHORT (Non-missing MRD)")
    print("=================================================================")
    print(f"Paired cohort with evaluable Day 46 Dual MRD: N={len(mrd_df)} (MRD+={int((mrd_df['y']==1).sum())}, MRD-={int((mrd_df['y']==0).sum())})")

    # Categorical Clonal_Config_4Class vs MRD (exact Monte Carlo FFH)
    ct = pd.crosstab(mrd_df["Clonal_Config_4Class"], mrd_df["y"])
    obs_mat = ct.values
    r_sums = obs_mat.sum(axis=1)
    c_sums = obs_mat.sum(axis=0)
    n_ct = int(obs_mat.sum())
    from scipy.special import gammaln
    def lp(m):
        return np.sum(gammaln(r_sums + 1)) + np.sum(gammaln(c_sums + 1)) - gammaln(n_ct + 1) - np.sum(gammaln(m + 1))
    lp_obs = lp(obs_mat)
    rng_f = np.random.default_rng(42)
    lr = np.repeat(np.arange(len(r_sums)), r_sums)
    lc = np.repeat(np.arange(len(c_sums)), c_sums)
    le = sum(1 for _ in range(20000) if lp(np.add.at(np.zeros_like(obs_mat), (lr, rng_f.permutation(lc)), 1) or np.zeros_like(obs_mat)) <= lp_obs + 1e-12)
    # Use clean loop without inplace None return
    le = 0
    for _ in range(20000):
        sim = np.zeros_like(obs_mat)
        np.add.at(sim, (lr, rng_f.permutation(lc)), 1)
        if lp(sim) <= lp_obs + 1e-12:
            le += 1
    p_ffh = (le + 1) / 20001.0
    print(f"\n[Clonal_Config_4Class vs Dual MRD] N={n_ct}, MC Fisher-Freeman-Halton P={p_ffh:.4f}")
    for grp_k, row_v in ct.iterrows():
        p1 = int(row_v.get(1, 0))
        tot_g = int(row_v.sum())
        print(f"  {grp_k:18s}: {p1}/{tot_g} ({100.0*p1/max(tot_g,1):.1f}%)")

    # Continuous features vs MRD (Mann-Whitney U + rank-biserial r)
    cont_feats = [
        ("Subclonal_Mut_Count", "Subclonal Mutation Count"),
        ("B_State_Shannon_Entropy", "B-State Shannon Entropy"),
        ("ProB_Blast_Pct", "Pro-B Blast (% of B)"),
        ("Quiescent_C0_Pct", "Quiescent C0 (% of B)"),
        ("BAALC_Mean", "Patient B-Cell BAALC Mean"),
    ]
    rows_out = []
    for col, lbl in cont_feats:
        sub_c = mrd_df[[col, "y"]].dropna()
        g1 = sub_c.loc[sub_c["y"] == 1, col].to_numpy(dtype=float)
        g0 = sub_c.loc[sub_c["y"] == 0, col].to_numpy(dtype=float)
        u_st, pv = stats.mannwhitneyu(g1, g0, alternative="two-sided")
        rb = float((2.0 * u_st) / (len(g1) * len(g0)) - 1.0)
        med1, med0 = float(np.median(g1)), float(np.median(g0))
        print(f"  [{lbl:28s}] N={len(g1)+len(g0):2d} (MRD+ n={len(g1)}, MRD- n={len(g0)}): med={med1:.4f} vs {med0:.4f} | rank-biserial r={rb:+.4f}, P={pv:.4g}")
        rows_out.append({
            "Analysis_Step": "2A_Univariate_MRD",
            "Model_or_Feature": lbl,
            "Predictors": col,
            "N": len(g1) + len(g0),
            "MRD_Pos_N": len(g1),
            "Effect_Type": "Rank_Biserial_r",
            "Effect_Est": round(rb, 4),
            "CI_95_Low": np.nan,
            "CI_95_High": np.nan,
            "P_Value": pv,
        })

    print("\n=================================================================")
    print("PHASE 2B: PENALIZED LOGISTIC REGRESSION (COMPLEMENTARITY CHECK)")
    print("=================================================================")
    for cell_col, cell_lbl in [("BAALC_Mean", "BAALC_Mean"), ("ProB_Blast_Pct", "ProB_Blast_Pct")]:
        sub_m = mrd_df[["y", "Subclonal_Mut_Count", cell_col]].dropna().copy()
        y_vec = sub_m["y"].to_numpy(dtype=int)
        x_gen = sub_m[["Subclonal_Mut_Count"]].to_numpy(dtype=float)
        x_cel = sub_m[[cell_col]].to_numpy(dtype=float)
        x_jnt = sub_m[["Subclonal_Mut_Count", cell_col]].to_numpy(dtype=float)

        print(f"\n--- Pair: Subclonal_Mut_Count + {cell_lbl} (Complete-case N={len(sub_m)}, MRD+={int(y_vec.sum())}) ---")

        # Model 1: Genetic only
        e1, l1, h1 = bootstrap_l2_logit(x_gen, y_vec, n_boot=1000, l2_penalty=1.0, seed=101)
        print(f"  Model 1 [Genetic only] : Subclonal_Mut_Count OR/SD = {e1[0]:.3f} (95% CI: {l1[0]:.3f} - {h1[0]:.3f})")
        rows_out.append({"Analysis_Step": "2B_L2_Logit", "Model_or_Feature": f"M1_GenOnly_vs_{cell_lbl}", "Predictors": "Subclonal_Mut_Count",
                         "N": len(sub_m), "MRD_Pos_N": int(y_vec.sum()), "Effect_Type": "OR_per_SD_L2",
                         "Effect_Est": round(float(e1[0]), 4), "CI_95_Low": round(float(l1[0]), 4), "CI_95_High": round(float(h1[0]), 4), "P_Value": np.nan})

        # Model 2: Cellular only
        e2, l2, h2 = bootstrap_l2_logit(x_cel, y_vec, n_boot=1000, l2_penalty=1.0, seed=102)
        print(f"  Model 2 [Cellular only]: {cell_lbl:18s} OR/SD = {e2[0]:.3f} (95% CI: {l2[0]:.3f} - {h2[0]:.3f})")
        rows_out.append({"Analysis_Step": "2B_L2_Logit", "Model_or_Feature": f"M2_CellOnly_{cell_lbl}", "Predictors": cell_col,
                         "N": len(sub_m), "MRD_Pos_N": int(y_vec.sum()), "Effect_Type": "OR_per_SD_L2",
                         "Effect_Est": round(float(e2[0]), 4), "CI_95_Low": round(float(l2[0]), 4), "CI_95_High": round(float(h2[0]), 4), "P_Value": np.nan})

        # Model 3: Joint (Genetic + Cellular)
        e3, l3, h3 = bootstrap_l2_logit(x_jnt, y_vec, n_boot=1000, l2_penalty=1.0, seed=103)
        print(f"  Model 3 [Joint]        : Subclonal_Mut_Count OR/SD = {e3[0]:.3f} (95% CI: {l3[0]:.3f} - {h3[0]:.3f}) | {cell_lbl} OR/SD = {e3[1]:.3f} (95% CI: {l3[1]:.3f} - {h3[1]:.3f})")
        for idx_p, pname in enumerate(["Subclonal_Mut_Count", cell_col]):
            rows_out.append({"Analysis_Step": "2B_L2_Logit", "Model_or_Feature": f"M3_Joint_{pname}_with_{cell_lbl}", "Predictors": f"Subclonal_Mut_Count+{cell_col}",
                             "N": len(sub_m), "MRD_Pos_N": int(y_vec.sum()), "Effect_Type": "OR_per_SD_L2",
                             "Effect_Est": round(float(e3[idx_p]), 4), "CI_95_Low": round(float(l3[idx_p]), 4), "CI_95_High": round(float(h3[idx_p]), 4), "P_Value": np.nan})

    pd.DataFrame(rows_out).to_csv(OUT_PHASE2_TSV, sep="\t", index=False)
    print(f"\nSaved Phase 2 results -> {OUT_PHASE2_TSV}")


if __name__ == "__main__":
    main()
