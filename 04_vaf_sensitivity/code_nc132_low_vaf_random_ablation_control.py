#!/usr/bin/env python3
"""
code_nc132_low_vaf_random_ablation_control.py:
1. Fixes the configuration change counter (excluding true SNV_Neg -> No_Retained_Variants,
   yielding exact 24/87 [27.6%] overall and 24/64 [37.5%] among mutation-positive patients).
2. Runs Patient-Matched Random Variant Ablation (200 iterations, parallelized):
   - For each patient i, randomly removes k_i variants equal to their actual count of VAF < 0.05 variants.
   - Reports empirical distribution & one-sided P value for total configuration changes (out of 87 and out of 64),
     as well as specifically within the 21 mixed-VAF patients (1 <= k_i < n_i) where outcomes are non-deterministic.
3. Evaluates Day 46 Dual MRD association before and after low-VAF ablation, and characterizes the 9 patients
   who lose all detectable variants under low-VAF ablation.
"""

import os
import subprocess
import tempfile
from multiprocessing import Pool, cpu_count
import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
PURITY_PATH = os.path.join(BASE_DIR, "panel_87_tumor_purity.tsv")
IN_TSV = os.path.join(BASE_DIR, "pyclone_vi_input_all_patients.tsv")
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
PILOT_DIR = os.path.join(BASE_DIR, "tpm", "low_vaf_ablation_pilot")
PILOT_SUM = os.path.join(PILOT_DIR, "pilot_full_vs_ablated_summary.tsv")

PYCLONE_BIN = "/home/dyu/miniconda3/envs/pyclone_vi_env/bin/pyclone-vi"
CLONAL_CCF_CUTOFF = 0.85
LOW_VAF_CUTOFF = 0.05
N_PERM = 200


def parse_mrd_strict(series):
    st = series.astype("string").str.strip()
    out = pd.Series(np.nan, index=st.index, dtype=float)
    out.loc[st.str.startswith("Positive", na=False)] = 1.0
    out.loc[st.str.startswith("Negative", na=False)] = 0.0
    return out


def classify_4config(n_snv: int, n_sub_clusters: int, is_ablated_empty: bool = False) -> str:
    if n_snv == 0:
        return "No_Retained_Variants" if is_ablated_empty else "SNV_Neg"
    if n_sub_clusters == 0:
        return "Clonal_Only"
    if n_sub_clusters == 1:
        return "Single_Subclone"
    return "Multi_Subclone"


def infer_single_patient_config(sub_df: pd.DataFrame, work_dir: str, tag: str) -> tuple:
    """Run PyClone-VI on a patient's retained variants and return (Config_4Class, n_sub_clusters, n_sub_muts, mean_sub_ccf, max_sub_ccf)."""
    if len(sub_df) == 0:
        return ("No_Retained_Variants", 0, 0, np.nan, np.nan)

    pt_in = os.path.join(work_dir, f"{tag}_in.tsv")
    pt_h5 = os.path.join(work_dir, f"{tag}.h5")
    pt_out = os.path.join(work_dir, f"{tag}_out.tsv")
    sub_df.to_csv(pt_in, sep="\t", index=False)

    n_mut = len(sub_df)
    max_clusters = max(5, n_mut * 2)
    subprocess.run(
        [PYCLONE_BIN, "fit", "-i", pt_in, "-o", pt_h5, "-c", str(max_clusters), "-d", "beta-binomial", "-r", "20", "--seed", "42"],
        capture_output=True, text=True, check=True,
    )
    subprocess.run(
        [PYCLONE_BIN, "write-results-file", "-i", pt_h5, "-o", pt_out],
        capture_output=True, text=True, check=True,
    )
    res_df = pd.read_csv(pt_out, sep="\t")
    merged = pd.merge(sub_df[["mutation_id"]], res_df[["mutation_id", "cluster_id", "cellular_prevalence"]], on="mutation_id", how="inner")
    cl_means = merged.groupby("cluster_id")["cellular_prevalence"].mean()
    sub_cl = cl_means[cl_means < CLONAL_CCF_CUTOFF]
    n_sub_c = int(len(sub_cl))
    n_sub_m = int(merged["cluster_id"].isin(sub_cl.index).sum())
    mean_sub = float(sub_cl.mean()) if n_sub_c > 0 else np.nan
    max_sub = float(sub_cl.max()) if n_sub_c > 0 else np.nan
    cfg = classify_4config(n_mut, n_sub_c, is_ablated_empty=True)
    return (cfg, n_sub_c, n_sub_m, mean_sub, max_sub)


def run_one_permutation(args):
    perm_idx, mixed_patients_data, full_cfg_map, n_deterministic_changes = args
    rng = np.random.default_rng(10000 + perm_idx)
    changed_mixed = 0
    to_clonal = 0
    to_single = 0

    with tempfile.TemporaryDirectory(prefix=f"pyclone_perm_{perm_idx}_") as tmpd:
        for sid, df_pt, k_rem in mixed_patients_data:
            n_tot = len(df_pt)
            keep_idx = rng.choice(n_tot, size=n_tot - k_rem, replace=False)
            sub_keep = df_pt.iloc[np.sort(keep_idx)].copy()
            new_cfg, _, _, _, _ = infer_single_patient_config(sub_keep, tmpd, f"{sid}_p{perm_idx}")
            orig_cfg = full_cfg_map[sid]
            if new_cfg != orig_cfg:
                changed_mixed += 1
                if new_cfg == "Clonal_Only":
                    to_clonal += 1
                elif new_cfg == "Single_Subclone":
                    to_single += 1

    tot_changed = n_deterministic_changes + changed_mixed
    return (perm_idx, tot_changed, changed_mixed, to_clonal, to_single)


def main():
    in_df = pd.read_csv(IN_TSV, sep="\t")
    in_df["sample_id"] = in_df["sample_id"].astype(str).str.strip()
    in_df["vaf_num"] = pd.to_numeric(in_df["vaf"], errors="coerce")
    in_df["is_low_vaf"] = in_df["vaf_num"] < LOW_VAF_CUTOFF

    comp = pd.read_csv(PILOT_SUM, sep="\t")
    comp["Full_Sample_ID"] = comp["Full_Sample_ID"].astype(str).str.strip()

    # 1. Fixed transition accounting (excluding true SNV_Neg -> No_Retained_Variants)
    comp["True_Config_Changed"] = (comp["Full_Config_4Class"] != "SNV_Neg") & (comp["Full_Config_4Class"] != comp["Abl_Config_4Class"])
    mut_pos_df = comp[comp["Full_Config_4Class"] != "SNV_Neg"].copy()

    obs_tot_changed = int(comp["True_Config_Changed"].sum())
    obs_mut_changed = int(mut_pos_df["True_Config_Changed"].sum())
    print("=== 1. CORRECTED CONFIGURATION TRANSITION ACCOUNTING ===")
    print(f"All Panel_87 patients changed       : {obs_tot_changed} / {len(comp)} ({100.0 * obs_tot_changed / len(comp):.1f}%)")
    print(f"Mutation-positive patients changed  : {obs_mut_changed} / {len(mut_pos_df)} ({100.0 * obs_mut_changed / len(mut_pos_df):.1f}%)")
    print("Breakdown among 64 mutation-positive patients:")
    for cfg in ["Clonal_Only", "Single_Subclone", "Multi_Subclone"]:
        sub_c = mut_pos_df[mut_pos_df["Full_Config_4Class"] == cfg]
        n_chg = int(sub_c["True_Config_Changed"].sum())
        vc = sub_c["Abl_Config_4Class"].value_counts().to_dict()
        print(f"  {cfg:16s} (n={len(sub_c):2d}): changed={n_chg:2d} | post-ablation={vc}")

    # 2. Clinical & MRD check before vs after ablation + inspect the 9 newly variant-depleted patients
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    mrd_f = parse_mrd_strict(clin["MRD_Flow"])
    mrd_v = parse_mrd_strict(clin["MRD_VDJ"])
    clin["Dual_MRD"] = np.where((mrd_f == 1.0) | (mrd_v == 1.0), 1.0, np.where((mrd_f == 0.0) & (mrd_v == 0.0), 0.0, np.nan))
    ev = pd.to_numeric(clin["Event"], errors="coerce")
    rel_s = clin["Relapse_Status"].fillna("").astype(str).str.strip()
    clin["Relapse"] = np.where(ev.isna(), np.nan, np.where((ev == 1.0) & (rel_s == "Relapsed"), 1.0, 0.0))

    m_clin = comp.merge(clin[["Patient_ID", "Dual_MRD", "Relapse", "WHO_ICC_Molecular_Subtype"]], left_on="Full_Sample_ID", right_on="Patient_ID", how="left")
    mrd_eval = m_clin[m_clin["Dual_MRD"].notna()].copy()

    print("\n=== 2. DAY 46 DUAL MRD ASSOCIATION (FULL vs LOW-VAF ABLATED, n=84) ===")
    for label, col in [("Full (141 variants)", "Full_Config_4Class"), ("Low-VAF Ablated (96 variants)", "Abl_Config_4Class")]:
        ct = pd.crosstab(mrd_eval[col], mrd_eval["Dual_MRD"])
        # Exact Monte Carlo Fisher-Freeman-Halton via random table permutations
        obs_mat = ct.values
        r_sums = obs_mat.sum(axis=1)
        c_sums = obs_mat.sum(axis=0)
        n_tot = int(obs_mat.sum())
        # Compute hypergeometric log-prob of observed table
        from scipy.special import gammaln
        def table_logp(mat):
            return (
                np.sum(gammaln(r_sums + 1)) + np.sum(gammaln(c_sums + 1))
                - gammaln(n_tot + 1) - np.sum(gammaln(mat + 1))
            )
        lp_obs = table_logp(obs_mat)
        rng_f = np.random.default_rng(42)
        labels_r = np.repeat(np.arange(len(r_sums)), r_sums)
        labels_c = np.repeat(np.arange(len(c_sums)), c_sums)
        le_cnt = 0
        n_mc = 20000
        for _ in range(n_mc):
            perm_c = rng_f.permutation(labels_c)
            sim = np.zeros_like(obs_mat)
            np.add.at(sim, (labels_r, perm_c), 1)
            if table_logp(sim) <= lp_obs + 1e-12:
                le_cnt += 1
        p_ffh = (le_cnt + 1) / (n_mc + 1)
        print(f"\n[{label}] Monte Carlo FFH P = {p_ffh:.4f}")
        for grp_name, row_v in ct.iterrows():
            pos_n = int(row_v.get(1.0, 0))
            tot_g = int(row_v.sum())
            print(f"  {grp_name:22s}: {pos_n}/{tot_g} ({100.0 * pos_n / max(tot_g, 1):.1f}%)")

    depleted_9 = m_clin[(m_clin["Full_Config_4Class"] != "SNV_Neg") & (m_clin["Abl_Config_4Class"] == "No_Retained_Variants")]
    print("\n=== 3. PROFILE OF THE 9 PATIENTS LOSING ALL VARIANTS UNDER ABLATION ===")
    print(depleted_9[["Full_Sample_ID", "Full_Retained_SNVs", "Dual_MRD", "Relapse", "WHO_ICC_Molecular_Subtype"]].to_string(index=False))

    # 4. Patient-Matched Random Variant Ablation (200 iterations)
    print(f"\n=== 4. PATIENT-MATCHED RANDOM VARIANT ABLATION ({N_PERM} ITERATIONS) ===")
    full_cfg_map = dict(zip(comp["Full_Sample_ID"], comp["Full_Config_4Class"]))
    mixed_patients_data = []
    n_det_changes = 0

    for sid, df_pt in in_df.groupby("sample_id"):
        k_low = int(df_pt["is_low_vaf"].sum())
        n_tot = len(df_pt)
        if k_low == 0:
            continue
        if k_low == n_tot:
            # Every variant in this patient has VAF < 0.05; removing k_low variants always leaves 0 variants
            if full_cfg_map[sid] != "No_Retained_Variants":
                n_det_changes += 1
        else:
            mixed_patients_data.append((sid, df_pt.reset_index(drop=True), k_low))

    obs_mixed_changes = obs_tot_changed - n_det_changes
    print(f"Patients with k_low == n_tot (deterministic depletion): {n_det_changes}")
    print(f"Patients with 1 <= k_low < n_tot (non-deterministic mixed-VAF): {len(mixed_patients_data)}")
    print(f"Observed changes in mixed-VAF patients (low-VAF ablation): {obs_mixed_changes} / {len(mixed_patients_data)}")

    n_workers = min(max(cpu_count() - 2, 1), 16)
    tasks = [(i, mixed_patients_data, full_cfg_map, n_det_changes) for i in range(N_PERM)]
    with Pool(processes=n_workers) as pool:
        perm_res = pool.map(run_one_permutation, tasks)

    perm_df = pd.DataFrame(perm_res, columns=["Perm_Iter", "Total_Changed_87", "Mixed_Changed_21", "To_Clonal_Only", "To_Single_Subclone"])
    p_emp_tot = (int((perm_df["Total_Changed_87"] >= obs_tot_changed).sum()) + 1) / (N_PERM + 1)
    p_emp_mix = (int((perm_df["Mixed_Changed_21"] >= obs_mixed_changes).sum()) + 1) / (N_PERM + 1)

    print(f"\nRandom Matched Ablation Results ({N_PERM} permutations):")
    print(f"  Total changed (out of 87)  : Observed = {obs_tot_changed} vs Random mean = {perm_df['Total_Changed_87'].mean():.2f} (SD = {perm_df['Total_Changed_87'].std():.2f}, median = {perm_df['Total_Changed_87'].median():.1f}, range = [{perm_df['Total_Changed_87'].min()}, {perm_df['Total_Changed_87'].max()}]) | One-sided P = {p_emp_tot:.4f}")
    print(f"  Mixed-VAF changed (of 21)  : Observed = {obs_mixed_changes} vs Random mean = {perm_df['Mixed_Changed_21'].mean():.2f} (SD = {perm_df['Mixed_Changed_21'].std():.2f}, median = {perm_df['Mixed_Changed_21'].median():.1f}, range = [{perm_df['Mixed_Changed_21'].min()}, {perm_df['Mixed_Changed_21'].max()}]) | One-sided P = {p_emp_mix:.4f}")

    out_perm = os.path.join(PILOT_DIR, "patient_matched_random_ablation_200perms.tsv")
    perm_df.to_csv(out_perm, sep="\t", index=False)
    print(f"\nSaved random ablation null distribution -> {out_perm}")


if __name__ == "__main__":
    main()
