#!/usr/bin/env python3
"""
code_nc131_low_vaf_ablation_pilot.py:
Low-cost Pilot for High-Confidence Low-VAF (VAF < 0.05) Variant Ablation Analysis.
- Audits the 45 VAF < 0.05 variants within existing PyClone-VI results (n=141 variants, n=87 patients).
- Runs PyClone-VI once on Full (141 variants) and once on Low-VAF Ablated (96 variants with VAF >= 0.05)
  using identical purity, CN, and PyClone-VI parameters as code_nc20.
- Marks patients with 0 retained variants after ablation as 'No_Retained_Variants' (not true SNV_Neg).
- Outputs variant audit, low-VAF-only subclone cluster summary, and configuration transition matrix.
"""

import os
import re
import subprocess
import h5py
import numpy as np
import pandas as pd

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
PURITY_PATH = os.path.join(BASE_DIR, "panel_87_tumor_purity.tsv")
IN_TSV = os.path.join(BASE_DIR, "pyclone_vi_input_all_patients.tsv")
ORIG_MUT_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_mutations_output.tsv")
ORIG_SUB_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_subclone_summary.tsv")

PILOT_DIR = os.path.join(BASE_DIR, "tpm", "low_vaf_ablation_pilot")
PYCLONE_BIN = "/home/dyu/miniconda3/envs/pyclone_vi_env/bin/pyclone-vi"
CLONAL_CCF_CUTOFF = 0.85
LOW_VAF_CUTOFF = 0.05


def extract_elbo(h5_path: str, stdout_text: str) -> float:
    try:
        with h5py.File(h5_path, "r") as hf:
            if "stats" in hf and "elbo" in hf["stats"]:
                arr = np.array(hf["stats"]["elbo"][()])
                return float(arr) if arr.ndim == 0 else float(np.nanmax(arr))
    except Exception:
        pass
    m = re.search(r"Final ELBO:\s*([-+0-9.eE]+)", stdout_text)
    return float(m.group(1)) if m else np.nan


def classify_4config(n_snv: int, n_sub_clusters: int, is_ablated_empty: bool = False) -> str:
    if is_ablated_empty:
        return "No_Retained_Variants"
    if n_snv == 0:
        return "SNV_Neg"
    if n_sub_clusters == 0:
        return "Clonal_Only"
    if n_sub_clusters == 1:
        return "Single_Subclone"
    return "Multi_Subclone"


def run_pyclone_condition(all_87_samples: list, cond_df: pd.DataFrame, run_subdir: str, is_ablated: bool) -> pd.DataFrame:
    os.makedirs(run_subdir, exist_ok=True)
    mut_samples = sorted(cond_df["sample_id"].astype(str).unique())
    mut_out_list = []

    for sid in mut_samples:
        sub = cond_df[cond_df["sample_id"] == sid].copy()
        pt_in = os.path.join(run_subdir, f"{sid}_input.tsv")
        pt_h5 = os.path.join(run_subdir, f"{sid}.h5")
        pt_out = os.path.join(run_subdir, f"{sid}_results.tsv")
        sub.to_csv(pt_in, sep="\t", index=False)

        n_mut = len(sub)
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
        merged_pt = pd.merge(
            sub[["mutation_id", "sample_id", "gene", "chromosome", "position", "ref_counts", "alt_counts", "vaf", "major_cn", "minor_cn", "normal_cn", "tumour_content"]],
            res_df[["mutation_id", "cluster_id", "cellular_prevalence", "cellular_prevalence_std", "cluster_assignment_prob"]],
            on="mutation_id",
            how="inner",
        )
        cl_means = merged_pt.groupby("cluster_id")["cellular_prevalence"].mean()
        merged_pt["Cluster_Mean_CCF"] = merged_pt["cluster_id"].map(cl_means).round(4)
        mut_out_list.append(merged_pt)

    cond_mut_df = pd.concat(mut_out_list, ignore_index=True) if mut_out_list else pd.DataFrame()
    by_pt = {str(k): v for k, v in cond_mut_df.groupby("sample_id")} if not cond_mut_df.empty else {}

    pt_rows = []
    for sid in all_87_samples:
        if sid not in by_pt:
            pt_rows.append({
                "Sample_ID": sid,
                "Retained_SNVs": 0,
                "Total_Clusters": 0,
                "Subclone_Clusters_lt_085": 0,
                "Subclonal_Mut_Count": 0,
                "Config_4Class": classify_4config(0, 0, is_ablated_empty=is_ablated),
            })
        else:
            sdf = by_pt[sid]
            cl_grp = sdf.groupby("cluster_id").agg(n_mut=("mutation_id", "count"), mean_ccf=("Cluster_Mean_CCF", "first"))
            n_sub_c = int((cl_grp["mean_ccf"] < CLONAL_CCF_CUTOFF).sum())
            n_sub_m = int(cl_grp.loc[cl_grp["mean_ccf"] < CLONAL_CCF_CUTOFF, "n_mut"].sum())
            pt_rows.append({
                "Sample_ID": sid,
                "Retained_SNVs": int(len(sdf)),
                "Total_Clusters": int(len(cl_grp)),
                "Subclone_Clusters_lt_085": n_sub_c,
                "Subclonal_Mut_Count": n_sub_m,
                "Config_4Class": classify_4config(len(sdf), n_sub_c, is_ablated_empty=False),
            })
    return pd.DataFrame(pt_rows)


def main():
    os.makedirs(PILOT_DIR, exist_ok=True)
    purity_df = pd.read_csv(PURITY_PATH, sep="\t")
    all_87_samples = sorted(purity_df["Sample_ID"].astype(str).unique())
    in_df = pd.read_csv(IN_TSV, sep="\t")
    in_df["vaf_num"] = pd.to_numeric(in_df["vaf"], errors="coerce")

    # 1. Variant-level audit on existing PyClone output
    orig_mut = pd.read_csv(ORIG_MUT_TSV, sep="\t")
    orig_sub = pd.read_csv(ORIG_SUB_TSV, sep="\t")
    orig_mut["sample_id"] = orig_mut["sample_id"].astype(str).str.strip()
    orig_mut["vaf_num"] = pd.to_numeric(orig_mut["vaf"], errors="coerce")
    orig_mut["is_low_vaf"] = orig_mut["vaf_num"] < LOW_VAF_CUTOFF
    orig_mut["is_subclonal"] = orig_mut["Cluster_Mean_CCF"] < CLONAL_CCF_CUTOFF

    low_df = orig_mut[orig_mut["is_low_vaf"]].copy()
    print("=== STEP 1: VARIANT-LEVEL AUDIT (VAF < 0.05) ===")
    print(f"Total high-confidence variants: {len(orig_mut)} | Low-VAF (<0.05): {len(low_df)}")
    print(f"Patients carrying >=1 low-VAF variant: {low_df['sample_id'].nunique()}")
    print(f"Low-VAF Clonal (Cluster Mean CCF >= 0.85): {(~low_df['is_subclonal']).sum()} | Subclonal (< 0.85): {low_df['is_subclonal'].sum()}")

    # Subclonal clusters composed exclusively of low-VAF variants
    sub_clusters = orig_mut[orig_mut["is_subclonal"]].groupby(["sample_id", "cluster_id"])
    low_only_clusters = []
    for (sid, cid), cdf in sub_clusters:
        if bool(cdf["is_low_vaf"].all()):
            low_only_clusters.append({
                "Sample_ID": sid,
                "Cluster_ID": cid,
                "N_Variants": len(cdf),
                "Is_Singleton_Cluster": int(len(cdf) == 1),
                "Genes": ",".join(cdf["gene"].astype(str)),
                "Cluster_Mean_CCF": float(cdf["Cluster_Mean_CCF"].iloc[0]),
            })
    low_cl_df = pd.DataFrame(low_only_clusters)
    print(f"Subclonal clusters made ONLY of VAF < 0.05 variants: {len(low_cl_df)} (across {low_cl_df['Sample_ID'].nunique() if not low_cl_df.empty else 0} patients; singletons: {int(low_cl_df['Is_Singleton_Cluster'].sum()) if not low_cl_df.empty else 0})")
    if not low_cl_df.empty:
        print(low_cl_df.to_string(index=False))

    # Patients where >=50% of subclonal mutations have VAF < 0.05
    sub_mut_df = orig_mut[orig_mut["is_subclonal"]].groupby("sample_id").agg(
        tot_sub_mut=("mutation_id", "count"),
        low_sub_mut=("is_low_vaf", "sum"),
    )
    sub_mut_df["low_frac"] = sub_mut_df["low_sub_mut"] / sub_mut_df["tot_sub_mut"]
    maj_low_pts = sub_mut_df[sub_mut_df["low_frac"] >= 0.5]
    print(f"Subclone-bearing patients with >=50% of subclonal mutations at VAF < 0.05: {len(maj_low_pts)} / {len(sub_mut_df)}")

    # 2. Single-pass PyClone-VI runs: Full (141) vs Ablated (VAF >= 0.05, 96)
    print("\n=== STEP 2: SINGLE-PASS PYCLONE-VI (FULL vs LOW-VAF ABLATED) ===")
    full_in = in_df.copy()
    abl_in = in_df[in_df["vaf_num"] >= LOW_VAF_CUTOFF].copy()
    print(f"Full input variants: {len(full_in)} | Ablated input variants (VAF >= 0.05): {len(abl_in)}")

    full_pt = run_pyclone_condition(all_87_samples, full_in, os.path.join(PILOT_DIR, "full_141"), is_ablated=False)
    abl_pt = run_pyclone_condition(all_87_samples, abl_in, os.path.join(PILOT_DIR, "ablated_vaf_ge_005"), is_ablated=True)

    comp = pd.merge(
        full_pt.add_prefix("Full_"),
        abl_pt.add_prefix("Abl_"),
        left_on="Full_Sample_ID",
        right_on="Abl_Sample_ID",
    )
    comp["Config_Changed"] = comp["Full_Config_4Class"] != comp["Abl_Config_4Class"]

    print("\n=== STEP 3: CONFIGURATION TRANSITION MATRIX (FULL -> ABLATED) ===")
    ctab = pd.crosstab(comp["Full_Config_4Class"], comp["Abl_Config_4Class"], margins=True)
    print(ctab.to_string())
    print(f"\nPatients with 4-class configuration change: {int(comp['Config_Changed'].sum())} / {len(comp)}")
    print(f"Patients with 0 retained SNVs after ablation: {int((comp['Abl_Config_4Class'] == 'No_Retained_Variants').sum())}")

    comp.to_csv(os.path.join(PILOT_DIR, "pilot_full_vs_ablated_summary.tsv"), sep="\t", index=False)
    low_cl_df.to_csv(os.path.join(PILOT_DIR, "pilot_low_vaf_only_subclonal_clusters.tsv"), sep="\t", index=False)
    print(f"\nSaved pilot outputs to {PILOT_DIR}")


if __name__ == "__main__":
    main()
