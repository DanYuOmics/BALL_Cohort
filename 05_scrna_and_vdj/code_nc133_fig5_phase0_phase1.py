#!/usr/bin/env python3
"""
Phase 0 + Phase 1A + Phase 1B for Figure 5 Exploration:
- Phase 0: Builds Fig5_Integrated_Patient_Matrix.tsv on exact Panel_87 ∩ scRNA52 overlap.
  Keeps exp(H) and subclonal CCFs strictly as NaN for SNV-negative patients.
- Phase 1A: Genetic diversity (subclonal mutation count, exp(H), low-VAF count) vs
  B-state Shannon entropy (raw Spearman, SNV_Count-adjusted, B_Total_Cells-adjusted,
  and equal-cell-count subsampling sensitivity across 50 draws).
- Phase 1B: Four clonal configurations vs Pro-B%, C0%, BAALC, and Naive/CM T%
  (Kruskal-Wallis + group medians/IQRs).
"""

import os
import subprocess
import tempfile
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
SWEEP_DIR = os.path.join(BASE_DIR, "Patient_Level_Association_Sweep")
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
IN_TSV = os.path.join(BASE_DIR, "pyclone_vi_input_all_patients.tsv")
MUT_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_mutations_output.tsv")
MASTER_52_TSV = os.path.join(SWEEP_DIR, "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv")
PILOT_SUM = os.path.join(BASE_DIR, "tpm", "low_vaf_ablation_pilot", "pilot_full_vs_ablated_summary.tsv")
B_RDS = os.path.join(BASE_DIR, "BALL_scRNA_B_Lineage_52patients.rds")

OUT_DIR = os.path.join(BASE_DIR, "tpm", "fig5_phase0_phase1")
OUT_MATRIX = os.path.join(OUT_DIR, "Fig5_Integrated_Patient_Matrix.tsv")
R_BIN = "/home/dyu/miniconda3/envs/seurat_env/bin/Rscript"
CLONAL_CCF_CUTOFF = 0.85
LOW_VAF_CUTOFF = 0.05


def parse_mrd_strict(series):
    s = series.astype("string").str.strip()
    out = pd.Series(np.nan, index=s.index, dtype=float)
    out.loc[s.str.startswith("Positive", na=False)] = 1.0
    out.loc[s.str.startswith("Negative", na=False)] = 0.0
    return out


def shannon_from_counts(counts):
    arr = np.asarray(counts, dtype=float)
    tot = arr.sum()
    if tot <= 0:
        return np.nan
    p = arr[arr > 0] / tot
    return float(-np.sum(p * np.log(p)))


def extract_b_cells_from_rds(tmp_dir):
    out_cells = os.path.join(tmp_dir, "b_cells_meta.tsv")
    r_code = f'''
suppressPackageStartupMessages({{
  library(Seurat)
  library(dplyr)
}})
b_obj <- readRDS("{B_RDS}")
md <- b_obj@meta.data
pid_col <- intersect(c("Patient_ID", "patient_id", "Sample_ID", "sample_id", "orig.ident"), colnames(md))[1]
st_col <- intersect(c("B_Lineage_Stage", "B_Stage", "Stage", "Stage_Label"), colnames(md))[1]
df_out <- data.frame(
  Patient_ID = trimws(as.character(md[[pid_col]])),
  Stage = trimws(as.character(md[[st_col]])),
  stringsAsFactors = FALSE
)
write.table(df_out, "{out_cells}", sep="\\t", row.names=FALSE, quote=FALSE)
'''
    r_file = os.path.join(tmp_dir, "dump_b_cells.R")
    with open(r_file, "w") as f:
        f.write(r_code)
    subprocess.run([R_BIN, r_file], check=True)
    return pd.read_csv(out_cells, sep="\t")


def partial_spearman(x, y, cov_series):
    x_arr = pd.to_numeric(pd.Series(x), errors="coerce").to_numpy(dtype=float)
    y_arr = pd.to_numeric(pd.Series(y), errors="coerce").to_numpy(dtype=float)
    c_arr = pd.to_numeric(pd.Series(cov_series), errors="coerce").to_numpy(dtype=float)
    m = np.isfinite(x_arr) & np.isfinite(y_arr) & np.isfinite(c_arr)
    xv, yv, cv = x_arr[m], y_arr[m], c_arr[m]
    n = len(xv)
    if n < 6 or np.std(cv) == 0:
        return n, np.nan, np.nan
    rx = stats.rankdata(xv)
    ry = stats.rankdata(yv)
    Z = np.column_stack([np.ones(n), stats.rankdata(cv)])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    if np.std(ex) == 0 or np.std(ey) == 0:
        return n, np.nan, np.nan
    rho_p = float(np.corrcoef(ex, ey)[0, 1])
    df_d = n - 3
    t_val = rho_p * np.sqrt(df_d / max(1.0 - rho_p ** 2, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_val), df=df_d))
    return n, rho_p, pval


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # 1. Clinical metadata
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    mrd_f = parse_mrd_strict(clin["MRD_Flow"])
    mrd_v = parse_mrd_strict(clin["MRD_VDJ"])
    clin["Dual_MRD_Pos"] = np.where(
        (mrd_f == 1.0) | (mrd_v == 1.0), 1.0,
        np.where((mrd_f == 0.0) & (mrd_v == 0.0), 0.0, np.nan)
    )
    age_col = next((c for c in ["Age_Months", "Age_Month", "Age"] if c in clin.columns), None)
    clin["Age_Months_Num"] = pd.to_numeric(clin[age_col], errors="coerce") if age_col else np.nan
    clin["WBC_Num"] = pd.to_numeric(clin["WBC"], errors="coerce")

    # 2. Panel_87 SNV + PyClone-VI + Low-VAF ablation
    in_df = pd.read_csv(IN_TSV, sep="\t")
    in_df["sample_id"] = in_df["sample_id"].astype(str).str.strip()
    in_df["vaf_num"] = pd.to_numeric(in_df["vaf"], errors="coerce")
    in_df["dp_num"] = pd.to_numeric(in_df["ref_counts"], errors="coerce") + pd.to_numeric(in_df["alt_counts"], errors="coerce")

    mut_df = pd.read_csv(MUT_TSV, sep="\t")
    mut_df["sample_id"] = mut_df["sample_id"].astype(str).str.strip()
    mut_df["vaf_num"] = pd.to_numeric(mut_df["vaf"], errors="coerce")
    mut_df["is_low_vaf"] = mut_df["vaf_num"] < LOW_VAF_CUTOFF

    pil_df = pd.read_csv(PILOT_SUM, sep="\t")
    pil_df["Patient_ID"] = pil_df["Full_Sample_ID"].astype(str).str.strip()
    pil_df["Ablation_Config_Changed"] = (
        (pil_df["Full_Config_4Class"] != "SNV_Neg")
        & (pil_df["Full_Config_4Class"] != pil_df["Abl_Config_4Class"])
    ).astype(int)

    all_87_ids = sorted(pil_df["Patient_ID"].unique())
    mut_by_pt = {k: v for k, v in mut_df.groupby("sample_id")}
    in_by_pt = {k: v for k, v in in_df.groupby("sample_id")}

    gen_rows = []
    for sid in all_87_ids:
        idf = in_by_pt.get(sid, pd.DataFrame())
        mdf = mut_by_pt.get(sid, pd.DataFrame())
        tot_snv = int(len(idf))
        med_dp = float(idf["dp_num"].median()) if len(idf) > 0 else np.nan
        purity = float(idf["tumour_content"].iloc[0]) if len(idf) > 0 else np.nan
        n_low = int((idf["vaf_num"] < LOW_VAF_CUTOFF).sum()) if len(idf) > 0 else 0
        low_frac = float(n_low / tot_snv) if tot_snv > 0 else np.nan

        if tot_snv == 0 or mdf.empty:
            # Strictly keep exp(H) and subclonal CCFs as NaN for SNV-negative patients
            gen_rows.append({
                "Patient_ID": sid,
                "Total_SNV_Count": 0,
                "Subclonal_Mut_Count": 0,
                "LowVAF_Mut_Count": 0,
                "LowVAF_Fraction": np.nan,
                "Subclonal_Clusters_Count": 0,
                "Clonal_Config_4Class": "SNV_Neg",
                "Effective_Cluster_Num_expH": np.nan,
                "Mean_Subclonal_CCF": np.nan,
                "Max_Subclonal_CCF": np.nan,
                "Median_Depth_at_Retained_Variant_Sites": np.nan,
                "Tumor_Purity": np.nan,
            })
        else:
            cl_grp = mdf.groupby("cluster_id").agg(n_mut=("mutation_id", "count"), mean_ccf=("Cluster_Mean_CCF", "first"))
            counts = cl_grp["n_mut"].to_numpy(dtype=float)
            assert int(counts.sum()) == tot_snv, f"Count mismatch in {sid}: {int(counts.sum())} vs {tot_snv}"
            sub_cl = cl_grp[cl_grp["mean_ccf"] < CLONAL_CCF_CUTOFF]
            n_sub_c = int(len(sub_cl))
            n_sub_m = int(mdf["cluster_id"].isin(sub_cl.index).sum())
            p_mut = counts / counts.sum()
            eff_h = float(np.exp(-np.sum(p_mut * np.log(p_mut))))
            mean_sub_ccf = float(sub_cl["mean_ccf"].mean()) if n_sub_c > 0 else np.nan
            max_sub_ccf = float(sub_cl["mean_ccf"].max()) if n_sub_c > 0 else np.nan
            if n_sub_c == 0:
                cfg4 = "Clonal_Only"
            elif n_sub_c == 1:
                cfg4 = "Single_Subclone"
            else:
                cfg4 = "Multi_Subclone"
            gen_rows.append({
                "Patient_ID": sid,
                "Total_SNV_Count": tot_snv,
                "Subclonal_Mut_Count": n_sub_m,
                "LowVAF_Mut_Count": n_low,
                "LowVAF_Fraction": round(low_frac, 4),
                "Subclonal_Clusters_Count": n_sub_c,
                "Clonal_Config_4Class": cfg4,
                "Effective_Cluster_Num_expH": round(eff_h, 4),
                "Mean_Subclonal_CCF": round(mean_sub_ccf, 4) if np.isfinite(mean_sub_ccf) else np.nan,
                "Max_Subclonal_CCF": round(max_sub_ccf, 4) if np.isfinite(max_sub_ccf) else np.nan,
                "Median_Depth_at_Retained_Variant_Sites": round(med_dp, 1) if np.isfinite(med_dp) else np.nan,
                "Tumor_Purity": round(purity, 4) if np.isfinite(purity) else np.nan,
            })

    gen_df = pd.DataFrame(gen_rows).merge(
        pil_df[["Patient_ID", "Ablation_Config_Changed", "Abl_Config_4Class"]], on="Patient_ID", how="left"
    )

    # 3. scRNA52 patient-level features + cell-level B-state Shannon entropy
    sc52 = pd.read_csv(MASTER_52_TSV, sep="\t")
    sc52["Patient_ID"] = sc52["Patient_ID"].astype(str).str.strip()
    sc52 = sc52.drop(columns=[c for c in sc52.columns if c.endswith(".y")])
    sc52.columns = [c[:-2] if c.endswith(".x") else c for c in sc52.columns]

    with tempfile.TemporaryDirectory(prefix="fig5_b_entropy_") as tmpd:
        b_cells = extract_b_cells_from_rds(tmpd)
    b_cells["Patient_ID"] = b_cells["Patient_ID"].astype(str).str.strip()
    b_cells = b_cells[b_cells["Patient_ID"].isin(set(sc52["Patient_ID"]))].copy()
    b_cells["Stage"] = b_cells["Stage"].astype("string").str.strip()
    assert int(b_cells["Stage"].isna().sum() + (b_cells["Stage"] == "").sum()) == 0, "Missing B-cell Stage in RDS"

    ent_rows = []
    for pid, grp in b_cells.groupby("Patient_ID"):
        vc = grp["Stage"].value_counts()
        ent_rows.append({
            "Patient_ID": pid,
            "B_Total_Cells_RDS": int(len(grp)),
            "B_State_Shannon_Entropy": round(shannon_from_counts(vc.values), 4),
        })
    ent_df = pd.DataFrame(ent_rows)

    c0_col = [c for c in ["B_ClustPct_C0", "B_ClustPct_0", "Quiescent_C0_Pct"] if c in sc52.columns][0]
    t_mem_col = "T_inT_Pct_Naive___Central_Memory_T_cells"

    rna_keep = pd.DataFrame({
        "Patient_ID": sc52["Patient_ID"],
        "ProB_Blast_Pct": pd.to_numeric(sc52["B_inB_Pct_Pro_B_Blast"], errors="coerce"),
        "Quiescent_C0_Pct": pd.to_numeric(sc52[c0_col], errors="coerce"),
        "PreB_Blast_Pct": pd.to_numeric(sc52["B_inB_Pct_Pre_B_Blast"], errors="coerce") if "B_inB_Pct_Pre_B_Blast" in sc52.columns else np.nan,
        "Mature_B_Pct": pd.to_numeric(sc52["B_inB_Pct_Mature_B"], errors="coerce") if "B_inB_Pct_Mature_B" in sc52.columns else np.nan,
        "Cycling_B_Pct": pd.to_numeric(sc52["B_inB_Pct_Cycling_BALL_Blast"], errors="coerce") if "B_inB_Pct_Cycling_BALL_Blast" in sc52.columns else np.nan,
        "BAALC_Mean": pd.to_numeric(sc52["B_BAALC_Mean"], errors="coerce") if "B_BAALC_Mean" in sc52.columns else np.nan,
        "NaiveCM_T_Pct": pd.to_numeric(sc52[t_mem_col], errors="coerce") if t_mem_col in sc52.columns else np.nan,
        "B_Total_Cells_Master": pd.to_numeric(sc52["B_Total_Cells"], errors="coerce") if "B_Total_Cells" in sc52.columns else np.nan,
    }).merge(ent_df, on="Patient_ID", how="left")

    # 4. Phase 0: Strict intersection matrix (Panel_87 ∩ scRNA52)
    mat = gen_df.merge(rna_keep, on="Patient_ID", how="inner").merge(
        clin[["Patient_ID", "Dual_MRD_Pos", "Age_Months_Num", "WBC_Num", "WHO_ICC_Molecular_Subtype"]],
        on="Patient_ID", how="left"
    )
    mat["B_Cells_N"] = np.where(mat["B_Total_Cells_RDS"].notna(), mat["B_Total_Cells_RDS"], mat["B_Total_Cells_Master"])
    mat.to_csv(OUT_MATRIX, sep="\t", index=False)

    print("=================================================================")
    print("PHASE 0: UNIFIED INTERSECTION MATRIX (Panel_87 ∩ scRNA52)")
    print("=================================================================")
    print(f"Actual paired N (Panel_87 ∩ scRNA52): {len(mat)} patients")
    print("Clonal_Config_4Class counts in paired cohort:")
    print(mat["Clonal_Config_4Class"].value_counts(dropna=False).to_string())
    print(f"Non-NA Effective_Cluster_Num_expH (SNV+ only): {int(mat['Effective_Cluster_Num_expH'].notna().sum())}")
    print(f"Non-NA Mean_Subclonal_CCF (subclone+ only)   : {int(mat['Mean_Subclonal_CCF'].notna().sum())}")
    print(f"Saved -> {OUT_MATRIX}")

    # 5. Phase 1A: Genetic diversity vs B-state Shannon entropy
    print("\n=================================================================")
    print("PHASE 1A: GENETIC DIVERSITY vs B-STATE SHANNON ENTROPY")
    print("=================================================================")
    div_specs = [
        ("Subclonal_Mut_Count (all paired)", "Subclonal_Mut_Count"),
        ("Effective_Cluster_Num_expH (SNV+ only)", "Effective_Cluster_Num_expH"),
        ("LowVAF_Mut_Count (all paired)", "LowVAF_Mut_Count"),
    ]
    for lbl, col in div_specs:
        sub_m = mat[[col, "B_State_Shannon_Entropy", "Total_SNV_Count", "B_Cells_N"]].dropna(subset=[col, "B_State_Shannon_Entropy"])
        n_v = len(sub_m)
        rho, pval = stats.spearmanr(sub_m[col], sub_m["B_State_Shannon_Entropy"])
        _, rho_snv, p_snv = partial_spearman(mat[col].values, mat["B_State_Shannon_Entropy"].values, mat["Total_SNV_Count"].values)
        _, rho_b, p_b = partial_spearman(mat[col].values, mat["B_State_Shannon_Entropy"].values, mat["B_Cells_N"].values)
        print(f"\n[{lbl}] N={n_v}")
        print(f"  Raw Spearman       : rho = {rho:+.4f}, P = {pval:.4g}")
        print(f"  SNV_Count-adjusted : rho = {rho_snv:+.4f}, P = {p_snv:.4g}")
        print(f"  B_Cells_N-adjusted : rho = {rho_b:+.4f}, P = {p_b:.4g}")

    # Equal B-cell-count subsampling sensitivity: fixed >=20 B cells on matched patient subset
    MIN_B_CELLS = 20
    b_cnt_p = b_cells.groupby("Patient_ID").size().reindex(mat["Patient_ID"])
    elig_pids = set(b_cnt_p[b_cnt_p >= MIN_B_CELLS].index)
    mat_elig = mat[mat["Patient_ID"].isin(elig_pids)].copy()
    sub_n_draw = MIN_B_CELLS
    rng = np.random.default_rng(42)
    sub_rhos_submut, sub_rhos_expc = [], []
    b_sub_grouped = {pid: grp["Stage"].to_numpy() for pid, grp in b_cells.groupby("Patient_ID") if pid in elig_pids}
    for _ in range(50):
        draw_map = {}
        for pid, arr_st in b_sub_grouped.items():
            chosen = rng.choice(arr_st, size=sub_n_draw, replace=False)
            _, cnts = np.unique(chosen, return_counts=True)
            draw_map[pid] = shannon_from_counts(cnts)
        tmp_ent = pd.to_numeric(mat_elig["Patient_ID"].map(draw_map), errors="coerce").to_numpy(dtype=float)
        v_sub = pd.to_numeric(mat_elig["Subclonal_Mut_Count"], errors="coerce").to_numpy(dtype=float)
        v_exp = pd.to_numeric(mat_elig["Effective_Cluster_Num_expH"], errors="coerce").to_numpy(dtype=float)
        m1 = np.isfinite(tmp_ent) & np.isfinite(v_sub)
        if m1.sum() >= 6:
            sub_rhos_submut.append(stats.spearmanr(v_sub[m1], tmp_ent[m1])[0])
        m2 = np.isfinite(tmp_ent) & np.isfinite(v_exp)
        if m2.sum() >= 6:
            sub_rhos_expc.append(stats.spearmanr(v_exp[m2], tmp_ent[m2])[0])

    print(f"\n[Equal B-Cell Subsampling Sensitivity: n={sub_n_draw} cells/patient, 50 draws, matched N={len(mat_elig)}]")
    if sub_rhos_submut:
        print(f"  Subclonal_Mut_Count vs Subsampled B Entropy: median rho = {np.median(sub_rhos_submut):+.4f}, IQR = [{np.percentile(sub_rhos_submut, 25):+.4f}, {np.percentile(sub_rhos_submut, 75):+.4f}]")
    if sub_rhos_expc:
        print(f"  Effective_Cluster_Num_expH vs Subsampled B Entropy: median rho = {np.median(sub_rhos_expc):+.4f}, IQR = [{np.percentile(sub_rhos_expc, 25):+.4f}, {np.percentile(sub_rhos_expc, 75):+.4f}]")

    # 6. Phase 1B: Clonal configurations vs cellular composition
    print("\n=================================================================")
    print("PHASE 1B: CLONAL CONFIGURATIONS vs CELLULAR COMPOSITION")
    print("=================================================================")
    cfg_order = ["SNV_Neg", "Clonal_Only", "Single_Subclone", "Multi_Subclone"]
    for rna_col, rna_lbl in [
        ("ProB_Blast_Pct", "Pro-B Blast (% of B)"),
        ("Quiescent_C0_Pct", "Quiescent C0 (% of B)"),
        ("BAALC_Mean", "Patient B-Cell BAALC Mean"),
        ("NaiveCM_T_Pct", "BM Naive/CM T (% of T)"),
    ]:
        grps = []
        desc_parts = []
        for c_lbl in cfg_order:
            vals = pd.to_numeric(mat.loc[mat["Clonal_Config_4Class"] == c_lbl, rna_col], errors="coerce").dropna().values
            grps.append(vals)
            if len(vals) > 0:
                q25, med, q75 = np.percentile(vals, [25, 50, 75])
                desc_parts.append(f"{c_lbl}(n={len(vals)}): med={med:.3f} [{q25:.3f}-{q75:.3f}]")
            else:
                desc_parts.append(f"{c_lbl}(n=0): NA")
        valid_grps = [g for g in grps if len(g) > 0]
        if len(valid_grps) >= 2:
            kw_stat, kw_p = stats.kruskal(*valid_grps)
            print(f"\n[{rna_lbl}] Kruskal-Wallis H = {kw_stat:.3f}, P = {kw_p:.4g} (groups with n>0: {len(valid_grps)})")
        else:
            print(f"\n[{rna_lbl}] Skipped Kruskal-Wallis (<2 non-empty groups; groups with n>0: {len(valid_grps)})")
        print("  " + " | ".join(desc_parts))


if __name__ == "__main__":
    main()
