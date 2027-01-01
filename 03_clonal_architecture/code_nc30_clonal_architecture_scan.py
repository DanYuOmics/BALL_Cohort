#!/usr/bin/env python3
"""
Step 16 (code_nc30): All-87 Clonal Architecture Scan & Parallel_Multi_Subclones Statistical Evaluation
- Computes per-patient cluster topology metrics across all 87 Panel samples directly from
  'panel_87_pyclone_mutations_output.tsv' and 'panel_87_pyclone_subclone_summary.tsv'
- Applies pigeonhole-principle topology classification without forcing unidentifiable directed trees
- Evaluates statistical enrichment of Multi-Subclone Coexistence / Parallel Evolution (n=14)
  against Chr21 multi-chromosome gain profile, RTK-RAS pathway subclonal mutations, and clinical relapse/EFS
"""

import os
import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
MUT_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_mutations_output.tsv")
SUMM_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_subclone_summary.tsv")
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
OUT_SCAN_TSV = os.path.join(BASE_DIR, "panel_87_clonal_architecture_full_scan.tsv")

RAS_GENES = {"NRAS", "KRAS", "PTPN11", "FLT3", "NF1", "BRAF", "CBL"}


def shannon_entropy_from_ccfs(ccfs):
    vals = np.array([c for c in ccfs if c > 0], dtype=float)
    if len(vals) <= 1:
        return 0.0
    p = vals / vals.sum()
    return float(-np.sum(p * np.log2(p)))


def main():
    mut = pd.read_csv(MUT_TSV, sep="\t")
    summ = pd.read_csv(SUMM_TSV, sep="\t")
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")

    rows = []
    for _, srow in summ.iterrows():
        sid = srow["Sample_ID"]
        sub_m = mut[mut["sample_id"] == sid].copy()

        if len(sub_m) == 0:
            rows.append({
                "Sample_ID": sid,
                "Somatic_SNV_Count": 0,
                "Total_Clusters": 0,
                "Clonal_Clusters": 0,
                "Subclonal_Clusters": 0,
                "Truncal_SNV_Count": 0,
                "Subclonal_SNV_Count": 0,
                "Truncal_Mutation_Fraction": np.nan,
                "Truncal_Cluster_CCF": np.nan,
                "Max_Subclone_CCF": np.nan,
                "Min_Subclone_CCF": np.nan,
                "Sum_Subclone_CCFs": 0.0,
                "CCF_Span": np.nan,
                "Shannon_Diversity_Bits": 0.0,
                "Architecture_Class": "No_SNV_Detected",
                "Pigeonhole_Parallel_Status": "Not_Applicable",
                "Cluster_CCF_Profile": "None",
                "Subclonal_RAS_Pathway_Genes": "None",
            })
            continue

        # Aggregate cluster-level metrics
        cl_df = (
            sub_m.groupby("cluster_id", as_index=False)
            .agg(
                cluster_ccf=("Cluster_Mean_CCF", "first"),
                n_muts=("mutation_id", "count"),
                genes=("gene", lambda x: ",".join(sorted(set(x)))),
            )
            .sort_values("cluster_ccf", ascending=False)
            .reset_index(drop=True)
        )

        clonal_cl = cl_df[cl_df["cluster_ccf"] >= 0.85]
        subclonal_cl = cl_df[cl_df["cluster_ccf"] < 0.85]

        n_total_cl = len(cl_df)
        n_clonal_cl = len(clonal_cl)
        n_subclonal_cl = len(subclonal_cl)

        truncal_snvs = int(clonal_cl["n_muts"].sum())
        subclonal_snvs = int(subclonal_cl["n_muts"].sum())
        total_snvs = int(len(sub_m))
        truncal_frac = round(truncal_snvs / total_snvs, 4)

        truncal_ccf = float(clonal_cl["cluster_ccf"].max()) if n_clonal_cl > 0 else np.nan
        max_sub_ccf = float(subclonal_cl["cluster_ccf"].max()) if n_subclonal_cl > 0 else np.nan
        min_sub_ccf = float(subclonal_cl["cluster_ccf"].min()) if n_subclonal_cl > 0 else np.nan
        sum_sub_ccf = float(subclonal_cl["cluster_ccf"].sum()) if n_subclonal_cl > 0 else 0.0

        ccf_span = round(float(cl_df["cluster_ccf"].max() - cl_df["cluster_ccf"].min()), 4) if n_total_cl > 1 else 0.0
        shannon_bits = round(shannon_entropy_from_ccfs(cl_df["cluster_ccf"].tolist()), 4)

        # Pigeonhole-principled topology classification
        if n_subclonal_cl == 0:
            arch_class = "Monoclonal_Truncal_Only"
            pigeonhole_status = "Single_Clonal_Population"
        elif n_subclonal_cl == 1:
            arch_class = "Single_Subclone_Branch"
            pigeonhole_status = "Single_Subclonal_Lineage"
        else:
            arch_class = "Multi_Subclone_Coexistence"
            parent_cap = truncal_ccf if not np.isnan(truncal_ccf) else 1.0
            if sum_sub_ccf > parent_cap + 1e-6:
                pigeonhole_status = "Pigeonhole_Forced_Parallel (Sum_Subclone_CCF > Truncal_CCF)"
            else:
                pigeonhole_status = "Topology_Ambiguous (Linear_or_Parallel_Compatible)"

        profile_str = " ; ".join(
            [f"C{int(r.cluster_id)}:CCF={r.cluster_ccf:.3f}[{r.genes}]" for _, r in cl_df.iterrows()]
        )

        sub_ras = sorted(set(sub_m[sub_m["Cluster_Mean_CCF"] < 0.85]["gene"]) & RAS_GENES)
        ras_str = ",".join(sub_ras) if sub_ras else "None"

        rows.append({
            "Sample_ID": sid,
            "Somatic_SNV_Count": total_snvs,
            "Total_Clusters": n_total_cl,
            "Clonal_Clusters": n_clonal_cl,
            "Subclonal_Clusters": n_subclonal_cl,
            "Truncal_SNV_Count": truncal_snvs,
            "Subclonal_SNV_Count": subclonal_snvs,
            "Truncal_Mutation_Fraction": truncal_frac,
            "Truncal_Cluster_CCF": round(truncal_ccf, 4) if not np.isnan(truncal_ccf) else np.nan,
            "Max_Subclone_CCF": round(max_sub_ccf, 4) if not np.isnan(max_sub_ccf) else np.nan,
            "Min_Subclone_CCF": round(min_sub_ccf, 4) if not np.isnan(min_sub_ccf) else np.nan,
            "Sum_Subclone_CCFs": round(sum_sub_ccf, 4),
            "CCF_Span": ccf_span,
            "Shannon_Diversity_Bits": shannon_bits,
            "Architecture_Class": arch_class,
            "Pigeonhole_Parallel_Status": pigeonhole_status,
            "Cluster_CCF_Profile": profile_str,
            "Subclonal_RAS_Pathway_Genes": ras_str,
        })

    scan_df = pd.DataFrame(rows)
    merged = (
        scan_df.merge(
            summ[["Sample_ID", "Estimated_Tumor_Purity", "Chr21_Signature_Class", "CNV_Gain_Burden", "CNV_Loss_Burden"]],
            on="Sample_ID",
            how="left",
        )
        .merge(
            clin[["Patient_ID", "WHO-HAEM5/ICC", "Research_CNV_Gain_Profile", "Relapse_Status", "EFS_Month", "Event"]],
            left_on="Sample_ID",
            right_on="Patient_ID",
            how="left",
        )
        .drop(columns=["Patient_ID"])
    )
    merged.to_csv(OUT_SCAN_TSV, sep="\t", index=False)

    print("=== 1. All-87 Clonal Architecture Class Distribution ===")
    print(merged["Architecture_Class"].value_counts().to_string())

    print("\n=== 2. Pigeonhole Parallel Status Breakdown ===")
    print(merged["Pigeonhole_Parallel_Status"].value_counts().to_string())

    multi = merged[merged["Architecture_Class"] == "Multi_Subclone_Coexistence"].copy()
    print(f"\n=== 3. Multi-Subclone Coexistence Cases (n = {len(multi)}) ===")
    disp_cols = [
        "Sample_ID", "WHO-HAEM5/ICC", "CNV_Gain_Burden", "Chr21_Signature_Class",
        "Subclonal_Clusters", "Sum_Subclone_CCFs", "Pigeonhole_Parallel_Status",
        "Subclonal_RAS_Pathway_Genes", "Relapse_Status", "Cluster_CCF_Profile"
    ]
    print(multi[disp_cols].to_string(index=False))

    # Statistical comparisons: Multi_Subclone_Coexistence vs. Others (and within SNV-positive patients)
    for label, sub_cohort in [("All Panel_87 (n=87)", merged), ("SNV-Positive Panel (n=" + str((merged["Somatic_SNV_Count"] > 0).sum()) + ")", merged[merged["Somatic_SNV_Count"] > 0])]:
        is_multi = sub_cohort["Architecture_Class"] == "Multi_Subclone_Coexistence"
        is_chr21_pos = sub_cohort["Chr21_Signature_Class"].str.startswith("Chr21_Signature_Positive", na=False)
        is_multi_gain = sub_cohort["Research_CNV_Gain_Profile"].str.contains("multi-chromosome gain", na=False)
        has_sub_ras = sub_cohort["Subclonal_RAS_Pathway_Genes"] != "None"

        print(f"\n=== 4. Hypothesis Tests in {label} ===")
        # A. CNV_Gain_Burden Mann-Whitney U
        g_m = sub_cohort.loc[is_multi, "CNV_Gain_Burden"]
        g_o = sub_cohort.loc[~is_multi, "CNV_Gain_Burden"]
        u_stat, p_u = stats.mannwhitneyu(g_m, g_o, alternative="two-sided")
        print(f"CNV_Gain_Burden median: Multi={g_m.median():.1f} (IQR {g_m.quantile(0.25):.1f}-{g_m.quantile(0.75):.1f}) vs. Other={g_o.median():.1f} (IQR {g_o.quantile(0.25):.1f}-{g_o.quantile(0.75):.1f}), Mann-Whitney p={p_u:.4g}")

        # B. Chr21_Signature_Positive Fisher exact
        ct_c21 = pd.crosstab(is_multi, is_chr21_pos)
        if ct_c21.shape == (2, 2):
            or_c21, p_c21 = stats.fisher_exact(ct_c21)
            print(f"Chr21_Signature_Positive: Multi={is_chr21_pos[is_multi].sum()}/{is_multi.sum()} ({100*is_chr21_pos[is_multi].mean():.1f}%) vs. Other={is_chr21_pos[~is_multi].sum()}/{(~is_multi).sum()} ({100*is_chr21_pos[~is_multi].mean():.1f}%), OR={or_c21:.2f}, Fisher p={p_c21:.4g}")

        # C. Multi-chromosome CNV gain profile Fisher exact
        ct_mg = pd.crosstab(is_multi, is_multi_gain)
        if ct_mg.shape == (2, 2):
            or_mg, p_mg = stats.fisher_exact(ct_mg)
            print(f"Multi-Chr CNV Gain Profile: Multi={is_multi_gain[is_multi].sum()}/{is_multi.sum()} ({100*is_multi_gain[is_multi].mean():.1f}%) vs. Other={is_multi_gain[~is_multi].sum()}/{(~is_multi).sum()} ({100*is_multi_gain[~is_multi].mean():.1f}%), OR={or_mg:.2f}, Fisher p={p_mg:.4g}")

        # D. Subclonal RTK-RAS pathway mutation Fisher exact
        ct_ras = pd.crosstab(is_multi, has_sub_ras)
        if ct_ras.shape == (2, 2):
            or_ras, p_ras = stats.fisher_exact(ct_ras)
            print(f"Subclonal RTK-RAS Mutation: Multi={has_sub_ras[is_multi].sum()}/{is_multi.sum()} ({100*has_sub_ras[is_multi].mean():.1f}%) vs. Other={has_sub_ras[~is_multi].sum()}/{(~is_multi).sum()} ({100*has_sub_ras[~is_multi].mean():.1f}%), OR={or_ras:.2f}, Fisher p={p_ras:.4g}")

        # E. Relapse status Fisher exact (excluding Unknown)
        known_rel = sub_cohort[sub_cohort["Relapse_Status"].isin(["Relapsed", "Non-relapsed"])]
        m_rel = known_rel["Architecture_Class"] == "Multi_Subclone_Coexistence"
        y_rel = known_rel["Relapse_Status"] == "Relapsed"
        ct_rel = pd.crosstab(m_rel, y_rel)
        if ct_rel.shape == (2, 2):
            or_rel, p_rel = stats.fisher_exact(ct_rel)
            print(f"Relapse Rate: Multi={y_rel[m_rel].sum()}/{m_rel.sum()} ({100*y_rel[m_rel].mean():.1f}%) vs. Other={y_rel[~m_rel].sum()}/{(~m_rel).sum()} ({100*y_rel[~m_rel].mean():.1f}%), OR={or_rel:.2f}, Fisher p={p_rel:.4g}")


if __name__ == "__main__":
    main()
