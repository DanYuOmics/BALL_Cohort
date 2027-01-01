#!/usr/bin/env python3
"""
Step 6 (code_nc20): Full-Cohort Per-Patient PyClone-VI Modeling & 6-Sheet Supplementary Workbook Export
Cohort: Panel_87 Discovery Cohort (66 patients with 147 clean somatic variants + 21 SNV-silent patients)

Outputs:
  1. panel_87_pyclone_mutations_output.tsv (147 mutations with posterior CCF & cluster assignments)
  2. panel_87_pyclone_subclone_summary.tsv (87 patients integrated clonal architecture for survival analysis)
  3. Supplementary_Data_PyClone_Clonal_Evolution_Panel87.xlsx (6-sheet formatted workbook):
       - Sheet 1: Tumor_Purity
       - Sheet 2: Conservative_CN_Assignment
       - Sheet 3: PyClone_Input
       - Sheet 4: PyClone_QC
       - Sheet 5: PyClone_Output
       - Sheet 6: Subclone_Summary
"""

import os
import re
import subprocess
import h5py
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT_DIR = "/data/BALL_processed/NC_revision_1st"
PURITY_PATH = os.path.join(OUT_DIR, "panel_87_tumor_purity.tsv")
CNV_PYCLONE_PATH = os.path.join(OUT_DIR, "panel_cnv_conservative_for_pyclone.tsv")
IN_TSV = os.path.join(OUT_DIR, "pyclone_vi_input_all_patients.tsv")
HYPER_TSV = os.path.join(OUT_DIR, "panel_87_cooccurrence_and_gain_burden.tsv")

RUN_DIR = os.path.join(OUT_DIR, "pyclone_vi_per_patient_runs")
PYCLONE_BIN = "/home/dyu/miniconda3/envs/pyclone_vi_env/bin/pyclone-vi"

CLONAL_CCF_CUTOFF = 0.85


def extract_elbo_from_h5_or_stdout(h5_path: str, stdout_text: str) -> float:
    """Extract converged final ELBO from PyClone-VI HDF5 stats group or CLI stdout."""
    try:
        with h5py.File(h5_path, "r") as hf:
            if "stats" in hf and "elbo" in hf["stats"]:
                arr = np.array(hf["stats"]["elbo"][()])
                if arr.ndim == 0:
                    return float(arr)
                return float(np.nanmax(arr))
    except Exception:
        pass

    m = re.search(r"Final ELBO:\s*([-+0-9.eE]+)", stdout_text)
    if m:
        return float(m.group(1))
    return np.nan


def write_styled_sheet(ws, banner_text: str, df: pd.DataFrame):
    """Apply unified Supplementary Data Excel styling."""
    title_fill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    header_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    zebra_fill = PatternFill(start_color="F9FAFC", end_color="F9FAFC", fill_type="solid")
    thin_side = Side(style="thin", color="D3D3D3")
    cell_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)

    ncols = max(1, len(df.columns))
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    t_cell = ws.cell(row=1, column=1, value=banner_text)
    t_cell.font = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
    t_cell.fill = title_fill
    t_cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 26

    for c_idx, col_name in enumerate(df.columns, start=1):
        h_cell = ws.cell(row=2, column=c_idx, value=col_name)
        h_cell.font = Font(name="Calibri", size=10, bold=True, color="1B365D")
        h_cell.fill = header_fill
        h_cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        h_cell.border = cell_border
    ws.row_dimensions[2].height = 22

    for r_idx, row in enumerate(df.itertuples(index=False), start=3):
        is_zebra = (r_idx % 2 == 0)
        for c_idx, val in enumerate(row, start=1):
            cell = ws.cell(row=r_idx, column=c_idx, value=val)
            cell.font = Font(name="Calibri", size=10, color="000000")
            cell.border = cell_border
            if is_zebra:
                cell.fill = zebra_fill

            if isinstance(val, float) and not np.isnan(val):
                cell.number_format = "0.0000" if abs(val) < 1 else "#,##0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(val, (int, np.integer)):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center")

    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df) + 2}"

    for c_idx, col_name in enumerate(df.columns, start=1):
        max_len = len(str(col_name))
        for r_idx in range(3, min(len(df) + 3, 250)):
            val_str = str(ws.cell(row=r_idx, column=c_idx).value or "")
            if len(val_str) < 60:
                max_len = max(max_len, len(val_str))
        ws.column_dimensions[get_column_letter(c_idx)].width = min(max_len + 4, 44)


def main():
    os.makedirs(RUN_DIR, exist_ok=True)

    purity_df = pd.read_csv(PURITY_PATH, sep="\t")
    cnv_df = pd.read_csv(CNV_PYCLONE_PATH, sep="\t")
    in_df = pd.read_csv(IN_TSV, sep="\t")
    hyper_df = pd.read_csv(HYPER_TSV, sep="\t")

    all_87_samples = sorted(purity_df["Sample_ID"].astype(str).unique())
    mut_samples = sorted(in_df["sample_id"].astype(str).unique())
    print(f"[1/4] Running independent per-patient PyClone-VI clustering across {len(mut_samples)} mutated patients...")

    qc_rows = []
    mut_out_list = []

    for sid in mut_samples:
        sub = in_df[in_df["sample_id"] == sid].copy()
        pt_in = os.path.join(RUN_DIR, f"{sid}_input.tsv")
        pt_h5 = os.path.join(RUN_DIR, f"{sid}.h5")
        pt_out = os.path.join(RUN_DIR, f"{sid}_results.tsv")

        sub.to_csv(pt_in, sep="\t", index=False)
        n_mut = len(sub)
        max_clusters = max(5, n_mut * 2)

        cmd_fit = [
            PYCLONE_BIN, "fit",
            "-i", pt_in,
            "-o", pt_h5,
            "-c", str(max_clusters),
            "-d", "beta-binomial",
            "-r", "20",
            "--seed", "42"
        ]
        proc = subprocess.run(cmd_fit, capture_output=True, text=True, check=True)
        elbo_val = extract_elbo_from_h5_or_stdout(pt_h5, proc.stdout)

        cmd_write = [
            PYCLONE_BIN, "write-results-file",
            "-i", pt_h5,
            "-o", pt_out
        ]
        subprocess.run(cmd_write, capture_output=True, text=True, check=True)

        res_df = pd.read_csv(pt_out, sep="\t")
        merged_pt = pd.merge(
            sub[["mutation_id", "sample_id", "gene", "chromosome", "position", "ref_counts", "alt_counts", "vaf", "major_cn", "minor_cn", "normal_cn", "tumour_content"]],
            res_df[["mutation_id", "cluster_id", "cellular_prevalence", "cellular_prevalence_std", "cluster_assignment_prob"]],
            on="mutation_id",
            how="inner"
        )

        # Assign operational clonal status consistently at the cluster level (cluster mean CCF >= 0.85)
        cluster_ccfs = merged_pt.groupby("cluster_id")["cellular_prevalence"].mean()
        merged_pt["Cluster_Mean_CCF"] = merged_pt["cluster_id"].map(cluster_ccfs).round(4)
        merged_pt["Operational_Clonal_Status"] = np.where(
            merged_pt["Cluster_Mean_CCF"] >= CLONAL_CCF_CUTOFF,
            "Clonal (Cluster Mean CCF >= 0.85)",
            "Subclonal (Cluster Mean CCF < 0.85)"
        )
        mut_out_list.append(merged_pt)

        n_clusters = int(merged_pt["cluster_id"].nunique())
        cluster_sizes = merged_pt.groupby("cluster_id").size()

        qc_rows.append({
            "Sample_ID": sid,
            "Estimated_Tumor_Purity": float(sub["tumour_content"].iloc[0]),
            "Mutations_Count": n_mut,
            "Inferred_Clusters": n_clusters,
            "Informative_For_MultiVariant_Clustering": "Yes (n >= 2)" if n_mut >= 2 else "Single_Variant_Anchor (n = 1)",
            "Converged_ELBO": round(elbo_val, 4) if not np.isnan(elbo_val) else np.nan,
            "Mean_Assignment_Prob": round(float(merged_pt["cluster_assignment_prob"].mean()), 4),
            "Largest_Cluster_Size": int(cluster_sizes.max()),
            "Dominant_Cluster_Mean_CCF": round(float(cluster_ccfs.max()), 4),
            "Lowest_Cluster_Mean_CCF": round(float(cluster_ccfs.min()), 4),
        })

    pyclone_qc_df = pd.DataFrame(qc_rows)
    pyclone_out_df = pd.concat(mut_out_list, ignore_index=True)

    print(f"[2/4] Completed PyClone-VI inference for {len(mut_samples)} patients ({len(pyclone_out_df)} mutations).")

    # =========================================================================
    # Build 87-Patient Subclone Summary (Sheet 6)
    # =========================================================================
    print("[3/4] Building 87-patient integrated clonal architecture summary...")
    purity_lookup = purity_df.set_index("Sample_ID").to_dict(orient="index")
    hyper_lookup = hyper_df.set_index("Sample_ID").to_dict(orient="index")
    out_by_pt = {sid: df for sid, df in pyclone_out_df.groupby("sample_id")}

    summary_rows = []
    for sid in all_87_samples:
        p_info = purity_lookup.get(sid, {})
        h_info = hyper_lookup.get(sid, {})
        gain_b = int(h_info.get("Panel_Covered_Chrom_Gain_Burden", 0))
        loss_b = int(h_info.get("Panel_Covered_Chrom_Loss_Burden", 0))
        has_cnv = (gain_b + loss_b) > 0
        chr21_cls = str(h_info.get("Chr21_Signature_Class", "Unknown"))

        if sid not in out_by_pt:
            arch_group = "No_SNV_Detected"
            integ_cls = "No_SNV_CNV_Positive" if has_cnv else "Genomically_Silent_No_SNV_No_CNV"
            summary_rows.append({
                "Sample_ID": sid,
                "Estimated_Tumor_Purity": float(p_info.get("Estimated_Tumor_Purity", np.nan)),
                "Purity_Method": str(p_info.get("Purity_Estimation_Method", "")),
                "Somatic_SNV_Count": 0,
                "Inferred_SNV_Clusters": 0,
                "Clonal_Clusters_CCF_ge_085": 0,
                "Subclonal_Clusters_CCF_lt_085": 0,
                "Clonal_Architecture_Group": arch_group,
                "Integrated_Genomic_Clonal_Class": integ_cls,
                "Max_CCF": np.nan,
                "Min_CCF": np.nan,
                "Clonal_Genes": "None",
                "Subclonal_Genes": "None",
                "Chr21_Signature_Class": chr21_cls,
                "CNV_Gain_Burden": gain_b,
                "CNV_Loss_Burden": loss_b,
            })
        else:
            sdf = out_by_pt[sid]
            n_snv = len(sdf)
            n_clust = int(sdf["cluster_id"].nunique())
            clust_means = sdf.groupby("cluster_id")["cellular_prevalence"].mean()
            n_clonal_c = int((clust_means >= CLONAL_CCF_CUTOFF).sum())
            n_subclonal_c = int((clust_means < CLONAL_CCF_CUTOFF).sum())

            # Require at least one subclonal cluster (mean CCF < 0.85) to define Subclonal_Expansion
            if n_subclonal_c > 0:
                arch_group = "Subclonal_Expansion"
            else:
                arch_group = "Single_Clone"

            integ_cls = arch_group

            clonal_genes = sorted(sdf.loc[sdf["Cluster_Mean_CCF"] >= CLONAL_CCF_CUTOFF, "gene"].astype(str).unique().tolist())
            subclonal_genes = sorted(sdf.loc[sdf["Cluster_Mean_CCF"] < CLONAL_CCF_CUTOFF, "gene"].astype(str).unique().tolist())

            summary_rows.append({
                "Sample_ID": sid,
                "Estimated_Tumor_Purity": float(p_info.get("Estimated_Tumor_Purity", np.nan)),
                "Purity_Method": str(p_info.get("Purity_Estimation_Method", "")),
                "Somatic_SNV_Count": n_snv,
                "Inferred_SNV_Clusters": n_clust,
                "Clonal_Clusters_CCF_ge_085": n_clonal_c,
                "Subclonal_Clusters_CCF_lt_085": n_subclonal_c,
                "Clonal_Architecture_Group": arch_group,
                "Integrated_Genomic_Clonal_Class": integ_cls,
                "Max_CCF": round(float(sdf["cellular_prevalence"].max()), 4),
                "Min_CCF": round(float(sdf["cellular_prevalence"].min()), 4),
                "Clonal_Genes": ",".join(clonal_genes) if clonal_genes else "None",
                "Subclonal_Genes": ",".join(subclonal_genes) if subclonal_genes else "None",
                "Chr21_Signature_Class": chr21_cls,
                "CNV_Gain_Burden": gain_b,
                "CNV_Loss_Burden": loss_b,
            })

    subclone_summary_df = pd.DataFrame(summary_rows)

    mut_out_tsv = os.path.join(OUT_DIR, "panel_87_pyclone_mutations_output.tsv")
    sum_out_tsv = os.path.join(OUT_DIR, "panel_87_pyclone_subclone_summary.tsv")
    pyclone_out_df.to_csv(mut_out_tsv, sep="\t", index=False)
    subclone_summary_df.to_csv(sum_out_tsv, sep="\t", index=False)

    print("[4/4] Exporting 6-sheet PyClone Supplementary Workbook...")
    out_xlsx = os.path.join(OUT_DIR, "Supplementary_Data_PyClone_Clonal_Evolution_Panel87.xlsx")
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    sheets_spec = [
        ("Tumor_Purity",
         "Supplementary Table S2A: Data-Driven Tumor Purity Estimation in Panel_87 Discovery Cohort (n=87)",
         purity_df),
        ("Conservative_CN_Assignment",
         "Supplementary Table S2B: Gap-Free Conservative Allelic Copy Number Segments (0/0, 1/0, 1/1, 2/1) for PyClone-VI",
         cnv_df),
        ("PyClone_Input",
         f"Supplementary Table S2C: High-Confidence Somatic Variant Input Table for Per-Patient PyClone-VI Clustering ({len(in_df)} Variants)",
         in_df),
        ("PyClone_QC",
         "Supplementary Table S2D: Per-Patient PyClone-VI Model Convergence & Clustering Quality Control (n=66 Mutated Patients)",
         pyclone_qc_df),
        ("PyClone_Output",
         f"Supplementary Table S2E: Posterior Cancer Cell Fraction (CCF) & Operational Clonal Status per Mutation ({len(pyclone_out_df)} Variants)",
         pyclone_out_df),
        ("Subclone_Summary",
         "Supplementary Table S2F: Patient-Level Clonal Architecture & Subclonal Expansion Summary Across Panel_87 (n=87)",
         subclone_summary_df),
    ]

    for s_name, banner, sdf in sheets_spec:
        ws = wb.create_sheet(title=s_name)
        write_styled_sheet(ws, banner, sdf)

    wb.save(out_xlsx)

    print("\n=== Full-Cohort PyClone-VI Clonal Architecture Summary (Panel_87) ===")
    print("  Primary Clonal Architecture Groups (n=87):")
    for grp, cnt in subclone_summary_df["Clonal_Architecture_Group"].value_counts().items():
        print(f"    {grp}: {cnt}/87 ({100.0*cnt/87:.1f}%)")
    print("\n  Integrated Genomic Clonal Classes (SNV + CNV, n=87):")
    for grp, cnt in subclone_summary_df["Integrated_Genomic_Clonal_Class"].value_counts().items():
        print(f"    {grp}: {cnt}/87 ({100.0*cnt/87:.1f}%)")
    print(f"\n  Mutation-Level Operational Clonal Distribution ({len(pyclone_out_df)} Variants, Cluster Mean CCF >= 0.85):")
    for st, cnt in pyclone_out_df["Operational_Clonal_Status"].value_counts().items():
        print(f"    {st}: {cnt}/{len(pyclone_out_df)} ({100.0*cnt/len(pyclone_out_df):.1f}%)")
    print(f"\n  Mean Posterior Cluster Assignment Probability: {pyclone_out_df['cluster_assignment_prob'].mean():.4f}")
    print(f"\nSaved Final Outputs:")
    print(f"  1. 6-Sheet Supplementary Workbook: {out_xlsx}")
    print(f"  2. Mutation-Level CCF Table: {mut_out_tsv}")
    print(f"  3. Patient-Level Clonal Summary: {sum_out_tsv}")


if __name__ == "__main__":
    main()
