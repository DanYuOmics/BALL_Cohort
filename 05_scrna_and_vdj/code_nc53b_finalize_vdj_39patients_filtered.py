#!/usr/bin/env python3
"""
Step 39b (code_nc53b): Finalize VDJ Supplementary Workbook (n=39 Enrolled Patients, CloneCount >= 2 Noise-Filtered)
Includes defensive column parsing, continuous BCR/TCR share reporting, operational >50% majority classification,
and explicit sample-size / exploratory caveats for overlapping subsets (n=21) and sparse survival endpoints.
"""

import os
import re
import glob
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

warnings.filterwarnings("ignore")

VDJ_RAW_DIR = "/data/BALL_processed/BALL_NBDI"
BASE_DIR = "/data/BALL_processed/NC_revision_1st"
SWEEP_DIR = os.path.join(BASE_DIR, "Patient_Level_Association_Sweep")

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
MASTER_52_TSV = os.path.join(SWEEP_DIR, "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv")
OUT_VDJ_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_VDJ_Repertoire_QC_and_Clonality.xlsx")
OUT_VDJ_TSV = os.path.join(BASE_DIR, "Patient_Level_VDJ_Repertoire_Metrics.tsv")

NAVY_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
HEADER_FILL = PatternFill(start_color="334E68", end_color="334E68", fill_type="solid")
ZEBRA_FILL = PatternFill(start_color="F8FAFC", end_color="F8FAFC", fill_type="solid")
WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
SIG_FILL = PatternFill(start_color="FEF3C7", end_color="FEF3C7", fill_type="solid")

TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
BODY_FONT = Font(name="Calibri", size=10, bold=False, color="102A43")
BOLD_FONT = Font(name="Calibri", size=10, bold=True, color="102A43")
THIN_GRAY = Side(border_style="thin", color="CBD5E1")
MED_NAVY = Side(border_style="medium", color="1B365D")
GRID_BORDER = Border(left=THIN_GRAY, right=THIN_GRAY, top=THIN_GRAY, bottom=THIN_GRAY)
HEAD_BORDER = Border(left=THIN_GRAY, right=THIN_GRAY, top=MED_NAVY, bottom=MED_NAVY)


def parse_alignment_report(report_path):
    res = {"Total_Reads": np.nan, "Aligned_Reads": np.nan, "Alignment_Pct": np.nan, "Fail_No_Hits": 0, "Fail_No_CDR3": 0, "Fail_Low_Score": 0}
    if not os.path.exists(report_path):
        return res
    with open(report_path, "r", encoding="utf-8", errors="ignore") as fh:
        txt = fh.read()
    m_tot = re.search(r"Total sequencing reads:\s*(\d+)", txt)
    if m_tot:
        res["Total_Reads"] = int(m_tot.group(1))
    m_aln = re.search(r"Successfully aligned reads:\s*(\d+)\s*\(([0-9.]+)%\)", txt)
    if m_aln:
        res["Aligned_Reads"] = int(m_aln.group(1))
        res["Alignment_Pct"] = float(m_aln.group(2))
    m_nh = re.search(r"Alignment failed:\s*no hits:\s*(\d+)", txt)
    if m_nh:
        res["Fail_No_Hits"] = int(m_nh.group(1))
    m_nc = re.search(r"Alignment failed:\s*no CDR3 parts:\s*(\d+)", txt)
    if m_nc:
        res["Fail_No_CDR3"] = int(m_nc.group(1))
    m_ls = re.search(r"Alignment failed:\s*low total score:\s*(\d+)", txt)
    if m_ls:
        res["Fail_Low_Score"] = int(m_ls.group(1))
    return res


def detect_chain(v_hit, j_hit, c_hit):
    combined = f"{v_hit} {j_hit} {c_hit}".upper()
    for ch in ["IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"]:
        if ch in combined:
            return ch
    return "UNKNOWN"


def compute_diversity_metrics(counts_arr, prefix):
    c = np.asarray(counts_arr, dtype=float)
    c = c[c > 0]
    n_clones = int(len(c))
    tot_reads = float(np.sum(c))
    if n_clones == 0 or tot_reads <= 0:
        return {
            f"{prefix}_Total_Clones": 0,
            f"{prefix}_Aligned_Clone_Reads": 0.0,
            f"{prefix}_Top1_Clone_Pct": np.nan,
            f"{prefix}_Top10_Clones_Pct": np.nan,
            f"{prefix}_Shannon_Entropy": np.nan,
            f"{prefix}_Simpson_Index": np.nan,
            f"{prefix}_Inverse_Simpson": np.nan,
            f"{prefix}_Pielou_Evenness": np.nan,
        }
    c_sorted = np.sort(c)[::-1]
    p = c_sorted / tot_reads
    top1_pct = float(100.0 * p[0])
    top10_pct = float(100.0 * np.sum(p[:10]))
    shannon = float(-np.sum(p * np.log(p)))
    simpson_d = float(np.sum(p ** 2))
    simpson_div = float(1.0 - simpson_d)
    inv_simpson = float(1.0 / simpson_d) if simpson_d > 0 else np.nan
    evenness = float(shannon / np.log(n_clones)) if n_clones > 1 else 0.0
    return {
        f"{prefix}_Total_Clones": n_clones,
        f"{prefix}_Aligned_Clone_Reads": round(tot_reads, 1),
        f"{prefix}_Top1_Clone_Pct": round(top1_pct, 4),
        f"{prefix}_Top10_Clones_Pct": round(top10_pct, 4),
        f"{prefix}_Shannon_Entropy": round(shannon, 4),
        f"{prefix}_Simpson_Index": round(simpson_div, 4),
        f"{prefix}_Inverse_Simpson": round(inv_simpson, 4),
        f"{prefix}_Pielou_Evenness": round(evenness, 4),
    }


def write_styled_sheet(wb, sheet_name, title_text, df_in, p_cols=None):
    ws = wb.create_sheet(title=sheet_name[:31])
    if df_in is None or df_in.empty:
        ws.cell(row=1, column=1, value=title_text)
        ws.cell(row=2, column=1, value="No records available.")
        return
    ncols = len(df_in.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(row=1, column=1, value=title_text)
    c1.font = TITLE_FONT
    c1.fill = NAVY_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 26

    ws.row_dimensions[2].height = 24
    for ci, cname in enumerate(df_in.columns, start=1):
        cell = ws.cell(row=2, column=ci, value=str(cname))
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.border = HEAD_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    for ri, row in enumerate(df_in.itertuples(index=False), start=3):
        ws.row_dimensions[ri].height = 20
        is_sig = False
        if p_cols:
            for pc in p_cols:
                if pc in df_in.columns:
                    pv = getattr(row, pc, np.nan)
                    if isinstance(pv, (int, float)) and np.isfinite(pv) and pv < 0.05:
                        is_sig = True
        rfill = SIG_FILL if is_sig else (ZEBRA_FILL if ri % 2 == 0 else WHITE_FILL)
        for ci, val in enumerate(row, start=1):
            cv = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(row=ri, column=ci, value=cv)
            cell.font = BOLD_FONT if is_sig else BODY_FONT
            cell.fill = rfill
            cell.border = GRID_BORDER
            if isinstance(cv, (int, np.integer)):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(cv, (float, np.floating)):
                cell.number_format = "0.00E+00" if (0 < abs(cv) < 0.0001) else "#,##0.0000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)

    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df_in) + 2}"
    for ci, cname in enumerate(df_in.columns, start=1):
        svals = [str(v) for v in df_in.iloc[:80, ci - 1].tolist()]
        mlen = max([len(str(cname))] + [len(s) for s in svals])
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 48)


def main():
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    enrolled_ids = set(clin["Patient_ID"])

    report_files = sorted(glob.glob(os.path.join(VDJ_RAW_DIR, "DDN*", "*_mixcr", "alignment_report.log")))
    lib_rows, all_clones_list = [], []

    for rpath in report_files:
        mixcr_dir = os.path.dirname(rpath)
        lib_id = os.path.basename(mixcr_dir).replace("_mixcr", "")
        m_ddn = re.search(r"(DDN\d+)", rpath)
        ddn_id = m_ddn.group(1) if m_ddn else lib_id
        in_cohort = int(ddn_id in enrolled_ids)

        qc = parse_alignment_report(rpath)
        clones_path = os.path.join(mixcr_dir, "clones.tsv")
        n_exported = 0
        if os.path.exists(clones_path) and os.path.getsize(clones_path) > 0:
            try:
                cdf = pd.read_csv(clones_path, sep="\t")
                n_exported = len(cdf)
                if n_exported > 0 and in_cohort == 1:
                    # Defensive column resolution against MiXCR version header shifts
                    count_cols = [c for c in cdf.columns if "clonecount" in c.lower() or "readcount" in c.lower()]
                    aa_cols = [c for c in cdf.columns if "aaseq" in c.lower() and "cdr3" in c.lower()]
                    v_cols = [c for c in cdf.columns if "allvhits" in c.lower() or "bestvhit" in c.lower()]
                    j_cols = [c for c in cdf.columns if "alljhits" in c.lower() or "bestjhit" in c.lower()]
                    c_cols = [c for c in cdf.columns if "allchits" in c.lower() or "bestchit" in c.lower()]

                    if len(count_cols) == 0 or len(aa_cols) == 0 or (len(v_cols) == 0 and len(j_cols) == 0 and len(c_cols) == 0):
                        print(f"  [Warn] Missing expected MiXCR columns in {clones_path}; skipping clone parse.")
                        continue

                    v_series = cdf[v_cols[0]].astype(str) if len(v_cols) > 0 else pd.Series([""] * n_exported)
                    j_series = cdf[j_cols[0]].astype(str) if len(j_cols) > 0 else pd.Series([""] * n_exported)
                    c_series = cdf[c_cols[0]].astype(str) if len(c_cols) > 0 else pd.Series([""] * n_exported)

                    chains = [detect_chain(v, j, c) for v, j, c in zip(v_series, j_series, c_series)]
                    aa_seqs = cdf[aa_cols[0]].astype(str)
                    is_prod = (~aa_seqs.str.contains(r"\*|_|nan|UNKNOWN", regex=True)).astype(int)
                    all_clones_list.append(pd.DataFrame({
                        "Patient_ID": ddn_id,
                        "Library_ID": lib_id,
                        "Chain": chains,
                        "CDR3_AA": aa_seqs,
                        "Is_Productive": is_prod,
                        "Clone_Count": pd.to_numeric(cdf[count_cols[0]], errors="coerce").fillna(0.0),
                    }))
            except Exception as e:
                print(f"  [Warn] Could not parse {clones_path}: {e}")

        lib_rows.append({
            "Patient_ID": ddn_id,
            "Enrolled_in_Main_Cohort": in_cohort,
            "Library_ID": lib_id,
            "Total_Reads": qc["Total_Reads"],
            "Aligned_Reads": qc["Aligned_Reads"],
            "Alignment_Pct": qc["Alignment_Pct"],
            "Low_Alignment_Flag_lt30": int(qc["Alignment_Pct"] < 30.0) if np.isfinite(qc["Alignment_Pct"]) else 1,
            "Exported_Raw_Clones": n_exported,
            "Fail_No_Hits": qc["Fail_No_Hits"],
            "Fail_No_CDR3": qc["Fail_No_CDR3"],
            "Fail_Low_Score": qc["Fail_Low_Score"],
        })

    lib_df = pd.DataFrame(lib_rows)
    clones_df = pd.concat(all_clones_list, ignore_index=True)

    # Filter strictly to enrolled n=39 cohort libraries
    lib_39 = lib_df[lib_df["Enrolled_in_Main_Cohort"] == 1].copy()
    low_aln_df = lib_39[lib_39["Low_Alignment_Flag_lt30"] == 1].copy()

    # Chain composition per enrolled library (CloneCount >= 2; continuous BCR/TCR shares reported without arbitrary cutoffs)
    chain_rows = []
    for (pid, lid), gdf in clones_df.groupby(["Patient_ID", "Library_ID"]):
        gdf_f = gdf[gdf["Clone_Count"] >= 2]
        tot_r = float(gdf_f["Clone_Count"].sum())
        row_c = {"Patient_ID": pid, "Library_ID": lid, "Filtered_Clone_Reads_ge2": round(tot_r, 1)}
        for ch in ["IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"]:
            ch_r = float(gdf_f.loc[gdf_f["Chain"] == ch, "Clone_Count"].sum())
            row_c[f"{ch}_Reads_Pct"] = round(100.0 * ch_r / tot_r, 2) if tot_r > 0 else 0.0
        bcr_r = round(sum(row_c[f"{ch}_Reads_Pct"] for ch in ["IGH", "IGK", "IGL"]), 2)
        tcr_r = round(sum(row_c[f"{ch}_Reads_Pct"] for ch in ["TRA", "TRB", "TRD", "TRG"]), 2)
        row_c["Total_BCR_Reads_Pct"] = bcr_r
        row_c["Total_TCR_Reads_Pct"] = tcr_r
        row_c["Operational_Majority_gt50Pct"] = (
            "Unassigned" if (bcr_r + tcr_r) == 0 else (
                "BCR_Majority_gt50Pct" if bcr_r > 50.0 else (
                    "TCR_Majority_gt50Pct" if tcr_r > 50.0 else "Balanced_50_50"
                )
            )
        )
        chain_rows.append(row_c)
    chain_df = pd.DataFrame(chain_rows)

    # Patient-level aggregation across n=39 enrolled patients (Productive CDR3 & Pooled Clone_Count >= 2)
    pat_rows = []
    for pid in sorted(lib_39["Patient_ID"].unique()):
        plib = lib_39[lib_39["Patient_ID"] == pid]
        tot_reads = float(plib["Total_Reads"].sum())
        aln_reads = float(plib["Aligned_Reads"].sum())
        p_dict = {
            "Patient_ID": pid,
            "N_Libraries": int(len(plib)),
            "Total_Sequencing_Reads": int(tot_reads),
            "Total_Aligned_Reads": int(aln_reads),
            "Pooled_Alignment_Pct": round(100.0 * aln_reads / tot_reads, 2) if tot_reads > 0 else np.nan,
        }
        pc = clones_df[clones_df["Patient_ID"] == pid].copy()
        pc_agg = pc.groupby(["Chain", "CDR3_AA", "Is_Productive"], as_index=False)["Clone_Count"].sum()
        pc_clean = pc_agg[pc_agg["Clone_Count"] >= 2].copy()

        bcr_all = pc_clean[pc_clean["Chain"].isin(["IGH", "IGK", "IGL"])]
        bcr_prod = bcr_all[bcr_all["Is_Productive"] == 1]
        igh_prod = bcr_prod[bcr_prod["Chain"] == "IGH"]

        tcr_all = pc_clean[pc_clean["Chain"].isin(["TRA", "TRB", "TRD", "TRG"])]
        tcr_prod = tcr_all[tcr_all["Is_Productive"] == 1]
        trb_prod = tcr_prod[tcr_prod["Chain"] == "TRB"]

        p_dict["BCR_Filtered_Clones_ge2"] = int(len(bcr_all))
        p_dict["BCR_Productive_Clones_ge2"] = int(len(bcr_prod))
        p_dict.update(compute_diversity_metrics(bcr_prod["Clone_Count"].values, "BCR_Prod"))
        p_dict.update(compute_diversity_metrics(igh_prod["Clone_Count"].values, "IGH_Prod"))

        p_dict["TCR_Filtered_Clones_ge2"] = int(len(tcr_all))
        p_dict["TCR_Productive_Clones_ge2"] = int(len(tcr_prod))
        p_dict.update(compute_diversity_metrics(tcr_prod["Clone_Count"].values, "TCR_Prod"))
        p_dict.update(compute_diversity_metrics(trb_prod["Clone_Count"].values, "TRB_Prod"))

        b_reads = float(bcr_prod["Clone_Count"].sum())
        t_reads = float(tcr_prod["Clone_Count"].sum())
        tot_bt = b_reads + t_reads
        b_pct = round(100.0 * b_reads / tot_bt, 2) if tot_bt > 0 else np.nan
        t_pct = round(100.0 * t_reads / tot_bt, 2) if tot_bt > 0 else np.nan
        p_dict["BCR_Share_of_Prod_VDJ_Pct"] = b_pct
        p_dict["TCR_Share_of_Prod_VDJ_Pct"] = t_pct
        p_dict["Operational_Majority_Class_gt50Pct"] = (
            "No_Productive_Clones" if tot_bt == 0 else (
                "BCR_Majority_gt50Pct" if b_pct > 50.0 else (
                    "TCR_Majority_gt50Pct" if t_pct > 50.0 else "Exact_50_50_Tie"
                )
            )
        )
        p_dict["Classification_Note"] = "Operational >50% majority split of pooled productive BCR vs TCR reads; continuous percentages provided in adjacent columns"
        pat_rows.append(p_dict)

    pat_vdj_df = pd.DataFrame(pat_rows)
    pat_vdj_df.to_csv(OUT_VDJ_TSV, sep="\t", index=False)

    s1_rows = [
        {"Metric": "Total MiXCR Libraries Scanned (All Folders)", "Value": int(len(lib_df)), "Notes": "Includes 1 non-enrolled sample (DDN24026856) excluded below"},
        {"Metric": "Enrolled Cohort Patients with VDJ Data", "Value": int(len(pat_vdj_df)), "Notes": "100% matched to Clinical_metadata (VDJ == Y, n=39)"},
        {"Metric": "Enrolled Cohort Libraries Processed", "Value": int(len(lib_39)), "Notes": "Across 39 enrolled B-ALL patients"},
        {"Metric": "Enrolled Libraries with Alignment Rate >= 30%", "Value": int((lib_39["Low_Alignment_Flag_lt30"] == 0).sum()), "Notes": "High-confidence VDJ alignment"},
        {"Metric": "Enrolled Libraries with Alignment Rate < 30%", "Value": int((lib_39["Low_Alignment_Flag_lt30"] == 1).sum()), "Notes": "Audited in Sheet 3 (3_LowAlignment_Audit)"},
        {"Metric": "Median Library Alignment Rate (%)", "Value": round(float(lib_39["Alignment_Pct"].median()), 2), "Notes": "Enrolled cohort libraries"},
        {"Metric": "Patients with Productive BCR Clones (CloneCount >= 2)", "Value": int((pat_vdj_df["BCR_Productive_Clones_ge2"] >= 1).sum()), "Notes": "Singleton sequencing noise removed"},
        {"Metric": "Patients with Productive TCR Clones (CloneCount >= 2)", "Value": int((pat_vdj_df["TCR_Productive_Clones_ge2"] >= 1).sum()), "Notes": "Singleton sequencing noise removed"},
    ]
    sheet1_df = pd.DataFrame(s1_rows)

    vdj_clin = pd.merge(pat_vdj_df, clin, on="Patient_ID", how="inner")
    vdj_s = vdj_clin["MRD_VDJ"].astype(str).str.strip()
    flw_s = vdj_clin["MRD_Flow"].astype(str).str.strip()
    pcr_s = vdj_clin["MRD_PCR_D46"].astype(str).str.strip()
    vdj_clin["MRD_VDJ_Pos"] = np.where(vdj_s == "Untested", np.nan, vdj_s.str.startswith("Positive").astype(float))
    vdj_clin["MRD_Flow_Pos"] = np.where(flw_s == "Untested", np.nan, flw_s.str.startswith("Positive").astype(float))
    vdj_clin["MRD_PCR_Pos"] = np.where(pcr_s.isin(["Untested", "nan", ""]), np.nan, (~pcr_s.str.lower().isin(["negative", "neg"])).astype(float))
    vdj_clin["Dual_MRD_Pos"] = np.where(
        vdj_clin["MRD_VDJ_Pos"].isna() & vdj_clin["MRD_Flow_Pos"].isna(), np.nan,
        ((vdj_clin["MRD_VDJ_Pos"].fillna(0) == 1) | (vdj_clin["MRD_Flow_Pos"].fillna(0) == 1)).astype(float)
    )
    vdj_clin["Composite_3Modality_MRD_Pos"] = np.where(
        vdj_clin["MRD_VDJ_Pos"].isna() & vdj_clin["MRD_Flow_Pos"].isna() & vdj_clin["MRD_PCR_Pos"].isna(), np.nan,
        ((vdj_clin["MRD_VDJ_Pos"].fillna(0) == 1) | (vdj_clin["MRD_Flow_Pos"].fillna(0) == 1) | (vdj_clin["MRD_PCR_Pos"].fillna(0) == 1)).astype(float)
    )
    vdj_clin["Blina_Flag"] = (vdj_clin["Blina_Used"] == "Yes").astype(float)
    vdj_clin["HSCT_Flag"] = (vdj_clin["HSCT"] == "Yes").astype(float)
    vdj_clin["Event"] = pd.to_numeric(vdj_clin["Event"], errors="coerce").fillna(0).astype(int)
    vdj_clin["Relapse_Event"] = (vdj_clin["Relapse_Status"] == "Relapsed").astype(int)

    vdj_metrics = [
        "BCR_Productive_Clones_ge2", "BCR_Prod_Top1_Clone_Pct", "BCR_Prod_Top10_Clones_Pct", "BCR_Prod_Shannon_Entropy",
        "IGH_Prod_Top1_Clone_Pct", "IGH_Prod_Shannon_Entropy",
        "TCR_Productive_Clones_ge2", "TCR_Prod_Top1_Clone_Pct", "TCR_Prod_Top10_Clones_Pct", "TCR_Prod_Shannon_Entropy",
        "TCR_Prod_Inverse_Simpson", "TCR_Prod_Pielou_Evenness", "TRB_Prod_Shannon_Entropy",
        "BCR_Share_of_Prod_VDJ_Pct", "TCR_Share_of_Prod_VDJ_Pct"
    ]

    # Sheet 8: VDJ vs scRNA (n=21 overlapping subset; explicitly flagged for limited overlap sample size)
    sc_corr_rows = []
    if os.path.exists(MASTER_52_TSV):
        sc_df = pd.read_csv(MASTER_52_TSV, sep="\t")
        sc_df["Patient_ID"] = sc_df["Patient_ID"].astype(str).str.strip()
        ov_sc = pd.merge(vdj_clin, sc_df, on="Patient_ID", how="inner")
        sc_targets = [c for c in [
            "All_B_Pct", "All_T_Pct", "All_NK_Pct", "All_T_to_B_Ratio",
            "B_inB_Pct_Pro_B_Blast", "B_inB_Pct_Pre_B_Blast", "B_inB_Pct_Mature_B", "B_PT_Median",
            "T_inT_Pct_Naive_T_cells", "T_inT_Pct_Naive___Central_Memory_T_cells",
            "T_inT_Pct_CD8__Effector_Exhausted_T_cells", "T_inT_Pct_Regulatory_T_cells__Treg_",
            "T_DiffScore_Mean", "NK_CytoScore_Mean"
        ] if c in ov_sc.columns]
        for vm in vdj_metrics:
            for st in sc_targets:
                sub = ov_sc[[vm, st]].dropna()
                if len(sub) >= 6 and sub[vm].nunique() >= 3 and sub[st].nunique() >= 3:
                    rho, pval = stats.spearmanr(sub[vm], sub[st])
                    if np.isfinite(pval):
                        sc_corr_rows.append({
                            "VDJ_Metric_Filtered_ge2": vm,
                            "scRNA_State_Metric": st,
                            "N_Overlap_Patients": int(len(sub)),
                            "Spearman_Rho": round(float(rho), 4),
                            "P_Value": round(float(pval), 4),
                            "Sample_Size_Caveat": "Evaluated in VDJ+scRNA overlapping subset (n=21/39); interpret as exploratory orthogonal support",
                        })
    sc_corr_df = pd.DataFrame(sc_corr_rows).sort_values("P_Value").reset_index(drop=True) if sc_corr_rows else pd.DataFrame()

    # Sheet 9: VDJ vs Day 46 MRD & Blina/HSCT (n=39)
    mrd_rows = []
    for ep in ["MRD_VDJ_Pos", "MRD_Flow_Pos", "Dual_MRD_Pos", "Composite_3Modality_MRD_Pos", "Blina_Flag", "HSCT_Flag"]:
        for vm in vdj_metrics:
            sub = vdj_clin[[ep, vm]].dropna()
            g1 = sub.loc[sub[ep] == 1, vm]
            g0 = sub.loc[sub[ep] == 0, vm]
            if len(g1) >= 2 and len(g0) >= 3:
                _, pval = stats.mannwhitneyu(g1, g0)
                mrd_rows.append({
                    "Endpoint": ep,
                    "VDJ_Metric_Filtered_ge2": vm,
                    "Pos_N": int(len(g1)),
                    "Pos_Median": round(float(g1.median()), 4),
                    "Neg_N": int(len(g0)),
                    "Neg_Median": round(float(g0.median()), 4),
                    "Median_Diff": round(float(g1.median() - g0.median()), 4),
                    "MannWhitney_P": round(float(pval), 4),
                })
    mrd_vdj_df = pd.DataFrame(mrd_rows).sort_values(["Endpoint", "MannWhitney_P"]).reset_index(drop=True) if mrd_rows else pd.DataFrame()

    # Sheet 10: Exploratory descriptive table
    out_rows = []
    for ep_col, ep_name in [("Relapse_Event", "Leukemic_Relapse"), ("Event", "EFS_Failure_Event")]:
        for vm in vdj_metrics:
            sub = vdj_clin[[ep_col, vm]].dropna()
            g1 = sub.loc[sub[ep_col] == 1, vm]
            g0 = sub.loc[sub[ep_col] == 0, vm]
            if len(g1) >= 1 and len(g0) >= 3:
                _, pval = stats.mannwhitneyu(g1, g0) if len(g1) >= 2 else (np.nan, np.nan)
                out_rows.append({
                    "Exploratory_Outcome": ep_name,
                    "VDJ_Metric_Filtered_ge2": vm,
                    "Event_Pos_N": int(len(g1)),
                    "Event_Pos_Median": round(float(g1.median()), 4),
                    "Event_Neg_N": int(len(g0)),
                    "Event_Neg_Median": round(float(g0.median()), 4),
                    "MannWhitney_P_Exploratory": round(float(pval), 4) if np.isfinite(pval) else np.nan,
                    "Statistical_Note": "EXPLORATORY ONLY: Diagnosis-only VDJ without relapse pair; sparse clinical events preclude prognostic modeling",
                })
    out_vdj_df = pd.DataFrame(out_rows)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    bcr_cols = ["Patient_ID", "N_Libraries", "Pooled_Alignment_Pct", "BCR_Filtered_Clones_ge2", "BCR_Productive_Clones_ge2"] + [c for c in pat_vdj_df.columns if c.startswith(("BCR_Prod_", "IGH_Prod_"))]
    tcr_cols = ["Patient_ID", "N_Libraries", "Pooled_Alignment_Pct", "TCR_Filtered_Clones_ge2", "TCR_Productive_Clones_ge2"] + [c for c in pat_vdj_df.columns if c.startswith(("TCR_Prod_", "TRB_Prod_"))]
    dom_cols = ["Patient_ID", "Pooled_Alignment_Pct", "BCR_Productive_Clones_ge2", "TCR_Productive_Clones_ge2", "BCR_Share_of_Prod_VDJ_Pct", "TCR_Share_of_Prod_VDJ_Pct", "Operational_Majority_Class_gt50Pct", "Classification_Note"]

    write_styled_sheet(wb, "1_VDJ_Cohort_Overview", "Sheet 1: VDJ Repertoire Sequencing Coverage & Enrolled Cohort QC Overview (n=39)", sheet1_df)
    write_styled_sheet(wb, "2_MiXCR_Library_QC", f"Sheet 2: Enrolled Library-Level MiXCR Alignment QC (n={len(lib_39)} libraries)", lib_39)
    write_styled_sheet(wb, "3_LowAlignment_Audit", f"Sheet 3: Investigation of Low-Alignment Libraries (<30% Aligned Reads, n={len(low_aln_df)})", low_aln_df)
    write_styled_sheet(wb, "4_Chain_Composition", "Sheet 4: Immune Receptor Chain Assignment (CloneCount >= 2; Continuous BCR/TCR Shares)", chain_df)
    write_styled_sheet(wb, "5_Patient_BCR_Clonality", "Sheet 5: Patient-Level BCR Repertoire Clonality (n=39, Productive CloneCount >= 2)", pat_vdj_df[bcr_cols])
    write_styled_sheet(wb, "6_Patient_TCR_Repertoire", "Sheet 6: Patient-Level TCR Repertoire Diversity (n=39, Productive CloneCount >= 2)", pat_vdj_df[tcr_cols])
    write_styled_sheet(wb, "7_Repertoire_Dominance", "Sheet 7: Patient-Level BCR vs TCR Relative Shares & Operational >50% Majority Profile (n=39)", pat_vdj_df[dom_cols])
    write_styled_sheet(wb, "8_VDJ_vs_scRNA_States", "Sheet 8: Orthogonal Correlation Between Filtered VDJ & scRNA States (n=21 overlap; Exploratory)", sc_corr_df, p_cols=["P_Value"])
    write_styled_sheet(wb, "9_VDJ_vs_Day46_MRD", "Sheet 9: Filtered VDJ Repertoire Metrics vs Day 46 MRD & Blina/HSCT (n=39)", mrd_vdj_df, p_cols=["MannWhitney_P"])
    write_styled_sheet(wb, "10_VDJ_Exploratory_Surv", "Sheet 10: EXPLORATORY ONLY — Descriptive Summary of VDJ Metrics by Clinical Outcome (n=39)", out_vdj_df, p_cols=["MannWhitney_P_Exploratory"])

    wb.save(OUT_VDJ_XLSX)
    print(f"\nSaved Final 10-Sheet VDJ Supplementary Workbook (n=39 enrolled) -> {OUT_VDJ_XLSX}")
    print("\n--- NOISE-FILTERED (CloneCount >= 2) PATIENT BCR/TCR MEDIANS ---")
    print(pat_vdj_df[["BCR_Productive_Clones_ge2", "BCR_Prod_Top1_Clone_Pct", "IGH_Prod_Top1_Clone_Pct", "TCR_Productive_Clones_ge2", "TCR_Prod_Shannon_Entropy"]].median().to_string())

    if not sc_corr_df.empty:
        print("\n--- TOP VDJ vs scRNA CORRELATIONS (n=21 OVERLAP; EXPLORATORY) ---")
        print(sc_corr_df.head(10).to_string(index=False))

    if not mrd_vdj_df.empty:
        print("\n--- TOP VDJ vs DAY 46 MRD & INTERVENTION (n=39) ---")
        print(mrd_vdj_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
