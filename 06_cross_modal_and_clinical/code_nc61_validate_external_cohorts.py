#!/usr/bin/env python3
"""
Step 47 (code_nc61 - Revised): Full-Spectrum External Validation Scan (No Plotting)
- Comprehensively scans and validates all upstream biological mechanisms (Figs 2-5) and downstream
  two-stage clinical translation rules (Fig 6) across two independent pediatric B-ALL cohorts:
  1) Cohort 1: NOPHO ALL2008 Consecutive Pediatric B-ALL Cohort (Leukemia 2025, n=363)
     - Full sweep across Fig 2/3 biology (Co-gain architecture, Gain dosage -> subclonal VAF & RTK-RAS),
       Stage 1 response (Mid-induction & EOI MRD+), and Stage 2 residual relapse in EOI MRD- (n=109).
  2) Cohort 2: Brady et al., Pan-Pediatric ALL Genomic Atlas (Nature Genetics 2022, n=2,288 B-ALL)
     - Patient-level integration of clinical risk/subtypes (SuppTable1), SNV/Indel RTK-RAS enrichment (SuppTable3),
       and CCF-based clonal diversification (SuppTable16), plus full extraction of gene/chromosome-level
       5-yr EFS, OS, EOI MRD, and MRD-adjusted multivariable Cox statistics (SuppTables 17-21).
- Prints all statistical test tables directly to stdout and exports formatted multi-sheet Excel to:
  /data/BALL_processed/NC_revision_1st/external_validation/External_Validation_Summary_nc61.xlsx
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
EXT_ROOT = os.path.join(BASE_DIR, "external_validation")
NOPHO_XLSX = os.path.join(EXT_ROOT, "01_NOPHO_ALL2008_Leukemia2025", "NOPHO_ALL2008_Leukemia2025_MOESM2_SuppTables.xlsx")
BRADY_XLSX = os.path.join(EXT_ROOT, "02_Brady_PanALL_NatGenet2022", "Brady_NatGenet2022_MOESM4_SuppTables.xlsx")
OUT_XLSX = os.path.join(EXT_ROOT, "External_Validation_Summary_nc61.xlsx")

XL_NAVY_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
XL_HEADER_FILL = PatternFill(start_color="334E68", end_color="334E68", fill_type="solid")
XL_ZEBRA_FILL = PatternFill(start_color="F8FAFC", end_color="F8FAFC", fill_type="solid")
XL_WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
XL_TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
XL_HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BODY_FONT = Font(name="Calibri", size=10, bold=False, color="102A43")
XL_THIN_GRAY = Side(border_style="thin", color="CBD5E1")
XL_MED_NAVY = Side(border_style="medium", color="1B365D")
XL_GRID_BORDER = Border(left=XL_THIN_GRAY, right=XL_THIN_GRAY, top=XL_THIN_GRAY, bottom=XL_THIN_GRAY)
XL_HEAD_BORDER = Border(left=XL_THIN_GRAY, right=XL_THIN_GRAY, top=XL_MED_NAVY, bottom=XL_MED_NAVY)


def write_sheet(wb, sheet_name, title_text, df_in):
    ws = wb.create_sheet(title=sheet_name[:31])
    if df_in is None or df_in.empty:
        ws.cell(row=1, column=1, value=title_text)
        return
    ncols = len(df_in.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(row=1, column=1, value=title_text)
    c1.font = XL_TITLE_FONT
    c1.fill = XL_NAVY_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 25

    ws.row_dimensions[2].height = 22
    for ci, cname in enumerate(df_in.columns, start=1):
        cell = ws.cell(row=2, column=ci, value=str(cname))
        cell.font = XL_HEADER_FONT
        cell.fill = XL_HEADER_FILL
        cell.border = XL_HEAD_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    for ri, row in enumerate(df_in.itertuples(index=False), start=3):
        ws.row_dimensions[ri].height = 19
        rfill = XL_ZEBRA_FILL if ri % 2 == 0 else XL_WHITE_FILL
        for ci, val in enumerate(row, start=1):
            cv = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(row=ri, column=ci, value=cv)
            cell.font = XL_BODY_FONT
            cell.fill = rfill
            cell.border = XL_GRID_BORDER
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
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 46)


def fisher_eval(df_sub, group_col, event_col):
    sub = df_sub[[group_col, event_col]].dropna()
    g1 = sub[sub[group_col] == 1]
    g0 = sub[sub[group_col] == 0]
    n1, n0 = len(g1), len(g0)
    e1, e0 = int(g1[event_col].sum()), int(g0[event_col].sum())
    if n1 == 0 or n0 == 0:
        return n1, e1, n0, e0, np.nan, 1.0
    _, p_val = stats.fisher_exact([[e1, n1 - e1], [e0, n0 - e0]])
    or_val = (e1 * (n0 - e0)) / max((n1 - e1) * e0, 1e-6) if (e0 > 0 and (n1 - e1) > 0) else np.inf
    return n1, e1, n0, e0, or_val, float(p_val)


# =============================================================================
# PART 1: NOPHO ALL2008 (Leukemia 2025, n=363) FULL SCAN
# =============================================================================
def scan_nopho_all2008():
    clin = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable1_response_groups", skiprows=5)
    clin["Patient_ID"] = clin["Patient ID"].astype(str).str.strip()
    clin = clin[clin["Patient_ID"].notna() & (clin["Patient_ID"] != "nan")].copy()

    sub = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable_2_fusion_clas", skiprows=4)
    sub["Patient_ID"] = sub["Patient ID"].astype(str).str.strip()
    sub = sub.drop_duplicates("Patient_ID")

    # Multi-platform CNV calls (WGS + Array + Panel)
    cnv_wgs = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable5_CNV_WGS", skiprows=3)[["Patient ID", "Chromosome", "Variant type", "Genes affected"]].dropna(subset=["Patient ID"])
    cnv_arr = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable6_CNV_array", skiprows=3)[["Patient ID", "Chromosome", "Variant type", "Genes affected"]].dropna(subset=["Patient ID"])
    cnv_pan = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable7_panel_CNV", skiprows=4).iloc[:, :6]
    cnv_pan.columns = ["Patient ID", "Chromosome", "Start", "End", "Variant type", "Genes affected"]
    cnv_pan = cnv_pan[["Patient ID", "Chromosome", "Variant type", "Genes affected"]].dropna(subset=["Patient ID"])

    cnv_all = pd.concat([cnv_wgs, cnv_arr, cnv_pan], ignore_index=True)
    cnv_all["Patient_ID"] = cnv_all["Patient ID"].astype(str).str.strip()
    cnv_all["Chr_Clean"] = cnv_all["Chromosome"].astype(str).str.replace("chr", "", case=False).str.strip()
    cnv_all["Is_Gain"] = cnv_all["Variant type"].astype(str).str.upper().str.contains("GAIN|AMP|DUP")
    cnv_all["Genes_Str"] = cnv_all["Genes affected"].fillna("").astype(str)

    gains = cnv_all[cnv_all["Is_Gain"]].copy()
    gain_chrs_by_pt = gains.groupby("Patient_ID")["Chr_Clean"].apply(set).to_dict()
    rad21_gain_ids = set(gains[gains["Genes_Str"].str.contains(r"\bRAD21\b", regex=True)]["Patient_ID"])
    cnv_eval_ids = set(cnv_all["Patient_ID"].unique())

    # SNV/InDel calls (WGS + Panel)
    snv_wgs = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable3_SNV_InDel", skiprows=3)
    snv_pan = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable17_SNV_InDel_panelseq", skiprows=3)
    snv_all = pd.concat([snv_wgs, snv_pan], ignore_index=True)
    snv_all["Patient_ID"] = snv_all["Patient ID"].astype(str).str.strip()
    vaf_col = [c for c in snv_all.columns if "Allele fraction" in c][0]
    snv_all["VAF"] = pd.to_numeric(snv_all[vaf_col], errors="coerce")
    snv_all["Gene_Clean"] = snv_all["Mutated gene(s)"].fillna("").astype(str).str.strip()

    rtk_genes = {"NRAS", "KRAS", "FLT3", "PTPN11"}
    snv_stats = []
    for pid, grp in snv_all.groupby("Patient_ID"):
        vafs = grp["VAF"].dropna().values
        snv_stats.append({
            "Patient_ID": pid,
            "SNV_Count": int(len(grp)),
            "Subclonal_Mut_Count": int(np.sum(vafs < 0.35)) if len(vafs) > 0 else 0,
            "Has_Subclonal_VAF": int(np.any(vafs < 0.35)) if len(vafs) > 0 else 0,
            "Parallel_Subclonal_ge2": int(np.sum(vafs < 0.35) >= 2) if len(vafs) > 0 else 0,
            "Has_RTK_RAS_Mut": int(grp["Gene_Clean"].isin(rtk_genes).any()),
        })
    snv_df = pd.DataFrame(snv_stats)

    df = pd.merge(clin, sub[["Patient_ID", "Diagnosis subtype", "Karyotype", "ALLIUM GEX subtype"]], on="Patient_ID", how="left")
    df = pd.merge(df, snv_df, on="Patient_ID", how="left")
    for c in ["SNV_Count", "Subclonal_Mut_Count", "Has_Subclonal_VAF", "Parallel_Subclonal_ge2", "Has_RTK_RAS_Mut"]:
        df[c] = df[c].fillna(0).astype(int)

    df["Has_CNV"] = df["Patient_ID"].isin(cnv_eval_ids).astype(int)
    for c in ["21", "14", "6", "10", "17", "18", "8"]:
        df[f"Chr{c}_Gain"] = df["Patient_ID"].apply(lambda pid: int(c in gain_chrs_by_pt.get(pid, set())))
    df["RAD21_Gene_Gain"] = df["Patient_ID"].apply(lambda pid: int((pid in rad21_gain_ids) or ("8" in gain_chrs_by_pt.get(pid, set()))))
    df["Unique_Chr_Gained"] = df["Patient_ID"].apply(lambda pid: len([c for c in gain_chrs_by_pt.get(pid, set()) if c.isdigit()]))
    df["CoGain_21_14_6"] = ((df["Chr21_Gain"] == 1) & ((df["Chr14_Gain"] == 1) | (df["Chr6_Gain"] == 1))).astype(int)
    df["No_CoGain_21_14_6"] = (df["CoGain_21_14_6"] == 0).astype(int)
    df["Gain_ge2"] = (df["Unique_Chr_Gained"] >= 2).astype(int)
    df["Gain_ge3"] = (df["Unique_Chr_Gained"] >= 3).astype(int)

    mid_str = df["Mid-induction response"].fillna("").astype(str).str.strip().str.lower()
    df["Mid_MRD_Pos"] = np.where(mid_str == "slow", 1.0, np.where(mid_str == "fast", 0.0, np.nan))
    eoi_str = df["EOI response"].fillna("").astype(str).str.strip().str.lower()
    df["EOI_MRD_Pos"] = np.where(eoi_str.isin(["intermediate", "slow"]), 1.0, np.where(eoi_str == "fast", 0.0, np.nan))
    df["Relapsed_Event"] = (df["Relapsed"].fillna("").astype(str).str.strip().str.lower() == "yes").astype(int)

    sub_str = df["Diagnosis subtype"].fillna("Other").astype(str).str.strip()
    fav_mask = sub_str.str.contains("ETV6::RUNX1|High hyperdiploid|HeH", case=False, regex=True)
    df["Non_Fav_Subtype"] = (~fav_mask).astype(int)
    df["Is_DUX4"] = sub_str.str.contains("DUX4", case=False).astype(int)
    df["Comp_NonFav_and_GainOrChr8"] = ((df["Non_Fav_Subtype"] == 1) & ((df["Unique_Chr_Gained"] >= 2) | (df["Chr8_Gain"] == 1))).astype(int)
    df["Comp_NonFav_and_Chr8"] = ((df["Non_Fav_Subtype"] == 1) & (df["Chr8_Gain"] == 1)).astype(int)

    clean_tsv = os.path.join(EXT_ROOT, "01_NOPHO_ALL2008_Leukemia2025", "NOPHO_ALL2008_Cleaned_Patient_Matrix.tsv")
    df.to_csv(clean_tsv, sep="\t", index=False)

    n_cnv = df[df["Has_CNV"] == 1].copy()
    n_eoi_neg = n_cnv[n_cnv["EOI_MRD_Pos"] == 0.0].copy()

    tests = [
        # Upstream Biology (Figs 2-3)
        ("Fig 2/3 Biology", "Chr21_Gain -> Co-occurrence with Chr14 or Chr6 Gain", n_cnv, "Chr21_Gain", "Chr14_Gain"),
        ("Fig 3 Biology", "Gain>=2 -> Subclonal Diversification (VAF < 0.35)", n_cnv, "Gain_ge2", "Has_Subclonal_VAF"),
        ("Fig 3 Biology", "Gain>=3 -> Parallel Subclones (>=2 Subclonal Mut)", n_cnv, "Gain_ge3", "Parallel_Subclonal_ge2"),
        ("Fig 3 Biology", "Gain>=2 -> RTK-RAS Pathway Co-Mutation", n_cnv, "Gain_ge2", "Has_RTK_RAS_Mut"),
        # Stage 1 Response (Mid-induction & EOI MRD+)
        ("Stage 1 Response", "Absence of Chr21-14-6 Co-Gain -> Mid-Induction MRD+ (Slow)", n_cnv, "No_CoGain_21_14_6", "Mid_MRD_Pos"),
        ("Stage 1 Response", "Absence of Chr21-14-6 Co-Gain -> EOI MRD+ (Interm/Slow)", n_cnv, "No_CoGain_21_14_6", "EOI_MRD_Pos"),
        ("Stage 1 Response", "SNV-Silent (0 SNVs) -> EOI MRD+ (Interm/Slow)", n_cnv, "Has_Subclonal_VAF", "EOI_MRD_Pos"),
        # Stage 2 Residual Relapse in EOI MRD- (Fast Responders, n=109)
        ("Stage 2 (EOI MRD-)", "Chr8 / RAD21 Gain -> Relapse in EOI MRD-", n_eoi_neg, "Chr8_Gain", "Relapsed_Event"),
        ("Stage 2 (EOI MRD-)", "Chr14 Gain -> Relapse in EOI MRD-", n_eoi_neg, "Chr14_Gain", "Relapsed_Event"),
        ("Stage 2 (EOI MRD-)", "Gain>=2 -> Relapse in EOI MRD-", n_eoi_neg, "Gain_ge2", "Relapsed_Event"),
        ("Stage 2 (EOI MRD-)", "Non-Favorable Subtype -> Relapse in EOI MRD-", n_eoi_neg, "Non_Fav_Subtype", "Relapsed_Event"),
        ("Stage 2 (EOI MRD-)", "Composite: Non-Fav & (Gain>=2 or Chr8) -> Relapse in EOI MRD-", n_eoi_neg, "Comp_NonFav_and_GainOrChr8", "Relapsed_Event"),
        ("Stage 2 (EOI MRD-)", "Composite: Non-Fav & Chr8 Gain -> Relapse in EOI MRD-", n_eoi_neg, "Comp_NonFav_and_Chr8", "Relapsed_Event"),
        # Overall Relapse in CNV cohort (n=348)
        ("All CNV Cohort", "Chr8 / RAD21 Gain -> Overall Relapse", n_cnv, "Chr8_Gain", "Relapsed_Event"),
        ("All CNV Cohort", "Composite: Non-Fav & (Gain>=2 or Chr8) -> Overall Relapse", n_cnv, "Comp_NonFav_and_GainOrChr8", "Relapsed_Event"),
    ]

    rows = []
    for layer, desc, sub_df, g_col, ev_col in tests:
        n1, e1, n0, e0, or_v, p_v = fisher_eval(sub_df, g_col, ev_col)
        tot_ev = e1 + e0
        sens = 100.0 * e1 / max(tot_ev, 1)
        npv = 100.0 * (n0 - e0) / max(n0, 1)
        rows.append({
            "Cohort": "NOPHO_ALL2008 (Leukemia 2025)",
            "Layer": layer,
            "Hypothesis_Tested": desc,
            "Eval_n": n1 + n0,
            "Pos_Rate": f"{e1}/{n1} ({100*e1/max(n1,1):.1f}%)",
            "Neg_Rate": f"{e0}/{n0} ({100*e0/max(n0,1):.1f}%)",
            "Sensitivity_Pct": round(sens, 1),
            "NPV_Pct": round(npv, 1),
            "Odds_Ratio": round(or_v, 2) if not np.isinf(or_v) else np.nan,
            "Fisher_P": round(p_v, 4),
        })
    return df, pd.DataFrame(rows)


# =============================================================================
# PART 2: BRADY ET AL. NATURE GENETICS 2022 (n=2,288 B-ALL) FULL SCAN
# =============================================================================
def scan_brady_ng2022():
    coh = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable1_cohort", skiprows=3)
    b_coh = coh[coh["Lineage"].astype(str).str.strip() == "B"].copy()
    b_coh["PatientID"] = b_coh["PatientID"].astype(str).str.strip()

    # 1. Patient-level SNV/Indel scan (SuppTable3_SnvIndel) for RTK-RAS in Hyperdiploid vs Non-HHD
    snv3 = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable3_SnvIndel", skiprows=3)
    snv3["PatientID"] = snv3["PatientID"].astype(str).str.strip()
    rtk_genes = {"NRAS", "KRAS", "FLT3", "PTPN11"}
    rtk_by_pt = snv3.groupby("PatientID")["Gene_VEP"].apply(lambda s: int(s.astype(str).isin(rtk_genes).any())).to_dict()
    mut_cnt_by_pt = snv3.groupby("PatientID").size().to_dict()

    b_seq = b_coh[(b_coh["WGS"].astype(str) == "Yes") | (b_coh["WES"].astype(str) == "Yes")].copy()
    b_seq["Is_HHD"] = b_seq["Primary_subtype"].astype(str).str.contains("Hyperdiploid", case=False).astype(int)
    b_seq["Has_RTK_RAS"] = b_seq["PatientID"].apply(lambda pid: rtk_by_pt.get(pid, 0))
    b_seq["Total_Coding_SNVs"] = b_seq["PatientID"].apply(lambda pid: mut_cnt_by_pt.get(pid, 0))

    # 2. Patient-level Clonality scan (SuppTable16_Clonality, diploid-region coding SNVs with exact CCF)
    clon = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable16_Clonality", skiprows=5)
    b_clon = clon[clon["Lineage"].astype(str).str.strip() == "B"].copy()
    b_clon["PatientID"] = b_clon["PatientID"].astype(str).str.strip()
    b_clon["CCF_num"] = pd.to_numeric(b_clon["CCF"], errors="coerce")
    b_clon = b_clon[b_clon["CCF_num"].notna()].copy()

    cl_rows = []
    for (pid, stype), grp in b_clon.groupby(["PatientID", "Subtype"]):
        ccfs = grp["CCF_num"].values
        cl_rows.append({
            "PatientID": pid,
            "Subtype": stype,
            "Is_HHD": int("hyperdiploid" in str(stype).lower()),
            "Diploid_SNVs": int(len(ccfs)),
            "Subclonal_CCF_lt085": int(np.sum(ccfs < 0.85)),
            "Subclonal_CCF_lt060": int(np.sum(ccfs < 0.60)),
            "Parallel_CCF_lt060_ge2": int(np.sum(ccfs < 0.60) >= 2),
            "Min_CCF": float(np.min(ccfs)),
            "Mean_CCF": float(np.mean(ccfs)),
        })
    pt_clon = pd.DataFrame(cl_rows)
    pt_clon["Has_Sub_085"] = (pt_clon["Subclonal_CCF_lt085"] >= 1).astype(int)
    pt_clon["Has_Sub_060"] = (pt_clon["Subclonal_CCF_lt060"] >= 1).astype(int)

    pt_tests = []
    for layer, desc, sub_df, g_col, ev_col in [
        ("Fig 3 Biology (SNV Table)", "Hyperdiploid -> RTK-RAS Pathway Co-Mutation (WGS/WES B-ALL)", b_seq, "Is_HHD", "Has_RTK_RAS"),
        ("Fig 3 Biology (Clonality)", "Hyperdiploid -> Subclonal Mutation (CCF < 0.85)", pt_clon, "Is_HHD", "Has_Sub_085"),
        ("Fig 3 Biology (Clonality)", "Hyperdiploid -> Deep Subclonal Mutation (CCF < 0.60)", pt_clon, "Is_HHD", "Has_Sub_060"),
        ("Fig 3 Biology (Clonality)", "Hyperdiploid -> Parallel Deep Subclones (>=2 with CCF < 0.60)", pt_clon, "Is_HHD", "Parallel_CCF_lt060_ge2"),
    ]:
        n1, e1, n0, e0, or_v, p_v = fisher_eval(sub_df, g_col, ev_col)
        pt_tests.append({
            "Cohort": "Brady et al. NG 2022",
            "Layer": layer,
            "Hypothesis_Tested": desc,
            "Eval_n": n1 + n0,
            "Pos_Rate": f"{e1}/{n1} ({100*e1/max(n1,1):.1f}%)",
            "Neg_Rate": f"{e0}/{n0} ({100*e0/max(n0,1):.1f}%)",
            "Odds_Ratio": round(or_v, 2) if not np.isinf(or_v) else np.nan,
            "Fisher_P": round(p_v, 6),
        })
    brady_pt_summary = pd.DataFrame(pt_tests)

    # 3. Extract official gene/chromosome EFS, OS, MRD, and Cox tables (SuppTables 17, 18, 19, 21)
    def parse_official_stat_sheet(sname, skip_n):
        raw = pd.read_excel(BRADY_XLSX, sheet_name=sname, skiprows=skip_n)
        # Drop empty columns
        raw = raw.dropna(axis=1, how="all")
        return raw

    os_tab = parse_official_stat_sheet("SuppTable17_OS_ByGenePathway", 3)
    efs_tab = parse_official_stat_sheet("SuppTable18_EFS_ByGenePathway", 3)
    mrd_tab = parse_official_stat_sheet("SuppTable19_MRD_ByGenePathway", 3)
    cox_tab = parse_official_stat_sheet("SuppTable21_EFS_Cox", 3)

    key_pattern = r"^(8_gain|10_gain|14_gain|17_gain|18_gain|21_gain|RAD21|DUX4|NRAS|KRAS|FLT3|PTPN11|IKZF1|ETV6)$"
    efs_hits = efs_tab[efs_tab.iloc[:, 1].fillna("").astype(str).str.match(key_pattern)].copy()
    os_hits = os_tab[os_tab.iloc[:, 1].fillna("").astype(str).str.match(key_pattern)].copy()
    mrd_hits = mrd_tab[mrd_tab.iloc[:, 1].fillna("").astype(str).str.match(key_pattern)].copy()
    cox_hits = cox_tab[cox_tab.iloc[:, 1].fillna("").astype(str).str.match(key_pattern)].copy()

    return b_coh, brady_pt_summary, efs_hits, os_hits, mrd_hits, cox_hits


def main():
    nopho_df, nopho_summary = scan_nopho_all2008()
    print("=========================================================================")
    print("1. NOPHO ALL2008 (Leukemia 2025, n=363) FULL VALIDATION SCAN")
    print("=========================================================================")
    print(nopho_summary.to_string(index=False))

    b_coh, brady_pt_summary, efs_hits, os_hits, mrd_hits, cox_hits = scan_brady_ng2022()
    print("\n=========================================================================")
    print("2A. BRADY ET AL. NATURE GENETICS 2022 — PATIENT-LEVEL CLONALITY & RTK-RAS")
    print("=========================================================================")
    print(brady_pt_summary.to_string(index=False))

    print("\n=========================================================================")
    print("2B. BRADY ET AL. NATURE GENETICS 2022 — OFFICIAL EFS BY GENE/CHR (All_B-ALL & Hyperdiploid)")
    print("=========================================================================")
    efs_sub = efs_hits[efs_hits.iloc[:, 0].astype(str).isin(["All_B-ALL", "Hyperdiploid", "ETV6-RUNX1", "B-other"])].copy()
    efs_sub.columns = ["Subtype", "Feature", "WT_n", "Alt_n", "WT_5yr_EFS", "Alt_5yr_EFS", "WT_10yr_EFS", "Alt_10yr_EFS", "LogRank_P", "Worse_Group"][:len(efs_sub.columns)]
    print(efs_sub.to_string(index=False))

    print("\n=========================================================================")
    print("2C. BRADY ET AL. NATURE GENETICS 2022 — OFFICIAL EOI MRD BY GENE/CHR (All_B-ALL & Hyperdiploid)")
    print("=========================================================================")
    mrd_sub = mrd_hits[mrd_hits.iloc[:, 0].astype(str).isin(["All_B-ALL", "Hyperdiploid", "ETV6-RUNX1", "B-other"])].copy()
    mrd_sub.columns = ["Subtype", "Feature", "Alt_MRD_Pos", "Alt_Total", "WT_MRD_Pos", "WT_Total", "Fisher_P", "Odds_Ratio"][:len(mrd_sub.columns)]
    print(mrd_sub.to_string(index=False))

    print("\n=========================================================================")
    print("2D. BRADY ET AL. NATURE GENETICS 2022 — MULTIVARIABLE EFS COX (MRD-ADJUSTED)")
    print("=========================================================================")
    print(cox_hits.to_string(index=False))

    # Export all scan tables to Excel
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "1_NOPHO_Validation_Scan", "NOPHO ALL2008 (Leukemia 2025) Full Hypothesis Scan (n=363)", nopho_summary)
    write_sheet(wb, "2_NOPHO_Cleaned_Patients", "NOPHO ALL2008 Cleaned Patient-Level Matrix (n=363)", nopho_df)
    write_sheet(wb, "3_Brady_Pt_Clonality_Scan", "Brady et al. NG 2022 Patient-Level Clonality & RTK-RAS Validation", brady_pt_summary)
    write_sheet(wb, "4_Brady_EFS_GeneChr", "Brady et al. NG 2022 Official EFS Statistics by Subtype & Gene/Chr", efs_sub)
    write_sheet(wb, "5_Brady_MRD_GeneChr", "Brady et al. NG 2022 Official EOI MRD Statistics by Subtype & Gene/Chr", mrd_sub)
    write_sheet(wb, "6_Brady_EFS_Cox", "Brady et al. NG 2022 Multivariable MRD-Adjusted Cox Regression", cox_hits)
    wb.save(OUT_XLSX)
    print(f"\nSaved Complete External Validation Scan Excel -> {OUT_XLSX}")


if __name__ == "__main__":
    main()
