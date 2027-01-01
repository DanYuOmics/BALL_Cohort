#!/usr/bin/env python3
"""
code_nc149_build_external_master_and_panel242.py
Build reliable external cohort master tables (pediatric B-ALL, primary diagnosis,
no extramedullary disease, DNA-sequenced), restricted Panel_242 SNV/InDel matrices,
preliminary outside-panel WGS/WES summary, and a styled Excel workbook.
"""

import os
import re
from io import StringIO
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
GENOMICS_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_Genomics_QC_and_CrossPlatform_Validation.xlsx")
TARGET_DIR = os.path.join(BASE_DIR, "all_phase2_target_2018_pub")
NOPHO_MAT = os.path.join(
    BASE_DIR,
    "external_validation",
    "01_NOPHO_ALL2008_Leukemia2025",
    "NOPHO_ALL2008_Cleaned_Patient_Matrix.tsv",
)

OUT_MASTER_TSV = os.path.join(BASE_DIR, "Diagnosis_Sequenced_Clinical_Master.tsv")
OUT_P242_TSV = os.path.join(BASE_DIR, "Panel242_Mutation_Patient_Matrix.tsv")
OUT_P242_LONG_TSV = os.path.join(BASE_DIR, "External_Panel242_Mutations_Long.tsv")
OUT_OUTSIDE_TSV = os.path.join(BASE_DIR, "OutsidePanel_Mutation_Summary.tsv")
OUT_XLSX = os.path.join(BASE_DIR, "External_Cohorts_Panel242_Master.xlsx")

XL_TITLE_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
XL_HEAD_FILL = PatternFill(start_color="4A6FA5", end_color="4A6FA5", fill_type="solid")
XL_ZEBRA_FILL = PatternFill(start_color="F4F7FB", end_color="F4F7FB", fill_type="solid")
XL_WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
XL_TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
XL_HEAD_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BODY_FONT = Font(name="Calibri", size=10, bold=False, color="0F172A")
XL_THIN = Side(border_style="thin", color="CBD5E1")
XL_MED = Side(border_style="medium", color="1B365D")
XL_CELL_BORDER = Border(left=XL_THIN, right=XL_THIN, top=XL_THIN, bottom=XL_THIN)
XL_HEAD_BORDER = Border(left=XL_THIN, right=XL_THIN, top=XL_MED, bottom=XL_MED)


def style_sheet(wb, sheet_name, title_text, df_in):
    ws = wb.create_sheet(title=sheet_name[:31])
    if df_in is None or df_in.empty:
        ws.cell(row=1, column=1, value=title_text)
        return
    ncols = len(df_in.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(row=1, column=1, value=title_text)
    c1.font = XL_TITLE_FONT
    c1.fill = XL_TITLE_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 24

    ws.row_dimensions[2].height = 21
    for ci, cname in enumerate(df_in.columns, start=1):
        cell = ws.cell(row=2, column=ci, value=str(cname))
        cell.font = XL_HEAD_FONT
        cell.fill = XL_HEAD_FILL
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
            cell.border = XL_CELL_BORDER
            if isinstance(cv, (int, np.integer)):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(cv, (float, np.floating)):
                cell.number_format = "#,##0.0000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)

    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df_in) + 2}"
    for ci, cname in enumerate(df_in.columns, start=1):
        svals = [str(v) for v in df_in.iloc[:120, ci - 1].tolist()]
        mlen = max([len(str(cname))] + [len(s) for s in svals])
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 44)


def read_cbio_tsv(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    if not lines:
        return pd.DataFrame()
    df = pd.read_csv(StringIO("".join(lines)), sep="\t", low_memory=False)
    while len(df) > 0 and str(df.iloc[0, 0]).strip() in {"STRING", "NUMBER", "1", "9"}:
        df = df.iloc[1:].reset_index(drop=True)
    return df


def load_locked_panel242(xlsx_path):
    xl = pd.ExcelFile(xlsx_path)
    sheet0 = xl.sheet_names[0]
    df = pd.read_excel(xlsx_path, sheet_name=sheet0, header=1)
    gene_col = next(
        (c for c in df.columns if "gene_symbol" in str(c).lower() or str(c).strip().lower() in {"gene", "hugo_symbol", "symbol"}),
        df.columns[0],
    )
    raw_vals = [str(x).strip() for x in df[gene_col].dropna()]
    cleaned = [v for v in raw_vals if v and v.lower() not in {"nan", "none", "gene", "gene_symbol", "hugo_symbol"}]
    genes = sorted(set(cleaned))
    print(f"[Panel_242] sheet={sheet0} | col={gene_col} | raw_non_null={len(raw_vals)} | unique={len(genes)}")
    return genes, set(genes), sheet0


def is_extramedullary_text(val):
    if pd.isna(val):
        return False
    s = str(val).lower()
    patterns = [
        r"\bcns\b", r"central nervous", r"testicular", r"extramedullary",
        r"chloroma", r"granulocytic sarcoma", r"mediastinal", r"lymph node",
        r"cns2", r"cns3", r"cns-2", r"cns-3",
    ]
    return any(re.search(p, s) for p in patterns)


def build_target_cohort(panel_set):
    pat = read_cbio_tsv(os.path.join(TARGET_DIR, "data_clinical_patient.txt"))
    smp = read_cbio_tsv(os.path.join(TARGET_DIR, "data_clinical_sample.txt"))
    mut_fp = os.path.join(TARGET_DIR, "data_mutations.txt")
    mut = read_cbio_tsv(mut_fp) if os.path.exists(mut_fp) else pd.DataFrame()

    pat["PATIENT_ID"] = pat["PATIENT_ID"].astype(str).str.strip()
    smp["PATIENT_ID"] = smp["PATIENT_ID"].astype(str).str.strip()
    smp["SAMPLE_ID"] = smp["SAMPLE_ID"].astype(str).str.strip()

    diag_cols = [c for c in smp.columns if any(k in c.lower() for k in ["type", "disease", "site", "tissue", "cns", "extramed", "lineage", "leukemia"])]
    smp["type_code"] = smp["SAMPLE_ID"].str.split("-").str[3].str[:2]
    smp["is_primary_code"] = smp["type_code"].isin(["09", "03"])

    ext_mask = pd.Series(False, index=smp.index)
    for c in diag_cols:
        ext_mask = ext_mask | smp[c].apply(is_extramedullary_text)
    if "SAMPLE_TYPE" in smp.columns:
        ext_mask = ext_mask | smp["SAMPLE_TYPE"].astype(str).str.lower().str.contains("relapse|recur|extramed", na=False)

    age_y = pd.to_numeric(pat["AGE"], errors="coerce") if "AGE" in pat.columns else pd.Series(np.nan, index=pat.index)
    ped_pids = set(pat.loc[age_y.isna() | (age_y < 22.0), "PATIENT_ID"])

    ball_mask = pd.Series(True, index=smp.index)
    for c in [col for col in smp.columns if "lineage" in col.lower() or "subtype" in col.lower() or "cancer_type" in col.lower()]:
        ball_mask = ball_mask & (~smp[c].astype(str).str.contains("t-all|t.cell", case=False, na=False))

    prim_smp = smp[smp["is_primary_code"] & (~ext_mask) & ball_mask & smp["PATIENT_ID"].isin(ped_pids)].copy()
    prim_smp["prio"] = prim_smp["type_code"].map({"09": 0, "03": 1}).fillna(9)
    prim_smp = prim_smp.sort_values(["PATIENT_ID", "prio", "SAMPLE_ID"]).drop_duplicates("PATIENT_ID", keep="first")

    mut_seq_sids = set(mut["Tumor_Sample_Barcode"].astype(str).str.strip()) if not mut.empty else set()
    prim_smp["Has_Mut_Profile"] = prim_smp["SAMPLE_ID"].isin(mut_seq_sids).astype(int)

    seq_cols = [c for c in smp.columns if any(k in c.lower() for k in ["seq", "assay", "platform", "strategy"])]
    sid_to_tech = {}
    for _, r in prim_smp.iterrows():
        if r["Has_Mut_Profile"] == 0:
            sid_to_tech[r["SAMPLE_ID"]] = "Not_in_Mutation_MAF"
            continue
        txt = " ".join(str(r[c]) for c in seq_cols if pd.notna(r[c])).lower()
        if "wgs" in txt or "whole genome" in txt:
            sid_to_tech[r["SAMPLE_ID"]] = "WGS"
        elif "wes" in txt or "exome" in txt:
            sid_to_tech[r["SAMPLE_ID"]] = "WES"
        elif "panel" in txt or "target" in txt:
            sid_to_tech[r["SAMPLE_ID"]] = "Targeted_panel"
        else:
            sid_to_tech[r["SAMPLE_ID"]] = "WES/WGS_TARGET_PhaseII"

    master = pd.merge(
        prim_smp[["PATIENT_ID", "SAMPLE_ID", "type_code", "Has_Mut_Profile"] + [c for c in ["MOLECULAR_SUBTYPE"] if c in prim_smp.columns]],
        pat,
        on="PATIENT_ID",
        how="left",
    )
    wbc_v = pd.to_numeric(master["WBC"], errors="coerce") if "WBC" in master.columns else pd.Series(np.nan, index=master.index)
    age_m = pd.to_numeric(master["AGE"], errors="coerce") * 12.0 if "AGE" in master.columns else pd.Series(np.nan, index=master.index)
    nci_hr = np.where(age_m.isna() & wbc_v.isna(), np.nan, ((age_m < 12.0) | (age_m >= 120.0) | (wbc_v >= 50.0)).astype(float))

    fe = master["FIRST_EVENT"].fillna("").astype(str).str.strip() if "FIRST_EVENT" in master.columns else pd.Series("", index=master.index)
    efs_ev = np.where(fe == "", np.nan, np.where(fe.str.lower().isin(["censored", "none"]), 0.0, 1.0))
    rel_ev = np.where(fe == "", np.nan, np.where(fe.str.lower().str.contains("relapse"), 1.0, 0.0))
    efs_t = pd.to_numeric(master["DAYS_TO_EVENT"], errors="coerce") / 30.4375 if "DAYS_TO_EVENT" in master.columns else np.nan

    master_out = pd.DataFrame({
        "Cohort": "TARGET_PhaseII",
        "Patient_ID": master["PATIENT_ID"],
        "Diagnosis_Sample_ID": master["SAMPLE_ID"],
        "Sample_Type_Code": master["type_code"],
        "Sequencing_Technology": master["SAMPLE_ID"].map(sid_to_tech),
        "Mutation_Profiled": master["Has_Mut_Profile"],
        "Age_Months": age_m,
        "WBC": wbc_v,
        "Baseline_NCI_HR": nci_hr,
        "Molecular_Subtype": master["MOLECULAR_SUBTYPE"] if "MOLECULAR_SUBTYPE" in master.columns else "Untested",
        "MRD_Timepoint": "Day_29",
        "MRD_Result": master["MRD_PERCENT_DAY_29"] if "MRD_PERCENT_DAY_29" in master.columns else np.nan,
        "EFS_Time_Months": efs_t,
        "EFS_Event": efs_ev,
        "Relapse_Status": fe,
        "Relapse_Event": rel_ev,
        "Treatment_Protocol": master["PROTOCOL"] if "PROTOCOL" in master.columns else "",
        "Ploidy_Karyotype": "",
    })

    func_classes = {
        "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
        "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation",
    }
    valid_sids = set(master_out["Diagnosis_Sample_ID"])
    pid_by_sid = dict(zip(master_out["Diagnosis_Sample_ID"], master_out["Patient_ID"]))
    profiled_pids = set(master_out.loc[master_out["Mutation_Profiled"] == 1, "Patient_ID"])

    long_rows = []
    if not mut.empty:
        m = mut.copy()
        m["Tumor_Sample_Barcode"] = m["Tumor_Sample_Barcode"].astype(str).str.strip()
        m["Hugo_Symbol"] = m["Hugo_Symbol"].astype(str).str.strip()
        m = m[m["Tumor_Sample_Barcode"].isin(valid_sids)]
        if "Variant_Type" in m.columns:
            m = m[m["Variant_Type"].isin(["SNP", "INS", "DEL"])]
        if "Variant_Classification" in m.columns:
            m = m[m["Variant_Classification"].isin(func_classes)]
        m = m[m["Hugo_Symbol"].isin(panel_set)]

        ref = pd.to_numeric(m["t_ref_count"], errors="coerce") if "t_ref_count" in m.columns else pd.Series(np.nan, index=m.index)
        alt = pd.to_numeric(m["t_alt_count"], errors="coerce") if "t_alt_count" in m.columns else pd.Series(np.nan, index=m.index)
        dp = pd.to_numeric(m["t_depth"], errors="coerce") if "t_depth" in m.columns else (ref + alt)
        m["Patient_ID"] = m["Tumor_Sample_Barcode"].map(pid_by_sid)
        m["VAF_calc"] = alt / dp.replace(0, np.nan)
        m["Depth_calc"] = dp
        for _, r in m.iterrows():
            long_rows.append({
                "Cohort": "TARGET_PhaseII",
                "Sequencing_Technology": sid_to_tech.get(r["Tumor_Sample_Barcode"], "WES/WGS_TARGET_PhaseII"),
                "Patient_ID": r["Patient_ID"],
                "Diagnosis_Sample_ID": r["Tumor_Sample_Barcode"],
                "Gene": r["Hugo_Symbol"],
                "Variant_Type": r.get("Variant_Type", ""),
                "Variant_Classification": r.get("Variant_Classification", ""),
                "VAF": r["VAF_calc"],
                "Depth": r["Depth_calc"],
            })

    long_df = pd.DataFrame(long_rows)
    p_rows = []
    for _, r in master_out.iterrows():
        pid = r["Patient_ID"]
        sub_m = long_df[long_df["Patient_ID"] == pid] if not long_df.empty else pd.DataFrame()
        if pid not in profiled_pids:
            neg_flag = cnt = med_vaf = med_dp = np.nan
        else:
            cnt = int(len(sub_m))
            neg_flag = 1 if cnt == 0 else 0
            med_vaf = float(sub_m["VAF"].median()) if cnt > 0 and sub_m["VAF"].notna().any() else np.nan
            med_dp = float(sub_m["Depth"].median()) if cnt > 0 and sub_m["Depth"].notna().any() else np.nan
        p_rows.append({
            "Cohort": "TARGET_PhaseII",
            "Sequencing_Technology": r["Sequencing_Technology"],
            "Patient_ID": pid,
            "Diagnosis_Sample_ID": r["Diagnosis_Sample_ID"],
            "Panel242_Mut_Count": cnt,
            "Panel242_Negative": neg_flag,
            "Median_VAF": med_vaf,
            "Median_Depth": med_dp,
        })
    p242_df = pd.DataFrame(p_rows)

    outside_df = pd.DataFrame()
    if not mut.empty:
        m_all = mut[mut["Tumor_Sample_Barcode"].isin(valid_sids)].copy()
        if "Variant_Type" in m_all.columns:
            m_all = m_all[m_all["Variant_Type"].isin(["SNP", "INS", "DEL"])]
        if "Variant_Classification" in m_all.columns:
            m_all = m_all[m_all["Variant_Classification"].isin(func_classes)]
        m_all["Patient_ID"] = m_all["Tumor_Sample_Barcode"].map(pid_by_sid)
        m_all["in_panel242"] = m_all["Hugo_Symbol"].astype(str).str.strip().isin(panel_set)
        ref = pd.to_numeric(m_all["t_ref_count"], errors="coerce") if "t_ref_count" in m_all.columns else pd.Series(np.nan, index=m_all.index)
        alt = pd.to_numeric(m_all["t_alt_count"], errors="coerce") if "t_alt_count" in m_all.columns else pd.Series(np.nan, index=m_all.index)
        m_all["VAF_calc"] = alt / (ref + alt).replace(0, np.nan)

        neg_pids = set(p242_df.loc[p242_df["Panel242_Negative"] == 1, "Patient_ID"])
        o_rows = []
        for pid in sorted(neg_pids):
            sub_o = m_all[(m_all["Patient_ID"] == pid) & (~m_all["in_panel242"])]
            top_genes = ",".join(sub_o["Hugo_Symbol"].dropna().value_counts().head(5).index.tolist()) if not sub_o.empty else ""
            o_rows.append({
                "Cohort": "TARGET_PhaseII",
                "Sequencing_Technology": "WES/WGS_TARGET_PhaseII",
                "Patient_ID": pid,
                "Panel242_Mut_Count": 0,
                "OutsidePanel_Coding_Mut_Count": int(len(sub_o)),
                "OutsidePanel_Median_VAF": float(sub_o["VAF_calc"].median()) if not sub_o.empty and sub_o["VAF_calc"].notna().any() else np.nan,
                "Top_OutsidePanel_Genes": top_genes,
            })
        outside_df = pd.DataFrame(o_rows)

    return master_out, p242_df, long_df, outside_df


def build_nopho_cohort():
    if not os.path.exists(NOPHO_MAT):
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    df = pd.read_csv(NOPHO_MAT, sep="\t", low_memory=False)
    pid_col = "Patient_ID" if "Patient_ID" in df.columns else "Patient ID"
    df["Patient_ID"] = df[pid_col].astype(str).str.strip()

    # NOPHO uses 'X' / '-' flags, not 1 / 0
    wgs_flag = df["WGS"].astype(str).str.strip().str.upper().eq("X") if "WGS" in df.columns else pd.Series(False, index=df.index)
    pnl_flag = df["Targeted panel sequencing"].astype(str).str.strip().str.upper().eq("X") if "Targeted panel sequencing" in df.columns else pd.Series(False, index=df.index)
    meth_flag = df["Methylation array"].astype(str).str.strip().str.upper().eq("X") if "Methylation array" in df.columns else pd.Series(False, index=df.index)

    tech = np.where(wgs_flag & pnl_flag, "WGS+Targeted_panel",
           np.where(wgs_flag, "WGS",
           np.where(pnl_flag, "Targeted_panel",
           np.where(meth_flag, "Methylation_array_only", "No_DNA_seq"))))

    seq_df = df.copy()
    seq_df["Seq_Tech"] = tech
    mut_prof = (wgs_flag | pnl_flag).astype(int)

    age_str = seq_df["Age range"].fillna("").astype(str) if "Age range" in seq_df.columns else pd.Series("", index=seq_df.index)
    age_start = pd.to_numeric(age_str.str.extract(r"(\d+)")[0], errors="coerce")
    nci_hr = np.where(age_start.isna(), np.nan, ((age_start < 1) | (age_start >= 10)).astype(float))

    master_out = pd.DataFrame({
        "Cohort": "NOPHO_ALL2008",
        "Patient_ID": seq_df["Patient_ID"],
        "Diagnosis_Sample_ID": seq_df["Patient_ID"] + "_Dx",
        "Sample_Type_Code": "Dx",
        "Sequencing_Technology": seq_df["Seq_Tech"],
        "Mutation_Profiled": mut_prof,
        "Age_Months": age_start * 12.0,
        "WBC": np.nan,
        "Baseline_NCI_HR": nci_hr,
        "Molecular_Subtype": seq_df["Diagnosis subtype"] if "Diagnosis subtype" in seq_df.columns else "Untested",
        "MRD_Timepoint": "EOI",
        "MRD_Result": seq_df["EOI_MRD_Pos"] if "EOI_MRD_Pos" in seq_df.columns else np.nan,
        "EFS_Time_Months": np.nan,
        "EFS_Event": np.nan,
        "Relapse_Status": seq_df["Relapsed"] if "Relapsed" in seq_df.columns else "",
        "Relapse_Event": pd.to_numeric(seq_df["Relapsed_Event"], errors="coerce") if "Relapsed_Event" in seq_df.columns else np.nan,
        "Treatment_Protocol": "NOPHO_ALL2008",
        "Ploidy_Karyotype": seq_df["Karyotype"] if "Karyotype" in seq_df.columns else "",
    })

    snv_cnt = pd.to_numeric(seq_df["SNV_Count"], errors="coerce") if "SNV_Count" in seq_df.columns else pd.Series(np.nan, index=seq_df.index)
    p242_df = pd.DataFrame({
        "Cohort": "NOPHO_ALL2008",
        "Sequencing_Technology": seq_df["Seq_Tech"],
        "Patient_ID": seq_df["Patient_ID"],
        "Diagnosis_Sample_ID": seq_df["Patient_ID"] + "_Dx",
        "Panel242_Mut_Count": np.where(mut_prof == 1, snv_cnt, np.nan),
        "Panel242_Negative": np.where(mut_prof == 1, (snv_cnt == 0).astype(float), np.nan),
        "Median_VAF": np.nan,
        "Median_Depth": np.nan,
        "Audit_Note": np.where(
            mut_prof == 1,
            "Matrix_SNV_Count_proxy_no_per_variant_Panel242_indel_file",
            "No_WGS_or_Targeted_Panel_DNA_seq",
        ),
    })

    outside_rows = []
    for _, r in seq_df[seq_df["Seq_Tech"].str.contains("WGS", na=False)].iterrows():
        sc = pd.to_numeric(r.get("SNV_Count", np.nan), errors="coerce")
        if pd.notna(sc) and sc == 0:
            outside_rows.append({
                "Cohort": "NOPHO_ALL2008",
                "Sequencing_Technology": r["Seq_Tech"],
                "Patient_ID": r["Patient_ID"],
                "Panel242_Mut_Count": 0,
                "OutsidePanel_Coding_Mut_Count": np.nan,
                "OutsidePanel_Median_VAF": np.nan,
                "Top_OutsidePanel_Genes": "No_per_patient_WGS_MAF_available",
            })
    return master_out, p242_df, pd.DataFrame(outside_rows)


def main():
    panel_genes, panel_set, sheet0 = load_locked_panel242(GENOMICS_XLSX)
    t_master, t_p242, t_long, t_outside = build_target_cohort(panel_set)
    n_master, n_p242, n_outside = build_nopho_cohort()

    master_all = pd.concat([t_master, n_master], ignore_index=True)
    p242_all = pd.concat([t_p242, n_p242], ignore_index=True)
    outside_all = pd.concat([t_outside, n_outside], ignore_index=True)

    master_all.to_csv(OUT_MASTER_TSV, sep="\t", index=False)
    p242_all.to_csv(OUT_P242_TSV, sep="\t", index=False)
    if not t_long.empty:
        t_long.to_csv(OUT_P242_LONG_TSV, sep="\t", index=False)
    outside_all.to_csv(OUT_OUTSIDE_TSV, sep="\t", index=False)

    summary_df = pd.DataFrame([
        {
            "Cohort": "TARGET_PhaseII",
            "Panel242_Sheet": sheet0,
            "Panel242_Genes_Locked": len(panel_genes),
            "Master_Patients_n": len(t_master),
            "Mutation_Profiled_n": int((t_master["Mutation_Profiled"] == 1).sum()),
            "Panel242_Negative_n": int((t_p242["Panel242_Negative"] == 1).sum()),
            "Panel242_Positive_n": int((t_p242["Panel242_Negative"] == 0).sum()),
            "Panel242_NA_n": int(t_p242["Panel242_Negative"].isna().sum()),
            "OutsidePanel_Summary_Rows": len(t_outside),
        },
        {
            "Cohort": "NOPHO_ALL2008",
            "Panel242_Sheet": sheet0,
            "Panel242_Genes_Locked": len(panel_genes),
            "Master_Patients_n": len(n_master),
            "Mutation_Profiled_n": int((n_master["Mutation_Profiled"] == 1).sum()),
            "Panel242_Negative_n": int((n_p242["Panel242_Negative"] == 1).sum()),
            "Panel242_Positive_n": int((n_p242["Panel242_Negative"] == 0).sum()),
            "Panel242_NA_n": int(n_p242["Panel242_Negative"].isna().sum()),
            "OutsidePanel_Summary_Rows": len(n_outside),
        },
    ])

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    style_sheet(wb, "Summary", "External Cohorts Master & Panel_242 Audit Summary", summary_df)
    style_sheet(wb, "TARGET_Clinical_Master", "Sheet 1: TARGET Phase II Clinical Metadata & Sequencing Tech", t_master)
    style_sheet(wb, "NOPHO_Clinical_Master", "Sheet 2: NOPHO ALL2008 Clinical Metadata & Sequencing Tech", n_master)
    style_sheet(wb, "TARGET_Panel242_Matrix", "Sheet 3: TARGET Phase II Panel_242 Mutation/InDel Matrix", t_p242)
    style_sheet(wb, "NOPHO_Panel242_Matrix", "Sheet 4: NOPHO ALL2008 Panel_242 Proxy Matrix", n_p242)
    style_sheet(wb, "OutsidePanel_Summary", "Step 3 Preliminary Outside-Panel Mutation Summary", outside_all)
    wb.save(OUT_XLSX)

    print(summary_df.to_string(index=False))
    print(f"Saved -> {OUT_MASTER_TSV}, {OUT_P242_TSV}, {OUT_OUTSIDE_TSV}, {OUT_XLSX}")


if __name__ == "__main__":
    main()
