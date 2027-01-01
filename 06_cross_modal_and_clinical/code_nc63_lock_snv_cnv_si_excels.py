#!/usr/bin/env python3
"""
Step 49 (code_nc63 - Final Lock): Lock SNV & CNV Supplementary Data Excels with East Asian + Western Benchmarks
- Parses exact pediatric B-ALL frequencies from:
  1) China Pediatric B-ALL (Liu et al., EBioMedicine 2016; n=204 SNV Table S11, n=111 SNP-array SGOL CNV Table S4)
  2) China CCCG-ALL-2015 Pediatric B-ALL (Feng et al., Front Oncol 2022; n=599 FISH CDKN2A/B & TP53)
  3) Western Pediatric B-ALL Atlas (Brady et al., Nature Genetics 2022; n=1,717 SNV / n=1,009 CNV+EFS)
  4) Nordic Consecutive Pediatric B-ALL (NOPHO ALL2008, Leukemia 2025; n=348 CNV+SNV)
- Updates & locks:
  * Supplementary_Data_Genomics_QC_and_CrossPlatform_Validation.xlsx (Sheet 9_CrossCohort_Comparison)
  * Supplementary_Data_CNV_Discovery_Validation_and_Biology.xlsx (Sheet Cross_Cohort_CNV_Validation)
"""

import os
import re
import warnings
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
EXT_ROOT = os.path.join(BASE_DIR, "external_validation")

SNV_SI_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_Genomics_QC_and_CrossPlatform_Validation.xlsx")
CNV_SI_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_CNV_Discovery_Validation_and_Biology.xlsx")

LIU_TXT = "/tmp/liu2016_mmc1.txt"
BRADY_XLSX = os.path.join(EXT_ROOT, "02_Brady_PanALL_NatGenet2022", "Brady_NatGenet2022_MOESM4_SuppTables.xlsx")
NOPHO_CLEAN_TSV = os.path.join(EXT_ROOT, "01_NOPHO_ALL2008_Leukemia2025", "NOPHO_ALL2008_Cleaned_Patient_Matrix.tsv")
NOPHO_XLSX = os.path.join(EXT_ROOT, "01_NOPHO_ALL2008_Leukemia2025", "NOPHO_ALL2008_Leukemia2025_MOESM2_SuppTables.xlsx")

XL_NAVY_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
XL_HEADER_FILL = PatternFill(start_color="334E68", end_color="334E68", fill_type="solid")
XL_ZEBRA_FILL = PatternFill(start_color="F8FAFC", end_color="F8FAFC", fill_type="solid")
XL_WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
XL_TITLE_FONT = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
XL_HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BODY_FONT = Font(name="Calibri", size=10, bold=False, color="102A43")
XL_THIN_GRAY = Side(border_style="thin", color="CBD5E1")
XL_MED_NAVY = Side(border_style="medium", color="1B365D")
XL_GRID_BORDER = Border(left=XL_THIN_GRAY, right=XL_THIN_GRAY, top=XL_THIN_GRAY, bottom=XL_THIN_GRAY)
XL_HEAD_BORDER = Border(left=XL_THIN_GRAY, right=XL_THIN_GRAY, top=XL_MED_NAVY, bottom=XL_MED_NAVY)


def write_formatted_sheet(wb, sheet_name, title_text, df_in):
    if sheet_name in wb.sheetnames:
        del wb[sheet_name]
    ws = wb.create_sheet(title=sheet_name[:31])
    if df_in is None or df_in.empty:
        ws.cell(row=1, column=1, value=title_text)
        return
    ncols = len(df_in.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(row=1, column=1, value=title_text)
    c1.font = XL_TITLE_FONT
    c1.fill = XL_NAVY_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1, wrap_text=True)
    ws.row_dimensions[1].height = 32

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
                cell.number_format = "#,##0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)

    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df_in) + 2}"
    for ci, cname in enumerate(df_in.columns, start=1):
        svals = [str(v) for v in df_in.iloc[:80, ci - 1].tolist()]
        mlen = max([len(str(cname))] + [len(s) for s in svals])
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 46)


def parse_liu2016_tables():
    with open(LIU_TXT, "r", errors="ignore") as f:
        lines = f.readlines()

    liu_snv_freq = {}
    for ln in lines[10855:10913]:
        parts = ln.strip().split()
        if len(parts) >= 8 and re.match(r"^[A-Z0-9\-]+$", parts[0]):
            try:
                gene = parts[0]
                if gene == "MLL2":
                    liu_snv_freq["KMT2D"] = float(parts[6])
                liu_snv_freq[gene] = float(parts[6])
            except ValueError:
                continue

    liu_sgol_gain = {}
    liu_sgol_loss = {}
    for ln in lines[5692:10624]:
        s = ln.strip()
        if s.startswith("children"):
            parts = s.split()
            if len(parts) >= 8:
                try:
                    g_sym = parts[-3]
                    liu_sgol_gain[g_sym] = round(float(parts[-2]), 2)
                    liu_sgol_loss[g_sym] = round(float(parts[-1]), 2)
                except ValueError:
                    continue

    return liu_snv_freq, liu_sgol_gain, liu_sgol_loss


def parse_brady_frequencies():
    coh = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable1_cohort", skiprows=3)
    b_seq = coh[(coh["Lineage"].astype(str).str.strip() == "B") & ((coh["WGS"].astype(str) == "Yes") | (coh["WES"].astype(str) == "Yes"))].copy()
    b_ids = set(b_seq["PatientID"].astype(str).str.strip())
    n_b_seq = len(b_ids)

    snv3 = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable3_SnvIndel", skiprows=3)
    snv3["PatientID"] = snv3["PatientID"].astype(str).str.strip()
    snv3_b = snv3[snv3["PatientID"].isin(b_ids)].copy()
    snv3_b["Gene_Clean"] = snv3_b["Gene_VEP"].astype(str).str.strip()
    gene_pts = snv3_b.groupby("Gene_Clean")["PatientID"].nunique().to_dict()
    brady_snv_pct = {g: round(100.0 * cnt / n_b_seq, 2) for g, cnt in gene_pts.items()}

    efs_tab = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable18_EFS_ByGenePathway", skiprows=3).dropna(axis=1, how="all")
    efs_b = efs_tab[efs_tab.iloc[:, 0].astype(str) == "All_B-ALL"].copy()
    brady_alt_pct = {}
    for _, r in efs_b.iterrows():
        feat = str(r.iloc[1]).strip()
        wt_n = float(r.iloc[2])
        alt_n = float(r.iloc[3])
        brady_alt_pct[feat] = round(100.0 * alt_n / (wt_n + alt_n), 2)

    return brady_snv_pct, brady_alt_pct


def parse_nopho_frequencies():
    nopho_df = pd.read_csv(NOPHO_CLEAN_TSV, sep="\t")
    n_cnv = nopho_df[nopho_df["Has_CNV"] == 1].copy()
    n_eval = len(n_cnv)

    snv_wgs = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable3_SNV_InDel", skiprows=3)
    snv_pan = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable17_SNV_InDel_panelseq", skiprows=3)
    snv_all = pd.concat([snv_wgs, snv_pan], ignore_index=True)
    snv_all["Patient_ID"] = snv_all["Patient ID"].astype(str).str.strip()
    snv_all["Gene_Clean"] = snv_all["Mutated gene(s)"].fillna("").astype(str).str.strip()
    eval_ids = set(n_cnv["Patient_ID"].astype(str).str.strip())
    snv_b = snv_all[snv_all["Patient_ID"].isin(eval_ids)]
    g_pts = snv_b.groupby("Gene_Clean")["Patient_ID"].nunique().to_dict()
    nopho_snv_pct = {g: round(100.0 * cnt / n_eval, 2) for g, cnt in g_pts.items()}

    nopho_chr_gain = {
        "chr21": round(100.0 * n_cnv["Chr21_Gain"].mean(), 2),
        "chr14": round(100.0 * n_cnv["Chr14_Gain"].mean(), 2),
        "chr6": round(100.0 * n_cnv["Chr6_Gain"].mean(), 2),
        "chr10": round(100.0 * n_cnv["Chr10_Gain"].mean(), 2),
        "chr17": round(100.0 * n_cnv["Chr17_Gain"].mean(), 2),
        "chr18": round(100.0 * n_cnv["Chr18_Gain"].mean(), 2),
        "chr8": round(100.0 * n_cnv["Chr8_Gain"].mean(), 2),
    }
    return nopho_snv_pct, nopho_chr_gain


def main():
    liu_snv_pct, liu_sgol_gain, liu_sgol_loss = parse_liu2016_tables()
    brady_snv_pct, brady_alt_pct = parse_brady_frequencies()
    nopho_snv_pct, nopho_chr_gain = parse_nopho_frequencies()

    # 1. LOCK SNV EXCEL
    df_snv9 = pd.read_excel(SNV_SI_XLSX, sheet_name="9_CrossCohort_Comparison", header=1)
    df_snv9["Gene"] = df_snv9["Gene"].astype(str).str.strip()
    core_snv_cols = ["Gene", "Panel_Variants", "Panel_Patients", "Panel_Median_VAF", "WES_Variants", "WES_Patients", "WES_Median_VAF", "Panel_Freq_Pct", "WES_Freq_Pct"]
    df_snv9 = df_snv9[core_snv_cols].copy()

    df_snv9["China_Liu2016_PedBALL_n204_Pct"] = df_snv9["Gene"].apply(lambda g: liu_snv_pct.get(g, 0.0))
    df_snv9["Western_BradyNG2022_BALL_n1717_Pct"] = df_snv9["Gene"].apply(lambda g: brady_snv_pct.get(g, 0.0))
    df_snv9["Nordic_NOPHO2008_BALL_n348_Pct"] = df_snv9["Gene"].apply(lambda g: nopho_snv_pct.get(g, 0.0))
    df_snv9["CrossCohort_Validation_Status"] = [
        "Recurrent in Both East Asian & Western B-ALL" if (ea > 0 and we > 0)
        else ("Confirmed in Western Large Atlas" if we > 0
              else ("Confirmed in East Asian B-ALL" if ea > 0 else "Cohort-Private / Low-Frequency"))
        for ea, we in zip(df_snv9["China_Liu2016_PedBALL_n204_Pct"], df_snv9["Western_BradyNG2022_BALL_n1717_Pct"])
    ]

    wb_snv = openpyxl.load_workbook(SNV_SI_XLSX)
    write_formatted_sheet(
        wb_snv,
        "9_CrossCohort_Comparison",
        "Table S4. Cross-Platform (Panel n=87 vs WES n=33) & Cross-Cohort Somatic Mutation Comparison (China Liu 2016 n=204; Brady NG 2022 n=1,717; NOPHO ALL2008 n=348)",
        df_snv9
    )
    wb_snv.save(SNV_SI_XLSX)
    print(f"LOCKED SNV SI Excel -> {SNV_SI_XLSX}")

    # 2. LOCK CNV EXCEL
    df_cnv_conc = pd.read_excel(CNV_SI_XLSX, sheet_name="Cross_Platform_Concordance", header=1)
    df_cnv_conc["Gene"] = df_cnv_conc["Gene"].astype(str).str.strip()
    df_cnv_conc["Chromosome"] = df_cnv_conc["Chromosome"].astype(str).str.strip()

    chr_to_brady_gain = {
        "chr21": brady_alt_pct.get("21_gain", np.nan),
        "chr14": brady_alt_pct.get("14_gain", np.nan),
        "chr10": brady_alt_pct.get("10_gain", np.nan),
        "chr17": brady_alt_pct.get("17_gain", np.nan),
        "chr18": brady_alt_pct.get("18_gain", np.nan),
        "chr8": brady_alt_pct.get("8_gain", np.nan),
    }
    focal_loss_genes = {"CDKN2A", "CDKN2B", "PAX5", "IKZF1", "ETV6", "BTG1", "RB1", "EBF1", "ERG", "TP53"}

    cnv_val_rows = []
    for _, r in df_cnv_conc.iterrows():
        g = r["Gene"]
        ch = r["Chromosome"]
        g_pct = float(r["Panel87_Gain_Pct"])
        l_pct = float(r["Panel87_Loss_Pct"])

        if g in focal_loss_genes and l_pct >= g_pct:
            alt_type = "Focal Gene-Level Deletion"
            val_level = "Gene-Level Focal Support"
        elif ch in chr_to_brady_gain and g_pct > l_pct:
            alt_type = "Broad Chromosome-Arm Gain (Aneuploidy)"
            val_level = "Chromosome-Level Support"
        else:
            alt_type = "Secondary / Subclonal Copy Alteration"
            val_level = "Exploratory / Locus-Specific"

        liu_g = liu_sgol_gain.get(g, np.nan)
        liu_l = liu_sgol_loss.get(g, np.nan)
        feng_l = 20.20 if g in ["CDKN2A", "CDKN2B"] else (4.80 if g == "TP53" else np.nan)
        brady_g = chr_to_brady_gain.get(ch, (brady_alt_pct.get("RAD21", np.nan) if g == "RAD21" else np.nan))
        brady_l = brady_alt_pct.get(g, np.nan) if g in focal_loss_genes else np.nan
        nopho_g = nopho_chr_gain.get(ch, np.nan)

        cnv_val_rows.append({
            "Gene": g,
            "Chromosome": ch,
            "Alteration_Type": alt_type,
            "Validation_Level": val_level,
            "This_Panel87_Gain_Pct": r["Panel87_Gain_Pct"],
            "This_WES33_Gain_Pct": r["WES33_Gain_Pct"],
            "Western_BradyNG2022_ChrGain_Pct": brady_g,
            "Nordic_NOPHO2008_ChrGain_Pct": nopho_g,
            "China_Liu2016_SNP_n111_SGOL_Gain": liu_g,
            "This_Panel87_Loss_Pct": r["Panel87_Loss_Pct"],
            "This_WES33_Loss_Pct": r["WES33_Loss_Pct"],
            "China_Feng2022_FISH_n599_Loss_Pct": feng_l,
            "Western_BradyNG2022_GeneLoss_Pct": brady_l,
            "China_Liu2016_SNP_n111_SGOL_Loss": liu_l,
        })

    df_cnv_ext = pd.DataFrame(cnv_val_rows)
    df_cnv_ext["_sort"] = df_cnv_ext["This_Panel87_Gain_Pct"] + df_cnv_ext["This_Panel87_Loss_Pct"]
    df_cnv_ext = df_cnv_ext.sort_values("_sort", ascending=False).drop(columns=["_sort"]).reset_index(drop=True)

    wb_cnv = openpyxl.load_workbook(CNV_SI_XLSX)
    write_formatted_sheet(
        wb_cnv,
        "Cross_Cohort_CNV_Validation",
        "Supplementary Table S1H: Cross-Cohort CNV Validation Across East Asian (Liu 2016 n=111 SGOL Score; Feng 2022 n=599 FISH %) and Western (Brady NG 2022 n=1,009 %; NOPHO ALL2008 n=348 %) Cohorts. Cross-cohort validation focused on recurrent copy-number events identified in the discovery cohort; Brady and NOPHO frequencies represent chromosome-level gain frequencies mapped to representative loci rather than locus-specific copy-number calls.",
        df_cnv_ext
    )
    wb_cnv.save(CNV_SI_XLSX)
    print(f"LOCKED CNV SI Excel -> {CNV_SI_XLSX}")


if __name__ == "__main__":
    main()
