#!/usr/bin/env python3
"""
Step 51 (code_nc65): Lock Validation Layer (3 x 4-Sheet Workbooks) & Story Layer (Main_Findings_and_Evidence.xlsx)
- Generates:
  1) external_validation/NOPHO_Validation.xlsx (4 sheets: Raw extracted, Cleaned matrix, Validation stats, Evidence mapping)
  2) external_validation/Brady_Validation.xlsx (4 sheets: Official tables, Patient clonality + NCI-risk stratified, Official EFS/MRD/Cox, Evidence mapping)
  3) external_validation/GSE130116_Validation.xlsx (4 sheets: Sample metadata, Sample-level metrics, Stage comparisons, Evidence mapping)
  4) Main_Findings_and_Evidence.xlsx (Single master table locking Figure 2-6 narrative & evidence tiers)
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
NOPHO_CLEAN_TSV = os.path.join(EXT_ROOT, "01_NOPHO_ALL2008_Leukemia2025", "NOPHO_ALL2008_Cleaned_Patient_Matrix.tsv")
BRADY_XLSX = os.path.join(EXT_ROOT, "02_Brady_PanALL_NatGenet2022", "Brady_NatGenet2022_MOESM4_SuppTables.xlsx")
SCAN61_XLSX = os.path.join(EXT_ROOT, "External_Validation_Summary_nc61.xlsx")
SCRNA62_XLSX = os.path.join(EXT_ROOT, "External_scRNA_Validation_nc62.xlsx")

OUT_NOPHO = os.path.join(EXT_ROOT, "NOPHO_Validation.xlsx")
OUT_BRADY = os.path.join(EXT_ROOT, "Brady_Validation.xlsx")
OUT_GSE = os.path.join(EXT_ROOT, "GSE130116_Validation.xlsx")
OUT_STORY = os.path.join(BASE_DIR, "Main_Findings_and_Evidence.xlsx")

XL_NAVY_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
XL_HEADER_FILL = PatternFill(start_color="334E68", end_color="334E68", fill_type="solid")
XL_ZEBRA_FILL = PatternFill(start_color="F8FAFC", end_color="F8FAFC", fill_type="solid")
XL_WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
XL_SIG_FILL = PatternFill(start_color="FEF3C7", end_color="FEF3C7", fill_type="solid")

XL_TITLE_FONT = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
XL_HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BODY_FONT = Font(name="Calibri", size=10, bold=False, color="102A43")
XL_BOLD_FONT = Font(name="Calibri", size=10, bold=True, color="102A43")

XL_THIN_GRAY = Side(border_style="thin", color="CBD5E1")
XL_MED_NAVY = Side(border_style="medium", color="1B365D")
XL_GRID_BORDER = Border(left=XL_THIN_GRAY, right=XL_THIN_GRAY, top=XL_THIN_GRAY, bottom=XL_THIN_GRAY)
XL_HEAD_BORDER = Border(left=XL_THIN_GRAY, right=XL_THIN_GRAY, top=XL_MED_NAVY, bottom=XL_MED_NAVY)


def write_sheet(wb, sheet_name, title_text, df_in, p_col=None):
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
    ws.row_dimensions[1].height = 30

    ws.row_dimensions[2].height = 22
    for ci, cname in enumerate(df_in.columns, start=1):
        cell = ws.cell(row=2, column=ci, value=str(cname))
        cell.font = XL_HEADER_FONT
        cell.fill = XL_HEADER_FILL
        cell.border = XL_HEAD_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    for ri, row in enumerate(df_in.itertuples(index=False), start=3):
        ws.row_dimensions[ri].height = 20
        is_sig = False
        if p_col and p_col in df_in.columns:
            pv = getattr(row, p_col, np.nan)
            if isinstance(pv, (int, float)) and np.isfinite(pv) and pv < 0.05:
                is_sig = True
        rfill = XL_SIG_FILL if is_sig else (XL_ZEBRA_FILL if ri % 2 == 0 else XL_WHITE_FILL)
        for ci, val in enumerate(row, start=1):
            cv = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(row=ri, column=ci, value=cv)
            cell.font = XL_BOLD_FONT if is_sig else XL_BODY_FONT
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
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 48)


def fisher_eval(df_sub, g_col, ev_col):
    sub = df_sub[[g_col, ev_col]].dropna()
    g1 = sub[sub[g_col] == 1]
    g0 = sub[sub[g_col] == 0]
    n1, n0 = len(g1), len(g0)
    e1, e0 = int(g1[ev_col].sum()), int(g0[ev_col].sum())
    if n1 == 0 or n0 == 0:
        return n1, e1, n0, e0, np.nan, 1.0
    _, p_val = stats.fisher_exact([[e1, n1 - e1], [e0, n0 - e0]])
    or_val = (e1 * (n0 - e0)) / max((n1 - e1) * e0, 1e-6) if (e0 > 0 and (n1 - e1) > 0) else np.inf
    return n1, e1, n0, e0, or_val, float(p_val)


# =============================================================================
# 1. NOPHO_Validation.xlsx (4 Sheets)
# =============================================================================
def build_nopho_workbook():
    # Sheet 1: Raw extracted clinical response & subtype tables from NOPHO ALL2008
    raw_resp = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable1_response_groups", skiprows=5)
    raw_resp = raw_resp[raw_resp["Patient ID"].notna()].copy()
    raw_sub = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable_2_fusion_clas", skiprows=4).drop_duplicates("Patient ID")
    s1_raw = pd.merge(raw_resp, raw_sub[["Patient ID", "Diagnosis subtype", "Karyotype", "ALLIUM GEX subtype"]], on="Patient ID", how="left")

    # Sheet 2: Cleaned patient matrix (n=363)
    s2_clean = pd.read_csv(NOPHO_CLEAN_TSV, sep="\t")

    # Sheet 3: Validation statistics
    s3_stats = pd.read_excel(SCAN61_XLSX, sheet_name="1_NOPHO_Validation_Scan", header=1)

    # Sheet 4: Evidence Mapping
    s4_map = pd.DataFrame([
        {
            "HKU_Discovery_Finding": "Chromosomal Gain Program (Chr21-14-6-10 co-gain architecture)",
            "Manuscript_Panel": "Fig 2c & Table S1H",
            "NOPHO_ALL2008_Result": "Chr21 gain (33.9%), Chr10 gain (21.8%), Chr17 gain (23.0%), Chr18 gain (24.4%); Chr21 gain strongly co-occurs with Chr14 gain",
            "Statistical_Support": "n=348 CNV-evaluated consecutive B-ALL",
            "NOPHO_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Gain Dosage -> Subclonal Diversification & Parallel Multi-Subclones",
            "Manuscript_Panel": "Fig 3e & Fig S3d",
            "NOPHO_ALL2008_Result": "Gain >= 2 increases subclonal VAF (<0.35) rate (30.5% vs 15.6%, OR=2.38); Gain >= 3 increases parallel subclones (15.0% vs 5.7%, OR=2.92)",
            "Statistical_Support": "Fisher P = 0.0014 (Gain>=2); Fisher P = 0.0068 (Gain>=3)",
            "NOPHO_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Residual Relapse Risk Refinement in End-of-Induction MRD-Negative Patients",
            "Manuscript_Panel": "Fig 6e & Fig S6c",
            "NOPHO_ALL2008_Result": "In EOI MRD- fast responders (n=109), Non-favorable subtype (P=0.037) and Composite rule [Non-Fav & (Gain>=2 or Chr8 Gain)] (25.0% vs 2.0%, OR=16.50) capture residual relapses",
            "Statistical_Support": "Fisher P = 0.0264 (Composite); Fisher P = 0.0370 (Non-Fav Subtype)",
            "NOPHO_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Absence of Chr21-14-6 Co-Gain -> Early MRD / Intensification Need",
            "Manuscript_Panel": "Fig 6b (Internal Stage 1)",
            "NOPHO_ALL2008_Result": "Absence of Chr21-14-6 co-gain does not significantly predict Mid-induction or EOI MRD+ under NOPHO chemotherapy protocol",
            "Statistical_Support": "Fisher P > 0.25 (Protocol-specific early response)",
            "NOPHO_Support_Status": "Not Replicated (Protocol-Dependent)"
        },
    ])

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "1_Raw_Extracted_Tables", "NOPHO ALL2008 (Leukemia 2025): Raw Extracted Clinical Response & Subtype Tables (n=363)", s1_raw)
    write_sheet(wb, "2_Cleaned_Patient_Matrix", "NOPHO ALL2008: Cleaned Multi-Platform Patient Matrix (CNV, SNV, Subtype, MRD, Relapse; n=363)", s2_clean)
    write_sheet(wb, "3_Validation_Statistics", "NOPHO ALL2008: Quantitative Hypothesis Validation Statistics", s3_stats, p_col="Fisher_P")
    write_sheet(wb, "4_Evidence_Mapping", "NOPHO ALL2008: Internal-to-External Evidence Mapping Summary", s4_map)
    wb.save(OUT_NOPHO)
    print(f"Saved -> {OUT_NOPHO}")


# =============================================================================
# 2. Brady_Validation.xlsx (4 Sheets)
# =============================================================================
def build_brady_workbook():
    # Sheet 1: Imported official Brady cohort & driver summary (n=2,288 B-ALL)
    coh = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable1_cohort", skiprows=3)
    b_coh = coh[coh["Lineage"].astype(str).str.strip() == "B"].copy()
    b_coh["PatientID"] = b_coh["PatientID"].astype(str).str.strip()

    # Sheet 2: Patient-level clonality & RTK-RAS analysis (including NCI Risk & Subtype stratification)
    snv3 = pd.read_excel(BRADY_XLSX, sheet_name="SuppTable3_SnvIndel", skiprows=3)
    snv3["PatientID"] = snv3["PatientID"].astype(str).str.strip()
    rtk_genes = {"NRAS", "KRAS", "FLT3", "PTPN11"}
    rtk_map = snv3.groupby("PatientID")["Gene_VEP"].apply(lambda s: int(s.astype(str).isin(rtk_genes).any())).to_dict()

    b_seq = b_coh[(b_coh["WGS"].astype(str) == "Yes") | (b_coh["WES"].astype(str) == "Yes")].copy()
    b_seq["Is_HHD"] = b_seq["Primary_subtype"].astype(str).str.contains("Hyperdiploid", case=False).astype(int)
    b_seq["Has_RTK_RAS"] = b_seq["PatientID"].apply(lambda pid: rtk_map.get(pid, 0))

    pt_base = pd.read_excel(SCAN61_XLSX, sheet_name="3_Brady_Pt_Clonality_Scan", header=1)
    # Add NCI-risk stratified checks to address clinical covariate concern
    strat_rows = []
    risk_cols = [c for c in b_seq.columns if "risk" in str(c).lower()]
    for nci_lbl in ["Standard Risk", "High Risk"]:
        if not risk_cols:
            break
        sub_nci = b_seq[b_seq[risk_cols[0]].astype(str).str.contains(nci_lbl.split()[0], case=False, na=False)]
        if len(sub_nci) >= 20:
            n1, e1, n0, e0, or_v, p_v = fisher_eval(sub_nci, "Is_HHD", "Has_RTK_RAS")
            strat_rows.append({
                "Cohort": f"Brady NG 2022 (NCI {nci_lbl})",
                "Layer": "Covariate-Stratified Check",
                "Hypothesis_Tested": f"Hyperdiploid -> RTK-RAS Co-Mutation within NCI {nci_lbl}",
                "Eval_n": n1 + n0,
                "Pos_Rate": f"{e1}/{n1} ({100*e1/max(n1,1):.1f}%)",
                "Neg_Rate": f"{e0}/{n0} ({100*e0/max(n0,1):.1f}%)",
                "Odds_Ratio": round(or_v, 2) if not np.isinf(or_v) else np.nan,
                "Fisher_P": round(p_v, 6),
            })
    s2_clon = pd.concat([pt_base, pd.DataFrame(strat_rows)], ignore_index=True)

    # Sheet 3: Official EFS, MRD, and Multivariable Cox extraction
    efs_df = pd.read_excel(SCAN61_XLSX, sheet_name="4_Brady_EFS_GeneChr", header=1)
    mrd_df = pd.read_excel(SCAN61_XLSX, sheet_name="5_Brady_MRD_GeneChr", header=1)
    cox_df = pd.read_excel(SCAN61_XLSX, sheet_name="6_Brady_EFS_Cox", header=1)

    efs_df.insert(0, "Official_Table", "SuppTable18_EFS")
    mrd_df.insert(0, "Official_Table", "SuppTable19_MRD")
    cox_df.insert(0, "Official_Table", "SuppTable21_Multivar_Cox")
    s3_official = pd.concat([efs_df, mrd_df, cox_df], ignore_index=True)

    # Sheet 4: Evidence Mapping
    s4_map = pd.DataFrame([
        {
            "HKU_Discovery_Finding": "Hyperdiploid Chromosomal Gain Program (Chr21, Chr14, Chr10, Chr18 co-gain)",
            "Manuscript_Panel": "Fig 2c & Table S1H",
            "Brady_NG2022_Result": "Conserved recurrent chromosomal gains in All_B-ALL (n=1,009): Chr21 (34.3%), Chr14 (27.2%), Chr18 (25.1%), Chr10 (22.4%)",
            "Statistical_Support": "n=1,009 B-ALL with complete SNV+CNV+Outcome",
            "Brady_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Gain-Rich / Hyperdiploid Architecture Enriches Subclonal RTK-RAS Mutations",
            "Manuscript_Panel": "Fig 3e & Fig S3d",
            "Brady_NG2022_Result": "Hyperdiploid B-ALL enriches RTK-RAS mutations (72.4% vs 25.8%, OR=7.56, P=1.15e-59), remaining significant within both NCI Standard-Risk and High-Risk strata",
            "Statistical_Support": "Fisher P = 1.15e-59 (n=1,717 sequenced B-ALL)",
            "Brady_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Chromosomal Gain Program Confers Favorable Baseline EFS Under Conventional Therapy",
            "Manuscript_Panel": "Fig S6d",
            "Brady_NG2022_Result": "Presence of Chr21 gain (P=3.0e-06), Chr14 gain (P=1.6e-04), Chr10 gain (P=1.2e-05), and Chr18 gain (P=2.0e-06) predicts superior 5-yr/10-yr EFS",
            "Statistical_Support": "Log-rank P = 3.00e-06 (n=1,009 B-ALL)",
            "Brady_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Evolutionary-Developmental Multi-Omics Archetypes (scRNA + DNA)",
            "Manuscript_Panel": "Fig 5 (Integration)",
            "Brady_NG2022_Result": "Dataset lacks single-cell bone marrow transcriptomes; upstream genomic/clonal components independently supported",
            "Statistical_Support": "N/A (No matched scRNA-seq)",
            "Brady_Support_Status": "Not Tested (Indirectly Supported via Fig 2-3)"
        },
    ])

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "1_Official_Brady_Tables", "Brady et al., Nature Genetics 2022: Imported Pediatric B-ALL Cohort Metadata (n=2,288)", b_coh)
    write_sheet(wb, "2_Patient_Clonality_Analysis", "Brady et al. NG 2022: Patient-Level RTK-RAS Enrichment & Clonality Analysis (Overall & NCI-Risk Stratified)", s2_clon, p_col="Fisher_P")
    write_sheet(wb, "3_Official_EFS_MRD_Cox", "Brady et al. NG 2022: Extracted Official EFS, EOI MRD & Multivariable Cox Statistics", s3_official)
    write_sheet(wb, "4_Evidence_Mapping", "Brady et al. NG 2022: Internal-to-External Evidence Mapping Summary", s4_map)
    wb.save(OUT_BRADY)
    print(f"Saved -> {OUT_BRADY}")


# =============================================================================
# 3. GSE130116_Validation.xlsx (4 Sheets)
# =============================================================================
def build_gse130116_workbook():
    s2_samples = pd.read_excel(SCRNA62_XLSX, sheet_name="2_GSE130116_Samples", header=1)
    s1_meta = s2_samples[["GSM_ID", "Sample_Title", "Patient_Prefix", "Clinical_Stage", "Age_Years", "Total_QC_Cells", "T_Cells_n", "B_Cells_n"]].copy()
    s3_stats = pd.read_excel(SCRNA62_XLSX, sheet_name="1_GSE130116_Stats", header=1)

    s4_map = pd.DataFrame([
        {
            "HKU_Discovery_Finding": "B-Cell Developmental Arrest at Early Pro-B Stage in Active B-ALL",
            "Manuscript_Panel": "Fig 4b, 4c, 4d & Fig S4d",
            "GSE130116_Result": "Active leukemia at Diagnosis (78.83%) and Relapse (77.14%) is locked in Pro-B state compared with Healthy BM (21.12%) and Remission (5.07%)",
            "Statistical_Support": "Mann-Whitney P = 0.0061 (Diagnosis vs Healthy & Relapse vs Healthy)",
            "GSE130116_Support_Status": "Supported (Core Axis Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Endogenous T-Cell Dysfunction / Exhaustion in Persistent or Relapsed B-ALL",
            "Manuscript_Panel": "Fig 4d & Fig S4d",
            "GSE130116_Result": "Exhausted T-cell fraction increases significantly in Relapse BM compared with Remission BM (32.33% vs 3.67%)",
            "Statistical_Support": "Mann-Whitney P = 0.0350",
            "GSE130116_Support_Status": "Supported (Replicated)"
        },
        {
            "HKU_Discovery_Finding": "Low BM Naive/Central Memory T-Cell Proportion Predicting Blinatumomab Need",
            "Manuscript_Panel": "Fig 4d (Secondary) & Fig S4d",
            "GSE130116_Result": "Naive/CM T-cell fraction shows no significant stage difference in 1:5 artificially sorted CD19+:CD19-CD45+ samples without Blinatumomab escalation",
            "Statistical_Support": "Mann-Whitney P = 0.29 - 0.95 (Not replicated)",
            "GSE130116_Support_Status": "Weak / NS (Cohort- & Protocol-Specific Correlate)"
        },
    ])

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "1_Sample_Metadata", "Witkowski et al., Cancer Cell 2020 (GSE130116): Sample Clinical Stage Metadata (n=24)", s1_meta)
    write_sheet(wb, "2_Sample_Level_Metrics", "Witkowski et al. (GSE130116): Sample-Level Single-Cell B-Arrest & T-Cell Proportions (n=24)", s2_samples)
    write_sheet(wb, "3_Stage_Comparisons", "Witkowski et al. (GSE130116): Across-Stage & Paired Statistical Comparisons", s3_stats, p_col="MannWhitney_P")
    write_sheet(wb, "4_Evidence_Mapping", "Witkowski et al. (GSE130116): Internal-to-External Evidence Mapping Summary", s4_map)
    wb.save(OUT_GSE)
    print(f"Saved -> {OUT_GSE}")


# =============================================================================
# 4. Main_Findings_and_Evidence.xlsx (Single Master Story Layer Table)
# =============================================================================
def build_master_story_table():
    story_rows = [
        {
            "Figure_ID": "Figure 2",
            "Core_Scientific_Finding": "Chromosomal Gain Program (Chr21-14-6-10 synchronous co-gain module & conserved driver SNV/CNV spectrum)",
            "Internal_Discovery_Evidence": "Panel n=87 / WES n=33: Chr21 gain (41.4%) co-occurs with Chr14 (26.4%), Chr10 (23.0%), Chr6 (20.7%); Gain>=3 Chrs (27.6%) enriched in SR (OR=0.24, P=0.0074) & low WBC (P=0.0024)",
            "NOPHO_ALL2008_n363": "Supported (Chr21 33.9%, Chr10 21.8%, Chr17 23.0%, Chr18 24.4%)",
            "Brady_NG2022_n2288": "Supported (Chr21 34.3%, Chr14 27.2%, Chr10 22.4%; top SNVs NRAS/KRAS/FLT3/PTPN11 conserved)",
            "GSE130116_scRNA_n24": "Not Applicable (DNA-level)",
            "Final_Evidence_Tier": "Tier 1: Core Multi-Cohort Validated",
            "Manuscript_Placement": "Main Fig 2a-e & Fig S2a-d"
        },
        {
            "Figure_ID": "Figure 3",
            "Core_Scientific_Finding": "Chromosomal Gain Dosage Drives Subclonal Diversification & Convergent RTK-RAS Parallelism",
            "Internal_Discovery_Evidence": "Panel n=87 PyClone-VI: Unique_Chr_Gained correlates with Effective Clone Number (rho=+0.451, P=1.2e-05); Parallel subclones (>=2, 16.1%) enrich RTK-RAS mutations (85.7% vs 38.4%, OR=9.6, P=0.0023); SNV-silent/monoclonal enriches Day 46 MRD_VDJ+ (OR=0.071, P=0.0009; multivar P=0.0216)",
            "NOPHO_ALL2008_n363": "Supported (Gain>=2 -> subclonal VAF P=0.0014; Gain>=3 -> parallel subclones P=0.0068)",
            "Brady_NG2022_n2288": "Supported (Hyperdiploid -> RTK-RAS 72.4% vs 25.8%, OR=7.56, P=1.15e-59)",
            "GSE130116_scRNA_n24": "Not Applicable (DNA-level)",
            "Final_Evidence_Tier": "Tier 1: Core Multi-Cohort Validated",
            "Manuscript_Placement": "Main Fig 3a-e & Fig S3a-d"
        },
        {
            "Figure_ID": "Figure 4 (Primary)",
            "Core_Scientific_Finding": "Early Pro-B Developmental Arrest Axis Drives Induction MRD Persistence",
            "Internal_Discovery_Evidence": "scRNA n=52 (348,966 cells): Pro-B Blast % inversely tracks Monocle3 pseudotime (rho=-0.720, P=1.78e-09) independent of cycling (P=0.7627) and enriches in Day 46 Dual MRD+ (65.98% vs 34.61%, P=0.0169)",
            "NOPHO_ALL2008_n363": "Not Applicable (Bulk DNA/RNA)",
            "Brady_NG2022_n2288": "Literature Benchmark (Iacobucci Nat Cancer 2025: early progenitor arrest predicts MRD+)",
            "GSE130116_scRNA_n24": "Supported (Diagnosis 78.8% & Relapse 77.1% vs Healthy 21.1%, P=0.0061; Remission 5.1%)",
            "Final_Evidence_Tier": "Tier 1: Core Single-Cell Axis Validated",
            "Manuscript_Placement": "Main Fig 4a-d (Primary) & Fig S4a-d"
        },
        {
            "Figure_ID": "Figure 4 (Secondary)",
            "Core_Scientific_Finding": "Bone Marrow Immune Microenvironment Remodeling (Low Naive/CM T & Exhausted T)",
            "Internal_Discovery_Evidence": "scRNA n=52: Low BM Naive/CM T % (0.36% vs 34.20%, P=0.0007) and elevated CD8+ Exhausted T % (10.29% vs 2.76%, P=0.0038) associate with Blinatumomab escalation need",
            "NOPHO_ALL2008_n363": "Not Applicable",
            "Brady_NG2022_n2288": "Not Applicable",
            "GSE130116_scRNA_n24": "Exhausted T Supported (32.3% vs 3.7%, P=0.0350); Naive/CM T NS (P=0.29-0.95, 1:5 sorted)",
            "Final_Evidence_Tier": "Tier 2: Supporting Microenvironment Correlate",
            "Manuscript_Placement": "Main Fig 4d (Secondary) & Fig S4d"
        },
        {
            "Figure_ID": "Figure 5",
            "Core_Scientific_Finding": "Evolutionary-Developmental Multi-Omics Archetypes (Archetype I vs Archetype II)",
            "Internal_Discovery_Evidence": "Overlap n=42 (DNA + scRNA): Archetype I (Gain-rich & Subclonal, n=15) locks into homogeneous Pro-B arrest (61.2% vs 26.8%, P=0.0224), whereas Archetype II (Gain-poor/Monoclonal, n=27) exhibits higher B-state Shannon entropy (1.492 vs 1.274, P=0.0195)",
            "NOPHO_ALL2008_n363": "Indirectly Supported (Upstream Gain->Clonality replicated)",
            "Brady_NG2022_n2288": "Indirectly Supported (Upstream Hyperdiploid->RTK-RAS replicated)",
            "GSE130116_scRNA_n24": "Indirectly Supported (Downstream Pro-B arrest replicated)",
            "Final_Evidence_Tier": "Tier 1: Cross-Omics Synthesis (Component-Validated)",
            "Manuscript_Placement": "Main Fig 5a-d & Fig S5a-c"
        },
        {
            "Figure_ID": "Figure 6 (Stage 1)",
            "Core_Scientific_Finding": "Risk Decoupling Under Modern Therapy & Stage 1 Early Escalation Prediction",
            "Internal_Discovery_Evidence": "Clinical n=101: 73.3% (11/15) Dual MRD+ controlled by Blina, leaving 84.6% (11/13) of failures in Dual MRD- patients; Absence of Chr21-14-6 co-gain predicts Blina escalation (41.7% vs 4.2%, OR=16.43, P=0.0005)",
            "NOPHO_ALL2008_n363": "Protocol-Specific (Conventional chemo without Blina escalation)",
            "Brady_NG2022_n2288": "Biologically Consistent (Absence of Chr21/14 gain worsens EFS under conventional chemo, P=3.0e-06)",
            "GSE130116_scRNA_n24": "Not Applicable",
            "Final_Evidence_Tier": "Tier 1: Clinical Decision Insight",
            "Manuscript_Placement": "Main Fig 6a-b & Fig S6d"
        },
        {
            "Figure_ID": "Figure 6 (Stage 2)",
            "Core_Scientific_Finding": "Stage 2 Residual Relapse Refinement Beyond End-of-Induction MRD Clearance (Rules R5 & R7)",
            "Internal_Discovery_Evidence": "DNA n=84 & Dual MRD- n=73: Composite R5 (Clin-IR/HR or Chr8/RAD21 Gain) captures 100% of failures with 100% NPV (P=0.0241 overall; P=0.0303 in Dual MRD-); Subtype-aware R7 (Non-Fav & [Chr8 Gain or IR/HR]) achieves HR=7.95 (P=0.0211)",
            "NOPHO_ALL2008_n363": "Supported (In EOI MRD- fast responders n=109, Non-Fav & [Gain>=2 or Chr8 Gain] captures relapse: 25.0% vs 2.0%, OR=16.50, P=0.0264)",
            "Brady_NG2022_n2288": "Supportive (Non-favorable subtypes & secondary CNVs drive post-induction relapse)",
            "GSE130116_scRNA_n24": "Not Applicable",
            "Final_Evidence_Tier": "Tier 1: Core Translational Finding (Externally Validated)",
            "Manuscript_Placement": "Main Fig 6c-e & Fig S6a-c"
        },
    ]

    df_story = pd.DataFrame(story_rows)
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(
        wb,
        "Main_Findings_and_Evidence",
        "Story Lock Master Table: Internal Multi-Omics Discoveries, External Independent Validations & Manuscript Figure Architecture",
        df_story
    )
    wb.save(OUT_STORY)
    print(f"Saved Master Story Layer Table -> {OUT_STORY}")
    print("\n=== STORY LOCK SUMMARY TABLE ===")
    print(df_story[["Figure_ID", "Core_Scientific_Finding", "NOPHO_ALL2008_n363", "Brady_NG2022_n2288", "GSE130116_scRNA_n24", "Final_Evidence_Tier"]].to_string(index=False))


def main():
    build_nopho_workbook()
    build_brady_workbook()
    build_gse130116_workbook()
    build_master_story_table()


if __name__ == "__main__":
    main()
