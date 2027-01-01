#!/usr/bin/env python3
"""
Step NC-11: Export Standardized Multi-Sheet Excel Workbook for Supplementary Data
Formatting Standard: Deep Navy Title Banner + Slate-Blue Header + Zebra Striping + Number Alignment + Freeze & AutoFilter
Note: Post-GATK filtering funnel starts directly from GATK4 FilterMutectCalls PASS (incorporating Orientation & Contamination QC).
"""

import os
import pandas as pd
import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT_DIR = "/data/BALL_processed/NC_revision_1st"
XLSX_OUT = os.path.join(OUT_DIR, "Supplementary_Data_Genomics_QC_and_CrossPlatform_Validation.xlsx")

# 1. Load finalized Panel & WES datasets
panel_vars = pd.read_csv(os.path.join(OUT_DIR, "panel_somatic_variants_final_qc.tsv"), sep="\t")
panel_funnel_raw = pd.read_csv(os.path.join(OUT_DIR, "panel_filtering_funnel_stats.tsv"), sep="\t")
panel_cont = pd.read_csv(os.path.join(OUT_DIR, "panel_contamination_summary.tsv"), sep="\t")

gene_col = "Gene.refGene" if "Gene.refGene" in panel_vars.columns else "Hugo_Symbol"
p_agg = (
    panel_vars.groupby("Patient_ID")
    .agg(
        Panel_Mutation_Count=("Patient_ID", "count"),
        Mutated_Genes=(gene_col, lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
    )
    .reset_index()
)
panel_pts = panel_cont[["Patient_ID"]].merge(p_agg, on="Patient_ID", how="left")
panel_pts["Panel_Mutation_Count"] = panel_pts["Panel_Mutation_Count"].fillna(0).astype(int)
panel_pts["Mutated_Genes"] = panel_pts["Mutated_Genes"].fillna("-")
panel_pts = panel_pts.sort_values(["Panel_Mutation_Count", "Patient_ID"], ascending=[False, True]).reset_index(drop=True)

wes_vars = pd.read_csv(os.path.join(OUT_DIR, "wes_somatic_variants_high_confidence_exome.tsv"), sep="\t", low_memory=False)
wes_pts = pd.read_csv(os.path.join(OUT_DIR, "wes_patient_mutation_counts.tsv"), sep="\t")
wes_funnel_raw = pd.read_csv(os.path.join(OUT_DIR, "wes_filtering_funnel_stats.tsv"), sep="\t")
conc_df = pd.read_csv(os.path.join(OUT_DIR, "wes_vs_panel_concordance_summary.tsv"), sep="\t")

# 2. Harmonize Post-GATK Filtering Funnel across Paired Panel (n=87) and Tumor-Only WES (n=33)
p_fun = pd.DataFrame()
p_fun["Cohort"] = ["Paired_Panel (n=87)"] * len(panel_funnel_raw)
p_fun["Step"] = [f"Step {i}" for i in range(1, len(panel_funnel_raw) + 1)]
p_fun["Filter_Stage"] = panel_funnel_raw["Filter_Stage"].astype(str)
p_fun["Filtering_Criteria"] = panel_funnel_raw["Filtering_Criteria"].astype(str)
p_fun["Retained_Variants"] = panel_funnel_raw["Retained_Variants"].astype(int)
p_fun["Removed_From_Previous_Step"] = (p_fun["Retained_Variants"].shift(1) - p_fun["Retained_Variants"]).fillna(0).astype(int)
p_fun["Pct_Removed_From_Previous"] = (
    p_fun["Removed_From_Previous_Step"] / p_fun["Retained_Variants"].shift(1) * 100.0
).fillna(0.0).round(2)
p_fun["Samples_with_Variants"] = panel_funnel_raw["Samples_with_Variants"].astype(int)

WES_CRITERIA_MAP = {
    "GATK4_FilterMutectCalls_PASS": "Tumor-Only Mutect2 + PoN + Orientation & Contamination QC (FILTER == PASS)",
    "Germline_Exclusion_PopMax_and_dbSNP": "ExAC PopMax_AF <= 0.0001 & Mutect2 POPAF; dbSNP rsIDs removed unless ClinVar Pathogenic",
    "Asymmetric_SNV_Indel_Depth_VAF_Tn5": "SNV: DP >= 30, Alt >= 10, VAF >= 10%; Indel: <= 3 bp (unless ClinVar Pathogenic), Tn5 6-mer stripped, DP >= 40, Alt >= 15, VAF >= 20%",
    "Recurrent_Site_Artifact_Removal": "Cohort recurrent identical genomic site (>= 3 patients) removed unless ClinVar Pathogenic",
    "Functional_Coding_NonSynonymous": "Exonic non-synonymous SNV, frameshift/nonframeshift indel, stopgain/stoploss/startloss, or splicing",
    "Deleterious_LoF_CADD15_ClinVar_Tier1_Exome": "LoF/Indel, CADD_phred >= 15, or ClinVar Pathogenic (Tier 1 High-Confidence Exome Set)",
    "Panel_Target_BED_Tier2_Overlap": "Mapped to 243-gene targeted panel hg38 capture BED intervals (Tier 2 Cross-Platform Comparison Set)",
}

w_sub = wes_funnel_raw[
    ~wes_funnel_raw["Filtering_Step"].str.contains("Step_0_Raw|Contamination", case=False, regex=True)
].copy().reset_index(drop=True)

w_stages = [s.split("_", 2)[2] if s.startswith("Step_") else s for s in w_sub["Filtering_Step"]]
w_fun = pd.DataFrame()
w_fun["Cohort"] = ["Tumor_Only_WES (n=33)"] * len(w_sub)
w_fun["Step"] = [f"Step {i}" for i in range(1, len(w_sub) + 1)]
w_fun["Filter_Stage"] = w_stages
w_fun["Filtering_Criteria"] = [WES_CRITERIA_MAP.get(st, st) for st in w_stages]
w_fun["Retained_Variants"] = w_sub["Retained_Variants"].astype(int)
w_fun["Removed_From_Previous_Step"] = (w_fun["Retained_Variants"].shift(1) - w_fun["Retained_Variants"]).fillna(0).astype(int)
w_fun["Pct_Removed_From_Previous"] = (
    w_fun["Removed_From_Previous_Step"] / w_fun["Retained_Variants"].shift(1) * 100.0
).fillna(0.0).round(2)
w_fun["Samples_with_Variants"] = w_sub["Retained_Patients"].astype(int)

combined_funnel = pd.concat([p_fun, w_fun], ignore_index=True)

# 3. Styling definitions (Deep Navy Title Banner + Slate-Blue Header + Zebra Striping)
NAVY_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
HEADER_FILL = PatternFill(start_color="4A6FA5", end_color="4A6FA5", fill_type="solid")
ZEBRA_FILL = PatternFill(start_color="F4F7FA", end_color="F4F7FA", fill_type="solid")
WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")

TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
BODY_FONT = Font(name="Calibri", size=10, bold=False, color="1F2937")
THIN_SIDE = Side(border_style="thin", color="D1D5DB")
CELL_BORDER = Border(left=THIN_SIDE, right=THIN_SIDE, top=THIN_SIDE, bottom=THIN_SIDE)

wb = Workbook()
wb.remove(wb.active)

def write_styled_sheet(wb, sheet_name, title_text, df):
    ws = wb.create_sheet(title=sheet_name)
    ncols = len(df.columns)

    # Row 1: Deep Navy Title Banner
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    title_cell = ws.cell(row=1, column=1, value=title_text)
    title_cell.font = TITLE_FONT
    title_cell.fill = NAVY_FILL
    title_cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 26

    # Row 2: Slate-Blue Header
    ws.row_dimensions[2].height = 22
    for c_idx, col_name in enumerate(df.columns, start=1):
        cell = ws.cell(row=2, column=c_idx, value=str(col_name))
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = CELL_BORDER

    # Rows 3+: Data rows with zebra striping & numeric alignment
    for r_idx, row in enumerate(df.itertuples(index=False), start=3):
        ws.row_dimensions[r_idx].height = 19
        fill = ZEBRA_FILL if r_idx % 2 == 1 else WHITE_FILL
        for c_idx, val in enumerate(row, start=1):
            col_name = str(df.columns[c_idx - 1]).lower()
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.font = BODY_FONT
            cell.fill = fill
            cell.border = CELL_BORDER

            if pd.isna(val):
                cell.value = "."
                cell.alignment = Alignment(horizontal="center", vertical="center")
            elif isinstance(val, (int, np.integer)):
                cell.value = int(val)
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(val, (float, np.floating)):
                cell.value = float(val)
                if any(k in col_name for k in ["vaf", "af", "contamination", "error"]):
                    cell.number_format = "0.0000"
                elif "pct" in col_name or "%" in col_name:
                    cell.number_format = "0.00"
                else:
                    cell.number_format = "#,##0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.value = str(val)
                cell.alignment = Alignment(horizontal="left", vertical="center")

    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df) + 2}"

    for c_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(c_idx)
        sample_vals = [str(x) for x in df.iloc[:100, c_idx - 1].tolist()]
        max_len = max([len(str(col_name))] + [len(s) for s in sample_vals])
        ws.column_dimensions[col_letter].width = min(max(max_len + 4, 12), 48)

    print(f"  -> Sheet '{sheet_name}': {len(df):,} rows x {ncols} cols")

print("=== Exporting Standardized 6-Sheet Supplementary Data Workbook ===")
write_styled_sheet(
    wb,
    "1_Panel87_Variants",
    f"Table S1A. High-Confidence Somatic Variants in Paired Tumor-Normal Targeted Panel Cohort (n = {len(panel_pts)} Patients, {len(panel_vars):,} Variants)",
    panel_vars,
)
write_styled_sheet(
    wb,
    "2_Panel87_Patient_Counts",
    f"Table S1B. Per-Patient Somatic Mutation Burden in Paired Targeted Panel Cohort (n = {len(panel_pts)} Patients)",
    panel_pts,
)
write_styled_sheet(
    wb,
    "3_WES33_HighConf_Variants",
    f"Table S2A. High-Confidence Somatic Exome Variants in Tumor-Only WES Validation Cohort (n = {len(wes_pts)} Patients, {len(wes_vars):,} Variants)",
    wes_vars,
)
write_styled_sheet(
    wb,
    "4_WES33_Patient_Burden",
    f"Table S2B. Per-Patient Exome Somatic Mutation Burden in Tumor-Only WES Cohort (n = {len(wes_pts)} Patients)",
    wes_pts,
)
write_styled_sheet(
    wb,
    "5_PostGATK_Filtering_Funnel",
    "Table S3. Stepwise Post-GATK4 Somatic Variant Filtering Funnel for Paired Panel (n = 87) and Tumor-Only WES (n = 33)",
    combined_funnel,
)
write_styled_sheet(
    wb,
    "6_CrossPlatform_Concordance",
    f"Table S4. Cross-Platform Driver Mutation Frequency Comparison ({len(panel_pts)} Paired Panel vs. {len(wes_pts)} Tumor-Only WES in Target BED)",
    conc_df,
)

wb.save(XLSX_OUT)
print(f"\nDone! Saved to: {XLSX_OUT} ({os.path.getsize(XLSX_OUT) / 1024:.1f} KB)")
print("\n=== Preview of Sheet 5 (Post-GATK Filtering Funnel) ===")
print(combined_funnel[["Cohort", "Step", "Filter_Stage", "Retained_Variants", "Removed_From_Previous_Step", "Pct_Removed_From_Previous", "Samples_with_Variants"]].to_string(index=False))
