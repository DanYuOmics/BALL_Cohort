#!/usr/bin/env python3
# Step 20B (code_nc34b): Build Supplementary_Data_scRNA_QC_CellState_and_PatientArchitecture.xlsx
# Formats the 5 objective QC foundation sheets (0, 1, 2, 5, 8) using the unified Navy/Slate-Blue/Zebra standard.

import os
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

base_dir = "/data/BALL_processed/NC_revision_1st"
audit_dir = os.path.join(base_dir, "scRNA_QC_Audit")
out_xlsx = os.path.join(base_dir, "Supplementary_Data_scRNA_QC_CellState_and_PatientArchitecture.xlsx")

sheets_spec = [
    (
        "0_scRNA_Filtering_Funnel",
        os.path.join(audit_dir, "Sheet0_scRNA_Filtering_Funnel.tsv"),
        "Table S0. Stepwise Quality Control & Cohort Eligibility Filtering Funnel for Pediatric B-ALL scRNA-seq (n = 53 Raw Samples -> 52 Included Patients)"
    ),
    (
        "1_scRNA_Cohort_and_QC",
        os.path.join(audit_dir, "Sheet1_scRNA_Cohort_and_QC.tsv"),
        "Table S1. Per-Sample Cohort Eligibility, Cell Filtering Yields, Sequencing Depth, and Clinical Subtype Linkage (n = 53 Screened Samples)"
    ),
    (
        "2_scRNA_Global_Integration_QC",
        os.path.join(audit_dir, "Sheet2_scRNA_Global_Integration_QC.tsv"),
        "Table S2. Global RPCA-Harmony Cluster Mixing, Normalized Patient Shannon Entropy, and Doublet Audit Across 36 Initial Clusters"
    ),
    (
        "5_scRNA_CellCycle_Architecture",
        os.path.join(audit_dir, "Sheet5_scRNA_CellCycle_Architecture.tsv"),
        "Table S5. Cell Cycle Phase Architecture (G1 / S / G2M) and Proliferative Cluster Identification Across Global scRNA-seq Clusters"
    ),
    (
        "8_scRNA_Cluster_Patient_Distribution",
        os.path.join(audit_dir, "Sheet8_scRNA_Cluster_Patient_Distribution.tsv"),
        "Table S8. Raw Cell Count Cross-Tabulation Matrix Across 36 Global Clusters and 53 Screened Bone Marrow Samples"
    ),
]

wb = openpyxl.Workbook()
wb.remove(wb.active)

navy_fill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
header_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
zebra_fill = PatternFill(start_color="F7F9FC", end_color="F7F9FC", fill_type="solid")
white_fill = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
exclude_fill = PatternFill(start_color="FCE4D6", end_color="FCE4D6", fill_type="solid")

title_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
header_font = Font(name="Calibri", size=10, bold=True, color="1B365D")
data_font = Font(name="Calibri", size=10, bold=False, color="111827")

thin_side = Side(style="thin", color="D1D5DB")
header_bottom = Side(style="medium", color="1B365D")
cell_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)
header_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=header_bottom)

for sheet_name, tsv_path, title_text in sheets_spec:
    df = pd.read_csv(tsv_path, sep="\t")
    ws = wb.create_sheet(title=sheet_name)
    ws.views.sheetView[0].showGridLines = True

    ncols = len(df.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c_title = ws.cell(row=1, column=1, value=title_text)
    c_title.font = title_font
    c_title.fill = navy_fill
    c_title.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 26

    # Header row (Row 2)
    ws.row_dimensions[2].height = 24
    for col_idx, col_name in enumerate(df.columns, start=1):
        cell = ws.cell(row=2, column=col_idx, value=str(col_name))
        cell.font = header_font
        cell.fill = header_fill
        cell.border = header_border
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    # Data rows (Row 3+)
    for row_idx, row_vals in enumerate(df.itertuples(index=False), start=3):
        ws.row_dimensions[row_idx].height = 19
        row_str = " ".join([str(v) for v in row_vals if pd.notna(v)])
        is_excluded = ("Excluded_" in row_str) or ("DDN24026856" in str(row_vals[0]))
        base_fill = exclude_fill if is_excluded else (zebra_fill if row_idx % 2 == 1 else white_fill)

        for col_idx, (col_name, val) in enumerate(zip(df.columns, row_vals), start=1):
            cell = ws.cell(row=row_idx, column=col_idx)
            cell.font = data_font
            cell.fill = base_fill
            cell.border = cell_border

            if pd.isna(val):
                cell.value = ""
                cell.alignment = Alignment(horizontal="center", vertical="center")
            elif isinstance(val, (int, float)) and not isinstance(val, bool):
                cell.value = val
                cell.alignment = Alignment(horizontal="right", vertical="center")
                if isinstance(val, int) or float(val).is_integer():
                    cell.value = int(val)
                    cell.number_format = "#,##0"
                elif "Entropy" in col_name:
                    cell.number_format = "0.0000"
                elif "Removed" in col_name and "Pct" in col_name:
                    cell.number_format = "0.000"
                else:
                    cell.number_format = "0.00"
            else:
                cell.value = str(val)
                if str(col_name) in ["Cluster", "Step_Order", "Cohort_Eligibility", "Relapse_Status", "Patient_Dominant_gt70_Flag"]:
                    cell.alignment = Alignment(horizontal="center", vertical="center")
                else:
                    cell.alignment = Alignment(horizontal="left", vertical="center")

    for col_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(col_idx)
        max_len = max([len(str(col_name))] + [len(str(v)) for v in df[col_name].dropna().head(60)])
        ws.column_dimensions[col_letter].width = min(max(max_len + 4, 11), 46)

    ws.freeze_panes = "B3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df) + 2}"

wb.save(out_xlsx)
print(f"Saved formatted QC foundation workbook ({len(wb.sheetnames)} sheets) -> {out_xlsx}")
