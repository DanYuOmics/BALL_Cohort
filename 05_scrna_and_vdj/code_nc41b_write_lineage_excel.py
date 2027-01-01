#!/usr/bin/env python3
# Step 27B (code_nc41b): Build Supplementary_Data_scRNA_Lineage_Annotation_and_Trajectory.xlsx
# Writes currently completed sheets (1, 2, 4, 5, 7, 8) using unified Navy-blue / Slate-blue / Zebra formatting.

import os
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

base_dir = "/data/BALL_processed/NC_revision_1st"
traj_dir = os.path.join(base_dir, "scRNA_Lineage_Trajectory_Audit")
out_xlsx = os.path.join(base_dir, "Supplementary_Data_scRNA_Lineage_Annotation_and_Trajectory.xlsx")

candidate_sheets = [
    ("1_B_Lineage_37Clusters_Annot",  "Sheet1_B_Lineage_37Clusters_Annotation.tsv",     "Table S1. Curated B-Lineage Developmental Maturation Annotation Across 37 Re-Harmony Clusters (n = 269,906 Cells, 52 Patients)"),
    ("2_B_Lineage_Canonical_Marker",  "Sheet2_B_Lineage_Canonical_Marker_Matrix.tsv",   "Table S2. Mean Log-Normalized Expression of Canonical B-Cell Maturation & Proliferation Markers Across 37 B-Lineage Clusters"),
    ("3_B_Lineage_Trajectory_Summary","Sheet3_B_Lineage_Trajectory_Summary.tsv",        "Table S3. Pseudotime Trajectory Summary Across B-Lineage Developmental Maturation States"),
    ("4_T_Cells_12Clusters_Annotation","Sheet4_T_Cells_12Clusters_Annotation.tsv",      "Table S4. Curated T-Cell Subtype Annotation Across 12 Re-Harmony Clusters (n = 34,707 Cells, 52 Patients)"),
    ("5_T_Cells_Canonical_Marker",    "Sheet5_T_Cells_Canonical_Marker_Matrix.tsv",     "Table S5. Mean Log-Normalized Expression of Canonical T-Cell Subtype & Exhaustion Markers Across 12 T-Cell Clusters"),
    ("6_T_Lineage_Trajectory_Summary","Sheet6_T_Lineage_Trajectory_Summary.tsv",        "Table S6. Pseudotime Trajectory Summary Across T-Cell Differentiation & Activation States"),
    ("7_NK_Cells_7Clusters_Annotation","Sheet7_NK_Cells_7Clusters_Annotation.tsv",      "Table S7. Curated NK-Cell Subtype Annotation Across 7 Re-Harmony Clusters (n = 2,568 Cells, 52 Patients)"),
    ("8_NK_Cells_Canonical_Marker",   "Sheet8_NK_Cells_Canonical_Marker_Matrix.tsv",    "Table S8. Mean Log-Normalized Expression of Canonical NK-Cell Cytotoxic & Regulatory Markers Across 7 NK-Cell Clusters"),
    ("9_NK_Lineage_Trajectory_Summary","Sheet9_NK_Lineage_Trajectory_Summary.tsv",      "Table S9. Pseudotime Trajectory Summary Across NK-Cell Maturation & Cytolytic States"),
    ("10_Trajectory_Robustness",      "Sheet10_Trajectory_Robustness.tsv",            "Table S10. Multi-Lineage Trajectory Robustness Audit Across Root Selections, Subsampling, and Cell-Cycle Perturbations"),
    ("11_Public_scRNA_Validation",    "Sheet11_Public_scRNA_Validation.tsv",          "Table S11. External Public Pediatric B-ALL scRNA-seq Cohort Validation of Lineage Architecture & Maturation Arrest"),
]

wb = openpyxl.Workbook()
wb.remove(wb.active)

navy_fill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
header_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
zebra_fill = PatternFill(start_color="F7F9FC", end_color="F7F9FC", fill_type="solid")
white_fill = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
ambig_fill = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")

title_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
header_font = Font(name="Calibri", size=10, bold=True, color="1B365D")
data_font = Font(name="Calibri", size=10, bold=False, color="111827")

thin_side = Side(style="thin", color="D1D5DB")
header_bottom = Side(style="medium", color="1B365D")
cell_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)
header_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=header_bottom)

written_sheets = []
for sheet_name, tsv_file, title_text in candidate_sheets:
    tsv_path = os.path.join(traj_dir, tsv_file)
    if not os.path.exists(tsv_path):
        continue
    df = pd.read_csv(tsv_path, sep="\t")
    safe_name = sheet_name[:31]
    ws = wb.create_sheet(title=safe_name)
    ws.views.sheetView[0].showGridLines = True

    ncols = len(df.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c_title = ws.cell(row=1, column=1, value=title_text)
    c_title.font = title_font
    c_title.fill = navy_fill
    c_title.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 26

    ws.row_dimensions[2].height = 24
    for col_idx, col_name in enumerate(df.columns, start=1):
        cell = ws.cell(row=2, column=col_idx, value=str(col_name))
        cell.font = header_font
        cell.fill = header_fill
        cell.border = header_border
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    for row_idx, row_vals in enumerate(df.itertuples(index=False), start=3):
        ws.row_dimensions[row_idx].height = 19
        row_str = " ".join([str(v) for v in row_vals if pd.notna(v)])
        is_ambig = ("Ambiguous" in row_str) or ("Minor_Microcluster" in row_str)
        base_fill = ambig_fill if is_ambig else (zebra_fill if row_idx % 2 == 1 else white_fill)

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
                elif "Entropy" in col_name or "Rho" in col_name or "Cor" in col_name:
                    cell.number_format = "0.0000"
                elif "Marker" in safe_name:
                    cell.number_format = "0.000"
                else:
                    cell.number_format = "0.00"
            else:
                cell.value = str(val)
                if str(col_name) in ["Cluster", "Annotation_Confidence", "Lineage"]:
                    cell.alignment = Alignment(horizontal="center", vertical="center")
                else:
                    cell.alignment = Alignment(horizontal="left", vertical="center")

    for col_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(col_idx)
        max_len = max([len(str(col_name))] + [len(str(v)) for v in df[col_name].dropna().head(60)])
        ws.column_dimensions[col_letter].width = min(max(max_len + 4, 11), 54)

    ws.freeze_panes = "B3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df) + 2}"
    written_sheets.append(safe_name)

wb.save(out_xlsx)
print(f"Successfully built formatted workbook ({len(written_sheets)} sheets: {written_sheets}) -> {out_xlsx}")
