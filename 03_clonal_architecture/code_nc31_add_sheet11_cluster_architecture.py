#!/usr/bin/env python3
"""
Step 17 (code_nc31): Add Sheet 11 ('Cluster_Architecture_All87') to
'Supplementary_Data_PyClone_Clonal_Evolution_Panel87.xlsx'
- Reads directly from 'panel_87_clonal_architecture_full_scan.tsv'
- Summarizes full-cohort cluster topology metrics, pigeonhole-principle parallel branching
  status, and subclonal RTK-RAS pathway enrichment across all 87 Panel samples
- Applies standardized publication formatting (deep navy title banner, slate-blue header,
  zebra striping, decimal alignment, frozen panes, and auto-filter)
"""

import os
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
SCAN_TSV = os.path.join(BASE_DIR, "panel_87_clonal_architecture_full_scan.tsv")
PYCLONE_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_PyClone_Clonal_Evolution_Panel87.xlsx")

TITLE_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
SUBHEADER_FILL = PatternFill(start_color="D9E2EC", end_color="D9E2EC", fill_type="solid")
ZEBRA_FILL = PatternFill(start_color="F8FAFC", end_color="F8FAFC", fill_type="solid")
NOTE_FILL = PatternFill(start_color="F1F5F9", end_color="F1F5F9", fill_type="solid")
CALLOUT_FILL = PatternFill(start_color="FFFBEB", end_color="FFFBEB", fill_type="solid")

TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
CALLOUT_FONT = Font(name="Calibri", size=10, bold=False, color="78350F")
HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="102A43")
BODY_FONT = Font(name="Calibri", size=10, bold=False, color="102A43")
NOTE_FONT = Font(name="Calibri", size=9.5, italic=True, color="334E68")

THIN_GRAY = Side(border_style="thin", color="CBD5E1")
MED_NAVY = Side(border_style="medium", color="1B365D")
AMBER_SIDE = Side(border_style="medium", color="D97706")
CELL_BORDER = Border(left=THIN_GRAY, right=THIN_GRAY, top=THIN_GRAY, bottom=THIN_GRAY)
HEADER_BORDER = Border(left=THIN_GRAY, right=THIN_GRAY, top=MED_NAVY, bottom=MED_NAVY)
CALLOUT_BORDER = Border(left=AMBER_SIDE, right=THIN_GRAY, top=THIN_GRAY, bottom=THIN_GRAY)

ORDERED_COLS = [
    "Sample_ID",
    "WHO-HAEM5/ICC",
    "Estimated_Tumor_Purity",
    "Somatic_SNV_Count",
    "Total_Clusters",
    "Clonal_Clusters",
    "Subclonal_Clusters",
    "Truncal_SNV_Count",
    "Subclonal_SNV_Count",
    "Truncal_Mutation_Fraction",
    "Truncal_Cluster_CCF",
    "Max_Subclone_CCF",
    "Min_Subclone_CCF",
    "Sum_Subclone_CCFs",
    "CCF_Span",
    "Shannon_Diversity_Bits",
    "Architecture_Class",
    "Pigeonhole_Parallel_Status",
    "Subclonal_RAS_Pathway_Genes",
    "Chr21_Signature_Class",
    "CNV_Gain_Burden",
    "CNV_Loss_Burden",
    "Relapse_Status",
    "EFS_Month",
    "Cluster_CCF_Profile",
]

INT_COLS = {
    "Somatic_SNV_Count",
    "Total_Clusters",
    "Clonal_Clusters",
    "Subclonal_Clusters",
    "Truncal_SNV_Count",
    "Subclonal_SNV_Count",
    "CNV_Gain_Burden",
    "CNV_Loss_Burden",
}

FLOAT_4_COLS = {
    "Estimated_Tumor_Purity",
    "Truncal_Mutation_Fraction",
    "Truncal_Cluster_CCF",
    "Max_Subclone_CCF",
    "Min_Subclone_CCF",
    "Sum_Subclone_CCFs",
    "CCF_Span",
    "Shannon_Diversity_Bits",
}


def main():
    df = pd.read_csv(SCAN_TSV, sep="\t")
    df = df[ORDERED_COLS].copy()

    # Sort cleanly by Architecture_Class priority then Sample_ID
    arch_order = {
        "Multi_Subclone_Coexistence": 1,
        "Single_Subclone_Branch": 2,
        "Monoclonal_Truncal_Only": 3,
        "No_SNV_Detected": 4,
    }
    df["_sort_rank"] = df["Architecture_Class"].map(arch_order).fillna(9)
    df = df.sort_values(["_sort_rank", "Sample_ID"]).drop(columns=["_sort_rank"]).reset_index(drop=True)

    wb = openpyxl.load_workbook(PYCLONE_XLSX)
    sheet_name = "Cluster_Architecture_All87"
    if sheet_name in wb.sheetnames:
        del wb[sheet_name]

    ws = wb.create_sheet(title=sheet_name)
    n_cols = len(ORDERED_COLS)
    last_col_letter = get_column_letter(n_cols)

    # Row 1: Deep navy title banner
    ws.merge_cells(f"A1:{last_col_letter}1")
    ws["A1"] = "Full-Cohort Clonal Architecture & Pigeonhole-Principle Topology Scan Across Panel_87 (n = 87)"
    ws["A1"].font = TITLE_FONT
    ws["A1"].fill = TITLE_FILL
    ws["A1"].alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 28

    # Row 2: Methodological & statistical summary callout
    ws.merge_cells(f"A2:{last_col_letter}2")
    ws["A2"] = (
        "Topology Classification & Key Findings: Across all 87 Panel patients, 14 (16.1%) exhibited Multi-Subclone Coexistence (>=2 subclonal clusters with CCF < 0.85), "
        "30 (34.5%) Single-Subclone Branch, 20 (23.0%) Monoclonal Truncal-Only, and 23 (26.4%) No SNV Detected. By the pigeonhole principle, 3/14 multi-subclone cases "
        "(DDN23011622, DDN23019383, DDN24026291) mathematically require parallel branching (Sum_Subclone_CCFs > Truncal_CCF), whereas 11/14 remain compatible with linear or "
        "parallel evolution from single-timepoint targeted data. Multi-subclone coexistence is strongly enriched for parallel subclonal RTK-RAS pathway mutations "
        "(NRAS/KRAS/FLT3/PTPN11/BRAF: 12/14 [85.7%] vs. 15/73 [20.5%] in others, Fisher P = 5.92e-6; within SNV-positive n=64: 85.7% vs. 30.0%, P = 3.86e-4)."
    )
    ws["A2"].font = CALLOUT_FONT
    ws["A2"].fill = CALLOUT_FILL
    ws["A2"].border = CALLOUT_BORDER
    ws["A2"].alignment = Alignment(horizontal="left", vertical="center", wrap_text=True, indent=1)
    ws.row_dimensions[2].height = 46

    # Row 3: Slate-blue column headers
    ws.row_dimensions[3].height = 26
    for c_idx, col_name in enumerate(ORDERED_COLS, start=1):
        cell = ws.cell(row=3, column=c_idx, value=col_name)
        cell.font = HEADER_FONT
        cell.fill = SUBHEADER_FILL
        cell.border = HEADER_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    # Rows 4..90: Data rows
    for r_offset, row in df.iterrows():
        r_idx = r_offset + 4
        ws.row_dimensions[r_idx].height = 20
        for c_idx, col_name in enumerate(ORDERED_COLS, start=1):
            val = row[col_name]
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.font = Font(
                name="Calibri",
                size=10,
                bold=(col_name in {"Sample_ID", "Architecture_Class"} and row["Architecture_Class"] == "Multi_Subclone_Coexistence"),
                color="102A43",
            )
            cell.border = CELL_BORDER
            if r_offset % 2 == 1:
                cell.fill = ZEBRA_FILL

            if pd.isna(val):
                cell.value = None
                cell.alignment = Alignment(horizontal="center", vertical="center")
            elif col_name in INT_COLS:
                cell.value = int(val)
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif col_name in FLOAT_4_COLS:
                cell.value = float(val)
                cell.number_format = "0.0000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif col_name == "EFS_Month":
                cell.value = float(val)
                cell.number_format = "0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.value = str(val)
                cell.alignment = Alignment(
                    horizontal="center" if col_name == "Sample_ID" else "left",
                    vertical="center",
                    indent=0 if col_name == "Sample_ID" else 1,
                )

    # Footer note
    footer_row = len(df) + 5
    ws.merge_cells(f"A{footer_row}:{last_col_letter}{footer_row}")
    ws.cell(
        row=footer_row,
        column=1,
        value=(
            "Notes: Clonal clusters are defined as PyClone-VI Cluster_Mean_CCF >= 0.85 and subclonal clusters as Cluster_Mean_CCF < 0.85. "
            "Shannon_Diversity_Bits = -sum(p_i * log2(p_i)) where p_i = CCF_i / sum(CCF_j) across inferred clusters within each patient."
        ),
    )
    ws.cell(row=footer_row, column=1).font = NOTE_FONT
    ws.cell(row=footer_row, column=1).fill = NOTE_FILL
    ws.cell(row=footer_row, column=1).alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[footer_row].height = 24

    ws.freeze_panes = "B4"
    ws.auto_filter.ref = f"A3:{last_col_letter}{len(df) + 3}"

    col_widths = {
        "Sample_ID": 15,
        "WHO-HAEM5/ICC": 20,
        "Estimated_Tumor_Purity": 21,
        "Somatic_SNV_Count": 18,
        "Total_Clusters": 15,
        "Clonal_Clusters": 16,
        "Subclonal_Clusters": 18,
        "Truncal_SNV_Count": 18,
        "Subclonal_SNV_Count": 19,
        "Truncal_Mutation_Fraction": 23,
        "Truncal_Cluster_CCF": 19,
        "Max_Subclone_CCF": 18,
        "Min_Subclone_CCF": 18,
        "Sum_Subclone_CCFs": 19,
        "CCF_Span": 13,
        "Shannon_Diversity_Bits": 21,
        "Architecture_Class": 27,
        "Pigeonhole_Parallel_Status": 52,
        "Subclonal_RAS_Pathway_Genes": 26,
        "Chr21_Signature_Class": 40,
        "CNV_Gain_Burden": 17,
        "CNV_Loss_Burden": 17,
        "Relapse_Status": 16,
        "EFS_Month": 13,
        "Cluster_CCF_Profile": 68,
    }
    for c_idx, col_name in enumerate(ORDERED_COLS, start=1):
        ws.column_dimensions[get_column_letter(c_idx)].width = col_widths.get(col_name, 18)

    wb.save(PYCLONE_XLSX)
    print(f"Successfully added Sheet '{sheet_name}' (n={len(df)} rows) to '{PYCLONE_XLSX}'.")
    print("Workbook Sheets:", wb.sheetnames)


if __name__ == "__main__":
    main()
