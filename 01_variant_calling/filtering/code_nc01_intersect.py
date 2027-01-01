#!/usr/bin/env python3
"""
Generate Target Region Reference Workbook for Targeted Gene Panel (242 Genes) and WES (IDT xGen Exome v2).

This script reads standard BED files for the 242-gene targeted sequencing panel (NLP.bed)
and the whole-exome capture kit (IDT.bed, hg19/GRCh37), computes exact base-pair overlaps,
annotates panel intervals with canonical gene symbols and functional categories, and exports
a formatted four-sheet Supplementary Data Excel workbook.

Input files (expected in './' or './data/'):
    - NLP.bed : 3-column BED file (chrom, start, end) for the targeted panel.
    - IDT.bed : 5-column BED file (chrom, start, end, feature, gene_symbol) for IDT xGen Exome v2.

Output file:
    - Panel_and_WES_Target_Region_Reference.xlsx
"""

import os
import bisect
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


# Functional pathway classification for hematologic malignancy panel genes
FUNCTIONAL_CATEGORIES = {
    # B-Cell Development & Differentiation
    "PAX5": "B-Cell Development & Differentiation",
    "IKZF1": "B-Cell Development & Differentiation",
    "IKZF2": "B-Cell Development & Differentiation",
    "IKZF3": "B-Cell Development & Differentiation",
    "EBF1": "B-Cell Development & Differentiation",
    "TCF3": "B-Cell Development & Differentiation",
    "LEF1": "B-Cell Development & Differentiation",
    "RAG1": "B-Cell Development & Differentiation",
    "RAG2": "B-Cell Development & Differentiation",
    "BLNK": "B-Cell Development & Differentiation",
    "BTK": "B-Cell Development & Differentiation",
    "CD79A": "B-Cell Development & Differentiation",
    "CD79B": "B-Cell Development & Differentiation",
    "BCL6": "B-Cell Development & Differentiation",
    "PRDM1": "B-Cell Development & Differentiation",
    "IRF4": "B-Cell Development & Differentiation",
    "IRF8": "B-Cell Development & Differentiation",
    "SPI1": "B-Cell Development & Differentiation",
    "FOXO1": "B-Cell Development & Differentiation",
    "MEF2B": "B-Cell Development & Differentiation",
    "MYD88": "B-Cell Development & Differentiation",
    "CARD11": "B-Cell Development & Differentiation",
    "TNFAIP3": "B-Cell Development & Differentiation",
    "BIRC3": "B-Cell Development & Differentiation",
    "NFKBIE": "B-Cell Development & Differentiation",
    "KLHL6": "B-Cell Development & Differentiation",
    # Cytokine Receptor & JAK-STAT Signaling
    "CRLF2": "Cytokine Receptor & JAK-STAT Signaling",
    "IL7R": "Cytokine Receptor & JAK-STAT Signaling",
    "JAK1": "Cytokine Receptor & JAK-STAT Signaling",
    "JAK2": "Cytokine Receptor & JAK-STAT Signaling",
    "JAK3": "Cytokine Receptor & JAK-STAT Signaling",
    "STAT3": "Cytokine Receptor & JAK-STAT Signaling",
    "STAT5B": "Cytokine Receptor & JAK-STAT Signaling",
    "STAT6": "Cytokine Receptor & JAK-STAT Signaling",
    "SH2B3": "Cytokine Receptor & JAK-STAT Signaling",
    "CSF3R": "Cytokine Receptor & JAK-STAT Signaling",
    "MPL": "Cytokine Receptor & JAK-STAT Signaling",
    "EPOR": "Cytokine Receptor & JAK-STAT Signaling",
    "SOCS1": "Cytokine Receptor & JAK-STAT Signaling",
    "TYK2": "Cytokine Receptor & JAK-STAT Signaling",
    "IL2RG": "Cytokine Receptor & JAK-STAT Signaling",
    "PTPRC": "Cytokine Receptor & JAK-STAT Signaling",
    # RAS / MAPK & PI3K-AKT Signaling
    "NRAS": "RAS / MAPK & PI3K-AKT Signaling",
    "KRAS": "RAS / MAPK & PI3K-AKT Signaling",
    "HRAS": "RAS / MAPK & PI3K-AKT Signaling",
    "BRAF": "RAS / MAPK & PI3K-AKT Signaling",
    "ARAF": "RAS / MAPK & PI3K-AKT Signaling",
    "RAF1": "RAS / MAPK & PI3K-AKT Signaling",
    "MAP2K1": "RAS / MAPK & PI3K-AKT Signaling",
    "MAP2K2": "RAS / MAPK & PI3K-AKT Signaling",
    "NF1": "RAS / MAPK & PI3K-AKT Signaling",
    "PTPN11": "RAS / MAPK & PI3K-AKT Signaling",
    "CBL": "RAS / MAPK & PI3K-AKT Signaling",
    "CBLB": "RAS / MAPK & PI3K-AKT Signaling",
    "FLT3": "RAS / MAPK & PI3K-AKT Signaling",
    "KIT": "RAS / MAPK & PI3K-AKT Signaling",
    "PDGFRA": "RAS / MAPK & PI3K-AKT Signaling",
    "PDGFRB": "RAS / MAPK & PI3K-AKT Signaling",
    "ABL1": "RAS / MAPK & PI3K-AKT Signaling",
    "ALK": "RAS / MAPK & PI3K-AKT Signaling",
    "MET": "RAS / MAPK & PI3K-AKT Signaling",
    "EGFR": "RAS / MAPK & PI3K-AKT Signaling",
    "ERBB2": "RAS / MAPK & PI3K-AKT Signaling",
    "FGFR1": "RAS / MAPK & PI3K-AKT Signaling",
    "FGFR3": "RAS / MAPK & PI3K-AKT Signaling",
    "NTRK1": "RAS / MAPK & PI3K-AKT Signaling",
    "NTRK3": "RAS / MAPK & PI3K-AKT Signaling",
    "ROS1": "RAS / MAPK & PI3K-AKT Signaling",
    "RET": "RAS / MAPK & PI3K-AKT Signaling",
    "PIK3CA": "RAS / MAPK & PI3K-AKT Signaling",
    "PIK3CD": "RAS / MAPK & PI3K-AKT Signaling",
    "PIK3R1": "RAS / MAPK & PI3K-AKT Signaling",
    "PTEN": "RAS / MAPK & PI3K-AKT Signaling",
    "AKT1": "RAS / MAPK & PI3K-AKT Signaling",
    "MTOR": "RAS / MAPK & PI3K-AKT Signaling",
    "TSC1": "RAS / MAPK & PI3K-AKT Signaling",
    "TSC2": "RAS / MAPK & PI3K-AKT Signaling",
    "RIT1": "RAS / MAPK & PI3K-AKT Signaling",
    "SOS1": "RAS / MAPK & PI3K-AKT Signaling",
    "RHOA": "RAS / MAPK & PI3K-AKT Signaling",
    # Epigenetic & Chromatin Remodeling
    "CREBBP": "Epigenetic & Chromatin Remodeling",
    "EP300": "Epigenetic & Chromatin Remodeling",
    "KMT2A": "Epigenetic & Chromatin Remodeling",
    "KMT2C": "Epigenetic & Chromatin Remodeling",
    "KMT2D": "Epigenetic & Chromatin Remodeling",
    "SETD2": "Epigenetic & Chromatin Remodeling",
    "NSD2": "Epigenetic & Chromatin Remodeling",
    "EZH2": "Epigenetic & Chromatin Remodeling",
    "EED": "Epigenetic & Chromatin Remodeling",
    "SUZ12": "Epigenetic & Chromatin Remodeling",
    "AEBP2": "Epigenetic & Chromatin Remodeling",
    "DNMT3A": "Epigenetic & Chromatin Remodeling",
    "TET2": "Epigenetic & Chromatin Remodeling",
    "IDH1": "Epigenetic & Chromatin Remodeling",
    "IDH2": "Epigenetic & Chromatin Remodeling",
    "ASXL1": "Epigenetic & Chromatin Remodeling",
    "ASXL2": "Epigenetic & Chromatin Remodeling",
    "BCOR": "Epigenetic & Chromatin Remodeling",
    "BCORL1": "Epigenetic & Chromatin Remodeling",
    "ARID1A": "Epigenetic & Chromatin Remodeling",
    "ARID1B": "Epigenetic & Chromatin Remodeling",
    "ARID2": "Epigenetic & Chromatin Remodeling",
    "SMARCA4": "Epigenetic & Chromatin Remodeling",
    "SMARCB1": "Epigenetic & Chromatin Remodeling",
    "KDM6A": "Epigenetic & Chromatin Remodeling",
    "PHF6": "Epigenetic & Chromatin Remodeling",
    "ATRX": "Epigenetic & Chromatin Remodeling",
    "DAXX": "Epigenetic & Chromatin Remodeling",
    "HIST1H1E": "Epigenetic & Chromatin Remodeling",
    "HIST1H2BC": "Epigenetic & Chromatin Remodeling",
    "HIST1H3B": "Epigenetic & Chromatin Remodeling",
    "DOT1L": "Epigenetic & Chromatin Remodeling",
    "EP400": "Epigenetic & Chromatin Remodeling",
    "BRD4": "Epigenetic & Chromatin Remodeling",
    "NCOR1": "Epigenetic & Chromatin Remodeling",
    "NCOR2": "Epigenetic & Chromatin Remodeling",
    "TBL1XR1": "Epigenetic & Chromatin Remodeling",
    "IRF2BPL": "Transcriptional Regulation & Ubiquitination",
    # Cell Cycle, DNA Damage Response & Apoptosis
    "TP53": "Cell Cycle & DNA Damage Response",
    "CDKN2A": "Cell Cycle & DNA Damage Response",
    "CDKN2B": "Cell Cycle & DNA Damage Response",
    "CDKN1B": "Cell Cycle & DNA Damage Response",
    "RB1": "Cell Cycle & DNA Damage Response",
    "CCND1": "Cell Cycle & DNA Damage Response",
    "CCND2": "Cell Cycle & DNA Damage Response",
    "CCND3": "Cell Cycle & DNA Damage Response",
    "CDK4": "Cell Cycle & DNA Damage Response",
    "CDK6": "Cell Cycle & DNA Damage Response",
    "MYC": "Cell Cycle & DNA Damage Response",
    "MYCN": "Cell Cycle & DNA Damage Response",
    "MDM2": "Cell Cycle & DNA Damage Response",
    "ATM": "Cell Cycle & DNA Damage Response",
    "ATR": "Cell Cycle & DNA Damage Response",
    "CHEK1": "Cell Cycle & DNA Damage Response",
    "CHEK2": "Cell Cycle & DNA Damage Response",
    "BRCA1": "Cell Cycle & DNA Damage Response",
    "BRCA2": "Cell Cycle & DNA Damage Response",
    "PALB2": "Cell Cycle & DNA Damage Response",
    "RAD50": "Cell Cycle & DNA Damage Response",
    "RAD51": "Cell Cycle & DNA Damage Response",
    "MLH1": "Cell Cycle & DNA Damage Response",
    "MSH2": "Cell Cycle & DNA Damage Response",
    "MSH6": "Cell Cycle & DNA Damage Response",
    "PMS2": "Cell Cycle & DNA Damage Response",
    "BTG1": "Cell Cycle & DNA Damage Response",
    "BTG2": "Cell Cycle & DNA Damage Response",
    "BCL2": "Apoptosis & Cell Survival",
    "BCL2L1": "Apoptosis & Cell Survival",
    "MCL1": "Apoptosis & Cell Survival",
    "FAS": "Apoptosis & Cell Survival",
    # Notch & Lineage Transcription Factors
    "NOTCH1": "Notch & Lineage Transcription Factors",
    "NOTCH2": "Notch & Lineage Transcription Factors",
    "FBXW7": "Notch & Lineage Transcription Factors",
    "RUNX1": "Notch & Lineage Transcription Factors",
    "ETV6": "Notch & Lineage Transcription Factors",
    "ERG": "Notch & Lineage Transcription Factors",
    "GATA1": "Notch & Lineage Transcription Factors",
    "GATA2": "Notch & Lineage Transcription Factors",
    "GATA3": "Notch & Lineage Transcription Factors",
    "CEBPA": "Notch & Lineage Transcription Factors",
    "NPM1": "Notch & Lineage Transcription Factors",
    "WT1": "Notch & Lineage Transcription Factors",
    "BCL11B": "Notch & Lineage Transcription Factors",
    "TAL1": "Notch & Lineage Transcription Factors",
    "LMO1": "Notch & Lineage Transcription Factors",
    "LMO2": "Notch & Lineage Transcription Factors",
    "EGR1": "Notch & Lineage Transcription Factors",
    "ZNF384": "Notch & Lineage Transcription Factors",
    "MEF2D": "Notch & Lineage Transcription Factors",
    "DUX4": "Notch & Lineage Transcription Factors",
    "TCF12": "Notch & Lineage Transcription Factors",
    # RNA Splicing & Cohesin Complex
    "SF3B1": "RNA Splicing & Cohesin Complex",
    "SRSF2": "RNA Splicing & Cohesin Complex",
    "U2AF1": "RNA Splicing & Cohesin Complex",
    "ZRSR2": "RNA Splicing & Cohesin Complex",
    "LUC7L2": "RNA Splicing & Cohesin Complex",
    "DDX3X": "RNA Splicing & Cohesin Complex",
    "DDX41": "RNA Splicing & Cohesin Complex",
    "STAG2": "RNA Splicing & Cohesin Complex",
    "RAD21": "RNA Splicing & Cohesin Complex",
    "SMC1A": "RNA Splicing & Cohesin Complex",
    "SMC3": "RNA Splicing & Cohesin Complex",
    # Drug Resistance & Immune Regulation
    "NT5C2": "Drug Resistance & Immune Regulation",
    "PRPS1": "Drug Resistance & Immune Regulation",
    "NR3C1": "Drug Resistance & Immune Regulation",
    "FPGS": "Drug Resistance & Immune Regulation",
    "TPMT": "Drug Resistance & Immune Regulation",
    "NUDT15": "Drug Resistance & Immune Regulation",
    "B2M": "Drug Resistance & Immune Regulation",
    "HLA-A": "Drug Resistance & Immune Regulation",
    "CD58": "Drug Resistance & Immune Regulation",
    "CD274": "Drug Resistance & Immune Regulation",
    "PDCD1LG2": "Drug Resistance & Immune Regulation",
    "CIITA": "Drug Resistance & Immune Regulation",
}


def resolve_input_path(filename: str) -> str:
    """Resolve input file path using relative directory structure."""
    if os.path.exists(filename):
        return filename
    alt_path = os.path.join("data", filename)
    if os.path.exists(alt_path):
        return alt_path
    raise FileNotFoundError(f"Required input file not found in './' or './data/': {filename}")


def merge_intervals(df: pd.DataFrame) -> dict:
    """Merge overlapping or adjacent genomic intervals per chromosome."""
    merged = {}
    for chrom, grp in df.groupby("Chromosome"):
        intervals = sorted(
            zip(grp["Start_hg19"], grp["End_hg19"]),
            key=lambda x: (x[0], x[1])
        )
        res = []
        for start, end in intervals:
            if not res or start > res[-1][1]:
                res.append([start, end])
            else:
                res[-1][1] = max(res[-1][1], end)
        merged[chrom] = res
    return merged


def write_formatted_sheet(
    ws,
    title_text,
    df: pd.DataFrame,
    start_row: int = 3,
    col_widths = None,
    enable_filter: bool = True
) -> None:
    """Write a pandas DataFrame to an openpyxl worksheet with publication-grade styling."""
    navy_header = "1F3A52"
    slate_sub = "345977"
    zebra_fill = "F4F7FA"
    border_gray = "D0D7DE"
    text_dark = "1F2328"

    font_title = Font(name="Calibri", size=13, bold=True, color="FFFFFF")
    font_header = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    font_body = Font(name="Calibri", size=10, bold=False, color=text_dark)
    font_bold = Font(name="Calibri", size=10, bold=True, color=text_dark)

    fill_title = PatternFill("solid", fgColor=navy_header)
    fill_header = PatternFill("solid", fgColor=slate_sub)
    fill_zebra = PatternFill("solid", fgColor=zebra_fill)
    fill_white = PatternFill("solid", fgColor="FFFFFF")

    thin_side = Side(border_style="thin", color=border_gray)
    border_cell = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)

    ws.views.sheetView[0].showGridLines = True
    max_col = len(df.columns)

    if title_text:
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max_col)
        title_cell = ws.cell(row=1, column=1, value=title_text)
        title_cell.font = font_title
        title_cell.fill = fill_title
        title_cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)
        ws.row_dimensions[1].height = 28

    for c_idx, col_name in enumerate(df.columns, 1):
        cell = ws.cell(row=start_row, column=c_idx, value=col_name)
        cell.font = font_header
        cell.fill = fill_header
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = border_cell
    ws.row_dimensions[start_row].height = 24

    for r_off, row_vals in enumerate(df.itertuples(index=False), 1):
        r_idx = start_row + r_off
        row_bg = fill_zebra if r_off % 2 == 0 else fill_white
        for c_idx, val in enumerate(row_vals, 1):
            cell = ws.cell(row=r_idx, column=c_idx, value=val)
            cell.font = font_bold if c_idx == 1 else font_body
            cell.fill = row_bg
            cell.border = border_cell
            if isinstance(val, int):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(val, float):
                cell.number_format = "0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(
                    horizontal="center" if len(str(val)) <= 6 else "left",
                    vertical="center"
                )
        ws.row_dimensions[r_idx].height = 20

    if col_widths:
        for c_idx, width in enumerate(col_widths, 1):
            ws.column_dimensions[get_column_letter(c_idx)].width = width

    if enable_filter:
        ws.freeze_panes = ws.cell(row=start_row + 1, column=1)
        ws.auto_filter.ref = f"A{start_row}:{get_column_letter(max_col)}{start_row + len(df)}"


def main() -> None:
    # 1. Load raw BED files via relative paths
    nlp_path = resolve_input_path("NLP.bed")
    idt_path = resolve_input_path("IDT.bed")

    nlp_df = pd.read_csv(
        nlp_path, sep="\t", header=None,
        names=["Chromosome", "Start_hg19", "End_hg19"]
    )
    idt_df = pd.read_csv(
        idt_path, sep="\t", header=None,
        names=["Chromosome", "Start_hg19", "End_hg19", "Feature_Type", "Gene_Symbol"]
    )

    nlp_df["Region_Length_bp"] = nlp_df["End_hg19"] - nlp_df["Start_hg19"]
    idt_df["Region_Length_bp"] = idt_df["End_hg19"] - idt_df["Start_hg19"]

    # 2. Build chromosome-level interval structures for fast intersection queries
    idt_merged = merge_intervals(idt_df)
    idt_by_chr = {
        chrom: grp.sort_values(["Start_hg19", "End_hg19"]).reset_index(drop=True)
        for chrom, grp in idt_df.groupby("Chromosome")
    }

    # Normalize readthrough transcript symbols and exclude opposite-strand overlapping artifacts
    readthrough_map = {
        "BORCS8-MEF2B": "MEF2B",
        "C7orf55-LUC7L2": "LUC7L2"
    }
    exclude_overlapping_symbols = {"LOC101927322", "NOTCH2NL", "SPAG8", "U2AF1L5"}

    annotated_genes = []
    wes_cov_bps = []
    non_covered_records = []

    # 3. Map each panel target region to gene symbols and calculate exact WES base-pair overlap
    for _, row in nlp_df.iterrows():
        chrom = row["Chromosome"]
        start = row["Start_hg19"]
        end = row["End_hg19"]
        length = row["Region_Length_bp"]

        df_chr = idt_by_chr.get(chrom)
        gene_label = "Unannotated"

        if df_chr is not None:
            overlapping_exons = df_chr[(df_chr["Start_hg19"] < end) & (df_chr["End_hg19"] > start)]
            if len(overlapping_exons) > 0:
                raw_symbols = sorted(overlapping_exons["Gene_Symbol"].dropna().unique())
                normalized = [readthrough_map.get(g, g) for g in raw_symbols]
                clean_symbols = sorted(set(g for g in normalized if g not in exclude_overlapping_symbols))
                gene_label = ",".join(clean_symbols) if clean_symbols else ",".join(raw_symbols)
            else:
                distances = df_chr.apply(
                    lambda r: min(abs(r["Start_hg19"] - end), abs(r["End_hg19"] - start)),
                    axis=1
                )
                min_dist = int(distances.min())
                nearest_genes = sorted(df_chr[distances == min_dist]["Gene_Symbol"].dropna().unique())
                gene_label = f"Near_{','.join(nearest_genes)}(+{min_dist}bp)"

        annotated_genes.append(gene_label)

        chr_intervals = idt_merged.get(chrom, [])
        chr_starts = [iv[0] for iv in chr_intervals]
        idx = max(0, bisect.bisect_right(chr_starts, start) - 1)
        cov_bp = 0
        while idx < len(chr_intervals) and chr_intervals[idx][0] < end:
            iv_start, iv_end = chr_intervals[idx]
            ov_start = max(start, iv_start)
            ov_end = min(end, iv_end)
            if ov_start < ov_end:
                cov_bp += (ov_end - ov_start)
            idx += 1
        wes_cov_bps.append(cov_bp)

        if cov_bp < length:
            non_covered_records.append({
                "Chromosome": chrom,
                "Start_hg19": int(start),
                "End_hg19": int(end),
                "Panel_Length_bp": int(length),
                "WES_Covered_bp": int(cov_bp),
                "Missing_in_WES_bp": int(length - cov_bp),
                "Coverage_Status": "Completely_Uncovered" if cov_bp == 0 else "Partially_Covered",
                "Gene_Context": gene_label
            })

    nlp_df["Gene_Symbol"] = annotated_genes
    nlp_df["WES_Covered_bp"] = wes_cov_bps

    # 4. Aggregate Panel target genes dynamically from annotated intervals
    core_panel_df = nlp_df[~nlp_df["Gene_Symbol"].str.startswith("Near_")].copy()
    panel_gene_summary = (
        core_panel_df.groupby("Gene_Symbol", as_index=False)
        .agg(
            Chromosome=("Chromosome", "first"),
            Start_hg19=("Start_hg19", "min"),
            End_hg19=("End_hg19", "max"),
            Panel_Target_Exons=("Region_Length_bp", "count"),
            Panel_Covered_bp=("Region_Length_bp", "sum"),
            Shared_with_WES_bp=("WES_Covered_bp", "sum")
        )
        .sort_values("Gene_Symbol")
        .reset_index(drop=True)
    )
    panel_gene_summary["Functional_Category"] = panel_gene_summary["Gene_Symbol"].map(
        lambda g: FUNCTIONAL_CATEGORIES.get(g, "Other Hematologic / Cancer-Related Genes")
    )

    # Sheet 1: Gene catalog & functional categories (decoupled from genomic coordinates)
    sheet1_df = panel_gene_summary[[
        "Gene_Symbol", "Chromosome", "Functional_Category",
        "Panel_Target_Exons", "Panel_Covered_bp"
    ]].copy()

    # Sheet 2: Gene-level genomic coordinates & target footprint for NLP.bed
    sheet2_df = panel_gene_summary[[
        "Gene_Symbol", "Chromosome", "Start_hg19", "End_hg19",
        "Panel_Target_Exons", "Panel_Covered_bp"
    ]].copy()
    sheet2_df["Genomic_Span_bp"] = sheet2_df["End_hg19"] - sheet2_df["Start_hg19"]

    # Sheet 3: Standalone WES (IDT xGen Exome v2) gene-level target footprint
    wes_chr_records = []
    for (gene, chrom), grp in idt_df.groupby(["Gene_Symbol", "Chromosome"]):
        ivs = sorted(zip(grp["Start_hg19"], grp["End_hg19"]), key=lambda x: (x[0], x[1]))
        merged_gene_ivs = []
        for s, e in ivs:
            if not merged_gene_ivs or s > merged_gene_ivs[-1][1]:
                merged_gene_ivs.append([s, e])
            else:
                merged_gene_ivs[-1][1] = max(merged_gene_ivs[-1][1], e)
        wes_chr_records.append({
            "Gene_Symbol": gene,
            "Chromosome": chrom,
            "WES_Covered_bp": sum(e - s for s, e in merged_gene_ivs)
        })
    wes_chr_df = pd.DataFrame(wes_chr_records)
    gene_wes_bp_map = wes_chr_df.groupby("Gene_Symbol")["WES_Covered_bp"].sum().to_dict()

    sheet3_df = (
        idt_df.groupby("Gene_Symbol", as_index=False)
        .agg(
            Chromosome=("Chromosome", lambda x: "/".join(sorted(set(x)))),
            Start_hg19=("Start_hg19", "min"),
            End_hg19=("End_hg19", "max"),
            WES_Target_Exons=("Region_Length_bp", "count")
        )
        .sort_values("Gene_Symbol")
        .reset_index(drop=True)
    )
    sheet3_df["WES_Covered_bp"] = sheet3_df["Gene_Symbol"].map(gene_wes_bp_map)

    # Sheet 4: Dynamic platform intersection summary & gene-level comparison
    wes_gene_set = set(sheet3_df["Gene_Symbol"])
    shared_gene_count = int(panel_gene_summary["Gene_Symbol"].isin(wes_gene_set).sum())
    total_panel_bp = int(nlp_df["Region_Length_bp"].sum())
    total_wes_bp = sum(e - s for ivs in idt_merged.values() for s, e in ivs)
    total_shared_bp = int(nlp_df["WES_Covered_bp"].sum())
    fully_covered_intervals = int((nlp_df["WES_Covered_bp"] == nlp_df["Region_Length_bp"]).sum())

    s4_summary_df = pd.DataFrame([
        {
            "Metric": "Genes in Targeted Panel (NLP)",
            "Value": int(len(sheet1_df)),
            "Details": "Targeted hematologic malignancy gene panel"
        },
        {
            "Metric": "Genes in WES (IDT xGen Exome Hyb Panel v2)",
            "Value": int(len(sheet3_df)),
            "Details": f"{len(idt_df):,} raw CDS intervals ({sum(len(v) for v in idt_merged.values()):,} merged intervals)"
        },
        {
            "Metric": "Shared Genes (Panel ∩ WES)",
            "Value": shared_gene_count,
            "Details": f"{shared_gene_count / len(sheet1_df) * 100:.1f}% of Panel genes are covered by IDT WES v2"
        },
        {
            "Metric": "Total Panel Target Footprint (bp)",
            "Value": total_panel_bp,
            "Details": f"{len(nlp_df):,} target regions (hg19 / GRCh37)"
        },
        {
            "Metric": "Total WES Target Footprint (bp)",
            "Value": total_wes_bp,
            "Details": "Merged non-overlapping coding target bases (hg19 / GRCh37)"
        },
        {
            "Metric": "Shared Covered Bases (Panel ∩ WES, bp)",
            "Value": total_shared_bp,
            "Details": "Common callable genomic region across platforms"
        },
        {
            "Metric": "Panel Base-Pair Coverage by WES (%)",
            "Value": round(total_shared_bp / total_panel_bp * 100, 4),
            "Details": f"{total_panel_bp - total_shared_bp:,} bp outside IDT CDS capture"
        },
        {
            "Metric": "Panel Intervals 100% Covered by WES",
            "Value": fully_covered_intervals,
            "Details": f"{fully_covered_intervals:,} / {len(nlp_df):,} intervals ({fully_covered_intervals / len(nlp_df) * 100:.2f}%)"
        }
    ])

    non_covered_df = pd.DataFrame(non_covered_records)

    s4_gene_comp_df = panel_gene_summary[[
        "Gene_Symbol", "Chromosome", "Panel_Target_Exons",
        "Panel_Covered_bp", "Shared_with_WES_bp"
    ]].copy()
    s4_gene_comp_df["WES_Total_Gene_bp"] = s4_gene_comp_df["Gene_Symbol"].map(gene_wes_bp_map).fillna(0).astype(int)
    s4_gene_comp_df["In_Panel"] = "Y"
    s4_gene_comp_df["In_WES"] = s4_gene_comp_df["Gene_Symbol"].isin(wes_gene_set).map({True: "Y", False: "N"})
    s4_gene_comp_df["Shared"] = ((s4_gene_comp_df["In_Panel"] == "Y") & (s4_gene_comp_df["In_WES"] == "Y")).map({True: "Y", False: "N"})
    s4_gene_comp_df["Panel_Covered_by_WES_Pct"] = (
        s4_gene_comp_df["Shared_with_WES_bp"] / s4_gene_comp_df["Panel_Covered_bp"] * 100
    ).round(2)

    # Export formatted Excel workbook
    wb = openpyxl.Workbook()
    navy_header = "1F3A52"
    accent_sage = "E6F0EC"

    ws1 = wb.active
    ws1.title = "1_Panel_242_Gene_List"
    write_formatted_sheet(
        ws1, "Targeted Sequencing Panel — 242 Gene Catalog & Functional Categories",
        sheet1_df, start_row=3, col_widths=[18, 14, 38, 20, 20]
    )

    ws2 = wb.create_sheet("2_Panel_Target_Summary")
    write_formatted_sheet(
        ws2, "Panel 242 — Gene-Level Genomic Coordinates & Target Footprint (NLP.bed)",
        sheet2_df, start_row=3, col_widths=[18, 14, 16, 16, 20, 20, 18]
    )

    ws3 = wb.create_sheet("3_WES_Target_Summary")
    write_formatted_sheet(
        ws3, "WES (IDT xGen Exome Hyb Panel v2) — Gene-Level Target Footprint (IDT.bed)",
        sheet3_df, start_row=3, col_widths=[20, 14, 16, 16, 18, 18]
    )

    ws4 = wb.create_sheet("4_Platform_Coverage_Comp")
    write_formatted_sheet(
        ws4, "Panel 242 vs. WES (IDT xGen Exome v2) — Platform Coverage Comparison",
        s4_summary_df, start_row=3, col_widths=[42, 18, 52, 16, 16, 16, 18, 22],
        enable_filter=False
    )

    r_app_a = 3 + len(s4_summary_df) + 2
    ws4.merge_cells(start_row=r_app_a, start_column=1, end_row=r_app_a, end_column=8)
    cell_a = ws4.cell(
        row=r_app_a, column=1,
        value="Appendix A: Panel Regions Completely or Partially Outside IDT WES Capture"
    )
    cell_a.font = Font(name="Calibri", size=11, bold=True, color=navy_header)
    cell_a.fill = PatternFill("solid", fgColor=accent_sage)
    ws4.row_dimensions[r_app_a].height = 24
    write_formatted_sheet(ws4, None, non_covered_df, start_row=r_app_a + 1, enable_filter=False)

    r_app_b = r_app_a + 1 + len(non_covered_df) + 2
    ws4.merge_cells(start_row=r_app_b, start_column=1, end_row=r_app_b, end_column=8)
    cell_b = ws4.cell(
        row=r_app_b, column=1,
        value="Appendix B: Gene-by-Gene Panel vs. WES Target Coverage Comparison (All Panel Genes)"
    )
    cell_b.font = Font(name="Calibri", size=11, bold=True, color=navy_header)
    cell_b.fill = PatternFill("solid", fgColor=accent_sage)
    ws4.row_dimensions[r_app_b].height = 24
    write_formatted_sheet(ws4, None, s4_gene_comp_df, start_row=r_app_b + 1, enable_filter=False)

    output_filename = "Panel_and_WES_Target_Region_Reference.xlsx"
    wb.save(output_filename)
    print(f"[INFO] Exported {output_filename} successfully.")


if __name__ == "__main__":
    main()
