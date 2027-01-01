#!/usr/bin/env python3
"""
Step 11 (code_nc25): Upgrade Supplementary_Data_PyClone_Clonal_Evolution_Panel87.xlsx to 10 Sheets
Adds Reviewer-Targeted Audit Trail Sheets (Sheets 7-10):
  - Sheet 7: Mutation_Cluster_Assignment
  - Sheet 8: Evolution_Mode_Definition
  - Sheet 9: Representative_Clonal_Architectures
  - Sheet 10: VAF_to_CCF_Transformation
"""

import os
import re
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT_DIR = "/data/BALL_processed/NC_revision_1st"
WB_PATH = os.path.join(OUT_DIR, "Supplementary_Data_PyClone_Clonal_Evolution_Panel87.xlsx")
MUT_PATH = os.path.join(OUT_DIR, "panel_87_pyclone_mutations_output.tsv")
SUB_PATH = os.path.join(OUT_DIR, "panel_87_pyclone_subclone_summary.tsv")
QC_XLSX = os.path.join(OUT_DIR, "Supplementary_Data_Genomics_QC_and_CrossPlatform_Validation.xlsx")

# Unified Deep-Ocean Navy & Slate-Blue Excel Styling
NAVY_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
SUBHEADER_FILL = PatternFill(start_color="D9E2EC", end_color="D9E2EC", fill_type="solid")
ZEBRA_FILL = PatternFill(start_color="F4F7FA", end_color="F4F7FA", fill_type="solid")
WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
ACCENT_FILL = PatternFill(start_color="EBF3FA", end_color="EBF3FA", fill_type="solid")

TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
SUBTITLE_FONT = Font(name="Calibri", size=10, italic=True, color="102A43")
HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="102A43")
BODY_FONT = Font(name="Calibri", size=10, bold=False, color="102A43")

THIN_GRAY = Side(border_style="thin", color="CBD5E1")
MED_NAVY = Side(border_style="medium", color="1B365D")
CELL_BORDER = Border(left=THIN_GRAY, right=THIN_GRAY, top=THIN_GRAY, bottom=THIN_GRAY)
HEADER_BORDER = Border(left=THIN_GRAY, right=THIN_GRAY, top=MED_NAVY, bottom=MED_NAVY)


def read_sheet_auto_header(xlsx_path: str, sheet_name: str, required_keywords: list) -> pd.DataFrame:
    """Dynamically locate the true header row by scanning top 10 rows; fail fast if not found."""
    raw_df = pd.read_excel(xlsx_path, sheet_name=sheet_name, header=None, nrows=10)
    header_idx = None
    for idx, row in raw_df.iterrows():
        row_strs = [str(v).strip().lower() for v in row.values if pd.notna(v)]
        if all(any(kw in s for s in row_strs) for kw in required_keywords):
            header_idx = int(idx)
            break
    if header_idx is None:
        raise ValueError(
            f"Header row matching required keywords {required_keywords} not found in "
            f"sheet '{sheet_name}' of '{os.path.basename(xlsx_path)}'."
        )
    print(f"Audit | Sheet '{sheet_name}': detected header at 0-based row {header_idx}.")
    df = pd.read_excel(xlsx_path, sheet_name=sheet_name, header=header_idx)
    df.columns = [str(c).strip() for c in df.columns]
    return df


def write_styled_sheet(ws, title_text: str, subtitle_text: str, df: pd.DataFrame, int_cols=None, float_cols=None):
    int_cols = set(int_cols or [])
    float_cols = set(float_cols or [])
    ncols = max(len(df.columns), 1)

    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(row=1, column=1, value=title_text)
    c1.font = TITLE_FONT
    c1.fill = NAVY_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 26

    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=ncols)
    c2 = ws.cell(row=2, column=1, value=subtitle_text)
    c2.font = SUBTITLE_FONT
    c2.fill = ACCENT_FILL
    c2.alignment = Alignment(horizontal="left", vertical="center", indent=1, wrap_text=True)
    ws.row_dimensions[2].height = 24

    header_row = 3
    ws.row_dimensions[header_row].height = 24
    for idx, col_name in enumerate(df.columns, start=1):
        cell = ws.cell(row=header_row, column=idx, value=str(col_name))
        cell.font = HEADER_FONT
        cell.fill = SUBHEADER_FILL
        cell.border = HEADER_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    for r_idx, (_, row) in enumerate(df.iterrows(), start=header_row + 1):
        ws.row_dimensions[r_idx].height = 19
        fill = ZEBRA_FILL if (r_idx % 2 == 1) else WHITE_FILL
        for c_idx, col_name in enumerate(df.columns, start=1):
            val = row[col_name]
            if pd.isna(val):
                val = ""
            cell = ws.cell(row=r_idx, column=c_idx, value=val)
            cell.font = BODY_FONT
            cell.fill = fill
            cell.border = CELL_BORDER
            if col_name in int_cols and val != "":
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif col_name in float_cols and val != "":
                cell.number_format = "0.0000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(val, (int, np.integer)):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(val, (float, np.floating)):
                cell.number_format = "0.000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center")

    ws.freeze_panes = f"A{header_row + 1}"
    ws.auto_filter.ref = f"A{header_row}:{get_column_letter(ncols)}{header_row + len(df)}"

    for c_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(c_idx)
        max_len = len(str(col_name)) + 4
        for r_idx in range(header_row + 1, min(header_row + len(df) + 1, header_row + 200)):
            v = ws.cell(row=r_idx, column=c_idx).value
            if v is not None:
                max_len = max(max_len, min(len(str(v)) + 3, 52))
        ws.column_dimensions[col_letter].width = max(max_len, 13)


def parse_chr_pos_from_mutation_id(mut_id: str):
    """Extract (chr, pos) from mutation_id strings like 'DDN24023693:PAX5:chr9:37002702:C>T'."""
    m = re.search(r"(chr[0-9XYM]+)[:_](\d+)", str(mut_id), flags=re.IGNORECASE)
    if m:
        chrom = m.group(1)
        if not chrom.lower().startswith("chr"):
            chrom = "chr" + chrom
        return chrom, int(m.group(2))
    return None, None


def main():
    mut_df = pd.read_csv(MUT_PATH, sep="\t")
    sub_df = pd.read_csv(SUB_PATH, sep="\t")
    mut_df["sample_id"] = mut_df["sample_id"].astype(str).str.strip()
    sub_df["Sample_ID"] = sub_df["Sample_ID"].astype(str).str.strip()

    wb = openpyxl.load_workbook(WB_PATH)
    print("Existing sheets before update:", wb.sheetnames)

    py_input_df = read_sheet_auto_header(WB_PATH, "PyClone_Input", ["mutation_id", "sample_id"])
    qc_var_df = read_sheet_auto_header(QC_XLSX, "6_Panel87_Clean_Variants", ["vaf"])

    qc_sid_col = [c for c in qc_var_df.columns if "sample" in c.lower() or "patient" in c.lower() or "tumor" in c.lower()][0]
    qc_gene_col = [c for c in qc_var_df.columns if "gene" in c.lower() or "hugo" in c.lower()][0]
    qc_chr_col = [c for c in qc_var_df.columns if c.lower() in ["chr", "chrom", "chromosome"] or "chr" in c.lower()][0]
    qc_pos_col = [c for c in qc_var_df.columns if "start" in c.lower() or "pos" in c.lower()][0]
    aa_candidates = [c for c in qc_var_df.columns if "aa" in c.lower() or "protein" in c.lower() or "hgvsp" in c.lower()]
    dp_candidates = [c for c in qc_var_df.columns if "depth" in c.lower() or c.lower() in ["dp", "total_depth", "t_depth"]]
    vaf_col_qc = [c for c in qc_var_df.columns if "vaf" in c.lower()][0]
    mut_id_qc_candidates = [c for c in qc_var_df.columns if "mutation_id" in c.lower() or "variant_id" in c.lower()]
    print(f"Audit | QC sheet VAF column: '{vaf_col_qc}'")

    exact_pos_map = {}
    exact_id_map = {}
    fallback_vaf_map = {}
    for _, r in qc_var_df.iterrows():
        if pd.isna(r[qc_sid_col]) or pd.isna(r[qc_pos_col]):
            continue
        sid = str(r[qc_sid_col]).strip()
        g = str(r[qc_gene_col]).strip()
        chrom = str(r[qc_chr_col]).strip()
        if not chrom.lower().startswith("chr"):
            chrom = "chr" + chrom
        pos = int(float(r[qc_pos_col]))
        aa_val = str(r[aa_candidates[0]]).strip() if aa_candidates and pd.notna(r[aa_candidates[0]]) else "."
        dp_val = int(float(r[dp_candidates[0]])) if dp_candidates and pd.notna(r[dp_candidates[0]]) else np.nan
        v_key = round(float(r[vaf_col_qc]), 4)

        exact_pos_map[(sid, chrom, pos)] = (chrom, pos, aa_val, dp_val)
        if mut_id_qc_candidates and pd.notna(r[mut_id_qc_candidates[0]]):
            exact_id_map[str(r[mut_id_qc_candidates[0]]).strip()] = (chrom, pos, aa_val, dp_val)
        fallback_vaf_map[(sid, g, v_key)] = (chrom, pos, aa_val, dp_val)

    in_cols = [c for c in py_input_df.columns if c in ["mutation_id", "sample_id", "ref_counts", "alt_counts", "major_cn", "minor_cn", "normal_cn", "tumour_content"]]
    m_full = pd.merge(mut_df, py_input_df[in_cols].drop_duplicates(subset=["mutation_id", "sample_id"]), on=["mutation_id", "sample_id"], how="left")

    vaf_mut_candidates = [c for c in m_full.columns if "vaf" in c.lower()]
    vaf_mut_col = vaf_mut_candidates[0] if vaf_mut_candidates else None
    print(f"Audit | Merged PyClone VAF candidates: {vaf_mut_candidates} -> Selected: {vaf_mut_col if vaf_mut_col else 'Computed from alt_counts / (ref_counts + alt_counts)'}")

    # =========================================================================
    # SHEET 7: Mutation_Cluster_Assignment
    # =========================================================================
    s7_rows = []
    exact_hits = 0
    for _, r in m_full.iterrows():
        sid = str(r["sample_id"])
        gene = str(r["gene"])
        mut_id = str(r["mutation_id"]).strip()
        ref_c = int(r["ref_counts"]) if pd.notna(r.get("ref_counts")) else np.nan
        alt_c = int(r["alt_counts"]) if pd.notna(r.get("alt_counts")) else np.nan
        depth = int(ref_c + alt_c) if (not np.isnan(ref_c) and not np.isnan(alt_c)) else np.nan

        if vaf_mut_col is not None and pd.notna(r[vaf_mut_col]):
            vaf = float(r[vaf_mut_col])
        elif not np.isnan(depth) and depth > 0:
            vaf = float(alt_c / depth)
        else:
            vaf = np.nan

        p_chr, p_pos = parse_chr_pos_from_mutation_id(mut_id)
        if mut_id in exact_id_map:
            chrom, pos, aa_chg, dp_qc = exact_id_map[mut_id]
            exact_hits += 1
        elif p_chr is not None and (sid, p_chr, p_pos) in exact_pos_map:
            chrom, pos, aa_chg, dp_qc = exact_pos_map[(sid, p_chr, p_pos)]
            exact_hits += 1
        else:
            chrom, pos, aa_chg, dp_qc = fallback_vaf_map.get((sid, gene, round(vaf, 4)), (p_chr or "", p_pos if p_pos is not None else np.nan, ".", np.nan))

        if np.isnan(depth) and not np.isnan(dp_qc):
            depth = dp_qc

        maj_cn = int(r["major_cn"]) if pd.notna(r.get("major_cn")) else 1
        min_cn = int(r["minor_cn"]) if pd.notna(r.get("minor_cn")) else 1
        tot_cn = maj_cn + min_cn
        purity = float(r["tumour_content"]) if pd.notna(r.get("tumour_content")) else np.nan
        ccf = float(r["cellular_prevalence"])
        cl_id = int(r["cluster_id"])
        cl_mean_ccf = float(r["Cluster_Mean_CCF"])
        cl_status = "Clonal (Cluster Mean CCF >= 0.85)" if cl_mean_ccf >= 0.85 else "Subclonal (Cluster Mean CCF < 0.85)"

        s7_rows.append({
            "Mutation_ID": mut_id,
            "Patient_ID": sid,
            "Gene": gene,
            "Chr": chrom,
            "Position": pos,
            "Protein_Change": aa_chg,
            "Ref_Reads": ref_c,
            "Alt_Reads": alt_c,
            "Total_Depth": depth,
            "Observed_VAF": round(vaf, 4),
            "Tumor_Purity": round(purity, 4) if not np.isnan(purity) else np.nan,
            "Major_CN": maj_cn,
            "Minor_CN": min_cn,
            "Total_CN": tot_cn,
            "Posterior_CCF": round(ccf, 4),
            "Cluster_ID": cl_id,
            "Cluster_Mean_CCF": round(cl_mean_ccf, 4),
            "Clonal_Status": cl_status,
        })
    s7_df = pd.DataFrame(s7_rows).sort_values(by=["Patient_ID", "Cluster_Mean_CCF", "Observed_VAF"], ascending=[True, False, False])
    print(f"Sheet 7 Variant Metadata Audit: {len(s7_df)} total variants | {exact_hits} matched by exact genomic coordinate/ID.")

    # =========================================================================
    # SHEET 8: Evolution_Mode_Definition
    # =========================================================================
    mut_by_sid = {str(k): v for k, v in mut_df.groupby("sample_id")}
    s8_rows = []
    for _, r in sub_df.iterrows():
        sid = str(r["Sample_ID"])
        if sid not in mut_by_sid:
            s8_rows.append({
                "Patient_ID": sid,
                "Total_SNVs": 0,
                "Total_Clusters": 0,
                "Clonal_Clusters_ge_085": 0,
                "Subclonal_Clusters_lt_085": 0,
                "Clonal_Mut_Count": 0,
                "Subclonal_Mut_Count": 0,
                "Parallel_Subclones_ge_2": 0,
                "Shannon_Mut_Weighted": 0.0,
                "Shannon_CCF_Weighted": 0.0,
                "Effective_Clone_Num": 0.0,
                "Max_CCF": 0.0,
                "Max_Subclonal_CCF": 0.0,
                "Evolution_Mode": "0_SNV_Silent",
                "Operational_Definition": "Zero somatic SNVs detected within targeted gene panel (Total_SNVs = 0)",
            })
        else:
            sdf = mut_by_sid[sid]
            n_snv = len(sdf)
            cl_grp = sdf.groupby("cluster_id").agg(n_mut=("gene", "count"), mean_ccf=("Cluster_Mean_CCF", "first")).reset_index()
            n_cl = len(cl_grp)
            n_clo_cl = int((cl_grp["mean_ccf"] >= 0.85).sum())
            n_sub_cl = int((cl_grp["mean_ccf"] < 0.85).sum())
            n_clo_mut = int(cl_grp.loc[cl_grp["mean_ccf"] >= 0.85, "n_mut"].sum())
            n_sub_mut = int(cl_grp.loc[cl_grp["mean_ccf"] < 0.85, "n_mut"].sum())

            p_mut = cl_grp["n_mut"].values.astype(float) / n_snv
            sh_mut = float(-np.sum(p_mut * np.log(p_mut)))
            ccf_v = np.clip(cl_grp["mean_ccf"].values.astype(float), 1e-6, None)
            p_ccf = ccf_v / np.sum(ccf_v)
            sh_ccf = float(-np.sum(p_ccf * np.log(p_ccf)))
            eff_cl = float(np.exp(sh_mut))

            max_ccf = float(sdf["cellular_prevalence"].max())
            max_sub_ccf = float(cl_grp.loc[cl_grp["mean_ccf"] < 0.85, "mean_ccf"].max()) if n_sub_cl > 0 else 0.0

            if n_sub_cl == 0:
                ev_mode = "1_Monoclonal_Backbone"
                op_def = "All inferred clusters have Cluster Mean CCF >= 0.85 (Subclonal_Clusters = 0)"
            elif n_sub_cl == 1:
                ev_mode = "2_Single_Subclone"
                op_def = "Exactly 1 subclonal cluster with Cluster Mean CCF < 0.85 (Subclonal_Clusters = 1)"
            else:
                ev_mode = "3_Parallel_Multi_Subclones"
                op_def = "2 or more distinct subclonal clusters with Cluster Mean CCF < 0.85 (Subclonal_Clusters >= 2)"

            s8_rows.append({
                "Patient_ID": sid,
                "Total_SNVs": n_snv,
                "Total_Clusters": n_cl,
                "Clonal_Clusters_ge_085": n_clo_cl,
                "Subclonal_Clusters_lt_085": n_sub_cl,
                "Clonal_Mut_Count": n_clo_mut,
                "Subclonal_Mut_Count": n_sub_mut,
                "Parallel_Subclones_ge_2": int(n_sub_cl >= 2),
                "Shannon_Mut_Weighted": round(sh_mut, 4),
                "Shannon_CCF_Weighted": round(sh_ccf, 4),
                "Effective_Clone_Num": round(eff_cl, 4),
                "Max_CCF": round(max_ccf, 4),
                "Max_Subclonal_CCF": round(max_sub_ccf, 4),
                "Evolution_Mode": ev_mode,
                "Operational_Definition": op_def,
            })
    s8_df = pd.DataFrame(s8_rows).sort_values(by=["Evolution_Mode", "Effective_Clone_Num", "Patient_ID"], ascending=[True, False, True])

    # =========================================================================
    # SHEET 9: Representative_Clonal_Architectures (2 cases per active mode)
    # =========================================================================
    rep_sids = []
    for mode in ["1_Monoclonal_Backbone", "2_Single_Subclone", "3_Parallel_Multi_Subclones"]:
        cand = s8_df[s8_df["Evolution_Mode"] == mode].sort_values(by=["Total_SNVs", "Effective_Clone_Num"], ascending=[False, False])
        rep_sids.extend(cand["Patient_ID"].head(2).tolist())

    s9_rows = []
    mode_lookup = dict(zip(s8_df["Patient_ID"], s8_df["Evolution_Mode"]))
    for sid in rep_sids:
        sub_m = s7_df[s7_df["Patient_ID"] == sid].copy()
        for cl_id, cdf in sub_m.groupby("Cluster_ID"):
            genes_str = "; ".join([f"{r['Gene']} (VAF={r['Observed_VAF']:.3f}, CN={r['Major_CN']}+{r['Minor_CN']}, CCF={r['Posterior_CCF']:.3f})" for _, r in cdf.iterrows()])
            s9_rows.append({
                "Clonal_Architecture_Class": mode_lookup[sid],
                "Patient_ID": sid,
                "Tumor_Purity": cdf["Tumor_Purity"].iloc[0],
                "Cluster_ID": int(cl_id),
                "Mutations_in_Cluster": len(cdf),
                "Cluster_Mean_CCF": round(float(cdf["Cluster_Mean_CCF"].iloc[0]), 4),
                "Cluster_Status": cdf["Clonal_Status"].iloc[0],
                "Constituent_Mutations_Detail": genes_str,
            })
    s9_df = pd.DataFrame(s9_rows)

    # =========================================================================
    # SHEET 10: VAF_to_CCF_Transformation
    # =========================================================================
    bins = [0.0, 0.20, 0.40, 0.60, 0.85, 1.01]
    bin_labels = [
        "0.00 - 0.20",
        "0.20 - 0.40",
        "0.40 - 0.60",
        "0.60 - 0.85",
        "0.85 - 1.00",
    ]
    ccf_bins = pd.cut(s7_df["Cluster_Mean_CCF"], bins=bins, labels=bin_labels, right=False)

    s10_rows = []
    for idx, r in s7_df.iterrows():
        s10_rows.append({
            "Mutation_ID": r["Mutation_ID"],
            "Patient_ID": r["Patient_ID"],
            "Gene": r["Gene"],
            "Observed_VAF": r["Observed_VAF"],
            "Tumor_Purity": r["Tumor_Purity"],
            "Major_CN": r["Major_CN"],
            "Minor_CN": r["Minor_CN"],
            "Total_CN": r["Total_CN"],
            "Posterior_CCF": r["Posterior_CCF"],
            "Cluster_Mean_CCF": r["Cluster_Mean_CCF"],
            "CCF_Adjustment": round(float(r["Posterior_CCF"]) - float(r["Observed_VAF"]), 4),
            "Cluster_Mean_CCF_Bin": str(ccf_bins.loc[idx]),
            "Clonal_Status": r["Clonal_Status"],
        })
    s10_df = pd.DataFrame(s10_rows).sort_values(by=["Cluster_Mean_CCF", "Observed_VAF"], ascending=[False, False])

    cleanup_sheets = [
        "Mutation_Cluster_Assignment",
        "Evolution_Mode_Definition",
        "Representative_PyClone_Cases",
        "Representative_Clonal_Architectures",
        "VAF_CCF_Distribution",
        "VAF_to_CCF_Transformation",
        "Literature_Threshold_Comparison",
    ]
    for ts in cleanup_sheets:
        if ts in wb.sheetnames:
            del wb[ts]

    ws7 = wb.create_sheet("Mutation_Cluster_Assignment")
    write_styled_sheet(
        ws7,
        "Supplementary Table S7 | Per-Mutation Copy-Number & Purity-Adjusted CCF and PyClone-VI Cluster Assignment (n = 141 Somatic SNVs)",
        "Complete audit trail linking observed VAF, sequencing depth, local copy number (Major/Minor CN), tumor purity, posterior CCF, and Bayesian cluster assignment. Operational threshold (Cluster Mean CCF >= 0.85) selected for descriptive stratification only; all continuous analyses were performed using raw diversity metrics.",
        s7_df,
        int_cols=["Position", "Ref_Reads", "Alt_Reads", "Total_Depth", "Major_CN", "Minor_CN", "Total_CN", "Cluster_ID"],
        float_cols=["Observed_VAF", "Tumor_Purity", "Posterior_CCF", "Cluster_Mean_CCF"],
    )

    ws8 = wb.create_sheet("Evolution_Mode_Definition")
    write_styled_sheet(
        ws8,
        "Supplementary Table S8 | Patient-Level Clonal Diversity Metrics and Four-Tier Evolutionary Mode Classification (Panel_87, n = 87)",
        "Operational threshold (Cluster Mean CCF >= 0.85) selected for descriptive stratification only; all continuous analyses were performed using raw diversity metrics (Effective_Clone_Num, Shannon entropy, and CCF_Span).",
        s8_df,
        int_cols=["Total_SNVs", "Total_Clusters", "Clonal_Clusters_ge_085", "Subclonal_Clusters_lt_085", "Clonal_Mut_Count", "Subclonal_Mut_Count", "Parallel_Subclones_ge_2"],
        float_cols=["Shannon_Mut_Weighted", "Shannon_CCF_Weighted", "Effective_Clone_Num", "Max_CCF", "Max_Subclonal_CCF"],
    )

    ws9 = wb.create_sheet("Representative_Clonal_Architectures")
    write_styled_sheet(
        ws9,
        "Supplementary Table S9 | Representative Clonal Architectures Illustrating Monoclonal, Single-Subclone, and Parallel Multi-Subclone States",
        "Cluster-by-cluster breakdown of 6 representative patients (2 per active evolutionary mode) showing observed VAF, local copy number, tumor purity, and inferred cluster CCFs.",
        s9_df,
        int_cols=["Cluster_ID", "Mutations_in_Cluster"],
        float_cols=["Tumor_Purity", "Cluster_Mean_CCF"],
    )

    ws10 = wb.create_sheet("VAF_to_CCF_Transformation")
    write_styled_sheet(
        ws10,
        "Supplementary Table S10 | Variant-Level Transformation from Raw VAF to Purity- and Copy-Number-Adjusted Posterior CCF (n = 141)",
        "Quantitative comparison of raw observed VAF against purity- and copy-number-corrected posterior CCF, CCF adjustment (Posterior CCF minus Observed VAF), and cluster mean CCF across all 141 somatic SNVs.",
        s10_df,
        int_cols=["Major_CN", "Minor_CN", "Total_CN"],
        float_cols=["Observed_VAF", "Tumor_Purity", "Posterior_CCF", "Cluster_Mean_CCF", "CCF_Adjustment"],
    )

    wb.save(WB_PATH)
    print("\n=== Successfully Updated Workbook to 10 Sheets ===")
    print(f"Path: {WB_PATH}")
    print(f"Final 10 Sheets: {wb.sheetnames}")


if __name__ == "__main__":
    main()
