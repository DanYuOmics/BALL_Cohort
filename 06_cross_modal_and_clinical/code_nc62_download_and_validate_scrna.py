#!/usr/bin/env python3
"""
Step 48 (code_nc62): Formal Download, Processing & Validation of External Pediatric B-ALL Bone Marrow scRNA-seq Cohorts
- Cohort 3A: GSE130116 (Witkowski et al., Cancer Cell 2020; n=24 BM samples across paired Diagnosis, Remission, Relapse, and Healthy)
- Cohort 3B: GSE132509 (Caron et al., Nature Communications 2020; n=11 pediatric ALL/control BM samples with official cell annotations)
- Organizes files under /data/BALL_processed/NC_revision_1st/external_validation/03_scRNA_BM_Immune/
- Quantifies endogenous BM Naive/Central Memory T-cell proportions (CCR7, SELL, TCF7, LEF1) and Pro-B arrest state
  across clinical disease stages (Diagnosis vs Remission vs Relapse) without plotting.
- Prints statistical test results to stdout and exports External_scRNA_Validation_nc62.xlsx.
"""

import os
import io
import gzip
import tarfile
import urllib.request
import warnings
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse, stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
EXT_ROOT = os.path.join(BASE_DIR, "external_validation")
DIR_SCRNA = os.path.join(EXT_ROOT, "03_scRNA_BM_Immune")
DIR_130116 = os.path.join(DIR_SCRNA, "GSE130116_Witkowski_CancerCell2020")
DIR_132509 = os.path.join(DIR_SCRNA, "GSE132509_Caron_NatCommun2020")

for d in [DIR_SCRNA, DIR_130116, DIR_132509]:
    os.makedirs(d, exist_ok=True)

OUT_XLSX = os.path.join(EXT_ROOT, "External_scRNA_Validation_nc62.xlsx")
HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64)"}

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


def fetch_url(url, dest_path, timeout=180):
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 100:
        return
    print(f"Downloading {os.path.basename(dest_path)}...")
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest_path, "wb") as f:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            f.write(chunk)


def parse_series_matrix_meta(gz_path):
    txt = gzip.GzipFile(gz_path, "rb").read().decode("utf-8", errors="ignore")
    acc, titles, chars = [], [], []
    for line in txt.splitlines():
        if line.startswith("!Sample_geo_accession"):
            acc = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip('"') for x in line.split("\t")[1:]])
    rows = []
    for i, gsm in enumerate(acc):
        t = titles[i] if i < len(titles) else ""
        c_dict = {}
        for ch_row in chars:
            if i < len(ch_row) and ":" in ch_row[i]:
                k, v = ch_row[i].split(":", 1)
                c_dict[k.strip()] = v.strip()
        stage = c_dict.get("Stage", "")
        if not stage:
            if "DIAGNOSIS" in t.upper():
                stage = "Diagnosis"
            elif "RELAPSE" in t.upper():
                stage = "Relapse"
            elif "REMISSION" in t.upper():
                stage = "Remission"
            elif "HEALTHY" in t.upper() or "HD" in t.upper():
                stage = "Healthy"
        pt_prefix = t.split("_")[0] if "_" in t else t
        rows.append({
            "GSM_ID": gsm,
            "Sample_Title": t,
            "Patient_Prefix": pt_prefix,
            "Disease_State": c_dict.get("disease state", "Healthy" if stage == "Healthy" else "B-ALL"),
            "Clinical_Stage": stage,
            "Age_Years": c_dict.get("age (years)", ""),
            "Sex": c_dict.get("Sex", ""),
            "Source": c_dict.get("source", ""),
        })
    return pd.DataFrame(rows)


def analyze_gse130116():
    base_http = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130116"
    mat_gz = os.path.join(DIR_130116, "GSE130116_series_matrix.txt.gz")
    raw_tar = os.path.join(DIR_130116, "GSE130116_RAW.tar")
    feat_gz = os.path.join(DIR_130116, "GSE130116_features.tsv.gz")
    barc_gz = os.path.join(DIR_130116, "GSE130116_barcodes.tsv.gz")

    fetch_url(f"{base_http}/matrix/GSE130116_series_matrix.txt.gz", mat_gz)
    fetch_url(f"{base_http}/suppl/GSE130116_RAW.tar", raw_tar)
    fetch_url(f"{base_http}/suppl/GSE130116_features.tsv.gz", feat_gz)
    fetch_url(f"{base_http}/suppl/GSE130116_barcodes.tsv.gz", barc_gz)

    meta_df = parse_series_matrix_meta(mat_gz)
    print(f"GSE130116 Metadata loaded: {len(meta_df)} samples | Stages:\n{meta_df['Clinical_Stage'].value_counts().to_dict()}")

    raw_dir = os.path.join(DIR_130116, "extracted_mtx")
    os.makedirs(raw_dir, exist_ok=True)
    with tarfile.open(raw_tar, "r") as tf:
        tf.extractall(raw_dir)
    extracted_files = sorted(os.listdir(raw_dir))
    print(f"Extracted {len(extracted_files)} files in GSE130116_RAW.tar (sample: {extracted_files[:4]})")

    # Load global features if shared, or per-sample features
    global_genes = None
    if os.path.exists(feat_gz):
        fdf = pd.read_csv(feat_gz, sep="\t", header=None)
        global_genes = fdf.iloc[:, 1].astype(str).str.upper().values if fdf.shape[1] >= 2 else fdf.iloc[:, 0].astype(str).str.upper().values

    t_markers = ["CD3D", "CD3E", "CD3G"]
    b_markers = ["CD19", "MS4A1", "PAX5", "CD79A"]
    naive_cm_markers = ["CCR7", "SELL", "TCF7", "LEF1"]
    exhaust_markers = ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX"]
    prob_markers = ["DNTT", "VPREB1", "IGLL1", "SOX4"]

    sample_metrics = []
    for _, row in meta_df.iterrows():
        gsm = row["GSM_ID"]
        mtx_files = [fn for fn in extracted_files if fn.startswith(gsm) and fn.endswith(".mtx.gz")]
        if not mtx_files:
            continue
        mtx_path = os.path.join(raw_dir, mtx_files[0])
        mat = spio.mmread(mtx_path).tocsc()

        # Check sample-specific features file if present
        s_feat = [fn for fn in extracted_files if fn.startswith(gsm) and ("features" in fn or "genes" in fn)]
        if s_feat:
            sf_df = pd.read_csv(os.path.join(raw_dir, s_feat[0]), sep="\t", header=None)
            genes = sf_df.iloc[:, 1].astype(str).str.upper().values if sf_df.shape[1] >= 2 else sf_df.iloc[:, 0].astype(str).str.upper().values
        else:
            genes = global_genes

        # Filter cells with >= 200 detected genes
        n_genes_per_cell = np.diff(mat.indptr)
        valid_cells = np.where(n_genes_per_cell >= 200)[0]
        mat = mat[:, valid_cells]
        n_cells = mat.shape[1]
        if n_cells == 0:
            continue

        gene_to_idx = {g: idx for idx, g in enumerate(genes)}

        def sum_markers(mlist):
            idxs = [gene_to_idx[g] for g in mlist if g in gene_to_idx]
            if not idxs:
                return np.zeros(n_cells)
            return np.asarray(mat[idxs, :].sum(axis=0)).ravel()

        t_exp = sum_markers(t_markers)
        b_exp = sum_markers(b_markers)
        ncm_exp = sum_markers(naive_cm_markers)
        exh_exp = sum_markers(exhaust_markers)
        prob_exp = sum_markers(prob_markers)

        is_t = (t_exp >= 1) & (b_exp == 0)
        is_b = (b_exp >= 1) & (t_exp == 0)

        n_t = int(is_t.sum())
        n_b = int(is_b.sum())

        pct_t_of_total = 100.0 * n_t / n_cells
        pct_ncm_in_t = 100.0 * np.sum(is_t & (ncm_exp >= 1)) / max(n_t, 1)
        pct_ncm_strict_in_t = 100.0 * np.sum(is_t & (ncm_exp >= 2)) / max(n_t, 1)
        pct_exh_in_t = 100.0 * np.sum(is_t & (exh_exp >= 1)) / max(n_t, 1)
        pct_prob_in_b = 100.0 * np.sum(is_b & (prob_exp >= 2)) / max(n_b, 1)

        sample_metrics.append({
            "GSM_ID": gsm,
            "Sample_Title": row["Sample_Title"],
            "Patient_Prefix": row["Patient_Prefix"],
            "Clinical_Stage": row["Clinical_Stage"],
            "Age_Years": row["Age_Years"],
            "Total_QC_Cells": n_cells,
            "T_Cells_n": n_t,
            "B_Cells_n": n_b,
            "T_Pct_of_BM": round(pct_t_of_total, 2),
            "Naive_CM_Pct_in_T": round(pct_ncm_in_t, 2),
            "Naive_CM_Strict_Pct_in_T": round(pct_ncm_strict_in_t, 2),
            "Exhausted_Pct_in_T": round(pct_exh_in_t, 2),
            "ProB_Arrest_Pct_in_B": round(pct_prob_in_b, 2),
        })

    res_df = pd.DataFrame(sample_metrics)
    res_tsv = os.path.join(DIR_130116, "GSE130116_Sample_Level_Immune_Metrics.tsv")
    res_df.to_csv(res_tsv, sep="\t", index=False)

    # Statistical comparisons across Clinical Stages
    stat_rows = []
    stages_pairs = [
        ("Diagnosis", "Remission"),
        ("Relapse", "Remission"),
        ("Diagnosis", "Healthy"),
        ("Relapse", "Healthy"),
    ]
    for s1, s0 in stages_pairs:
        g1 = res_df[res_df["Clinical_Stage"] == s1]
        g0 = res_df[res_df["Clinical_Stage"] == s0]
        if len(g1) == 0 or len(g0) == 0:
            continue
        for metric in ["Naive_CM_Pct_in_T", "Naive_CM_Strict_Pct_in_T", "Exhausted_Pct_in_T", "T_Pct_of_BM", "ProB_Arrest_Pct_in_B"]:
            v1 = g1[metric].dropna().values
            v0 = g0[metric].dropna().values
            _, p_mwu = stats.mannwhitneyu(v1, v0, alternative="two-sided")
            stat_rows.append({
                "Cohort": "GSE130116 (Witkowski Cancer Cell 2020)",
                "Comparison": f"{s1} (n={len(v1)}) vs {s0} (n={len(v0)})",
                "Immune_or_Blast_Metric": metric,
                "Group1_Median": round(float(np.median(v1)), 2),
                "Group0_Median": round(float(np.median(v0)), 2),
                "Group1_Mean": round(float(np.mean(v1)), 2),
                "Group0_Mean": round(float(np.mean(v0)), 2),
                "MannWhitney_P": round(float(p_mwu), 4),
            })

    # Paired Wilcoxon test for paired patients (Diagnosis vs Remission, Relapse vs Remission)
    for s1, s0 in [("Diagnosis", "Remission"), ("Relapse", "Remission")]:
        p1 = res_df[res_df["Clinical_Stage"] == s1].set_index("Patient_Prefix")
        p0 = res_df[res_df["Clinical_Stage"] == s0].set_index("Patient_Prefix")
        common_pts = sorted(set(p1.index).intersection(set(p0.index)))
        if len(common_pts) >= 3:
            for metric in ["Naive_CM_Pct_in_T", "Naive_CM_Strict_Pct_in_T"]:
                v1 = p1.loc[common_pts, metric].values
                v0 = p0.loc[common_pts, metric].values
                _, p_wil = stats.wilcoxon(v1, v0)
                stat_rows.append({
                    "Cohort": "GSE130116 Paired Patients",
                    "Comparison": f"Paired {s1} vs {s0} (n={len(common_pts)} pairs)",
                    "Immune_or_Blast_Metric": metric,
                    "Group1_Median": round(float(np.median(v1)), 2),
                    "Group0_Median": round(float(np.median(v0)), 2),
                    "Group1_Mean": round(float(np.mean(v1)), 2),
                    "Group0_Mean": round(float(np.mean(v0)), 2),
                    "MannWhitney_P": round(float(p_wil), 4),
                })

    return res_df, pd.DataFrame(stat_rows)


def analyze_gse132509():
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132509/suppl/GSE132509_cell_annotations.tsv.gz"
    ann_gz = os.path.join(DIR_132509, "GSE132509_cell_annotations.tsv.gz")
    fetch_url(url, ann_gz)
    df = pd.read_csv(ann_gz, sep="\t")
    print(f"\nGSE132509 Cell Annotations loaded: {len(df)} cells | Columns: {df.columns.tolist()}")
    return df


def main():
    res130, stats130 = analyze_gse130116()
    print("\n=========================================================================")
    print("1. GSE130116 (Witkowski et al., Cancer Cell 2020) SAMPLE-LEVEL METRICS")
    print("=========================================================================")
    print(res130.to_string(index=False))

    print("\n=========================================================================")
    print("2. GSE130116 ACROSS-STAGE IMMUNE & PRO-B ARREST STATISTICAL TESTS")
    print("=========================================================================")
    print(stats130.to_string(index=False))

    ann132 = analyze_gse132509()
    # Summarize cell composition per sample in GSE132509
    sample_col = ann132.columns[0]
    ctype_col = ann132.columns[-1]
    comp132 = pd.crosstab(ann132[sample_col], ann132[ctype_col], normalize="index") * 100.0
    comp132 = comp132.round(2).reset_index()
    print("\n=========================================================================")
    print("3. GSE132509 (Caron et al., Nat Commun 2020) SAMPLE CELL COMPOSITION (%)")
    print("=========================================================================")
    print(comp132.to_string(index=False))

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "1_GSE130116_Stats", "GSE130116 (Cancer Cell 2020) BM Naive/CM T-Cell & Pro-B Arrest Validation Stats", stats130)
    write_sheet(wb, "2_GSE130116_Samples", "GSE130116 Sample-Level Single-Cell Immune & Blast Composition (n=24)", res130)
    write_sheet(wb, "3_GSE132509_Comp", "GSE132509 (Nat Commun 2020) Sample Cell-Type Composition (%)", comp132)
    wb.save(OUT_XLSX)
    print(f"\nSaved External scRNA Validation Excel -> {OUT_XLSX}")


if __name__ == "__main__":
    main()
