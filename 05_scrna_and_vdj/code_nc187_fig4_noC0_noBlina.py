#!/usr/bin/env python3
"""
code_nc187_fig4_noC0_noBlina.py
Modified from code_nc129_figure4_final_complete.py:
  1. Removed Quiescent Cluster C0 from Panel 4b, Panel 4c3, and plot source sheets.
  2. Removed Blinatumomab (Blina+ vs Blina-) comparison from Panel 4e (retaining Dual MRD only).
  3. Kept GSE130116 external validation panels (4d Pro-B Arrest, 4f Exhausted T) and unified styling.
  4. Saves outputs to finalized_NC_revision/ without overwriting prior master workbooks.
"""

import os
import glob
import subprocess
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

warnings.filterwarnings("ignore")

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.edgecolor"] = "#1E293B"
plt.rcParams["axes.linewidth"] = 0.85
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
SWEEP_DIR = os.path.join(BASE_DIR, "Patient_Level_Association_Sweep")
EXT_DIR = os.path.join(BASE_DIR, "external_validation")
TMP_105_DIR = os.path.join(BASE_DIR, "final_tables", "tmp_nc105")
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_FIG_DIR = os.path.join(FINAL_ROOT, "main_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_FIG_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
MASTER_52_TSV = os.path.join(SWEEP_DIR, "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv")
ALL_UMAP_TSV = os.path.join(BASE_DIR, "All_Cells_UMAP_Coordinates.tsv")
B_UMAP_TSV = os.path.join(BASE_DIR, "B_Lineage_UMAP_Coordinates.tsv")
GSE130116_XLSX = os.path.join(EXT_DIR, "GSE130116_Validation.xlsx")
R_105A_SCRIPT = os.path.join(BASE_DIR, "code", "code_nc105a_extract_stage_baalc.R")
R_BIN = "/home/dyu/miniconda3/envs/seurat_env/bin/Rscript"

OUT_PDF = os.path.join(OUT_FIG_DIR, "Figure4_Developmental_Arrest_Main_NoC0_NoBlina.pdf")
OUT_PNG = os.path.join(OUT_FIG_DIR, "Figure4_Developmental_Arrest_Main_NoC0_NoBlina.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Fig4_NoC0_NoBlina.xlsx")

PALETTE = {
    "navy": "#3C5488",
    "slate": "#8491B4",
    "cyan": "#4DBBD5",
    "terracotta": "#D96B52",
    "sage": "#5E8C7F",
    "sand": "#B09C85",
    "plum": "#7E6148",
    "dark_text": "#0F172A",
}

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


def format_pval(pv):
    """Format exact P-value cleanly without truncating small values to 0.000."""
    if not np.isfinite(pv):
        return "P = N/A"
    if pv < 0.001:
        return f"P = {pv:.2e}"
    return f"P = {pv:.4f}"


def parse_mrd_strict(series):
    s = series.astype("string").str.strip()
    out = pd.Series(np.nan, index=s.index, dtype=float)
    out.loc[s.str.startswith("Positive", na=False)] = 1.0
    out.loc[s.str.startswith("Negative", na=False)] = 0.0
    return out


def safe_merge_preserve_locked(base_df, new_df, source_tag):
    """Merge new patient-level features onto base_df without overwriting locked columns."""
    if new_df is None or len(new_df) == 0 or "Patient_ID" not in new_df.columns:
        return base_df

    ndf = new_df.copy()
    ndf["Patient_ID"] = ndf["Patient_ID"].astype(str).str.strip()
    assert ndf["Patient_ID"].is_unique, f"Duplicate Patient_IDs detected in {source_tag}"

    overlap_cols = [c for c in ndf.columns if c in base_df.columns and c != "Patient_ID"]
    if overlap_cols:
        chk = pd.merge(
            base_df[["Patient_ID"] + overlap_cols],
            ndf[["Patient_ID"] + overlap_cols],
            on="Patient_ID",
            suffixes=("_locked", f"_{source_tag}"),
        )
        cols_to_drop = []
        rename_map = {}
        for c in overlap_cols:
            v_lock = pd.to_numeric(chk[f"{c}_locked"], errors="coerce").values
            v_new = pd.to_numeric(chk[f"{c}_{source_tag}"], errors="coerce").values
            if np.isfinite(v_lock).any() or np.isfinite(v_new).any():
                is_same = np.allclose(v_lock, v_new, rtol=1e-5, atol=1e-6, equal_nan=True)
            else:
                is_same = (chk[f"{c}_locked"].astype(str) == chk[f"{c}_{source_tag}"].astype(str)).all()

            if is_same:
                cols_to_drop.append(c)
            else:
                rename_map[c] = f"{c}_{source_tag}"

        ndf = ndf.drop(columns=cols_to_drop).rename(columns=rename_map)

    return pd.merge(base_df, ndf, on="Patient_ID", how="left", validate="one_to_one")


def upsert_source_sheet(wb, sheet_name, title_text, df_in):
    """Create or replace a formatted sheet in the Excel workbook."""
    sname = sheet_name[:31]
    if sname in wb.sheetnames:
        del wb[sname]
    ws = wb.create_sheet(title=sname)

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
        svals = [str(v) for v in df_in.iloc[:100, ci - 1].tolist()]
        mlen = max([len(str(cname))] + [len(s) for s in svals])
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 48)


def ensure_baalc_tables():
    """Ensure patient-level overall and stage-specific BAALC tables exist."""
    ov_fp = os.path.join(TMP_105_DIR, "B_BAALC_patient_overall.tsv")
    st_fp = os.path.join(TMP_105_DIR, "B_BAALC_patient_by_stage.tsv")
    if not (os.path.exists(ov_fp) and os.path.exists(st_fp)):
        assert os.path.exists(R_105A_SCRIPT), f"Missing R extraction script: {R_105A_SCRIPT}"
        subprocess.run([R_BIN, R_105A_SCRIPT], check=True)
    return ov_fp, st_fp


def load_sc52_cohort():
    ov_fp, st_fp = ensure_baalc_tables()

    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    assert clin["Patient_ID"].is_unique

    clin["MRD_VDJ_Pos"] = parse_mrd_strict(clin["MRD_VDJ"])
    clin["MRD_Flow_Pos"] = parse_mrd_strict(clin["MRD_Flow"])
    clin["Dual_MRD_Pos"] = np.where(
        (clin["MRD_Flow_Pos"] == 1.0) | (clin["MRD_VDJ_Pos"] == 1.0),
        1.0,
        np.where((clin["MRD_Flow_Pos"] == 0.0) & (clin["MRD_VDJ_Pos"] == 0.0), 0.0, np.nan),
    )

    sc_df = pd.read_csv(MASTER_52_TSV, sep="\t")
    sc_df["Patient_ID"] = sc_df["Patient_ID"].astype(str).str.strip()
    assert len(sc_df) == 52 and sc_df["Patient_ID"].is_unique
    sc_df = sc_df.drop(columns=[c for c in sc_df.columns if c.endswith(".y")])
    sc_df.columns = [c[:-2] if c.endswith(".x") else c for c in sc_df.columns]

    for extra_fp in sorted(glob.glob(os.path.join(SWEEP_DIR, "*.tsv"))):
        if extra_fp == MASTER_52_TSV:
            continue
        edf = pd.read_csv(extra_fp, sep="\t")
        if "Patient_ID" in edf.columns and len(edf) == 52:
            sc_df = safe_merge_preserve_locked(sc_df, edf, source_tag=os.path.basename(extra_fp).replace(".tsv", ""))

    df52 = safe_merge_preserve_locked(sc_df, clin, source_tag="clin_meta")
    assert len(df52) == 52

    baalc_ov = pd.read_csv(ov_fp, sep="\t")
    df52 = safe_merge_preserve_locked(df52, baalc_ov, source_tag="baalc_nc105a")
    assert len(df52) == 52

    baalc_st = pd.read_csv(st_fp, sep="\t")
    baalc_st["Patient_ID"] = baalc_st["Patient_ID"].astype(str).str.strip()
    baalc_st = pd.merge(baalc_st, df52[["Patient_ID", "Dual_MRD_Pos"]], on="Patient_ID", how="inner", validate="many_to_one")

    df52["ProB_Blast_Pct"] = pd.to_numeric(df52["B_inB_Pct_Pro_B_Blast"], errors="raise")
    assert int((df52["Dual_MRD_Pos"] == 1).sum()) == 8 and int((df52["Dual_MRD_Pos"] == 0).sum()) == 44
    return df52, baalc_st


def load_locked_gse130116_cohort():
    """Load locked GSE130116 external validation cohort (24 samples across 11 subjects)."""
    assert os.path.exists(GSE130116_XLSX), f"Missing locked external cohort file: {GSE130116_XLSX}"
    ext_df = pd.read_excel(GSE130116_XLSX, sheet_name="2_Sample_Level_Metrics", header=1)

    req_cols = [
        "GSM_ID", "Sample_Title", "Patient_Prefix", "Clinical_Stage",
        "Total_QC_Cells", "T_Cells_n", "B_Cells_n",
        "Naive_CM_Pct_in_T", "Exhausted_Pct_in_T", "ProB_Arrest_Pct_in_B"
    ]
    missing = set(req_cols) - set(ext_df.columns)
    assert not missing, f"Missing required columns in GSE130116_Validation.xlsx: {missing}"
    assert len(ext_df) == 24 and ext_df["GSM_ID"].is_unique

    ext_df["Patient_Prefix"] = ext_df["Patient_Prefix"].astype(str).str.strip()
    ext_df["Clinical_Stage"] = ext_df["Clinical_Stage"].astype(str).str.strip()
    return ext_df


def plot_box_jitter(ax, groups_list, labels_list, colors_list, ylabel, p_text, show_medians=False, bar_w=0.30, x_fontsize=7.8, ylim_top_mult=0.38):
    """Draw box + jitter plot with strict non-empty finite group validation."""
    clean_groups = []
    for idx_g, (g, lbl) in enumerate(zip(groups_list, labels_list)):
        arr = pd.to_numeric(pd.Series(g), errors="coerce").dropna().values.astype(float)
        arr = arr[np.isfinite(arr)]
        if len(arr) < 2:
            raise ValueError(f"Group '{lbl}' (index {idx_g}) has fewer than 2 valid observations (n={len(arr)})")
        clean_groups.append(arr)

    positions = list(range(len(clean_groups)))
    bp = ax.boxplot(
        clean_groups, positions=positions, widths=bar_w, patch_artist=True,
        showfliers=False, medianprops=dict(color="#0F172A", linewidth=1.4)
    )
    for patch, col in zip(bp["boxes"], colors_list):
        patch.set_facecolor(col)
        patch.set_alpha(0.36)
        patch.set_edgecolor(col)
        patch.set_linewidth(1.1)

    rng = np.random.default_rng(52)
    all_v = np.concatenate(clean_groups)
    ymax = float(np.max(all_v))
    ymin = float(np.min(all_v))
    span = max(ymax - ymin, 0.25)

    for pos, g_vals, col in zip(positions, clean_groups, colors_list):
        ax.scatter(rng.normal(pos, 0.045, len(g_vals)), g_vals, color=col, s=18, alpha=0.88, zorder=3)
        if show_medians:
            med_v = float(np.median(g_vals))
            ax.text(pos, np.max(g_vals) + 0.04 * span, f"{med_v:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=PALETTE["dark_text"])

    ax.set_ylim(ymin - 0.08 * span, ymax + ylim_top_mult * span)
    ax.set_xlim(-0.58, len(clean_groups) - 0.42)

    ax.text(
        0.5, 0.96, p_text,
        transform=ax.transAxes, ha="center", va="top", fontsize=7.5, fontweight="bold", color=PALETTE["dark_text"],
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.6)
    )
    ax.set_xticks(positions)
    ax.set_xticklabels(labels_list, fontsize=x_fontsize, fontweight="bold", color=PALETTE["dark_text"])
    ax.set_ylabel(ylabel, fontsize=8.8, fontweight="bold", color=PALETTE["dark_text"])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", labelsize=8.2)


def render_global_umap(ax, fp, max_cells=45000):
    """Render global bone marrow UMAP and return plotted coordinates."""
    udf = pd.read_csv(fp, sep="\t")
    req_cols = ["Cell_ID", "UMAP_1", "UMAP_2", "Lineage_Label"]
    assert set(req_cols).issubset(set(udf.columns))
    if len(udf) > max_cells:
        udf = udf.sample(n=max_cells, random_state=42).copy()

    global_colors = {
        "B_Lineage": "#3C5488",
        "T_Cells": "#4DBBD5",
        "NK_Cells": "#5E8C7F",
        "Myeloid": "#D48472",
        "HSPC_Myeloid_Progenitor": "#B09C85",
        "Erythroid": "#C97A7E",
        "Ambiguous_Intermediate": "#CBD5E1",
    }
    for cat in sorted(udf["Lineage_Label"].astype(str).unique()):
        sub_u = udf[udf["Lineage_Label"].astype(str) == cat]
        lbl_clean = cat.replace("_", " ").replace("HSPC Myeloid Progenitor", "HSPC/Myeloid Prog.")
        ax.scatter(sub_u["UMAP_1"], sub_u["UMAP_2"], s=1.0, alpha=0.68, color=global_colors.get(cat, "#94A3B8"), label=lbl_clean, rasterized=True)

    ax.set_xlabel("UMAP 1", fontsize=8.6, fontweight="bold")
    ax.set_ylabel("UMAP 2", fontsize=8.6, fontweight="bold")
    ax.set_title("BM Global Immune Landscape", fontsize=9.2, fontweight="bold", color=PALETTE["dark_text"], pad=6)
    ax.legend(frameon=False, fontsize=6.8, markerscale=5.0, loc="upper center", bbox_to_anchor=(0.48, -0.16), ncol=2, columnspacing=0.8, handletextpad=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=7.8)
    return udf[req_cols].reset_index(drop=True)


def render_b_lineage_umap(ax, fp, max_cells=45000):
    """Render B-lineage developmental UMAP and return plotted coordinates."""
    udf = pd.read_csv(fp, sep="\t")
    req_cols = ["Cell_ID", "UMAP_1", "UMAP_2", "Stage_Label"]
    assert set(req_cols).issubset(set(udf.columns))
    udf = udf[~udf["Stage_Label"].astype(str).str.contains("Minor_Microcluster", case=False, na=False)].copy()
    if len(udf) > max_cells:
        udf = udf.sample(n=max_cells, random_state=42).copy()

    b_stage_order = [
        ("HSC-like_Blast", "#3C5488", "HSC-like Blast"),
        ("Pro-B_Blast", "#4DBBD5", "Pro-B Blast"),
        ("Pre-B_Blast", "#5E8C7F", "Pre-B Blast"),
        ("Mature_B", "#8491B4", "Mature B"),
        ("Cycling_BALL_Blast", "#D96B52", "Cycling B-ALL Blast"),
    ]
    present_cats = set(udf["Stage_Label"].astype(str).unique())
    for raw_name, col, clean_lbl in b_stage_order:
        if raw_name in present_cats:
            sub_u = udf[udf["Stage_Label"].astype(str) == raw_name]
            ax.scatter(sub_u["UMAP_1"], sub_u["UMAP_2"], s=1.0, alpha=0.70, color=col, label=clean_lbl, rasterized=True)

    ax.set_xlabel("UMAP 1", fontsize=8.6, fontweight="bold")
    ax.set_ylabel("UMAP 2", fontsize=8.6, fontweight="bold")
    ax.set_title("B-Lineage Developmental Continuum", fontsize=9.2, fontweight="bold", color=PALETTE["dark_text"], pad=6)
    ax.legend(frameon=False, fontsize=6.8, markerscale=5.0, loc="upper center", bbox_to_anchor=(0.50, -0.16), ncol=2, columnspacing=0.8, handletextpad=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=7.8)
    return udf[req_cols].reset_index(drop=True)


def main():
    df52, baalc_st = load_sc52_cohort()
    ext_df = load_locked_gse130116_cohort()
    n_tot = len(df52)

    mrd_pos = df52[df52["Dual_MRD_Pos"] == 1]
    mrd_neg = df52[df52["Dual_MRD_Pos"] == 0]
    x_lbl_mrd = [f"Dual MRD+\n(n={len(mrd_pos)})", f"Dual MRD-\n(n={len(mrd_neg)})"]

    # =========================================================================
    # CLEAN 3-ROW PUBLICATION LAYOUT (13.8 x 16.5 in; NO C0, NO BLINA)
    # =========================================================================
    fig = plt.figure(figsize=(13.8, 16.5))
    gs = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.05, 0.96, 0.94],
        hspace=0.52,
    )

    # -------------------------------------------------------------------------
    # ROW 1: PANEL 4a (Dual UMAP) + PANEL 4b (Pro-B% vs Dual MRD ONLY)
    # -------------------------------------------------------------------------
    gs_row1 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0], width_ratios=[1.05, 1.05, 0.90], wspace=0.36)
    ax_4a1 = fig.add_subplot(gs_row1[0])
    ax_4a2 = fig.add_subplot(gs_row1[1])
    ax_4b = fig.add_subplot(gs_row1[2])

    umap_global_plotted = render_global_umap(ax_4a1, ALL_UMAP_TSV)
    umap_b_plotted = render_b_lineage_umap(ax_4a2, B_UMAP_TSV)
    ax_4a1.text(-0.14, 1.12, f"a  Single-Cell Bone Marrow & B-Lineage Landscape (n = {n_tot})", transform=ax_4a1.transAxes, fontsize=10.6, fontweight="bold", color=PALETTE["dark_text"])

    _, p_4b = stats.mannwhitneyu(mrd_pos["ProB_Blast_Pct"].dropna(), mrd_neg["ProB_Blast_Pct"].dropna(), alternative="two-sided")
    plot_box_jitter(
        ax_4b, [mrd_pos["ProB_Blast_Pct"], mrd_neg["ProB_Blast_Pct"]],
        x_lbl_mrd, [PALETTE["terracotta"], PALETTE["navy"]],
        "Pro-B Blast (% of B)",
        f"{format_pval(p_4b)}\n({mrd_pos['ProB_Blast_Pct'].median():.1f}% vs {mrd_neg['ProB_Blast_Pct'].median():.1f}%)",
        show_medians=False, bar_w=0.28, x_fontsize=7.8
    )
    ax_4b.set_title(f"b  Pro-B Blast vs. Dual MRD (n = {n_tot})", loc="left", fontsize=10.4, fontweight="bold", color=PALETTE["dark_text"], pad=14)

    # -------------------------------------------------------------------------
    # ROW 2: PANEL 4c — Full-Width BAALC Triplet (Stage, MRD, Pro-B% Scatter)
    # -------------------------------------------------------------------------
    gs_4c = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1], width_ratios=[1.22, 0.82, 1.06], wspace=0.34)
    ax_4c1 = fig.add_subplot(gs_4c[0])
    ax_4c2 = fig.add_subplot(gs_4c[1])
    ax_4c3 = fig.add_subplot(gs_4c[2])

    # 4c1: Patient-level BAALC across B-cell developmental stages (paired Friedman test)
    stage_specs_4c1 = [
        ("HSC-like_Blast", "HSC-like\nBlast", PALETTE["navy"]),
        ("Pro-B_Blast", "Pro-B\nBlast", PALETTE["cyan"]),
        ("Pre-B_Blast", "Pre-B\nBlast", PALETTE["sage"]),
        ("Mature_B", "Mature\nB", PALETTE["slate"]),
        ("Cycling_BALL_Blast", "Cycling\nBlast", PALETTE["terracotta"]),
    ]
    st_keys = [s[0] for s in stage_specs_4c1]
    st_ge10 = baalc_st[baalc_st["Stage_Cells"] >= 10].copy()
    st_groups_4c1 = [st_ge10.loc[st_ge10["Stage"] == st_k, "BAALC_Mean"].dropna().values for st_k in st_keys]
    st_labels_4c1 = [f"{lbl}\n(n={len(g)})" for (_, lbl, _), g in zip(stage_specs_4c1, st_groups_4c1)]
    st_colors_4c1 = [col for _, _, col in stage_specs_4c1]

    piv_4c1 = st_ge10.pivot(index="Patient_ID", columns="Stage", values="BAALC_Mean")[st_keys].dropna()
    n_paired_4c1 = len(piv_4c1)
    _, p_4c1_friedman = stats.friedmanchisquare(*[piv_4c1[k].values for k in st_keys])

    plot_box_jitter(
        ax_4c1, st_groups_4c1, st_labels_4c1, st_colors_4c1,
        "Stage BAALC Mean Expression",
        f"Paired Friedman (n = {n_paired_4c1} complete): {format_pval(p_4c1_friedman)}",
        show_medians=False, bar_w=0.34, x_fontsize=7.3, ylim_top_mult=0.34
    )
    ax_4c1.set_title("c  BAALC Progenitor-Associated Expression & Dual MRD Correlates", loc="left", fontsize=10.6, fontweight="bold", color=PALETTE["dark_text"], pad=14)

    # 4c2: Patient-level overall B-cell BAALC vs Dual MRD
    b_mrd_p = mrd_pos["B_BAALC_Mean"].dropna()
    b_mrd_n = mrd_neg["B_BAALC_Mean"].dropna()
    _, p_4c2 = stats.mannwhitneyu(b_mrd_p, b_mrd_n, alternative="two-sided")

    plot_box_jitter(
        ax_4c2, [b_mrd_p, b_mrd_n], x_lbl_mrd, [PALETTE["terracotta"], PALETTE["navy"]],
        "Patient B-Cell BAALC Mean",
        f"{format_pval(p_4c2)}\n({b_mrd_p.median():.4f} vs {b_mrd_n.median():.4f})",
        show_medians=False, bar_w=0.28, x_fontsize=7.6, ylim_top_mult=0.36
    )

    # 4c3: Patient-level BAALC vs Pro-B Blast % ONLY (colored by Dual MRD status)
    rho_bp, p_bp = stats.spearmanr(df52["ProB_Blast_Pct"].values, df52["B_BAALC_Mean"].values)
    ax_4c3.scatter(
        mrd_neg["ProB_Blast_Pct"], mrd_neg["B_BAALC_Mean"],
        color=PALETTE["navy"], s=28, alpha=0.84, edgecolors="white", linewidths=0.45,
        label=f"Dual MRD- (n={len(mrd_neg)})",
    )
    ax_4c3.scatter(
        mrd_pos["ProB_Blast_Pct"], mrd_pos["B_BAALC_Mean"],
        color=PALETTE["terracotta"], s=38, alpha=0.92, edgecolors="white", linewidths=0.5,
        label=f"Dual MRD+ (n={len(mrd_pos)})",
    )
    ax_4c3.text(
        0.04, 0.96,
        f"Spearman ρ = {rho_bp:+.3f}\n{format_pval(p_bp)}",
        transform=ax_4c3.transAxes, ha="left", va="top", fontsize=7.8, fontweight="bold", color=PALETTE["dark_text"],
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.6),
    )
    ymax_4c3 = float(df52["B_BAALC_Mean"].max())
    ax_4c3.set_xlim(0, 96)
    ax_4c3.set_ylim(-0.06 * ymax_4c3, ymax_4c3 * 1.28)
    ax_4c3.set_xlabel("Pro-B Blast Abundance (% of B)", fontsize=8.6, fontweight="bold", color=PALETTE["dark_text"])
    ax_4c3.set_ylabel("Patient B-Cell BAALC Mean", fontsize=8.8, fontweight="bold", color=PALETTE["dark_text"])
    ax_4c3.legend(loc="upper right", frameon=False, fontsize=7.6)
    ax_4c3.spines["top"].set_visible(False)
    ax_4c3.spines["right"].set_visible(False)
    ax_4c3.tick_params(labelsize=8.2)

    # -------------------------------------------------------------------------
    # ROW 3: PANEL 4d (External Pro-B) + PANEL 4e (Naive/CM T vs MRD ONLY) + PANEL 4f (External Tex)
    # -------------------------------------------------------------------------
    gs_row3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[2], width_ratios=[1.12, 0.92, 0.96], wspace=0.36)
    ax_4d = fig.add_subplot(gs_row3[0])
    ax_4e = fig.add_subplot(gs_row3[1])
    ax_4f = fig.add_subplot(gs_row3[2])

    # 4d: External Pro-B arrest state (GSE130116)
    stage_order_4d = [
        ("Healthy", PALETTE["sage"]),
        ("Diagnosis", PALETTE["terracotta"]),
        ("Remission", PALETTE["slate"]),
        ("Relapse", PALETTE["plum"]),
    ]
    d_groups = [ext_df.loc[ext_df["Clinical_Stage"] == st_n, "ProB_Arrest_Pct_in_B"].values for st_n, _ in stage_order_4d]
    d_labels = [f"{st_n}\n(n={len(g)})" for (st_n, _), g in zip(stage_order_4d, d_groups)]
    d_colors = [col for _, col in stage_order_4d]

    diag_df = ext_df[ext_df["Clinical_Stage"] == "Diagnosis"]
    hlth_df = ext_df[ext_df["Clinical_Stage"] == "Healthy"]
    _, p_4d_diag_vs_hlth = stats.mannwhitneyu(
        diag_df["ProB_Arrest_Pct_in_B"].values, hlth_df["ProB_Arrest_Pct_in_B"].values, alternative="two-sided"
    )

    plot_box_jitter(
        ax_4d, d_groups, d_labels, d_colors,
        "Pro-B Arrest Blast (% of B)",
        f"Diagnosis (n=7) vs. Healthy (n=4): {format_pval(p_4d_diag_vs_hlth)}",
        show_medians=True, bar_w=0.28, x_fontsize=7.3, ylim_top_mult=0.40
    )
    ax_4d.set_title("d  External Pro-B State (GSE130116, 24 samples)", loc="left", fontsize=10.2, fontweight="bold", color=PALETTE["dark_text"], pad=12)

    # 4e: Baseline Naive/CM T-cell depletion vs Dual MRD ONLY (no Blina)
    t_mem_col = "T_inT_Pct_Naive___Central_Memory_T_cells"
    t_mrd_p = mrd_pos[t_mem_col].dropna()
    t_mrd_n = mrd_neg[t_mem_col].dropna()
    _, p_4e = stats.mannwhitneyu(t_mrd_p, t_mrd_n, alternative="two-sided")
    plot_box_jitter(
        ax_4e, [t_mrd_p, t_mrd_n],
        [f"Dual MRD+\n(n={len(t_mrd_p)})", f"Dual MRD-\n(n={len(t_mrd_n)})"],
        [PALETTE["terracotta"], PALETTE["navy"]],
        "BM Naive/CM T (% of T)",
        f"{format_pval(p_4e)}\n({np.median(t_mrd_p):.2f}% vs {np.median(t_mrd_n):.2f}%)",
        show_medians=False, bar_w=0.28, x_fontsize=7.6
    )
    ax_4e.set_title(f"e  Baseline Naive/CM T vs. Dual MRD (n = {n_tot})", loc="left", fontsize=10.2, fontweight="bold", color=PALETTE["dark_text"], pad=12)

    # 4f: External immune-state comparison (Paired Relapse vs Remission Exhausted T cells)
    rel_ext = ext_df[ext_df["Clinical_Stage"] == "Relapse"].set_index("Patient_Prefix")
    rem_ext = ext_df[ext_df["Clinical_Stage"] == "Remission"].set_index("Patient_Prefix")
    paired_pids_4f = sorted(set(rel_ext.index).intersection(set(rem_ext.index)))
    assert len(paired_pids_4f) == 6

    g_rel_exh_all = rel_ext["Exhausted_Pct_in_T"].values
    g_rem_exh_all = rem_ext["Exhausted_Pct_in_T"].values
    _, p_4f_paired = stats.wilcoxon(
        rel_ext.loc[paired_pids_4f, "Exhausted_Pct_in_T"].values,
        rem_ext.loc[paired_pids_4f, "Exhausted_Pct_in_T"].values,
        alternative="two-sided",
    )

    plot_box_jitter(
        ax_4f, [g_rel_exh_all, g_rem_exh_all],
        [f"Relapse BM\n(n={len(g_rel_exh_all)})", f"Remission BM\n(n={len(g_rem_exh_all)})"],
        [PALETTE["terracotta"], PALETTE["navy"]],
        "Exhausted T Cells (% of T)",
        f"Paired Wilcoxon (n=6): {format_pval(p_4f_paired)}\n({np.median(g_rel_exh_all):.1f}% vs {np.median(g_rem_exh_all):.1f}%)",
        show_medians=False, bar_w=0.28, x_fontsize=7.6
    )
    ax_4f.set_title("f  External T-Cell State (GSE130116)", loc="left", fontsize=10.2, fontweight="bold", color=PALETTE["dark_text"], pad=12)

    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight")
    plt.close(fig)

    # Export clean Source Data workbook (no C0, no Blina)
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    ext_cols = ["GSM_ID", "Sample_Title", "Patient_Prefix", "Clinical_Stage", "Total_QC_Cells", "T_Cells_n", "B_Cells_n", "ProB_Arrest_Pct_in_B", "Exhausted_Pct_in_T"]
    for sname, stitle, sdf in [
        ("Fig4a1_Global_UMAP", f"Figure 4a1: Global BM UMAP (plotted n = {len(umap_global_plotted)} cells)", umap_global_plotted),
        ("Fig4a2_BLineage_UMAP", f"Figure 4a2: B-Lineage UMAP (plotted n = {len(umap_b_plotted)} cells)", umap_b_plotted),
        ("Fig4b_ProB_DualMRD", f"Figure 4b: Pro-B Blast (% of B) vs Day 46 Dual MRD ({format_pval(p_4b)})", df52[["Patient_ID", "Dual_MRD_Pos", "ProB_Blast_Pct"]]),
        ("Fig4c1_BAALC_ByStage", f"Figure 4c1: BAALC Across B-Cell Stages (Paired Friedman n={n_paired_4c1}, {format_pval(p_4c1_friedman)})", st_ge10[["Patient_ID", "Dual_MRD_Pos", "Stage", "Stage_Cells", "BAALC_Mean", "BAALC_PctPos"]]),
        ("Fig4c23_BAALC_MRD_ProB", f"Figure 4c2-4c3: BAALC vs Dual MRD ({format_pval(p_4c2)}) & Pro-B% (rho={rho_bp:+.3f}, {format_pval(p_bp)})", df52[["Patient_ID", "Dual_MRD_Pos", "B_BAALC_Mean", "B_BAALC_PctPos", "ProB_Blast_Pct"]]),
        ("Fig4d_External_ProB", f"Figure 4d: GSE130116 Pro-B Arrest (Diagnosis n=7 vs Healthy n=4, {format_pval(p_4d_diag_vs_hlth)})", ext_df[ext_cols]),
        ("Fig4e_NaiveCM_T_DualMRD", f"Figure 4e: Baseline Naive/CM T (% of T) vs Day 46 Dual MRD ({format_pval(p_4e)})", df52[["Patient_ID", "Dual_MRD_Pos", t_mem_col]]),
        ("Fig4f_External_Tex", f"Figure 4f: GSE130116 Exhausted T (Paired Relapse vs Remission n=6, {format_pval(p_4f_paired)})", ext_df[ext_cols]),
    ]:
        upsert_source_sheet(wb, sname, stitle, sdf)
    wb.save(OUT_XLSX)

    print(f"Saved Figure 4 PDF -> {OUT_PDF}")
    print(f"Saved Figure 4 PNG -> {OUT_PNG}")
    print(f"Saved SourceData   -> {OUT_XLSX}")
    print(f"[4b] Pro-B% vs Dual MRD: {format_pval(p_4b)}")
    print(f"[4c] 4c1 Paired Friedman (n={n_paired_4c1}): {format_pval(p_4c1_friedman)} | 4c2 BAALC vs Dual MRD: {format_pval(p_4c2)} | 4c3 BAALC vs Pro-B% rho={rho_bp:+.3f} ({format_pval(p_bp)})")
    print(f"[4d] External Pro-B (Diag vs Healthy): {format_pval(p_4d_diag_vs_hlth)}")
    print(f"[4e] Naive/CM T vs Dual MRD: {format_pval(p_4e)}")
    print(f"[4f] External Exhausted T (Paired n=6): {format_pval(p_4f_paired)}")


if __name__ == "__main__":
    main()
