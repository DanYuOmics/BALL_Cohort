#!/usr/bin/env python3
"""
code_nc197_fig5_locked_abcd_v3.py
Publication-Grade Main Figure 5 (Panels 5a-5d) v3 — Visual Polish & Larger Typography.

Updates from v2:
  1. Increased font sizes across panel titles, Panel 5a row labels, banners, and all legends.
  2. Expanded left/top margins and pad_inches to eliminate clipping of Panel 5a labels/title.
  3. Fixed DDN23019383 label clipping in Panel 5b by aligning horizontally left (matching 5c)
     and adding bottom y-axis breathing room.
  4. Moved SubMut < 5 / >= 5 legends in Panels 5b-5c directly below the upper-right stats box
     to avoid overlapping dots at x = 0.
  5. Enlarged typography, markers, and legend spacing in Panel 5d.
"""

from __future__ import annotations

import os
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
plt.rcParams["axes.linewidth"] = 0.9
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_MAIN_DIR = os.path.join(FINAL_ROOT, "main_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_MAIN_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
PAIRED42_TSV = os.path.join(BASE_DIR, "fig5_crossmodal_audit_nc193", "Fig5_Paired42_With_CNV_and_Pseudotime.tsv")
B_PROG_TSV = os.path.join(
    BASE_DIR, "tpm", "fig5_transcriptional_programs",
    "Patient_Stage_Transcriptional_Programs_Paired42.tsv",
)

OUT_PDF = os.path.join(OUT_MAIN_DIR, "Figure5_MultiOmics_Integration_Main_v3.pdf")
OUT_PNG = os.path.join(OUT_MAIN_DIR, "Figure5_MultiOmics_Integration_Main_v3.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Fig5_Main.xlsx")

PAL = {
    "navy": "#3C5488",
    "slate": "#8491B4",
    "cyan": "#4DBBD5",
    "terracotta": "#D96B52",
    "sage": "#5E8C7F",
    "sand": "#B09C85",
    "plum": "#7E6148",
    "teal_deep": "#2A9D8F",
    "violet": "#8E7CC3",
    "crimson": "#A63A50",
    "dark": "#0F172A",
    "light_bg": "#F8FAFC",
    "na_gray": "#D1D5DB",
    "wt_gray": "#F1F5F9",
}

CFG_ORDER = ["SNV_Neg", "Clonal_Only", "Single_Subclone", "Multi_Subclone"]
CFG_BANNER = {
    "SNV_Neg": "Panel SNV/InDel-\nnegative (n=8)",
    "Clonal_Only": "Clonal-Only\n(n=11)",
    "Single_Subclone": "Single-Subclone\n(n=18)",
    "Multi_Subclone": "Multi-Subclone\n(n=5)",
}
CFG_COLORS = {
    "SNV_Neg": "#8491B4",
    "Clonal_Only": "#5E8C7F",
    "Single_Subclone": "#4DBBD5",
    "Multi_Subclone": "#7E6148",
}

# Unified Excel styling
XL_NAVY = PatternFill("solid", fgColor="1B365D")
XL_HDR = PatternFill("solid", fgColor="334E68")
XL_ZEBRA = PatternFill("solid", fgColor="F8FAFC")
XL_WHITE = PatternFill("solid", fgColor="FFFFFF")
XL_TF = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
XL_HF = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BF = Font(name="Calibri", size=10, color="102A43")
XL_BDR = Border(
    left=Side(style="thin", color="CBD5E1"),
    right=Side(style="thin", color="CBD5E1"),
    top=Side(style="thin", color="CBD5E1"),
    bottom=Side(style="thin", color="CBD5E1"),
)
XL_HDR_BDR = Border(
    left=Side(style="thin", color="CBD5E1"),
    right=Side(style="thin", color="CBD5E1"),
    top=Side(style="medium", color="1B365D"),
    bottom=Side(style="medium", color="1B365D"),
)


def write_sheet(wb: openpyxl.Workbook, name: str, title: str, df: pd.DataFrame) -> None:
    """Write a styled Source Data sheet."""
    ws = wb.create_sheet(title=name[:31])
    if df is None or df.empty:
        ws.cell(1, 1, title)
        return
    nc = len(df.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=nc)
    c1 = ws.cell(1, 1, title)
    c1.font, c1.fill = XL_TF, XL_NAVY
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 25
    ws.row_dimensions[2].height = 22
    for ci, col in enumerate(df.columns, 1):
        cell = ws.cell(2, ci, str(col))
        cell.font, cell.fill, cell.border = XL_HF, XL_HDR, XL_HDR_BDR
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for ri, row in enumerate(df.itertuples(index=False), 3):
        ws.row_dimensions[ri].height = 19
        fill = XL_ZEBRA if ri % 2 == 0 else XL_WHITE
        for ci, val in enumerate(row, 1):
            v = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(ri, ci, v)
            cell.font, cell.fill, cell.border = XL_BF, fill, XL_BDR
            if isinstance(v, (int, np.integer)):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(v, (float, np.floating)):
                cell.number_format = "0.00E+00" if (0 < abs(v) < 1e-4) else "#,##0.0000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(nc)}{len(df) + 2}"
    for ci, col in enumerate(df.columns, 1):
        widths = [len(str(col))] + [len(str(x)) for x in df.iloc[:100, ci - 1]]
        ws.column_dimensions[get_column_letter(ci)].width = min(max(widths) + 3, 46)


def zscore_safe(arr: np.ndarray) -> np.ndarray:
    s = pd.to_numeric(pd.Series(arr), errors="coerce")
    sd = s.std(ddof=0)
    if not np.isfinite(sd) or sd == 0:
        return np.zeros(len(s))
    return ((s - s.mean()) / sd).to_numpy(dtype=float)


def partial_spearman(x: pd.Series, y: pd.Series, cov: pd.Series) -> tuple[int, float, float]:
    """Rank-residualized partial Spearman correlation conditional on cov."""
    sub = pd.DataFrame({
        "x": pd.to_numeric(x, errors="coerce"),
        "y": pd.to_numeric(y, errors="coerce"),
        "c": pd.to_numeric(cov, errors="coerce"),
    }).dropna()
    n = len(sub)
    rx = stats.rankdata(sub["x"].to_numpy(float))
    ry = stats.rankdata(sub["y"].to_numpy(float))
    rc = stats.rankdata(sub["c"].to_numpy(float))
    Z = np.column_stack([np.ones(n), rc])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    rho = float(np.corrcoef(ex, ey)[0, 1])
    t_val = rho * np.sqrt((n - 3) / max(1.0 - rho ** 2, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_val), df=n - 3))
    return n, rho, pval


def load_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load locked 42-patient paired matrix and B-lineage proliferation programmes."""
    df = pd.read_csv(PAIRED42_TSV, sep="\t")
    df["Patient_ID"] = df["Patient_ID"].astype(str).str.strip()
    assert len(df) == 42 and df["Patient_ID"].is_unique

    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    age_col = next(c for c in ["Age_at_Diagnosis_Months", "Age_Months", "Age"] if c in clin.columns)
    age_m = pd.to_numeric(clin[age_col], errors="coerce")
    wbc = pd.to_numeric(clin["WBC"], errors="coerce")
    clin["NCI_HR"] = np.where(
        age_m.isna() & wbc.isna(), np.nan,
        ((age_m >= 120.0) | (age_m < 12.0) | (wbc >= 50.0)).astype(float),
    )

    mol_raw = clin["WHO_ICC_Molecular_Subtype"].fillna("Untested").astype(str).str.strip().replace({"": "Untested", "nan": "Untested"})
    gp_raw = clin["Clinical_G_Banding_Ploidy_Status"].fillna("Untested").astype(str).str.strip()
    merged_sub = []
    for ms, gp in zip(mol_raw, gp_raw):
        is_hhd = "high-hyperdiploid" in gp.lower() or "51-67" in gp.lower()
        if ms not in {"Unclassified", "Untested", "Unknown"}:
            merged_sub.append(ms)
        elif is_hhd:
            merged_sub.append("HHD")
        elif ms == "Unclassified":
            merged_sub.append("NOS")
        else:
            merged_sub.append("Untested")
    clin["Subtype_Combined"] = merged_sub

    df = df.merge(clin[["Patient_ID", "NCI_HR", "Subtype_Combined"]], on="Patient_ID", how="left", validate="one_to_one")
    df.loc[df["Clonal_Config_4Class"] == "SNV_Neg", "Effective_Cluster_Num_expH"] = np.nan

    bp = pd.read_csv(B_PROG_TSV, sep="\t")
    bp["Patient_ID"] = bp["Patient_ID"].astype(str).str.strip()

    for stg, cname in [("HSC-like_Blast", "HSC_Prolif_G2MS"), ("Pre-B_Blast", "PreB_Prolif_G2MS")]:
        sub_b = bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= 10)][["Patient_ID", "Prog_Proliferation_G2M_S"]].rename(
            columns={"Prog_Proliferation_G2M_S": cname}
        )
        df = df.merge(sub_b, on="Patient_ID", how="left")

    df["Cfg_Order"] = pd.Categorical(df["Clonal_Config_4Class"], categories=CFG_ORDER, ordered=True)
    df = df.sort_values(
        ["Cfg_Order", "Subclonal_Mut_Count", "Total_SNV_Count", "Patient_ID"],
        ascending=[True, False, False, True],
    ).reset_index(drop=True)
    return df, bp


def render_panel_5a(gs_slot, fig, df: pd.DataFrame) -> None:
    """Panel 5a: Micro-tile landscape grouped by 4 clonal configurations (larger labels & legend)."""
    n42 = len(df)
    gs_a = gridspec.GridSpecFromSubplotSpec(
        6, 1, subplot_spec=gs_slot,
        height_ratios=[0.48, 0.90, 0.30, 1.24, 0.68, 1.12], hspace=0.14,
    )
    ax_ban = fig.add_subplot(gs_a[0])
    ax_t1 = fig.add_subplot(gs_a[1])
    ax_t2 = fig.add_subplot(gs_a[2])
    ax_t3 = fig.add_subplot(gs_a[3])
    ax_t4 = fig.add_subplot(gs_a[4])
    ax_leg = fig.add_subplot(gs_a[5])

    tw, th = 0.56, 0.62
    toff, ypad = tw / 2.0, (1.0 - th) / 2.0
    lbl_fs = 10.6

    cum = 0
    for cfg in CFG_ORDER:
        cnt = int((df["Clonal_Config_4Class"] == cfg).sum())
        ax_ban.add_patch(plt.Rectangle((cum - toff, 0.06), cnt - (1.0 - tw), 0.88, facecolor=CFG_COLORS[cfg], alpha=0.93, lw=0))
        ax_ban.text(
            cum + (cnt - 1) / 2.0, 0.50, CFG_BANNER[cfg],
            ha="center", va="center", fontsize=8.8, fontweight="bold", color="white", linespacing=1.12,
        )
        cum += cnt
    ax_ban.set_xlim(-0.6, n42 - 0.4); ax_ban.set_ylim(0, 1.0)
    ax_ban.set_yticks([0.50]); ax_ban.set_yticklabels(["Clonal Config."], fontsize=lbl_fs, fontweight="bold", color=PAL["dark"])
    ax_ban.tick_params(axis="y", pad=6)
    ax_ban.set_xticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax_ban.spines[sp].set_visible(False)
    ax_ban.set_title(
        "a  Integrated Genomic–Cellular Landscape Across Mutation-Defined Clonal Configurations (n = 42)",
        loc="left", fontsize=12.8, fontweight="bold", color=PAL["dark"], pad=16,
    )

    def add_dividers(ax):
        c = 0
        for cfg in CFG_ORDER[:-1]:
            c += int((df["Clonal_Config_4Class"] == cfg).sum())
            ax.axvline(x=c - 0.5, color=PAL["dark"], ls="--", lw=1.1, zorder=6)

    cmap_snv = plt.get_cmap("Blues")
    t1_specs = [
        ("Total_SNV_Count", "Total SNVs", False),
        ("Subclonal_Mut_Count", "Subclonal Mut", False),
        ("LowVAF_Mut_Count", "Low-VAF Mut (<5%)", False),
        ("Effective_Cluster_Num_expH", "Effective Clones exp(H)", True),
    ]
    for ri, (col, _, na_neg) in enumerate(t1_specs):
        vals = pd.to_numeric(df[col], errors="coerce")
        vmax = max(float(vals.max(skipna=True)), 1.0)
        y_pos = (3 - ri) + ypad
        for xi, v in enumerate(vals):
            if pd.isna(v):
                fc = PAL["na_gray"]
            elif v == 0 and not na_neg:
                fc = PAL["wt_gray"]
            else:
                fc = cmap_snv(0.22 + 0.72 * (float(v) / vmax))
            ax_t1.add_patch(plt.Rectangle((xi - toff, y_pos), tw, th, color=fc, lw=0))
    add_dividers(ax_t1)
    ax_t1.set_xlim(-0.6, n42 - 0.4); ax_t1.set_ylim(0, 4)
    ax_t1.set_yticks([0.5, 1.5, 2.5, 3.5]); ax_t1.set_yticklabels([x[1] for x in t1_specs][::-1], fontsize=lbl_fs, color=PAL["dark"])
    ax_t1.tick_params(axis="y", pad=6)
    ax_t1.set_xticks([])
    for sp in ["top", "right", "bottom"]:
        ax_t1.spines[sp].set_visible(False)

    max_cnv = max(float(df["Cytoband_Count"].max()), 1.0)
    cmap_cnv = plt.get_cmap("YlOrRd")
    for xi, v in enumerate(df["Cytoband_Count"]):
        ax_t2.add_patch(plt.Rectangle((xi - toff, ypad), tw, th, color=cmap_cnv(0.08 + 0.86 * (float(v) / max_cnv)), lw=0))
    add_dividers(ax_t2)
    ax_t2.set_xlim(-0.6, n42 - 0.4); ax_t2.set_ylim(0, 1)
    ax_t2.set_yticks([0.5]); ax_t2.set_yticklabels(["Cytoband CNV Count"], fontsize=lbl_fs, color=PAL["dark"])
    ax_t2.tick_params(axis="y", pad=6)
    ax_t2.set_xticks([])
    for sp in ["top", "right", "bottom"]:
        ax_t2.spines[sp].set_visible(False)

    t3_cols = ["BAALC_Mean", "ProB_Blast_Pct", "B_State_Shannon_Entropy", "HSC_Prolif_G2MS", "PreB_Prolif_G2MS", "NaiveCM_T_Pct"]
    t3_lbls = ["B-Cell BAALC", "Pro-B Blast (%)", "B-State Entropy", "HSC-like Prolif. (G2M/S)", "Pre-B Prolif. (G2M/S)", "Naïve/CM T (%)"]
    zmat = np.vstack([zscore_safe(df[c].to_numpy()) for c in t3_cols])
    cmap_z = plt.get_cmap("RdBu_r")
    for ri in range(len(t3_cols)):
        y_pos = (len(t3_cols) - 1 - ri) + ypad
        for xi in range(n42):
            raw_v = df[t3_cols[ri]].iloc[xi]
            fc = PAL["na_gray"] if pd.isna(raw_v) else cmap_z(np.clip((zmat[ri, xi] + 1.8) / 3.6, 0.0, 1.0))
            ax_t3.add_patch(plt.Rectangle((xi - toff, y_pos), tw, th, color=fc, lw=0))
    add_dividers(ax_t3)
    ax_t3.set_xlim(-0.6, n42 - 0.4); ax_t3.set_ylim(0, len(t3_cols))
    ax_t3.set_yticks([i + 0.5 for i in range(len(t3_cols))]); ax_t3.set_yticklabels(t3_lbls[::-1], fontsize=lbl_fs, color=PAL["dark"])
    ax_t3.tick_params(axis="y", pad=6)
    ax_t3.set_xticks([])
    for sp in ["top", "right", "bottom"]:
        ax_t3.spines[sp].set_visible(False)

    sub_cmap = {
        "ETV6::RUNX1": PAL["navy"],
        "TCF3::PBX1": PAL["cyan"],
        "ZNF384-rearranged": PAL["sage"],
        "KMT2A-rearranged": PAL["terracotta"],
        "DUX4-rearranged": PAL["violet"],
        "MEF2D-rearranged": PAL["violet"],
        "NUTM1-rearranged": PAL["sand"],
        "BCR::ABL1": PAL["crimson"],
        "HHD": PAL["teal_deep"],
        "NOS": "#94A3B8",
        "Untested": "#E2E8F0",
    }
    for xi, r in df.iterrows():
        c_mrd = PAL["terracotta"] if r["Dual_MRD_bin"] == 1.0 else PAL["sage"]
        c_nci = PAL["crimson"] if r["NCI_HR"] == 1.0 else (PAL["wt_gray"] if r["NCI_HR"] == 0.0 else PAL["na_gray"])
        c_sub = sub_cmap.get(r["Subtype_Combined"], "#94A3B8")
        ax_t4.add_patch(plt.Rectangle((xi - toff, 2 + ypad), tw, th, color=c_mrd, lw=0))
        ax_t4.add_patch(plt.Rectangle((xi - toff, 1 + ypad), tw, th, color=c_nci, lw=0))
        ax_t4.add_patch(plt.Rectangle((xi - toff, 0 + ypad), tw, th, color=c_sub, lw=0))
    add_dividers(ax_t4)
    ax_t4.set_xlim(-0.6, n42 - 0.4); ax_t4.set_ylim(0, 3)
    ax_t4.set_yticks([0.5, 1.5, 2.5]); ax_t4.set_yticklabels(["Subtype (incl. HHD)", "NCI Risk", "Day 46 Dual MRD"], fontsize=lbl_fs, color=PAL["dark"])
    ax_t4.tick_params(axis="y", pad=6)
    ax_t4.set_xticks([])
    for sp in ["top", "right", "bottom"]:
        ax_t4.spines[sp].set_visible(False)

    # Larger decoupled 4-row legend
    ax_leg.set_xlim(0, 100); ax_leg.set_ylim(0, 4.6); ax_leg.axis("off")

    def draw_items(yc, title, items, x0=0.0):
        ax_leg.text(x0, yc, title, ha="left", va="center", fontsize=9.2, fontweight="bold", color=PAL["dark"])
        cx = x0 + len(title) * 0.68 + 1.2
        for chex, ltxt in items:
            ax_leg.add_patch(plt.Rectangle((cx, yc - 0.25), 1.45, 0.50, facecolor=chex, edgecolor="#CBD5E1", lw=0.45))
            ax_leg.text(cx + 1.85, yc, ltxt, ha="left", va="center", fontsize=8.8, color=PAL["dark"])
            cx += 1.85 + len(ltxt) * 0.62 + 1.8

    draw_items(3.9, "Clonal Config:", [
        (CFG_COLORS["SNV_Neg"], "SNV/InDel-neg"),
        (CFG_COLORS["Clonal_Only"], "Clonal-Only"),
        (CFG_COLORS["Single_Subclone"], "Single-Subclone"),
        (CFG_COLORS["Multi_Subclone"], "Multi-Subclone"),
        (PAL["na_gray"], "N/A (exp(H)/<10 cells)"),
    ], x0=0.0)

    ax_leg.text(0.0, 2.75, "Cytoband CNV:", ha="left", va="center", fontsize=9.2, fontweight="bold", color=PAL["dark"])
    ax_leg.text(10.8, 2.75, "0", ha="left", va="center", fontsize=8.7)
    for gi, gv in enumerate(np.linspace(0.1, 0.95, 6)):
        ax_leg.add_patch(plt.Rectangle((12.3 + gi * 0.95, 2.50), 0.95, 0.50, facecolor=cmap_cnv(gv), lw=0))
    ax_leg.text(18.5, 2.75, f"{int(max_cnv)}", ha="left", va="center", fontsize=8.7)
    ax_leg.text(21.4, 2.75, "|", ha="center", va="center", fontsize=9.6, color="#94A3B8")
    ax_leg.text(22.8, 2.75, "scRNA Z-score:", ha="left", va="center", fontsize=9.2, fontweight="bold", color=PAL["dark"])
    ax_leg.text(34.3, 2.75, "-1.8", ha="left", va="center", fontsize=8.7)
    for zi, zv in enumerate(np.linspace(0.05, 0.95, 7)):
        ax_leg.add_patch(plt.Rectangle((37.6 + zi * 0.95, 2.50), 0.95, 0.50, facecolor=cmap_z(zv), lw=0))
    ax_leg.text(44.8, 2.75, "+1.8", ha="left", va="center", fontsize=8.7)
    ax_leg.text(49.0, 2.75, "|", ha="center", va="center", fontsize=9.6, color="#94A3B8")
    draw_items(2.75, "SNV/Clones:", [(PAL["wt_gray"], "0"), (cmap_snv(0.55), "Low"), (cmap_snv(0.92), "High")], x0=50.4)

    draw_items(1.60, "Subtype:", [
        (PAL["navy"], "ETV6::RUNX1"), (PAL["cyan"], "TCF3::PBX1"), (PAL["sage"], "ZNF384"),
        (PAL["terracotta"], "KMT2A"), (PAL["violet"], "DUX4/MEF2D"), (PAL["crimson"], "BCR::ABL1"),
        (PAL["teal_deep"], "HHD"), ("#94A3B8", "NOS"), ("#E2E8F0", "Untested"),
    ], x0=0.0)

    draw_items(0.45, "Clinical:", [
        (PAL["terracotta"], "Day 46 Dual MRD+"), (PAL["sage"], "Day 46 Dual MRD−"),
        (PAL["crimson"], "NCI High-Risk"), (PAL["wt_gray"], "NCI Standard-Risk"),
    ], x0=0.0)


def render_prolif_scatter(ax, pos_df: pd.DataFrame, bp: pd.DataFrame, stage_name: str, panel_title: str) -> pd.DataFrame:
    """Panels 5b & 5c: Subclonal mutation count vs proliferation score (mutation-positive only)."""
    sub_b = bp[(bp["Stage"] == stage_name) & (bp["Stage_Cells_N"] >= 10)][["Patient_ID", "Prog_Proliferation_G2M_S"]]
    m = pos_df.merge(sub_b, on="Patient_ID", how="inner").dropna(subset=["Subclonal_Mut_Count", "Prog_Proliferation_G2M_S"]).copy()
    rho, pv = stats.spearmanr(m["Subclonal_Mut_Count"], m["Prog_Proliferation_G2M_S"])
    _, prho, ppv = partial_spearman(m["Subclonal_Mut_Count"], m["Prog_Proliferation_G2M_S"], m["Total_SNV_Count"])

    rng = np.random.default_rng(12 if "HSC" in stage_name else 24)
    xj = m["Subclonal_Mut_Count"].to_numpy(float) + rng.uniform(-0.11, 0.11, len(m))
    y = m["Prog_Proliferation_G2M_S"].to_numpy(float)

    hi_mask = m["Subclonal_Mut_Count"].to_numpy(int) >= 5
    ax.scatter(xj[~hi_mask], y[~hi_mask], color=PAL["navy"], s=54, alpha=0.86, edgecolors="white", lw=0.6, zorder=3, label="SubMut < 5")
    ax.scatter(xj[hi_mask], y[hi_mask], color=PAL["terracotta"], marker="D", s=72, edgecolors=PAL["dark"], lw=0.75, zorder=4, label="SubMut ≥ 5")

    # Non-overlapping label offsets matching Panel 5c layout for both 5b and 5c
    label_offsets = {
        "DDN24026291": (-0.18, 0.030, "right", "bottom"),
        "DDN23019383": (-0.22, 0.000, "right", "center"),
        "DDN24026188": (-0.06, 0.028, "center", "bottom"),
    }
    for xp, yp, pid, sm in zip(xj[hi_mask], y[hi_mask], m.loc[hi_mask, "Patient_ID"], m.loc[hi_mask, "Subclonal_Mut_Count"]):
        dx, dy, ha, va = label_offsets.get(pid, (-0.16, 0.020, "right", "bottom"))
        ax.text(xp + dx, yp + dy, f"{pid} (n={int(sm)})", fontsize=7.6, color=PAL["terracotta"], fontweight="bold", ha=ha, va=va)

    ax.text(
        0.97, 0.96,
        f"Mutation-positive (n = {len(m)})\n"
        f"Spearman ρ = {rho:+.3f}, P = {pv:.4f}\n"
        f"Conditional on Total SNV:\n"
        f"  partial ρ = {prho:+.3f}, P = {ppv:.4f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color=PAL["dark"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor=PAL["light_bg"], edgecolor="#CBD5E1", lw=0.7),
    )

    # Bottom padding ensures DDN23019383 sits cleanly above x-axis
    ymax_v = float(np.max(y))
    ax.set_ylim(0.01, ymax_v * 1.10)
    ax.set_xticks([0, 1, 2, 3, 4, 5, 6])
    ax.set_xlim(-0.45, 6.45)
    ax.tick_params(axis="both", labelsize=9.8)
    ax.set_xlabel("Subclonal Mutation Count (Panel)", fontsize=10.6, fontweight="bold", color=PAL["dark"], labelpad=6)
    ax.set_ylabel("G2M/S Proliferation Score", fontsize=10.6, fontweight="bold", color=PAL["dark"], labelpad=6)
    # Place legend directly below the upper-right stats box
    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.66), frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.8)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.set_title(panel_title, loc="left", fontsize=12.4, fontweight="bold", color=PAL["dark"], pad=12)
    return m


def render_panel_5d(ax, pos_df: pd.DataFrame, bp: pd.DataFrame) -> pd.DataFrame:
    """Panel 5d: Effect-size comparison across all 4 B-lineage states (enlarged typography)."""
    stages = [
        ("HSC-like_Blast", "HSC-like\n(n = 33)"),
        ("Pro-B_Blast", "Pro-B\n(n = 34)"),
        ("Pre-B_Blast", "Pre-B\n(n = 34)"),
        ("Cycling_BALL_Blast", "Cycling B-ALL\n(n = 34)"),
    ]
    rows = []
    for stg, lbl in stages:
        sub_b = bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= 10)][["Patient_ID", "Prog_Proliferation_G2M_S"]]
        m = pos_df.merge(sub_b, on="Patient_ID", how="inner").dropna(
            subset=["Prog_Proliferation_G2M_S", "Subclonal_Mut_Count", "Effective_Cluster_Num_expH"]
        )
        r_sm, p_sm = stats.spearmanr(m["Subclonal_Mut_Count"], m["Prog_Proliferation_G2M_S"])
        n_p, r_pa, p_pa = partial_spearman(m["Subclonal_Mut_Count"], m["Prog_Proliferation_G2M_S"], m["Total_SNV_Count"])
        r_eh, p_eh = stats.spearmanr(m["Effective_Cluster_Num_expH"], m["Prog_Proliferation_G2M_S"])
        rows.append({
            "Stage": stg, "Label": lbl, "N": n_p,
            "SubMut_rho": float(r_sm), "SubMut_P": float(p_sm),
            "SubMut_adjSNV_rho": float(r_pa), "SubMut_adjSNV_P": float(p_pa),
            "expH_rho": float(r_eh), "expH_P": float(p_eh),
        })
    res = pd.DataFrame(rows)

    x = np.arange(len(res))
    offs = [-0.20, 0.0, 0.20]
    specs = [
        ("SubMut_rho", "o", PAL["navy"], "Subclonal Mut count (Spearman ρ)"),
        ("SubMut_adjSNV_rho", "s", PAL["terracotta"], "Subclonal Mut | Total SNV (partial Spearman ρ)"),
        ("expH_rho", "^", PAL["slate"], "Effective clone number exp(H) (Spearman ρ)"),
    ]

    ax.axhline(0.0, color="#64748B", ls="--", lw=1.2, zorder=1)
    for ox, (rcol, mk, col, lg) in zip(offs, specs):
        ax.vlines(x + ox, 0.0, res[rcol].to_numpy(float), color=col, lw=2.2, alpha=0.80, zorder=2)
        ax.scatter(x + ox, res[rcol].to_numpy(float), color=col, marker=mk, s=110, edgecolors=PAL["dark"], lw=0.7, zorder=3, label=lg)
        for xi, rv in zip(x + ox, res[rcol].to_numpy(float)):
            va = "top" if rv < 0 else "bottom"
            dy = -0.028 if rv < 0 else 0.028
            ax.text(xi, rv + dy, f"{rv:+.2f}", ha="center", va=va, fontsize=9.2, fontweight="bold", color=PAL["dark"])

    ax.set_xticks(x); ax.set_xticklabels(res["Label"].tolist(), fontsize=10.6, fontweight="bold", color=PAL["dark"])
    ax.tick_params(axis="y", labelsize=9.8)
    ax.set_ylim(-0.56, 0.27)
    ax.set_xlim(-0.55, 3.55)
    ax.set_ylabel("Correlation Coefficient (ρ or partial ρ)", fontsize=10.8, fontweight="bold", color=PAL["dark"], labelpad=6)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.04), ncol=3, frameon=False, fontsize=9.2, handletextpad=0.5, columnspacing=1.5)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.text(
        0.99, 0.04,
        "Nominal P values shown; 0/27 functional programmes passed BH-FDR < 0.05 (see caption & Source Data)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8.6, color="#475569", style="italic",
    )
    ax.set_title(
        "d  Effect-Size Comparison Across All Four B-Lineage States (Matched Patient Sets Within Each State)",
        loc="left", fontsize=12.4, fontweight="bold", color=PAL["dark"], pad=20,
    )
    return res


def main() -> None:
    df, bp = load_data()
    pos_df = df[df["Panel_SNV_Pos"] == 1].copy()
    assert len(pos_df) == 34

    fig = plt.figure(figsize=(16.0, 17.2))
    gs = gridspec.GridSpec(3, 1, height_ratios=[1.54, 0.90, 0.76], hspace=0.40)

    render_panel_5a(gs[0], fig, df)

    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], wspace=0.25)
    ax_5b = fig.add_subplot(gs_mid[0])
    ax_5c = fig.add_subplot(gs_mid[1])
    m_hsc = render_prolif_scatter(ax_5b, pos_df, bp, "HSC-like_Blast", "b  Subclonal Mutation Count vs. HSC-like Proliferation")
    m_preb = render_prolif_scatter(ax_5c, pos_df, bp, "Pre-B_Blast", "c  Subclonal Mutation Count vs. Pre-B Proliferation")

    ax_5d = fig.add_subplot(gs[2])
    res_5d = render_panel_5d(ax_5d, pos_df, bp)

    fig.subplots_adjust(left=0.23, right=0.97, top=0.94, bottom=0.055)
    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight", pad_inches=0.45)
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight", pad_inches=0.45)
    plt.close(fig)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    cols_5a = [
        "Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count",
        "LowVAF_Mut_Count", "Effective_Cluster_Num_expH", "Cytoband_Count",
        "BAALC_Mean", "ProB_Blast_Pct", "B_State_Shannon_Entropy",
        "HSC_Prolif_G2MS", "PreB_Prolif_G2MS", "NaiveCM_T_Pct",
        "Dual_MRD_bin", "NCI_HR", "Subtype_Combined",
    ]
    write_sheet(wb, "Fig5a_Landscape_n42", "Fig. 5a Source Data: 42-Patient Integrated Matrix Grouped by Clonal_Config_4Class", df[cols_5a])
    write_sheet(wb, "Fig5b_HSC_Prolif_n33", "Fig. 5b Source Data: Subclonal_Mut_Count vs HSC-like Proliferation (Mutation-Positive, n = 33)", m_hsc[["Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count", "Effective_Cluster_Num_expH", "Prog_Proliferation_G2M_S"]])
    write_sheet(wb, "Fig5c_PreB_Prolif_n34", "Fig. 5c Source Data: Subclonal_Mut_Count vs Pre-B Proliferation (Mutation-Positive, n = 34)", m_preb[["Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count", "Effective_Cluster_Num_expH", "Prog_Proliferation_G2M_S"]])
    write_sheet(wb, "Fig5d_4Stage_EffectSizes", "Fig. 5d Source Data: Raw SubMut, SNV-Conditional SubMut, and exp(H) Across 4 B-Lineage States (Matched Mut+ Sets per State)", res_5d)
    wb.save(OUT_XLSX)

    print(f"Saved Figure 5 v3 PDF -> {OUT_PDF}")
    print(f"Saved Figure 5 v3 PNG -> {OUT_PNG}")


if __name__ == "__main__":
    main()
