#!/usr/bin/env python3
"""
code_nc199_figs5_complete.py
Publication-Grade Supplementary Figure S5 (Panels S5a-S5d) and SourceData_FigS5_Complete.xlsx.

Reads finalized SourceData_Fig5_Complete.xlsx directly (no RDS reload required):
  - S5a: Q1 cellular composition x 5 signed effect sizes (per-column BH-FDR within Q1)
  - S5b: Q2 predefined functional programmes x 5 signed effect sizes (per-column BH-FDR within Q2)
  - S5c: Q3 sensitivity audit (Full cohort, LOO range, dynamically extracted top-1 / top-2 high-SubMut drops)
  - S5d: Exploratory WBC correlations with Fig. 5 DNA metrics and 4 B-lineage G2M/S scores
         comparing Paired42 vs MutPos-only cohorts (exact effective N per row; exp(H) NA in SNV_Neg).

No hardcoded counts, no hardcoded patient IDs.
Code annotations are written in English for journal submission reproducibility.
"""

from __future__ import annotations

import os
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

plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.edgecolor"] = "#1E293B"
plt.rcParams["axes.linewidth"] = 0.85
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_SUPP_DIR = os.path.join(FINAL_ROOT, "supplementary_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_SUPP_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

FIG5_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Fig5_Complete.xlsx")
MAT42_TSV = os.path.join(BASE_DIR, "fig5_crossmodal_audit_nc193", "Fig5_Paired42_With_CNV_and_Pseudotime.tsv")
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
B_PROG_TSV = os.path.join(
    BASE_DIR, "tpm", "fig5_transcriptional_programs",
    "Patient_Stage_Transcriptional_Programs_Paired42.tsv",
)

OUT_PDF = os.path.join(OUT_SUPP_DIR, "Supplementary_Figure_S5_CrossModal_Audit.pdf")
OUT_PNG = os.path.join(OUT_SUPP_DIR, "Supplementary_Figure_S5_CrossModal_Audit.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_FigS5_Complete.xlsx")

PAL = {
    "navy": "#3C5488",
    "slate": "#8491B4",
    "terracotta": "#D96B52",
    "dark": "#0F172A",
}

HEATMAP_SPECS = [
    ("Bin_PosVsNeg_r", "Bin_PosVsNeg_P", "FDR_Bin_PosVsNeg", "Pos vs Neg\n(rank-biserial r)"),
    ("SubMut_rho", "SubMut_P", "FDR_SubMut", "SubMut count\n(Spearman ρ)"),
    ("SubMut_condSNV_rho", "SubMut_condSNV_P", "FDR_SubMut_condSNV", "SubMut | SNV\n(partial ρ)"),
    ("expH_rho", "expH_P", "FDR_expH", "exp(H) Mut+\n(Spearman ρ)"),
    ("DualMRD_rb", "DualMRD_P", "FDR_DualMRD", "Day 46 MRD\n(rank-biserial r)"),
]

# Unified Excel styling (Deep Navy Title + Slate-Blue Header + Zebra Rows)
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
    """Write a formatted worksheet adhering to the unified Source Data specification."""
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
    ws.row_dimensions[2].height = 24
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


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted FDR."""
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan, dtype=float)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return out
    idx = np.argsort(p[ok])
    raw = p[ok][idx] * m / np.arange(1, m + 1, dtype=float)
    mono = np.clip(np.minimum.accumulate(raw[::-1])[::-1], 0.0, 1.0)
    tmp = np.empty(m, dtype=float)
    tmp[idx] = mono
    out[ok] = tmp
    return out


def add_per_column_fdr(df: pd.DataFrame) -> tuple[pd.DataFrame, int, int]:
    """Compute BH-FDR uniformly for every displayed heatmap column within a panel family."""
    out = df.copy()
    sig_cells = 0
    total_cells = 0
    for _, pcol, fcol, _ in HEATMAP_SPECS:
        pvals = pd.to_numeric(out[pcol], errors="coerce").to_numpy(float)
        fvals = bh_fdr(pvals)
        out[fcol] = fvals
        sig_cells += int(np.sum(np.isfinite(fvals) & (fvals < 0.05)))
        total_cells += int(np.sum(np.isfinite(fvals)))
    return out, sig_cells, total_cells


def pretty_feature_name(s: str) -> str:
    """Compact human-readable row labels for heatmaps."""
    return (
        str(s)
        .replace("Global_Pct_", "Global: ")
        .replace("B_inB_Pct_", "B (in B): ")
        .replace("T_inT_Pct_", "T (in T): ")
        .replace("Proliferation_G2M_S", "Prolif. (G2M/S)")
        .replace("Quiescence_Dormancy", "Quiescence")
        .replace("B_Maturation", "B Maturation")
        .replace("Stress_UPR_Ox", "Stress/UPR")
        .replace("Apoptosis_Drug_GC", "Apoptosis/GC")
        .replace("TNK_", "T/NK: ")
        .replace("Myel_", "Myeloid: ")
        .replace("_", " ")
    )


def compute_wbc_table() -> tuple[pd.DataFrame, list[str]]:
    """Compute WBC Spearman correlations and return top-2 MutPos IDs sorted by SubMut then Total SNV."""
    df = pd.read_csv(MAT42_TSV, sep="\t")
    df["Patient_ID"] = df["Patient_ID"].astype(str).str.strip()
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    clin["WBC_Val"] = pd.to_numeric(clin["WBC"], errors="coerce")
    df = df.merge(clin[["Patient_ID", "WBC_Val"]], on="Patient_ID", how="left", validate="one_to_one")
    df.loc[df["Clonal_Config_4Class"] == "SNV_Neg", "Effective_Cluster_Num_expH"] = np.nan

    bp = pd.read_csv(B_PROG_TSV, sep="\t")
    bp["Patient_ID"] = bp["Patient_ID"].astype(str).str.strip()
    for stg, lbl in [
        ("HSC-like_Blast", "Prolif_HSC-like"),
        ("Pro-B_Blast", "Prolif_Pro-B"),
        ("Pre-B_Blast", "Prolif_Pre-B"),
        ("Cycling_BALL_Blast", "Prolif_Cycling_BALL"),
    ]:
        sub = bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= 10)][["Patient_ID", "Prog_Proliferation_G2M_S"]].rename(
            columns={"Prog_Proliferation_G2M_S": lbl}
        )
        df = df.merge(sub, on="Patient_ID", how="left", validate="one_to_one")

    mut_pos = df[df["Panel_SNV_Pos"] == 1].copy()
    top2_ranked = mut_pos.sort_values(
        ["Subclonal_Mut_Count", "Total_SNV_Count", "Patient_ID"],
        ascending=[False, False, True],
    )["Patient_ID"].tolist()[:2]

    metrics = [
        ("Panel_SNV_Pos", "Panel SNV/InDel Pos (binary)", "DNA/Clonal"),
        ("Total_SNV_Count", "Total SNV count", "DNA/Clonal"),
        ("Subclonal_Mut_Count", "Subclonal Mut count", "DNA/Clonal"),
        ("LowVAF_Mut_Count", "Low-VAF Mut (<5%) count", "DNA/Clonal"),
        ("Effective_Cluster_Num_expH", "Effective clones exp(H)", "DNA/Clonal"),
        ("Prolif_HSC-like", "HSC-like G2M/S score", "B-lineage G2M/S"),
        ("Prolif_Pro-B", "Pro-B G2M/S score", "B-lineage G2M/S"),
        ("Prolif_Pre-B", "Pre-B G2M/S score", "B-lineage G2M/S"),
        ("Prolif_Cycling_BALL", "Cycling B-ALL G2M/S score", "B-lineage G2M/S"),
    ]
    rows = []
    for col, lbl, dom in metrics:
        for cohort_name, sub_df in [("Paired42", df), ("MutPos34", mut_pos)]:
            if col == "Panel_SNV_Pos" and cohort_name == "MutPos34":
                continue
            s = sub_df[["WBC_Val", col]].dropna()
            r, p = stats.spearmanr(s["WBC_Val"], s[col]) if len(s) >= 5 and s[col].nunique() > 1 else (np.nan, np.nan)
            rows.append({
                "Domain": dom,
                "Metric": lbl,
                "Column": col,
                "Cohort": cohort_name,
                "N_Effective": int(len(s)),
                "Spearman_rho": float(r),
                "Nominal_P": float(p),
            })
    return pd.DataFrame(rows), top2_ranked


def render_heatmap_panel(ax, df: pd.DataFrame, title: str, row_fs: float = 8.2, show_group_div: bool = False) -> object:
    """Render signed effect-size heatmap with uniform per-column BH-FDR marking."""
    mat = np.column_stack([pd.to_numeric(df[c[0]], errors="coerce").to_numpy(float) for c in HEATMAP_SPECS])
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.6, vmax=0.6, aspect="auto", interpolation="nearest")

    n_rows, n_cols = mat.shape
    for r in range(n_rows):
        for c, (_, pcol, fcol, _) in enumerate(HEATMAP_SPECS):
            val = mat[r, c]
            pval = pd.to_numeric(df[pcol].iloc[r], errors="coerce")
            fval = pd.to_numeric(df[fcol].iloc[r], errors="coerce")
            mark = ""
            if np.isfinite(fval) and fval < 0.05:
                mark = "†"
            elif np.isfinite(pval) and pval < 0.05:
                mark = "*"
            if mark:
                txt_col = "white" if abs(val) > 0.34 else PAL["dark"]
                ax.text(c, r, mark, ha="center", va="center", fontsize=11.0, fontweight="bold", color=txt_col)

    if show_group_div and "Module" in df.columns:
        mods = df["Module"].tolist()
        for i in range(1, len(mods)):
            if mods[i] != mods[i - 1]:
                ax.axhline(i - 0.5, color=PAL["dark"], lw=1.2)

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([c[3] for c in HEATMAP_SPECS], fontsize=8.4, fontweight="bold", color=PAL["dark"])
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([pretty_feature_name(x) for x in df["Feature"]], fontsize=row_fs, color=PAL["dark"])
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.7)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_title(title, loc="left", fontsize=10.8, fontweight="bold", color=PAL["dark"], pad=10)
    return im


def render_sensitivity_panel(ax, loo_df: pd.DataFrame, top2_ranked: list[str]) -> None:
    """Panel S5c: Dynamically read and verify dropped high-SubMut patient IDs from loo_df."""
    stages = [("HSC-like_Blast", "HSC-like\nProliferation", -0.14, PAL["navy"]),
              ("Pre-B_Blast", "Pre-B\nProliferation", 0.14, PAL["terracotta"])]

    d1_ids = str(loo_df.loc[loo_df["Audit_Type"] == "Drop_Top_1_High_SubMut", "Dropped_IDs"].iloc[0])
    d2_ids = str(loo_df.loc[loo_df["Audit_Type"] == "Drop_Top_2_High_SubMut", "Dropped_IDs"].iloc[0])
    expected_d1 = top2_ranked[0]
    expected_d2 = ",".join(sorted(top2_ranked[:2]))
    assert d1_ids == expected_d1, f"Top-1 mismatch: loo_df={d1_ids} vs ranked={expected_d1}"
    assert d2_ids == expected_d2, f"Top-2 mismatch: loo_df={d2_ids} vs ranked={expected_d2}"
    print(f"Verified S5c exclusion IDs by (SubMut desc, Total SNV desc): top-1={d1_ids}, top-2={d2_ids}")

    y_labels = [
        "Full cohort\n(Mut+)",
        "Leave-one-out\n(all single drops)",
        f"Drop top-1\n({d1_ids})",
        "Drop top-2\n(" + d2_ids.replace(",", ",\n") + ")",
    ]
    y_pos = np.array([3.0, 2.0, 1.0, 0.0])

    ax.axvline(0.0, color="#64748B", ls="--", lw=1.1, zorder=1)
    rng = np.random.default_rng(7)

    for stg, lbl, off, col in stages:
        sub = loo_df[loo_df["Stage"] == stg]
        loo_only = sub[sub["Audit_Type"] == "LOO_Single_Patient"]
        d1 = sub[sub["Audit_Type"] == "Drop_Top_1_High_SubMut"].iloc[0]
        d2 = sub[sub["Audit_Type"] == "Drop_Top_2_High_SubMut"].iloc[0]
        full_r = float(d1["Full_rho"])

        ax.scatter(full_r, y_pos[0] + off, color=col, s=95, edgecolors=PAL["dark"], lw=0.7, zorder=4, label=lbl.replace("\n", " "))
        ax.text(full_r - 0.008, y_pos[0] + off, f"{full_r:+.3f}", ha="right", va="center", fontsize=8.0, fontweight="bold", color=col)

        vals = loo_only["LOO_rho"].to_numpy(float)
        ax.plot([vals.min(), vals.max()], [y_pos[1] + off, y_pos[1] + off], color=col, lw=2.2, alpha=0.85, zorder=2)
        ax.scatter(vals, y_pos[1] + off + rng.uniform(-0.04, 0.04, len(vals)), color=col, s=16, alpha=0.38, lw=0, zorder=3)
        ax.text(vals.min() - 0.008, y_pos[1] + off, f"[{vals.min():+.3f}, {vals.max():+.3f}]", ha="right", va="center", fontsize=7.6, color=col)

        ax.scatter(float(d1["LOO_rho"]), y_pos[2] + off, color=col, marker="o", s=82, edgecolors=PAL["dark"], lw=0.7, zorder=4)
        ax.text(float(d1["LOO_rho"]) - 0.008, y_pos[2] + off, f"{float(d1['LOO_rho']):+.3f} (P={float(d1['LOO_P']):.3f})", ha="right", va="center", fontsize=7.7, color=col)

        ax.scatter(float(d2["LOO_rho"]), y_pos[3] + off, color=col, marker="o", s=82, edgecolors=PAL["dark"], lw=0.7, zorder=4)
        ax.text(float(d2["LOO_rho"]) + 0.018, y_pos[3] + off, f"{float(d2['LOO_rho']):+.3f} (P={float(d2['LOO_P']):.3f})", ha="left", va="center", fontsize=8.0, color=col)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_labels, fontsize=8.8, fontweight="bold", color=PAL["dark"])
    ax.set_xlim(-0.62, 0.08)
    ax.set_ylim(-0.52, 3.52)
    ax.set_xlabel("Spearman ρ (Subclonal Mutation Count vs. G2M/S Proliferation Score)", fontsize=9.4, fontweight="bold", color=PAL["dark"], labelpad=6)
    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.98), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.4)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.set_title("S5c  Sensitivity of SubMut–Proliferation Associations to Top SubMut Cases", loc="left", fontsize=10.8, fontweight="bold", color=PAL["dark"], pad=10)


def render_wbc_panel(ax, wbc_df: pd.DataFrame) -> None:
    """Panel S5d: Paired42 vs MutPos34 WBC correlations with exact effective N annotated."""
    order = [
        "Panel SNV/InDel Pos (binary)",
        "Total SNV count",
        "Subclonal Mut count",
        "Low-VAF Mut (<5%) count",
        "Effective clones exp(H)",
        "HSC-like G2M/S score",
        "Pro-B G2M/S score",
        "Pre-B G2M/S score",
        "Cycling B-ALL G2M/S score",
    ][::-1]
    y = np.arange(len(order))
    ax.axvline(0.0, color="#64748B", ls="--", lw=1.1, zorder=1)
    ax.axhline(3.5, color="#94A3B8", ls=":", lw=1.0, zorder=1)

    for yi, m_lbl in enumerate(order):
        r42 = wbc_df[(wbc_df["Metric"] == m_lbl) & (wbc_df["Cohort"] == "Paired42")]
        r34 = wbc_df[(wbc_df["Metric"] == m_lbl) & (wbc_df["Cohort"] == "MutPos34")]
        if not r42.empty:
            row = r42.iloc[0]
            rho, p, n = float(row["Spearman_rho"]), float(row["Nominal_P"]), int(row["N_Effective"])
            ax.plot([0, rho], [yi + 0.14, yi + 0.14], color=PAL["slate"], lw=1.8, zorder=2)
            ax.scatter(rho, yi + 0.14, color=PAL["slate"], marker="o", s=62, edgecolors=PAL["dark"], lw=0.6, zorder=3,
                       label="Paired42 (all)" if yi == 0 else None)
            mark = "*" if p < 0.05 else ""
            ha = "left" if rho >= 0 else "right"
            dx = 0.02 if rho >= 0 else -0.02
            ax.text(rho + dx, yi + 0.14, f"{rho:+.2f}{mark}", ha=ha, va="center", fontsize=8.1, color="#334155")
        if not r34.empty:
            row = r34.iloc[0]
            rho, p, n = float(row["Spearman_rho"]), float(row["Nominal_P"]), int(row["N_Effective"])
            ax.plot([0, rho], [yi - 0.14, yi - 0.14], color=PAL["terracotta"], lw=1.8, zorder=2)
            ax.scatter(rho, yi - 0.14, color=PAL["terracotta"], marker="s", s=58, edgecolors=PAL["dark"], lw=0.6, zorder=3,
                       label="MutPos34 (Mut+ only)" if yi == 0 else None)
            mark = "*" if p < 0.05 else ""
            ha = "left" if rho >= 0 else "right"
            dx = 0.02 if rho >= 0 else -0.02
            ax.text(rho + dx, yi - 0.14, f"{rho:+.2f}{mark}", ha=ha, va="center", fontsize=8.1, color=PAL["terracotta"])

    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=8.4, color=PAL["dark"])
    ax.set_xlim(-0.82, 0.72)
    ax.set_xlabel("Spearman ρ with Baseline WBC", fontsize=9.4, fontweight="bold", color=PAL["dark"], labelpad=6)
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.3)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.set_title("S5d  Exploratory WBC Associations: Paired42 vs. MutPos-Only (* nominal P < 0.05)", loc="left", fontsize=10.8, fontweight="bold", color=PAL["dark"], pad=10)


def main() -> None:
    q1_raw = pd.read_excel(FIG5_XLSX, sheet_name="Q1_Cellular_Composition", header=1)
    q2_raw = pd.read_excel(FIG5_XLSX, sheet_name="Q2_Functional_Programmes", header=1)
    loo_df = pd.read_excel(FIG5_XLSX, sheet_name="Q3_LOO_and_HighCount_Audit", header=1)
    wbc_df, top2_ranked = compute_wbc_table()

    # Dynamic per-column BH-FDR within each panel family (eliminates partial-FDR & hardcoded counts)
    q1_df, q1_sig, q1_tot = add_per_column_fdr(q1_raw)
    q2_df, q2_sig, q2_tot = add_per_column_fdr(q2_raw)

    comb = pd.concat([
        q1_df[["Module", "Feature", "N_Total", "KW4_P", "SubMut_condSNV_P", "FDR_KW4", "FDR_SubMut_condSNV"]],
        q2_df[["Module", "Feature", "N_Total", "KW4_P", "SubMut_condSNV_P", "FDR_KW4", "FDR_SubMut_condSNV"]],
    ], ignore_index=True)
    comb["FDR43_KW4_ref"] = bh_fdr(comb["KW4_P"].to_numpy(float))
    comb["FDR43_SubMut_condSNV_ref"] = bh_fdr(comb["SubMut_condSNV_P"].to_numpy(float))

    fig = plt.figure(figsize=(17.6, 16.8))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.52, 0.06, 0.90], width_ratios=[1.0, 1.08], hspace=0.46, wspace=0.52)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    gs_cb = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1, :], width_ratios=[0.26, 0.48, 0.26])
    cax = fig.add_subplot(gs_cb[0, 1])
    ax_c = fig.add_subplot(gs[2, 0])
    ax_d = fig.add_subplot(gs[2, 1])

    im_a = render_heatmap_panel(
        ax_a, q1_df,
        f"S5a  Q1: Cellular Composition ({len(q1_df)} features; {q1_sig}/{q1_tot} cells † FDR<0.05)",
        row_fs=8.8,
    )
    render_heatmap_panel(
        ax_b, q2_df,
        f"S5b  Q2: Functional Programmes ({len(q2_df)} features; {q2_sig}/{q2_tot} cells † FDR<0.05)",
        row_fs=8.2, show_group_div=True,
    )

    cbar = fig.colorbar(im_a, cax=cax, orientation="horizontal")
    cbar.set_label("Signed Effect Size (* nominal P < 0.05; † per-column BH-FDR < 0.05 within panel)", fontsize=9.0, fontweight="bold", color=PAL["dark"], labelpad=4)
    cbar.ax.tick_params(labelsize=8.6)

    render_sensitivity_panel(ax_c, loo_df, top2_ranked)
    render_wbc_panel(ax_d, wbc_df)

    fig.suptitle(
        "Supplementary Fig. S5 | Comprehensive Cross-Modal Associations and Sensitivity Analyses of Mutation-Defined Clonal Features",
        fontsize=13.2, fontweight="bold", color=PAL["dark"], y=0.975,
    )
    fig.subplots_adjust(left=0.17, right=0.97, top=0.92, bottom=0.055)
    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight", pad_inches=0.35)
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight", pad_inches=0.35)
    plt.close(fig)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "S5a_Q1_Composition_16", f"Supplementary Fig. S5a Source Data: All {len(q1_df)} Cellular Composition Features (Per-Column BH-FDR)", q1_df)
    write_sheet(wb, "S5b_Q2_Programmes_27", f"Supplementary Fig. S5b Source Data: All {len(q2_df)} Predefined Functional Programmes (Per-Column BH-FDR)", q2_df)
    write_sheet(wb, "S5c_Q3_Sensitivity_LOO", "Supplementary Fig. S5c Source Data: LOO Influence & High-SubMut Exclusion Audit (Ranked by SubMut, Total SNV)", loo_df)
    write_sheet(wb, "S5d_WBC_vs_Fig5_Metrics", "Supplementary Fig. S5d Source Data: Exploratory WBC Correlations (Paired42 vs MutPos34; Exact N per Metric)", wbc_df)
    write_sheet(wb, "Audit_FDR43_Reference", f"Audit Reference: Separate Family BH-FDR vs Combined {len(comb)}-Feature BH-FDR", comb)
    wb.save(OUT_XLSX)

    print(f"Q1 per-column BH-FDR<0.05: {q1_sig}/{q1_tot} | Q2 per-column BH-FDR<0.05: {q2_sig}/{q2_tot}")
    print(f"Saved Supplementary Fig. S5 PDF -> {OUT_PDF}")
    print(f"Saved Supplementary Fig. S5 PNG -> {OUT_PNG}")
    print(f"Saved SourceData_FigS5_Complete.xlsx -> {OUT_XLSX}")


if __name__ == "__main__":
    main()
