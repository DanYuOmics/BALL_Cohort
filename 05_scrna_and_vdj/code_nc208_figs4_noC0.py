#!/usr/bin/env python3
"""
code_nc208_figs4_noC0.py
One-page 4x2 Supplementary Figure S4 (S4a-S4h) and SourceData_FigS4_NoC0.xlsx.
Replaces S4f (Pro-B/C0 correlation) with a dynamic horizontal dot plot of
BAALC-MRD association robustness across four analytical conditions (no C0, no
fabricated CIs, zero hardcoded statistics).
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
plt.rcParams["axes.linewidth"] = 0.95
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
SWEEP_DIR = os.path.join(BASE_DIR, "Patient_Level_Association_Sweep")
TMP_S4 = os.path.join(BASE_DIR, "final_tables", "tmp_figs4")
TMP_105 = os.path.join(BASE_DIR, "final_tables", "tmp_nc105")
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_FIG_DIR = os.path.join(FINAL_ROOT, "supp_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_FIG_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
MASTER_52_TSV = os.path.join(SWEEP_DIR, "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv")
BAALC_OVERALL_TSV = os.path.join(TMP_105, "B_BAALC_patient_overall.tsv")
QC_SAMPLE_TSV = os.path.join(BASE_DIR, "scRNA_QC_Audit", "01_scRNA_sample_qc_and_clinical_alignment.tsv")
GLOBAL_META_TSV = os.path.join(BASE_DIR, "scRNA_QC_Audit", "BALL_scRNA_clean_global_52patients_metadata.tsv")

OUT_PDF = os.path.join(OUT_FIG_DIR, "Supplementary_FigS4_OnePage_NoC0.pdf")
OUT_PNG = os.path.join(OUT_FIG_DIR, "Supplementary_FigS4_OnePage_NoC0.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_FigS4_NoC0.xlsx")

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

LINEAGE_LABEL_MAP = {
    "B_Lineage": "B-lineage (%)",
    "T_Cells": "T cells (%)",
    "NK_Cells": "NK cells (%)",
    "Myeloid": "Myeloid (%)",
    "Erythroid": "Erythroid (%)",
    "HSPC_Myeloid_Progenitor": "HSPC/myeloid prog. (%)",
    "Ambiguous_Intermediate": "Ambiguous/int. (%)",
}

NK_SHORT_MAP = {
    "Cytotoxic CD16+ NK cells": "Cytotoxic CD16+ NK",
    "Immature / Resting NK cells": "Immature/resting NK",
    "Low-Cytotoxic / B-Contact NK": "Low-cyto/B-contact NK",
    "Regulatory NK cells (CD56bright)": "Reg. CD56bright NK",
    "Minor Patient-Specific NK": "Minor pt-spec. NK",
}


def require_file(p: str, label: str) -> str:
    if not os.path.isfile(p):
        raise FileNotFoundError(f"Missing required input ({label}): {p}")
    return p


def parse_mrd_strict(series: pd.Series) -> pd.Series:
    s = series.astype("string").str.strip()
    out = pd.Series(np.nan, index=s.index, dtype=float)
    out.loc[s.str.startswith("Positive", na=False)] = 1.0
    out.loc[s.str.startswith("Negative", na=False)] = 0.0
    return out


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    idx = np.argsort(p[ok])
    raw = p[ok][idx] * m / np.arange(1, m + 1, dtype=float)
    mono = np.clip(np.minimum.accumulate(raw[::-1])[::-1], 0.0, 1.0)
    tmp = np.empty(m)
    tmp[idx] = mono
    q[ok] = tmp
    return q


def rank_biserial_mwu(g1: np.ndarray, g0: np.ndarray) -> tuple[float, float]:
    """Positive r => higher values in group 1 (Dual MRD+)."""
    n1, n0 = len(g1), len(g0)
    if n1 < 3 or n0 < 3:
        return np.nan, np.nan
    u_stat, p_val = stats.mannwhitneyu(g1, g0, alternative="two-sided")
    r_rb = float((2.0 * float(u_stat)) / (n1 * n0) - 1.0)
    return r_rb, float(p_val)


def rank_partial_corr(
    x: np.ndarray,
    y: np.ndarray,
    cont_covs: np.ndarray | None = None,
    cat_covs: np.ndarray | None = None,
) -> tuple[float, float, int]:
    """Rank-based partial Spearman correlation with exact df = n - 2 - k_cov."""
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    rx = stats.rankdata(x_arr)
    ry = stats.rankdata(y_arr)
    n = len(rx)

    blocks = [np.ones(n)]
    if cont_covs is not None:
        cc = np.asarray(cont_covs, dtype=float)
        if cc.ndim == 1:
            cc = cc.reshape(-1, 1)
        for j in range(cc.shape[1]):
            blocks.append(stats.rankdata(cc[:, j]))
    if cat_covs is not None:
        dc = np.asarray(cat_covs, dtype=float)
        if dc.ndim == 1:
            dc = dc.reshape(-1, 1)
        if dc.shape[1] > 0:
            blocks.append(dc)

    C = np.column_stack(blocks)
    rank_c = int(np.linalg.matrix_rank(C))
    if rank_c != C.shape[1]:
        raise ValueError("Rank-deficient covariate matrix in rank_partial_corr()")

    bx, _, _, _ = np.linalg.lstsq(C, rx, rcond=None)
    by, _, _, _ = np.linalg.lstsq(C, ry, rcond=None)
    ex = rx - C @ bx
    ey = ry - C @ by
    denom = np.sqrt(np.sum(ex ** 2) * np.sum(ey ** 2))
    r = float(np.sum(ex * ey) / denom) if denom > 0 else np.nan
    df_p = n - 2 - (rank_c - 1)
    t_val = r * np.sqrt(df_p / max(1.0 - r * r, 1e-12))
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=df_p))
    return r, p_val, df_p


def compute_baalc_robustness_table(df52: pd.DataFrame) -> pd.DataFrame:
    """Dynamically compute the 4 BAALC-MRD robustness tests (no C0, no hardcoding)."""
    req_cols = ["Dual_MRD", "B_BAALC_Mean", "B_inB_Pct_Pro_B_Blast", "B_UMIDepth_Median", "B_Total_Cells", "Is_G_HHD"]
    sub = df52[req_cols].apply(pd.to_numeric, errors="coerce").dropna().copy()
    if len(sub) != 52:
        raise ValueError(f"Expected 52 complete patients for BAALC robustness, got {len(sub)}")

    y = sub["Dual_MRD"].values
    baalc = sub["B_BAALC_Mean"].values
    prob = sub["B_inB_Pct_Pro_B_Blast"].values
    umi = sub["B_UMIDepth_Median"].values
    b_cnt = sub["B_Total_Cells"].values
    hhd = sub["Is_G_HHD"].values

    specs = [
        ("Unadjusted", "None", None, None),
        ("Pro-B-adjusted", "Pro-B blast (% of B)", prob, None),
        ("Technical-adjusted", "Median UMI depth + B-cell count", np.column_stack([umi, b_cnt]), None),
        ("HHD-adjusted", "Confirmed HHD (G-banding)", None, hhd.reshape(-1, 1)),
    ]
    rows = []
    for label, cov_desc, cont_c, cat_c in specs:
        if cont_c is None and cat_c is None:
            rho, pval = stats.spearmanr(baalc, y)
            df_v = len(sub) - 2
        else:
            rho, pval, df_v = rank_partial_corr(baalc, y, cont_covs=cont_c, cat_covs=cat_c)
        rows.append({
            "Condition": label,
            "Covariates": cov_desc,
            "Evaluated_N": int(len(sub)),
            "DF": int(df_v),
            "Rho": float(rho),
            "TwoSided_P": float(pval),
        })
    return pd.DataFrame(rows)


def encode_outcome_tracks(clin: pd.DataFrame) -> pd.DataFrame:
    out = pd.DataFrame({"Patient_ID": clin["Patient_ID"].astype(str).str.strip()})
    mrd_vdj = parse_mrd_strict(clin["MRD_VDJ"])
    mrd_flow = parse_mrd_strict(clin["MRD_Flow"])
    # Strict OR-based dual MRD definition aligned with Fig. 4
    out["Dual_MRD"] = np.where(
        (mrd_vdj == 1.0) | (mrd_flow == 1.0),
        1.0,
        np.where((mrd_vdj == 0.0) & (mrd_flow == 0.0), 0.0, np.nan),
    )
    ev = clin["Event"].astype(str).str.strip()
    out["Event"] = np.where(ev == "1", 1.0, np.where(ev == "0", 0.0, np.nan))
    rel = clin["Relapse_Status"].astype(str).str.strip()
    out["Relapse"] = np.where(rel == "Relapsed", 1.0, np.where(ev == "0", 0.0, np.nan))
    blina_no = clin["Blina_Used"].astype(str).str.strip().eq("No")
    hsct_no = clin["HSCT"].astype(str).str.strip().eq("No")
    efs_ev = pd.to_numeric(clin["Event"], errors="coerce")
    out["ChemoOnly_EFS"] = np.where(
        blina_no & hsct_no,
        efs_ev,
        np.where(clin["Blina_Used"].isna() | clin["HSCT"].isna(), np.nan, -1.0),
    )
    g_ploidy = clin["Clinical_G_Banding_Ploidy_Status"].astype(str).str.strip()
    out["Is_G_HHD"] = (g_ploidy == "High-Hyperdiploid (51-67 chrs, G-banding)").astype(int)
    return out


def compute_global_lineage_props(meta_fp: str, patient_ids: pd.Series) -> pd.DataFrame:
    meta = pd.read_csv(require_file(meta_fp, "global metadata"), sep="\t", usecols=["orig.ident", "Major_Lineage"])
    meta["Patient_ID"] = meta["orig.ident"].astype(str).str.strip()
    meta = meta[meta["Patient_ID"].isin(set(patient_ids))]
    ct = pd.crosstab(meta["Patient_ID"], meta["Major_Lineage"])
    props = ct.div(ct.sum(axis=1).replace(0, np.nan), axis=0) * 100.0
    props = props.reindex(patient_ids).fillna(0.0)
    props.index.name = "Patient_ID"
    return props.reset_index()


def draw_dotplot_bottom_cbar(
    ax,
    df_dot: pd.DataFrame,
    title: str,
    cmap: str = "PuBu",
    label_map: dict[str, str] | None = None,
    x_rot: float = 55,
    x_fontsize: float = 8.4,
    y_fontsize: float = 8.8,
) -> None:
    groups = list(dict.fromkeys(df_dot["Group"].astype(str)))
    genes = list(dict.fromkeys(df_dot["Gene"].astype(str)))
    g_map = {g: i for i, g in enumerate(groups)}
    x_map = {m: j for j, m in enumerate(genes)}
    pct = pd.to_numeric(df_dot["Pct_Exp"], errors="coerce").fillna(0.0).clip(0, 100).values
    expr = pd.to_numeric(df_dot["Mean_Expr"], errors="coerce").fillna(0.0).values
    xs = [x_map[m] for m in df_dot["Gene"].astype(str)]
    ys = [g_map[g] for g in df_dot["Group"].astype(str)]
    sc = ax.scatter(xs, ys, s=np.maximum(pct * 1.9, 10.0), c=expr, cmap=cmap, edgecolors="#1E293B", linewidths=0.45)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=x_rot, ha="right", fontsize=x_fontsize, fontweight="bold")
    ax.set_yticks(range(len(groups)))
    y_labels = [
        (label_map.get(g, g.replace("_", " ")) if label_map else g.replace("_", " "))
        for g in groups
    ]
    ax.set_yticklabels(y_labels, fontsize=y_fontsize, fontweight="bold")
    ax.tick_params(axis="y", pad=4)
    ax.set_title(title, loc="left", fontsize=11.0, fontweight="bold", color=PALETTE["dark_text"], pad=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    cbar = plt.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.062, pad=0.30)
    cbar.ax.tick_params(labelsize=7.8)
    cbar.set_label("Mean expression", fontsize=8.2, fontweight="bold")


def write_sheet(wb, name: str, title: str, df: pd.DataFrame) -> None:
    ws = wb.create_sheet(title=name[:31])
    if df is None or df.empty:
        ws.cell(1, 1, title)
        return
    ncols = len(df.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(1, 1, title)
    c1.font = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
    c1.fill = PatternFill("solid", fgColor="1B365D")
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    for ci, col in enumerate(df.columns, 1):
        cell = ws.cell(2, ci, str(col))
        cell.font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="334E68")
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for ri, row in enumerate(df.itertuples(index=False), 3):
        fill = PatternFill("solid", fgColor="F8FAFC" if ri % 2 == 0 else "FFFFFF")
        for ci, val in enumerate(row, 1):
            cv = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(ri, ci, cv)
            cell.font = Font(name="Calibri", size=10, color="102A43")
            cell.fill = fill
            cell.border = Border(
                left=Side(style="thin", color="CBD5E1"),
                right=Side(style="thin", color="CBD5E1"),
                top=Side(style="thin", color="CBD5E1"),
                bottom=Side(style="thin", color="CBD5E1"),
            )
    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df)+2}"


def main() -> None:
    clin = pd.read_excel(require_file(CLIN_XLSX, "clinical metadata"), sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    tracks = encode_outcome_tracks(clin)

    sc = pd.read_csv(require_file(MASTER_52_TSV, "master 52 matrix"), sep="\t")
    sc["Patient_ID"] = sc["Patient_ID"].astype(str).str.strip()
    sc = sc.drop(columns=[c for c in sc.columns if c.endswith(".y")])
    sc.columns = [c[:-2] if c.endswith(".x") else c for c in sc.columns]
    track_cols = ["Dual_MRD", "Relapse", "Event", "ChemoOnly_EFS"]
    df52 = pd.merge(
        sc.drop(columns=[c for c in track_cols + ["Is_G_HHD"] if c in sc.columns]),
        tracks,
        on="Patient_ID",
        how="inner",
        validate="one_to_one",
    )

    # Merge locked overall BAALC + technical covariates (UMI depth, B-cell count)
    baalc_ov = pd.read_csv(require_file(BAALC_OVERALL_TSV, "locked BAALC overall"), sep="\t")
    baalc_ov["Patient_ID"] = baalc_ov["Patient_ID"].astype(str).str.strip()
    baalc_cols = ["Patient_ID", "B_BAALC_Mean", "B_UMIDepth_Median", "B_Total_Cells"]
    df52 = pd.merge(
        df52.drop(columns=[c for c in baalc_cols[1:] if c in df52.columns]),
        baalc_ov[baalc_cols],
        on="Patient_ID",
        how="inner",
        validate="one_to_one",
    )

    g_props = compute_global_lineage_props(GLOBAL_META_TSV, df52["Patient_ID"])
    raw_lineages = [c for c in g_props.columns if c != "Patient_ID"]
    rename_map = {c: f"Global_Pct_{c}" for c in raw_lineages}
    g_props = g_props.rename(columns=rename_map)
    lin_cols = list(rename_map.values())
    df52 = pd.merge(
        df52.drop(columns=[c for c in lin_cols if c in df52.columns]),
        g_props,
        on="Patient_ID",
        how="left",
        validate="one_to_one",
    )

    n_mrd_pos = int((df52["Dual_MRD"] == 1.0).sum())
    n_mrd_neg = int((df52["Dual_MRD"] == 0.0).sum())
    assert n_mrd_pos == 8 and n_mrd_neg == 44, f"Unexpected Dual MRD counts: pos={n_mrd_pos}, neg={n_mrd_neg}"

    robust_df = compute_baalc_robustness_table(df52)

    qc_df = pd.read_csv(require_file(QC_SAMPLE_TSV, "sample QC"), sep="\t")
    qc_df["orig.ident"] = qc_df["orig.ident"].astype(str).str.strip()
    qc52 = qc_df[qc_df["orig.ident"].isin(df52["Patient_ID"])].copy()

    g_dot = pd.read_csv(require_file(os.path.join(TMP_S4, "Global_MajorLineage_dotplot.tsv"), "global dotplot"), sep="\t")
    b_dot = pd.read_csv(require_file(os.path.join(TMP_S4, "B_Lineage_dotplot.tsv"), "B dotplot"), sep="\t")
    t_dot = pd.read_csv(require_file(os.path.join(TMP_S4, "T_Cells_dotplot.tsv"), "T dotplot"), sep="\t")
    nk_dot = pd.read_csv(require_file(os.path.join(TMP_S4, "NK_Cells_dotplot.tsv"), "NK dotplot"), sep="\t")
    t_umap = pd.read_csv(require_file(os.path.join(TMP_S4, "T_Cells_umap.tsv"), "T UMAP"), sep="\t")
    nk_umap = pd.read_csv(require_file(os.path.join(TMP_S4, "NK_Cells_umap.tsv"), "NK UMAP"), sep="\t")

    fig = plt.figure(figsize=(20.6, 20.4))
    gs = gridspec.GridSpec(
        4, 2,
        width_ratios=[1.08, 1.34], height_ratios=[0.92, 1.24, 0.96, 1.20], hspace=0.46, wspace=0.52,
    )
    fig.subplots_adjust(left=0.09, right=0.99, top=0.985, bottom=0.03)

    # S4a: 3 separate QC panels
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0, 0], wspace=0.38)
    qc_specs = [("Median_nFeature", "nFeature_RNA"), ("Median_nCount", "nCount_RNA"), ("Median_MT_Pct", "MT %")]
    ax_a0 = None
    for i, (col, lbl) in enumerate(qc_specs):
        ax = fig.add_subplot(gs_a[i])
        if i == 0:
            ax_a0 = ax
        if col in qc52.columns:
            vals = pd.to_numeric(qc52[col], errors="coerce").dropna().values
            rng = np.random.default_rng(10 + i)
            ax.boxplot(vals, positions=[0], widths=0.36, patch_artist=True, showfliers=False)
            ax.scatter(rng.normal(0, 0.05, len(vals)), vals, s=20, color=PALETTE["navy"], alpha=0.82)
            ax.set_xticks([0])
            ax.set_xticklabels(["Patients"], fontsize=9.2, fontweight="bold")
            ax.set_ylabel(lbl, fontsize=9.6, fontweight="bold")
            ax.tick_params(axis="y", labelsize=8.8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    ax_a0.set_title(f"S4a scRNA-seq QC Summary (n = {len(qc52)} patients)", loc="left", fontsize=11.0, fontweight="bold", pad=8)

    # S4b: Global lineage marker dotplot
    draw_dotplot_bottom_cbar(
        fig.add_subplot(gs[0, 1]),
        g_dot,
        "S4b Global Lineage Markers",
        cmap="Blues",
        label_map={k: v.replace(" (%)", "") for k, v in LINEAGE_LABEL_MAP.items()},
        x_rot=45,
        x_fontsize=8.8,
        y_fontsize=9.2,
    )

    # S4c: Global lineage composition (ordered by B-lineage %) + 4 tracks + compact summary
    gs_c = gridspec.GridSpecFromSubplotSpec(
        2, 2,
        subplot_spec=gs[1, 0],
        width_ratios=[3.00, 2.85],
        height_ratios=[1.0, 3.8],
        hspace=0.10,
        wspace=0.18,
    )
    ax_ct = fig.add_subplot(gs_c[0, 0])
    ax_ch = fig.add_subplot(gs_c[1, 0])
    ax_cs = fig.add_subplot(gs_c[1, 1])

    b_col = "Global_Pct_B_Lineage" if "Global_Pct_B_Lineage" in lin_cols else lin_cols[0]
    order_c = pd.to_numeric(df52[b_col], errors="coerce").fillna(0.0).argsort().values
    df_ord = df52.iloc[order_c].reset_index(drop=True)

    t_num = np.full((len(df_ord), len(track_cols)), np.nan)
    for j, tc in enumerate(track_cols):
        v = pd.to_numeric(df_ord[tc], errors="coerce").values
        t_num[v == -1.0, j] = 0.2
        t_num[v == 0.0, j] = 0.5
        t_num[v == 1.0, j] = 0.9
    cmap_t = plt.cm.coolwarm.copy()
    cmap_t.set_bad("#E2E8F0")
    ax_ct.imshow(t_num.T, cmap=cmap_t, aspect="auto", vmin=0, vmax=1)
    ax_ct.set_yticks(range(len(track_cols)))
    ax_ct.set_yticklabels(["Dual MRD", "Relapse", "Event", "Chemo EFS"], fontsize=8.6, fontweight="bold")
    ax_ct.tick_params(axis="y", pad=6)
    ax_ct.set_xticks([])
    ax_ct.set_title("S4c Global Lineage Composition & Clinical Tracks", loc="left", fontsize=11.0, fontweight="bold", pad=8)

    y_lin_labels = [LINEAGE_LABEL_MAP.get(c.replace("Global_Pct_", ""), c) for c in lin_cols]
    ax_ch.imshow(df_ord[lin_cols].values.T, cmap="YlGnBu", aspect="auto")
    ax_ch.set_yticks(range(len(lin_cols)))
    ax_ch.set_yticklabels(y_lin_labels, fontsize=9.0, fontweight="bold")
    ax_ch.tick_params(axis="y", pad=6)
    ax_ch.set_xlabel(f"Patients (n={len(df_ord)}, ordered by B-lineage %)", fontsize=9.4, fontweight="bold")
    ax_ch.tick_params(axis="x", labelsize=8.6)

    mrd_rows_audit = []
    sum_grid = np.full((len(lin_cols), 4), np.nan)
    txt_grid = []
    for i, lc in enumerate(lin_cols):
        sub = df52[[lc, "Dual_MRD"]].dropna()
        g1 = sub.loc[sub["Dual_MRD"] == 1.0, lc].values
        g0 = sub.loc[sub["Dual_MRD"] == 0.0, lc].values
        r_rb, p_mwu = rank_biserial_mwu(g1, g0)
        mrd_rows_audit.append({"Lineage": y_lin_labels[i], "N_Pos": len(g1), "N_Neg": len(g0), "Rank_Biserial_r": r_rb, "MWU_P": p_mwu})
        if np.isfinite(r_rb) and np.isfinite(p_mwu):
            sum_grid[i, 0] = r_rb
            mrd_cell = f"{r_rb:+.2f} ({p_mwu:.2f})" if p_mwu >= 0.01 else f"{r_rb:+.2f} ({p_mwu:.1e})"
        else:
            mrd_cell = "NE"
        txt_grid.append([mrd_cell, "NE", "NE", "NE"])

    mrd_audit_df = pd.DataFrame(mrd_rows_audit)
    mrd_audit_df["BH_FDR_MWU"] = bh_fdr(mrd_audit_df["MWU_P"].values)

    cmap_s = plt.cm.RdBu_r.copy()
    cmap_s.set_bad("#F1F5F9")
    ax_cs.imshow(sum_grid, cmap=cmap_s, aspect="auto", vmin=-1, vmax=1)
    ax_cs.set_xticks(range(4))
    ax_cs.set_xticklabels(["MRD\nr (P)", "Event", "Relapse", "EFS"], fontsize=8.4, fontweight="bold")
    ax_cs.set_yticks([])
    for i in range(len(lin_cols)):
        for j in range(4):
            ax_cs.text(j, i, txt_grid[i][j], ha="center", va="center", fontsize=6.5, fontweight="bold", color="#0F172A")
    ax_cs.set_title("Summary", fontsize=9.8, fontweight="bold", pad=8)
    ax_cs.set_xlim(-0.62, 3.62)
    ax_cs.set_ylim(len(lin_cols) - 0.5, -0.5)

    # S4d: B-lineage marker dotplot
    draw_dotplot_bottom_cbar(
        fig.add_subplot(gs[1, 1]),
        b_dot,
        "S4d B-Lineage Developmental Markers",
        cmap="PuBu",
        x_rot=50,
        x_fontsize=8.6,
        y_fontsize=9.0,
    )

    # S4e: B-lineage 100% stacked bar
    ax_e = fig.add_subplot(gs[2, 0])
    b_cols = [c for c in ["B_inB_Pct_HSC_like_Blast", "B_inB_Pct_Pro_B_Blast", "B_inB_Pct_Pre_B_Blast", "B_inB_Pct_Mature_B", "B_inB_Pct_Cycling_BALL_Blast"] if c in df52.columns]
    if b_cols:
        bm = df52[b_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        bm = bm.div(bm.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0) * 100.0
        bm = bm.iloc[bm.iloc[:, 1].argsort().values if bm.shape[1] > 1 else bm.iloc[:, 0].argsort().values]
        bot = np.zeros(len(bm))
        for col, hex_c in zip(b_cols, [PALETTE["navy"], PALETTE["cyan"], PALETTE["sage"], PALETTE["slate"], PALETTE["terracotta"]]):
            v = bm[col].values
            ax_e.bar(range(len(bm)), v, bottom=bot, width=0.88, color=hex_c, label=col.replace("B_inB_Pct_", "").replace("_", " "))
            bot += v
        ax_e.legend(frameon=False, fontsize=8.8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22), columnspacing=1.0)
    ax_e.set_title("S4e B-Lineage State Composition", loc="left", fontsize=11.0, fontweight="bold", pad=8)
    ax_e.set_ylabel("Share (%)", fontsize=9.6, fontweight="bold")
    ax_e.tick_params(labelsize=8.8)

    # S4f: Horizontal dot plot of BAALC-MRD robustness (4 conditions, no C0, no fabricated CIs)
    ax_f = fig.add_subplot(gs[2, 1])
    y_pos = np.arange(len(robust_df))[::-1]
    dot_colors = [PALETTE["navy"], PALETTE["terracotta"], PALETTE["sage"], PALETTE["cyan"]]

    ax_f.axvline(0.0, color="#64748B", linestyle="--", linewidth=1.05, zorder=1)
    for y_i, (_, row), col in zip(y_pos, robust_df.iterrows(), dot_colors):
        rho_v = float(row["Rho"])
        p_v = float(row["TwoSided_P"])
        n_v = int(row["Evaluated_N"])
        p_txt = f"{p_v:.2e}" if p_v < 0.001 else f"{p_v:.4f}"
        ax_f.plot([0.0, rho_v], [y_i, y_i], color=col, linewidth=2.2, alpha=0.85, zorder=2)
        ax_f.scatter([rho_v], [y_i], color=col, s=110, edgecolors="#0F172A", linewidths=0.7, zorder=3)
        ax_f.text(
            0.555, y_i,
            f"ρ = {rho_v:.3f},  P = {p_txt}  (n = {n_v})",
            va="center", ha="left", fontsize=9.0, fontweight="bold", color=PALETTE["dark_text"],
        )

    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(robust_df["Condition"].tolist(), fontsize=9.5, fontweight="bold", color=PALETTE["dark_text"])
    ax_f.set_xlim(-0.06, 0.98)
    ax_f.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax_f.set_ylim(-0.65, len(robust_df) - 0.35)
    ax_f.set_xlabel("Spearman / Partial Spearman ρ (BAALC vs. Day 46 Dual MRD)", fontsize=9.4, fontweight="bold")
    ax_f.set_title("S4f BAALC–MRD Association Robustness", loc="left", fontsize=11.0, fontweight="bold", pad=8)
    ax_f.spines["top"].set_visible(False)
    ax_f.spines["right"].set_visible(False)
    ax_f.tick_params(axis="x", labelsize=8.8)

    # S4g: Narrower, closer T & NK UMAPs with larger annotation legends
    gs_g = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[3, 0], width_ratios=[1.12, 0.88], wspace=0.14)
    ax_gt = fig.add_subplot(gs_g[0])
    ax_gn = fig.add_subplot(gs_g[1])
    t_sub = t_umap.sample(min(len(t_umap), 25000), random_state=42) if len(t_umap) > 25000 else t_umap
    for k, grp in t_sub.groupby("Group"):
        ax_gt.scatter(grp["UMAP_1"], grp["UMAP_2"], s=1.1, alpha=0.65, label=str(k), rasterized=True)
    ax_gt.set_title(f"S4g1 T UMAP (n={len(t_umap)})", loc="left", fontsize=10.4, fontweight="bold")
    ax_gt.tick_params(labelsize=8.4)
    ax_gt.legend(frameon=False, fontsize=9.6, markerscale=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, labelspacing=0.45, columnspacing=0.9)

    for k, grp in nk_umap.groupby("Group"):
        ax_gn.scatter(grp["UMAP_1"], grp["UMAP_2"], s=2.2, alpha=0.80, label=NK_SHORT_MAP.get(str(k), str(k)), rasterized=True)
    ax_gn.set_title(f"S4g2 NK UMAP (n={len(nk_umap)})", loc="left", fontsize=10.4, fontweight="bold")
    ax_gn.tick_params(labelsize=8.4)
    ax_gn.legend(frameon=False, fontsize=9.6, markerscale=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1, labelspacing=0.45)

    # S4h: Split T & NK marker dotplots with wide gap to eliminate overlap
    gs_h = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[3, 1], width_ratios=[1.12, 0.98], wspace=0.72)
    draw_dotplot_bottom_cbar(
        fig.add_subplot(gs_h[0]),
        t_dot,
        "S4h1 T Markers",
        cmap="Blues",
        x_rot=60,
        x_fontsize=8.0,
        y_fontsize=8.6,
    )
    draw_dotplot_bottom_cbar(
        fig.add_subplot(gs_h[1]),
        nk_dot,
        "S4h2 NK Markers",
        cmap="Greens",
        label_map=NK_SHORT_MAP,
        x_rot=55,
        x_fontsize=8.2,
        y_fontsize=8.6,
    )

    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight", pad_inches=0.10)
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "S4a_QC", "S4a: Patient-level QC summary (n=52)", qc52)
    write_sheet(wb, "S4b_Global_Dot", "S4b: Global lineage marker dotplot", g_dot)
    write_sheet(wb, "S4c_Global_Comp", "S4c: Global lineage proportions & clinical tracks (ordered by B-lineage %)", df_ord[["Patient_ID"] + track_cols + lin_cols])
    write_sheet(wb, "S4c_MRD_Audit", "S4c: MRD rank-biserial r (positive=>MRD+), Mann-Whitney U P & BH-FDR", mrd_audit_df)
    write_sheet(wb, "S4d_B_Dot", "S4d: B-lineage marker dotplot", b_dot)
    write_sheet(wb, "S4e_B_Comp", "S4e: B-lineage state composition", df52[["Patient_ID"] + b_cols])
    write_sheet(wb, "S4f_BAALC_Robustness", "S4f: BAALC-MRD Spearman / Partial Spearman Robustness (n=52, no C0)", robust_df)
    write_sheet(wb, "S4g_T_UMAP", "S4g1: T subcluster UMAP coordinates", t_umap)
    write_sheet(wb, "S4g_NK_UMAP", "S4g2: NK subcluster UMAP coordinates", nk_umap)
    write_sheet(wb, "S4h_T_Dot", "S4h1: T-cell marker dotplot", t_dot)
    write_sheet(wb, "S4h_NK_Dot", "S4h2: NK-cell marker dotplot", nk_dot)
    wb.save(OUT_XLSX)

    print(f"OK: {OUT_PDF}\nOK: {OUT_XLSX}")
    print("\n=== S4f: BAALC-MRD ROBUSTNESS (DYNAMICALLY COMPUTED) ===")
    print(robust_df.to_string(index=False))


if __name__ == "__main__":
    main()
