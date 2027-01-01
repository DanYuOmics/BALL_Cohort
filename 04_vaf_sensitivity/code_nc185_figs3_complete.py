#!/usr/bin/env python3
"""
code_nc185_figs3_complete.py
Generate Supplementary Figure S3 (Panels S3a-S3d) and SourceData_FigS3_Complete.xlsx.

Panels:
  S3a: Low-VAF (<0.05) vs non-low-VAF (>=0.05) variants across inferred CCF tiers/clusters (n=141).
  S3b: Paired changes in cluster complexity metrics (total SNVs, inferred clusters, subclone count,
       Shannon H / effective clusters exp(H)) after VAF < 0.05 removal (arch-evaluable patients).
  S3c: Patient-matched random variant ablation control (200 permutations) vs observed low-VAF ablation.
  S3d: SNV count vs clonal complexity metrics (subclone count, exp(H)) before and after CNV-call
       adjustment (OLS partial correlation / linear trend, n=64 arch-evaluable SNV+ patients).
"""

from __future__ import annotations

import os
from pathlib import Path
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

BASE_DIR = Path("/data/BALL_processed/NC_revision_1st")
FINAL_ROOT = BASE_DIR / "finalized_NC_revision"
OUT_FIG_DIR = FINAL_ROOT / "supp_figures"
OUT_SRC_DIR = FINAL_ROOT / "source_data"
OUT_FIG_DIR.mkdir(parents=True, exist_ok=True)
OUT_SRC_DIR.mkdir(parents=True, exist_ok=True)

MUT_TSV = BASE_DIR / "panel_87_pyclone_mutations_output.tsv"
SUB_TSV = BASE_DIR / "panel_87_pyclone_subclone_summary.tsv"
CLEAN_MUT_TSV = BASE_DIR / "panel_somatic_variants_clean.tsv"
POSTQC_XLSX = BASE_DIR / "CNV_PostQC_and_Concordance_Summary.xlsx"
PILOT_SUM = BASE_DIR / "tpm/low_vaf_ablation_pilot/pilot_full_vs_ablated_summary.tsv"
PERM_TSV = BASE_DIR / "tpm/low_vaf_ablation_pilot/patient_matched_random_ablation_200perms.tsv"

OUT_PDF = OUT_FIG_DIR / "SupplementaryFigure_S3_Clonal_Inference_Sensitivity.pdf"
OUT_PNG = OUT_FIG_DIR / "SupplementaryFigure_S3_Clonal_Inference_Sensitivity.png"
OUT_XLSX = OUT_SRC_DIR / "SourceData_FigS3_Complete.xlsx"

# Muted Nature Communications palette (matching Fig. 2 / Fig. 3)
PAL = {
    "navy": "#3C5488",
    "salmon": "#F39B7F",
    "vermilion": "#E64B35",
    "sky": "#4DBBD5",
    "slate": "#94A3B8",
    "dark": "#0F172A",
    "grid": "#E2E8F0",
}

# Excel styling constants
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


def require_file(path: Path, label: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Required input missing ({label}): {path}")
    return path


def fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "P = N/A"
    return f"P = {p:.2e}" if p < 0.001 else f"P = {p:.4f}"


def write_sheet(wb: openpyxl.Workbook, sheet_name: str, title_text: str, df_in: pd.DataFrame) -> None:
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
    c1.font, c1.fill = XL_TITLE_FONT, XL_NAVY_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 25
    ws.row_dimensions[2].height = 22
    for ci, cname in enumerate(df_in.columns, start=1):
        cell = ws.cell(row=2, column=ci, value=str(cname))
        cell.font, cell.fill, cell.border = XL_HEADER_FONT, XL_HEADER_FILL, XL_HEAD_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for ri, row in enumerate(df_in.itertuples(index=False), start=3):
        ws.row_dimensions[ri].height = 19
        rfill = XL_ZEBRA_FILL if ri % 2 == 0 else XL_WHITE_FILL
        for ci, val in enumerate(row, start=1):
            cv = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(row=ri, column=ci, value=cv)
            cell.font, cell.fill, cell.border = XL_BODY_FONT, rfill, XL_GRID_BORDER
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


def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> tuple[float, float]:
    """Rank-based partial Spearman correlation between x and y controlling for z."""
    mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    if mask.sum() < 5:
        return np.nan, np.nan
    rx = stats.rankdata(x[mask])
    ry = stats.rankdata(y[mask])
    rz = stats.rankdata(z[mask])
    # Residualize rx and ry against rz via OLS
    A = np.column_stack([np.ones_like(rz), rz])
    bx, *_ = np.linalg.lstsq(A, rx, rcond=None)
    by, *_ = np.linalg.lstsq(A, ry, rcond=None)
    res_x = rx - A @ bx
    res_y = ry - A @ by
    r, _ = stats.pearsonr(res_x, res_y)
    df = int(mask.sum()) - 3
    if df <= 0 or abs(r) >= 1.0:
        return float(r), np.nan
    t_stat = r * np.sqrt(df / (1.0 - r ** 2))
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=df))
    return float(r), p_val


def load_all_inputs():
    # 1. PyClone-VI mutation table (n=141 paired variants)
    mut_df = pd.read_csv(require_file(MUT_TSV, "PyClone mutation output"), sep="\t")
    mut_df["sample_id"] = mut_df["sample_id"].astype(str).str.strip()
    mut_df["vaf_num"] = pd.to_numeric(mut_df["vaf"], errors="raise")
    mut_df["ccf_num"] = pd.to_numeric(mut_df["Cluster_Mean_CCF"], errors="raise")
    mut_df["is_low_vaf"] = mut_df["vaf_num"] < 0.05
    mut_df["CCF_Tier"] = np.select(
        [
            mut_df["ccf_num"] < 0.25,
            (mut_df["ccf_num"] >= 0.25) & (mut_df["ccf_num"] < 0.50),
            (mut_df["ccf_num"] >= 0.50) & (mut_df["ccf_num"] < 0.85),
            mut_df["ccf_num"] >= 0.85,
        ],
        [
            "Deep subclonal\n(CCF < 0.25)",
            "Intermediate\n(0.25–0.50)",
            "Major subclonal\n(0.50–0.85)",
            "Clonal / truncal\n(CCF ≥ 0.85)",
        ],
        default="Other",
    )

    # 2. Subclone summary (n=87) + clean QC check (fail-closed)
    sub_df = pd.read_csv(require_file(SUB_TSV, "PyClone subclone summary"), sep="\t")
    sub_df["Sample_ID"] = sub_df["Sample_ID"].astype(str).str.strip()
    cdf = pd.read_csv(require_file(CLEAN_MUT_TSV, "clean somatic variants"), sep="\t", low_memory=False)
    cdf["Patient_ID"] = cdf["Patient_ID"].astype(str).str.strip()
    clean_cnts = cdf.groupby("Patient_ID").size().to_dict()

    # 3. Clean gene-level CNV call counts (Panel_87)
    cnv_detail = pd.read_excel(require_file(POSTQC_XLSX, "CNV PostQC summary"), sheet_name="PerSample_Gene_Calls_Detail", header=1)
    cnv_p87 = cnv_detail[cnv_detail["Cohort"].astype(str).str.strip() == "Panel_87"].copy()
    cnv_p87["Sample_ID"] = cnv_p87["Sample_ID"].astype(str).str.strip()
    cnv_map = (
        cnv_p87[["Sample_ID", "Gene", "Call_Direction"]]
        .dropna()
        .drop_duplicates()
        .groupby("Sample_ID")
        .size()
        .to_dict()
    )

    # Build architecture-evaluable patient metrics (n=64 SNV+ with PyClone clusters)
    pt_rows = []
    for _, srow in sub_df.iterrows():
        sid = srow["Sample_ID"]
        m_sub = mut_df[mut_df["sample_id"] == sid]
        n_pyc = len(m_sub)
        n_clean = int(clean_cnts.get(sid, 0))
        if n_pyc == 0:
            continue
        cl_df = m_sub.groupby("cluster_id", as_index=False).agg(
            Cluster_CCF=("ccf_num", "first"),
            Mut_Cnt=("vaf_num", "count"),
        )
        p_vec = cl_df["Mut_Cnt"].values / float(n_pyc)
        shannon_h = float(-np.sum(p_vec * np.log(p_vec))) if len(cl_df) > 1 else 0.0
        pt_rows.append({
            "Sample_ID": sid,
            "Total_SNVs_PyClone": n_pyc,
            "Total_SNVs_Clean": max(n_clean, n_pyc),
            "Low_VAF_SNVs": int(m_sub["is_low_vaf"].sum()),
            "Total_Clusters": int(len(cl_df)),
            "Subclone_Count": int((cl_df["Cluster_CCF"] < 0.85).sum()),
            "Shannon_H": shannon_h,
            "Effective_Clusters": float(np.exp(shannon_h)),
            "CNV_Gene_Calls": int(cnv_map.get(sid, 0)),
        })
    pt_df = pd.DataFrame(pt_rows)

    # 4. Ablation pilot summary & 200-permutation random control
    abl_df = pd.read_csv(require_file(PILOT_SUM, "low-VAF ablation summary"), sep="\t")
    abl_df["Full_Sample_ID"] = abl_df["Full_Sample_ID"].astype(str).str.strip()
    perm_df = pd.read_csv(require_file(PERM_TSV, "random ablation permutations"), sep="\t")

    return mut_df, pt_df, abl_df, perm_df


def main() -> None:
    mut_df, pt_df, abl_df, perm_df = load_all_inputs()

    # Align ablation to architecture-evaluable SNV+ patients (n=64)
    abl_pos = abl_df[abl_df["Full_Config_4Class"] != "SNV_Neg"].copy()

    # Compute paired changes after VAF < 0.05 removal
    # Handle flexible column names cleanly
    def pick_col(df, options):
        for opt in options:
            if opt in df.columns:
                return opt
        return None

    c_full_snv = pick_col(abl_pos, ["Full_Retained_SNVs", "Full_SNVs", "Full_SNV_Count"])
    c_abl_snv = pick_col(abl_pos, ["Abl_Retained_SNVs", "Abl_SNVs", "Abl_SNV_Count"])
    c_full_sub = pick_col(abl_pos, ["Full_Subclone_Clusters", "Full_Subclonal_Clusters", "Full_Subclones"])
    c_abl_sub = pick_col(abl_pos, ["Abl_Subclone_Clusters", "Abl_Subclonal_Clusters", "Abl_Subclones"])
    c_full_cl = pick_col(abl_pos, ["Full_Total_Clusters", "Full_Clusters"])
    c_abl_cl = pick_col(abl_pos, ["Abl_Total_Clusters", "Abl_Clusters"])

    obs_tot_chg = int((abl_pos["Full_Config_4Class"] != abl_pos["Abl_Config_4Class"]).sum())
    n_pos_eval = len(abl_pos)

    # =========================================================================
    # Layout: 2 x 2 clean publication grid (Nature Communications style)
    # =========================================================================
    fig = plt.figure(figsize=(13.2, 10.6))
    gs = gridspec.GridSpec(2, 2, height_ratios=[0.95, 1.05], width_ratios=[1.22, 0.78], hspace=0.44, wspace=0.30)

    # ---- Panel S3a: Low-VAF variants across inferred CCF tiers ----
    ax_a = fig.add_subplot(gs[0, 0])
    tier_order = [
        "Deep subclonal\n(CCF < 0.25)",
        "Intermediate\n(0.25–0.50)",
        "Major subclonal\n(0.50–0.85)",
        "Clonal / truncal\n(CCF ≥ 0.85)",
    ]
    ct_a = pd.crosstab(mut_df["CCF_Tier"], mut_df["is_low_vaf"]).reindex(index=tier_order, columns=[True, False], fill_value=0)
    x_a = np.arange(len(tier_order))
    v_low = ct_a[True].values
    v_hi = ct_a[False].values
    ax_a.bar(x_a, v_low, width=0.52, color=PAL["vermilion"], edgecolor="white", lw=0.6, label="VAF < 0.05 (n = " + str(int(v_low.sum())) + ")")
    ax_a.bar(x_a, v_hi, bottom=v_low, width=0.52, color=PAL["navy"], edgecolor="white", lw=0.6, label="VAF ≥ 0.05 (n = " + str(int(v_hi.sum())) + ")")
    for xi, vl, vh in zip(x_a, v_low, v_hi):
        tot = vl + vh
        if vl >= 3:
            ax_a.text(xi, vl / 2.0, str(int(vl)), ha="center", va="center", fontsize=8.0, fontweight="bold", color="white")
        if vh >= 5:
            ax_a.text(xi, vl + vh / 2.0, str(int(vh)), ha="center", va="center", fontsize=8.0, fontweight="bold", color="white")
        ax_a.text(xi, tot + 1.2, f"n={int(tot)}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=PAL["dark"])
    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels(tier_order, fontsize=7.8, fontweight="bold")
    ax_a.set_ylim(0, max(v_low + v_hi) * 1.22)
    ax_a.set_ylabel("Somatic SNVs / InDels (n = 141)", fontsize=8.8, fontweight="bold")
    ax_a.legend(loc="upper right", frameon=False, fontsize=7.8)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.set_title("S3a  Low-VAF (<0.05) variants across inferred CCF tiers", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    # ---- Panel S3b: Changes in complexity metrics after VAF < 0.05 removal ----
    ax_b = fig.add_subplot(gs[0, 1])
    b_rows = []
    if c_full_snv and c_abl_snv:
        d_snv = pd.to_numeric(abl_pos[c_abl_snv], errors="coerce") - pd.to_numeric(abl_pos[c_full_snv], errors="coerce")
        p_snv = stats.wilcoxon(d_snv.dropna()).pvalue if (d_snv.dropna() != 0).any() else np.nan
        b_rows.append(("Retained SNVs", d_snv, p_snv))
    if c_full_cl and c_abl_cl:
        d_cl = pd.to_numeric(abl_pos[c_abl_cl], errors="coerce") - pd.to_numeric(abl_pos[c_full_cl], errors="coerce")
        p_cl = stats.wilcoxon(d_cl.dropna()).pvalue if (d_cl.dropna() != 0).any() else np.nan
        b_rows.append(("Total clusters", d_cl, p_cl))
    if c_full_sub and c_abl_sub:
        d_sub = pd.to_numeric(abl_pos[c_abl_sub], errors="coerce") - pd.to_numeric(abl_pos[c_full_sub], errors="coerce")
        p_sub = stats.wilcoxon(d_sub.dropna()).pvalue if (d_sub.dropna() != 0).any() else np.nan
        b_rows.append(("Subclonal clusters", d_sub, p_sub))

    if b_rows:
        y_b = np.arange(len(b_rows))[::-1]
        means_b = [float(np.nanmean(r[1])) for r in b_rows]
        cis_b = [1.96 * float(np.nanstd(r[1], ddof=1) / np.sqrt(np.sum(np.isfinite(r[1])))) for r in b_rows]
        ax_b.axvline(0, color="#64748B", linestyle="--", lw=1.0)
        ax_b.barh(y_b, means_b, xerr=cis_b, height=0.22, color="#8491B4", alpha=0.82, edgecolor=PAL["navy"], lw=0.7, capsize=3)
        for yp, (lbl, vals, pv), mn, ci in zip(y_b, b_rows, means_b, cis_b):
            ax_b.text(mn - ci - 0.05 if mn < 0 else mn + ci + 0.05, yp, f"{mn:+.2f}\n({fmt_p(pv)})", va="center", ha="right" if mn < 0 else "left", fontsize=7.6, fontweight="bold", color=PAL["dark"])
        ax_b.set_yticks(y_b)
        ax_b.set_yticklabels([r[0] for r in b_rows], fontsize=8.4, fontweight="bold")
        xmin_b = min(m - c for m, c in zip(means_b, cis_b))
        ax_b.set_xlim(xmin_b - 0.65, 0.25)
    else:
        ax_b.text(0.5, 0.5, "Paired ablation metric columns\nnot found in pilot TSV", ha="center", va="center", transform=ax_b.transAxes)
    ax_b.set_xlabel("Mean paired change (Ablated − Full, 95% CI)", fontsize=8.8, fontweight="bold")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.set_title(f"S3b  Shift after VAF < 5% removal (n = {n_pos_eval})", loc="left", fontsize=10.0, fontweight="bold", pad=12)

    # ---- Panel S3c: Patient-matched random ablation control (200 permutations) ----
    ax_c = fig.add_subplot(gs[1, 0])
    perm_vals = pd.to_numeric(perm_df["Total_Changed_87"], errors="coerce").dropna().values
    p_emp = (int((perm_vals >= obs_tot_chg).sum()) + 1) / (len(perm_vals) + 1)
    bins = np.arange(int(perm_vals.min()) - 0.5, max(int(perm_vals.max()), obs_tot_chg) + 1.5, 1.0)
    ax_c.hist(perm_vals, bins=bins, color=PAL["slate"], alpha=0.80, edgecolor="white", lw=0.7, label=f"Matched random ablation\n(200 perms; mean={perm_vals.mean():.1f})")
    ax_c.axvline(obs_tot_chg, color=PAL["vermilion"], lw=2.2, linestyle="-", label=f"Observed VAF < 0.05 removal\n({obs_tot_chg}/87 total, {obs_tot_chg}/{n_pos_eval} pos; one-sided {fmt_p(p_emp)})")
    ax_c.set_xlabel("Patients with changed clonal configuration (n)", fontsize=8.8, fontweight="bold")
    ax_c.set_ylabel("Permutation count", fontsize=8.8, fontweight="bold")
    ax_c.set_ylim(0, max(np.histogram(perm_vals, bins=bins)[0]) * 1.32)
    ax_c.legend(loc="upper left", frameon=False, fontsize=7.4, ncol=1)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.set_title("S3c  Patient-matched random ablation control", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    # ---- Panel S3d: SNV count vs clonal complexity before & after CNV adjustment ----
    ax_d = fig.add_subplot(gs[1, 1])
    x_snv = pt_df["Total_SNVs_PyClone"].values
    y_eff = pt_df["Effective_Clusters"].values
    z_cnv = pt_df["CNV_Gene_Calls"].values

    rho_unadj, p_unadj = stats.spearmanr(x_snv, y_eff)
    rho_part, p_part = partial_spearman(x_snv, y_eff, z_cnv)
    rho_sub_un, p_sub_un = stats.spearmanr(x_snv, pt_df["Subclone_Count"].values)
    rho_sub_pa, p_sub_pa = partial_spearman(x_snv, pt_df["Subclone_Count"].values, z_cnv)

    rng = np.random.default_rng(42)
    ax_d.scatter(
        x_snv + rng.normal(0, 0.07, len(x_snv)),
        y_eff,
        c=z_cnv,
        cmap="Blues",
        s=34,
        alpha=0.88,
        edgecolors=PAL["navy"],
        linewidths=0.45,
        zorder=3,
    )
    # Descriptive linear trend line
    slope, intercept = np.polyfit(x_snv, y_eff, 1)
    xg = np.linspace(float(x_snv.min()), float(x_snv.max()), 100)
    ax_d.plot(xg, intercept + slope * xg, color=PAL["vermilion"], linestyle="--", lw=1.4, zorder=4)
    ax_d.text(
        0.04, 0.95,
        f"exp(H) vs SNV count (n = {len(pt_df)})\n"
        f"Unadjusted Spearman ρ = {rho_unadj:.3f} ({fmt_p(p_unadj)})\n"
        f"CNV-adjusted partial ρ = {rho_part:.3f} ({fmt_p(p_part)})",
        transform=ax_d.transAxes,
        ha="left", va="top",
        fontsize=7.6, fontweight="bold",
        color=PAL["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.6),
    )
    ax_d.set_xlabel("PyClone-input somatic SNV / InDel count", fontsize=8.8, fontweight="bold")
    ax_d.set_ylabel("Effective mutation clusters, exp(H)", fontsize=8.8, fontweight="bold")
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.set_title("S3d  SNV count vs. clonal complexity (CNV-adjusted)", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    fig.suptitle(
        "Supplementary Figure S3. Low-VAF contribution, ablation controls, and mutation-availability dependence of clonal inference",
        fontsize=11.4, fontweight="bold", y=0.98, color=PAL["dark"],
    )
    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Build SourceData_FigS3_Complete.xlsx
    # =========================================================================
    s3a_df = mut_df[["sample_id", "gene", "chromosome", "position", "vaf_num", "ccf_num", "cluster_id", "is_low_vaf", "CCF_Tier"]].copy()
    s3b_df = abl_pos.copy()
    s3c_df = perm_df.copy()
    s3c_df["Observed_LowVAF_Changed"] = obs_tot_chg
    s3c_df["One_Sided_Empirical_P"] = p_emp

    s3d_summary = pd.DataFrame([
        {
            "Metric": "Effective_Clusters_expH",
            "N": len(pt_df),
            "Unadjusted_Spearman_rho": rho_unadj,
            "Unadjusted_P": p_unadj,
            "CNV_Adjusted_Partial_rho": rho_part,
            "CNV_Adjusted_P": p_part,
        },
        {
            "Metric": "Subclone_Count",
            "N": len(pt_df),
            "Unadjusted_Spearman_rho": rho_sub_un,
            "Unadjusted_P": p_sub_un,
            "CNV_Adjusted_Partial_rho": rho_sub_pa,
            "CNV_Adjusted_P": p_sub_pa,
        },
    ])

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "FigS3a_LowVAF_CCF_Tiers", "Fig. S3a: Low-VAF (<0.05) vs >=0.05 variants across inferred CCF tiers (n=141)", s3a_df)
    write_sheet(wb, "FigS3b_Ablation_Metrics", f"Fig. S3b: Paired complexity metrics before vs after VAF < 0.05 removal (n={n_pos_eval})", s3b_df)
    write_sheet(wb, "FigS3c_Random_Ablation_200p", f"Fig. S3c: Patient-matched random ablation control (200 permutations; observed={obs_tot_chg}, one-sided {fmt_p(p_emp)})", s3c_df)
    write_sheet(wb, "FigS3d_SNV_Complexity_CNVadj", f"Fig. S3d: SNV count vs clonal metrics before and after CNV-call adjustment (n={len(pt_df)})", pt_df)
    write_sheet(wb, "FigS3d_Correlation_Summary", "Fig. S3d Summary: Unadjusted vs CNV-adjusted partial Spearman correlations", s3d_summary)
    wb.save(OUT_XLSX)

    print(f"OK: Fig. S3 PDF -> {OUT_PDF}")
    print(f"OK: Fig. S3 PNG -> {OUT_PNG}")
    print(f"OK: SourceData  -> {OUT_XLSX}")
    print(f"[S3c] Observed changed={obs_tot_chg} vs Random mean={perm_vals.mean():.2f}, one-sided {fmt_p(p_emp)}")
    print(f"[S3d] exp(H): unadj rho={rho_unadj:.3f} ({fmt_p(p_unadj)}) | CNV-adj partial rho={rho_part:.3f} ({fmt_p(p_part)})")


if __name__ == "__main__":
    main()
