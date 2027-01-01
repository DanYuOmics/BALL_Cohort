#!/usr/bin/env python3
"""
code_nc206_fig6_final_v3.py
Finalized 3x2 Main Figure 6 (6a-6f) and SourceData_Fig6_Complete.xlsx.

Updates in v3:
  - 6b: All markers solidly filled in navy (#3C5488); circle = Dual MRD, square = Blina/HSCT.
        All P values right-aligned (red if P < 0.05, black if P >= 0.05).
  - 6c: Added horizontal padding between risk-table strata labels and t=0 counts.
  - 6e: Renamed title (removed 'Stepwise'); removed 'Tier 1-3' labels and 3-color encoding.
        Directly labeled x-axis steps; colored strictly by cohort (Discovery vs NOPHO).
        NOPHO Tier 1 now reads Baseline_NCI_HR (age-based NCI risk proxy: 1/10 -> 1/10 -> 4/10).
  - 6f: Restored Subtyped EFS definition (excludes Untested/Unknown, retains Unclassified;
        n=52, 4/20 vs 0/32, OR*=17.73, Fisher P=0.0179). Grouped cleanly into 3 labeled blocks:
        Survival associations (Cox HR), Binary clinical outcomes (OR*), and External relapse (OR*).

Code annotations are written in English for journal submission reproducibility.
"""

from __future__ import annotations

import math
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

try:
    from lifelines import CoxPHFitter, KaplanMeierFitter
    from lifelines.statistics import logrank_test
    HAS_LIFELINES = True
except ImportError:
    CoxPHFitter = None
    KaplanMeierFitter = None
    logrank_test = None
    HAS_LIFELINES = False

warnings.filterwarnings("ignore", category=RuntimeWarning)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.6,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.linewidth": 0.85,
    "axes.edgecolor": "#1E293B",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_FIG_DIR = os.path.join(FINAL_ROOT, "main_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_FIG_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 20261229_with_tx_timeline.xlsx")
PANEL_CLEAN_TSV = os.path.join(BASE_DIR, "panel_somatic_variants_clean.tsv")
SUB_87_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_subclone_summary.tsv")
PANEL87_SCAN = os.path.join(BASE_DIR, "panel_87_clonal_architecture_full_scan.tsv")
PANEL87_MUTS = os.path.join(BASE_DIR, "panel_87_pyclone_mutations_output.tsv")
PANEL64_METRICS = os.path.join(BASE_DIR, "panel_64_mutated_patient_clonal_metrics.tsv")
MAT42_TSV = os.path.join(BASE_DIR, "fig5_crossmodal_audit_nc193", "Fig5_Paired42_With_CNV_and_Pseudotime.tsv")
MASTER52_TSV = os.path.join(
    BASE_DIR, "Patient_Level_Association_Sweep",
    "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv",
)
BAALC52_TSV = os.path.join(BASE_DIR, "final_tables", "tmp_nc105", "B_BAALC_patient_overall.tsv")
B_PROG_TSV = os.path.join(
    BASE_DIR, "tpm", "fig5_transcriptional_programs",
    "Patient_Stage_Transcriptional_Programs_Paired42.tsv",
)
MASTER_NOPHO_TSV = os.path.join(BASE_DIR, "Diagnosis_Sequenced_Clinical_Master.tsv")
P242_TSV = os.path.join(BASE_DIR, "Panel242_Mutation_Patient_Matrix.tsv")

OUT_PDF = os.path.join(OUT_FIG_DIR, "Figure6_Clinical_Associations_Focused_v3.pdf")
OUT_PNG = os.path.join(OUT_FIG_DIR, "Figure6_Clinical_Associations_Focused_v3.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Fig6_Complete.xlsx")

DAYS_PER_MONTH = 30.4375
LANDMARK_MONTHS = 46.0 / DAYS_PER_MONTH
N_BOOT = 2000

FAV_SUBTYPES = {"ETV6::RUNX1", "ETV6-RUNX1", "DUX4-REARRANGED", "NUTM1-REARRANGED", "HYPERDIPLOID", "HIGH-HYPERDIPLOID", "HHD"}
UNK_SUBTYPES = {"", "UNTESTED", "UNCLASSIFIED", "UNCLASSIFIED BCP-ALL", "NONE OF THE ABOVE", "NAN", "NONE", "UNKNOWN"}
UNTESTED_ONLY = {"", "UNTESTED", "UNKNOWN", "NAN"}

PAL = {
    "navy": "#3C5488",
    "slate": "#8491B4",
    "terracotta": "#D96B52",
    "blina": "#00A087",
    "hsct": "#E69F00",
    "sig_red": "#C0392B",
    "dark": "#0F172A",
    "muted": "#64748B",
}

XL_NAVY = PatternFill("solid", fgColor="1B365D")
XL_HDR = PatternFill("solid", fgColor="334E68")
XL_ZEBRA = PatternFill("solid", fgColor="F8FAFC")
XL_WHITE = PatternFill("solid", fgColor="FFFFFF")
XL_TF = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
XL_HF = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BF = Font(name="Calibri", size=10, color="102A43")
XL_BDR = Border(
    left=Side(style="thin", color="CBD5E1"), right=Side(style="thin", color="CBD5E1"),
    top=Side(style="thin", color="CBD5E1"), bottom=Side(style="thin", color="CBD5E1"),
)
XL_HDR_BDR = Border(
    left=Side(style="thin", color="CBD5E1"), right=Side(style="thin", color="CBD5E1"),
    top=Side(style="medium", color="1B365D"), bottom=Side(style="medium", color="1B365D"),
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
        ws.column_dimensions[get_column_letter(ci)].width = min(max(widths) + 3, 44)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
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


def compute_strict_dual_mrd(vdj: pd.Series, flow: pd.Series) -> pd.Series:
    """Strict Dual MRD: Pos if either Pos; Neg ONLY if both Neg; otherwise NA."""
    out = []
    for v, f in zip(vdj.fillna("").astype(str), flow.fillna("").astype(str)):
        vp, fp = "positive" in v.lower(), "positive" in f.lower()
        vn, fn = "negative" in v.lower(), "negative" in f.lower()
        out.append(1.0 if (vp or fp) else (0.0 if (vn and fn) else np.nan))
    return pd.Series(out, index=vdj.index, dtype=float)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float, float]:
    if n <= 0:
        return 0.0, 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(max(0.0, p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return float(p), float(max(0.0, center - half)), float(min(1.0, center + half))


def or_haldane(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    _, p_f = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if min(a, b, c, d) == 0 else (a, b, c, d)
    orr = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return float(orr), float(math.exp(math.log(orr) - 1.96 * se)), float(math.exp(math.log(orr) + 1.96 * se)), float(p_f)


def fit_survival_pair(df_ev: pd.DataFrame, t_col: str, e_col: str, g_col: str):
    g1 = df_ev[df_ev[g_col] == 1]
    g0 = df_ev[df_ev[g_col] == 0]
    p_lr = np.nan
    hr = lo = hi = np.nan
    if HAS_LIFELINES and len(g1) >= 2 and len(g0) >= 2:
        try:
            p_lr = float(logrank_test(g1[t_col], g0[t_col], event_observed_A=g1[e_col], event_observed_B=g0[e_col]).p_value)
        except Exception:
            pass
        if (g1[e_col].sum() + g0[e_col].sum()) >= 2 and g1[e_col].sum() > 0 and g0[e_col].sum() > 0:
            try:
                cph = CoxPHFitter()
                cph.fit(df_ev[[t_col, e_col, g_col]].copy(), duration_col=t_col, event_col=e_col)
                row = cph.summary.loc[g_col]
                if np.isfinite(row["se(coef)"]) and row["se(coef)"] <= 5.0:
                    hr = float(row["exp(coef)"])
                    lo = float(row["exp(coef) lower 95%"])
                    hi = float(row["exp(coef) upper 95%"])
            except Exception:
                pass
    return hr, lo, hi, p_lr


def plot_km_with_risk_table(ax_km, ax_rt, df_ev: pd.DataFrame, t_col: str, e_col: str, g_col: str, title: str, xlabel: str):
    if not HAS_LIFELINES:
        raise RuntimeError("lifelines is required for validated KaplanMeierFitter plotting.")
    neg_df = df_ev[df_ev[g_col] == 1]
    pos_df = df_ev[df_ev[g_col] == 0]
    hr, lo, hi, p_lr = fit_survival_pair(df_ev, t_col, e_col, g_col)

    kmf_neg = KaplanMeierFitter()
    kmf_neg.fit(
        neg_df[t_col], event_observed=neg_df[e_col],
        label=f"Panel SNV/InDel-negative (n={len(neg_df)}, ev={int(neg_df[e_col].sum())})",
    )
    kmf_neg.plot_survival_function(
        ax=ax_km, ci_show=False, show_censors=True, color=PAL["terracotta"], lw=2.1,
        censor_styles={"marker": "|", "ms": 6, "mew": 1.1},
    )
    kmf_pos = KaplanMeierFitter()
    kmf_pos.fit(
        pos_df[t_col], event_observed=pos_df[e_col],
        label=f"Panel SNV/InDel-positive (n={len(pos_df)}, ev={int(pos_df[e_col].sum())})",
    )
    kmf_pos.plot_survival_function(
        ax=ax_km, ci_show=False, show_censors=True, color=PAL["navy"], lw=2.1,
        censor_styles={"marker": "|", "ms": 6, "mew": 1.1},
    )
    max_t = float(df_ev[t_col].max())
    ax_km.set_xlim(-2.2, max_t + 2.0)
    ax_km.set_ylim(0.54, 1.04)
    ax_km.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax_km.set_yticklabels(["60", "70", "80", "90", "100"])
    ax_km.set_ylabel("Event-free survival (%)", fontsize=8.8, fontweight="bold")
    ax_km.legend(loc="lower left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    hr_txt = f"Cox HR = {hr:.2f} ({lo:.2f}–{hi:.2f})\n" if np.isfinite(hr) else ""
    ax_km.text(
        0.98, 0.08,
        f"{hr_txt}Log-rank P = {p_lr:.4f}" if np.isfinite(p_lr) else "Log-rank P = N/A",
        ha="right", va="bottom", transform=ax_km.transAxes, fontsize=7.9, fontweight="bold", color=PAL["dark"],
    )
    ax_km.set_title(title, loc="left", fontsize=9.8, fontweight="bold", pad=8)
    plt.setp(ax_km.get_xticklabels(), visible=False)

    ticks = np.arange(0, max_t + 1, 12)
    ax_rt.set_xlim(-2.2, max_t + 2.0)
    ax_rt.set_yticks([0, 1])
    ax_rt.set_yticklabels(["Panel SNV/InDel-\npositive", "Panel SNV/InDel-\nnegative"], fontsize=7.2, fontweight="bold")
    for t in ticks:
        ax_rt.text(t, 1, str(int((neg_df[t_col] >= t).sum())), ha="center", va="center", fontsize=8.0, color=PAL["terracotta"], fontweight="bold")
        ax_rt.text(t, 0, str(int((pos_df[t_col] >= t).sum())), ha="center", va="center", fontsize=8.0, color=PAL["navy"], fontweight="bold")
    ax_rt.set_ylim(-0.6, 1.6)
    ax_rt.set_xticks(ticks)
    ax_rt.set_xlabel(xlabel, fontsize=8.4, fontweight="bold")
    for sp in ["top", "right", "left"]:
        ax_rt.spines[sp].set_visible(False)
    ax_rt.tick_params(axis="y", length=0, pad=12)
    return hr, lo, hi, p_lr


def rank_biserial_boot(g1: np.ndarray, g0: np.ndarray, is_binary: bool, rng: np.random.Generator) -> dict:
    """Compute signed rank-biserial r (+ => higher in group 1) with bootstrap 95% CI."""
    n1, n0 = len(g1), len(g0)
    if n1 < 3 or n0 < 3:
        return {"N": n1 + n0, "Events": n1, "r": np.nan, "CI_Low": np.nan, "CI_High": np.nan, "P": np.nan, "Fisher_OR": np.nan}
    u_obs, p_mwu = stats.mannwhitneyu(g1, g0, alternative="two-sided")
    r_obs = float(2.0 * u_obs / (n1 * n0) - 1.0)
    p_use = float(p_mwu)
    or_val = np.nan
    if is_binary:
        a = int((g1 == 1).sum()); b = n1 - a
        c = int((g0 == 1).sum()); d = n0 - c
        or_val, _, _, p_fish = or_haldane(a, b, c, d)
        p_use = p_fish

    boots = np.empty(N_BOOT, dtype=float)
    for bi in range(N_BOOT):
        s1 = rng.choice(g1, size=n1, replace=True)
        s0 = rng.choice(g0, size=n0, replace=True)
        u_b, _ = stats.mannwhitneyu(s1, s0, alternative="two-sided")
        boots[bi] = 2.0 * u_b / (n1 * n0) - 1.0
    return {
        "N": n1 + n0, "Events": n1, "r": r_obs,
        "CI_Low": float(np.percentile(boots, 2.5)), "CI_High": float(np.percentile(boots, 97.5)),
        "P": p_use, "Fisher_OR": or_val,
    }


def load_full_cohort() -> pd.DataFrame:
    """Load updated clinical workbook with timing columns, NCI risk, subtype, and clean-QC SNV status."""
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    assert clin["Patient_ID"].is_unique

    df = pd.DataFrame({"Patient_ID": clin["Patient_ID"]})
    df["Gene_Panel_Y"] = (clin["Gene_Panel"].astype(str).str.strip() == "Y").astype(int)
    df["scRNA_Y"] = (clin["scRNA-Seq"].astype(str).str.strip() == "Y").astype(int)
    df["Dual_MRD_bin"] = compute_strict_dual_mrd(clin["MRD_VDJ"], clin["MRD_Flow"])
    df["Blina_bin"] = clin["Blina_Used"].astype(str).str.strip().map({"Yes": 1.0, "No": 0.0})
    df["Blina_Months_from_Dx"] = pd.to_numeric(clin["Blina_Months_from_Dx"], errors="coerce")
    df["HSCT_bin"] = clin["HSCT"].astype(str).str.strip().map({"Yes": 1.0, "No": 0.0})
    df["HSCT_Months_from_Dx"] = pd.to_numeric(clin["HSCT_Months_from_Dx"], errors="coerce")
    df["Blina_or_HSCT"] = np.where(
        df["Blina_bin"].isna() & df["HSCT_bin"].isna(), np.nan,
        ((df["Blina_bin"].fillna(0) == 1.0) | (df["HSCT_bin"].fillna(0) == 1.0)).astype(float),
    )
    df["Relapse_bin"] = clin["Relapse_Status"].astype(str).str.strip().map({"Relapsed": 1.0, "Non-relapsed": 0.0})
    df["EFS_Month"] = pd.to_numeric(clin["EFS_Month"], errors="coerce")
    df["Event_bin"] = clin["Event"].astype(str).str.strip().map({"1": 1.0, "0": 0.0, "1.0": 1.0, "0.0": 0.0})
    df["Landmark_EFS_Month"] = df["EFS_Month"] - LANDMARK_MONTHS

    age_m = pd.to_numeric(clin["Age_at_Diagnosis_Months"], errors="coerce")
    wbc = pd.to_numeric(clin["WBC"], errors="coerce")
    df["NCI_HR"] = ((age_m >= 120.0) | (age_m < 12.0) | (wbc >= 50.0)).astype(int)

    mol_raw = clin["WHO_ICC_Molecular_Subtype"].fillna("").astype(str).str.strip().str.upper()
    gp_raw = clin["Clinical_G_Banding_Ploidy_Status"].fillna("").astype(str).str.strip().str.lower()
    is_hhd = gp_raw.str.contains("high-hyperdiploid|51-67", regex=True)
    # Molecularly subtyped = tested (retains Unclassified/NOS, excludes Untested/Unknown)
    df["Subtype_Tested"] = ~mol_raw.isin(UNTESTED_ONLY)
    df["NonFav_Subtype"] = (~mol_raw.isin(FAV_SUBTYPES)) & (~mol_raw.isin(UNK_SUBTYPES)) & (~is_hhd)

    # Authoritative Panel SNV/InDel status aligned with Fig. 2 & Fig. 3 (clean QC; DDN24002785 = Pos)
    clean_mut = pd.read_csv(PANEL_CLEAN_TSV, sep="\t", low_memory=False)
    clean_ids = set(clean_mut["Patient_ID"].astype(str).str.strip())
    sub87_ids = set(pd.read_csv(SUB_87_TSV, sep="\t")["Sample_ID"].astype(str).str.strip())
    df["In_Panel87"] = df["Patient_ID"].isin(sub87_ids).astype(int)
    df["Panel_SNV_Neg"] = np.where(df["In_Panel87"] == 1, (~df["Patient_ID"].isin(clean_ids)).astype(float), np.nan)

    n_neg87 = int((df.loc[df["In_Panel87"] == 1, "Panel_SNV_Neg"] == 1.0).sum())
    n_pos87 = int((df.loc[df["In_Panel87"] == 1, "Panel_SNV_Neg"] == 0.0).sum())
    assert n_neg87 == 22 and n_pos87 == 65, f"Unexpected Panel87 counts: neg={n_neg87}, pos={n_pos87}"

    scan = pd.read_csv(PANEL87_SCAN, sep="\t")
    scan["Patient_ID"] = scan["Sample_ID"].astype(str).str.strip()
    scan = scan.rename(columns={"Somatic_SNV_Count": "Total_SNV_Count", "Subclonal_SNV_Count": "Subclonal_Mut_Count"})
    df = df.merge(scan[["Patient_ID", "Total_SNV_Count", "Subclonal_Mut_Count"]], on="Patient_ID", how="left", validate="one_to_one")

    muts = pd.read_csv(PANEL87_MUTS, sep="\t")
    muts["Patient_ID"] = muts["sample_id"].astype(str).str.strip()
    muts["vaf"] = pd.to_numeric(muts["vaf"], errors="coerce")
    muts_all_ids = set(muts["Patient_ID"])
    lv = muts[muts["vaf"] < 0.05].groupby("Patient_ID").size().rename("LowVAF_Mut_Count").reset_index()
    df = df.merge(lv, on="Patient_ID", how="left", validate="one_to_one")
    valid_zero_lv = (df["Total_SNV_Count"] == 0) | ((df["Total_SNV_Count"] > 0) & df["Patient_ID"].isin(muts_all_ids))
    df.loc[valid_zero_lv & df["LowVAF_Mut_Count"].isna(), "LowVAF_Mut_Count"] = 0.0

    p64 = pd.read_csv(PANEL64_METRICS, sep="\t")
    p64["Patient_ID"] = p64["Sample_ID"].astype(str).str.strip()
    p64["Effective_Cluster_Num_expH"] = np.exp(pd.to_numeric(p64["Shannon_Index"], errors="coerce"))
    df = df.merge(p64[["Patient_ID", "Effective_Cluster_Num_expH"]], on="Patient_ID", how="left", validate="one_to_one")

    m52 = pd.read_csv(MASTER52_TSV, sep="\t")
    m52["Patient_ID"] = m52["Patient_ID"].astype(str).str.strip()
    df = df.merge(m52[[
        "Patient_ID", "B_inB_Pct_Pro_B_Blast.x",
        "T_inT_Pct_Naive___Central_Memory_T_cells.x", "B_inB_Pct_Shannon_Entropy.x",
    ]].rename(columns={
        "B_inB_Pct_Pro_B_Blast.x": "ProB_Blast_Pct_52",
        "T_inT_Pct_Naive___Central_Memory_T_cells.x": "NaiveCM_T_Pct_52",
        "B_inB_Pct_Shannon_Entropy.x": "B_State_Shannon_Entropy_52",
    }), on="Patient_ID", how="left", validate="one_to_one")

    b52 = pd.read_csv(BAALC52_TSV, sep="\t")
    b52["Patient_ID"] = b52["Patient_ID"].astype(str).str.strip()
    df = df.merge(b52[["Patient_ID", "B_BAALC_Mean"]], on="Patient_ID", how="left", validate="one_to_one")

    mat42 = pd.read_csv(MAT42_TSV, sep="\t")
    mat42["Patient_ID"] = mat42["Patient_ID"].astype(str).str.strip()
    df = df.merge(mat42[["Patient_ID", "Cytoband_Count"]], on="Patient_ID", how="left", validate="one_to_one")

    bp = pd.read_csv(B_PROG_TSV, sep="\t")
    bp["Patient_ID"] = bp["Patient_ID"].astype(str).str.strip()
    for stg, cname in [("HSC-like_Blast", "HSC_Prolif_G2MS"), ("Pre-B_Blast", "PreB_Prolif_G2MS")]:
        sub = bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= 10)][["Patient_ID", "Prog_Proliferation_G2M_S"]].rename(
            columns={"Prog_Proliferation_G2M_S": cname}
        )
        df = df.merge(sub, on="Patient_ID", how="left", validate="one_to_one")
    return df


def compute_effect_table(df: pd.DataFrame, specs: list[tuple[str, str, str, bool]], ep_col: str, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for grp, col, lbl, is_bin in specs:
        s = df[[col, ep_col]].apply(pd.to_numeric, errors="coerce").dropna()
        g1 = s.loc[s[ep_col] == 1.0, col].to_numpy(float)
        g0 = s.loc[s[ep_col] == 0.0, col].to_numpy(float)
        st = rank_biserial_boot(g1, g0, is_bin, rng)
        rows.append({"Domain": grp, "Feature": lbl, "Column": col, "Is_Binary": is_bin, **st})
    out = pd.DataFrame(rows)
    out["BH_FDR_12"] = bh_fdr(out["P"].to_numpy(float))
    return out


def main() -> None:
    df = load_full_cohort()

    chk84 = df[(df["In_Panel87"] == 1) & df["Dual_MRD_bin"].notna()].copy()
    a_m = int(((chk84["Panel_SNV_Neg"] == 1) & (chk84["Dual_MRD_bin"] == 1)).sum())
    b_m = int(((chk84["Panel_SNV_Neg"] == 1) & (chk84["Dual_MRD_bin"] == 0)).sum())
    c_m = int(((chk84["Panel_SNV_Neg"] == 0) & (chk84["Dual_MRD_bin"] == 1)).sum())
    d_m = int(((chk84["Panel_SNV_Neg"] == 0) & (chk84["Dual_MRD_bin"] == 0)).sum())
    or_mrd, lo_mrd, hi_mrd, p_mrd = or_haldane(a_m, b_m, c_m, d_m)
    print(f"[Audit Panel87 x Dual MRD] SNV-neg: {a_m}/{a_m+b_m}, SNV-pos: {c_m}/{c_m+d_m}, OR={or_mrd:.2f} ({lo_mrd:.2f}-{hi_mrd:.2f}), Fisher P={p_mrd:.6f}")

    all_specs = [
        ("DNA", "Panel_SNV_Neg", "Panel SNV/InDel-negative (n=87)", True),
        ("DNA", "Total_SNV_Count", "Total SNV count (n=87)", False),
        ("DNA", "LowVAF_Mut_Count", "Low-VAF mutation count (n=87)", False),
        ("DNA", "Cytoband_Count", "Cytoband CNV count (n=42)", False),
        ("DNA", "Subclonal_Mut_Count", "Subclonal mutation count (n=87)", False),
        ("DNA", "Effective_Cluster_Num_expH", "Effective clusters exp(H) (n=64)", False),
        ("Cellular", "ProB_Blast_Pct_52", "Pro-B blast (%) (n=52)", False),
        ("Cellular", "B_BAALC_Mean", "B-cell BAALC expression (n=52)", False),
        ("Cellular", "NaiveCM_T_Pct_52", "Naïve/CM T-cell (%) (n=52)", False),
        ("Cellular", "B_State_Shannon_Entropy_52", "B-state entropy (n=52)", False),
        ("Cellular", "HSC_Prolif_G2MS", "HSC-like G2M/S score (n=42)", False),
        ("Cellular", "PreB_Prolif_G2MS", "Pre-B G2M/S score (n=42)", False),
    ]
    t_mrd_all = compute_effect_table(df, all_specs, "Dual_MRD_bin", seed=101)
    t_esc_all = compute_effect_table(df, all_specs, "Blina_or_HSCT", seed=102)
    keep_cols = ["Panel_SNV_Neg", "ProB_Blast_Pct_52", "B_BAALC_Mean", "NaiveCM_T_Pct_52", "B_State_Shannon_Entropy_52"]
    t_mrd_5 = t_mrd_all[t_mrd_all["Column"].isin(keep_cols)].set_index("Column").loc[keep_cols].reset_index()
    t_esc_5 = t_esc_all[t_esc_all["Column"].isin(keep_cols)].set_index("Column").loc[keep_cols].reset_index()

    ev87 = df[(df["In_Panel87"] == 1) & df["EFS_Month"].notna() & df["Event_bin"].notna()].copy()
    mrd_neg = df[
        (df["Dual_MRD_bin"] == 0.0) & df["EFS_Month"].notna() & df["Event_bin"].notna() & (df["EFS_Month"] > LANDMARK_MONTHS)
    ].copy()
    lm72 = mrd_neg[mrd_neg["In_Panel87"] == 1].copy()

    # NOPHO duplicate conflict audit & Baseline_NCI_HR (age-based proxy)
    master = pd.read_csv(MASTER_NOPHO_TSV, sep="\t", low_memory=False)
    p242 = pd.read_csv(P242_TSV, sep="\t", low_memory=False)
    nm_raw = master[master["Cohort"] == "NOPHO_ALL2008"].copy()
    np_raw = p242[p242["Cohort"] == "NOPHO_ALL2008"].copy()
    assert (nm_raw.groupby("Patient_ID")["Relapse_Event"].nunique(dropna=True) <= 1).all(), "Conflicting Relapse_Event in NOPHO duplicates"
    assert (np_raw.groupby("Patient_ID")["Panel242_Negative"].nunique(dropna=True) <= 1).all(), "Conflicting Panel242_Negative in NOPHO duplicates"
    nv = nm_raw.drop_duplicates("Patient_ID", keep="first").merge(
        np_raw.drop_duplicates("Patient_ID", keep="first")[["Patient_ID", "Panel242_Negative"]],
        on="Patient_ID", how="left",
    )
    nv = nv[nv["Panel242_Negative"].notna() & nv["Relapse_Event"].isin([0, 1])].copy()
    nv["NCI_Age_HR"] = pd.to_numeric(nv["Baseline_NCI_HR"], errors="coerce").fillna(0).astype(int)

    # Event capture data for Panel 6e
    e_d = max(int(ev87["Event_bin"].sum()), 1)
    d_c1 = ev87["NCI_HR"] == 1
    d_c2 = d_c1 | ev87["NonFav_Subtype"]
    d_c3 = d_c2 | (ev87["Panel_SNV_Neg"] == 1)
    d_rows = []
    for step_lbl, mask in [("NCI HR", d_c1), ("+Subtype", d_c2), ("+Panel-\nneg", d_c3)]:
        k = int(ev87.loc[mask, "Event_bin"].sum())
        d_rows.append({"Cohort": "Discovery (Panel87)", "Step": step_lbl.replace("\n", ""), "Events_Captured": k, "Total_Events": e_d, "Capture_Pct": 100.0 * k / e_d})

    e_n = max(int(nv["Relapse_Event"].sum()), 1)
    sub_n = nv["Molecular_Subtype"].fillna("").astype(str).str.strip().str.upper()
    nonfav_n = (~sub_n.isin(FAV_SUBTYPES)) & (~sub_n.isin(UNK_SUBTYPES))
    n_c1 = nv["NCI_Age_HR"] == 1
    n_c2 = n_c1 | nonfav_n
    n_c3 = n_c2 | (nv["Panel242_Negative"] == 1)
    n_rows = []
    for step_lbl, mask in [("Age-based\nNCI HR", n_c1), ("+Subtype", n_c2), ("+Panel-\nneg", n_c3)]:
        k = int(nv.loc[mask, "Relapse_Event"].sum())
        n_rows.append({"Cohort": "NOPHO ALL 2008", "Step": step_lbl.replace("\n", " "), "Events_Captured": k, "Total_Events": e_n, "Capture_Pct": 100.0 * k / e_n})
    cap_df = pd.DataFrame(d_rows + n_rows)

    # =========================================================================
    # Build Clean 3 x 2 Layout (NO overall suptitle)
    # =========================================================================
    fig = plt.figure(figsize=(14.6, 14.2), dpi=300)
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.05, 0.96, 1.00], width_ratios=[1.06, 1.04], hspace=0.46, wspace=0.38)

    # ---- 6a: Swimmer plot (unchanged from v2) ----
    ax_a = fig.add_subplot(gs[0, 0])
    sw = df[df["EFS_Month"].notna() & df["Event_bin"].isin([0, 1])].copy()
    sw["ord"] = sw["Dual_MRD_bin"].fillna(-1.0)
    sw = sw.sort_values(["ord", "Event_bin", "EFS_Month"]).reset_index(drop=True)
    for i, r in sw.iterrows():
        col = PAL["terracotta"] if r["Dual_MRD_bin"] == 1.0 else (PAL["navy"] if r["Dual_MRD_bin"] == 0.0 else PAL["slate"])
        ax_a.plot([0, r["EFS_Month"]], [i, i], color=col, lw=1.15, alpha=0.88, zorder=1)
        if r["Blina_bin"] == 1.0 and pd.isna(r["Blina_Months_from_Dx"]):
            ax_a.add_patch(Rectangle((-3.8, i - 0.36), 1.3, 0.72, facecolor=PAL["blina"], edgecolor="none", alpha=0.85))
        if r["HSCT_bin"] == 1.0 and pd.isna(r["HSCT_Months_from_Dx"]):
            ax_a.add_patch(Rectangle((-2.1, i - 0.36), 1.3, 0.72, facecolor=PAL["hsct"], edgecolor="none", alpha=0.90))
        if r["Blina_bin"] == 1.0 and pd.notna(r["Blina_Months_from_Dx"]):
            ax_a.scatter(r["Blina_Months_from_Dx"], i, marker="^", s=18, color=PAL["blina"], edgecolor="white", lw=0.25, zorder=4)
        if r["HSCT_bin"] == 1.0 and pd.notna(r["HSCT_Months_from_Dx"]):
            ax_a.scatter(r["HSCT_Months_from_Dx"], i, marker="D", s=16, color=PAL["hsct"], edgecolor=PAL["dark"], lw=0.35, zorder=5)
        if r["Event_bin"] == 1.0:
            if r["Relapse_bin"] == 1.0:
                ax_a.scatter(r["EFS_Month"], i, marker="X", s=26, color="#4A1510", zorder=6)
            else:
                ax_a.scatter(r["EFS_Month"], i, marker="s", s=22, color="#7C2D12", zorder=6)
    ax_a.axvline(LANDMARK_MONTHS, color=PAL["muted"], ls="--", lw=0.85, zorder=0)
    ax_a.axvline(-0.4, color="#475569", lw=0.8)
    leg_a = [
        Line2D([0], [0], color=PAL["terracotta"], lw=2.0, label="Dual MRD+"),
        Line2D([0], [0], color=PAL["navy"], lw=2.0, label="Dual MRD−"),
        Line2D([0], [0], color=PAL["slate"], lw=2.0, label="MRD unknown"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=PAL["blina"], markersize=6.2, label="Blina start"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=PAL["hsct"], markeredgecolor=PAL["dark"], markeredgewidth=0.4, markersize=5.4, label="HSCT start"),
        Patch(facecolor=PAL["blina"], alpha=0.85, label="Blina (date NA)"),
        Patch(facecolor=PAL["hsct"], alpha=0.90, label="HSCT (date NA)"),
        Line2D([0], [0], marker="X", color="w", markerfacecolor="#4A1510", markersize=6.0, label="Relapse"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#7C2D12", markersize=5.2, label="Non-relapse ev."),
    ]
    ax_a.legend(handles=leg_a, loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=6.5, ncol=3, columnspacing=0.8)
    ax_a.set_xlim(-4.6, float(sw["EFS_Month"].max()) + 4.0)
    ax_a.set_ylim(-1.5, len(sw) + 2.0)
    ax_a.set_yticks([])
    ax_a.set_ylabel(f"Patients (n={len(sw)})", fontsize=8.8, fontweight="bold")
    ax_a.set_xlabel("Time from diagnosis (months)", fontsize=8.6, fontweight="bold")
    ax_a.set_title("a  Discovery clinical courses & treatment timing", loc="left", fontsize=10.0, fontweight="bold", pad=10)

    # ---- 6b: All SOLID filled navy markers; circle = Dual MRD, square = Blina/HSCT ----
    ax_b = fig.add_subplot(gs[0, 1])
    y_lbls_5 = [
        "Panel SNV/InDel-\nnegative (n=87)",
        "Pro-B blast (%)\n(n=52)",
        "B-cell BAALC\nexpression (n=52)",
        "Naïve/CM T-cell\n(%) (n=52)",
        "B-state entropy\n(n=52)",
    ]
    ys_b = np.arange(len(keep_cols))[::-1]
    ax_b.axvline(0.0, color=PAL["muted"], ls="--", lw=0.95, zorder=1)
    for row_idx, y_base in enumerate(ys_b):
        for ep_tbl, dy, mk in [(t_mrd_5, +0.16, "o"), (t_esc_5, -0.16, "s")]:
            r = ep_tbl.iloc[row_idx]
            rv, lo, hi, pv, qv = float(r["r"]), float(r["CI_Low"]), float(r["CI_High"]), float(r["P"]), float(r["BH_FDR_12"])
            is_nom = np.isfinite(pv) and pv < 0.05
            is_q = np.isfinite(qv) and qv < 0.05
            ax_b.errorbar(
                rv, y_base + dy, xerr=[[max(0.0, rv - lo)], [max(0.0, hi - rv)]],
                fmt="none", ecolor=PAL["navy"], elinewidth=1.4, capsize=3.0, zorder=2,
            )
            ax_b.scatter(
                rv, y_base + dy, s=48, marker=mk,
                facecolor=PAL["navy"], edgecolor=PAL["navy"], linewidths=1.0, zorder=3,
            )
            p_txt = f"P={pv:.1e}" if pv < 0.001 else f"P={pv:.3f}"
            if is_q:
                p_txt += " (q<0.05)"
            ax_b.text(
                1.03, y_base + dy, p_txt,
                va="center", ha="left", fontsize=7.0,
                fontweight="bold" if is_nom else "normal",
                color=PAL["sig_red"] if is_nom else PAL["dark"],
            )
    ax_b.set_yticks(ys_b)
    ax_b.set_yticklabels(y_lbls_5, fontsize=8.0, fontweight="bold", color=PAL["dark"])
    ax_b.set_xlim(-1.02, 1.66)
    ax_b.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax_b.set_ylim(-0.65, len(keep_cols) - 0.35)
    ax_b.set_xlabel("Rank-biserial r (95% bootstrap CI)", fontsize=8.6, fontweight="bold")
    leg_b = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["navy"], markeredgecolor=PAL["navy"], markersize=6.4, label="Day 46 Dual MRD"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=PAL["navy"], markeredgecolor=PAL["navy"], markersize=6.2, label="Blina/HSCT escalation"),
    ]
    ax_b.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=2, frameon=False, fontsize=7.4)
    ax_b.set_title("b  Key baseline features vs early MRD & escalation", loc="left", fontsize=10.0, fontweight="bold", pad=10)

    # ---- 6c: Discovery EFS KM + padded risk table ----
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[3.2, 1.35], hspace=0.24)
    hr_c, lo_c, hi_c, plr_c = plot_km_with_risk_table(
        fig.add_subplot(gs_c[0]), fig.add_subplot(gs_c[1]),
        ev87, "EFS_Month", "Event_bin", "Panel_SNV_Neg",
        "c  Exploratory EFS by panel mutation status (discovery cohort)",
        "Time from diagnosis (months)",
    )

    # ---- 6d: NOPHO relapse dot plot (unchanged from v2) ----
    ax_d = fig.add_subplot(gs[1, 1])
    n_neg, n_pos = nv[nv["Panel242_Negative"] == 1], nv[nv["Panel242_Negative"] == 0]
    a_n, b_n = int((n_neg["Relapse_Event"] == 1).sum()), int((n_neg["Relapse_Event"] == 0).sum())
    c_n, d_n = int((n_pos["Relapse_Event"] == 1).sum()), int((n_pos["Relapse_Event"] == 0).sum())
    pn, ln, hn = wilson_ci(a_n, a_n + b_n)
    pp, lp, hp = wilson_ci(c_n, c_n + d_n)
    orr_n, olo_n, ohi_n, op_n = or_haldane(a_n, b_n, c_n, d_n)
    ax_d.errorbar([0, 1], [pn * 100, pp * 100], yerr=[[(pn - ln) * 100, (pp - lp) * 100], [(hn - pn) * 100, (hp - pp) * 100]],
                  fmt="o", color=PAL["dark"], capsize=4.0, lw=1.4, ms=7.0)
    ax_d.scatter([0], [pn * 100], color=PAL["terracotta"], s=64, zorder=5)
    ax_d.scatter([1], [pp * 100], color=PAL["navy"], s=64, zorder=5)
    ax_d.set_xticks([0, 1])
    ax_d.set_xticklabels([f"Panel SNV/InDel-\nnegative (n={a_n+b_n})", f"Panel SNV/InDel-\npositive (n={c_n+d_n})"], fontweight="bold", fontsize=8.0)
    ax_d.set_xlim(-0.5, 1.5); ax_d.set_ylim(0, max(hn * 100 + 6, 22))
    ax_d.set_ylabel("Relapse proportion (%)", fontsize=8.6, fontweight="bold")
    ax_d.text(0.5, 0.94, f"OR = {orr_n:.2f} ({olo_n:.2f}–{ohi_n:.2f})\nFisher P = {op_n:.4f}",
              ha="center", va="top", transform=ax_d.transAxes, fontsize=8.2, fontweight="bold", color=PAL["dark"])
    ax_d.set_title("d  NOPHO relapse comparison (external exploratory)", loc="left", fontsize=9.8, fontweight="bold", pad=8)

    # ---- 6e: Cumulative event capture (cohort-colored, direct bar labels, no Tier 1-3) ----
    ax_e = fig.add_subplot(gs[2, 0])
    d_caps = [r["Capture_Pct"] for r in d_rows]
    n_caps = [r["Capture_Pct"] for r in n_rows]
    xg = np.array([0.0, 0.30, 0.60, 1.32, 1.62, 1.92])
    cols_e = [PAL["navy"]] * 3 + [PAL["terracotta"]] * 3
    bars_e = ax_e.bar(xg, d_caps + n_caps, width=0.22, color=cols_e, edgecolor=PAL["dark"], lw=0.6, alpha=0.90)
    for bar, r in zip(bars_e, d_rows + n_rows):
        ax_e.text(
            bar.get_x() + bar.get_width() / 2.0, r["Capture_Pct"] + 2.2,
            f"{r['Capture_Pct']:.0f}%\n({r['Events_Captured']}/{r['Total_Events']})",
            ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=PAL["dark"],
        )
    ax_e.set_xticks(xg)
    ax_e.set_xticklabels(
        ["NCI HR", "+Subtype", "+Panel-\nneg", "Age-based\nNCI HR", "+Subtype", "+Panel-\nneg"],
        fontsize=7.3, fontweight="bold", color=PAL["dark"],
    )
    ax_e.set_ylim(0, 118)
    ax_e.set_ylabel("Events / relapses captured (%)", fontsize=8.6, fontweight="bold")
    leg_e = [
        Patch(facecolor=PAL["navy"], edgecolor=PAL["dark"], alpha=0.90, label=f"Discovery cohort (n={len(ev87)}; EFS events)"),
        Patch(facecolor=PAL["terracotta"], edgecolor=PAL["dark"], alpha=0.90, label=f"NOPHO ALL 2008 (n={len(nv)}; relapses)"),
    ]
    ax_e.legend(handles=leg_e, loc="upper left", ncol=1, fontsize=7.2, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    ax_e.set_title("e  Cumulative event capture across risk and panel criteria", loc="left", fontsize=9.8, fontweight="bold", pad=10)

    # ---- 6f: Grouped 3-block sensitivity summary (restored n=52 Subtyped EFS) ----
    ax_f = fig.add_subplot(gs[2, 1])
    ev_sub = ev87[ev87["Subtype_Tested"]].copy()
    hr_lm, lo_lm, hi_lm, p_lm = fit_survival_pair(lm72, "Landmark_EFS_Month", "Event_bin", "Panel_SNV_Neg")

    s_neg, s_pos = ev_sub[ev_sub["Panel_SNV_Neg"] == 1], ev_sub[ev_sub["Panel_SNV_Neg"] == 0]
    or_sub, lo_sub, hi_sub, p_sub = or_haldane(
        int((s_neg["Event_bin"] == 1).sum()), int((s_neg["Event_bin"] == 0).sum()),
        int((s_pos["Event_bin"] == 1).sum()), int((s_pos["Event_bin"] == 0).sum()),
    )

    sens_rows = [
        # Bottom-to-top display coordinates carefully spaced for 3 labeled group headers
        {"Group": "External relapse (OR*)", "y": 0.0, "Label": f"NOPHO relapse\n(n={len(nv)})", "Metric": "OR*",
         "Est": orr_n, "Low": olo_n, "High": ohi_n, "P": op_n, "P_Type": "Fisher", "Color": PAL["blina"]},
        {"Group": "Binary clinical outcomes (OR*)", "y": 1.3, "Label": f"Day 46 Dual MRD\n(n={len(chk84)})", "Metric": "OR*",
         "Est": or_mrd, "Low": lo_mrd, "High": hi_mrd, "P": p_mrd, "P_Type": "Fisher", "Color": PAL["hsct"]},
        {"Group": "Binary clinical outcomes (OR*)", "y": 2.25, "Label": f"Subtyped EFS\n(n={len(ev_sub)}; sep.*)", "Metric": "OR*",
         "Est": or_sub, "Low": lo_sub, "High": hi_sub, "P": p_sub, "P_Type": "Fisher", "Color": PAL["hsct"]},
        {"Group": "Survival associations (Cox HR)", "y": 3.55, "Label": f"MRD-neg subgroup\nEFS (n={len(lm72)})", "Metric": "Cox HR",
         "Est": hr_lm, "Low": lo_lm, "High": hi_lm, "P": p_lm, "P_Type": "LR", "Color": PAL["hsct"]},
        {"Group": "Survival associations (Cox HR)", "y": 4.5, "Label": f"Full EFS\n(discovery cohort, n={len(ev87)})", "Metric": "Cox HR",
         "Est": hr_c, "Low": lo_c, "High": hi_c, "P": plr_c, "P_Type": "LR", "Color": PAL["hsct"]},
    ]
    ax_f.axvline(1.0, color=PAL["muted"], ls="--", lw=0.95, zorder=1)
    ax_f.axhline(0.75, color="#CBD5E1", ls=":", lw=0.95)
    ax_f.axhline(3.00, color="#CBD5E1", ls=":", lw=0.95)
    ax_f.set_xscale("log")

    # Section subheaders cleanly placed above each block
    for y_hdr, hdr_txt in [
        (5.05, "Survival associations (Cox HR)"),
        (2.80, "Binary clinical outcomes (OR*)"),
        (0.55, "External relapse (OR*)"),
    ]:
        ax_f.text(0.01, y_hdr, hdr_txt, transform=ax_f.get_yaxis_transform(), ha="left", va="center",
                  fontsize=7.3, fontweight="bold", color=PAL["muted"])

    for r in sens_rows:
        yi = r["y"]
        est, lo, hi = max(float(r["Est"]), 1e-2), max(float(r["Low"]), 1e-2), max(float(r["High"]), float(r["Est"]))
        ax_f.errorbar(est, yi, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                      fmt="o", color=r["Color"], capsize=3.2, lw=1.45, ms=6.2, zorder=3)
        p_col = PAL["sig_red"] if r["P"] < 0.05 else PAL["dark"]
        ax_f.text(
            0.99, yi + 0.16,
            f"{r['Metric']} {est:.2f} [{lo:.2f}–{hi:.2f}] ({r['P_Type']} P={r['P']:.3f})",
            transform=ax_f.get_yaxis_transform(), ha="right", va="bottom",
            fontsize=6.9, fontweight="bold" if r["P"] < 0.05 else "normal", color=p_col,
        )
    ax_f.set_yticks([r["y"] for r in sens_rows])
    ax_f.set_yticklabels([r["Label"] for r in sens_rows], fontsize=7.6, fontweight="bold", color=PAL["dark"])
    ax_f.set_xlim(0.20, 1500.0)
    ax_f.set_ylim(-0.55, 5.45)
    ax_f.set_xlabel("Effect size: Panel SNV/InDel-negative vs positive (log scale)", fontsize=8.3, fontweight="bold")
    ax_f.set_title("f  Sensitivity summary (non-equivalent scales)", loc="left", fontsize=9.8, fontweight="bold", pad=10)

    fig.subplots_adjust(left=0.11, right=0.97, top=0.95, bottom=0.06)
    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight", pad_inches=0.24)
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight", pad_inches=0.24)
    plt.close(fig)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "6a_Swimmer", f"Fig. 6a: Discovery Swimmer Plot with Treatment Timing (n={len(sw)})",
                sw[["Patient_ID", "Dual_MRD_bin", "Blina_bin", "Blina_Months_from_Dx", "HSCT_bin", "HSCT_Months_from_Dx", "EFS_Month", "Event_bin", "Relapse_bin"]])
    write_sheet(wb, "6b_Top5_DualMRD_and_Esc", "Fig. 6b: 5 Displayed Features (uniform solid navy; circle=Dual MRD, square=Blina/HSCT)",
                pd.concat([t_mrd_5.assign(Endpoint="Day46_Dual_MRD"), t_esc_5.assign(Endpoint="Blina_or_HSCT")], ignore_index=True))
    write_sheet(wb, "6b_All12_Features_Full", "Supplementary Reference: All 12 Pre-specified Fig. 2-5 Features",
                pd.concat([t_mrd_all.assign(Endpoint="Day46_Dual_MRD"), t_esc_all.assign(Endpoint="Blina_or_HSCT")], ignore_index=True))
    write_sheet(wb, "6c_Discovery_EFS_n87", f"Fig. 6c: Panel87 EFS by Clean-QC SNV/InDel Status (HR={hr_c:.2f}, log-rank P={plr_c:.4f})",
                ev87[["Patient_ID", "Panel_SNV_Neg", "EFS_Month", "Event_bin"]])
    write_sheet(wb, "6d_NOPHO_Relapse", f"Fig. 6d: NOPHO ALL 2008 Relapse by Panel242_Negative (OR={orr_n:.2f}, Fisher P={op_n:.4f})",
                nv[["Patient_ID", "Panel242_Negative", "Relapse_Event"]])
    write_sheet(wb, "6e_Cumulative_Capture", "Fig. 6e: Cumulative Event Capture Across Risk and Panel Criteria", cap_df)
    write_sheet(wb, "6f_Sensitivity_Summary", "Fig. 6f: Grouped Sensitivity Summary (Survival Cox HR vs Binary OR*)", pd.DataFrame(sens_rows).drop(columns=["y", "Color"]))
    wb.save(OUT_XLSX)

    print(f"OK: {OUT_PDF}")
    print(f"OK: {OUT_PNG}")
    print(f"OK: {OUT_XLSX}")
    print("[6e] Cumulative capture:\n" + cap_df[["Cohort", "Step", "Events_Captured", "Total_Events", "Capture_Pct"]].to_string(index=False))
    print("[6f] Sensitivity summary:\n" + pd.DataFrame(sens_rows)[["Group", "Metric", "Est", "Low", "High", "P", "P_Type"]].to_string(index=False))


if __name__ == "__main__":
    main()
