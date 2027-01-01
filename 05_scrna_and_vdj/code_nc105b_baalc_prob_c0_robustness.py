#!/usr/bin/env python3
"""
Step 91B (code_nc105b - Revised): Targeted Robustness & Independence Audit of BAALC, Pro-B%,
and Quiescent C0% in the Locked 52-Patient scRNA-seq Cohort (8 Dual MRD+ vs. 44 Dual MRD-).

Outputs:
  1. Excel Workbook (8 sheets):
       /data/BALL_processed/NC_revision_1st/final_tables/Fig4_BAALC_ProB_C0_Robustness.xlsx
  2. Diagnostic Figure (4 panels):
       /data/BALL_processed/NC_revision_1st/final_figures/supplementary/Fig4_BAALC_ProB_C0_Diagnostic.pdf/.png
"""

import os
import glob
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
SWEEP_DIR = os.path.join(BASE_DIR, "Patient_Level_Association_Sweep")
TMP_DIR = os.path.join(BASE_DIR, "final_tables", "tmp_nc105")
CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
MASTER_52_TSV = os.path.join(SWEEP_DIR, "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv")

OUT_XLSX = os.path.join(BASE_DIR, "final_tables", "Fig4_BAALC_ProB_C0_Robustness.xlsx")
OUT_FIG_DIR = os.path.join(BASE_DIR, "final_figures", "supplementary")
os.makedirs(OUT_FIG_DIR, exist_ok=True)
OUT_PDF = os.path.join(OUT_FIG_DIR, "Fig4_BAALC_ProB_C0_Diagnostic.pdf")
OUT_PNG = os.path.join(OUT_FIG_DIR, "Fig4_BAALC_ProB_C0_Diagnostic.png")

PALETTE = {
    "navy": "#3C5488",
    "terracotta": "#D96B52",
    "slate": "#8491B4",
    "sage": "#5E8C7F",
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


def bh_fdr(pvals):
    """Compute Benjamini-Hochberg FDR while preserving NaN entries."""
    p_arr = np.asarray(pvals, dtype=float)
    q_arr = np.full(len(p_arr), np.nan, dtype=float)
    valid = np.isfinite(p_arr)
    m = int(valid.sum())
    if m == 0:
        return q_arr
    idx = np.argsort(p_arr[valid])
    ranked_p = p_arr[valid][idx]
    raw_q = ranked_p * m / np.arange(1, m + 1, dtype=float)
    monotone_q = np.clip(np.minimum.accumulate(raw_q[::-1])[::-1], 0.0, 1.0)
    out_valid = np.empty(m, dtype=float)
    out_valid[idx] = monotone_q
    q_arr[valid] = out_valid
    return q_arr


def write_styled_sheet(wb, sheet_name, title_text, df_in):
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
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 48)


def parse_mrd_strict(series):
    res = []
    for v in series:
        if pd.isna(v):
            res.append(np.nan)
            continue
        s = str(v).strip()
        if s.startswith("Positive"):
            res.append(1.0)
        elif s.startswith("Negative"):
            res.append(0.0)
        else:
            res.append(np.nan)
    return np.array(res, dtype=float)


def compute_dual_mrd(vdj, flow):
    out = np.full(len(vdj), np.nan, dtype=float)
    for i, (v, f) in enumerate(zip(vdj, flow)):
        if (not np.isnan(v) and v == 1.0) or (not np.isnan(f) and f == 1.0):
            out[i] = 1.0
        elif (not np.isnan(v) and v == 0.0) or (not np.isnan(f) and f == 0.0):
            out[i] = 0.0
    return out


def rank_partial_corr(x, y, cont_covs=None, cat_covs=None):
    """Rank-based partial correlation with exact df = n - 2 - k_cov."""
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
    assert rank_c == C.shape[1], "Rank-deficient covariate matrix in rank_partial_corr()"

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


def fit_ridge_logistic(X_raw, y_bin, l2_lambda=1.0):
    """Fit L2-penalized logistic regression on standardized predictors (unpenalized intercept)."""
    y = np.asarray(y_bin, dtype=float)
    means = np.mean(X_raw, axis=0)
    stds = np.std(X_raw, axis=0, ddof=1)
    X = (X_raw - means) / stds
    n, p = X.shape

    def loss_and_grad(params):
        b0 = params[0]
        b = params[1:]
        z = b0 + X @ b
        z_clip = np.clip(z, -30.0, 30.0)
        prob = 1.0 / (1.0 + np.exp(-z_clip))
        nll = -np.sum(y * np.log(np.clip(prob, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - prob, 1e-12, 1.0)))
        pen = 0.5 * l2_lambda * np.sum(b ** 2)
        grad_b0 = np.sum(prob - y)
        grad_b = X.T @ (prob - y) + l2_lambda * b
        return nll + pen, np.concatenate([[grad_b0], grad_b])

    res = minimize(loss_and_grad, np.zeros(p + 1), jac=True, method="BFGS")
    assert res.success, f"Ridge logistic optimization failed: {res.message}"
    return res.x[0], res.x[1:]


def load_cohort_52():
    """Load and merge locked clinical, scRNA master, C0 cluster, and BAALC tables (n=52)."""
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    assert clin["Patient_ID"].is_unique

    clin["MRD_VDJ_Pos"] = parse_mrd_strict(clin["MRD_VDJ"])
    clin["MRD_Flow_Pos"] = parse_mrd_strict(clin["MRD_Flow"])
    clin["Dual_MRD_Pos"] = compute_dual_mrd(clin["MRD_VDJ_Pos"].values, clin["MRD_Flow_Pos"].values)

    mol_sub = clin["WHO_ICC_Molecular_Subtype"].astype(str).str.strip()
    g_ploidy = clin["Clinical_G_Banding_Ploidy_Status"].astype(str).str.strip()
    strict_sub = []
    for ms, gp in zip(mol_sub, g_ploidy):
        if ms not in ["Unclassified", "Untested", "nan", ""]:
            strict_sub.append(ms)
        elif ms == "Unclassified":
            strict_sub.append("Confirmed_HHD" if gp == "High-Hyperdiploid (51-67 chrs, G-banding)" else "True_B_ALL_NOS")
        else:
            strict_sub.append("Molecularly_Untested")
    clin["Strict_Subtype"] = strict_sub
    clin["Is_G_HHD"] = (g_ploidy == "High-Hyperdiploid (51-67 chrs, G-banding)").astype(int)

    sc_df = pd.read_csv(MASTER_52_TSV, sep="\t")
    sc_df["Patient_ID"] = sc_df["Patient_ID"].astype(str).str.strip()
    assert len(sc_df) == 52 and sc_df["Patient_ID"].is_unique
    sc_df = sc_df.drop(columns=[c for c in sc_df.columns if c.endswith(".y")])
    sc_df.columns = [c[:-2] if c.endswith(".x") else c for c in sc_df.columns]

    c0_cands_names = ["B_ClustPct_C0", "B_ClustPct_0", "Quiescent_C0_Pct"]
    c0_col = next((c for c in c0_cands_names if c in sc_df.columns), None)
    if c0_col is None:
        c0_source_file = None
        for fp in sorted(glob.glob(os.path.join(SWEEP_DIR, "*.tsv"))):
            if fp == MASTER_52_TSV:
                continue
            hdr_cols = pd.read_csv(fp, sep="\t", nrows=0).columns.tolist()
            hit = next((c for c in c0_cands_names if c in hdr_cols), None)
            if hit is not None:
                edf = pd.read_csv(fp, sep="\t")
                edf["Patient_ID"] = edf["Patient_ID"].astype(str).str.strip()
                assert len(edf) == 52 and edf["Patient_ID"].is_unique
                sc_df = pd.merge(sc_df, edf[["Patient_ID", hit]], on="Patient_ID", how="inner", validate="one_to_one")
                c0_col = hit
                c0_source_file = os.path.basename(fp)
                break
        assert c0_col is not None, f"Could not locate C0 column {c0_cands_names} in {SWEEP_DIR}"
        print(f"Located Quiescent C0 column '{c0_col}' in {c0_source_file}")

    overlap_cols = [c for c in clin.columns if c in sc_df.columns and c != "Patient_ID"]
    df52 = pd.merge(sc_df.drop(columns=overlap_cols), clin, on="Patient_ID", how="inner", validate="one_to_one")
    assert len(df52) == 52

    baalc_ov = pd.read_csv(os.path.join(TMP_DIR, "B_BAALC_patient_overall.tsv"), sep="\t")
    baalc_ov["Patient_ID"] = baalc_ov["Patient_ID"].astype(str).str.strip()
    df52 = pd.merge(df52, baalc_ov, on="Patient_ID", how="inner", validate="one_to_one")
    assert len(df52) == 52

    baalc_st = pd.read_csv(os.path.join(TMP_DIR, "B_BAALC_patient_by_stage.tsv"), sep="\t")
    baalc_st["Patient_ID"] = baalc_st["Patient_ID"].astype(str).str.strip()
    baalc_st = pd.merge(
        baalc_st,
        df52[["Patient_ID", "Dual_MRD_Pos"]],
        on="Patient_ID",
        how="inner",
        validate="many_to_one",
    )

    df52["Quiescent_C0_Pct"] = pd.to_numeric(df52[c0_col], errors="coerce")
    df52["ProB_Blast_Pct"] = pd.to_numeric(df52["B_inB_Pct_Pro_B_Blast"], errors="coerce")

    assert df52["Dual_MRD_Pos"].notna().all()
    assert int((df52["Dual_MRD_Pos"] == 1).sum()) == 8 and int((df52["Dual_MRD_Pos"] == 0).sum()) == 44
    assert df52["B_BAALC_Mean"].notna().all() and df52["ProB_Blast_Pct"].notna().all() and df52["Quiescent_C0_Pct"].notna().all()

    prob_sub = baalc_st[(baalc_st["Stage"] == "Pro-B_Blast") & (baalc_st["Stage_Cells"] >= 10)][["Patient_ID", "BAALC_Mean"]].rename(
        columns={"BAALC_Mean": "ProB_WithinStage_BAALC_ge10"}
    )
    df52 = pd.merge(df52, prob_sub, on="Patient_ID", how="left", validate="one_to_one")

    return df52, baalc_st


def run_module_a_cross_feature(df52):
    """Module A: Pairwise Spearman correlations among BAALC, Pro-B%, and Quiescent C0%."""
    pairs = [
        ("B_BAALC_Mean", "ProB_Blast_Pct", "1_BAALC (All B) vs Pro-B Blast (% of B)"),
        ("B_BAALC_Mean", "Quiescent_C0_Pct", "2_BAALC (All B) vs Quiescent C0 (% of B)"),
        ("ProB_Blast_Pct", "Quiescent_C0_Pct", "3_Pro-B Blast (% of B) vs Quiescent C0 (% of B)"),
        ("ProB_WithinStage_BAALC_ge10", "ProB_Blast_Pct", "4_BAALC (Within Pro-B, >=10 cells) vs Pro-B Blast (%)"),
        ("ProB_WithinStage_BAALC_ge10", "Quiescent_C0_Pct", "5_BAALC (Within Pro-B, >=10 cells) vs Quiescent C0 (%)"),
    ]
    rows = []
    for c1, c2, lbl in pairs:
        sub = df52[[c1, c2]].dropna()
        rho, pval = stats.spearmanr(sub[c1].values, sub[c2].values)
        rows.append({
            "Comparison": lbl,
            "Evaluated_N": len(sub),
            "Spearman_Rho": round(float(rho), 4),
            "TwoSided_P": float(pval),
        })
    res = pd.DataFrame(rows)
    res["FDR_BH"] = bh_fdr(res["TwoSided_P"].values)
    return res


def run_module_b_stage_baalc(df52, baalc_st):
    """Module B: Overall and stage-specific BAALC expression vs Dual MRD+ (8 vs 44)."""
    stages = ["HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Mature_B", "Cycling_BALL_Blast"]
    rows = []

    for metric_col, m_lbl in [("B_BAALC_Mean", "Mean_LogNorm"), ("B_BAALC_PctPos", "Pct_BAALC_Pos_Cells")]:
        g1 = df52.loc[df52["Dual_MRD_Pos"] == 1, metric_col].values
        g0 = df52.loc[df52["Dual_MRD_Pos"] == 0, metric_col].values
        _, pv = stats.mannwhitneyu(g1, g0, alternative="two-sided")
        rows.append({
            "Compartment": "All_B_Cells",
            "Min_Cells_Filter": "All",
            "BAALC_Metric": m_lbl,
            "N_MRD_Pos": len(g1),
            "N_MRD_Neg": len(g0),
            "Pct_Cohort_Evaluable": 100.0,
            "Median_MRD_Pos": round(float(np.median(g1)), 4),
            "Median_MRD_Neg": round(float(np.median(g0)), 4),
            "Delta_Med (Pos-Neg)": round(float(np.median(g1) - np.median(g0)), 4),
            "MW_P_value": float(pv),
        })

    for min_c in [10, 5]:
        for st in stages:
            sub = baalc_st[(baalc_st["Stage"] == st) & (baalc_st["Stage_Cells"] >= min_c)]
            for metric_col, m_lbl in [("BAALC_Mean", "Mean_LogNorm"), ("BAALC_PctPos", "Pct_BAALC_Pos_Cells")]:
                g1 = sub.loc[sub["Dual_MRD_Pos"] == 1, metric_col].dropna().values
                g0 = sub.loc[sub["Dual_MRD_Pos"] == 0, metric_col].dropna().values
                n_eval = len(g1) + len(g0)
                if len(g1) >= 3 and len(g0) >= 3:
                    _, pv = stats.mannwhitneyu(g1, g0, alternative="two-sided")
                    p_out = float(pv)
                else:
                    p_out = np.nan
                rows.append({
                    "Compartment": st,
                    "Min_Cells_Filter": f">={min_c}_cells",
                    "BAALC_Metric": m_lbl,
                    "N_MRD_Pos": len(g1),
                    "N_MRD_Neg": len(g0),
                    "Pct_Cohort_Evaluable": round(100.0 * n_eval / 52.0, 1),
                    "Median_MRD_Pos": round(float(np.median(g1)), 4) if len(g1) > 0 else np.nan,
                    "Median_MRD_Neg": round(float(np.median(g0)), 4) if len(g0) > 0 else np.nan,
                    "Delta_Med (Pos-Neg)": round(float(np.median(g1) - np.median(g0)), 4) if (len(g1) > 0 and len(g0) > 0) else np.nan,
                    "MW_P_value": p_out,
                })

    res = pd.DataFrame(rows)
    res["FDR_BH"] = bh_fdr(res["MW_P_value"].values)
    return res


def run_module_c_leave_one_out(df52):
    """Module C: Leave-one-out sensitivity removing each of the 8 Dual MRD+ patients."""
    metrics = [
        ("B_BAALC_Mean", "BAALC (All B Mean)"),
        ("ProB_Blast_Pct", "Pro-B Blast (% of B)"),
        ("Quiescent_C0_Pct", "Quiescent Cluster C0 (% of B)"),
    ]
    mrd_pos_ids = sorted(df52.loc[df52["Dual_MRD_Pos"] == 1, "Patient_ID"].tolist())
    assert len(mrd_pos_ids) == 8

    summary_rows = []
    detail_rows = []

    for col, lbl in metrics:
        g1_full = df52.loc[df52["Dual_MRD_Pos"] == 1, col].values
        g0_full = df52.loc[df52["Dual_MRD_Pos"] == 0, col].values
        u_full, p_full = stats.mannwhitneyu(g1_full, g0_full, alternative="two-sided")
        delta_full = float(np.median(g1_full) - np.median(g0_full))

        loo_ps = []
        loo_deltas = []
        for omit_id in mrd_pos_ids:
            sub_loo = df52[df52["Patient_ID"] != omit_id]
            g1 = sub_loo.loc[sub_loo["Dual_MRD_Pos"] == 1, col].values
            g0 = sub_loo.loc[sub_loo["Dual_MRD_Pos"] == 0, col].values
            u_val, p_val = stats.mannwhitneyu(g1, g0, alternative="two-sided")
            d_val = float(np.median(g1) - np.median(g0))
            r_rb = float((2.0 * u_val) / (len(g1) * len(g0)) - 1.0)
            loo_ps.append(float(p_val))
            loo_deltas.append(d_val)
            detail_rows.append({
                "Metric": lbl,
                "Omitted_MRD_Pos_Patient": omit_id,
                "Omitted_Patient_Value": round(float(df52.loc[df52["Patient_ID"] == omit_id, col].iloc[0]), 4),
                "Remaining_N": len(sub_loo),
                "Median_Pos_LOO": round(float(np.median(g1)), 4),
                "Median_Neg": round(float(np.median(g0)), 4),
                "Delta_Med_LOO": round(d_val, 4),
                "Rank_Biserial_r": round(r_rb, 4),
                "MW_P_LOO": float(p_val),
            })

        max_p_idx = int(np.argmax(loo_ps))
        most_inf_id = mrd_pos_ids[max_p_idx]
        dir_retained = all(d > 0 for d in loo_deltas)
        summary_rows.append({
            "Metric": lbl,
            "Full_N": len(df52),
            "Full_Delta_Med": round(delta_full, 4),
            "Full_MW_P": float(p_full),
            "LOO_P_Min": float(np.min(loo_ps)),
            "LOO_P_Max": float(np.max(loo_ps)),
            "LOO_P_Range": f"{np.min(loo_ps):.4f} - {np.max(loo_ps):.4f}",
            "LOO_Delta_Range": f"{np.min(loo_deltas):.4f} - {np.max(loo_deltas):.4f}",
            "Effect_Direction_Retained": "Yes (8/8)" if dir_retained else "No",
            "Most_Influential_Patient": f"{most_inf_id} (P -> {loo_ps[max_p_idx]:.4f})",
        })

    return pd.DataFrame(summary_rows), pd.DataFrame(detail_rows)


def run_module_d_conditional(df52):
    """Module D: Rank-based partial correlations and L2-penalized two-predictor logistic models."""
    y = df52["Dual_MRD_Pos"].values.astype(float)
    baalc = df52["B_BAALC_Mean"].values.astype(float)
    prob = df52["ProB_Blast_Pct"].values.astype(float)
    c0 = df52["Quiescent_C0_Pct"].values.astype(float)

    pcorr_specs = [
        ("BAALC (All B) vs Dual MRD [Unadjusted]", baalc, y, None),
        ("BAALC (All B) vs Dual MRD | Adjusted for Pro-B %", baalc, y, prob),
        ("Pro-B % vs Dual MRD [Unadjusted]", prob, y, None),
        ("Pro-B % vs Dual MRD | Adjusted for BAALC", prob, y, baalc),
        ("BAALC (All B) vs Dual MRD | Adjusted for Quiescent C0 %", baalc, y, c0),
        ("Quiescent C0 % vs Dual MRD [Unadjusted]", c0, y, None),
        ("Quiescent C0 % vs Dual MRD | Adjusted for BAALC", c0, y, baalc),
        ("Pro-B % vs Dual MRD | Adjusted for Quiescent C0 %", prob, y, c0),
        ("Quiescent C0 % vs Dual MRD | Adjusted for Pro-B %", c0, y, prob),
    ]
    rows_d1 = []
    for lbl, xv, yv, cov in pcorr_specs:
        if cov is None:
            rv, pv = stats.spearmanr(xv, yv)
            df_v = len(xv) - 2
        else:
            rv, pv, df_v = rank_partial_corr(xv, yv, cont_covs=cov)
        rows_d1.append({
            "Conditional_Test": lbl,
            "Evaluated_N": len(xv),
            "DF": df_v,
            "Rho_or_Partial_Rho": round(float(rv), 4),
            "TwoSided_P": float(pv),
        })
    df_d1 = pd.DataFrame(rows_d1)
    df_d1["FDR_BH"] = bh_fdr(df_d1["TwoSided_P"].values)

    rows_d2 = []
    for model_lbl, col_a, name_a, col_b, name_b in [
        ("Model 1: BAALC + Pro-B % (L2 lambda=1.0)", "B_BAALC_Mean", "BAALC (1-SD)", "ProB_Blast_Pct", "Pro-B % (1-SD)"),
        ("Model 2: BAALC + Quiescent C0 % (L2 lambda=1.0)", "B_BAALC_Mean", "BAALC (1-SD)", "Quiescent_C0_Pct", "Quiescent C0 % (1-SD)"),
    ]:
        X_mat = df52[[col_a, col_b]].values.astype(float)
        b0, betas = fit_ridge_logistic(X_mat, y, l2_lambda=1.0)
        for feat_name, beta_val in [(name_a, betas[0]), (name_b, betas[1])]:
            rows_d2.append({
                "Penalized_Model": model_lbl,
                "Predictor": feat_name,
                "Standardized_LogOdds_Beta": round(float(beta_val), 4),
                "Penalized_OR_per_1SD": round(float(np.exp(beta_val)), 4),
                "Intercept": round(float(b0), 4),
            })
    df_d2 = pd.DataFrame(rows_d2)
    return df_d1, df_d2


def run_module_e_technical(df52):
    """Module E1: Technical sensitivity (UMI depth, B-cell count, gene richness) & HHD/subtype checks."""
    y = df52["Dual_MRD_Pos"].values.astype(float)
    baalc = df52["B_BAALC_Mean"].values.astype(float)
    prob = df52["ProB_Blast_Pct"].values.astype(float)
    c0 = df52["Quiescent_C0_Pct"].values.astype(float)
    umi = df52["B_UMIDepth_Median"].values.astype(float)
    b_cnt = df52["B_Total_Cells"].values.astype(float)
    gr = df52["B_GeneRichness_Median"].values.astype(float)
    hhd = df52["Is_G_HHD"].values.astype(float)

    rows = []
    for f_name, f_arr in [("BAALC (All B)", baalc), ("Pro-B Blast (%)", prob), ("Quiescent C0 (%)", c0)]:
        for t_name, t_arr in [
            ("Median UMI Depth (nCount_RNA)", umi),
            ("Total B Cells Captured", b_cnt),
            ("Median Gene Richness (nFeature_RNA)", gr),
        ]:
            rv, pv = stats.spearmanr(f_arr, t_arr)
            rows.append({
                "Analysis_Category": "Technical_Covariate_Correlation",
                "Test_Description": f"{f_name} vs {t_name}",
                "Evaluated_N": len(df52),
                "Statistic_Name": "Spearman_Rho",
                "Statistic_Value": round(float(rv), 4),
                "TwoSided_P": float(pv),
                "Detail": "",
            })

    n_hhd = int((hhd == 1).sum())
    n_non_hhd = int((hhd == 0).sum())
    for f_name, f_arr in [("BAALC (All B)", baalc), ("Pro-B Blast (%)", prob), ("Quiescent C0 (%)", c0)]:
        g_h = f_arr[hhd == 1]
        g_nh = f_arr[hhd == 0]
        _, pv = stats.mannwhitneyu(g_h, g_nh, alternative="two-sided")
        rows.append({
            "Analysis_Category": "Cytogenetic_HHD_Comparison",
            "Test_Description": f"{f_name}: Confirmed HHD (n={n_hhd}) vs Non-HHD (n={n_non_hhd})",
            "Evaluated_N": len(df52),
            "Statistic_Name": "Delta_Median (HHD - NonHHD)",
            "Statistic_Value": round(float(np.median(g_h) - np.median(g_nh)), 4),
            "TwoSided_P": float(pv),
            "Detail": f"HHD med={np.median(g_h):.4f} vs Non-HHD med={np.median(g_nh):.4f}",
        })

    sub_counts = df52["Strict_Subtype"].value_counts()
    valid_subs = sub_counts[sub_counts >= 3].index.tolist()
    df_sub = df52[df52["Strict_Subtype"].isin(valid_subs)]
    for f_name, f_col in [("BAALC (All B)", "B_BAALC_Mean"), ("Pro-B Blast (%)", "ProB_Blast_Pct"), ("Quiescent C0 (%)", "Quiescent_C0_Pct")]:
        grps = [df_sub.loc[df_sub["Strict_Subtype"] == s, f_col].values for s in valid_subs]
        kw_h, kw_p = stats.kruskal(*grps)
        med_str = "; ".join([f"{s}(n={len(g)}):{np.median(g):.3f}" for s, g in zip(valid_subs, grps)])
        rows.append({
            "Analysis_Category": "Molecular_Subtype_Kruskal",
            "Test_Description": f"{f_name} across Strict_Subtype groups (n>=3)",
            "Evaluated_N": len(df_sub),
            "Statistic_Name": "Kruskal_H",
            "Statistic_Value": round(float(kw_h), 4),
            "TwoSided_P": float(kw_p),
            "Detail": med_str,
        })

    r_tech, p_tech, _ = rank_partial_corr(baalc, y, cont_covs=np.column_stack([umi, b_cnt]))
    rows.append({
        "Analysis_Category": "Depth_Adjusted_MRD_Link",
        "Test_Description": "BAALC vs Dual MRD | Adjusted for UMI Depth + B-Cell Count",
        "Evaluated_N": len(df52),
        "Statistic_Name": "Partial_Rho",
        "Statistic_Value": round(float(r_tech), 4),
        "TwoSided_P": float(p_tech),
        "Detail": "Controls for median nCount_RNA and B_Total_Cells",
    })
    r_hhd, p_hhd, _ = rank_partial_corr(baalc, y, cat_covs=hhd.reshape(-1, 1))
    rows.append({
        "Analysis_Category": "HHD_Adjusted_MRD_Link",
        "Test_Description": "BAALC vs Dual MRD | Adjusted for Confirmed HHD",
        "Evaluated_N": len(df52),
        "Statistic_Name": "Partial_Rho",
        "Statistic_Value": round(float(r_hhd), 4),
        "TwoSided_P": float(p_hhd),
        "Detail": "Controls for clinical G-banding High-Hyperdiploid status",
    })

    res = pd.DataFrame(rows)
    res["FDR_BH"] = bh_fdr(res["TwoSided_P"].values)
    return res


def run_module_e2_mrd_subsets(df52):
    """Module E2: Dual MRD+ vs MRD- comparisons across Full 52, Non-HHD, and Molecularly Tested subsets."""
    subsets = [
        ("Full_Cohort_n52", df52),
        ("Excluding_Confirmed_HHD", df52[df52["Is_G_HHD"] == 0]),
        ("Molecularly_Tested_Only (Exploratory)", df52[df52["Strict_Subtype"] != "Molecularly_Untested"]),
    ]
    metrics = [
        ("B_BAALC_Mean", "BAALC (All B Mean)"),
        ("ProB_Blast_Pct", "Pro-B Blast (% of B)"),
        ("Quiescent_C0_Pct", "Quiescent Cluster C0 (% of B)"),
    ]
    rows = []
    for sub_lbl, sdf in subsets:
        sub_dist = sdf["Strict_Subtype"].value_counts().to_dict()
        for col, m_lbl in metrics:
            g1 = sdf.loc[sdf["Dual_MRD_Pos"] == 1, col].dropna().values
            g0 = sdf.loc[sdf["Dual_MRD_Pos"] == 0, col].dropna().values
            if len(g1) >= 2 and len(g0) >= 2:
                u_val, p_val = stats.mannwhitneyu(g1, g0, alternative="two-sided")
                r_rb = float((2.0 * u_val) / (len(g1) * len(g0)) - 1.0)
                p_out = float(p_val)
            else:
                r_rb = np.nan
                p_out = np.nan
            rows.append({
                "Cohort_Subset": sub_lbl,
                "Metric": m_lbl,
                "N_MRD_Pos": len(g1),
                "N_MRD_Neg": len(g0),
                "Median_MRD_Pos": round(float(np.median(g1)), 4) if len(g1) > 0 else np.nan,
                "Median_MRD_Neg": round(float(np.median(g0)), 4) if len(g0) > 0 else np.nan,
                "Delta_Med (Pos-Neg)": round(float(np.median(g1) - np.median(g0)), 4) if (len(g1) > 0 and len(g0) > 0) else np.nan,
                "Rank_Biserial_r": round(r_rb, 4) if np.isfinite(r_rb) else np.nan,
                "MW_P_value": p_out,
                "Subtype_Counts": str(sub_dist),
            })
    res = pd.DataFrame(rows)
    res["FDR_BH"] = bh_fdr(res["MW_P_value"].values)
    return res


def plot_diagnostic_figure(df52, mod_a_df):
    """Generate 4-panel diagnostic figure: 3 pairwise scatter plots + 52-patient BAALC outlier check."""
    fig, axes = plt.subplots(1, 4, figsize=(16.8, 4.1))
    fig.subplots_adjust(wspace=0.34)

    mrd_pos = df52["Dual_MRD_Pos"] == 1
    mrd_neg = df52["Dual_MRD_Pos"] == 0

    scatter_specs = [
        (axes[0], "ProB_Blast_Pct", "B_BAALC_Mean", "Pro-B Blast (% of B)", "BAALC Mean Expression (All B)", 0),
        (axes[1], "Quiescent_C0_Pct", "B_BAALC_Mean", "Quiescent Cluster C0 (% of B)", "BAALC Mean Expression (All B)", 1),
        (axes[2], "ProB_Blast_Pct", "Quiescent_C0_Pct", "Pro-B Blast (% of B)", "Quiescent Cluster C0 (% of B)", 2),
    ]

    for ax, xcol, ycol, xlbl, ylbl, row_idx in scatter_specs:
        ax.scatter(df52.loc[mrd_neg, xcol], df52.loc[mrd_neg, ycol], color=PALETTE["navy"], s=28, alpha=0.82, edgecolors="white", linewidths=0.45, label="Dual MRD- (n=44)")
        ax.scatter(df52.loc[mrd_pos, xcol], df52.loc[mrd_pos, ycol], color=PALETTE["terracotta"], s=38, alpha=0.92, edgecolors="white", linewidths=0.5, label="Dual MRD+ (n=8)")
        rho_v = mod_a_df.loc[row_idx, "Spearman_Rho"]
        p_v = mod_a_df.loc[row_idx, "TwoSided_P"]
        p_str = f"P = {p_v:.2e}" if p_v < 0.001 else f"P = {p_v:.4f}"
        ax.text(
            0.05, 0.95,
            f"ρ = {rho_v:+.3f}\n{p_str}",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.3, fontweight="bold", color=PALETTE["dark_text"],
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.6),
        )
        ax.set_xlabel(xlbl, fontsize=9.0, fontweight="bold", color=PALETTE["dark_text"])
        ax.set_ylabel(ylbl, fontsize=9.0, fontweight="bold", color=PALETTE["dark_text"])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(labelsize=8.3)
        if row_idx == 0:
            ax.legend(frameon=False, fontsize=7.8, loc="lower right")

    ax4 = axes[3]
    g1 = df52.loc[mrd_pos, "B_BAALC_Mean"].values
    g0 = df52.loc[mrd_neg, "B_BAALC_Mean"].values
    _, p_baalc = stats.mannwhitneyu(g1, g0, alternative="two-sided")

    bp = ax4.boxplot(
        [g1, g0], positions=[0, 1], widths=0.30, patch_artist=True,
        showfliers=False, medianprops=dict(color="#0F172A", linewidth=1.4),
    )
    for patch, col in zip(bp["boxes"], [PALETTE["terracotta"], PALETTE["navy"]]):
        patch.set_facecolor(col)
        patch.set_alpha(0.36)
        patch.set_edgecolor(col)

    rng = np.random.default_rng(52)
    x_pos_j = rng.normal(0, 0.045, len(g1))
    x_neg_j = rng.normal(1, 0.045, len(g0))
    ax4.scatter(x_pos_j, g1, color=PALETTE["terracotta"], s=24, alpha=0.90, zorder=3)
    ax4.scatter(x_neg_j, g0, color=PALETTE["navy"], s=18, alpha=0.80, zorder=3)

    pos_df = df52[mrd_pos].copy()
    pos_df["_xj"] = x_pos_j
    for _, r in pos_df.nlargest(2, "B_BAALC_Mean").iterrows():
        ax4.text(r["_xj"] + 0.07, r["B_BAALC_Mean"], r["Patient_ID"], fontsize=7.0, color=PALETTE["dark_text"], va="center")

    ymax4 = float(df52["B_BAALC_Mean"].max())
    ax4.set_ylim(-0.04 * ymax4, ymax4 * 1.24)
    ax4.set_xlim(-0.55, 1.55)
    ax4.set_xticks([0, 1])
    ax4.set_xticklabels(["Dual MRD+\n(n=8)", "Dual MRD-\n(n=44)"], fontsize=8.5, fontweight="bold", color=PALETTE["dark_text"])
    ax4.set_ylabel("BAALC Mean Expression (All B)", fontsize=9.0, fontweight="bold", color=PALETTE["dark_text"])
    ax4.text(
        0.5, 0.95,
        f"P = {p_baalc:.4f}\n({np.median(g1):.4f} vs {np.median(g0):.4f})",
        transform=ax4.transAxes, ha="center", va="top", fontsize=8.1, fontweight="bold", color=PALETTE["dark_text"],
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.6),
    )
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    ax4.tick_params(labelsize=8.3)

    fig.suptitle("Diagnostic Audit: Coupling Among BAALC, Pro-B%, and Quiescent C0% Across 52 B-ALL Patients", fontsize=10.6, fontweight="bold", color=PALETTE["dark_text"], y=1.02)
    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG, format="png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    df52, baalc_st = load_cohort_52()

    res_a = run_module_a_cross_feature(df52)
    res_b = run_module_b_stage_baalc(df52, baalc_st)
    res_c_sum, res_c_det = run_module_c_leave_one_out(df52)
    res_d1, res_d2 = run_module_d_conditional(df52)
    res_e1 = run_module_e_technical(df52)
    res_e2 = run_module_e2_mrd_subsets(df52)

    plot_diagnostic_figure(df52, res_a)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_styled_sheet(wb, "A_Cross_Feature_Corr", "Module A: Pairwise Spearman Correlations Among BAALC, Pro-B%, and Quiescent C0% (n = 52)", res_a)
    write_styled_sheet(wb, "B_Stage_Specific_BAALC", "Module B: Overall and Developmental-Stage-Specific BAALC Expression vs. Day 46 Dual MRD (n = 52)", res_b)
    write_styled_sheet(wb, "C1_Leave_One_Out_Summary", "Module C1: Leave-One-Out Sensitivity Removing Each Dual MRD+ Patient (n = 8 MRD+ vs 44 MRD-)", res_c_sum)
    write_styled_sheet(wb, "C2_Leave_One_Out_Detail", "Module C2: Per-Patient Leave-One-Out Iteration Details Across BAALC, Pro-B%, and C0%", res_c_det)
    write_styled_sheet(wb, "D1_Conditional_PartialCorr", "Module D1: Exploratory Rank-Based Partial Correlations Decomposing BAALC, Pro-B%, and C0% vs. Dual MRD", res_d1)
    write_styled_sheet(wb, "D2_Penalized_TwoVar_Logit", "Module D2: Exploratory L2-Penalized Two-Predictor Logistic Regression (Standardized Predictors, lambda = 1.0)", res_d2)
    write_styled_sheet(wb, "E1_Technical_Subtype_Sens", "Module E1: Technical Covariate (UMI Depth, Cell Count, Gene Richness) & HHD/Subtype Sensitivity", res_e1)
    write_styled_sheet(wb, "E2_MRD_Subset_Sens", "Module E2: Dual MRD+ vs MRD- Comparisons Across Full 52, Non-HHD, and Molecularly Tested Subsets", res_e2)
    wb.save(OUT_XLSX)

    print(f"Saved 8-Sheet Robustness Workbook -> {OUT_XLSX}")
    print(f"Saved 4-Panel Diagnostic Figure -> {OUT_PDF}\n")

    print("=== MODULE A: CROSS-FEATURE SPEARMAN CORRELATIONS (n=52) ===")
    print(res_a.to_string(index=False))

    print("\n=== MODULE B: STAGE-SPECIFIC BAALC EXPRESSION (>=10 CELLS PRIMARY) ===")
    print(res_b[res_b["Min_Cells_Filter"].isin(["All", ">=10_cells"])].to_string(index=False))

    print("\n=== MODULE C1: LEAVE-ONE-OUT SENSITIVITY SUMMARY (8 DUAL MRD+ PATIENTS) ===")
    print(res_c_sum[["Metric", "Full_Delta_Med", "Full_MW_P", "LOO_P_Range", "LOO_Delta_Range", "Effect_Direction_Retained", "Most_Influential_Patient"]].to_string(index=False))

    print("\n=== MODULE D1: EXPLORATORY CONDITIONAL RANK PARTIAL CORRELATIONS ===")
    print(res_d1.to_string(index=False))

    print("\n=== MODULE D2: EXPLORATORY L2-PENALIZED TWO-PREDICTOR LOGISTIC REGRESSION ===")
    print(res_d2.to_string(index=False))

    print("\n=== MODULE E1: TECHNICAL & CYTOGENETIC SENSITIVITY ===")
    print(res_e1[["Analysis_Category", "Test_Description", "Evaluated_N", "Statistic_Name", "Statistic_Value", "TwoSided_P", "FDR_BH"]].to_string(index=False))

    print("\n=== MODULE E2: MRD ASSOCIATION ACROSS HHD-EXCLUDED & MOLECULARLY TESTED SUBSETS ===")
    print(res_e2[["Cohort_Subset", "Metric", "N_MRD_Pos", "N_MRD_Neg", "Median_MRD_Pos", "Median_MRD_Neg", "Delta_Med (Pos-Neg)", "Rank_Biserial_r", "MW_P_value", "FDR_BH"]].to_string(index=False))


if __name__ == "__main__":
    main()
