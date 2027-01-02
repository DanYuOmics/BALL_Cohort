#!/usr/bin/env python3
"""
code_nc183_fig3_final_complete.py
Direct, zero-intermediate-file generator for upgraded Main Figure 3 (3a-3f)
and SourceData_Fig3_Complete.xlsx (6 plot sheets + 4 subclone metrics vs outcome sheets).

Updates in this revision:
  - Preserves 3a-3d styling and exact dual-track accounting (22 neg / 65 pos; 64 arch-evaluable + 1 unavailable).
  - Aligns 3e and 3f strictly to the dual-track Config_4Class (eliminating the DDN24002785 / P=0.0222 mismatch).
  - Replaces 3e stacked bar with a 2-column alluvial/Sankey transition diagram (n=86; 1 unavailable noted).
  - Applies muted, colorblind-safe Nature Communications palette to 3e and 3f.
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
from matplotlib.path import Path
from matplotlib.patches import PathPatch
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
OUT_FIG_DIR = os.path.join(FINAL_ROOT, "main_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_FIG_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
SUB_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_subclone_summary.tsv")
MUT_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_mutations_output.tsv")
CLEAN_MUT_TSV = os.path.join(BASE_DIR, "panel_somatic_variants_clean.tsv")
PILOT_SUM = os.path.join(BASE_DIR, "tpm", "low_vaf_ablation_pilot", "pilot_full_vs_ablated_summary.tsv")

OUT_PDF = os.path.join(OUT_FIG_DIR, "Figure3_Clonal_Architecture_Main.pdf")
OUT_PNG = os.path.join(OUT_FIG_DIR, "Figure3_Clonal_Architecture_Main.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Fig3_Complete.xlsx")

# 3a-3d preserved palette
PALETTE = {
    "neg": "#94A3B8",
    "clonal": "#3C5488",
    "single": "#4DBBD5",
    "multi": "#E64B35",
    "unavail": "#CBD5E1",
    "unclass": "#64748B",
    "untested": "#CBD5E1",
    "dark_text": "#0F172A",
}

# Muted, colorblind-safe Nature Communications palette for 3e & 3f
NC_SOFT = {
    "neg": "#94A3B8",       # muted slate
    "depleted": "#F39B7F",  # soft coral-salmon (Okabe-Ito / NPG-safe)
    "clonal": "#3C5488",    # deep slate navy
    "single": "#8491B4",    # desaturated steel blue
    "multi": "#C86D51",     # muted terracotta (distinct from #3C5488 & #94A3B8)
    "mrd_full": "#8491B4",
    "mrd_abl": "#F3B664",   # Okabe-Ito amber (colorblind-safe vs navy)
    "dark_text": "#0F172A",
}

CFG_4_ORDER = [
    "Panel SNV/InDel-negative",
    "Clonal-only",
    "Single-subclone",
    "Multi-subclone",
]
CFG_POS_ORDER = ["Clonal-only", "Single-subclone", "Multi-subclone"]
CFG_4_COLORS = [PALETTE["neg"], PALETTE["clonal"], PALETTE["single"], PALETTE["multi"]]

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


def require_file(path: str, label: str) -> str:
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Required source file missing for {label}: {path}")
    return path


def format_pval(pv: float) -> str:
    if not np.isfinite(pv):
        return "P = N/A"
    if pv < 0.001:
        return f"P = {pv:.2e}"
    return f"P = {pv:.4f}"


def parse_mrd(series: pd.Series) -> pd.Series:
    s = series.astype("string").str.strip()
    out = pd.Series(np.nan, index=s.index, dtype=float)
    out.loc[s.str.startswith("Positive", na=False)] = 1.0
    out.loc[s.str.startswith("Negative", na=False)] = 0.0
    return out


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full(len(p), np.nan, dtype=float)
    valid = np.isfinite(p)
    pv = p[valid]
    m = len(pv)
    if m == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    qv = np.empty(m, dtype=float)
    qv[order] = ranked
    q[valid] = qv
    return q


def exact_mc_rxc_ffh(table_rxc, n_sim: int = 50000, seed: int = 42) -> tuple[float, float]:
    tab = np.asarray(table_rxc, dtype=int)
    if tab.ndim != 2:
        raise ValueError(f"Expected 2D contingency table, got shape {tab.shape}")
    total_in = int(tab.sum())
    if total_in == 0:
        return np.nan, np.nan

    row_mask = tab.sum(axis=1) > 0
    tab = tab[row_mask, :]
    col_mask = tab.sum(axis=0) > 0
    tab = tab[:, col_mask]

    if int(tab.sum()) != total_in:
        raise RuntimeError("Marginal sum changed during zero-row/column filtering.")
    if tab.shape[0] < 2 or tab.shape[1] < 2:
        return np.nan, np.nan

    n_tot = int(tab.sum())
    chi2_obs, _, _, _ = stats.chi2_contingency(tab, correction=False)
    k_min = min(tab.shape[0] - 1, tab.shape[1] - 1)
    cramers_v = float(np.sqrt(chi2_obs / (n_tot * k_min))) if k_min > 0 else np.nan
    if tab.shape == (2, 2):
        _, pv = stats.fisher_exact(tab, alternative="two-sided")
        return float(pv), cramers_v

    row_sums = tab.sum(axis=1)
    col_sums = tab.sum(axis=0)
    n_rows, n_cols = tab.shape
    log_fact = np.zeros(n_tot + 1, dtype=float)
    log_fact[1:] = np.cumsum(np.log(np.arange(1, n_tot + 1)))
    obs_kernel = -np.sum(log_fact[tab])
    col_pool = np.repeat(np.arange(n_cols, dtype=np.int16), col_sums)
    col_idx = np.arange(n_cols, dtype=np.int16)[None, None, :]
    row_bounds = np.concatenate([[0], np.cumsum(row_sums)])

    rng = np.random.default_rng(seed)
    chunk_size = 5000
    extreme_cnt = 0
    done = 0
    while done < n_sim:
        b = min(chunk_size, n_sim - done)
        perms = rng.permuted(np.broadcast_to(col_pool, (b, n_tot)), axis=1)
        sim_kernel = np.zeros(b, dtype=float)
        for r_i in range(n_rows):
            sl = perms[:, row_bounds[r_i]:row_bounds[r_i + 1]]
            counts_r = (sl[:, :, None] == col_idx).sum(axis=1)
            sim_kernel -= np.sum(log_fact[counts_r], axis=1)
        extreme_cnt += int(np.sum(sim_kernel <= obs_kernel + 1e-12))
        done += b
    return float((extreme_cnt + 1) / (n_sim + 1)), cramers_v


def cox_hr_ci_p(time_arr, event_arr, x_arr, max_iter: int = 25):
    m = np.isfinite(time_arr) & np.isfinite(event_arr) & np.isfinite(x_arr) & (time_arr > 0)
    t = np.asarray(time_arr[m], float)
    e = np.asarray(event_arr[m], float)
    x = np.asarray(x_arr[m], float)
    if len(t) < 10 or e.sum() < 2 or np.std(x) == 0:
        return np.nan, np.nan, np.nan, np.nan
    order = np.argsort(-t)
    t, e, x = t[order], e[order], x[order]
    beta = 0.0
    hess = 0.0
    for _ in range(max_iter):
        r = np.exp(np.clip(beta * x, -20.0, 20.0))
        csum_r = np.cumsum(r)
        csum_xr = np.cumsum(x * r)
        csum_xxr = np.cumsum((x ** 2) * r)
        grad = hess = 0.0
        for tau in np.unique(t[e == 1.0]):
            idx = np.where(t == tau)[0]
            dk = float(e[idx].sum())
            last = idx[-1]
            s0, s1, s2 = csum_r[last], csum_xr[last], csum_xxr[last]
            grad += float(x[idx].sum()) - dk * (s1 / s0)
            hess += dk * (s2 / s0 - (s1 / s0) ** 2)
        if hess <= 1e-12:
            return np.nan, np.nan, np.nan, np.nan
        step = grad / hess
        beta += step
        if abs(step) < 1e-8:
            break
    se = float(np.sqrt(1.0 / hess))
    p_wald = float(2.0 * stats.norm.sf(abs(beta / se)))
    return float(np.exp(beta)), float(np.exp(beta - 1.96 * se)), float(np.exp(beta + 1.96 * se)), p_wald


def write_sheet(wb, sheet_name: str, title_text: str, df_in: pd.DataFrame) -> None:
    sname = sheet_name[:31]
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


def load_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    clin = pd.read_excel(require_file(CLIN_XLSX, "clinical metadata"), sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    clin["WBC_Num"] = pd.to_numeric(clin["WBC"], errors="coerce")
    clin["Age_Months_Num"] = pd.to_numeric(clin["Age_at_Diagnosis_Months"], errors="coerce")

    raw_sub = clin["WHO_ICC_Molecular_Subtype"].fillna("Untested").astype(str).str.strip().replace({"": "Untested", "nan": "Untested", "None": "Untested"})
    clin["Molecular_Subtype_Clean"] = raw_sub
    raw_gp = clin["Clinical_G_Banding_Ploidy_Status"].fillna("Untested").astype(str).str.strip()
    gp_clean = []
    for val in raw_gp:
        vl = val.lower()
        if "high-hyperdiploid" in vl or "51-67" in vl:
            gp_clean.append("High-Hyperdiploid")
        elif any(k in vl for k in ["untested", "failed", "no metaphase", "not done", "unknown", "nan", "none"]) or val == "":
            gp_clean.append("Untested_Failed")
        else:
            gp_clean.append("Non_HHD")
    clin["GBanding_Track"] = gp_clean
    clin["Strict_Subtype"] = [
        "Untested" if ms == "Untested" else ("Defined Subtype" if (ms != "Unclassified" or gb == "High-Hyperdiploid") else "Unclassified (Tested)")
        for ms, gb in zip(clin["Molecular_Subtype_Clean"], clin["GBanding_Track"])
    ]
    bio_exact, who_grp = [], []
    for ms, gb in zip(clin["Molecular_Subtype_Clean"], clin["GBanding_Track"]):
        ms_u = ms.upper()
        if gb == "High-Hyperdiploid" or "HYPERDIPLOID" in ms_u:
            bio_exact.append("High hyperdiploidy")
            who_grp.append("High hyperdiploidy")
        elif ms == "Untested":
            bio_exact.append("B-ALL, NFC (Untested)")
            who_grp.append("B-ALL, NFC (Untested)")
        elif "ETV6" in ms_u and "RUNX1" in ms_u:
            bio_exact.append(ms)
            who_grp.append("ETV6::RUNX1 fusion")
        elif any(k in ms_u for k in ["TCF3", "KMT2A", "BCR::ABL1", "BCR-ABL1", "IAMP21", "HYPODIPLOID"]):
            bio_exact.append(ms)
            who_grp.append("TCF3::PBX1 / KMT2A / BCR::ABL1")
        elif any(k in ms_u for k in ["ZNF384", "MEF2D", "DUX4", "PAX5", "NUTM1", "MYC"]):
            bio_exact.append(ms)
            who_grp.append("Other defined genetic abnormalities")
        elif ms in ["Unclassified", "B-ALL, NOS", "NOS"]:
            bio_exact.append("B-ALL, NOS")
            who_grp.append("B-ALL, NOS")
        else:
            bio_exact.append(ms)
            who_grp.append("Other defined genetic abnormalities")
    clin["Bio_Subtype_Exact"] = bio_exact
    clin["WHO_HAEM5_Group"] = who_grp

    sub_df = pd.read_csv(require_file(SUB_TSV, "PyClone subclone summary"), sep="\t")
    sub_df["Sample_ID"] = sub_df["Sample_ID"].astype(str).str.strip()
    if not sub_df["Sample_ID"].is_unique:
        raise ValueError("Duplicate Sample_ID found in PyClone subclone summary.")

    mut_df = pd.read_csv(require_file(MUT_TSV, "PyClone mutation output"), sep="\t")
    mut_df["sample_id"] = mut_df["sample_id"].astype(str).str.strip()
    mut_df["gene"] = mut_df["gene"].astype(str).str.strip()
    mut_df["VAF_Clean"] = pd.to_numeric(mut_df["vaf"], errors="raise")
    mut_df["CCF_Clean"] = pd.to_numeric(mut_df["Cluster_Mean_CCF"], errors="raise")
    mut_df["CCF_Shift"] = mut_df["CCF_Clean"] - mut_df["VAF_Clean"]
    mut_df["Clonal_Status_Clean"] = np.where(mut_df["CCF_Clean"] >= 0.85, "Clonal (CCF >= 0.85)", "Subclonal (CCF < 0.85)")

    cdf = pd.read_csv(require_file(CLEAN_MUT_TSV, "clean somatic variants"), sep="\t", low_memory=False)
    if cdf.empty or "Patient_ID" not in cdf.columns:
        raise ValueError(f"Clean mutation table invalid or missing Patient_ID: {CLEAN_MUT_TSV}")
    cdf["Patient_ID"] = cdf["Patient_ID"].astype(str).str.strip()
    clean_mut_counts = cdf.groupby("Patient_ID").size().to_dict()

    records = []
    for _, srow in sub_df.iterrows():
        sid = srow["Sample_ID"]
        m_sub = mut_df[mut_df["sample_id"] == sid].copy()
        n_mut_pyc = len(m_sub)
        n_mut_clean = int(clean_mut_counts.get(sid, 0))

        if n_mut_pyc == 0:
            if n_mut_clean > 0:
                records.append({
                    "Sample_ID": sid,
                    "Panel_SNV_Status": "Panel SNV/InDel-positive",
                    "Clonal_Arch_Status": "Architecture unavailable",
                    "Config_4Class": "Architecture unavailable",
                    "Total_SNVs_PyClone": 0,
                    "Total_SNVs_Clean": n_mut_clean,
                    "Subclonal_Mutation_Count": np.nan,
                    "Total_Clusters": 0,
                    "Subclone_Count": np.nan,
                    "Shannon_Mut_Weighted_H": np.nan,
                    "Effective_Mutation_Clusters": np.nan,
                    "Dominant_Clone_CCF": np.nan,
                    "Max_Subclonal_CCF": np.nan,
                    "Mean_Subclonal_CCF": np.nan,
                    "Subclonal_to_Dominant_CCF_Ratio": np.nan,
                    "Any_Subclone": np.nan,
                })
            else:
                records.append({
                    "Sample_ID": sid,
                    "Panel_SNV_Status": "Panel SNV/InDel-negative",
                    "Clonal_Arch_Status": "No qualifying SNV/InDel",
                    "Config_4Class": "Panel SNV/InDel-negative",
                    "Total_SNVs_PyClone": 0,
                    "Total_SNVs_Clean": 0,
                    "Subclonal_Mutation_Count": 0,
                    "Total_Clusters": 0,
                    "Subclone_Count": 0,
                    "Shannon_Mut_Weighted_H": np.nan,
                    "Effective_Mutation_Clusters": np.nan,
                    "Dominant_Clone_CCF": np.nan,
                    "Max_Subclonal_CCF": np.nan,
                    "Mean_Subclonal_CCF": np.nan,
                    "Subclonal_to_Dominant_CCF_Ratio": np.nan,
                    "Any_Subclone": 0.0,
                })
        else:
            ccfs = m_sub["CCF_Clean"].values
            cl_df = m_sub.groupby("cluster_id", as_index=False).agg(
                Cluster_CCF=("CCF_Clean", "first"),
                Mut_In_Cluster=("gene", "count"),
            )
            tot_cl = int(len(cl_df))
            sub_cl = int((cl_df["Cluster_CCF"] < 0.85).sum())
            sub_mut_cnt = int((ccfs < 0.85).sum())
            p_vec = cl_df["Mut_In_Cluster"].values / float(n_mut_pyc)
            shannon_h = float(-np.sum(p_vec * np.log(p_vec))) if tot_cl > 1 else 0.0
            n_eff = float(np.exp(shannon_h))
            cfg = "Clonal-only" if sub_cl == 0 else ("Single-subclone" if sub_cl == 1 else "Multi-subclone")
            dom_ccf = float(np.max(ccfs))
            subc_ccfs = ccfs[ccfs < 0.85]
            max_sub = float(np.max(subc_ccfs)) if len(subc_ccfs) > 0 else np.nan
            mean_sub = float(np.mean(subc_ccfs)) if len(subc_ccfs) > 0 else np.nan
            sub_dom = float(max_sub / dom_ccf) if (len(subc_ccfs) > 0 and dom_ccf > 0) else np.nan
            records.append({
                "Sample_ID": sid,
                "Panel_SNV_Status": "Panel SNV/InDel-positive",
                "Clonal_Arch_Status": "Evaluable",
                "Config_4Class": cfg,
                "Total_SNVs_PyClone": n_mut_pyc,
                "Total_SNVs_Clean": max(n_mut_clean, n_mut_pyc),
                "Subclonal_Mutation_Count": sub_mut_cnt,
                "Total_Clusters": tot_cl,
                "Subclone_Count": sub_cl,
                "Shannon_Mut_Weighted_H": shannon_h,
                "Effective_Mutation_Clusters": n_eff,
                "Dominant_Clone_CCF": dom_ccf,
                "Max_Subclonal_CCF": max_sub,
                "Mean_Subclonal_CCF": mean_sub,
                "Subclonal_to_Dominant_CCF_Ratio": sub_dom,
                "Any_Subclone": 1.0 if sub_cl >= 1 else 0.0,
            })

    df = sub_df[["Sample_ID"]].merge(pd.DataFrame(records), on="Sample_ID", how="inner").merge(clin, left_on="Sample_ID", right_on="Patient_ID", how="inner")
    if len(df) != len(sub_df):
        raise RuntimeError(f"Cohort merge size mismatch: {len(df)} vs {len(sub_df)}")

    df["MRD_Flow_Pos"] = parse_mrd(df["MRD_Flow"])
    df["MRD_VDJ_Pos"] = parse_mrd(df["MRD_VDJ"])
    df["Dual_MRD_Pos"] = np.where(
        (df["MRD_Flow_Pos"] == 1.0) | (df["MRD_VDJ_Pos"] == 1.0), 1.0,
        np.where((df["MRD_Flow_Pos"] == 0.0) & (df["MRD_VDJ_Pos"] == 0.0), 0.0, np.nan),
    )

    evs = pd.to_numeric(df["Event"], errors="coerce")
    rel_s = df["Relapse_Status"].astype("string").str.strip()
    vit_s = df["Vital_Status"].astype("string").str.strip() if "Vital_Status" in df.columns else pd.Series(pd.NA, index=df.index, dtype="string")
    out_cats = []
    for ev_v, r_v, v_v in zip(evs, rel_s, vit_s):
        if pd.isna(ev_v):
            out_cats.append("Missing_Outcome")
        elif float(ev_v) == 0.0:
            out_cats.append("Event_Free")
        elif pd.notna(r_v) and str(r_v) == "Relapsed":
            out_cats.append("True_Relapse")
        elif pd.notna(v_v) and str(v_v) in ["Dead", "Deceased", "Died"]:
            out_cats.append("NonRelapse_Mortality")
        else:
            out_cats.append("Unverified_Event")

    df["Outcome_Category"] = out_cats
    df["True_Relapse_Binary"] = np.where(df["Outcome_Category"] == "True_Relapse", 1.0, np.where(df["Outcome_Category"] == "Event_Free", 0.0, np.nan))
    df["EFS_Event"] = evs
    df["EFS_Month_Num"] = pd.to_numeric(df["EFS_Month"], errors="coerce")
    df["Blina_Yes"] = np.where(df["Blina_Used"].isna(), np.nan, (df["Blina_Used"].astype(str).str.strip() == "Yes").astype(float))
    df["HSCT_Yes"] = np.where(df["HSCT"].isna(), np.nan, (df["HSCT"].astype(str).str.strip() == "Yes").astype(float))
    df["Chemo_Only"] = np.where(df["Blina_Yes"].isna() | df["HSCT_Yes"].isna(), np.nan, ((df["Blina_Yes"] == 0.0) & (df["HSCT_Yes"] == 0.0)).astype(float))
    return df, mut_df


def evaluate_metrics_binary(df: pd.DataFrame, mask: pd.Series, y_col: str, label_pos: str, label_neg: str) -> pd.DataFrame:
    metrics = [
        "Total_SNVs_PyClone", "Total_SNVs_Clean", "Subclonal_Mutation_Count",
        "Total_Clusters", "Subclone_Count", "Shannon_Mut_Weighted_H",
        "Effective_Mutation_Clusters", "Dominant_Clone_CCF", "Max_Subclonal_CCF",
        "Mean_Subclonal_CCF", "Subclonal_to_Dominant_CCF_Ratio",
    ]
    sub = df.loc[mask].copy()
    y = sub[y_col].values
    rows = []
    for m in metrics:
        g1 = sub.loc[y == 1.0, m].dropna().values
        g0 = sub.loc[y == 0.0, m].dropna().values
        u_stat, pv = stats.mannwhitneyu(g1, g0, alternative="two-sided") if (len(g1) >= 2 and len(g0) >= 2) else (np.nan, np.nan)
        rows.append({
            "Metric": m, "Type": "Continuous", "Evaluable_N": len(g1) + len(g0),
            f"{label_pos}_N": len(g1), f"{label_pos}_Median": float(np.median(g1)) if len(g1) else np.nan,
            f"{label_neg}_N": len(g0), f"{label_neg}_Median": float(np.median(g0)) if len(g0) else np.nan,
            "Test": "Mann-Whitney U (2-sided)", "Statistic": u_stat, "P_Value": pv,
        })

    sub4 = sub[sub["Config_4Class"].isin(CFG_4_ORDER)].copy()
    ct = np.array([
        [int(((sub4["Config_4Class"] == c) & (sub4[y_col] == 1.0)).sum()) for c in CFG_4_ORDER],
        [int(((sub4["Config_4Class"] == c) & (sub4[y_col] == 0.0)).sum()) for c in CFG_4_ORDER],
    ])
    pv_ffh, cv = exact_mc_rxc_ffh(ct, n_sim=50000, seed=42)
    rows.append({
        "Metric": "Config_4Class (evaluable 4 groups)", "Type": "Categorical", "Evaluable_N": int(ct.sum()),
        f"{label_pos}_N": int(ct[0].sum()), f"{label_pos}_Median": np.nan,
        f"{label_neg}_N": int(ct[1].sum()), f"{label_neg}_Median": np.nan,
        "Test": "Exact 2x4 FFH", "Statistic": cv, "P_Value": pv_ffh,
    })

    sub_any = sub.dropna(subset=["Any_Subclone"]).copy()
    ct2 = np.array([
        [int(((sub_any["Any_Subclone"] == 1.0) & (sub_any[y_col] == 1.0)).sum()), int(((sub_any["Any_Subclone"] == 0.0) & (sub_any[y_col] == 1.0)).sum())],
        [int(((sub_any["Any_Subclone"] == 1.0) & (sub_any[y_col] == 0.0)).sum()), int(((sub_any["Any_Subclone"] == 0.0) & (sub_any[y_col] == 0.0)).sum())],
    ])
    or2, pv2 = stats.fisher_exact(ct2, alternative="two-sided")
    rows.append({
        "Metric": "Any_Subclone (>=1 vs 0, arch-evaluable)", "Type": "Binary", "Evaluable_N": int(ct2.sum()),
        f"{label_pos}_N": int(ct2[0].sum()), f"{label_pos}_Median": np.nan,
        f"{label_neg}_N": int(ct2[1].sum()), f"{label_neg}_Median": np.nan,
        "Test": "Fisher Exact (2-sided)", "Statistic": float(or2), "P_Value": float(pv2),
    })

    out = pd.DataFrame(rows)
    out["BH_FDR"] = bh_fdr(out["P_Value"].values)
    return out.sort_values("P_Value", na_position="last").reset_index(drop=True)


def evaluate_metrics_chemo_efs(df: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "Total_SNVs_PyClone", "Total_SNVs_Clean", "Subclonal_Mutation_Count",
        "Total_Clusters", "Subclone_Count", "Shannon_Mut_Weighted_H",
        "Effective_Mutation_Clusters", "Dominant_Clone_CCF", "Max_Subclonal_CCF",
        "Mean_Subclonal_CCF", "Subclonal_to_Dominant_CCF_Ratio", "Any_Subclone",
    ]
    sub = df[(df["Chemo_Only"] == 1.0) & df["EFS_Event"].notna() & df["EFS_Month_Num"].notna()].copy()
    t = sub["EFS_Month_Num"].values
    e = sub["EFS_Event"].values
    rows = []
    for m in metrics:
        x = pd.to_numeric(sub[m], errors="coerce").values
        hr, lo, hi, pv = cox_hr_ci_p(t, e, x)
        vm = np.isfinite(t) & np.isfinite(e) & np.isfinite(x) & (t > 0)
        rows.append({
            "Metric": m, "ChemoOnly_N": int(np.sum(vm)), "EFS_Events": int(np.sum(e[vm])),
            "Cox_HR": hr, "CI_95_Low": lo, "CI_95_High": hi, "Wald_P": pv,
        })
    out = pd.DataFrame(rows)
    out["BH_FDR"] = bh_fdr(out["Wald_P"].values)
    return out.sort_values("Wald_P", na_position="last").reset_index(drop=True)


def draw_alluvial_ribbon(ax, x0, x1, y0_bot, y0_top, y1_bot, y1_top, color, alpha=0.45):
    dx = (x1 - x0) * 0.48
    verts = [
        (x0, y0_bot),
        (x0 + dx, y0_bot),
        (x1 - dx, y1_bot),
        (x1, y1_bot),
        (x1, y1_top),
        (x1 - dx, y1_top),
        (x0 + dx, y0_top),
        (x0, y0_top),
        (x0, y0_bot),
    ]
    codes = [
        Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.LINETO,
        Path.LINETO, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CLOSEPOLY,
    ]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, zorder=2))


def main() -> None:
    df, mut_df = load_data()
    n_tot = len(df)
    n_det_neg = int((df["Panel_SNV_Status"] == "Panel SNV/InDel-negative").sum())
    n_det_pos = int((df["Panel_SNV_Status"] == "Panel SNV/InDel-positive").sum())
    n_unavail = int((df["Config_4Class"] == "Architecture unavailable").sum())
    df4 = df[df["Config_4Class"].isin(CFG_4_ORDER)].copy()
    df_pos_eval = df[df["Config_4Class"].isin(CFG_POS_ORDER)].copy()

    abl_df = pd.read_csv(require_file(PILOT_SUM, "low-VAF ablation summary"), sep="\t")
    abl_df["Full_Sample_ID"] = abl_df["Full_Sample_ID"].astype(str).str.strip()
    if not abl_df["Full_Sample_ID"].is_unique or set(abl_df["Full_Sample_ID"]) != set(df["Sample_ID"]):
        raise ValueError("Patient ID mismatch or duplicates in ablation summary.")

    abl_m = abl_df.merge(
        df[["Sample_ID", "Panel_SNV_Status", "Clonal_Arch_Status", "Config_4Class", "Dual_MRD_Pos"]],
        left_on="Full_Sample_ID", right_on="Sample_ID", how="inner",
    )

    # Strictly align baseline classification to dual-track Config_4Class (excludes Architecture unavailable from 3e/3f)
    abl_eval = abl_m[abl_m["Config_4Class"].isin(CFG_4_ORDER)].copy()
    map_abl_target = {
        "SNV_Neg": "No retained variants",
        "No_Retained_Variants": "No retained variants",
        "Clonal_Only": "Clonal-only",
        "Single_Subclone": "Single-subclone",
        "Multi_Subclone": "Multi-subclone",
    }
    abl_eval["Full_Align_4"] = abl_eval["Config_4Class"]
    abl_eval["Abl_Align_4"] = abl_eval["Abl_Config_4Class"].map(map_abl_target).fillna(abl_eval["Abl_Config_4Class"])

    fig = plt.figure(figsize=(13.8, 15.6))
    gs = gridspec.GridSpec(3, 2, height_ratios=[0.98, 0.96, 1.04], width_ratios=[1.05, 0.95], hspace=0.54, wspace=0.38)

    # ---- 3a-3d preserved ----
    gs_3a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[0.92, 1.08], wspace=0.48)
    ax_3a1 = fig.add_subplot(gs_3a[0])
    ax_3a2 = fig.add_subplot(gs_3a[1])

    order_3a = CFG_4_ORDER + (["Architecture unavailable"] if n_unavail > 0 else [])
    colors_3a = CFG_4_COLORS + ([PALETTE["unavail"]] if n_unavail > 0 else [])
    lbls_3a = [
        "Panel SNV/InDel-\nnegative", "Clonal-only\n(0 subclones)", "Single-subclone\n(1 subclone)", "Multi-subclone\n(≥2 subclones)",
    ] + (["Pos / Arch.\nunavailable"] if n_unavail > 0 else [])
    cnts_3a = [int((df["Config_4Class"] == c).sum()) for c in order_3a]
    pcts_3a = [100.0 * cnt / n_tot for cnt in cnts_3a]
    y_pos = np.arange(len(order_3a))[::-1]
    ax_3a1.barh(y_pos, pcts_3a, height=0.42, color=colors_3a, edgecolor="none")
    for yp, cnt, pct in zip(y_pos, cnts_3a, pcts_3a):
        ax_3a1.text(pct + 1.0, yp, f"{cnt} ({pct:.1f}%)", va="center", ha="left", fontsize=7.2, fontweight="bold", color=PALETTE["dark_text"])
    ax_3a1.set_yticks(y_pos); ax_3a1.set_yticklabels(lbls_3a, fontsize=7.2, fontweight="bold")
    ax_3a1.set_xlim(0, 56); ax_3a1.set_xlabel(f"Patients (%, n = {n_tot})", fontsize=8.4, fontweight="bold")
    ax_3a1.spines["top"].set_visible(False); ax_3a1.spines["right"].set_visible(False)
    ax_3a1.set_title("a  Clonal Configurations & Effective Clusters", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    neff_grps = [df_pos_eval.loc[df_pos_eval["Config_4Class"] == c, "Effective_Mutation_Clusters"].dropna().values for c in CFG_POS_ORDER]
    _, p_neff = stats.kruskal(*neff_grps)
    bp = ax_3a2.boxplot(neff_grps, positions=[0, 1, 2], widths=0.38, patch_artist=True, showfliers=False, medianprops=dict(color="#0F172A", linewidth=1.4))
    for patch, col in zip(bp["boxes"], CFG_4_COLORS[1:]):
        patch.set_facecolor(col); patch.set_alpha(0.35); patch.set_edgecolor(col)
    rng = np.random.default_rng(42)
    for i, (vals, col) in enumerate(zip(neff_grps, CFG_4_COLORS[1:])):
        ax_3a2.scatter(rng.normal(i, 0.05, len(vals)), vals, color=col, s=16, alpha=0.88, zorder=3)
    ymax_n = max(np.max(g) for g in neff_grps)
    ax_3a2.set_xticks([0, 1, 2])
    ax_3a2.set_xticklabels([f"Clonal-\nonly\n(n={cnts_3a[1]})", f"Single-\nsubclone\n(n={cnts_3a[2]})", f"Multi-\nsubclone\n(n={cnts_3a[3]})"], fontsize=7.4, fontweight="bold")
    ax_3a2.set_ylim(0.75, ymax_n * 1.26)
    ax_3a2.set_ylabel(f"Effective Clusters, exp(H) (n={len(df_pos_eval)})", fontsize=8.0, fontweight="bold")
    ax_3a2.text(1.0, ymax_n * 1.07, f"Kruskal–Wallis\n{format_pval(p_neff)}", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
    ax_3a2.spines["top"].set_visible(False); ax_3a2.spines["right"].set_visible(False)

    ax_3b = fig.add_subplot(gs[0, 1])
    cl_m = mut_df[mut_df["CCF_Clean"] >= 0.85]; sb_m = mut_df[mut_df["CCF_Clean"] < 0.85]
    rho_vc, p_vc = stats.spearmanr(mut_df["VAF_Clean"].values, mut_df["CCF_Clean"].values)
    ax_3b.plot([0, 1.02], [0, 1.02], linestyle="--", color="#94A3B8", lw=1.0, label="Identity (CCF = VAF)")
    ax_3b.axhline(0.85, linestyle="--", color="#0F172A", lw=1.0, label="Clonal cutoff (CCF = 0.85)")
    ax_3b.axvline(0.05, linestyle=":", color=PALETTE["multi"], lw=1.05, label="Ultra-deep VAF = 0.05")
    ax_3b.scatter(cl_m["VAF_Clean"], cl_m["CCF_Clean"], color=PALETTE["clonal"], s=24, alpha=0.82, edgecolors="white", lw=0.35, label=f"Clonal (n={len(cl_m)})")
    ax_3b.scatter(sb_m["VAF_Clean"], sb_m["CCF_Clean"], color=PALETTE["single"], s=24, alpha=0.88, edgecolors="white", lw=0.35, label=f"Subclonal (n={len(sb_m)})")
    ax_3b.text(0.97, 0.36, f"Paired variants: n = {len(mut_df)}\nSpearman ρ = {rho_vc:.3f} ({format_pval(p_vc)})", transform=ax_3b.transAxes, ha="right", va="bottom", fontsize=7.4, fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.6))
    ax_3b.set_xlim(-0.02, 1.03); ax_3b.set_ylim(-0.02, 1.08)
    ax_3b.set_xlabel("Raw Variant Allele Frequency (VAF)", fontsize=8.6, fontweight="bold"); ax_3b.set_ylabel("Cluster-Assigned Calibrated CCF", fontsize=8.6, fontweight="bold")
    ax_3b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.7)
    ax_3b.spines["top"].set_visible(False); ax_3b.spines["right"].set_visible(False)
    ax_3b.set_title(f"b  Raw VAF vs. Calibrated CCF (n = {len(mut_df)})", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    gs_3c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[1.15, 0.85], wspace=0.45)
    ax_3c1 = fig.add_subplot(gs_3c[0])
    ax_3c2 = fig.add_subplot(gs_3c[1])

    who_order = ["High hyperdiploidy", "ETV6::RUNX1 fusion", "TCF3::PBX1 / KMT2A / BCR::ABL1", "Other defined genetic abnormalities", "B-ALL, NOS"]
    who_short = ["High hyperdiploidy", "ETV6::RUNX1 fusion", "TCF3::PBX1 / KMT2A / BCR::ABL1", "Other defined genetic abnormalities", "B-ALL, NOS"]
    who_cols = [PALETTE["multi"], PALETTE["clonal"], "#8491B4", PALETTE["single"], PALETTE["neg"]]

    df4_who = df4[df4["WHO_HAEM5_Group"].isin(who_order)].copy()
    ct_sub = np.array([
        [int(((df4_who["WHO_HAEM5_Group"] == sub_g) & (df4_who["Config_4Class"] == cfg)).sum()) for sub_g in who_order]
        for cfg in CFG_4_ORDER
    ])
    pv_sub_ffh, _ = exact_mc_rxc_ffh(ct_sub, n_sim=50000, seed=42)

    x5 = np.arange(5)
    x4 = np.arange(4)
    bottoms = np.zeros(5)
    sub_tots = ct_sub.sum(axis=0)
    cfg_short_lbls = ["SNV-neg", "Clonal-only", "Single-sub", "Multi-sub"]
    for r_i, (c_lbl, c_col) in enumerate(zip(cfg_short_lbls, CFG_4_COLORS)):
        pcts = 100.0 * ct_sub[r_i] / np.maximum(sub_tots, 1)
        ax_3c1.bar(x5, pcts, bottom=bottoms, width=0.52, color=c_col, edgecolor="white", lw=0.6, label=c_lbl)
        for xi, cv_i, pv_i in zip(x5, ct_sub[r_i], pcts):
            if pv_i >= 14.0:
                ax_3c1.text(xi, bottoms[xi] + pv_i / 2.0, f"{cv_i}", ha="center", va="center", fontsize=6.8, fontweight="bold", color="white" if r_i != 0 else PALETTE["dark_text"])
        bottoms += pcts
    ax_3c1.set_xticks(x5)
    ax_3c1.set_xticklabels([f"{lbl} (n={nt})" for lbl, nt in zip(who_short, sub_tots)], fontsize=6.2, fontweight="bold", rotation=28, ha="right", rotation_mode="anchor")
    ax_3c1.set_ylim(0, 132)
    ax_3c1.set_ylabel("Clonal Configuration (%)", fontsize=8.2, fontweight="bold")
    ax_3c1.text(2.0, 103, f"Exact 4×5 FFH (n={len(df4_who)}): {format_pval(pv_sub_ffh)}", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax_3c1.legend(loc="upper center", bbox_to_anchor=(0.5, 1.06), frameon=False, fontsize=6.2, ncol=2, columnspacing=0.8, handlelength=1.1)
    ax_3c1.spines["top"].set_visible(False); ax_3c1.spines["right"].set_visible(False)
    ax_3c1.set_title("c  WHO-HAEM5 Subtype & Clonal Architecture", loc="left", fontsize=9.8, fontweight="bold", pad=12)

    df_pos_who = df4_who[df4_who["Config_4Class"].isin(CFG_POS_ORDER)].copy()
    neff_who_grps = [df_pos_who.loc[df_pos_who["WHO_HAEM5_Group"] == g, "Effective_Mutation_Clusters"].dropna().values for g in who_order]
    _, p_neff_who = stats.kruskal(*neff_who_grps)
    bp_c = ax_3c2.boxplot(neff_who_grps, positions=x5, widths=0.45, patch_artist=True, showfliers=False, medianprops=dict(color="#0F172A", linewidth=1.3))
    for patch, col in zip(bp_c["boxes"], who_cols):
        patch.set_facecolor(col); patch.set_alpha(0.35); patch.set_edgecolor(col)
    rng_c = np.random.default_rng(42)
    for i, (vals, col) in enumerate(zip(neff_who_grps, who_cols)):
        ax_3c2.scatter(rng_c.normal(i, 0.06, len(vals)), vals, color=col, s=14, alpha=0.88, zorder=3)
    ymax_c = max(np.max(g) for g in neff_who_grps)
    ax_3c2.set_xticks(x5)
    ax_3c2.set_xticklabels([f"{lbl} (n={len(g)})" for lbl, g in zip(who_short, neff_who_grps)], fontsize=6.0, fontweight="bold", rotation=28, ha="right", rotation_mode="anchor")
    ax_3c2.set_ylim(0.75, ymax_c * 1.28)
    ax_3c2.set_ylabel(f"exp(H), SNV-pos (n={len(df_pos_who)})", fontsize=7.8, fontweight="bold")
    ax_3c2.text(2.0, ymax_c * 1.07, f"Kruskal–Wallis\n{format_pval(p_neff_who)}", ha="center", va="bottom", fontsize=6.9, fontweight="bold")
    ax_3c2.spines["top"].set_visible(False); ax_3c2.spines["right"].set_visible(False)
    print(f"WHO-HAEM5 3c stats: n={len(df4_who)}, FFH P={pv_sub_ffh:.4f} | SNV-pos n={len(df_pos_who)}, exp(H) KW P={p_neff_who:.4f}")

    ax_3d = fig.add_subplot(gs[1, 1])
    mrd_df4 = df4[df4["Dual_MRD_Pos"].notna()].copy()
    m_pos = [int((mrd_df4.loc[mrd_df4["Config_4Class"] == c, "Dual_MRD_Pos"] == 1.0).sum()) for c in CFG_4_ORDER]
    m_tot = [int((mrd_df4["Config_4Class"] == c).sum()) for c in CFG_4_ORDER]
    m_pct = np.array([100.0 * p / max(t, 1) for p, t in zip(m_pos, m_tot)])
    pv_mrd_ffh, _ = exact_mc_rxc_ffh(np.array([m_pos, [t - p for t, p in zip(m_tot, m_pos)]]), n_sim=50000, seed=42)
    ax_3d.bar(x4, m_pct, width=0.40, color=PALETTE["multi"], edgecolor="white", lw=0.6, label="Dual MRD Positive")
    ax_3d.bar(x4, 100.0 - m_pct, bottom=m_pct, width=0.40, color="#E2E8F0", edgecolor="white", lw=0.6, label="Dual MRD Negative")
    for xi, pm, tm, pcm in zip(x4, m_pos, m_tot, m_pct):
        ax_3d.text(xi, max(pcm / 2.0, 5.5), f"{pm}/{tm}\n({pcm:.1f}%)", ha="center", va="center", fontsize=7.6, fontweight="bold", color="white" if pcm >= 18.0 else PALETTE["dark_text"])
    ax_3d.set_xticks(x4)
    ax_3d.set_xticklabels([f"Panel SNV-\nnegative\n(n={m_tot[0]})", f"Clonal-\nonly\n(n={m_tot[1]})", f"Single-\nsubclone\n(n={m_tot[2]})", f"Multi-\nsubclone\n(n={m_tot[3]})"], fontsize=7.5, fontweight="bold")
    ax_3d.set_ylim(0, 128); ax_3d.set_ylabel("Day 46 Dual MRD (%)", fontsize=8.6, fontweight="bold")
    ax_3d.text(1.5, 103, f"Exact 2×4 FFH (n={sum(m_tot)}): {format_pval(pv_mrd_ffh)}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax_3d.legend(loc="upper center", bbox_to_anchor=(0.5, 1.04), frameon=False, fontsize=7.2, ncol=2)
    ax_3d.spines["top"].set_visible(False); ax_3d.spines["right"].set_visible(False)
    ax_3d.set_title(f"d  Day 46 Dual MRD Across Configurations (n = {sum(m_tot)})", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    # ---- 3e: Alluvial / Sankey-style transition diagram (n = 86; 1 unavailable excluded) ----
    ax_3e = fig.add_subplot(gs[2, 0])
    left_order = CFG_4_ORDER
    right_order = ["No retained variants", "Clonal-only", "Single-subclone", "Multi-subclone"]
    left_colors = {
        "Panel SNV/InDel-negative": NC_SOFT["neg"],
        "Clonal-only": NC_SOFT["clonal"],
        "Single-subclone": NC_SOFT["single"],
        "Multi-subclone": NC_SOFT["multi"],
    }
    right_colors = {
        "No retained variants": NC_SOFT["depleted"],
        "Clonal-only": NC_SOFT["clonal"],
        "Single-subclone": NC_SOFT["single"],
        "Multi-subclone": NC_SOFT["multi"],
    }
    flow_mat = pd.crosstab(abl_eval["Full_Align_4"], abl_eval["Abl_Align_4"]).reindex(index=left_order, columns=right_order, fill_value=0)
    n_flow = int(flow_mat.values.sum())
    gap = max(1.8, n_flow * 0.025)

    x_l, x_r, bar_w = 0.28, 0.72, 0.040
    left_spans, right_spans = {}, {}
    y_cur = float(n_flow + gap * (len(left_order) - 1))
    for g in left_order:
        cnt = int(flow_mat.loc[g].sum())
        y_bot = y_cur - cnt
        left_spans[g] = (y_bot, y_cur, cnt)
        ax_3e.add_patch(plt.Rectangle((x_l - bar_w / 2, y_bot), bar_w, cnt, facecolor=left_colors[g], edgecolor="white", lw=0.7, zorder=3))
        ax_3e.text(x_l - bar_w / 2 - 0.02, (y_bot + y_cur) / 2, f"{g.replace('Panel SNV/InDel-negative', 'SNV-neg')}\n(n={cnt})", ha="right", va="center", fontsize=7.2, fontweight="bold", color=NC_SOFT["dark_text"])
        y_cur = y_bot - gap

    y_cur_r = float(n_flow + gap * (len(right_order) - 1))
    for g in right_order:
        cnt = int(flow_mat[g].sum())
        y_bot = y_cur_r - cnt
        right_spans[g] = (y_bot, y_cur_r, cnt)
        ax_3e.add_patch(plt.Rectangle((x_r - bar_w / 2, y_bot), bar_w, cnt, facecolor=right_colors[g], edgecolor="white", lw=0.7, zorder=3))
        lbl_r = "No retained\nvariants" if g == "No retained variants" else g
        ax_3e.text(x_r + bar_w / 2 + 0.02, (y_bot + y_cur_r) / 2, f"{lbl_r}\n(n={cnt})", ha="left", va="center", fontsize=7.2, fontweight="bold", color=NC_SOFT["dark_text"])
        y_cur_r = y_bot - gap

    left_ptr = {g: left_spans[g][1] for g in left_order}
    right_ptr = {g: right_spans[g][1] for g in right_order}
    for lg in left_order:
        for rg in right_order:
            val = int(flow_mat.loc[lg, rg])
            if val <= 0:
                continue
            y0_top = left_ptr[lg]; y0_bot = y0_top - val; left_ptr[lg] = y0_bot
            y1_top = right_ptr[rg]; y1_bot = y1_top - val; right_ptr[rg] = y1_bot
            draw_alluvial_ribbon(ax_3e, x_l + bar_w / 2, x_r - bar_w / 2, y0_bot, y0_top, y1_bot, y1_top, left_colors[lg], alpha=0.42)
            if val >= 6:
                ax_3e.text((x_l + x_r) / 2, (y0_bot + y0_top + y1_bot + y1_top) / 4, str(val), ha="center", va="center", fontsize=6.8, fontweight="bold", color="#1E293B", zorder=4)

    n_chg_pos = int(((abl_eval["Full_Align_4"] != "Panel SNV/InDel-negative") & (abl_eval["Full_Align_4"] != abl_eval["Abl_Align_4"])).sum())
    ax_3e.text(x_l, float(n_flow + gap * (len(left_order) + 0.45)), "Full variants", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax_3e.text(x_r, float(n_flow + gap * (len(right_order) + 0.45)), "VAF ≥ 0.05 retained", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax_3e.set_xlim(-0.18, 1.18); ax_3e.set_ylim(-gap * 0.8, float(n_flow + gap * (len(left_order) + 1.35)))
    ax_3e.axis("off")
    ax_3e.set_title(f"e  Low-VAF (<0.05) Ablation Flow ({n_chg_pos}/64 pos changed)", loc="left", fontsize=9.8, fontweight="bold", pad=10)

    # ---- 3f: Uniform 4-group MRD before vs after ablation (aligned n=83) ----
    ax_3f = fig.add_subplot(gs[2, 1])
    mrd_abl = abl_eval[abl_eval["Dual_MRD_Pos"].notna()].copy()
    uni_order = ["No retained variants", "Clonal-only", "Single-subclone", "Multi-subclone"]
    uni_map_full = {"Panel SNV/InDel-negative": "No retained variants", "Clonal-only": "Clonal-only", "Single-subclone": "Single-subclone", "Multi-subclone": "Multi-subclone"}
    mrd_abl["Full_U4"] = mrd_abl["Full_Align_4"].map(uni_map_full)
    mrd_abl["Abl_U4"] = mrd_abl["Abl_Align_4"]

    ct_full_4 = np.array([
        [int(((mrd_abl["Full_U4"] == g) & (mrd_abl["Dual_MRD_Pos"] == 1.0)).sum()) for g in uni_order],
        [int(((mrd_abl["Full_U4"] == g) & (mrd_abl["Dual_MRD_Pos"] == 0.0)).sum()) for g in uni_order],
    ])
    ct_abl_4 = np.array([
        [int(((mrd_abl["Abl_U4"] == g) & (mrd_abl["Dual_MRD_Pos"] == 1.0)).sum()) for g in uni_order],
        [int(((mrd_abl["Abl_U4"] == g) & (mrd_abl["Dual_MRD_Pos"] == 0.0)).sum()) for g in uni_order],
    ])
    pv_full_4, _ = exact_mc_rxc_ffh(ct_full_4, n_sim=50000, seed=42)
    pv_abl_4, _ = exact_mc_rxc_ffh(ct_abl_4, n_sim=50000, seed=42)

    xf = np.arange(len(uni_order)); w = 0.36
    rates_full, rates_abl, f_rows_3f = [], [], []
    for i, g in enumerate(uni_order):
        fp, ft = int(ct_full_4[0, i]), int(ct_full_4[:, i].sum())
        ap, at = int(ct_abl_4[0, i]), int(ct_abl_4[:, i].sum())
        rf = 100.0 * fp / ft if ft > 0 else np.nan
        ra = 100.0 * ap / at if at > 0 else np.nan
        rates_full.append(rf); rates_abl.append(ra)
        f_rows_3f.append({"Uniform_4Group": g, "Full_MRD_Pos": fp, "Full_Evaluable_N": ft, "Full_MRD_Pos_Pct": rf, "Ablated_MRD_Pos": ap, "Ablated_Evaluable_N": at, "Ablated_MRD_Pos_Pct": ra})
        if np.isfinite(rf):
            ax_3f.bar(i - w / 2, rf, width=w, color=NC_SOFT["mrd_full"], alpha=0.82, edgecolor="white", lw=0.6, label=f"Full ({format_pval(pv_full_4)})" if i == 0 else None)
            ax_3f.text(i - w / 2, rf + 1.0, f"{fp}/{ft}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=NC_SOFT["mrd_full"])
        else:
            ax_3f.text(i - w / 2, 1.5, "NA", ha="center", va="bottom", fontsize=6.5, color="#64748B")
        if np.isfinite(ra):
            ax_3f.bar(i + w / 2, ra, width=w, color=NC_SOFT["mrd_abl"], alpha=0.82, edgecolor="white", lw=0.6, label=f"Ablated ({format_pval(pv_abl_4)})" if i == 0 else None)
            ax_3f.text(i + w / 2, ra + 1.0, f"{ap}/{at}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#9A6700")
        else:
            ax_3f.text(i + w / 2, 1.5, "NA", ha="center", va="bottom", fontsize=6.5, color="#64748B")

    ymax_f = np.nanmax(rates_full + rates_abl + [35.0])
    ax_3f.set_xticks(xf)
    ax_3f.set_xticklabels(["No retained\nvariants*", "Clonal-\nonly", "Single-\nsubclone", "Multi-\nsubclone"], fontsize=7.4, fontweight="bold")
    ax_3f.set_ylim(0, ymax_f * 1.40)
    ax_3f.set_ylabel("Day 46 Dual MRD Positive (%)", fontsize=8.6, fontweight="bold")
    ax_3f.legend(loc="upper right", frameon=False, fontsize=7.2)
    ax_3f.spines["top"].set_visible(False); ax_3f.spines["right"].set_visible(False)
    ax_3f.set_title(f"f  Dual MRD Before vs. After Ablation (n = {len(mrd_abl)})", loc="left", fontsize=9.8, fontweight="bold", pad=12)

    fig.text(
        0.01, 0.008,
        f"Note: Dual-track cohort ({n_tot} total): {n_det_neg} neg / {n_det_pos} pos; {len(df4)} evaluable + {n_unavail} architecture-unavailable (DDN24002785 excluded from 3e/3f). *In 3f, 'No retained variants' combines baseline SNV-neg and VAF>=0.05-depleted cases.",
        fontsize=6.8, color="#475569",
    )

    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight")
    plt.close(fig)

    # ---- Source Data Excel (6 plot sheets + 4 subclone metrics vs outcome sheets) ----
    s3a_df = df[["Sample_ID", "Panel_SNV_Status", "Clonal_Arch_Status", "Config_4Class", "Total_SNVs_Clean", "Total_SNVs_PyClone", "Subclonal_Mutation_Count", "Total_Clusters", "Subclone_Count", "Shannon_Mut_Weighted_H", "Effective_Mutation_Clusters", "Any_Subclone"]].copy()
    s3b_df = mut_df[["sample_id", "gene", "chromosome", "position", "VAF_Clean", "CCF_Clean", "CCF_Shift", "cluster_id", "Clonal_Status_Clean"]].copy()
    s3c_df = df4_who[["Sample_ID", "Panel_SNV_Status", "Config_4Class", "WHO_HAEM5_Group", "Bio_Subtype_Exact", "Molecular_Subtype_Clean", "GBanding_Track", "Total_SNVs_PyClone", "Effective_Mutation_Clusters"]].copy()
    s3d_df = df4[["Sample_ID", "Panel_SNV_Status", "Config_4Class", "MRD_Flow", "MRD_VDJ", "Dual_MRD_Pos"]].copy()
    s3e_df = abl_eval[["Full_Sample_ID", "Full_Align_4", "Abl_Align_4", "Full_Retained_SNVs", "Abl_Retained_SNVs"]].copy()
    s3f_df = pd.DataFrame(f_rows_3f)
    s3f_df["Full_4grp_FFH_P"] = pv_full_4
    s3f_df["Ablated_4grp_FFH_P"] = pv_abl_4

    sheet_mrd = evaluate_metrics_binary(df, df["Dual_MRD_Pos"].notna(), "Dual_MRD_Pos", "DualMRD_Pos", "DualMRD_Neg")
    sheet_ev = evaluate_metrics_binary(df, df["EFS_Event"].notna(), "EFS_Event", "Event", "No_Event")
    sheet_rel = evaluate_metrics_binary(df, df["True_Relapse_Binary"].notna(), "True_Relapse_Binary", "True_Relapse", "Event_Free")
    sheet_efs = evaluate_metrics_chemo_efs(df)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for sn, st, sdf in [
        ("Fig3a_Configs_EffClusters", "Fig. 3a: Dual-Track Configurations (n=87) & Effective Mutation Clusters", s3a_df),
        ("Fig3b_VAF_vs_CCF", "Fig. 3b: Raw VAF vs Cluster-Assigned Calibrated CCF", s3b_df),
        ("Fig3c_Subtype_Configs", f"Fig. 3c: WHO-HAEM5 Subtype vs Clonal Configurations (n={len(df4_who)}, FFH {format_pval(pv_sub_ffh)}) & exp(H) (n={len(df_pos_who)}, KW {format_pval(p_neff_who)})", s3c_df),
        ("Fig3d_Configs_DualMRD", f"Fig. 3d: Day 46 Dual MRD Across 4 Evaluable Configurations (Exact 2x4 FFH {format_pval(pv_mrd_ffh)})", s3d_df),
        ("Fig3e_Ablation_Transitions", f"Fig. 3e: Low-VAF Ablation Alluvial Transitions (n={n_flow}; {n_chg_pos}/64 pos changed)", s3e_df),
        ("Fig3f_Ablation_MRD_Compare", f"Fig. 3f: Uniform 4-Group Dual MRD Before ({format_pval(pv_full_4)}) vs After ({format_pval(pv_abl_4)}) Ablation", s3f_df),
        ("Metrics_vs_DualMRD", "Subclone Metrics vs Day 46 Dual MRD (Mann-Whitney / Exact FFH / Fisher + BH-FDR)", sheet_mrd),
        ("Metrics_vs_Event", "Subclone Metrics vs Event vs No Event (Mann-Whitney / Exact FFH / Fisher + BH-FDR)", sheet_ev),
        ("Metrics_vs_Relapse", "Subclone Metrics vs True Relapse vs Event-Free (Mann-Whitney / Exact FFH / Fisher + BH-FDR)", sheet_rel),
        ("Metrics_vs_ChemoOnly_EFS", "Subclone Metrics vs Chemo-Only EFS (Univariate Cox PH HR, 95% CI, Wald P + BH-FDR)", sheet_efs),
    ]:
        write_sheet(wb, sn, st, sdf)

    wb.save(OUT_XLSX)
    print(f"OK: Figure 3 -> {OUT_PDF} | 3d_P={pv_mrd_ffh:.4f} | 3f_full_P={pv_full_4:.4f} | 3f_abl_P={pv_abl_4:.4f}")
    print(f"OK: SourceData -> {OUT_XLSX}")


if __name__ == "__main__":
    main()
