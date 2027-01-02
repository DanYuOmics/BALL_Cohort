#!/usr/bin/env python3
"""
code_nc185_figs3_complete.py
Generate Supplementary Figure S3 (3x2: Panels a-f) and SourceData_FigS3_Complete.xlsx.

Panels:
  a: Low-VAF (<0.05) vs non-low-VAF (>=0.05) variants across inferred CCF tiers/clusters (n=141).
  b: Paired changes in cluster complexity metrics after VAF < 0.05 removal (n=64).
  c: Patient-matched random variant ablation control (200 permutations) vs observed low-VAF ablation.
  d: SNV count vs clonal complexity exp(H) before and after CNV-call adjustment (n=64).
  e: Clonal configurations vs Day 46 Dual MRD adjusted for WHO-HAEM5 subtype (generalized CMH).
  f: SNV count vs clonal complexity exp(H) adjusted for WHO-HAEM5 subtype (partial regression, n=43).
"""

from __future__ import annotations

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

CLIN_XLSX = BASE_DIR / "clinical data perfect 202061119.xlsx"
MUT_TSV = BASE_DIR / "panel_87_pyclone_mutations_output.tsv"
SUB_TSV = BASE_DIR / "panel_87_pyclone_subclone_summary.tsv"
CLEAN_MUT_TSV = BASE_DIR / "panel_somatic_variants_clean.tsv"
POSTQC_XLSX = BASE_DIR / "CNV_PostQC_and_Concordance_Summary.xlsx"
PILOT_SUM = BASE_DIR / "tpm/low_vaf_ablation_pilot/pilot_full_vs_ablated_summary.tsv"
PERM_TSV = BASE_DIR / "tpm/low_vaf_ablation_pilot/patient_matched_random_ablation_200perms.tsv"

OUT_PDF = OUT_FIG_DIR / "SupplementaryFigure_S3_Clonal_Inference_Sensitivity.pdf"
OUT_PNG = OUT_FIG_DIR / "SupplementaryFigure_S3_Clonal_Inference_Sensitivity.png"
OUT_XLSX = OUT_SRC_DIR / "SourceData_FigS3_Complete.xlsx"

WHO_ORDER = [
    "High hyperdiploidy",
    "ETV6::RUNX1 fusion",
    "TCF3::PBX1 / KMT2A / BCR::ABL1",
    "Other defined genetic abnormalities",
    "B-ALL, NOS",
]
CFG_4_ORDER = [
    "Panel SNV/InDel-negative",
    "Clonal-only",
    "Single-subclone",
    "Multi-subclone",
]

PAL = {
    "navy": "#3C5488",
    "salmon": "#F39B7F",
    "vermilion": "#E64B35",
    "sky": "#4DBBD5",
    "slate": "#94A3B8",
    "amber": "#E69F00",
    "dark": "#0F172A",
    "grid": "#E2E8F0",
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


def require_file(path: Path, label: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Required input missing ({label}): {path}")
    return path


def fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "P = N/A"
    return f"P = {p:.2e}" if p < 0.001 else f"P = {p:.4f}"


def parse_mrd_strict(series: pd.Series) -> pd.Series:
    s = series.astype("string").str.strip()
    out = pd.Series(np.nan, index=s.index, dtype=float)
    out.loc[s.str.startswith("Positive", na=False)] = 1.0
    out.loc[s.str.startswith("Negative", na=False)] = 0.0
    return out


def assign_who_haem5_group(mol_series: pd.Series, gband_series: pd.Series) -> list[str]:
    """Map clinical molecular subtype and G-banding ploidy to official WHO-HAEM5 categories."""
    who_grp = []
    for ms, gb in zip(mol_series.fillna("Untested"), gband_series.fillna("Untested")):
        ms_s, ms_u, gb_s = str(ms).strip(), str(ms).strip().upper(), str(gb).strip().lower()
        if "high-hyperdiploid" in gb_s or "51-67" in gb_s or "HYPERDIPLOID" in ms_u:
            who_grp.append("High hyperdiploidy")
        elif ms_s in ["", "Untested", "nan", "None"]:
            who_grp.append("B-ALL, NFC (Untested)")
        elif "ETV6" in ms_u and "RUNX1" in ms_u:
            who_grp.append("ETV6::RUNX1 fusion")
        elif any(k in ms_u for k in ["TCF3", "KMT2A", "BCR::ABL1", "BCR-ABL1", "IAMP21", "HYPODIPLOID"]):
            who_grp.append("TCF3::PBX1 / KMT2A / BCR::ABL1")
        elif ms_s in ["Unclassified", "B-ALL, NOS", "NOS"]:
            who_grp.append("B-ALL, NOS")
        else:
            who_grp.append("Other defined genetic abnormalities")
    return who_grp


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


def partial_spearman_matrix(x: np.ndarray, y: np.ndarray, Z: np.ndarray) -> tuple[float, float]:
    """Rank-based partial Spearman correlation between x and y controlling for covariate matrix Z."""
    Z_mat = np.asarray(Z, dtype=float)
    if Z_mat.ndim == 1:
        Z_mat = Z_mat[:, None]
    mask = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z_mat), axis=1)
    n = int(mask.sum())
    k = Z_mat.shape[1]
    if n <= k + 3:
        return np.nan, np.nan
    rx = stats.rankdata(x[mask])
    ry = stats.rankdata(y[mask])
    A = np.column_stack([np.ones(n), Z_mat[mask]])
    bx, *_ = np.linalg.lstsq(A, rx, rcond=None)
    by, *_ = np.linalg.lstsq(A, ry, rcond=None)
    res_x = rx - A @ bx
    res_y = ry - A @ by
    r, _ = stats.pearsonr(res_x, res_y)
    df = n - k - 2
    if df <= 0 or abs(r) >= 1.0:
        return float(r), np.nan
    t_stat = r * np.sqrt(df / (1.0 - r ** 2))
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=df))
    return float(r), p_val


def exact_mc_rxc_ffh(table_rxc, n_sim: int = 50000, seed: int = 42) -> float:
    """Two-sided Monte Carlo Fisher-Freeman-Halton exact test for R x C tables."""
    tab = np.asarray(table_rxc, dtype=int)
    tab = tab[tab.sum(axis=1) > 0, :]
    tab = tab[:, tab.sum(axis=0) > 0]
    if tab.shape[0] < 2 or tab.shape[1] < 2:
        return np.nan
    if tab.shape == (2, 2):
        return float(stats.fisher_exact(tab, alternative="two-sided")[1])
    n_tot = int(tab.sum())
    row_sums, col_sums = tab.sum(axis=1), tab.sum(axis=0)
    n_rows, n_cols = tab.shape
    log_fact = np.zeros(n_tot + 1, dtype=float)
    log_fact[1:] = np.cumsum(np.log(np.arange(1, n_tot + 1)))
    obs_kernel = -np.sum(log_fact[tab])
    col_pool = np.repeat(np.arange(n_cols, dtype=np.int16), col_sums)
    col_idx = np.arange(n_cols, dtype=np.int16)[None, None, :]
    row_bounds = np.concatenate([[0], np.cumsum(row_sums)])
    rng = np.random.default_rng(seed)
    extreme_cnt = done = 0
    while done < n_sim:
        b = min(5000, n_sim - done)
        perms = rng.permuted(np.broadcast_to(col_pool, (b, n_tot)), axis=1)
        sim_kernel = np.zeros(b, dtype=float)
        for r_i in range(n_rows):
            sl = perms[:, row_bounds[r_i]:row_bounds[r_i + 1]]
            counts_r = (sl[:, :, None] == col_idx).sum(axis=1)
            sim_kernel -= np.sum(log_fact[counts_r], axis=1)
        extreme_cnt += int(np.sum(sim_kernel <= obs_kernel + 1e-12))
        done += b
    return float((extreme_cnt + 1) / (n_sim + 1))


def cmh_general_4x2(df_in: pd.DataFrame, cfg_col: str, y_col: str, strata_col: str) -> tuple[float, float, int]:
    """Generalized Cochran-Mantel-Haenszel test for 4-level configuration vs binary outcome across strata."""
    R = len(CFG_4_ORDER)
    diff_sum = np.zeros(R - 1, dtype=float)
    var_sum = np.zeros((R - 1, R - 1), dtype=float)
    for _, sub in df_in.groupby(strata_col):
        n_k = len(sub)
        m1 = float((sub[y_col] == 1.0).sum())
        m0 = float((sub[y_col] == 0.0).sum())
        if n_k <= 1 or m1 == 0 or m0 == 0:
            continue
        r_vec = np.array([float((sub[cfg_col] == c).sum()) for c in CFG_4_ORDER])
        n_vec = np.array([float(((sub[cfg_col] == c) & (sub[y_col] == 1.0)).sum()) for c in CFG_4_ORDER])
        e_vec = r_vec * (m1 / n_k)
        # Multivariate hypergeometric covariance for first R-1 rows
        r_sub = r_vec[:R - 1]
        cov = (m1 * m0 / (n_k * n_k * (n_k - 1.0))) * (np.diag(r_sub * n_k) - np.outer(r_sub, r_sub))
        diff_sum += (n_vec[:R - 1] - e_vec[:R - 1])
        var_sum += cov
    rank = int(np.linalg.matrix_rank(var_sum))
    if rank == 0:
        return np.nan, np.nan, 0
    q_stat = float(diff_sum @ np.linalg.pinv(var_sum) @ diff_sum)
    p_val = float(stats.chi2.sf(q_stat, df=rank))
    return q_stat, p_val, rank


def load_all_inputs():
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

    clin = pd.read_excel(require_file(CLIN_XLSX, "clinical metadata"), sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    clin["WHO_HAEM5_Group"] = assign_who_haem5_group(clin["WHO_ICC_Molecular_Subtype"], clin["Clinical_G_Banding_Ploidy_Status"])
    mf = parse_mrd_strict(clin["MRD_Flow"])
    mv = parse_mrd_strict(clin["MRD_VDJ"])
    clin["Dual_MRD_Pos"] = np.where((mf == 1.0) | (mv == 1.0), 1.0, np.where((mf == 0.0) & (mv == 0.0), 0.0, np.nan))

    sub_df = pd.read_csv(require_file(SUB_TSV, "PyClone subclone summary"), sep="\t")
    sub_df["Sample_ID"] = sub_df["Sample_ID"].astype(str).str.strip()
    cdf = pd.read_csv(require_file(CLEAN_MUT_TSV, "clean somatic variants"), sep="\t", low_memory=False)
    cdf["Patient_ID"] = cdf["Patient_ID"].astype(str).str.strip()
    clean_cnts = cdf.groupby("Patient_ID").size().to_dict()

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

    all_rows, pos_rows = [], []
    for _, srow in sub_df.iterrows():
        sid = srow["Sample_ID"]
        m_sub = mut_df[mut_df["sample_id"] == sid]
        n_pyc = len(m_sub)
        n_clean = int(clean_cnts.get(sid, 0))
        if n_pyc == 0:
            cfg = "Architecture unavailable" if n_clean > 0 else "Panel SNV/InDel-negative"
            all_rows.append({"Sample_ID": sid, "Config_4Class": cfg, "Total_SNVs_PyClone": 0, "Effective_Clusters": np.nan, "CNV_Gene_Calls": int(cnv_map.get(sid, 0))})
            continue
        cl_df = m_sub.groupby("cluster_id", as_index=False).agg(Cluster_CCF=("ccf_num", "first"), Mut_Cnt=("vaf_num", "count"))
        sub_cl = int((cl_df["Cluster_CCF"] < 0.85).sum())
        cfg = "Clonal-only" if sub_cl == 0 else ("Single-subclone" if sub_cl == 1 else "Multi-subclone")
        p_vec = cl_df["Mut_Cnt"].values / float(n_pyc)
        shannon_h = float(-np.sum(p_vec * np.log(p_vec))) if len(cl_df) > 1 else 0.0
        rec = {
            "Sample_ID": sid,
            "Config_4Class": cfg,
            "Total_SNVs_PyClone": n_pyc,
            "Total_SNVs_Clean": max(n_clean, n_pyc),
            "Low_VAF_SNVs": int(m_sub["is_low_vaf"].sum()),
            "Total_Clusters": int(len(cl_df)),
            "Subclone_Count": sub_cl,
            "Shannon_H": shannon_h,
            "Effective_Clusters": float(np.exp(shannon_h)),
            "CNV_Gene_Calls": int(cnv_map.get(sid, 0)),
        }
        all_rows.append({k: rec[k] for k in ["Sample_ID", "Config_4Class", "Total_SNVs_PyClone", "Effective_Clusters", "CNV_Gene_Calls"]})
        pos_rows.append(rec)

    all_df = pd.DataFrame(all_rows).merge(clin[["Patient_ID", "WHO_HAEM5_Group", "Dual_MRD_Pos"]], left_on="Sample_ID", right_on="Patient_ID", how="inner")
    pt_df = pd.DataFrame(pos_rows).merge(clin[["Patient_ID", "WHO_HAEM5_Group", "Dual_MRD_Pos"]], left_on="Sample_ID", right_on="Patient_ID", how="inner")

    abl_df = pd.read_csv(require_file(PILOT_SUM, "low-VAF ablation summary"), sep="\t")
    abl_df["Full_Sample_ID"] = abl_df["Full_Sample_ID"].astype(str).str.strip()
    perm_df = pd.read_csv(require_file(PERM_TSV, "random ablation permutations"), sep="\t")
    return mut_df, all_df, pt_df, abl_df, perm_df


def main() -> None:
    mut_df, all_df, pt_df, abl_df, perm_df = load_all_inputs()
    abl_pos = abl_df[abl_df["Full_Config_4Class"] != "SNV_Neg"].copy()

    def pick_col(df, options):
        return next((opt for opt in options if opt in df.columns), None)

    c_full_snv = pick_col(abl_pos, ["Full_Retained_SNVs", "Full_SNVs", "Full_SNV_Count"])
    c_abl_snv = pick_col(abl_pos, ["Abl_Retained_SNVs", "Abl_SNVs", "Abl_SNV_Count"])
    c_full_sub = pick_col(abl_pos, ["Full_Subclone_Clusters", "Full_Subclonal_Clusters", "Full_Subclones"])
    c_abl_sub = pick_col(abl_pos, ["Abl_Subclone_Clusters", "Abl_Subclonal_Clusters", "Abl_Subclones"])
    c_full_cl = pick_col(abl_pos, ["Full_Total_Clusters", "Full_Clusters"])
    c_abl_cl = pick_col(abl_pos, ["Abl_Total_Clusters", "Abl_Clusters"])

    obs_tot_chg = int((abl_pos["Full_Config_4Class"] != abl_pos["Abl_Config_4Class"]).sum())
    n_pos_eval = len(abl_pos)

    # =========================================================================
    # Layout: 3 x 2 clean publication grid (Panels a-f, no S3 prefix)
    # =========================================================================
    fig = plt.figure(figsize=(13.6, 15.2))
    gs = gridspec.GridSpec(3, 2, height_ratios=[0.95, 1.00, 1.05], width_ratios=[1.12, 0.88], hspace=0.44, wspace=0.32)

    # ---- Panel a: Low-VAF variants across inferred CCF tiers ----
    ax_a = fig.add_subplot(gs[0, 0])
    tier_order = [
        "Deep subclonal\n(CCF < 0.25)",
        "Intermediate\n(0.25–0.50)",
        "Major subclonal\n(0.50–0.85)",
        "Clonal / truncal\n(CCF ≥ 0.85)",
    ]
    ct_a = pd.crosstab(mut_df["CCF_Tier"], mut_df["is_low_vaf"]).reindex(index=tier_order, columns=[True, False], fill_value=0)
    x_a = np.arange(len(tier_order))
    v_low, v_hi = ct_a[True].values, ct_a[False].values
    ax_a.bar(x_a, v_low, width=0.52, color=PAL["vermilion"], edgecolor="white", lw=0.6, label=f"VAF < 0.05 (n = {int(v_low.sum())})")
    ax_a.bar(x_a, v_hi, bottom=v_low, width=0.52, color=PAL["navy"], edgecolor="white", lw=0.6, label=f"VAF ≥ 0.05 (n = {int(v_hi.sum())})")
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
    ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
    ax_a.set_title("a  Low-VAF (<0.05) variants across inferred CCF tiers", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    # ---- Panel b: Changes in complexity metrics after VAF < 0.05 removal ----
    ax_b = fig.add_subplot(gs[0, 1])
    b_rows = []
    if c_full_snv and c_abl_snv:
        d_snv = pd.to_numeric(abl_pos[c_abl_snv], errors="coerce") - pd.to_numeric(abl_pos[c_full_snv], errors="coerce")
        b_rows.append(("Retained SNVs", d_snv, stats.wilcoxon(d_snv.dropna()).pvalue if (d_snv.dropna() != 0).any() else np.nan))
    if c_full_cl and c_abl_cl:
        d_cl = pd.to_numeric(abl_pos[c_abl_cl], errors="coerce") - pd.to_numeric(abl_pos[c_full_cl], errors="coerce")
        b_rows.append(("Total clusters", d_cl, stats.wilcoxon(d_cl.dropna()).pvalue if (d_cl.dropna() != 0).any() else np.nan))
    if c_full_sub and c_abl_sub:
        d_sub = pd.to_numeric(abl_pos[c_abl_sub], errors="coerce") - pd.to_numeric(abl_pos[c_full_sub], errors="coerce")
        b_rows.append(("Subclonal clusters", d_sub, stats.wilcoxon(d_sub.dropna()).pvalue if (d_sub.dropna() != 0).any() else np.nan))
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
        ax_b.set_xlim(min(m - c for m, c in zip(means_b, cis_b)) - 0.65, 0.25)
    ax_b.set_xlabel("Mean paired change (Ablated − Full, 95% CI)", fontsize=8.8, fontweight="bold")
    ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)
    ax_b.set_title(f"b  Shift after VAF < 5% removal (n = {n_pos_eval})", loc="left", fontsize=10.0, fontweight="bold", pad=12)

    # ---- Panel c: Patient-matched random ablation control (200 permutations) ----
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
    ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)
    ax_c.set_title("c  Patient-matched random ablation control", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    # ---- Panel d: SNV count vs clonal complexity before & after CNV adjustment ----
    ax_d = fig.add_subplot(gs[1, 1])
    x_snv = pt_df["Total_SNVs_PyClone"].values
    y_eff = pt_df["Effective_Clusters"].values
    z_cnv = pt_df["CNV_Gene_Calls"].values
    rho_unadj, p_unadj = stats.spearmanr(x_snv, y_eff)
    rho_part, p_part = partial_spearman_matrix(x_snv, y_eff, z_cnv)
    rho_sub_un, p_sub_un = stats.spearmanr(x_snv, pt_df["Subclone_Count"].values)
    rho_sub_pa, p_sub_pa = partial_spearman_matrix(x_snv, pt_df["Subclone_Count"].values, z_cnv)

    rng = np.random.default_rng(42)
    ax_d.scatter(x_snv + rng.normal(0, 0.07, len(x_snv)), y_eff, c=z_cnv, cmap="Blues", s=34, alpha=0.88, edgecolors=PAL["navy"], linewidths=0.45, zorder=3)
    slope, intercept = np.polyfit(x_snv, y_eff, 1)
    xg = np.linspace(float(x_snv.min()), float(x_snv.max()), 100)
    ax_d.plot(xg, intercept + slope * xg, color=PAL["vermilion"], linestyle="--", lw=1.4, zorder=4)
    ax_d.text(
        0.04, 0.95,
        f"exp(H) vs SNV count (n = {len(pt_df)})\n"
        f"Unadjusted Spearman ρ = {rho_unadj:.3f} ({fmt_p(p_unadj)})\n"
        f"CNV-adjusted partial ρ = {rho_part:.3f} ({fmt_p(p_part)})",
        transform=ax_d.transAxes, ha="left", va="top", fontsize=7.5, fontweight="bold", color=PAL["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.6),
    )
    ax_d.set_xlabel("PyClone-input somatic SNV / InDel count", fontsize=8.8, fontweight="bold")
    ax_d.set_ylabel("Effective mutation clusters, exp(H)", fontsize=8.8, fontweight="bold")
    ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)
    ax_d.set_title("d  SNV count vs. clonal complexity (CNV-adjusted)", loc="left", fontsize=10.2, fontweight="bold", pad=12)

    # ---- Panel e: Clonal configurations vs Day 46 Dual MRD adjusted for WHO-HAEM5 ----
    ax_e = fig.add_subplot(gs[2, 0])
    mrd_who = all_df[
        all_df["Config_4Class"].isin(CFG_4_ORDER)
        & all_df["WHO_HAEM5_Group"].isin(WHO_ORDER)
        & all_df["Dual_MRD_Pos"].notna()
    ].copy()

    ct_e = np.array([
        [int(((mrd_who["Config_4Class"] == c) & (mrd_who["Dual_MRD_Pos"] == 1.0)).sum()) for c in CFG_4_ORDER],
        [int(((mrd_who["Config_4Class"] == c) & (mrd_who["Dual_MRD_Pos"] == 0.0)).sum()) for c in CFG_4_ORDER],
    ])
    p_ffh_e = exact_mc_rxc_ffh(ct_e, n_sim=50000, seed=42)
    q_cmh_e, p_cmh_e, df_cmh_e = cmh_general_4x2(mrd_who, "Config_4Class", "Dual_MRD_Pos", "WHO_HAEM5_Group")

    # Compute WHO-HAEM5-adjusted marginal MRD probability via OLS (linear probability model)
    cfg_dum = pd.get_dummies(pd.Categorical(mrd_who["Config_4Class"], categories=CFG_4_ORDER), drop_first=True, dtype=float)
    who_dum = pd.get_dummies(pd.Categorical(mrd_who["WHO_HAEM5_Group"], categories=WHO_ORDER), drop_first=True, dtype=float)
    X_lpm = np.column_stack([np.ones(len(mrd_who)), cfg_dum.to_numpy(float), who_dum.to_numpy(float)])
    y_lpm = mrd_who["Dual_MRD_Pos"].to_numpy(float)
    b_lpm, *_ = np.linalg.lstsq(X_lpm, y_lpm, rcond=None)
    who_means = who_dum.mean(axis=0).to_numpy(float)

    obs_rates, adj_rates, e_rows = [], [], []
    for i, c in enumerate(CFG_4_ORDER):
        k_pos, n_tot = int(ct_e[0, i]), int(ct_e[:, i].sum())
        obs_r = 100.0 * k_pos / max(n_tot, 1)
        cfg_vec = np.zeros(len(CFG_4_ORDER) - 1, dtype=float)
        if i > 0:
            cfg_vec[i - 1] = 1.0
        adj_r = float(np.clip((b_lpm[0] + cfg_vec @ b_lpm[1:len(CFG_4_ORDER)] + who_means @ b_lpm[len(CFG_4_ORDER):]) * 100.0, 0.0, 100.0))
        obs_rates.append(obs_r)
        adj_rates.append(adj_r)
        e_rows.append({"Config_4Class": c, "MRD_Pos": k_pos, "Evaluable_N": n_tot, "Observed_MRD_Pct": obs_r, "WHO_Adjusted_MRD_Pct": adj_r})

    xe = np.arange(len(CFG_4_ORDER))
    we = 0.36
    ax_e.bar(xe - we / 2, obs_rates, width=we, color=PAL["navy"], alpha=0.85, edgecolor="white", lw=0.6, label="Observed (subtyped)")
    ax_e.bar(xe + we / 2, adj_rates, width=we, color=PAL["amber"], alpha=0.85, edgecolor="white", lw=0.6, label="WHO-HAEM5-adjusted")
    for i, (obs_r, adj_r, r_e) in enumerate(zip(obs_rates, adj_rates, e_rows)):
        ax_e.text(i - we / 2, obs_r + 1.0, f"{r_e['MRD_Pos']}/{r_e['Evaluable_N']}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=PAL["navy"])
        ax_e.text(i + we / 2, adj_r + 1.0, f"{adj_r:.1f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#9A6700")
    ax_e.set_xticks(xe)
    ax_e.set_xticklabels([f"Panel SNV-\nnegative\n(n={e_rows[0]['Evaluable_N']})", f"Clonal-\nonly\n(n={e_rows[1]['Evaluable_N']})", f"Single-\nsubclone\n(n={e_rows[2]['Evaluable_N']})", f"Multi-\nsubclone\n(n={e_rows[3]['Evaluable_N']})"], fontsize=7.5, fontweight="bold")
    ax_e.set_ylim(0, max(max(obs_rates), max(adj_rates), 30.0) * 1.48)
    ax_e.set_ylabel("Day 46 Dual MRD Positive (%)", fontsize=8.8, fontweight="bold")
    ax_e.text(
        0.5, 0.96,
        f"WHO-HAEM5 stratified CMH (n = {len(mrd_who)}, df = {df_cmh_e}): {fmt_p(p_cmh_e)}\n"
        f"Unadjusted subtyped Exact 2×4 FFH: {fmt_p(p_ffh_e)}",
        transform=ax_e.transAxes, ha="center", va="top", fontsize=7.4, fontweight="bold", color=PAL["dark"],
    )
    ax_e.legend(loc="upper right", bbox_to_anchor=(1.0, 0.80), frameon=False, fontsize=7.3)
    ax_e.spines["top"].set_visible(False); ax_e.spines["right"].set_visible(False)
    ax_e.set_title(f"e  Clonal configurations vs. Dual MRD (WHO-HAEM5-adjusted)", loc="left", fontsize=10.0, fontweight="bold", pad=12)

    # ---- Panel f: SNV count vs clonal complexity adjusted for WHO-HAEM5 ----
    ax_f = fig.add_subplot(gs[2, 1])
    pt_who = pt_df[pt_df["WHO_HAEM5_Group"].isin(WHO_ORDER)].copy().reset_index(drop=True)
    x_w = pt_who["Total_SNVs_PyClone"].to_numpy(float)
    y_w = pt_who["Effective_Clusters"].to_numpy(float)
    z_cnv_w = pt_who["CNV_Gene_Calls"].to_numpy(float)
    Z_who = pd.get_dummies(pd.Categorical(pt_who["WHO_HAEM5_Group"], categories=WHO_ORDER), drop_first=True, dtype=float).to_numpy(float)
    Z_both = np.column_stack([Z_who, z_cnv_w])

    rho_w_un, p_w_un = stats.spearmanr(x_w, y_w)
    rho_w_who, p_w_who = partial_spearman_matrix(x_w, y_w, Z_who)
    rho_w_both, p_w_both = partial_spearman_matrix(x_w, y_w, Z_both)

    # Partial regression residuals removing WHO-HAEM5 subtype means
    A_who = np.column_stack([np.ones(len(pt_who)), Z_who])
    bx_w, *_ = np.linalg.lstsq(A_who, x_w, rcond=None)
    by_w, *_ = np.linalg.lstsq(A_who, y_w, rcond=None)
    res_x_w = x_w - A_who @ bx_w
    res_y_w = y_w - A_who @ by_w
    pt_who["SNV_WHO_Resid"] = res_x_w
    pt_who["EffClusters_WHO_Resid"] = res_y_w

    who_palette = {
        "High hyperdiploidy": PAL["vermilion"],
        "ETV6::RUNX1 fusion": PAL["navy"],
        "TCF3::PBX1 / KMT2A / BCR::ABL1": "#8491B4",
        "Other defined genetic abnormalities": PAL["sky"],
        "B-ALL, NOS": PAL["slate"],
    }
    for wg in WHO_ORDER:
        m_g = pt_who["WHO_HAEM5_Group"] == wg
        if m_g.any():
            ax_f.scatter(res_x_w[m_g], res_y_w[m_g], color=who_palette[wg], s=32, alpha=0.88, edgecolors="white", linewidths=0.45, label=wg, zorder=3)
    sl_f, ic_f = np.polyfit(res_x_w, res_y_w, 1)
    xf_g = np.linspace(float(res_x_w.min()), float(res_x_w.max()), 100)
    ax_f.plot(xf_g, ic_f + sl_f * xf_g, color=PAL["dark"], linestyle="--", lw=1.3, zorder=4)
    ax_f.axhline(0.0, color="#CBD5E1", lw=0.8, zorder=1)
    ax_f.axvline(0.0, color="#CBD5E1", lw=0.8, zorder=1)
    ax_f.text(
        0.04, 0.95,
        f"WHO-HAEM5 subtyped SNV+ (n = {len(pt_who)})\n"
        f"WHO-HAEM5-adj. partial ρ = {rho_w_who:.3f} ({fmt_p(p_w_who)})\n"
        f"WHO-HAEM5 + CNV-adj. ρ = {rho_w_both:.3f} ({fmt_p(p_w_both)})",
        transform=ax_f.transAxes, ha="left", va="top", fontsize=7.3, fontweight="bold", color=PAL["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.6),
    )
    ax_f.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=6.0, handletextpad=0.3, borderpad=0.3)
    ax_f.set_xlabel("WHO-HAEM5-adjusted SNV / InDel count residual", fontsize=8.6, fontweight="bold")
    ax_f.set_ylabel("WHO-HAEM5-adjusted exp(H) residual", fontsize=8.6, fontweight="bold")
    ax_f.spines["top"].set_visible(False); ax_f.spines["right"].set_visible(False)
    ax_f.set_title("f  SNV count vs. clonal complexity (WHO-HAEM5-adjusted)", loc="left", fontsize=9.8, fontweight="bold", pad=12)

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
        {"Metric": "Effective_Clusters_expH", "Scope": "All_SNV_pos_n64", "N": len(pt_df), "Unadjusted_Spearman_rho": rho_unadj, "Unadjusted_P": p_unadj, "Adjusted_Partial_rho": rho_part, "Adjusted_P": p_part, "Adjustment": "CNV_Gene_Calls"},
        {"Metric": "Subclone_Count", "Scope": "All_SNV_pos_n64", "N": len(pt_df), "Unadjusted_Spearman_rho": rho_sub_un, "Unadjusted_P": p_sub_un, "Adjusted_Partial_rho": rho_sub_pa, "Adjusted_P": p_sub_pa, "Adjustment": "CNV_Gene_Calls"},
        {"Metric": "Effective_Clusters_expH", "Scope": "WHO_Subtyped_SNV_pos", "N": len(pt_who), "Unadjusted_Spearman_rho": rho_w_un, "Unadjusted_P": p_w_un, "Adjusted_Partial_rho": rho_w_who, "Adjusted_P": p_w_who, "Adjustment": "WHO_HAEM5_Group"},
        {"Metric": "Effective_Clusters_expH", "Scope": "WHO_Subtyped_SNV_pos", "N": len(pt_who), "Unadjusted_Spearman_rho": rho_w_un, "Unadjusted_P": p_w_un, "Adjusted_Partial_rho": rho_w_both, "Adjusted_P": p_w_both, "Adjustment": "WHO_HAEM5_Group + CNV_Gene_Calls"},
    ])
    s3e_df = pd.DataFrame(e_rows)
    s3e_df["CMH_WHO_Stratified_Q"] = q_cmh_e
    s3e_df["CMH_WHO_Stratified_P"] = p_cmh_e
    s3e_df["Subtyped_Unadj_FFH_P"] = p_ffh_e

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "a_LowVAF_CCF_Tiers", "Panel a: Low-VAF (<0.05) vs >=0.05 variants across inferred CCF tiers (n=141)", s3a_df)
    write_sheet(wb, "b_Ablation_Metrics", f"Panel b: Paired complexity metrics before vs after VAF < 0.05 removal (n={n_pos_eval})", s3b_df)
    write_sheet(wb, "c_Random_Ablation_200p", f"Panel c: Patient-matched random ablation control (200 permutations; observed={obs_tot_chg}, one-sided {fmt_p(p_emp)})", s3c_df)
    write_sheet(wb, "d_SNV_Complexity_CNVadj", f"Panel d: SNV count vs clonal metrics before and after CNV-call adjustment (n={len(pt_df)})", pt_df)
    write_sheet(wb, "e_Configs_MRD_WHOadj", f"Panel e: Clonal configurations vs Day 46 Dual MRD adjusted for WHO-HAEM5 (n={len(mrd_who)}, CMH {fmt_p(p_cmh_e)})", s3e_df)
    write_sheet(wb, "f_SNV_Complexity_WHOadj", f"Panel f: SNV count vs exp(H) adjusted for WHO-HAEM5 (n={len(pt_who)}, partial rho={rho_w_who:.3f}, {fmt_p(p_w_who)})", pt_who)
    write_sheet(wb, "d_f_Correlation_Summary", "Panels d & f Summary: Unadjusted vs CNV/WHO-HAEM5-adjusted partial Spearman correlations", s3d_summary)
    wb.save(OUT_XLSX)

    print(f"OK: Fig. S3 PDF -> {OUT_PDF}")
    print(f"OK: SourceData  -> {OUT_XLSX}")
    print(f"[e] Configs vs Dual MRD (n={len(mrd_who)}): Subtyped FFH {fmt_p(p_ffh_e)} | WHO-HAEM5 CMH Q={q_cmh_e:.3f} (df={df_cmh_e}), {fmt_p(p_cmh_e)}")
    print(f"[f] SNV vs exp(H) (n={len(pt_who)}): Unadj rho={rho_w_un:.3f} ({fmt_p(p_w_un)}) | WHO-adj rho={rho_w_who:.3f} ({fmt_p(p_w_who)}) | WHO+CNV-adj rho={rho_w_both:.3f} ({fmt_p(p_w_both)})")


if __name__ == "__main__":
    main()
