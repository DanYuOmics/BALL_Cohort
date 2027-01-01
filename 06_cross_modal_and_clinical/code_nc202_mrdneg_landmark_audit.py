#!/usr/bin/env python3
"""
code_nc202_mrdneg_landmark_audit.py
Day 46 landmark residual-risk audit restricted to strict Dual MRD-negative patients.

Computes:
  1. Subset event-count audit (All MRD-neg, Panel87, scRNA52, Paired42) and
     Blina/HSCT timing relative to the Day 46 landmark and EFS events.
  2. Two-tier feature screening:
       - Priority: Panel_SNV_Neg (locked to panel_somatic_variants_final_qc.tsv), B_BAALC_Mean
       - Exploratory: remaining locked Fig. 2-5 features
     Endpoints: Landmark EFS (Cox PH; EFS_Month - 46/30.4375), Event, Relapse,
     and descriptive Blina_or_HSCT exposure.
  3. Both within-tier and unified all-feature BH-FDR per endpoint.

Code annotations are written in English for journal submission reproducibility.
"""

from __future__ import annotations

import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

try:
    from lifelines import CoxPHFitter
    HAS_LIFELINES = True
except ImportError:
    HAS_LIFELINES = False

warnings.filterwarnings("ignore", category=RuntimeWarning)

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 20261229_with_tx_timeline.xlsx")
PANEL_QC_TSV = os.path.join(BASE_DIR, "panel_somatic_variants_final_qc.tsv")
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
OUT_XLSX = os.path.join(OUT_SRC_DIR, "Fig6_MRDneg_Landmark_Audit.xlsx")

DAYS_PER_MONTH = 30.4375
LANDMARK_MONTHS = 46.0 / DAYS_PER_MONTH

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
    """Benjamini-Hochberg FDR adjustment."""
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


def load_cohort() -> pd.DataFrame:
    """Load full cohort with locked Panel_SNV_Pos (final QC) and full denominators."""
    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    assert clin["Patient_ID"].is_unique

    df = pd.DataFrame({"Patient_ID": clin["Patient_ID"]})
    df["Gene_Panel_Y"] = (clin["Gene_Panel"].astype(str).str.strip() == "Y").astype(int)
    df["scRNA_Y"] = (clin["scRNA-Seq"].astype(str).str.strip() == "Y").astype(int)
    df["Paired42_Y"] = ((df["Gene_Panel_Y"] == 1) & (df["scRNA_Y"] == 1)).astype(int)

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
    df["Event_bin"] = clin["Event"].astype(str).str.strip().map({"1": 1.0, "0": 0.0, "1.0": 1.0, "0.0": 0.0})
    df["EFS_Month"] = pd.to_numeric(clin["EFS_Month"], errors="coerce")
    df["Landmark_EFS_Month"] = df["EFS_Month"] - LANDMARK_MONTHS

    # Locked Panel_SNV_Pos from final QC somatic variants (consistent with Fig. 2-3)
    qc = pd.read_csv(PANEL_QC_TSV, sep="\t")
    qc_ids = set(qc["Patient_ID"].astype(str).str.strip())
    df["Panel_SNV_Pos"] = np.where(df["Gene_Panel_Y"] == 1, df["Patient_ID"].isin(qc_ids).astype(float), np.nan)
    df["Panel_SNV_Neg"] = np.where(df["Gene_Panel_Y"] == 1, (~df["Patient_ID"].isin(qc_ids)).astype(float), np.nan)

    # Panel87 PyClone scan counts
    scan = pd.read_csv(PANEL87_SCAN, sep="\t")
    scan["Patient_ID"] = scan["Sample_ID"].astype(str).str.strip()
    scan = scan.rename(columns={"Somatic_SNV_Count": "Total_SNV_Count", "Subclonal_SNV_Count": "Subclonal_Mut_Count"})
    df = df.merge(scan[["Patient_ID", "Total_SNV_Count", "Subclonal_Mut_Count"]], on="Patient_ID", how="left", validate="one_to_one")

    # Strict Low-VAF count
    muts = pd.read_csv(PANEL87_MUTS, sep="\t")
    muts["Patient_ID"] = muts["sample_id"].astype(str).str.strip()
    muts["vaf"] = pd.to_numeric(muts["vaf"], errors="coerce")
    muts_all_ids = set(muts["Patient_ID"])
    lv = muts[muts["vaf"] < 0.05].groupby("Patient_ID").size().rename("LowVAF_Mut_Count").reset_index()
    df = df.merge(lv, on="Patient_ID", how="left", validate="one_to_one")
    valid_zero_lv = (df["Total_SNV_Count"] == 0) | ((df["Total_SNV_Count"] > 0) & df["Patient_ID"].isin(muts_all_ids))
    df.loc[valid_zero_lv & df["LowVAF_Mut_Count"].isna(), "LowVAF_Mut_Count"] = 0.0

    # exp(H) for Mut+64
    p64 = pd.read_csv(PANEL64_METRICS, sep="\t")
    p64["Patient_ID"] = p64["Sample_ID"].astype(str).str.strip()
    p64["Effective_Cluster_Num_expH"] = np.exp(pd.to_numeric(p64["Shannon_Index"], errors="coerce"))
    df = df.merge(p64[["Patient_ID", "Effective_Cluster_Num_expH"]], on="Patient_ID", how="left", validate="one_to_one")

    # Full Master52 & BAALC52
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

    # Paired42 Cytoband_Count & Fig. 5 G2M/S scores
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


def fmt_med_iqr(arr: np.ndarray) -> str:
    return f"{np.median(arr):.3f} [{np.percentile(arr, 25):.3f}-{np.percentile(arr, 75):.3f}]"


def test_binary(df: pd.DataFrame, feat: str, y_col: str, is_bin: bool) -> dict:
    s = df[[feat, y_col]].apply(pd.to_numeric, errors="coerce").dropna()
    n, ev = len(s), int(s[y_col].sum()) if len(s) > 0 else 0
    res = {"N": n, "Events": ev, "Primary_Test": "", "Effect_Type": "", "Effect": np.nan,
           "CI_Low": np.nan, "CI_High": np.nan, "Pos_Median_IQR": "", "Neg_Median_IQR": "",
           "Nominal_P": np.nan, "Status": "OK"}
    if n < 10 or ev < 2 or (n - ev) < 2 or s[feat].nunique() < 2:
        res["Status"] = "Insufficient_Events_or_N"
        return res
    if is_bin:
        a = int(((s[feat] == 1) & (s[y_col] == 1)).sum())
        b = int(((s[feat] == 1) & (s[y_col] == 0)).sum())
        c = int(((s[feat] == 0) & (s[y_col] == 1)).sum())
        d = int(((s[feat] == 0) & (s[y_col] == 0)).sum())
        _, p_fish = stats.fisher_exact([[a, b], [c, d]])
        aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if min(a, b, c, d) == 0 else (a, b, c, d)
        or_val = (aa * dd) / (bb * cc)
        se = np.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
        res.update({"Primary_Test": "Fisher_Exact", "Effect_Type": "OR (1 vs 0)", "Effect": float(or_val),
                    "CI_Low": float(np.exp(np.log(or_val) - 1.96 * se)),
                    "CI_High": float(np.exp(np.log(or_val) + 1.96 * se)),
                    "Pos_Median_IQR": f"{a}/{a+b}", "Neg_Median_IQR": f"{c}/{c+d}",
                    "Nominal_P": float(p_fish), "Status": "Haldane" if min(a, b, c, d) == 0 else "OK"})
        return res
    g1 = s.loc[s[y_col] == 1, feat].to_numpy(float)
    g0 = s.loc[s[y_col] == 0, feat].to_numpy(float)
    u, p_mwu = stats.mannwhitneyu(g1, g0, alternative="two-sided")
    rb = 2.0 * u / (len(g1) * len(g0)) - 1.0
    res.update({"Primary_Test": "MannWhitneyU", "Effect_Type": "rank-biserial r", "Effect": float(rb),
                "Pos_Median_IQR": fmt_med_iqr(g1), "Neg_Median_IQR": fmt_med_iqr(g0), "Nominal_P": float(p_mwu)})
    return res


def test_landmark_cox(df: pd.DataFrame, feat: str, is_bin: bool) -> dict:
    s = df[[feat, "Landmark_EFS_Month", "Event_bin"]].apply(pd.to_numeric, errors="coerce").dropna()
    s = s[s["Landmark_EFS_Month"] > 0]
    n, ev = len(s), int(s["Event_bin"].sum()) if len(s) > 0 else 0
    res = {"N": n, "Events": ev, "Primary_Test": "Landmark_CoxPH",
           "Effect_Type": "HR (1 vs 0)" if is_bin else "HR_per_1SD",
           "Effect": np.nan, "CI_Low": np.nan, "CI_High": np.nan,
           "Pos_Median_IQR": "", "Neg_Median_IQR": "", "Nominal_P": np.nan, "Status": "OK"}
    if not HAS_LIFELINES:
        res["Status"] = "lifelines_missing"
        return res
    if n < 10 or ev < 2 or s[feat].nunique() < 2:
        res["Status"] = "Insufficient_Events_or_N"
        return res
    x = s[feat].to_numpy(float) if is_bin else ((s[feat] - s[feat].mean()) / s[feat].std(ddof=0)).to_numpy(float)
    try:
        cph = CoxPHFitter(penalizer=0.0)
        cph.fit(pd.DataFrame({"T": s["Landmark_EFS_Month"].to_numpy(float), "E": s["Event_bin"].to_numpy(float), "x": x}),
                duration_col="T", event_col="E")
        row = cph.summary.loc["x"]
        if not np.isfinite(row["se(coef)"]) or row["se(coef)"] > 5.0:
            res["Status"] = "Unstable_SE"
        else:
            res.update({"Effect": float(row["exp(coef)"]), "CI_Low": float(row["exp(coef) lower 95%"]),
                        "CI_High": float(row["exp(coef) upper 95%"]), "Nominal_P": float(row["p"]),
                        "Status": "LowEvents_Caution" if ev < 5 else "OK"})
    except Exception:
        res["Status"] = "Cox_NonConvergent"
    return res


def main() -> None:
    full = load_cohort()
    mrd_neg_raw = full[full["Dual_MRD_bin"] == 0.0].copy()
    excluded = mrd_neg_raw[mrd_neg_raw["EFS_Month"].isna() | mrd_neg_raw["Event_bin"].isna() | (mrd_neg_raw["EFS_Month"] <= LANDMARK_MONTHS)]
    mrd_neg = mrd_neg_raw[mrd_neg_raw["EFS_Month"].notna() & mrd_neg_raw["Event_bin"].notna() & (mrd_neg_raw["EFS_Month"] > LANDMARK_MONTHS)].copy()

    # 1. Subset event-count audit table
    subset_rows = []
    for label, sub in [
        ("All Day46 MRD-neg (landmark evaluable)", mrd_neg),
        ("Panel87 ∩ Day46 MRD-neg", mrd_neg[mrd_neg["Gene_Panel_Y"] == 1]),
        ("scRNA52 ∩ Day46 MRD-neg", mrd_neg[mrd_neg["scRNA_Y"] == 1]),
        ("Paired42 ∩ Day46 MRD-neg", mrd_neg[mrd_neg["Paired42_Y"] == 1]),
    ]:
        subset_rows.append({
            "Cohort": label,
            "N": int(len(sub)),
            "EFS_Events": int((sub["Event_bin"] == 1.0).sum()),
            "Relapses": int((sub["Relapse_bin"] == 1.0).sum()),
            "Blina_Yes": int((sub["Blina_bin"] == 1.0).sum()),
            "HSCT_Yes": int((sub["HSCT_bin"] == 1.0).sum()),
            "Blina_or_HSCT_Yes": int((sub["Blina_or_HSCT"] == 1.0).sum()),
        })
    subset_df = pd.DataFrame(subset_rows)

    # 2. Treatment timing audit relative to Day 46 landmark & EFS event
    tx_rows = []
    for tx, fcol, tcol in [("Blina", "Blina_bin", "Blina_Months_from_Dx"), ("HSCT", "HSCT_bin", "HSCT_Months_from_Dx")]:
        exp_df = mrd_neg[mrd_neg[fcol] == 1.0]
        has_t = exp_df[exp_df[tcol].notna()]
        ev1 = has_t[has_t["Event_bin"] == 1.0]
        tx_rows.append({
            "Treatment": tx,
            "Exposed_in_MRDneg": int(len(exp_df)),
            "Missing_Date": int(len(exp_df) - len(has_t)),
            "Pre_Day46": int((has_t[tcol] <= LANDMARK_MONTHS).sum()),
            "Post_Day46": int((has_t[tcol] > LANDMARK_MONTHS).sum()),
            "Event1_Tx_Before_Event": int((ev1[tcol] < ev1["EFS_Month"]).sum()),
            "Event1_Tx_At_or_After_Event": int((ev1[tcol] >= ev1["EFS_Month"]).sum()),
        })
    tx_df = pd.DataFrame(tx_rows)

    # 3. Feature testing inside landmark-evaluable MRD-negative cohort
    specs = [
        ("Priority", "Panel_SNV_Neg", "Panel SNV-negative (Panel87 QC)", True),
        ("Priority", "B_BAALC_Mean", "B-cell BAALC expression (52)", False),
        ("Exploratory", "Total_SNV_Count", "Total SNV count (Panel87)", False),
        ("Exploratory", "LowVAF_Mut_Count", "Low-VAF mutation count (Panel87)", False),
        ("Exploratory", "Cytoband_Count", "Cytoband CNV count (Paired42)", False),
        ("Exploratory", "Subclonal_Mut_Count", "Subclonal mutation count (Panel87)", False),
        ("Exploratory", "Effective_Cluster_Num_expH", "Effective cluster number exp(H) (Mut+)", False),
        ("Exploratory", "ProB_Blast_Pct_52", "Pro-B blast (%) (Master52)", False),
        ("Exploratory", "NaiveCM_T_Pct_52", "Naive/CM T-cell (%) (Master52)", False),
        ("Exploratory", "B_State_Shannon_Entropy_52", "B-state Shannon entropy (Master52)", False),
        ("Exploratory", "HSC_Prolif_G2MS", "HSC-like G2M/S score (Paired42)", False),
        ("Exploratory", "PreB_Prolif_G2MS", "Pre-B G2M/S score (Paired42)", False),
    ]
    rows = []
    for tier, col, lbl, is_bin in specs:
        for ep, y_col, mode in [
            ("Landmark_EFS", "Landmark_EFS_Month", "cox"),
            ("Event", "Event_bin", "binary"),
            ("Relapse", "Relapse_bin", "binary"),
            ("Blina_or_HSCT_desc", "Blina_or_HSCT", "binary"),
        ]:
            out = test_landmark_cox(mrd_neg, col, is_bin) if mode == "cox" else test_binary(mrd_neg, col, y_col, is_bin)
            rows.append({"Tier": tier, "Feature": lbl, "Endpoint": ep, **out})
    res_df = pd.DataFrame(rows)
    res_df["BH_FDR_WithinTier_EP"] = np.nan
    res_df["BH_FDR_All12_EP"] = np.nan
    for ep in res_df["Endpoint"].unique():
        ma = res_df["Endpoint"] == ep
        res_df.loc[ma, "BH_FDR_All12_EP"] = bh_fdr(res_df.loc[ma, "Nominal_P"].to_numpy(float))
        for tier in res_df["Tier"].unique():
            mt = ma & (res_df["Tier"] == tier)
            res_df.loc[mt, "BH_FDR_WithinTier_EP"] = bh_fdr(res_df.loc[mt, "Nominal_P"].to_numpy(float))

    ev1_ids = mrd_neg[mrd_neg["Event_bin"] == 1.0][
        ["Patient_ID", "Gene_Panel_Y", "scRNA_Y", "Panel_SNV_Neg", "B_BAALC_Mean",
         "EFS_Month", "Landmark_EFS_Month", "Relapse_bin", "Blina_bin", "Blina_Months_from_Dx", "HSCT_bin", "HSCT_Months_from_Dx"]
    ].copy()

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    write_sheet(wb, "Subset_Audit", f"Day 46 Dual MRD-Negative Subset Audit (raw={len(mrd_neg_raw)}, excluded={len(excluded)}, landmark={len(mrd_neg)})", subset_df)
    write_sheet(wb, "Tx_Timing_vs_Day46", "Blina & HSCT Timing Relative to Day 46 Landmark and EFS Event", tx_df)
    write_sheet(wb, "MRDneg_Results_All", "Residual Risk Screening in Day 46 Dual MRD-Negative Patients (12 Features x 4 Endpoints)", res_df)
    write_sheet(wb, "MRDneg_Event1_Patients", "Patient-Level Profile of EFS Event=1 Cases in Day 46 MRD-Negative Cohort", ev1_ids)
    wb.save(OUT_XLSX)

    print(f"Saved MRD-negative landmark audit -> {OUT_XLSX}")
    print(f"Raw strict Dual MRD-neg: {len(mrd_neg_raw)} | Excluded (missing EFS or <=46d): {len(excluded)} | Landmark evaluable: {len(mrd_neg)}")
    print("\n=== Subset Event Count Audit ===")
    print(subset_df.to_string(index=False))
    print("\n=== Treatment Timing vs Day 46 Landmark ===")
    print(tx_df.to_string(index=False))
    print("\n=== Event=1 Patients in MRD-neg Cohort ===")
    print(ev1_ids.to_string(index=False))

    sig = res_df[res_df["Nominal_P"] < 0.05].sort_values(["Endpoint", "Nominal_P"])
    print(f"\n=== ALL NOMINAL P < 0.05 HITS ({len(sig)}) ===")
    if sig.empty:
        print("  (none)")
    else:
        print(sig[["Tier", "Feature", "Endpoint", "N", "Events", "Primary_Test", "Effect_Type", "Effect", "Nominal_P", "BH_FDR_WithinTier_EP", "BH_FDR_All12_EP", "Status"]].to_string(index=False))


if __name__ == "__main__":
    main()
