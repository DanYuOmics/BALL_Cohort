#!/usr/bin/env python3
"""
code_nc184_nopho_vaf025_sensitivity.py
External sensitivity analysis in NOPHO ALL 2008 using VAF < 0.25 proxy
(non-equivalent to PyClone-VI purity/CNV-calibrated CCF < 0.85).
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE_DIR = Path("/data/BALL_processed/NC_revision_1st")
FINAL_ROOT = BASE_DIR / "finalized_NC_revision"
OUT_SRC_DIR = FINAL_ROOT / "source_data"
OUT_SRC_DIR.mkdir(parents=True, exist_ok=True)

NOPHO_XLSX = (
    BASE_DIR
    / "external_validation/01_NOPHO_ALL2008_Leukemia2025/NOPHO_ALL2008_Leukemia2025_MOESM2_SuppTables.xlsx"
)
MASTER_FIG3_XLSX = OUT_SRC_DIR / "SourceData_Fig3_Complete.xlsx"
AUDIT_TSV = OUT_SRC_DIR / "NOPHO_VAF025_Patient_Completeness_Audit.tsv"
BACKUP_TSV = OUT_SRC_DIR / "NOPHO_VAF025_Sensitivity_Summary.tsv"

SHEET_NAME = "NOPHO_VAF025_Sensitivity"
VAF_SUBCLONAL_CUTOFF = 0.25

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
    if tab.ndim != 2 or int(tab.sum()) == 0:
        return np.nan, np.nan
    tab = tab[tab.sum(axis=1) > 0, :]
    tab = tab[:, tab.sum(axis=0) > 0]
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


def find_col(columns, candidates):
    for cand in candidates:
        for col in columns:
            if cand in str(col).lower():
                return col
    return None


def append_sheet_last(wb: openpyxl.Workbook, sheet_name: str, title_text: str, df_in: pd.DataFrame) -> None:
    sname = sheet_name[:31]
    if sname in wb.sheetnames:
        del wb[sname]
    ws = wb.create_sheet(title=sname)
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
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 54)


def main() -> None:
    if not NOPHO_XLSX.is_file():
        raise FileNotFoundError(f"Missing NOPHO workbook: {NOPHO_XLSX}")

    clin = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable1_response_groups", header=5)
    clin.columns = [str(c).strip() for c in clin.columns]
    clin["pid"] = clin["Patient ID"].astype(str).str.strip()

    sw = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable3_SNV_InDel", skiprows=3)
    sp = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable17_SNV_InDel_panelseq", skiprows=3)
    sw["source_table"] = "SuppTable3_SNV_InDel"
    sp["source_table"] = "SuppTable17_SNV_InDel_panelseq"

    raw_sn = pd.concat([sw, sp], ignore_index=True)
    vcol = find_col(raw_sn.columns, ["allele fraction", "vaf"])
    if vcol is None:
        raise KeyError("Could not find VAF / allele fraction column in NOPHO SNV tables.")

    chr_col = find_col(raw_sn.columns, ["chromosome", "chr"])
    pos_col = find_col(raw_sn.columns, ["chromosomal position", "position", "pos"])
    ref_col = find_col(raw_sn.columns, ["reference allele", "ref"])
    alt_col = find_col(raw_sn.columns, ["alternative allele", "alt"])
    gene_col = find_col(raw_sn.columns, ["hgnc gene", "mutated gene", "gene"])

    raw_sn["pid"] = raw_sn["Patient ID"].astype(str).str.strip()
    raw_sn["vaf"] = pd.to_numeric(raw_sn[vcol], errors="coerce")
    raw_sn["vaf_evaluable"] = raw_sn["vaf"].notna()

    key_cols = [c for c in [chr_col, pos_col, ref_col, alt_col] if c is not None]
    if len(key_cols) >= 2:
        raw_sn["variant_key"] = raw_sn["pid"] + "|" + raw_sn[key_cols].astype(str).agg(":".join, axis=1)
    elif gene_col is not None:
        raw_sn["variant_key"] = raw_sn["pid"] + "|" + raw_sn[gene_col].astype(str)
    else:
        raw_sn["variant_key"] = raw_sn["pid"] + "|" + raw_sn.index.astype(str)

    n_raw_rows = len(raw_sn)
    overlap_pids = sorted(set(sw["Patient ID"].astype(str).str.strip()) & set(sp["Patient ID"].astype(str).str.strip()))
    dup_keys_mask = raw_sn.duplicated(subset=["variant_key"], keep="first")
    n_dup_key_rows = int(dup_keys_mask.sum())

    dedup_sn = raw_sn.loc[~dup_keys_mask].copy()
    eval_sn = dedup_sn[dedup_sn["vaf_evaluable"]].copy()

    pt_raw = raw_sn.groupby("pid").agg(
        raw_rows=("pid", "size"),
        raw_missing_vaf_rows=("vaf_evaluable", lambda s: int((~s).sum())),
    )
    pt_eval = eval_sn.groupby("pid").agg(
        evaluable_snv_dedup=("vaf", "count"),
        n_low_vaf_lt025=("vaf", lambda s: int((s < VAF_SUBCLONAL_CUTOFF).sum())),
        n_high_vaf_ge025=("vaf", lambda s: int((s >= VAF_SUBCLONAL_CUTOFF).sum())),
        frac_low_vaf_lt025=("vaf", lambda s: float((s < VAF_SUBCLONAL_CUTOFF).mean())),
        min_vaf=("vaf", "min"),
        median_vaf=("vaf", "median"),
    )

    pt_audit = (
        pt_raw.join(pt_eval, how="outer")
        .reset_index()
        .fillna({"raw_rows": 0, "raw_missing_vaf_rows": 0, "evaluable_snv_dedup": 0, "n_low_vaf_lt025": 0, "n_high_vaf_ge025": 0})
    )
    for col in ["raw_rows", "raw_missing_vaf_rows", "evaluable_snv_dedup", "n_low_vaf_lt025", "n_high_vaf_ge025"]:
        pt_audit[col] = pt_audit[col].astype(int)
    pt_audit["vaf_completeness"] = np.where(
        pt_audit["raw_rows"] > 0,
        (pt_audit["raw_rows"] - pt_audit["raw_missing_vaf_rows"]) / pt_audit["raw_rows"],
        np.nan,
    )
    pt_audit.to_csv(AUDIT_TSV, sep="\t", index=False)

    m_all = clin.merge(pt_audit, on="pid", how="left")
    m_eval = m_all[m_all["evaluable_snv_dedup"] > 0].copy()
    m_eval["vaf_group"] = np.select(
        [
            m_eval["n_low_vaf_lt025"] == 0,
            m_eval["n_low_vaf_lt025"] == 1,
            m_eval["n_low_vaf_lt025"] >= 2,
        ],
        [
            "No low-VAF variants",
            "One low-VAF variant",
            "Multiple low-VAF variants",
        ],
        default="Unknown",
    )

    tier_order = ["No low-VAF variants", "One low-VAF variant", "Multiple low-VAF variants"]
    endpoints = [
        ("Mid-induction response", "fast vs slow"),
        ("EOI response", "fast vs intermediate vs slow"),
        ("EOC MRD status", "negative vs positive"),
    ]

    summary_rows = []
    for col_name, levels_desc in endpoints:
        s = m_all[col_name].astype("string").str.strip()
        valid_clin = s.notna() & (~s.isin(["", "nan", "None", "NA", "nd", "ND", "unknown"]))
        n_clin_with_outcome = int(valid_clin.sum())
        n_missing_vaf_only = int((valid_clin & (m_all["raw_missing_vaf_rows"] > 0) & (m_all["evaluable_snv_dedup"] == 0)).sum())
        n_no_mut_record = int((valid_clin & m_all["raw_rows"].isna()).sum())

        sub = m_eval[m_eval[col_name].astype("string").str.strip().isin(s[valid_clin].unique().tolist())].copy()
        sub["_y"] = sub[col_name].astype("string").str.strip()
        levels = sorted(sub["_y"].unique().tolist())

        ct = pd.crosstab(sub["vaf_group"], sub["_y"]).reindex(index=tier_order, columns=levels, fill_value=0)
        chi2_val, p_chi2, _, _ = stats.chi2_contingency(ct.values)
        p_ffh, cramers_v = exact_mc_rxc_ffh(ct.values, n_sim=50000, seed=42)
        ct_str = " | ".join([f"{r}: " + ",".join([f"{c}={int(ct.loc[r, c])}" for c in levels]) for r in tier_order])

        grps = [sub.loc[sub["_y"] == lv] for lv in levels]
        cont_summary, cont_pvals = {}, {}
        for met in ["evaluable_snv_dedup", "n_low_vaf_lt025", "frac_low_vaf_lt025"]:
            arrs = [g[met].dropna().values for g in grps]
            if len(arrs) == 2:
                _, pv = stats.mannwhitneyu(arrs[0], arrs[1], alternative="two-sided")
                test_lbl = "MWU"
            else:
                _, pv = stats.kruskal(*arrs)
                test_lbl = "KW"
            cont_summary[met] = f"{test_lbl} medians: " + "; ".join([f"{lv}={np.median(a):.3f}" for lv, a in zip(levels, arrs)])
            cont_pvals[met] = float(pv)

        summary_rows.append({
            "Cohort": "NOPHO ALL 2008 (external sensitivity only)",
            "Subset_Scope": "Mutation-record-positive & VAF-evaluable subset",
            "Endpoint": col_name,
            "Levels": levels_desc,
            "Clinical_Outcome_N_Total": n_clin_with_outcome,
            "Excluded_No_Mut_Record": n_no_mut_record,
            "Excluded_Missing_VAF_Only": n_missing_vaf_only,
            "Evaluable_N": int(len(sub)),
            "Overlap_Patients_Supp3_Supp17": len(overlap_pids),
            "Raw_SNV_Rows": n_raw_rows,
            "Dedup_Removed_Rows": n_dup_key_rows,
            "Proxy_Definition": "VAF < 0.25 count tiers (uncalibrated; non-equivalent to PyClone-VI CCF < 0.85)",
            "Tier_Counts": ct_str,
            "Primary_Exact_MC_FFH_P": float(p_ffh),
            "Cramers_V": float(cramers_v),
            "Chi2_Reference_P": float(p_chi2),
            "evaluable_snv_Summary": cont_summary["evaluable_snv_dedup"],
            "evaluable_snv_P": cont_pvals["evaluable_snv_dedup"],
            "n_low_vaf_Summary": cont_summary["n_low_vaf_lt025"],
            "n_low_vaf_P": cont_pvals["n_low_vaf_lt025"],
            "frac_low_vaf_Summary": cont_summary["frac_low_vaf_lt025"],
            "frac_low_vaf_P": cont_pvals["frac_low_vaf_lt025"],
        })

    out_df = pd.DataFrame(summary_rows)
    p_cols = ["Primary_Exact_MC_FFH_P", "evaluable_snv_P", "n_low_vaf_P", "frac_low_vaf_P"]
    flat_q = bh_fdr(out_df[p_cols].values.ravel()).reshape(out_df[p_cols].shape)
    out_df["FFH_BH_FDR_Family12"] = flat_q[:, 0]
    out_df["evaluable_snv_BH_FDR_Family12"] = flat_q[:, 1]
    out_df["n_low_vaf_BH_FDR_Family12"] = flat_q[:, 2]
    out_df["frac_low_vaf_BH_FDR_Family12"] = flat_q[:, 3]

    out_df.to_csv(BACKUP_TSV, sep="\t", index=False)

    wb = openpyxl.load_workbook(MASTER_FIG3_XLSX) if MASTER_FIG3_XLSX.is_file() else openpyxl.Workbook()
    if len(wb.sheetnames) == 1 and wb.sheetnames[0] == "Sheet":
        wb.remove(wb.active)

    title = (
        "Supplementary Sensitivity Table: NOPHO ALL 2008 VAF < 0.25 Mutation Heterogeneity "
        "(Deduplicated, Non-Equivalent to PyClone-VI CCF < 0.85)"
    )
    append_sheet_last(wb, SHEET_NAME, title, out_df)
    wb.save(MASTER_FIG3_XLSX)

    print(f"OK: Patient completeness audit -> {AUDIT_TSV}")
    print(f"OK: Appended last sheet '{SHEET_NAME}' -> {MASTER_FIG3_XLSX}")
    print(f"Overlap patients={len(overlap_pids)} | raw_rows={n_raw_rows} | dedup_removed={n_dup_key_rows}")
    print(out_df[["Endpoint", "Evaluable_N", "Primary_Exact_MC_FFH_P", "FFH_BH_FDR_Family12", "n_low_vaf_P", "frac_low_vaf_P"]].to_string(index=False))


if __name__ == "__main__":
    main()
