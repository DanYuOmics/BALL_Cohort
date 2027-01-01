#!/usr/bin/env python3
"""
Step 3 (code_nc17): Data-Driven Estimated Tumor Purity for Panel_87 Discovery Cohort
Combines two orthogonal genomic estimators from finalized somatic variants (panel_somatic_variants_final_qc.tsv)
and filtered CNV segments (panel_87_cnv_filtered_truth.tsv):
1. Clonal Diploid Heterozygous SNV VAF Estimator:
   - Uses clean somatic SNVs (excluding indels and flagged artifacts) mapped onto diploid-neutral regions.
   - Restricts to heterozygous diploid VAF range (0.12 <= VAF <= 0.55) to avoid unverified CN-LOH assumptions,
     and infers purity = clip(2 * VAF_clonal, 0.25, 0.98).
2. Broad CNV Amplitude Estimator (probe-weighted median across autosomal single-copy gains/losses):
   - Gain (CN=3, 0.28 <= log2_adj <= 0.65, probes >= 5): purity = 2 * (2^log2_adj - 1)
   - Loss (CN=1, -0.95 <= log2_adj <= -0.32, probes >= 5): purity = 2 * (1 - 2^log2_adj)
3. Cohort-Median Fallback (for genomically silent cases lacking both clonal SNVs and CNVs).
"""

import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT_DIR = "/data/BALL_processed/NC_revision_1st"
PANEL_TRUTH_PATH = os.path.join(OUT_DIR, "panel_87_cnv_filtered_truth.tsv")
VAR_PYCLONE_PATH = os.path.join(OUT_DIR, "panel_somatic_variants_final_qc.tsv")

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def is_snv(ref: str, alt: str) -> bool:
    """Return True strictly for single-nucleotide substitutions (exclude indels/MNVs)."""
    r = str(ref).strip().upper()
    a = str(alt).strip().upper()
    return len(r) == 1 and len(a) == 1 and r in {"A", "C", "G", "T"} and a in {"A", "C", "G", "T"}


def estimate_cnv_purity(s_segs: pd.DataFrame) -> float:
    """
    Estimate tumor purity via probe-weighted median across reliable autosomal
    single-copy gains (0.28 <= log2_adj <= 0.65, probes >= 5) or
    hemizygous losses (-0.95 <= log2_adj <= -0.32, probes >= 5).
    """
    if s_segs.empty:
        return np.nan

    auto = s_segs[(s_segs["chromosome"].isin(AUTOSOMES)) & (s_segs["probes"] >= 5)].copy()
    if auto.empty:
        return np.nan

    cand_purities = []
    gains = auto[(auto["log2_adj"] >= 0.28) & (auto["log2_adj"] <= 0.65)]
    for _, r in gains.iterrows():
        p_est = 2.0 * ((2.0 ** float(r["log2_adj"])) - 1.0)
        if 0.25 <= p_est <= 0.98:
            cand_purities.append((p_est, int(r["probes"])))

    losses = auto[(auto["log2_adj"] >= -0.95) & (auto["log2_adj"] <= -0.32)]
    for _, r in losses.iterrows():
        p_est = 2.0 * (1.0 - (2.0 ** float(r["log2_adj"])))
        if 0.25 <= p_est <= 0.98:
            cand_purities.append((p_est, int(r["probes"])))

    if not cand_purities:
        return np.nan

    vals = np.array([x[0] for x in cand_purities])
    weights = np.array([x[1] for x in cand_purities], dtype=float)
    order = np.argsort(vals)
    vals, weights = vals[order], weights[order]
    cum_w = np.cumsum(weights)
    idx = min(int(np.searchsorted(cum_w, 0.50 * np.sum(weights))), len(vals) - 1)
    return float(np.clip(vals[idx], 0.25, 0.98))


def save_formatted_excel(sheets: dict, out_path: str):
    """Export DataFrames into a styled Excel workbook with deep navy title banner and zebra striping."""
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    title_fill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    header_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    zebra_fill = PatternFill(start_color="F9FAFC", end_color="F9FAFC", fill_type="solid")
    thin_side = Side(style="thin", color="D3D3D3")
    cell_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)

    for sheet_title, (banner_text, df) in sheets.items():
        ws = wb.create_sheet(title=sheet_title[:31])
        ncols = max(1, len(df.columns))

        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
        t_cell = ws.cell(row=1, column=1, value=banner_text)
        t_cell.font = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
        t_cell.fill = title_fill
        t_cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)
        ws.row_dimensions[1].height = 26

        for c_idx, col_name in enumerate(df.columns, start=1):
            h_cell = ws.cell(row=2, column=c_idx, value=col_name)
            h_cell.font = Font(name="Calibri", size=10, bold=True, color="1B365D")
            h_cell.fill = header_fill
            h_cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            h_cell.border = cell_border
        ws.row_dimensions[2].height = 22

        for r_idx, row in enumerate(df.itertuples(index=False), start=3):
            is_zebra = (r_idx % 2 == 0)
            for c_idx, val in enumerate(row, start=1):
                cell = ws.cell(row=r_idx, column=c_idx, value=val)
                cell.font = Font(name="Calibri", size=10, color="000000")
                cell.border = cell_border
                if is_zebra:
                    cell.fill = zebra_fill
                if isinstance(val, float) and not np.isnan(val):
                    cell.number_format = "0.0000" if abs(val) < 1 else "#,##0.00"
                    cell.alignment = Alignment(horizontal="right", vertical="center")
                elif isinstance(val, int):
                    cell.number_format = "#,##0"
                    cell.alignment = Alignment(horizontal="right", vertical="center")
                else:
                    cell.alignment = Alignment(horizontal="left", vertical="center")

        ws.freeze_panes = "A3"
        ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df) + 2}"

        for c_idx, col_name in enumerate(df.columns, start=1):
            max_len = len(str(col_name))
            for r_idx in range(3, min(len(df) + 3, 200)):
                val_str = str(ws.cell(row=r_idx, column=c_idx).value or "")
                max_len = max(max_len, len(val_str))
            ws.column_dimensions[get_column_letter(c_idx)].width = min(max_len + 4, 42)

    wb.save(out_path)


def main():
    panel_segs = pd.read_csv(PANEL_TRUTH_PATH, sep="\t")
    all_samples = sorted(panel_segs["Sample_ID"].unique())

    vdf = pd.read_csv(VAR_PYCLONE_PATH, sep="\t")
    if "Artifact_Review_Flag" in vdf.columns:
        vdf = vdf[vdf["Artifact_Review_Flag"] == "Clean"].copy()

    vdf["_vaf"] = pd.to_numeric(vdf["Tumor_VAF"], errors="coerce")
    vdf["_depth"] = pd.to_numeric(vdf["Tumor_DP"], errors="coerce")

    segs_by_sample = {sid: df for sid, df in panel_segs.groupby("Sample_ID")}
    vars_by_sample = {str(sid): df for sid, df in vdf.groupby("Patient_ID")}

    records = []
    for sid in all_samples:
        s_segs = segs_by_sample.get(sid, pd.DataFrame())
        s_vars = vars_by_sample.get(sid, pd.DataFrame())

        diploid_snv_vafs = []
        total_snvs = 0
        if not s_vars.empty:
            for _, vr in s_vars.iterrows():
                chrom = str(vr["Chr"])
                if not chrom.startswith("chr"):
                    chrom = "chr" + chrom
                if chrom not in AUTOSOMES:
                    continue
                if not is_snv(vr["Ref"], vr["Alt"]):
                    continue
                total_snvs += 1
                vaf = float(vr["_vaf"])
                depth = float(vr["_depth"])
                # Restrict strictly to heterozygous diploid VAF range (0.12 <= VAF <= 0.55)
                if np.isnan(vaf) or vaf < 0.12 or vaf > 0.55 or depth < 50:
                    continue

                pos = int(vr["Start"])
                alt_hit = s_segs[
                    (s_segs["chromosome"] == chrom) &
                    (s_segs["start"] <= pos) &
                    (s_segs["end"] >= pos) &
                    (s_segs["CN_State"] != s_segs["Neutral_CN"])
                ] if not s_segs.empty else pd.DataFrame()

                if len(alt_hit) == 0:
                    diploid_snv_vafs.append(vaf)

        snv_purity = np.nan
        rep_diploid_vaf = np.nan
        if len(diploid_snv_vafs) > 0:
            v_arr = np.sort(np.array(diploid_snv_vafs))
            rep_diploid_vaf = float(v_arr[-1]) if len(v_arr) < 4 else float(np.percentile(v_arr, 85))
            snv_purity = float(np.clip(2.0 * rep_diploid_vaf, 0.25, 0.98))

        cnv_purity = estimate_cnv_purity(s_segs)

        records.append({
            "Sample_ID": sid,
            "Total_Autosomal_SNVs": total_snvs,
            "Diploid_Clonal_SNVs_Used": len(diploid_snv_vafs),
            "Representative_Diploid_VAF": round(rep_diploid_vaf, 4) if not np.isnan(rep_diploid_vaf) else np.nan,
            "SNV_Estimated_Purity": round(snv_purity, 4) if not np.isnan(snv_purity) else np.nan,
            "CNV_Estimated_Purity": round(cnv_purity, 4) if not np.isnan(cnv_purity) else np.nan,
        })

    res_df = pd.DataFrame(records)

    measured_vals = []
    for _, r in res_df.iterrows():
        if not np.isnan(r["SNV_Estimated_Purity"]):
            measured_vals.append(r["SNV_Estimated_Purity"])
        elif not np.isnan(r["CNV_Estimated_Purity"]):
            measured_vals.append(r["CNV_Estimated_Purity"])
    cohort_med_purity = round(float(np.median(measured_vals)), 4) if measured_vals else 0.80

    est_purities = []
    methods = []
    for _, r in res_df.iterrows():
        sp = r["SNV_Estimated_Purity"]
        cp = r["CNV_Estimated_Purity"]
        if not np.isnan(sp) and not np.isnan(cp):
            if sp < 0.50 and cp > sp + 0.15:
                est_purities.append(cp)
                methods.append("CNV_Amplitude_Anchored (Subclonal_SNV_Only)")
            else:
                est_purities.append(sp)
                methods.append("SNV_Diploid_Clonal")
        elif not np.isnan(sp):
            est_purities.append(sp)
            methods.append("SNV_Diploid_Clonal")
        elif not np.isnan(cp):
            est_purities.append(cp)
            methods.append("CNV_Amplitude")
        else:
            est_purities.append(cohort_med_purity)
            methods.append("Cohort_Median_Fallback")

    res_df["Estimated_Tumor_Purity"] = est_purities
    res_df["Purity_Estimation_Method"] = methods

    print("\n=== Estimated Tumor Purity Summary (Panel_87 Discovery Cohort) ===")
    print(f"  Cohort Median Purity: {res_df['Estimated_Tumor_Purity'].median():.4f} "
          f"(IQR: {res_df['Estimated_Tumor_Purity'].quantile(0.25):.4f} - {res_df['Estimated_Tumor_Purity'].quantile(0.75):.4f}, "
          f"Range: {res_df['Estimated_Tumor_Purity'].min():.4f} - {res_df['Estimated_Tumor_Purity'].max():.4f})")
    print("  Estimation Method Breakdown:")
    for m, cnt in res_df["Purity_Estimation_Method"].value_counts().items():
        print(f"    {m}: {cnt}/87 ({100.0*cnt/87:.1f}%)")

    both_valid = res_df.dropna(subset=["SNV_Estimated_Purity", "CNV_Estimated_Purity"])
    if len(both_valid) >= 5:
        r_sp, p_sp = spearmanr(both_valid["SNV_Estimated_Purity"], both_valid["CNV_Estimated_Purity"])
        mae = np.mean(np.abs(both_valid["SNV_Estimated_Purity"] - both_valid["CNV_Estimated_Purity"]))
        print(f"  Orthogonal Cross-Check (Samples with both SNV & CNV estimates, n={len(both_valid)}):")
        print(f"    Spearman r = {r_sp:.4f} (P = {p_sp:.3e}), Mean Absolute Difference = {mae:.4f}")

    disp_cols = ["Sample_ID", "SNV_Estimated_Purity", "CNV_Estimated_Purity", "Estimated_Tumor_Purity", "Purity_Estimation_Method"]
    print("\n=== Top 10 Lowest Estimated Tumor Purity Samples ===")
    print(res_df.sort_values("Estimated_Tumor_Purity", ascending=True)[disp_cols].head(10).to_string(index=False))

    print("\n=== Top 10 Highest Estimated Tumor Purity Samples ===")
    print(res_df.sort_values("Estimated_Tumor_Purity", ascending=False)[disp_cols].head(10).to_string(index=False))

    tsv_out = os.path.join(OUT_DIR, "panel_87_tumor_purity.tsv")
    res_df.to_csv(tsv_out, sep="\t", index=False)

    xlsx_out = os.path.join(OUT_DIR, "Panel87_Tumor_Purity_Estimation.xlsx")
    save_formatted_excel({
        "Panel87_Tumor_Purity": ("Panel_87 Discovery Cohort Estimated Tumor Purity (SNV + CNV Joint Model)", res_df),
    }, xlsx_out)

    print(f"\nSaved outputs:")
    print(f"  1. {tsv_out}")
    print(f"  2. {xlsx_out}")


if __name__ == "__main__":
    main()
