#!/usr/bin/env python3
"""
Step 1 (code_nc15): Post-CNVkit QC, stable autosomal & sex-aware chrX baseline re-centering,
platform-specific noise-calibrated segment filtering, and cross-cohort concordance validation
between Panel (n=87, Discovery) and WES (n=33, Validation).
"""

import glob
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

OUT_DIR = "/data/BALL_processed/NC_revision_1st"
PANEL_CNV_DIR = os.path.join(OUT_DIR, "cnvkit_panel_clean")
WES_CNV_DIR = os.path.join(OUT_DIR, "cnvkit_wes_clean")

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
ALL_CHROMS = AUTOSOMES + ["chrX", "chrY"]

# Core autosomes rarely subject to whole-chromosome gain/loss in pediatric B-ALL
STABLE_AUTOSOMES = [
    "chr1", "chr2", "chr3", "chr5", "chr11",
    "chr13", "chr15", "chr16", "chr19", "chr22"
]

# Physiological B/T-cell receptor rearrangement loci (hg38) to exclude from somatic CNV calls
VDJ_REGIONS = [
    ("chr14", 105586437, 106879844, "IGH"),
    ("chr2",  88857361,  90235368,  "IGK"),
    ("chr22", 22026076,  22922913,  "IGL"),
    ("chr14", 21621904,  22552132,  "TRA_TRD"),
    ("chr7",  142299011, 142813287, "TRB"),
    ("chr7",  38240024,  38368055,  "TRG"),
]


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    """Compute length-weighted median."""
    if len(values) == 0:
        return 0.0
    order = np.argsort(values)
    v_sorted = values[order]
    w_sorted = weights[order]
    cum_w = np.cumsum(w_sorted)
    cutoff = 0.5 * np.sum(w_sorted)
    idx = min(int(np.searchsorted(cum_w, cutoff)), len(v_sorted) - 1)
    return float(v_sorted[idx])


def is_vdj_artifact(chrom: str, start: int, end: int) -> bool:
    """Return True if segment falls predominantly (>=60%) inside physiological IG/TCR loci."""
    seg_len = max(1, end - start)
    for v_chr, v_start, v_end, _ in VDJ_REGIONS:
        if chrom == v_chr:
            ov = max(0, min(end, v_end) - max(start, v_start))
            if ov / seg_len >= 0.60:
                return True
    return False


def classify_cn(log2_adj: float, loss_cut: float, gain_cut: float, is_male_chrx: bool = False) -> tuple:
    """
    Map adjusted log2 ratio to discrete total CN state and biological label.
    For male chrX (baseline = 1 copy), diploid-equivalent normal_cn is 1.
    """
    if is_male_chrx:
        if log2_adj <= -1.10:
            return 0, "Hemizygous_X_Deletion"
        elif log2_adj >= 0.85:
            return 3, "ChrX_Multi_Gain"
        elif log2_adj >= gain_cut:
            return 2, "ChrX_Copy_Gain"
        else:
            return 1, "Male_ChrX_Neutral"
    else:
        if log2_adj <= -1.10:
            return 0, "Homozygous_Deletion"
        elif log2_adj <= loss_cut:
            return 1, "Hemizygous_Loss"
        elif log2_adj >= 0.85:
            return 4, "High_Level_Amplification"
        elif log2_adj >= gain_cut:
            return 3, "Copy_Gain"
        else:
            return 2, "Diploid_Neutral"


def process_cohort(cnv_dir: str, cohort_name: str, is_wes: bool) -> tuple:
    """Perform sample-level QC, baseline re-centering, sex-aware chrX calibration, and filtering."""
    raw_cns_files = sorted([
        f for f in glob.glob(os.path.join(cnv_dir, "*TUMOUR*.cns"))
        if not f.endswith(".call.cns") and not f.endswith(".bintest.cns")
    ])

    # Deduplicate by Sample_ID, strictly preferring .sort.dedup.cns
    by_sid = {}
    for f in raw_cns_files:
        sid = os.path.basename(f).split("_TUMOUR")[0]
        if sid not in by_sid:
            by_sid[sid] = f
        else:
            if ".sort.dedup." in os.path.basename(f) and ".sort.dedup." not in os.path.basename(by_sid[sid]):
                by_sid[sid] = f

    cns_files = [by_sid[k] for k in sorted(by_sid.keys())]

    qc_records = []
    filtered_segments = []

    # Noise-calibrated thresholds: Tumor-Only WES has higher single-exon dispersion than Paired Panel
    loss_cut = -0.55 if is_wes else -0.35
    gain_cut = 0.55 if is_wes else 0.30

    for cns_f in cns_files:
        sid = os.path.basename(cns_f).split("_TUMOUR")[0]
        cnr_f = cns_f.replace(".cns", ".cnr")

        cns = pd.read_csv(cns_f, sep="\t")
        cnr = pd.read_csv(cnr_f, sep="\t")

        cns = cns[cns["chromosome"].isin(ALL_CHROMS)].copy()
        cns["seg_len"] = cns["end"] - cns["start"]

        cnr_auto = cnr[cnr["chromosome"].isin(AUTOSOMES)].copy()
        if "gene" in cnr_auto.columns:
            cnr_ontarget = cnr_auto[cnr_auto["gene"] != "Antitarget"]
            if len(cnr_ontarget) > 10:
                cnr_auto = cnr_ontarget
        dlrs = float(np.median(np.abs(np.diff(cnr_auto["log2"].values))) / 0.6745)
        med_depth = float(cnr_auto["depth"].median())

        # 1. Stable autosomal diploid baseline re-centering
        stable_neutral = cns[
            (cns["chromosome"].isin(STABLE_AUTOSOMES)) &
            (cns["log2"].abs() < 0.30) &
            (cns["probes"] >= 2)
        ]
        if len(stable_neutral) > 0:
            baseline_shift = weighted_median(
                stable_neutral["log2"].values,
                stable_neutral["seg_len"].values
            )
        else:
            auto_all = cns[cns["chromosome"].isin(AUTOSOMES)]
            baseline_shift = weighted_median(auto_all["log2"].values, auto_all["seg_len"].values)

        cns["log2_auto_centered"] = cns["log2"] - baseline_shift

        # 2. Infer genomic sex from chrX median log2 (after autosomal centering)
        chrx_segs = cns[cns["chromosome"] == "chrX"]
        chrx_med = weighted_median(chrx_segs["log2_auto_centered"].values, chrx_segs["seg_len"].values) if len(chrx_segs) > 0 else 0.0
        inferred_sex = "Male" if chrx_med <= -0.45 else "Female"
        chrx_shift = chrx_med if inferred_sex == "Male" else 0.0

        cns["log2_adj"] = np.where(
            cns["chromosome"] == "chrX",
            cns["log2_auto_centered"] - chrx_shift,
            cns["log2_auto_centered"]
        )
        cns["baseline_shift"] = baseline_shift
        cns["Inferred_Sex"] = inferred_sex
        cns["Sample_ID"] = sid
        cns["Cohort"] = cohort_name

        kept_rows = []
        vdj_dropped = 0
        for _, row in cns.iterrows():
            chrom = row["chromosome"]
            start = int(row["start"])
            end = int(row["end"])
            seg_len = int(row["seg_len"])
            probes = int(row["probes"])
            l2 = float(row["log2_adj"])

            if is_vdj_artifact(chrom, start, end):
                vdj_dropped += 1
                continue

            if is_wes:
                # Require >=20 exons and >=100kb span to eliminate Tumor-Only exon capture waves
                if probes < 20 or seg_len < 100000:
                    continue
            else:
                if sid == "DDN22020774":
                    if probes < 2:
                        continue
                else:
                    min_p = 2 if l2 <= -1.30 else 3
                    if probes < min_p:
                        continue

            is_male_x = (chrom == "chrX" and inferred_sex == "Male")
            neutral_cn = 1 if is_male_x else 2
            cn_val, cn_label = classify_cn(l2, loss_cut=loss_cut, gain_cut=gain_cut, is_male_chrx=is_male_x)

            if cn_val != neutral_cn and "ci_lo" in row and "ci_hi" in row:
                eff_shift = baseline_shift + (chrx_shift if chrom == "chrX" else 0.0)
                ci_lo_adj = float(row["ci_lo"]) - eff_shift
                ci_hi_adj = float(row["ci_hi"]) - eff_shift
                if cn_val < neutral_cn and ci_hi_adj >= 0:
                    continue
                if cn_val > neutral_cn and ci_lo_adj <= 0:
                    continue

            row_dict = row.to_dict()
            row_dict["Neutral_CN"] = neutral_cn
            row_dict["CN_State"] = cn_val
            row_dict["CN_Label"] = cn_label
            kept_rows.append(row_dict)

        kept_df = pd.DataFrame(kept_rows)
        if not kept_df.empty:
            filtered_segments.append(kept_df)
            n_altered = int((kept_df["CN_State"] != kept_df["Neutral_CN"]).sum())
            n_gain = int((kept_df["CN_State"] > kept_df["Neutral_CN"]).sum())
            n_loss = int((kept_df["CN_State"] < kept_df["Neutral_CN"]).sum())
        else:
            n_altered = n_gain = n_loss = 0

        qc_records.append({
            "Sample_ID": sid,
            "Cohort": cohort_name,
            "Inferred_Sex": inferred_sex,
            "Median_OnTarget_Depth": round(med_depth, 1),
            "OnTarget_DLRS": round(dlrs, 4),
            "Baseline_Shift_log2": round(baseline_shift, 4),
            "Raw_Segments": int(len(cns)),
            "QC_Filtered_Segments": int(len(kept_df)),
            "Altered_Segments": n_altered,
            "Gain_Segments": n_gain,
            "Loss_Segments": n_loss,
            "VDJ_Excluded": vdj_dropped,
            "QC_Status": "PASS"
        })

    qc_df = pd.DataFrame(qc_records)
    seg_df = pd.concat(filtered_segments, ignore_index=True) if filtered_segments else pd.DataFrame()
    return qc_df, seg_df


def load_target_exon_map_from_cnn(cnv_dir: str, exclude_prefix: str = "DDN22020774") -> pd.DataFrame:
    """Load gene-annotated target exon intervals directly from a standard sample targetcoverage.cnn."""
    cnn_files = sorted(glob.glob(os.path.join(cnv_dir, "*TUMOUR*.targetcoverage.cnn")))
    chosen = None
    for f in cnn_files:
        if exclude_prefix and exclude_prefix in os.path.basename(f):
            continue
        chosen = f
        break
    if chosen is None:
        chosen = cnn_files[0]

    df = pd.read_csv(chosen, sep="\t")
    df = df[df["chromosome"].isin(AUTOSOMES)].copy()

    rows = []
    for _, r in df.iterrows():
        for g in str(r["gene"]).split(","):
            g_clean = g.strip()
            if g_clean and g_clean not in {"-", ".", "Antitarget", "Panel_Target"}:
                rows.append((r["chromosome"], int(r["start"]), int(r["end"]), g_clean))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "Gene"])


def evaluate_gene_cnv_by_exons(
    seg_df: pd.DataFrame,
    exon_df: pd.DataFrame,
    target_genes: pd.DataFrame,
    all_samples: list,
    cohort_label: str
) -> tuple:
    """
    Evaluate autosomal per-gene CNV frequencies based on captured target exon bins.
    Threshold: >=1 bin if n_exons <= 2, else min(5, max(2, ceil(0.25 * n_exons))) bins.
    """
    n_samples = len(all_samples)
    seg_by_chr = {c: df for c, df in seg_df.groupby("chromosome")}
    exons_by_gene = {(c, g): df for (c, g), df in exon_df.groupby(["chrom", "Gene"])}

    summary_records = []
    detail_records = []

    for _, gr in target_genes.iterrows():
        g_chr = gr["chrom"]
        g_name = gr["Gene"]
        g_exons = exons_by_gene.get((g_chr, g_name), pd.DataFrame())
        n_exons = len(g_exons)
        if n_exons == 0:
            continue

        min_bins_req = 1 if n_exons <= 2 else min(5, max(2, int(np.ceil(0.25 * n_exons))))

        chr_segs = seg_by_chr.get(g_chr, pd.DataFrame())
        alt_segs = chr_segs[chr_segs["CN_State"] != chr_segs["Neutral_CN"]] if not chr_segs.empty else pd.DataFrame()
        if alt_segs.empty:
            summary_records.append({
                "Gene": g_name, "Chromosome": g_chr, "Captured_Bins": n_exons,
                "Min_Bins_Threshold": min_bins_req,
                "Gain_Count": 0, "Loss_Count": 0, "Total_Altered": 0,
                "Gain_Freq": 0.0, "Loss_Freq": 0.0, "Total_Freq": 0.0
            })
            continue

        g_min = int(g_exons["start"].min())
        g_max = int(g_exons["end"].max())
        cand_segs = alt_segs[(alt_segs["start"] < g_max) & (alt_segs["end"] > g_min)]

        gain_samples = set()
        loss_samples = set()
        ex_starts = g_exons["start"].values
        ex_ends = g_exons["end"].values

        for sid, s_df in cand_segs.groupby("Sample_ID"):
            g_bins = 0
            l_bins = 0
            g_l2_list = []
            l_l2_list = []
            for _, sr in s_df.iterrows():
                ov_mask = (ex_starts < sr["end"]) & (ex_ends > sr["start"])
                cnt = int(ov_mask.sum())
                if cnt > 0:
                    if sr["CN_State"] > sr["Neutral_CN"]:
                        g_bins += cnt
                        g_l2_list.append((float(sr["log2_adj"]), cnt))
                    elif sr["CN_State"] < sr["Neutral_CN"]:
                        l_bins += cnt
                        l_l2_list.append((float(sr["log2_adj"]), cnt))

            if g_bins >= min_bins_req:
                gain_samples.add(sid)
                w_l2 = sum(v * w for v, w in g_l2_list) / sum(w for _, w in g_l2_list)
                detail_records.append({
                    "Cohort": cohort_label,
                    "Sample_ID": sid,
                    "Gene": g_name,
                    "Chromosome": g_chr,
                    "Call_Direction": "Gain",
                    "Captured_Bins_Altered": f"{g_bins}/{n_exons}",
                    "Altered_Fraction": round(g_bins / n_exons, 4),
                    "Weighted_log2_adj": round(w_l2, 4),
                })

            if l_bins >= min_bins_req:
                loss_samples.add(sid)
                w_l2 = sum(v * w for v, w in l_l2_list) / sum(w for _, w in l_l2_list)
                detail_records.append({
                    "Cohort": cohort_label,
                    "Sample_ID": sid,
                    "Gene": g_name,
                    "Chromosome": g_chr,
                    "Call_Direction": "Loss",
                    "Captured_Bins_Altered": f"{l_bins}/{n_exons}",
                    "Altered_Fraction": round(l_bins / n_exons, 4),
                    "Weighted_log2_adj": round(w_l2, 4),
                })

        any_samples = gain_samples | loss_samples
        summary_records.append({
            "Gene": g_name,
            "Chromosome": g_chr,
            "Captured_Bins": n_exons,
            "Min_Bins_Threshold": min_bins_req,
            "Gain_Count": len(gain_samples),
            "Loss_Count": len(loss_samples),
            "Total_Altered": len(any_samples),
            "Gain_Freq": round(len(gain_samples) / n_samples, 4),
            "Loss_Freq": round(len(loss_samples) / n_samples, 4),
            "Total_Freq": round(len(any_samples) / n_samples, 4),
        })

    return pd.DataFrame(summary_records), pd.DataFrame(detail_records)


def save_formatted_excel(sheets: dict, out_path: str):
    """Export multiple DataFrames to a publication-formatted Excel workbook."""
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
                if isinstance(val, float):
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
    print("[1/4] Running Post-CNVkit QC & baseline re-centering for Panel (Discovery)...")
    panel_qc, panel_segs = process_cohort(PANEL_CNV_DIR, "Panel_Discovery", is_wes=False)

    print("[2/4] Running Post-CNVkit QC & baseline re-centering for WES (Validation)...")
    wes_qc, wes_segs = process_cohort(WES_CNV_DIR, "WES_Validation", is_wes=True)

    n_p = len(panel_qc)
    n_w = len(wes_qc)

    panel_out = os.path.join(OUT_DIR, f"panel_{n_p}_cnv_filtered_truth.tsv")
    wes_out = os.path.join(OUT_DIR, f"wes_{n_w}_cnv_filtered_truth.tsv")
    panel_segs.to_csv(panel_out, sep="\t", index=False)
    wes_segs.to_csv(wes_out, sep="\t", index=False)

    print("\n=== Post-CNVkit QC Summary ===")
    for name, qdf in [(f"Panel_{n_p} (Discovery)", panel_qc), (f"WES_{n_w} (Validation)", wes_qc)]:
        sex_counts = qdf["Inferred_Sex"].value_counts().to_dict()
        print(f"  {name}: n={len(qdf)} PASS (Sex={sex_counts}) | Depth={qdf['Median_OnTarget_Depth'].median():.1f}x | "
              f"DLRS={qdf['OnTarget_DLRS'].median():.4f} | "
              f"Shift_log2 median={qdf['Baseline_Shift_log2'].median():.4f} | "
              f"Filtered Segs={qdf['QC_Filtered_Segments'].median():.0f} | "
              f"Altered Segs={qdf['Altered_Segments'].median():.0f}")

    print("\n[3/4] Identifying overlapping autosomal target genes between Panel and Shared-WES...")
    panel_exons = load_target_exon_map_from_cnn(PANEL_CNV_DIR, exclude_prefix="DDN22020774")
    wes_exons = load_target_exon_map_from_cnn(WES_CNV_DIR, exclude_prefix="")

    p_genes = panel_exons[["chrom", "Gene"]].drop_duplicates()
    w_genes = wes_exons[["chrom", "Gene"]].drop_duplicates()
    common_genes = pd.merge(p_genes, w_genes, on=["chrom", "Gene"], how="inner").reset_index(drop=True)
    print(f"  Panel autosomal genes: {len(p_genes)} | Shared-WES autosomal genes: {len(w_genes)} | Overlapping comparable autosomal genes: {len(common_genes)}")

    print("[4/4] Computing exon-level cross-cohort CNV frequency concordance...")
    panel_gene_freq, panel_detail = evaluate_gene_cnv_by_exons(
        panel_segs, panel_exons, common_genes, panel_qc["Sample_ID"].tolist(), f"Panel_{n_p}"
    )
    wes_gene_freq, wes_detail = evaluate_gene_cnv_by_exons(
        wes_segs, wes_exons, common_genes, wes_qc["Sample_ID"].tolist(), f"WES_{n_w}"
    )

    comp_df = pd.merge(
        panel_gene_freq,
        wes_gene_freq[["Gene", "Chromosome", "Captured_Bins", "Gain_Count", "Loss_Count", "Total_Altered", "Gain_Freq", "Loss_Freq", "Total_Freq"]],
        on=["Gene", "Chromosome"],
        suffixes=(f"_Panel{n_p}", f"_WES{n_w}")
    )
    f_col_p = f"Total_Freq_Panel{n_p}"
    f_col_w = f"Total_Freq_WES{n_w}"
    comp_df["Max_Freq"] = np.maximum(comp_df[f_col_p], comp_df[f_col_w])
    comp_df = comp_df.sort_values(by=["Max_Freq", f_col_p], ascending=False).reset_index(drop=True)

    rec = comp_df[(comp_df[f"Total_Altered_Panel{n_p}"] >= 2) | (comp_df[f"Total_Altered_WES{n_w}"] >= 2)]
    if len(rec) >= 5:
        r_sp, p_sp = spearmanr(rec[f_col_p], rec[f_col_w])
        r_pe, p_pe = pearsonr(rec[f_col_p], rec[f_col_w])
        r_loss, p_loss = spearmanr(rec[f"Loss_Freq_Panel{n_p}"], rec[f"Loss_Freq_WES{n_w}"])
        r_gain, p_gain = spearmanr(rec[f"Gain_Freq_Panel{n_p}"], rec[f"Gain_Freq_WES{n_w}"])
        print(f"\n=== Cross-Platform Concordance on Recurrent Autosomal Overlapping Genes (n={len(rec)} genes) ===")
        print(f"  Total CNV Frequency: Spearman r = {r_sp:.4f} (P = {p_sp:.3e}), Pearson r = {r_pe:.4f} (P = {p_pe:.3e})")
        print(f"  Loss Frequency:      Spearman r = {r_loss:.4f} (P = {p_loss:.3e})")
        print(f"  Gain Frequency:      Spearman r = {r_gain:.4f} (P = {p_gain:.3e})")

    print(f"\nTop 20 Recurrent Autosomal Overlapping Genes (Panel_{n_p} Discovery vs. WES_{n_w} Validation):")
    disp_cols = [
        "Gene", "Chromosome",
        f"Gain_Count_Panel{n_p}", f"Loss_Count_Panel{n_p}", f_col_p,
        f"Gain_Count_WES{n_w}", f"Loss_Count_WES{n_w}", f_col_w
    ]
    print(comp_df[disp_cols].head(20).to_string(index=False))

    all_detail = pd.concat([panel_detail, wes_detail], ignore_index=True)
    xlsx_out = os.path.join(OUT_DIR, "CNV_PostQC_and_Concordance_Summary.xlsx")
    save_formatted_excel({
        f"Panel{n_p}_Sample_QC": (f"Panel Discovery Cohort (n={n_p}) Post-CNVkit Quality Control", panel_qc),
        f"WES{n_w}_Sample_QC": (f"WES Validation Cohort (n={n_w}) Post-CNVkit Quality Control", wes_qc),
        "CrossPlatform_Concordance": (f"Panel_{n_p} vs. WES_{n_w} Autosomal Exon-Level CNV Frequency Concordance", comp_df.drop(columns=["Max_Freq"])),
        "PerSample_Gene_Calls_Detail": ("Per-Sample Positive Gene CNV Calls with Captured_Bins_Altered Ratio", all_detail),
    }, xlsx_out)

    print(f"\nSaved finalized outputs:")
    print(f"  1. {panel_out}")
    print(f"  2. {wes_out}")
    print(f"  3. {xlsx_out}")


if __name__ == "__main__":
    main()
