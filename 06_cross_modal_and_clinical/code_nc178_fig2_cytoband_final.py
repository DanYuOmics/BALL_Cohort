#!/usr/bin/env python3
"""
code_nc178_fig2_cytoband_final.py
Publication-grade Figure 2 matching code_nc122 ISO-A4 styling, updated to:
  1. Replace gene-level CNVs in Panel 2a with Top 10 cytoband-level CNVs.
  2. Separate mutation count fields cleanly:
       Detected_SNV_InDel_Count (clean QC variants; DDN24002785 = 1)
       PyClone_Input_Mutation_Count (PyClone output; DDN24002785 = 0)
       PyClone_Architecture_Evaluable ('Yes' / 'No'; DDN24002785 = 'No')
  3. Rename Panel 2d2 y-axis to 'Molecular Subtype (%)' (dropping 'Strict').
  4. Label Panel 2d1 y-axis as 'lg WBC (×10⁹/L)'.
  5. Export a single workbook SourceData_Figure2_Complete.xlsx with:
       4 main Fig. 2 sheets + 8 separated outcome backup sheets (SNV vs Cytoband x 4 outcomes).
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
import openpyxl

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
CODE_DIR = os.path.join(BASE_DIR, "code")
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_FIG_DIR = os.path.join(FINAL_ROOT, "main_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
for d in [OUT_FIG_DIR, OUT_SRC_DIR]:
    os.makedirs(d, exist_ok=True)

CYTOBAND_XLSX = os.path.join(BASE_DIR, "final_tables", "Panel_Cytoband_Level_From_Clean.xlsx")
CLEAN_MUT_TSV = os.path.join(BASE_DIR, "panel_somatic_variants_clean.tsv")
OUT_PDF = os.path.join(OUT_FIG_DIR, "Figure2_Genomic_Landscape_Cytoband_Main.pdf")
OUT_PNG = os.path.join(OUT_FIG_DIR, "Figure2_Genomic_Landscape_Cytoband_Main.png")
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Figure2_Complete.xlsx")

if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import code_nc122_figure2_final_complete as nc122


def cox_hr_ci(time_arr, event_arr, x_arr, max_iter=25):
    """Univariate Cox PH HR and 95% CI using Breslow ties."""
    m = np.isfinite(time_arr) & np.isfinite(event_arr) & np.isfinite(x_arr) & (time_arr > 0)
    t, e, x = np.asarray(time_arr[m], float), np.asarray(event_arr[m], float), np.asarray(x_arr[m], float)
    if len(t) < 10 or e.sum() < 2 or np.std(x) == 0:
        return np.nan, np.nan, np.nan
    order = np.argsort(-t)
    t, e, x = t[order], e[order], x[order]
    beta = 0.0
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
            return np.nan, np.nan, np.nan
        step = grad / hess
        beta += step
        if abs(step) < 1e-8:
            break
    se = float(np.sqrt(1.0 / hess))
    return float(np.exp(beta)), float(np.exp(beta - 1.96 * se)), float(np.exp(beta + 1.96 * se))



def exact_mc_rxc_ffh(table_rxc, n_sim=50000, seed=42):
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


def load_cytoband_matrix(panel_ids):
    assert os.path.exists(CYTOBAND_XLSX), f"Missing {CYTOBAND_XLSX}"
    bmat = pd.read_excel(CYTOBAND_XLSX, sheet_name="Patient_Cytoband_Matrix")
    bmat["Sample_ID"] = bmat["Sample_ID"].astype(str).str.strip()
    bmat = bmat.dropna(subset=["Sample_ID"]).drop_duplicates(subset=["Sample_ID"])
    bmat = bmat[bmat["Sample_ID"].isin(panel_ids)].set_index("Sample_ID")
    band_cols = [c for c in bmat.columns if c not in ["Patient_ID", "In_Gene_Call_Detail_75"]]
    bmat = bmat[band_cols].apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
    bmat = bmat.reindex(index=sorted(panel_ids), fill_value=0)
    return bmat, band_cols


def run_fisher_sheet(feat_list, mask, y_bin, label_prefix):
    rows = []
    for fname, arr in feat_list:
        xm, ym = arr[mask], y_bin[mask]
        p1, n1 = int(((xm == 1) & (ym == 1)).sum()), int((xm == 1).sum())
        p0, n0 = int(((xm == 0) & (ym == 1)).sum()), int((xm == 0).sum())
        if n1 == 0 or n0 == 0:
            or_v = lo = hi = np.nan
            pv = 1.0
        else:
            tbl = np.array([[p1, n1 - p1], [p0, n0 - p0]], dtype=int)
            _, pv = stats.fisher_exact(tbl, alternative="two-sided")
            res = odds_ratio(tbl, kind="conditional")
            ci = res.confidence_interval(confidence_level=0.95)
            or_v, lo, hi = float(res.statistic), float(ci.low), float(ci.high)
        rows.append({
            "Feature": fname,
            "Cohort_Freq_n87": f"{int(arr.sum())}/87 ({100.0 * arr.sum() / 87:.1f}%)",
            "Evaluable_N": int(mask.sum()),
            f"{label_prefix}_Alt": f"{p1}/{n1}",
            f"{label_prefix}_Ref": f"{p0}/{n0}",
            "OR": or_v,
            "CI_95_Low": lo,
            "CI_95_High": hi,
            "Fisher_P": pv,
        })
    out = pd.DataFrame(rows)
    out["BH_FDR"] = nc122.bh_fdr(out["Fisher_P"].values)
    return out.sort_values(["Fisher_P", "Feature"]).reset_index(drop=True)


def run_chemo_efs_sheet(df87, feat_list, mask):
    t_ch = df87["EFS_Month_Num"].values[mask]
    e_ch = df87["EFS_Event"].values[mask].astype(int)
    rows = []
    for fname, arr in feat_list:
        x_ch = arr[mask]
        hr, lo, hi = cox_hr_ci(t_ch, e_ch, x_ch)
        p_lr = nc122.logrank_binary(t_ch, e_ch, x_ch)
        rows.append({
            "Feature": fname,
            "Cohort_Freq_n87": f"{int(arr.sum())}/87 ({100.0 * arr.sum() / 87:.1f}%)",
            "ChemoOnly_N": int(mask.sum()),
            "Events_Alt": f"{int(((x_ch == 1) & (e_ch == 1)).sum())}/{int((x_ch == 1).sum())}",
            "Events_Ref": f"{int(((x_ch == 0) & (e_ch == 1)).sum())}/{int((x_ch == 0).sum())}",
            "Cox_HR": hr,
            "HR_95_Low": lo,
            "HR_95_High": hi,
            "LogRank_P": p_lr,
        })
    out = pd.DataFrame(rows)
    out["BH_FDR"] = nc122.bh_fdr(out["LogRank_P"].values)
    return out.sort_values(["LogRank_P", "Feature"], na_position="last").reset_index(drop=True)


def main():
    df87, mut_pyc_df, cnv_mat_87, _, cnv_prov, snv_cc = nc122.load_data()
    panel_ids = set(df87["Sample_ID"])
    bmat, band_cols = load_cytoband_matrix(panel_ids)

    # Load clean QC somatic variants table (authoritative for Detected_SNV_InDel_Count)
    clean_df = pd.read_csv(CLEAN_MUT_TSV, sep="\t", low_memory=False)
    clean_df["Patient_ID"] = clean_df["Patient_ID"].astype(str).str.strip()
    clean_df["Gene.refGene"] = clean_df["Gene.refGene"].astype(str).str.strip()
    clean_p87 = clean_df[clean_df["Patient_ID"].isin(panel_ids)].copy()

    detected_counts_map = clean_p87.groupby("Patient_ID").size().to_dict()
    pyclone_counts_map = mut_pyc_df.groupby("sample_id").size().to_dict()

    df87["Detected_SNV_InDel_Count"] = df87["Sample_ID"].map(detected_counts_map).fillna(0).astype(int)
    df87["PyClone_Input_Mutation_Count"] = df87["Sample_ID"].map(pyclone_counts_map).fillna(0).astype(int)
    df87["PyClone_Architecture_Evaluable"] = np.where(df87["PyClone_Input_Mutation_Count"] > 0, "Yes", "No")
    df87["SNV_Silent"] = (df87["Detected_SNV_InDel_Count"] == 0).astype(int)
    df87["Cytoband_Count"] = df87["Sample_ID"].map(bmat.sum(axis=1)).fillna(0).astype(int)
    who_grp = []
    for ms, gb in zip(df87["Molecular_Subtype_Clean"], df87["GBanding_Track"]):
        ms_s, ms_u, gb_s = str(ms).strip(), str(ms).strip().upper(), str(gb).strip()
        if "High-Hyperdiploid" in gb_s or "HYPERDIPLOID" in ms_u:
            who_grp.append("High hyperdiploidy")
        elif ms_s == "Untested":
            who_grp.append("B-ALL, NFC (Untested)")
        elif "ETV6" in ms_u and "RUNX1" in ms_u:
            who_grp.append("ETV6::RUNX1 fusion")
        elif any(k in ms_u for k in ["TCF3", "KMT2A", "BCR::ABL1", "BCR-ABL1", "IAMP21", "HYPODIPLOID"]):
            who_grp.append("TCF3::PBX1 / KMT2A / BCR::ABL1")
        elif ms_s in ["Unclassified", "B-ALL, NOS", "NOS"]:
            who_grp.append("B-ALL, NOS")
        else:
            who_grp.append("Other defined genetic abnormalities")
    df87["WHO_HAEM5_Group"] = who_grp

    # Verify DDN24002785 fields explicitly
    ddn = df87[df87["Sample_ID"] == "DDN24002785"]
    if not ddn.empty:
        r0 = ddn.iloc[0]
        print(
            f"[Check DDN24002785] SNV_Silent={r0['SNV_Silent']}, "
            f"Detected_SNV_InDel_Count={r0['Detected_SNV_InDel_Count']}, "
            f"PyClone_Input_Mutation_Count={r0['PyClone_Input_Mutation_Count']}, "
            f"PyClone_Architecture_Evaluable={r0['PyClone_Architecture_Evaluable']}"
        )

    # Build gene -> sample sets from clean variants + PyClone output
    gene_to_sids = {g: set(grp["sample_id"].astype(str).str.strip()) for g, grp in mut_pyc_df.groupby("gene")}
    for _, r in clean_p87.iterrows():
        gene_to_sids.setdefault(r["Gene.refGene"], set()).add(r["Patient_ID"])

    # Sort objectively: SNV_Silent (22 vs 65), Detected_SNV_InDel_Count, Cytoband_Count, Sample_ID
    df87 = df87.sort_values(
        by=["SNV_Silent", "Detected_SNV_InDel_Count", "Cytoband_Count", "Sample_ID"],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)
    sample_order = df87["Sample_ID"].tolist()
    n_tot = len(df87)
    n_silent = int(df87["SNV_Silent"].sum())
    n_mutpos = n_tot - n_silent

    top_snv_genes = sorted(gene_to_sids.keys(), key=lambda g: (-len(gene_to_sids[g]), g))[:10]
    snv_mat = pd.DataFrame(0, index=top_snv_genes, columns=sample_order, dtype=int)
    for (sid, gene), grp in mut_pyc_df.groupby(["sample_id", "gene"]):
        if gene in snv_mat.index and sid in snv_mat.columns:
            ccfs = grp["Cluster_Mean_CCF"].astype(float).values
            if np.any(ccfs >= 0.85) and np.any(ccfs < 0.85):
                snv_mat.loc[gene, sid] = 3
            elif np.any(ccfs >= 0.85):
                snv_mat.loc[gene, sid] = 2
            else:
                snv_mat.loc[gene, sid] = 1
    for _, r in clean_p87.iterrows():
        g, s = r["Gene.refGene"], r["Patient_ID"]
        if g in snv_mat.index and s in snv_mat.columns and snv_mat.loc[g, s] == 0:
            snv_mat.loc[g, s] = 1

    top_band_cols = sorted(band_cols, key=lambda c: (-int(bmat[c].sum()), c))[:10]
    band_onco_mat = bmat[top_band_cols].T[sample_order]

    # =========================================================================
    # ISO-A4 Publication Layout (exact code_nc122 styling, cytoband CNV in 2a)
    # =========================================================================
    P = nc122.PALETTE
    fig = plt.figure(figsize=(13.0, 18.38))
    gs = gridspec.GridSpec(
        4, 2,
        height_ratios=[1.52, 0.54, 1.04, 0.96],
        width_ratios=[1.02, 0.98],
        hspace=0.58,
        wspace=0.34,
    )

    # BAND 0 — Panel 2a OncoPrint
    gs_top = gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec=gs[0, :], height_ratios=[0.22, 1.0, 1.0], hspace=0.08)
    ax_anno = fig.add_subplot(gs_top[0])
    ax_snv = fig.add_subplot(gs_top[1])
    ax_cnv = fig.add_subplot(gs_top[2])

    gband_color_map = {
        "High-Hyperdiploid (51–67 chrs)": P["coral"],
        "Non-HHD / Other Ploidy": P["navy"],
        "Untested / Failed": P["gband_unk"],
    }
    subtype_color_map = {
        "ETV6::RUNX1": "#3C5488", "ZNF384-rearranged": "#00A087", "TCF3::PBX1": "#4DBBD5",
        "PAX5-rearranged": "#2563EB", "KMT2A-rearranged": "#7E22CE", "DUX4-rearranged": "#F39B7F",
        "MEF2D-rearranged": "#8491B4", "BCR::ABL1": "#B91C1C", "NUTM1-rearranged": "#D97706",
        "Ph-like": "#EC4899", "Unclassified": "#475569", "Untested": "#CBD5E1",
    }

    for xi in range(n_tot):
        gb = df87.loc[xi, "GBanding_Track"]
        ms = df87.loc[xi, "Molecular_Subtype_Clean"]
        ax_anno.add_patch(plt.Rectangle((xi - 0.38, 1.06), 0.76, 0.82, color=gband_color_map.get(gb, P["gband_unk"]), lw=0))
        ax_anno.add_patch(plt.Rectangle((xi - 0.38, 0.06), 0.76, 0.82, color=subtype_color_map.get(ms, "#CBD5E1"), lw=0))

    ax_anno.axvline(n_silent - 0.5, color="#0F172A", linestyle="--", lw=1.1, zorder=5)
    ax_anno.set_xlim(-0.6, n_tot - 0.4)
    ax_anno.set_ylim(0, 2.0)
    ax_anno.set_yticks([0.48, 1.48])
    ax_anno.set_yticklabels(["Molecular Subtype", "G-Banding Ploidy"], fontsize=8.4, fontweight="bold", color=P["dark_text"])
    ax_anno.set_xticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax_anno.spines[sp].set_visible(False)
    ax_anno.set_title(
        f"a  Top-Frequency Somatic SNV/InDel and Cytoband-Level Copy-Number Landscape (n = {n_tot})",
        loc="left", fontsize=11.0, fontweight="bold", color=P["dark_text"], pad=10,
    )

    for yi, gene in enumerate(top_snv_genes):
        yp = len(top_snv_genes) - 1 - yi
        for xi, sid in enumerate(sample_order):
            val = snv_mat.loc[gene, sid]
            ax_snv.add_patch(plt.Rectangle((xi - 0.38, yp - 0.36), 0.76, 0.72, color="#F1F5F9", lw=0))
            if val == 2:
                ax_snv.add_patch(plt.Rectangle((xi - 0.38, yp - 0.36), 0.76, 0.72, color=P["navy"], lw=0))
            elif val == 1:
                ax_snv.add_patch(plt.Rectangle((xi - 0.38, yp - 0.22), 0.76, 0.44, color=P["cyan"], lw=0))
            elif val == 3:
                ax_snv.add_patch(plt.Rectangle((xi - 0.38, yp - 0.36), 0.76, 0.72, color=P["purple"], lw=0))

    ax_snv.axvline(n_silent - 0.5, color="#0F172A", linestyle="--", lw=1.1, zorder=5)
    ax_snv.set_xlim(-0.6, n_tot - 0.4)
    ax_snv.set_ylim(-0.6, len(top_snv_genes) - 0.4)
    ax_snv.set_yticks(range(len(top_snv_genes)))
    ax_snv.set_yticklabels([f"{g} ({100*(snv_mat.loc[g]>0).sum()/n_tot:.1f}%)" for g in top_snv_genes[::-1]], fontsize=8.2, style="italic", color=P["dark_text"])
    ax_snv.set_xticks([])
    ax_snv.set_ylabel("Top 10 SNVs", fontsize=9.2, fontweight="bold", color=P["dark_text"])
    for sp in ["top", "right", "bottom"]:
        ax_snv.spines[sp].set_visible(False)

    for yi, brow in enumerate(top_band_cols):
        yp = len(top_band_cols) - 1 - yi
        fill_c = P["coral"] if "gain" in brow.lower() else P["teal"]
        for xi, sid in enumerate(sample_order):
            ax_cnv.add_patch(plt.Rectangle((xi - 0.38, yp - 0.36), 0.76, 0.72, color="#F1F5F9", lw=0))
            if band_onco_mat.loc[brow, sid] == 1:
                ax_cnv.add_patch(plt.Rectangle((xi - 0.38, yp - 0.36), 0.76, 0.72, color=fill_c, lw=0))

    ax_cnv.axvline(n_silent - 0.5, color="#0F172A", linestyle="--", lw=1.1, zorder=5)
    ax_cnv.set_xlim(-0.6, n_tot - 0.4)
    ax_cnv.set_ylim(-0.6, len(top_band_cols) - 0.4)
    ax_cnv.set_yticks(range(len(top_band_cols)))
    ax_cnv.set_yticklabels([f"{b} ({100*band_onco_mat.loc[b].sum()/n_tot:.1f}%)" for b in top_band_cols[::-1]], fontsize=8.2, color=P["dark_text"])
    ax_cnv.set_xticks([n_silent / 2.0 - 0.5, (n_silent + n_tot) / 2.0 - 0.5])
    ax_cnv.set_xticklabels(
        [f"SNV-negative (n = {n_silent}, {100*n_silent/n_tot:.1f}%)", f"Mutation-positive (n = {n_mutpos}, {100*n_mutpos/n_tot:.1f}%)"],
        fontsize=9.0, fontweight="bold", color=P["dark_text"],
    )
    ax_cnv.set_ylabel("Top 10 Cytoband CNVs", fontsize=9.2, fontweight="bold", color=P["dark_text"])
    for sp in ["top", "right"]:
        ax_cnv.spines[sp].set_visible(False)

    # BAND 1 — 4-Row Legend Panel
    ax_leg = fig.add_subplot(gs[1, :])
    ax_leg.set_xlim(0, 1); ax_leg.set_ylim(0, 1); ax_leg.axis("off")
    for y_coord, r_title, r_handles, n_cols in [
        (0.92, "G-Banding Ploidy:", [
            Patch(facecolor=P["coral"], label="High-Hyperdiploid (51–67 chrs)"),
            Patch(facecolor=P["navy"], label="Non-HHD / Other Ploidy"),
            Patch(facecolor=P["gband_unk"], label="Untested / Failed"),
        ], 3),
        (0.64, "Molecular Subtype:", [
            Patch(facecolor="#3C5488", label="ETV6::RUNX1"),
            Patch(facecolor="#00A087", label="ZNF384-r"),
            Patch(facecolor="#4DBBD5", label="TCF3::PBX1"),
            Patch(facecolor="#2563EB", label="PAX5-r"),
            Patch(facecolor="#7E22CE", label="KMT2A-r"),
            Patch(facecolor="#F39B7F", label="DUX4-r"),
            Patch(facecolor="#8491B4", label="MEF2D-r"),
            Patch(facecolor="#B91C1C", label="BCR::ABL1"),
            Patch(facecolor="#D97706", label="NUTM1-r"),
            Patch(facecolor="#EC4899", label="Ph-like"),
            Patch(facecolor="#475569", label="Unclassified (Tested)"),
            Patch(facecolor="#CBD5E1", label="Mol. Untested"),
        ], 6),
        (0.28, "Somatic SNV/InDel:", [
            Patch(facecolor=P["navy"], label="Clonal SNV (CCF ≥ 0.85)"),
            Patch(facecolor=P["cyan"], label="Subclonal SNV (CCF < 0.85)"),
            Patch(facecolor=P["purple"], label="Mixed (Clonal + Subclonal)"),
        ], 3),
        (0.08, "Cytoband-Level CNV:", [
            Patch(facecolor=P["coral"], label="Cytoband Copy Gain"),
            Patch(facecolor=P["teal"], label="Cytoband Copy Loss"),
        ], 2),
    ]:
        ax_leg.text(0.00, y_coord, r_title, ha="left", va="center", fontsize=8.0, fontweight="bold", color=P["dark_text"])
        leg_obj = ax_leg.legend(
            handles=r_handles, loc="center left", bbox_to_anchor=(0.145, y_coord),
            ncol=n_cols, frameon=False, fontsize=7.6, columnspacing=1.05, handletextpad=0.35,
        )
        ax_leg.add_artist(leg_obj)

    # BAND 2 — Panel 2b (Mirrored Butterfly) & Panel 2c (VAF + Zoom Inset)
    ax_b = fig.add_subplot(gs[2, 0])
    ax_c = fig.add_subplot(gs[2, 1])

    snv_genes_b = top_snv_genes[:8][::-1]
    d_pan_s, d_wes_s, l_cn_s, w_sj_s, w_no_s = [], [], [], [], []
    for g in snv_genes_b:
        sub = snv_cc[snv_cc["Gene"] == g]
        if not sub.empty:
            r = sub.iloc[0]
            d_pan_s.append(float(r["Panel_Freq_Pct"]))
            d_wes_s.append(float(r["WES_Freq_Pct"]))
            l_cn_s.append(float(r["China_Liu2016_PedBALL_n204_Pct"]) if pd.notna(r["China_Liu2016_PedBALL_n204_Pct"]) else np.nan)
            w_sj_s.append(float(r["Western_BradyNG2022_BALL_n1717_Pct"]) if pd.notna(r["Western_BradyNG2022_BALL_n1717_Pct"]) else np.nan)
            w_no_s.append(float(r["Nordic_NOPHO2008_BALL_n348_Pct"]) if pd.notna(r["Nordic_NOPHO2008_BALL_n348_Pct"]) else np.nan)
        else:
            d_pan_s.append(round(100.0 * (snv_mat.loc[g] > 0).mean(), 1))
            d_wes_s.append(np.nan); l_cn_s.append(np.nan); w_sj_s.append(np.nan); w_no_s.append(np.nan)

    handles_b, labels_b = nc122.plot_mirrored_butterfly(
        ax_b, features=snv_genes_b,
        left_series=[("Discovery Panel (n=87)", d_pan_s, P["navy"]), ("Discovery WES (n=33)", d_wes_s, P["mist_blue"])],
        right_series=[("Liu 2016 (n=204)", l_cn_s, P["sand"]), ("St. Jude–COG Pan-ALL (n=1,717)", w_sj_s, P["sage"]), ("NOPHO ALL2008 (n=348)", w_no_s, P["terracotta"])],
        xlabel_txt="Somatic Mutation Frequency (%)", title_txt="b  Cross-Cohort Top Driver SNVs", italic_y=True,
    )
    ax_b.legend(handles=handles_b, labels=labels_b, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=7.3, columnspacing=0.85, handletextpad=0.35)

    vaf_vals = mut_pyc_df["VAF_Clean"].values
    n_snvs_tot = len(vaf_vals)
    n_low_vaf = int((vaf_vals < 0.05).sum())
    n_mid_vaf = int(((vaf_vals >= 0.05) & (vaf_vals < 0.20)).sum())
    med_vaf = float(np.median(vaf_vals))

    counts_v, edges_v, patches_v = ax_c.hist(vaf_vals, bins=np.linspace(0.0, 1.0, 21), edgecolor="white", linewidth=0.55)
    for b_left, patch in zip(edges_v[:-1], patches_v):
        patch.set_facecolor(P["coral"] if b_left < 0.05 - 1e-9 else (P["cyan"] if b_left < 0.20 - 1e-9 else P["navy"]))
    ax_c.axvline(0.05, color="#0F172A", linestyle="--", linewidth=1.15, zorder=4)
    ymax_c = float(np.max(counts_v))
    ax_c.set_ylim(0, ymax_c * 1.56); ax_c.set_xlim(0, 1.0)
    ax_c.set_xlabel("Variant Allele Frequency (VAF)", fontsize=9.2, fontweight="bold", color=P["dark_text"])
    ax_c.set_ylabel(f"Somatic Variants (n = {n_snvs_tot})", fontsize=9.2, fontweight="bold", color=P["dark_text"])
    ax_c.text(
        0.065, ymax_c * 1.50,
        f"Ultra-deep (~5,000×) panel:\n• VAF < 0.05: {n_low_vaf}/{n_snvs_tot} ({100*n_low_vaf/n_snvs_tot:.1f}%)\n"
        f"• VAF < 0.20: {n_low_vaf + n_mid_vaf}/{n_snvs_tot} ({100*(n_low_vaf + n_mid_vaf)/n_snvs_tot:.1f}%)\n• Median VAF = {med_vaf:.3f}",
        ha="left", va="top", fontsize=7.5, fontweight="bold", color=P["dark_text"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.6),
    )
    ax_c_ins = ax_c.inset_axes([0.53, 0.36, 0.45, 0.54])
    low_zoom_vals = vaf_vals[vaf_vals <= 0.20]
    counts_ins, edges_ins, patches_ins = ax_c_ins.hist(low_zoom_vals, bins=np.linspace(0.0, 0.20, 21), edgecolor="white", linewidth=0.45)
    for b_left, patch in zip(edges_ins[:-1], patches_ins):
        patch.set_facecolor(P["coral"] if b_left < 0.05 - 1e-9 else P["cyan"])
    ax_c_ins.axvline(0.05, color="#0F172A", linestyle="--", linewidth=0.95, zorder=4)
    ax_c_ins.set_xlim(0.0, 0.20); ax_c_ins.set_ylim(0, float(np.max(counts_ins)) * 1.26)
    ax_c_ins.set_xticks([0.0, 0.05, 0.10, 0.15, 0.20])
    ax_c_ins.set_xticklabels(["0", "0.05", "0.10", "0.15", "0.20"], fontsize=6.8)
    ax_c_ins.tick_params(axis="y", labelsize=6.8)
    ax_c_ins.set_title("Low-VAF Zoom (0–0.20)", fontsize=7.4, fontweight="bold", pad=4, color=P["dark_text"])
    ax_c_ins.spines["top"].set_visible(False); ax_c_ins.spines["right"].set_visible(False)
    ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)
    ax_c.tick_params(labelsize=8.4)
    ax_c.set_title("c  Low-VAF Resolution (5,000× Panel)", loc="left", fontsize=10.6, fontweight="bold", color=P["dark_text"], pad=10)

    # BAND 3 — Panel 2d (exact code_nc122 box+jitter style; lg WBC; Molecular Subtype; Cytoband CNV)
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[3, :], wspace=0.38)
    ax_d1, ax_d2, ax_d3 = fig.add_subplot(gs_d[0]), fig.add_subplot(gs_d[1]), fig.add_subplot(gs_d[2])

    g_sil = df87[df87["SNV_Silent"] == 1]
    g_mut = df87[df87["SNV_Silent"] == 0]
    p_wbc_dyn, fdr_wbc_dyn = nc122.compute_baseline_fdr_table(df87)

    wbc_sil = np.log10(g_sil["WBC_Num"].dropna().clip(lower=0.1))
    wbc_mut = np.log10(g_mut["WBC_Num"].dropna().clip(lower=0.1))
    bp1 = ax_d1.boxplot([wbc_sil, wbc_mut], positions=[0, 1], widths=0.36, patch_artist=True, showfliers=False, medianprops=dict(color="#0F172A", linewidth=1.4))
    for patch, c_box in zip(bp1["boxes"], [P["coral"], P["navy"]]):
        patch.set_facecolor(c_box); patch.set_alpha(0.35); patch.set_edgecolor(c_box)
    rng = np.random.default_rng(42)
    ax_d1.scatter(rng.normal(0, 0.05, len(wbc_sil)), wbc_sil, color=P["coral"], s=17, alpha=0.85, zorder=3)
    ax_d1.scatter(rng.normal(1, 0.05, len(wbc_mut)), wbc_mut, color=P["navy"], s=17, alpha=0.85, zorder=3)
    ax_d1.set_xlim(-0.55, 1.55); ax_d1.set_xticks([0, 1])
    ax_d1.set_xticklabels([f"SNV-neg\n(n={len(g_sil)})", f"Mut-pos\n(n={len(g_mut)})"], fontsize=8.6, fontweight="bold")
    ax_d1.set_ylabel("lg WBC (×10⁹/L)", fontsize=9.0, fontweight="bold")
    ymax_w = max(wbc_sil.max(), wbc_mut.max()) + 0.25
    ax_d1.set_ylim(min(wbc_sil.min(), wbc_mut.min()) - 0.25, ymax_w + 0.48)
    ax_d1.text(0.5, ymax_w, f"med {g_sil['WBC_Num'].median():.1f} vs {g_mut['WBC_Num'].median():.1f}\n{nc122.format_pval(p_wbc_dyn)} (FDR = {fdr_wbc_dyn:.3f})", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=P["dark_text"])
    ax_d1.spines["top"].set_visible(False); ax_d1.spines["right"].set_visible(False); ax_d1.tick_params(labelsize=8.4)
    ax_d1.set_title("d  SNV-Negative vs. Mutation-Positive Baseline Clinical & Genomic Context", loc="left", fontsize=10.8, fontweight="bold", color=P["dark_text"], pad=16)

    who_order_d2 = [
        ("High hyperdiploidy", P["coral"]),
        ("ETV6::RUNX1 fusion", P["navy"]),
        ("TCF3::PBX1 / KMT2A / BCR::ABL1", "#8491B4"),
        ("Other defined genetic abnormalities", P["cyan"]),
        ("B-ALL, NOS", "#94A3B8"),
    ]
    who_names = [x[0] for x in who_order_d2]
    g_sil_who = g_sil[g_sil["WHO_HAEM5_Group"].isin(who_names)]
    g_mut_who = g_mut[g_mut["WHO_HAEM5_Group"].isin(who_names)]
    ct_d2 = np.array([
        [int((g_sil_who["WHO_HAEM5_Group"] == w).sum()), int((g_mut_who["WHO_HAEM5_Group"] == w).sum())]
        for w in who_names
    ])
    p_d2_who = exact_mc_rxc_ffh(ct_d2, n_sim=50000, seed=42)
    bottoms_d2 = np.zeros(2)
    for (w_lbl, w_col), row_cnt in zip(who_order_d2, ct_d2):
        pcts = np.array([100.0 * row_cnt[0] / len(g_sil_who), 100.0 * row_cnt[1] / len(g_mut_who)])
        ax_d2.bar([0, 1], pcts, bottom=bottoms_d2, width=0.40, color=w_col, edgecolor="white", linewidth=0.5, label=w_lbl)
        for xi_b, p_v in enumerate(pcts):
            if p_v >= 10.0:
                ax_d2.text(xi_b, bottoms_d2[xi_b] + p_v / 2.0, f"{p_v:.1f}%", ha="center", va="center", fontsize=7.6, fontweight="bold", color="white" if w_lbl != "B-ALL, NOS" else "#0F172A")
        bottoms_d2 += pcts
    ax_d2.set_xlim(-0.55, 1.55); ax_d2.set_xticks([0, 1])
    ax_d2.set_xticklabels([f"SNV-neg\n(n={len(g_sil_who)})", f"Mut-pos\n(n={len(g_mut_who)})"], fontsize=8.4, fontweight="bold")
    ax_d2.set_ylim(0, 152); ax_d2.set_ylabel("WHO-HAEM5 Subtype (%)", fontsize=8.8, fontweight="bold")
    ax_d2.text(0.5, 102, f"Exact 5×2 FFH (n={len(g_sil_who)+len(g_mut_who)}): {nc122.format_pval(p_d2_who)}", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=P["dark_text"])
    ax_d2.legend(frameon=False, fontsize=6.4, loc="upper center", bbox_to_anchor=(0.5, 1.07), ncol=1, labelspacing=0.22, handlelength=1.0)
    ax_d2.spines["top"].set_visible(False); ax_d2.spines["right"].set_visible(False); ax_d2.tick_params(labelsize=8.4)

    cnv_sil = g_sil["Cytoband_Count"].values
    cnv_mut = g_mut["Cytoband_Count"].values
    _, p_cnv_b = stats.mannwhitneyu(cnv_sil, cnv_mut, alternative="two-sided")
    bp3 = ax_d3.boxplot([cnv_sil, cnv_mut], positions=[0, 1], widths=0.36, patch_artist=True, showfliers=False, medianprops=dict(color="#0F172A", linewidth=1.4))
    for patch, c_box in zip(bp3["boxes"], [P["coral"], P["navy"]]):
        patch.set_facecolor(c_box); patch.set_alpha(0.35); patch.set_edgecolor(c_box)
    ax_d3.scatter(rng.normal(0, 0.05, len(cnv_sil)), cnv_sil, color=P["coral"], s=17, alpha=0.85, zorder=3)
    ax_d3.scatter(rng.normal(1, 0.05, len(cnv_mut)), cnv_mut, color=P["navy"], s=17, alpha=0.85, zorder=3)
    ax_d3.set_xlim(-0.55, 1.55); ax_d3.set_xticks([0, 1])
    ax_d3.set_xticklabels([f"SNV-neg\n(n={len(g_sil)})", f"Mut-pos\n(n={len(g_mut)})"], fontsize=8.6, fontweight="bold")
    ax_d3.set_ylabel("Cytoband CNV Calls / Patient", fontsize=9.0, fontweight="bold")
    ymax_cb = max(cnv_sil.max(), cnv_mut.max())
    ax_d3.set_ylim(-2, ymax_cb * 1.25 + 4)
    ax_d3.text(0.5, ymax_cb * 1.05 + 1.5, f"med {np.median(cnv_sil):.0f} vs {np.median(cnv_mut):.0f}\n{nc122.format_pval(p_cnv_b)}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=P["dark_text"])
    ax_d3.spines["top"].set_visible(False); ax_d3.spines["right"].set_visible(False); ax_d3.tick_params(labelsize=8.4)

    fig.savefig(OUT_PDF, format="pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG, format="png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved Figure 2 PDF -> {OUT_PDF} | SNV-neg={n_silent}, Mut-pos={n_mutpos}")

    # =========================================================================
    # Build 4 Main Sheets + 8 Separated Outcome Backup Sheets
    # =========================================================================
    snv_feats = [("SNV_InDel_Negative_Panel", df87["SNV_Silent"].astype(int).values)]
    for g in sorted(gene_to_sids.keys()):
        snv_feats.append((f"SNV_{g}", df87["Sample_ID"].isin(gene_to_sids[g]).astype(int).values))
    cyto_feats = [(c, bmat.loc[df87["Sample_ID"], c].astype(int).values) for c in sorted(band_cols)]

    m_mrd = df87["Dual_MRD_Pos"].notna().values
    y_mrd = df87["Dual_MRD_Pos"].fillna(0).astype(int).values
    m_efs = df87["EFS_Event"].notna().values
    y_efs = df87["EFS_Event"].fillna(0).astype(int).values
    m_rel = df87["Outcome_Category"].isin(["True_Relapse", "Event_Free"]).values
    y_rel = (df87["Outcome_Category"].values == "True_Relapse").astype(int)
    m_ch = ((df87["Chemo_Only"] == 1.0) & df87["EFS_Event"].notna()).values

    p2a = df87[[
        "Sample_ID", "GBanding_Track", "Molecular_Subtype_Clean", "SNV_Silent",
        "Detected_SNV_InDel_Count", "PyClone_Input_Mutation_Count", "PyClone_Architecture_Evaluable",
        "Cytoband_Count",
    ]].copy()
    for b in top_band_cols:
        p2a[b] = band_onco_mat.loc[b, p2a["Sample_ID"]].values
    for g in top_snv_genes:
        p2a[f"SNV_{g}"] = snv_mat.loc[g, p2a["Sample_ID"]].values

    p2b = pd.DataFrame({
        "Gene": snv_genes_b[::-1], "Discovery_Panel_n87_Pct": d_pan_s[::-1],
        "Discovery_WES_n33_Pct": d_wes_s[::-1], "Liu2016_Pct": l_cn_s[::-1],
        "StJude_COG_Pct": w_sj_s[::-1], "NOPHO2008_Pct": w_no_s[::-1],
    })
    p2c = mut_pyc_df[["sample_id", "gene", "VAF_Clean", "Cluster_Mean_CCF"]].sort_values("VAF_Clean").reset_index(drop=True)
    p2d = df87[[
        "Sample_ID", "SNV_Silent", "Detected_SNV_InDel_Count", "PyClone_Input_Mutation_Count",
        "PyClone_Architecture_Evaluable", "WBC_Num", "WHO_HAEM5_Group", "Strict_Subtype_Macro", "Cytoband_Count",
    ]].rename(columns={"Strict_Subtype_Macro": "Molecular_Subtype_Macro"})

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for idx, (sn, st, sdf) in enumerate([
        ("Fig2a_OncoPrint_Cytoband", "Figure 2a Source Data: Top 10 SNVs & Top 10 Cytoband CNVs (n=87; Detected vs PyClone counts separated)", p2a),
        ("Fig2b_CrossCohort_SNV", "Figure 2b Source Data: Cross-Cohort Driver SNV Frequencies (%)", p2b),
        ("Fig2c_VAF_Distribution", f"Figure 2c Source Data: Somatic VAF Distribution (n={n_snvs_tot}, median={med_vaf:.3f})", p2c),
        ("Fig2d_SNVneg_Baseline", f"Figure 2d Source Data: SNV-neg (n={n_silent}) vs Mut-pos (n={n_mutpos}) Baseline Context", p2d),
        ("SNV_vs_DualMRD", "Outcome Backup 1/8: SNV/InDel vs Day 46 Dual MRD (Fisher, OR, 95% CI, FDR)", run_fisher_sheet(snv_feats, m_mrd, y_mrd, "DualMRD_Pos")),
        ("Cytoband_vs_DualMRD", "Outcome Backup 2/8: Cytoband CNV vs Day 46 Dual MRD (Fisher, OR, 95% CI, FDR)", run_fisher_sheet(cyto_feats, m_mrd, y_mrd, "DualMRD_Pos")),
        ("SNV_vs_Event", "Outcome Backup 3/8: SNV/InDel vs EFS Event vs No Event (Fisher, OR, 95% CI, FDR)", run_fisher_sheet(snv_feats, m_efs, y_efs, "EFS_Event")),
        ("Cytoband_vs_Event", "Outcome Backup 4/8: Cytoband CNV vs EFS Event vs No Event (Fisher, OR, 95% CI, FDR)", run_fisher_sheet(cyto_feats, m_efs, y_efs, "EFS_Event")),
        ("SNV_vs_Relapse", "Outcome Backup 5/8: SNV/InDel vs True Relapse vs Event-Free (Fisher, OR, 95% CI, FDR)", run_fisher_sheet(snv_feats, m_rel, y_rel, "Relapse_vs_EF")),
        ("Cytoband_vs_Relapse", "Outcome Backup 6/8: Cytoband CNV vs True Relapse vs Event-Free (Fisher, OR, 95% CI, FDR)", run_fisher_sheet(cyto_feats, m_rel, y_rel, "Relapse_vs_EF")),
        ("SNV_vs_ChemoOnly_EFS", "Outcome Backup 7/8: SNV/InDel vs Chemo-Only EFS (Cox HR, 95% CI, Log-Rank P, FDR)", run_chemo_efs_sheet(df87, snv_feats, m_ch)),
        ("Cytoband_vs_ChemoOnly_EFS", "Outcome Backup 8/8: Cytoband CNV vs Chemo-Only EFS (Cox HR, 95% CI, Log-Rank P, FDR)", run_chemo_efs_sheet(df87, cyto_feats, m_ch)),
    ]):
        nc122.upsert_source_sheet(wb, sn, st, sdf, index=idx)

    wb.save(OUT_XLSX)
    print(f"Saved finalized Figure 2 workbook -> {OUT_XLSX}")


if __name__ == "__main__":
    main()
