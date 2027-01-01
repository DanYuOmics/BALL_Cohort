#!/usr/bin/env python3
"""
code_nc207_figs6_only.py
Standalone Supplementary Figure S6 (3x2) and SourceData_FigS6_Complete.xlsx.
  - S6a: Sequencing evaluability (TARGET_PhaseII and NOPHO_ALL2008)
  - S6b: Outside-panel mutation count (SNV/InDel-neg vs pos)
  - S6c: Total reported mutation count (SNV/InDel-neg vs pos)
  - S6d: Variant-level outside-panel VAF bins (<5%, 5-10%, >=10%)
  - S6e: Outside-panel mutation oncoprint among SNV/InDel-negative patients
  - S6f: Patient-level detection of outside-panel somatic mutations among
         SNV/InDel-negative patients (bars: outside-panel mutation count;
         points: minimum reported VAF %) for TARGET and NOPHO WGS (stacked).

Code annotations are written in English for journal submission reproducibility.
"""

from __future__ import annotations

import math
import os
from io import StringIO

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_FIG_DIR = os.path.join(FINAL_ROOT, "supplementary_figures")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_FIG_DIR, exist_ok=True)
os.makedirs(OUT_SRC_DIR, exist_ok=True)

MASTER_TSV = os.path.join(BASE_DIR, "Diagnosis_Sequenced_Clinical_Master.tsv")
P242_TSV = os.path.join(BASE_DIR, "Panel242_Mutation_Patient_Matrix.tsv")
GENOMICS_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_Genomics_QC_and_CrossPlatform_Validation.xlsx")
TARGET_DIR = os.path.join(BASE_DIR, "all_phase2_target_2018_pub")
NOPHO_XLSX = os.path.join(
    BASE_DIR, "external_validation", "01_NOPHO_ALL2008_Leukemia2025",
    "NOPHO_ALL2008_Leukemia2025_MOESM2_SuppTables.xlsx",
)

OUT_FIGS6_PDF = os.path.join(OUT_FIG_DIR, "FigureS6_External_MutationNegative_Context_final.pdf")
OUT_FIGS6_PNG = os.path.join(OUT_FIG_DIR, "FigureS6_External_MutationNegative_Context_final.png")
OUT_SDS6_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_FigS6_Complete.xlsx")

FUNC_CLASSES = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation",
}

C_CORAL = "#C47A6C"
C_STEEL = "#5B7C99"
C_INDIGO = "#3B5B7A"
C_SAND = "#CFA563"
C_MIST = "#9FB3C8"
C_DARK = "#1E293B"
C_MUTED = "#64748B"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.6,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.linewidth": 0.85,
    "axes.edgecolor": "#334155",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

XL_TITLE_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
XL_HEAD_FILL = PatternFill(start_color="4A6FA5", end_color="4A6FA5", fill_type="solid")
XL_ZEBRA_FILL = PatternFill(start_color="F4F7FB", end_color="F4F7FB", fill_type="solid")
XL_WHITE_FILL = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
XL_TITLE_FONT = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
XL_HEAD_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BODY_FONT = Font(name="Calibri", size=10, bold=False, color="0F172A")
XL_THIN = Side(border_style="thin", color="CBD5E1")
XL_MED = Side(border_style="medium", color="1B365D")
XL_BORDER = Border(left=XL_THIN, right=XL_THIN, top=XL_THIN, bottom=XL_THIN)
XL_HBORDER = Border(left=XL_THIN, right=XL_THIN, top=XL_MED, bottom=XL_MED)


def norm_cdf(x: float) -> float:
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def mann_whitney_p(x, y) -> float:
    x = np.asarray(pd.Series(x).dropna(), dtype=float)
    y = np.asarray(pd.Series(y).dropna(), dtype=float)
    if len(x) == 0 or len(y) == 0:
        return np.nan
    comb = np.concatenate([x, y])
    ranks = pd.Series(comb).rank(method="average").to_numpy()
    u1 = ranks[:len(x)].sum() - len(x) * (len(x) + 1) / 2.0
    mu = len(x) * len(y) / 2.0
    _, cnts = np.unique(comb, return_counts=True)
    n = len(comb)
    tie = np.sum(cnts ** 3 - cnts) / (n * (n - 1)) if n > 1 else 0.0
    var = len(x) * len(y) * (n + 1 - tie) / 12.0
    return 1.0 if var <= 0 else float(2.0 * (1.0 - norm_cdf(abs((u1 - mu) / math.sqrt(var)))))


def read_cbio_tsv(path: str) -> pd.DataFrame:
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    df = pd.read_csv(StringIO("".join(lines)), sep="\t", low_memory=False)
    while len(df) > 0 and str(df.iloc[0, 0]).strip() in {"STRING", "NUMBER", "1", "9"}:
        df = df.iloc[1:].reset_index(drop=True)
    return df


def simplify_var_class(vc) -> str:
    s = str(vc).lower()
    if "nonsense" in s or "frameshift" in s or "frame_shift" in s or "nonstop" in s:
        return "Truncating"
    if "splice" in s:
        return "Splice"
    return "Missense"


def write_styled_sheet(wb: openpyxl.Workbook, sheet_name: str, title_text: str, df_in: pd.DataFrame) -> None:
    """Write formatted worksheet using the unified deep-navy/zebra Source Data layout."""
    ws = wb.create_sheet(title=sheet_name[:31])
    if df_in is None or df_in.empty:
        ws.cell(row=1, column=1, value=title_text)
        return
    ncols = len(df_in.columns)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c1 = ws.cell(row=1, column=1, value=title_text)
    c1.font, c1.fill = XL_TITLE_FONT, XL_TITLE_FILL
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 24
    ws.row_dimensions[2].height = 21
    for ci, cname in enumerate(df_in.columns, start=1):
        cell = ws.cell(row=2, column=ci, value=str(cname))
        cell.font, cell.fill, cell.border = XL_HEAD_FONT, XL_HEAD_FILL, XL_HBORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for ri, row in enumerate(df_in.itertuples(index=False), start=3):
        ws.row_dimensions[ri].height = 19
        fill = XL_ZEBRA_FILL if ri % 2 == 0 else XL_WHITE_FILL
        for ci, val in enumerate(row, start=1):
            cv = "" if pd.isna(val) else (val.item() if hasattr(val, "item") else val)
            cell = ws.cell(row=ri, column=ci, value=cv)
            cell.font, cell.fill, cell.border = XL_BODY_FONT, fill, XL_BORDER
            if isinstance(cv, (int, np.integer)):
                cell.number_format = "#,##0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif isinstance(cv, (float, np.floating)):
                cell.number_format = "#,##0.0000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(ncols)}{len(df_in) + 2}"
    for ci, cname in enumerate(df_in.columns, start=1):
        svals = [str(v) for v in df_in.iloc[:120, ci - 1].tolist()]
        mlen = max([len(str(cname))] + [len(s) for s in svals])
        ws.column_dimensions[get_column_letter(ci)].width = min(max(mlen + 3, 12), 42)


def load_panel242() -> set[str]:
    xl = pd.ExcelFile(GENOMICS_XLSX)
    df = pd.read_excel(GENOMICS_XLSX, sheet_name=xl.sheet_names[0], header=1)
    gcol = next((c for c in df.columns if "gene_symbol" in str(c).lower()), df.columns[0])
    genes = {str(x).strip().upper() for x in df[gcol].dropna() if str(x).strip()}
    assert len(genes) == 242, f"Expected 242 panel genes, got {len(genes)}"
    return genes


def load_external(panel_set: set[str]):
    master = pd.read_csv(MASTER_TSV, sep="\t", low_memory=False)
    p242 = pd.read_csv(P242_TSV, sep="\t", low_memory=False)

    # NOPHO ALL 2008
    nm = master[master["Cohort"] == "NOPHO_ALL2008"].drop_duplicates("Patient_ID", keep="first")
    np_df = p242[p242["Cohort"] == "NOPHO_ALL2008"].drop_duplicates("Patient_ID", keep="first")
    nopho = nm.merge(np_df[["Patient_ID", "Panel242_Negative"]], on="Patient_ID", how="left")

    wgs_meta = nopho[nopho["Sequencing_Technology"].str.contains("WGS", na=False) & nopho["Panel242_Negative"].notna()].copy()
    wgs_pids = set(wgs_meta["Patient_ID"])
    t_wgs = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable3_SNV_InDel", skiprows=3)
    assert "Mutated gene(s)" in t_wgs.columns
    pid_c = next((c for c in t_wgs.columns if str(c).strip().lower() == "patient id"), None)
    ref_c = next((c for c in t_wgs.columns if "reference allele (leukemic" in str(c).lower()), None)
    alt_c = next((c for c in t_wgs.columns if "alternative allele (leukemic" in str(c).lower()), None)
    aa_c = next((c for c in t_wgs.columns if "amino acid" in str(c).lower()), None)
    tw = pd.DataFrame({
        "Cohort": "NOPHO_WGS",
        "Patient_ID": t_wgs[pid_c].astype(str).str.strip(),
        "Gene": t_wgs["Mutated gene(s)"].astype(str).str.strip().str.upper().replace({"WHSC1": "NSD2"}),
        "ref": pd.to_numeric(t_wgs[ref_c], errors="coerce"),
        "alt": pd.to_numeric(t_wgs[alt_c], errors="coerce"),
        "VarClass": t_wgs[aa_c].fillna("Missense").map(simplify_var_class) if aa_c else "Missense",
    })
    tw = tw[tw["Patient_ID"].isin(wgs_pids)].copy()
    tw["VAF"] = tw["alt"] / (tw["ref"] + tw["alt"]).replace(0, np.nan)
    tw["in_panel"] = tw["Gene"].isin(panel_set)
    wgs_meta["total_mut"] = wgs_meta["Patient_ID"].map(tw.groupby("Patient_ID").size()).fillna(0).astype(int)
    wgs_meta["outside_mut"] = wgs_meta["Patient_ID"].map(tw[~tw["in_panel"]].groupby("Patient_ID").size()).fillna(0).astype(int)
    tw_out = tw[~tw["in_panel"]].merge(wgs_meta[["Patient_ID", "Panel242_Negative"]], on="Patient_ID", how="left")

    # TARGET Phase II
    tm = master[master["Cohort"] == "TARGET_PhaseII"].drop_duplicates("Patient_ID", keep="first")
    tp = p242[p242["Cohort"] == "TARGET_PhaseII"].drop_duplicates("Patient_ID", keep="first")
    target = tm.merge(tp[["Patient_ID", "Panel242_Negative"]], on="Patient_ID", how="left")
    t_prof = target[target["Panel242_Negative"].notna()].copy()
    valid_dx = set(t_prof["Diagnosis_Sample_ID"].astype(str).str.strip())
    sid2pid = dict(zip(t_prof["Diagnosis_Sample_ID"].astype(str).str.strip(), t_prof["Patient_ID"]))
    mut = read_cbio_tsv(os.path.join(TARGET_DIR, "data_mutations.txt"))
    mut["Sample_ID"] = mut["Tumor_Sample_Barcode"].astype(str).str.strip()
    mut = mut[mut["Sample_ID"].isin(valid_dx)].copy()
    mut["Patient_ID"] = mut["Sample_ID"].map(sid2pid)
    mut["Gene"] = mut["Hugo_Symbol"].astype(str).str.strip().str.upper().replace({"WHSC1": "NSD2"})
    if "Variant_Type" in mut.columns:
        mut = mut[mut["Variant_Type"].isin(["SNP", "INS", "DEL"])]
    if "Variant_Classification" in mut.columns:
        mut = mut[mut["Variant_Classification"].isin(FUNC_CLASSES)]
    ref = pd.to_numeric(mut.get("t_ref_count", np.nan), errors="coerce")
    alt = pd.to_numeric(mut.get("t_alt_count", np.nan), errors="coerce")
    dp = pd.to_numeric(mut.get("t_depth", ref + alt), errors="coerce")
    mut["VAF"] = alt / dp.replace(0, np.nan)
    mut["VarClass"] = mut["Variant_Classification"].map(simplify_var_class) if "Variant_Classification" in mut.columns else "Missense"
    mut["Cohort"] = "TARGET_PhaseII"
    mut["in_panel"] = mut["Gene"].isin(panel_set)
    t_prof["total_mut"] = t_prof["Patient_ID"].map(mut.groupby("Patient_ID").size()).fillna(0).astype(int)
    t_prof["outside_mut"] = t_prof["Patient_ID"].map(mut[~mut["in_panel"]].groupby("Patient_ID").size()).fillna(0).astype(int)
    t_out = mut[~mut["in_panel"]].merge(t_prof[["Patient_ID", "Panel242_Negative"]], on="Patient_ID", how="left")

    return nopho, wgs_meta, tw_out, target, t_prof, t_out


def build_patient_detection_table(cohort_label: str, meta_df: pd.DataFrame, out_vars_df: pd.DataFrame) -> pd.DataFrame:
    """Summarize outside-panel mutation detection, count, and min/median VAF per panel-negative patient."""
    neg_meta = meta_df[meta_df["Panel242_Negative"] == 1][["Patient_ID", "total_mut", "outside_mut"]].copy()
    v_agg = (
        out_vars_df[out_vars_df["Panel242_Negative"] == 1]
        .groupby("Patient_ID")["VAF"]
        .agg(Min_VAF="min", Median_VAF="median")
        .reset_index()
    )
    out = neg_meta.merge(v_agg, on="Patient_ID", how="left")
    out["Cohort"] = cohort_label
    out["Has_Outside_Mut"] = (out["outside_mut"] > 0).astype(int)
    out = out.rename(columns={"total_mut": "Total_Mut_Count", "outside_mut": "Outside_Mut_Count"})
    out = out.sort_values(
        ["Has_Outside_Mut", "Outside_Mut_Count", "Min_VAF", "Patient_ID"],
        ascending=[False, False, True, True],
        na_position="last",
    ).reset_index(drop=True)
    return out[["Cohort", "Patient_ID", "Has_Outside_Mut", "Outside_Mut_Count", "Total_Mut_Count", "Min_VAF", "Median_VAF"]]


def build_figs6(nopho, wgs_meta, tw_out, target, t_prof, t_out) -> dict[str, pd.DataFrame]:
    fig = plt.figure(figsize=(13.2, 14.4), dpi=300)
    gs = gridspec.GridSpec(3, 2, figure=fig, hspace=0.48, wspace=0.34, left=0.12, right=0.93, top=0.94, bottom=0.06)

    # ---- S6a: Sequencing evaluability ----
    ax_a = fig.add_subplot(gs[0, 0])
    cohs = ["TARGET_PhaseII", "NOPHO_ALL2008"]
    bottom = np.zeros(len(cohs))
    for cat, col in [
        ("Panel SNV/InDel-positive", C_STEEL),
        ("Panel SNV/InDel-negative", C_CORAL),
        ("Unprofiled / NA", C_MIST),
    ]:
        vals = np.array([
            int((df_c["Panel242_Negative"] == 0).sum()) if "positive" in cat
            else (int((df_c["Panel242_Negative"] == 1).sum()) if "negative" in cat else int(df_c["Panel242_Negative"].isna().sum()))
            for df_c in [target, nopho]
        ], dtype=float)
        ax_a.bar([0, 0.45], vals, bottom=bottom, color=col, width=0.18, label=cat)
        bottom += vals
    ax_a.set_xticks([0, 0.45]); ax_a.set_xticklabels(cohs, fontweight="bold"); ax_a.set_xlim(-0.28, 0.73)
    ax_a.set_ylabel("Patients (n)", fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=7.6)
    ax_a.set_title("s6a  Sequencing evaluability", loc="left", pad=10)

    # ---- S6b: Outside-panel mutation count ----
    ax_b = fig.add_subplot(gs[0, 1])
    data_b = [
        t_prof.loc[t_prof["Panel242_Negative"] == 1, "outside_mut"].values,
        t_prof.loc[t_prof["Panel242_Negative"] == 0, "outside_mut"].values,
        wgs_meta.loc[wgs_meta["Panel242_Negative"] == 1, "outside_mut"].values,
        wgs_meta.loc[wgs_meta["Panel242_Negative"] == 0, "outside_mut"].values,
    ]
    bp = ax_b.boxplot(data_b, patch_artist=True, widths=0.42, showfliers=False)
    for box, col in zip(bp["boxes"], [C_CORAL, C_STEEL, C_CORAL, C_STEEL]):
        box.set_facecolor(col)
        box.set_alpha(0.35)
    rng = np.random.default_rng(42)
    for i, vals in enumerate(data_b, start=1):
        ax_b.scatter(i + rng.uniform(-0.12, 0.12, len(vals)), vals, s=12, color=C_DARK, alpha=0.5)
    ax_b.axvline(2.5, color="#94A3B8", ls="--", lw=1.0)
    ax_b.set_xticks([1, 2, 3, 4])
    ax_b.set_xticklabels(["TARGET\nSNV/InDel−", "TARGET\nSNV/InDel+", "NOPHO WGS\nSNV/InDel−", "NOPHO WGS\nSNV/InDel+"], fontsize=7.4)
    ax_b.set_ylabel("Outside-panel mutation count", fontweight="bold")
    ax_b.text(
        0.03, 0.95,
        f"TARGET P={mann_whitney_p(data_b[0], data_b[1]):.3g} | NOPHO WGS P={mann_whitney_p(data_b[2], data_b[3]):.3g}",
        transform=ax_b.transAxes, fontsize=7.6, va="top",
    )
    ax_b.set_title("s6b  Outside-panel mutation count", loc="left", pad=10)

    # ---- S6c: Total reported mutation count ----
    ax_c = fig.add_subplot(gs[1, 0])
    data_c = [
        t_prof.loc[t_prof["Panel242_Negative"] == 1, "total_mut"].values,
        t_prof.loc[t_prof["Panel242_Negative"] == 0, "total_mut"].values,
        wgs_meta.loc[wgs_meta["Panel242_Negative"] == 1, "total_mut"].values,
        wgs_meta.loc[wgs_meta["Panel242_Negative"] == 0, "total_mut"].values,
    ]
    bpc = ax_c.boxplot(data_c, patch_artist=True, widths=0.42, showfliers=False)
    for box, col in zip(bpc["boxes"], [C_CORAL, C_STEEL, C_CORAL, C_STEEL]):
        box.set_facecolor(col)
        box.set_alpha(0.35)
    for i, vals in enumerate(data_c, start=1):
        ax_c.scatter(i + rng.uniform(-0.12, 0.12, len(vals)), vals, s=12, color=C_DARK, alpha=0.5)
    ax_c.axvline(2.5, color="#94A3B8", ls="--", lw=1.0)
    ax_c.set_xticks([1, 2, 3, 4])
    ax_c.set_xticklabels(["TARGET\nSNV/InDel−", "TARGET\nSNV/InDel+", "NOPHO WGS\nSNV/InDel−", "NOPHO WGS\nSNV/InDel+"], fontsize=7.4)
    ax_c.set_ylabel("Total reported mutation count", fontweight="bold")
    ax_c.text(
        0.03, 0.95,
        f"TARGET P={mann_whitney_p(data_c[0], data_c[1]):.3g} | NOPHO WGS P={mann_whitney_p(data_c[2], data_c[3]):.3g}",
        transform=ax_c.transAxes, fontsize=7.6, va="top",
    )
    ax_c.set_title("s6c  Total reported mutation count", loc="left", pad=10)

    # ---- S6d: Variant-level outside-panel VAF bins ----
    ax_d = fig.add_subplot(gs[1, 1])
    groups_d = [
        ("TARGET\nSNV/InDel−", t_out.loc[t_out["Panel242_Negative"] == 1, "VAF"]),
        ("TARGET\nSNV/InDel+", t_out.loc[t_out["Panel242_Negative"] == 0, "VAF"]),
        ("NOPHO WGS\nSNV/InDel−*", tw_out.loc[tw_out["Panel242_Negative"] == 1, "VAF"]),
        ("NOPHO WGS\nSNV/InDel+*", tw_out.loc[tw_out["Panel242_Negative"] == 0, "VAF"]),
    ]
    v_rows = []
    for lbl, s in groups_d:
        v = pd.to_numeric(s, errors="coerce").dropna()
        tot = max(len(v), 1)
        v_rows.append({
            "Group": lbl.replace("\n", " "), "N": len(v),
            "LT5": 100.0 * (v < 0.05).sum() / tot,
            "B5_10": 100.0 * ((v >= 0.05) & (v < 0.10)).sum() / tot,
            "GE10": 100.0 * (v >= 0.10).sum() / tot,
        })
    vdf = pd.DataFrame(v_rows)
    xd = np.arange(len(groups_d))
    ax_d.bar(xd, vdf["LT5"], color=C_CORAL, width=0.34, label="VAF <5%")
    ax_d.bar(xd, vdf["B5_10"], bottom=vdf["LT5"], color=C_SAND, width=0.34, label="VAF 5–10%")
    ax_d.bar(xd, vdf["GE10"], bottom=vdf["LT5"] + vdf["B5_10"], color=C_INDIGO, width=0.34, label="VAF ≥10%")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([g[0] for g in groups_d], fontsize=7.4)
    ax_d.set_ylabel("Outside-panel variants (%)", fontweight="bold")
    ax_d.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, fontsize=7.6)
    ax_d.set_title("s6d  Outside-panel VAF bins (*derived)", loc="left", pad=24)

    # ---- S6e: Outside-panel mutation oncoprint ----
    ax_e = fig.add_subplot(gs[2, 0])
    t_neg_out = t_out[t_out["Panel242_Negative"] == 1].copy()
    n_neg_out = tw_out[tw_out["Panel242_Negative"] == 1].copy()
    t_pids = sorted(t_prof.loc[t_prof["Panel242_Negative"] == 1, "Patient_ID"].unique(), key=lambda p: -(t_neg_out["Patient_ID"] == p).sum())
    n_pids = sorted(wgs_meta.loc[wgs_meta["Panel242_Negative"] == 1, "Patient_ID"].unique(), key=lambda p: -(n_neg_out["Patient_ID"] == p).sum())
    top_genes = list(dict.fromkeys(list(t_neg_out["Gene"].value_counts().head(4).index) + list(n_neg_out["Gene"].value_counts().head(4).index)))[:8]
    all_pids = t_pids + n_pids
    sub_all = pd.concat([t_neg_out, n_neg_out], ignore_index=True)
    vmap = {"Truncating": C_INDIGO, "Splice": C_SAND, "Missense": C_CORAL}
    y_lbls = []
    for ri, g in enumerate(top_genes):
        n_hit = sub_all.loc[sub_all["Gene"] == g, "Patient_ID"].nunique()
        y_lbls.append(f"{g} ({100.0 * n_hit / max(len(all_pids), 1):.0f}%)")
        for ci, pid in enumerate(all_pids):
            hits = sub_all[(sub_all["Patient_ID"] == pid) & (sub_all["Gene"] == g)]
            col = vmap.get(hits["VarClass"].iloc[0], C_STEEL) if not hits.empty else "#F1F5F9"
            ax_e.add_patch(Rectangle((ci, len(top_genes) - 1 - ri), 0.85, 0.78, facecolor=col, edgecolor="none"))
    ax_e.axvline(len(t_pids), color=C_DARK, lw=1.1)
    ax_e.set_xlim(0, len(all_pids))
    ax_e.set_ylim(0, len(top_genes))
    ax_e.set_yticks(np.arange(len(top_genes)) + 0.4)
    ax_e.set_yticklabels(y_lbls[::-1], fontsize=7.6)
    ax_e.set_xticks([len(t_pids) / 2, len(t_pids) + len(n_pids) / 2])
    ax_e.set_xticklabels([f"TARGET SNV/InDel− (n={len(t_pids)})", f"NOPHO WGS SNV/InDel− (n={len(n_pids)})"], fontweight="bold", fontsize=7.4)
    ax_e.legend(handles=[Patch(facecolor=c, label=k) for k, c in vmap.items()], loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, fontsize=7.6)
    ax_e.set_title("s6e  Recurrent reported outside-panel mutations in panel-negative patients", loc="left", pad=24)

    # ---- S6f: Patient-level outside-panel mutation detection (bars=count, dots=min VAF) ----
    det_t = build_patient_detection_table("TARGET_PhaseII", t_prof, t_out)
    det_n = build_patient_detection_table("NOPHO_WGS", wgs_meta, tw_out)
    det_all = pd.concat([det_t, det_n], ignore_index=True)

    gs_f = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[2, 1], hspace=0.58)
    for idx_s, (coh_name, det_df, bar_col) in enumerate([
        ("TARGET", det_t, C_STEEL),
        ("NOPHO WGS*", det_n, C_CORAL),
    ]):
        ax_s = fig.add_subplot(gs_f[idx_s])
        ax_v = ax_s.twinx()
        xs = np.arange(len(det_df))
        counts = det_df["Outside_Mut_Count"].to_numpy(float)
        min_vafs = det_df["Min_VAF"].to_numpy(float) * 100.0
        n_det = int((det_df["Has_Outside_Mut"] == 1).sum())
        n_tot = len(det_df)
        pct_det = 100.0 * n_det / max(n_tot, 1)

        ax_s.bar(xs, counts, width=0.80, color=bar_col, alpha=0.55, edgecolor="none", label="Outside-panel mut. count")
        ok_v = np.isfinite(min_vafs)
        ax_v.scatter(xs[ok_v], min_vafs[ok_v], s=14, color=C_DARK, zorder=4, label="Min. reported VAF (%)")
        ax_v.axhline(5.0, color=C_MUTED, ls="--", lw=0.85, zorder=1)
        ax_v.set_ylim(0, max(float(np.nanmax(min_vafs)) * 1.15 if ok_v.any() else 20.0, 20.0))

        ax_s.set_xlim(-0.8, n_tot - 0.2)
        ax_s.set_ylabel("Mut. count", fontsize=7.8, fontweight="bold", color=bar_col)
        ax_v.set_ylabel("Min. VAF (%)", fontsize=7.8, fontweight="bold", color=C_DARK)
        ax_v.spines["top"].set_visible(False)
        ax_s.tick_params(axis="x", labelsize=7.0)
        ax_s.set_title(
            f"{'s6f  ' if idx_s == 0 else ''}{coh_name}: {n_det}/{n_tot} ({pct_det:.1f}%) with ≥1 outside-panel mut.",
            loc="left", fontsize=8.4 if idx_s == 1 else 9.0, pad=18 if idx_s == 0 else 6,
        )
        if idx_s == 0:
            leg_f = [
                Patch(facecolor=C_STEEL, alpha=0.55, label="Outside-panel mut. count (left axis)"),
                Line2D([0], [0], marker="o", color="w", markerfacecolor=C_DARK, markersize=5.0, label="Min. VAF % (right axis)"),
            ]
            ax_s.legend(handles=leg_f, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=6.9)
        else:
            ax_s.set_xlabel("Panel SNV/InDel-negative patients (sorted by detection, count, min. VAF)", fontsize=7.6, fontweight="bold")

    fig.savefig(OUT_FIGS6_PDF, format="pdf", bbox_inches="tight", pad_inches=0.22)
    fig.savefig(OUT_FIGS6_PNG, format="png", dpi=600, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)

    vars_long = pd.concat(
        [t_neg_out[["Cohort", "Patient_ID", "Gene", "VAF", "VarClass"]],
         n_neg_out[["Cohort", "Patient_ID", "Gene", "VAF", "VarClass"]]],
        ignore_index=True,
    )
    return {
        "S6a_Evaluability": pd.DataFrame({
            "Cohort": cohs,
            "Panel_SNV_InDel_Positive": [int((target["Panel242_Negative"] == 0).sum()), int((nopho["Panel242_Negative"] == 0).sum())],
            "Panel_SNV_InDel_Negative": [int((target["Panel242_Negative"] == 1).sum()), int((nopho["Panel242_Negative"] == 1).sum())],
            "Unprofiled_NA": [int(target["Panel242_Negative"].isna().sum()), int(nopho["Panel242_Negative"].isna().sum())],
        }),
        "S6b_c_TARGET": t_prof[["Patient_ID", "Diagnosis_Sample_ID", "Panel242_Negative", "total_mut", "outside_mut"]].rename(columns={"Panel242_Negative": "Panel_SNV_InDel_Negative"}),
        "S6b_c_NOPHO_WGS": wgs_meta[["Patient_ID", "Panel242_Negative", "total_mut", "outside_mut"]].rename(columns={"Panel242_Negative": "Panel_SNV_InDel_Negative"}),
        "S6d_VAF_Bins": vdf,
        "S6e_Outside_Variants": vars_long,
        "S6f_Patient_Detection": det_all,
    }


def main() -> None:
    panel_set = load_panel242()
    nopho, wgs_meta, tw_out, target, t_prof, t_out = load_external(panel_set)
    sds6 = build_figs6(nopho, wgs_meta, tw_out, target, t_prof, t_out)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for k, df in sds6.items():
        write_styled_sheet(wb, k, f"Source Data Figure S6: {k}", df)
    wb.save(OUT_SDS6_XLSX)

    det_df = sds6["S6f_Patient_Detection"]
    print(f"OK: {OUT_FIGS6_PDF}")
    print(f"OK: {OUT_FIGS6_PNG}")
    print(f"OK: {OUT_SDS6_XLSX}")
    for coh, sub in det_df.groupby("Cohort"):
        n_hit = int((sub["Has_Outside_Mut"] == 1).sum())
        med_cnt = float(sub["Outside_Mut_Count"].median())
        print(f"[S6f] {coh}: {n_hit}/{len(sub)} ({100*n_hit/max(len(sub),1):.1f}%) with >=1 outside-panel mut; median count={med_cnt:.1f}")


if __name__ == "__main__":
    main()
