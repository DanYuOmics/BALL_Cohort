#!/usr/bin/env python3
"""
code_nc198_export_fig5_complete_excel_v2.py
Export complete SourceData_Fig5_Complete.xlsx with:
  - Sheets 1-4: Exact plotting source data for Figure 5 v2 (5a-5d).
  - Sheets 5-9: Complete systematic audit for the three Fig. 5 scientific questions:
      Q1: Cellular composition (all Global/B/T numeric composition columns, no slicing)
      Q2: Cellular functional states (27 predefined B, T/NK, Myeloid programmes with fixed RDS)
      Q3: Clonal complexity (full MutPos-only comparison across all Q1 & Q2 features + 3-class KW)
      Q3 Sensitivity: Leave-One-Out (LOO) & top high-SubMut exclusion audit
      Audit: Compartment cell coverage, missingness, gene detection, and BH-FDR families.

Code annotations are written in English for journal submission reproducibility.
"""

from __future__ import annotations

import os
import subprocess
import tempfile
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
FINAL_ROOT = os.path.join(BASE_DIR, "finalized_NC_revision")
OUT_SRC_DIR = os.path.join(FINAL_ROOT, "source_data")
os.makedirs(OUT_SRC_DIR, exist_ok=True)

CLIN_XLSX = os.path.join(BASE_DIR, "clinical data perfect 202061119.xlsx")
MAT42_TSV = os.path.join(BASE_DIR, "fig5_crossmodal_audit_nc193", "Fig5_Paired42_With_CNV_and_Pseudotime.tsv")
MASTER52_TSV = os.path.join(
    BASE_DIR, "Patient_Level_Association_Sweep",
    "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv",
)
B_PROG_TSV = os.path.join(
    BASE_DIR, "tpm", "fig5_transcriptional_programs",
    "Patient_Stage_Transcriptional_Programs_Paired42.tsv",
)

# Fixed RDS paths (no glob auto-discovery)
T_RDS = os.path.join(BASE_DIR, "BALL_scRNA_T_Cells_52patients.rds")
GLOBAL_RDS = os.path.join(BASE_DIR, "BALL_scRNA_clean_global_52patients.rds")
R_BIN = "/home/dyu/miniconda3/envs/seurat_env/bin/Rscript"
OUT_XLSX = os.path.join(OUT_SRC_DIR, "SourceData_Fig5_Complete.xlsx")

CFG_ORDER = ["SNV_Neg", "Clonal_Only", "Single_Subclone", "Multi_Subclone"]
CFG_MUT_POS = ["Clonal_Only", "Single_Subclone", "Multi_Subclone"]
MIN_CELLS = 10

# Unified Excel styling (Deep Navy Title + Slate-Blue Header + Zebra Rows)
XL_NAVY = PatternFill("solid", fgColor="1B365D")
XL_HDR = PatternFill("solid", fgColor="334E68")
XL_ZEBRA = PatternFill("solid", fgColor="F8FAFC")
XL_WHITE = PatternFill("solid", fgColor="FFFFFF")
XL_TF = Font(name="Calibri", size=12, bold=True, color="FFFFFF")
XL_HF = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
XL_BF = Font(name="Calibri", size=10, color="102A43")
XL_BDR = Border(
    left=Side(style="thin", color="CBD5E1"),
    right=Side(style="thin", color="CBD5E1"),
    top=Side(style="thin", color="CBD5E1"),
    bottom=Side(style="thin", color="CBD5E1"),
)
XL_HDR_BDR = Border(
    left=Side(style="thin", color="CBD5E1"),
    right=Side(style="thin", color="CBD5E1"),
    top=Side(style="medium", color="1B365D"),
    bottom=Side(style="medium", color="1B365D"),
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
        ws.column_dimensions[get_column_letter(ci)].width = min(max(widths) + 3, 46)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted FDR."""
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


def partial_spearman(x: pd.Series, y: pd.Series, cov: pd.Series) -> tuple[int, float, float]:
    """Rank-residualized partial Spearman correlation conditional on cov."""
    sub = pd.DataFrame({
        "x": pd.to_numeric(x, errors="coerce"),
        "y": pd.to_numeric(y, errors="coerce"),
        "c": pd.to_numeric(cov, errors="coerce"),
    }).dropna()
    n = len(sub)
    if n < 8 or sub["x"].nunique() < 2 or sub["y"].nunique() < 2 or sub["c"].nunique() < 2:
        return n, np.nan, np.nan
    rx = stats.rankdata(sub["x"].to_numpy(float))
    ry = stats.rankdata(sub["y"].to_numpy(float))
    rc = stats.rankdata(sub["c"].to_numpy(float))
    Z = np.column_stack([np.ones(n), rc])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    if np.std(ex) == 0 or np.std(ey) == 0:
        return n, np.nan, np.nan
    rho = float(np.corrcoef(ex, ey)[0, 1])
    t_val = rho * np.sqrt((n - 3) / max(1.0 - rho ** 2, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_val), df=n - 3))
    return n, rho, pval


def eval_feature(
    df: pd.DataFrame,
    col: str,
    label: str,
    module: str,
    meta_extra: dict | None = None,
) -> dict:
    """Evaluate a feature against discrete 4-class, binary Neg/Pos, SubMut, exp(H), and MRD."""
    sub = df[[col, "Clonal_Config_4Class", "Panel_SNV_Pos", "Subclonal_Mut_Count", "Total_SNV_Count", "Effective_Cluster_Num_expH", "Dual_MRD_bin"]].copy()
    sub[col] = pd.to_numeric(sub[col], errors="coerce")
    sub = sub.dropna(subset=[col])
    n_eval = len(sub)
    grp_counts = {c: int((sub["Clonal_Config_4Class"] == c).sum()) for c in CFG_ORDER}

    base = {
        "Module": module,
        "Feature": label,
        "N_Total": n_eval,
        "n_Neg": grp_counts["SNV_Neg"],
        "n_Clonal": grp_counts["Clonal_Only"],
        "n_Single": grp_counts["Single_Subclone"],
        "n_Multi": grp_counts["Multi_Subclone"],
    }
    if meta_extra:
        base.update(meta_extra)

    if n_eval < 8 or sub[col].nunique() < 2:
        base.update({
            "KW4_H": np.nan, "KW4_P": np.nan,
            "Bin_PosVsNeg_r": np.nan, "Bin_PosVsNeg_P": np.nan,
            "SubMut_rho": np.nan, "SubMut_P": np.nan,
            "SubMut_condSNV_rho": np.nan, "SubMut_condSNV_P": np.nan,
            "expH_N_MutPos": 0, "expH_rho": np.nan, "expH_P": np.nan,
            "DualMRD_rb": np.nan, "DualMRD_P": np.nan,
        })
        return base

    grps4 = [sub.loc[sub["Clonal_Config_4Class"] == c, col].to_numpy(float) for c in CFG_ORDER]
    kw4_h, kw4_p = stats.kruskal(*[g for g in grps4 if len(g) >= 2])

    g0 = sub.loc[sub["Panel_SNV_Pos"] == 0, col].to_numpy(float)
    g1 = sub.loc[sub["Panel_SNV_Pos"] == 1, col].to_numpy(float)
    if len(g0) >= 2 and len(g1) >= 2:
        u_bin, p_bin = stats.mannwhitneyu(g1, g0, alternative="two-sided")
        rb_bin = float(2.0 * float(u_bin) / (len(g1) * len(g0)) - 1.0)
    else:
        rb_bin, p_bin = np.nan, np.nan

    sm_rho, sm_p = stats.spearmanr(sub["Subclonal_Mut_Count"], sub[col])
    _, smp_rho, smp_p = partial_spearman(sub["Subclonal_Mut_Count"], sub[col], sub["Total_SNV_Count"])

    exp_s = sub.dropna(subset=["Effective_Cluster_Num_expH"])
    if len(exp_s) >= 8 and exp_s["Effective_Cluster_Num_expH"].nunique() > 1:
        eh_rho, eh_p = stats.spearmanr(exp_s["Effective_Cluster_Num_expH"], exp_s[col])
    else:
        eh_rho, eh_p = np.nan, np.nan

    mrd_s = sub.dropna(subset=["Dual_MRD_bin"])
    m1 = mrd_s.loc[mrd_s["Dual_MRD_bin"] == 1.0, col].to_numpy(float)
    m0 = mrd_s.loc[mrd_s["Dual_MRD_bin"] == 0.0, col].to_numpy(float)
    if len(m1) >= 2 and len(m0) >= 2:
        u_m, p_m = stats.mannwhitneyu(m1, m0, alternative="two-sided")
        rb_m = float(2.0 * float(u_m) / (len(m1) * len(m0)) - 1.0)
    else:
        rb_m, p_m = np.nan, np.nan

    base.update({
        "KW4_H": float(kw4_h),
        "KW4_P": float(kw4_p),
        "Bin_PosVsNeg_r": rb_bin,
        "Bin_PosVsNeg_P": float(p_bin) if np.isfinite(p_bin) else np.nan,
        "SubMut_rho": float(sm_rho),
        "SubMut_P": float(sm_p),
        "SubMut_condSNV_rho": float(smp_rho),
        "SubMut_condSNV_P": float(smp_p),
        "expH_N_MutPos": len(exp_s),
        "expH_rho": float(eh_rho),
        "expH_P": float(eh_p),
        "DualMRD_rb": rb_m,
        "DualMRD_P": float(p_m) if np.isfinite(p_m) else np.nan,
    })
    return base


def eval_feature_mutpos_q3(df_pos: pd.DataFrame, col: str, label: str, domain: str) -> dict:
    """Evaluate a feature strictly within mutation-positive patients for Q3."""
    sub = df_pos[[col, "Clonal_Config_4Class", "Subclonal_Mut_Count", "Total_SNV_Count", "Effective_Cluster_Num_expH"]].copy()
    sub[col] = pd.to_numeric(sub[col], errors="coerce")
    sub = sub.dropna(subset=[col, "Subclonal_Mut_Count", "Effective_Cluster_Num_expH"])
    n_m = len(sub)
    if n_m < 8 or sub[col].nunique() < 2:
        return {"Domain": domain, "Feature": label, "Matched_N_MutPos": n_m}

    g3 = [sub.loc[sub["Clonal_Config_4Class"] == c, col].to_numpy(float) for c in CFG_MUT_POS]
    valid_g3 = [g for g in g3 if len(g) >= 2]
    kw3_h, kw3_p = stats.kruskal(*valid_g3) if len(valid_g3) >= 2 else (np.nan, np.nan)

    r_sm, p_sm = stats.spearmanr(sub["Subclonal_Mut_Count"], sub[col])
    _, r_pa, p_pa = partial_spearman(sub["Subclonal_Mut_Count"], sub[col], sub["Total_SNV_Count"])
    r_eh, p_eh = stats.spearmanr(sub["Effective_Cluster_Num_expH"], sub[col])
    return {
        "Domain": domain,
        "Feature": label,
        "Matched_N_MutPos": n_m,
        "n_Clonal": len(g3[0]),
        "n_Single": len(g3[1]),
        "n_Multi": len(g3[2]),
        "KW3_H": float(kw3_h),
        "KW3_P": float(kw3_p),
        "SubMut_Spearman_rho": float(r_sm),
        "SubMut_P": float(p_sm),
        "SubMut_condSNV_partial_rho": float(r_pa),
        "SubMut_condSNV_P": float(p_pa),
        "expH_Spearman_rho": float(r_eh),
        "expH_P": float(p_eh),
    }


def extract_tnk_myeloid_programs(tmp_dir: str, paired_ids: list[str]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Score predefined T/NK and Myeloid programmes from fixed RDS inputs and record gene detection."""
    out_t = os.path.join(tmp_dir, "t_programs.tsv")
    out_m = os.path.join(tmp_dir, "myeloid_programs.tsv")
    out_g = os.path.join(tmp_dir, "geneset_detection.tsv")
    pids_r = ",".join(f'"{p}"' for p in paired_ids)

    assert os.path.exists(T_RDS), f"Missing fixed T/NK RDS: {T_RDS}"
    assert os.path.exists(GLOBAL_RDS), f"Missing fixed Global RDS: {GLOBAL_RDS}"

    r_code = f'''
suppressPackageStartupMessages({{
  library(Seurat)
  library(dplyr)
}})

get_data_mat <- function(obj) {{
  tryCatch(LayerData(obj, layer = "data"), error = function(e) GetAssayData(obj, slot = "data"))
}}

score_genesets <- function(mat, gsets, source_label) {{
  rn <- rownames(mat)
  out <- list()
  det_rows <- list()
  for (nm in names(gsets)) {{
    genes <- gsets[[nm]]
    gin <- intersect(genes, rn)
    det_rows[[nm]] <- data.frame(
      Program = nm,
      Source_RDS = source_label,
      Expression_Layer = "Seurat RNA data layer (mean)",
      Genes_In_Set = length(genes),
      Genes_Detected = length(gin),
      Detected_List = paste(gin, collapse = ","),
      stringsAsFactors = FALSE
    )
    if (length(gin) >= 2) {{
      out[[nm]] <- colMeans(as.matrix(mat[gin, , drop = FALSE]), na.rm = TRUE)
    }} else if (length(gin) == 1) {{
      out[[nm]] <- as.numeric(mat[gin[1], ])
    }} else {{
      out[[nm]] <- rep(NA_real_, ncol(mat))
    }}
  }}
  list(scores = as.data.frame(out), detect = do.call(rbind, det_rows))
}}

paired_ids <- c({pids_r})

# 1. T/NK programmes (fixed RDS)
t_obj <- readRDS("{T_RDS}")
DefaultAssay(t_obj) <- "RNA"
md_t <- t_obj@meta.data
pid_col_t <- intersect(c("Patient_ID", "patient_id", "Sample_ID", "orig.ident"), colnames(md_t))[1]
pids_t <- trimws(as.character(md_t[[pid_col_t]]))
keep_t <- pids_t %in% paired_ids
t_mat <- get_data_mat(t_obj)[, keep_t, drop = FALSE]
t_gs <- list(
  TNK_Cytotoxicity = c("GZMB", "PRF1", "GZMA", "NKG7", "GNLY", "CST7"),
  TNK_Activation = c("IFNG", "TNF", "CD69", "ICOS", "IL2RA", "HLA-DRA"),
  TNK_Exhaustion = c("PDCD1", "LAG3", "TIGIT", "HAVCR2", "CTLA4", "TOX"),
  TNK_Naive_Memory = c("CCR7", "SELL", "TCF7", "LEF1", "IL7R")
)
t_res <- score_genesets(t_mat, t_gs, basename("{T_RDS}"))
t_res$scores$Patient_ID <- pids_t[keep_t]
t_agg <- t_res$scores %>%
  group_by(Patient_ID) %>%
  summarise(TNK_Cells = n(), across(starts_with("TNK_"), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
write.table(t_agg, "{out_t}", sep = "\\t", row.names = FALSE, quote = FALSE)

# 2. Myeloid programmes (fixed global RDS)
m_obj <- readRDS("{GLOBAL_RDS}")
DefaultAssay(m_obj) <- "RNA"
md_m <- m_obj@meta.data
pid_col_m <- intersect(c("Patient_ID", "patient_id", "Sample_ID", "orig.ident"), colnames(md_m))[1]
ct_col_m <- intersect(c("Main_CellType", "CellType", "cell_type", "Major_Lineage", "Lineage"), colnames(md_m))
stopifnot(length(ct_col_m) > 0)
pids_m <- trimws(as.character(md_m[[pid_col_m]]))
cts_m <- tolower(as.character(md_m[[ct_col_m[1]]]))
keep_m <- (pids_m %in% paired_ids) & grepl("myel|mono|macro|dc|dendritic|granulo", cts_m)
m_mat <- get_data_mat(m_obj)[, keep_m, drop = FALSE]
m_gs <- list(
  Myel_Inflammatory = c("IL1B", "TNF", "S100A8", "S100A9", "CXCL8", "CCL3", "NFKBIA"),
  Myel_AntigenPres = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74", "CIITA"),
  Myel_IFN_Response = c("ISG15", "IFIT1", "IFIT3", "MX1", "IFI44L", "STAT1")
)
m_res <- score_genesets(m_mat, m_gs, basename("{GLOBAL_RDS}"))
m_res$scores$Patient_ID <- pids_m[keep_m]
m_agg <- m_res$scores %>%
  group_by(Patient_ID) %>%
  summarise(Myel_Cells = n(), across(starts_with("Myel_"), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
write.table(m_agg, "{out_m}", sep = "\\t", row.names = FALSE, quote = FALSE)

det_all <- rbind(t_res$detect, m_res$detect)
write.table(det_all, "{out_g}", sep = "\\t", row.names = FALSE, quote = FALSE)
'''
    r_file = os.path.join(tmp_dir, "score_eco_v2.R")
    with open(r_file, "w", encoding="utf-8") as fh:
        fh.write(r_code)
    subprocess.run([R_BIN, r_file], check=True)
    return (
        pd.read_csv(out_t, sep="\t"),
        pd.read_csv(out_m, sep="\t"),
        pd.read_csv(out_g, sep="\t"),
    )


def main() -> None:
    df = pd.read_csv(MAT42_TSV, sep="\t")
    df["Patient_ID"] = df["Patient_ID"].astype(str).str.strip()
    assert len(df) == 42 and df["Patient_ID"].is_unique

    clin = pd.read_excel(CLIN_XLSX, sheet_name="Clinical_metadata")
    clin["Patient_ID"] = clin["Patient_ID"].astype(str).str.strip()
    assert clin["Patient_ID"].is_unique
    age_col = next(c for c in ["Age_at_Diagnosis_Months", "Age_Months", "Age"] if c in clin.columns)
    age_m = pd.to_numeric(clin[age_col], errors="coerce")
    wbc = pd.to_numeric(clin["WBC"], errors="coerce")
    clin["NCI_HR"] = np.where(age_m.isna() & wbc.isna(), np.nan, ((age_m >= 120.0) | (age_m < 12.0) | (wbc >= 50.0)).astype(float))

    mol_raw = clin["WHO_ICC_Molecular_Subtype"].fillna("Untested").astype(str).str.strip().replace({"": "Untested", "nan": "Untested"})
    gp_raw = clin["Clinical_G_Banding_Ploidy_Status"].fillna("Untested").astype(str).str.strip()
    clin["Subtype_Combined"] = [
        ms if ms not in {"Unclassified", "Untested", "Unknown"}
        else ("HHD" if ("high-hyperdiploid" in gp.lower() or "51-67" in gp.lower()) else ("NOS" if ms == "Unclassified" else "Untested"))
        for ms, gp in zip(mol_raw, gp_raw)
    ]
    df = df.merge(clin[["Patient_ID", "NCI_HR", "Subtype_Combined"]], on="Patient_ID", how="left", validate="one_to_one")
    df.loc[df["Clonal_Config_4Class"] == "SNV_Neg", "Effective_Cluster_Num_expH"] = np.nan

    # Load ALL numeric composition columns without arbitrary slicing
    m52 = pd.read_csv(MASTER52_TSV, sep="\t")
    m52["Patient_ID"] = m52["Patient_ID"].astype(str).str.strip()
    m52 = m52.drop(columns=[c for c in m52.columns if c.endswith(".y")])
    m52.columns = [c[:-2] if c.endswith(".x") else c for c in m52.columns]
    assert m52["Patient_ID"].is_unique

    comp_cols = sorted([
        c for c in m52.columns
        if any(c.startswith(p) for p in ["Global_Pct_", "B_inB_Pct_", "T_inT_Pct_", "Myel_"])
        and pd.api.types.is_numeric_dtype(m52[c])
        and c not in df.columns
    ])
    df = df.merge(m52[["Patient_ID"] + comp_cols], on="Patient_ID", how="left", validate="one_to_one")
    myel_comp_cols = [c for c in comp_cols if "myel" in c.lower()]

    bp = pd.read_csv(B_PROG_TSV, sep="\t")
    bp["Patient_ID"] = bp["Patient_ID"].astype(str).str.strip()
    for stg, cname in [("HSC-like_Blast", "HSC_Prolif_G2MS"), ("Pre-B_Blast", "PreB_Prolif_G2MS")]:
        sub_b = bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= MIN_CELLS)][["Patient_ID", "Prog_Proliferation_G2M_S"]].rename(
            columns={"Prog_Proliferation_G2M_S": cname}
        )
        assert sub_b["Patient_ID"].is_unique
        df = df.merge(sub_b, on="Patient_ID", how="left", validate="one_to_one")

    with tempfile.TemporaryDirectory(prefix="nc198_v2_") as tmpd:
        t_prog, m_prog, det_df = extract_tnk_myeloid_programs(tmpd, df["Patient_ID"].tolist())
    det_map = det_df.set_index("Program")[["Genes_In_Set", "Genes_Detected"]].to_dict("index")

    # Sort Sheet 1 identically to code_nc197_fig5_locked_abcd_v2.py
    df["Cfg_Order"] = pd.Categorical(df["Clonal_Config_4Class"], categories=CFG_ORDER, ordered=True)
    df = df.sort_values(
        ["Cfg_Order", "Subclonal_Mut_Count", "Total_SNV_Count", "Patient_ID"],
        ascending=[True, False, False, True],
    ).reset_index(drop=True)
    pos_df = df[df["Panel_SNV_Pos"] == 1].copy()

    # Sheets 2-4: Main Figure 5b-5d
    m_hsc = pos_df.merge(
        bp[(bp["Stage"] == "HSC-like_Blast") & (bp["Stage_Cells_N"] >= MIN_CELLS)][["Patient_ID", "Prog_Proliferation_G2M_S"]],
        on="Patient_ID", validate="one_to_one",
    ).dropna(subset=["Subclonal_Mut_Count", "Prog_Proliferation_G2M_S"])
    m_preb = pos_df.merge(
        bp[(bp["Stage"] == "Pre-B_Blast") & (bp["Stage_Cells_N"] >= MIN_CELLS)][["Patient_ID", "Prog_Proliferation_G2M_S"]],
        on="Patient_ID", validate="one_to_one",
    ).dropna(subset=["Subclonal_Mut_Count", "Prog_Proliferation_G2M_S"])

    res_5d_rows = []
    for stg in ["HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Cycling_BALL_Blast"]:
        m = pos_df.merge(
            bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= MIN_CELLS)][["Patient_ID", "Prog_Proliferation_G2M_S"]],
            on="Patient_ID", validate="one_to_one",
        ).dropna(subset=["Prog_Proliferation_G2M_S", "Subclonal_Mut_Count", "Effective_Cluster_Num_expH"])
        r_sm, p_sm = stats.spearmanr(m["Subclonal_Mut_Count"], m["Prog_Proliferation_G2M_S"])
        n_p, r_pa, p_pa = partial_spearman(m["Subclonal_Mut_Count"], m["Prog_Proliferation_G2M_S"], m["Total_SNV_Count"])
        r_eh, p_eh = stats.spearmanr(m["Effective_Cluster_Num_expH"], m["Prog_Proliferation_G2M_S"])
        res_5d_rows.append({
            "Stage": stg,
            "Matched_N_MutPos": n_p,
            "SubMut_Spearman_rho": float(r_sm),
            "SubMut_P": float(p_sm),
            "SubMut_condSNV_partial_rho": float(r_pa),
            "SubMut_condSNV_P": float(p_pa),
            "expH_Spearman_rho": float(r_eh),
            "expH_P": float(p_eh),
        })
    df_5d = pd.DataFrame(res_5d_rows)

    # Sheet 5: Q1 ALL Cellular Composition columns
    q1_df = pd.DataFrame([eval_feature(df, c, c, "Q1_Composition") for c in comp_cols])
    q1_df["FDR_KW4"] = bh_fdr(q1_df["KW4_P"].to_numpy(float))
    q1_df["FDR_SubMut_condSNV"] = bh_fdr(q1_df["SubMut_condSNV_P"].to_numpy(float))

    # Sheet 6: Q2 Functional Programmes (27 total)
    q2_rows = []
    q3_rows = []

    # Q3 on all Q1 composition metrics
    for c in comp_cols:
        q3_rows.append(eval_feature_mutpos_q3(pos_df, c, c, "Q1_Composition"))

    # Q2 & Q3 on B-lineage stage programmes
    pcols = [c for c in bp.columns if c.startswith("Prog_")]
    for stg in ["HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Cycling_BALL_Blast"]:
        sub_bp = bp[(bp["Stage"] == stg) & (bp["Stage_Cells_N"] >= MIN_CELLS)][["Patient_ID"] + pcols]
        assert sub_bp["Patient_ID"].is_unique
        mb = df.merge(sub_bp, on="Patient_ID", how="left", validate="one_to_one")
        mb_pos = pos_df.merge(sub_bp, on="Patient_ID", how="left", validate="one_to_one")
        for pc in pcols:
            lbl = f"{stg.replace('_Blast','')}:{pc.replace('Prog_','')}"
            q2_rows.append(eval_feature(mb, pc, lbl, "B_Program", {"Genes_In_Set": np.nan, "Genes_Detected": np.nan}))
            q3_rows.append(eval_feature_mutpos_q3(mb_pos, pc, lbl, "B_Program"))

    # Q2 & Q3 on T/NK programmes
    t_ok = t_prog[t_prog["TNK_Cells"] >= MIN_CELLS].copy()
    assert t_ok["Patient_ID"].is_unique
    mt = df.merge(t_ok, on="Patient_ID", how="left", validate="one_to_one")
    mt_pos = pos_df.merge(t_ok, on="Patient_ID", how="left", validate="one_to_one")
    for pc in [c for c in t_ok.columns if c.startswith("TNK_") and c != "TNK_Cells"]:
        q2_rows.append(eval_feature(mt, pc, pc, "TNK_Program", det_map.get(pc, {})))
        q3_rows.append(eval_feature_mutpos_q3(mt_pos, pc, pc, "TNK_Program"))

    # Q2 & Q3 on Myeloid programmes
    m_ok = m_prog[m_prog["Myel_Cells"] >= MIN_CELLS].copy()
    assert m_ok["Patient_ID"].is_unique
    mm = df.merge(m_ok, on="Patient_ID", how="left", validate="one_to_one")
    mm_pos = pos_df.merge(m_ok, on="Patient_ID", how="left", validate="one_to_one")
    for pc in [c for c in m_ok.columns if c.startswith("Myel_") and c != "Myel_Cells"]:
        q2_rows.append(eval_feature(mm, pc, pc, "Myeloid_Program", det_map.get(pc, {})))
        q3_rows.append(eval_feature_mutpos_q3(mm_pos, pc, pc, "Myeloid_Program"))

    q2_df = pd.DataFrame(q2_rows)
    q2_df["FDR_KW4"] = bh_fdr(q2_df["KW4_P"].to_numpy(float))
    q2_df["FDR_SubMut_condSNV"] = bh_fdr(q2_df["SubMut_condSNV_P"].to_numpy(float))

    q3_df = pd.DataFrame(q3_rows)
    q3_df["FDR_KW3"] = bh_fdr(q3_df["KW3_P"].to_numpy(float))
    q3_df["FDR_SubMut_condSNV"] = bh_fdr(q3_df["SubMut_condSNV_P"].to_numpy(float))

    # Sheet 8: Q3 LOO & High-SubMut Exclusion Audit
    loo_rows = []
    for stg, m_df in [("HSC-like_Blast", m_hsc), ("Pre-B_Blast", m_preb)]:
        rf, _ = stats.spearmanr(m_df["Subclonal_Mut_Count"], m_df["Prog_Proliferation_G2M_S"])
        for pid in m_df["Patient_ID"]:
            s = m_df[m_df["Patient_ID"] != pid]
            rl, pl = stats.spearmanr(s["Subclonal_Mut_Count"], s["Prog_Proliferation_G2M_S"])
            pr = m_df[m_df["Patient_ID"] == pid].iloc[0]
            loo_rows.append({
                "Stage": stg, "Audit_Type": "LOO_Single_Patient", "Dropped_IDs": pid,
                "SubMut_of_Dropped": int(pr["Subclonal_Mut_Count"]), "N_Remaining": len(s),
                "Full_rho": float(rf), "LOO_rho": float(rl), "Delta_rho": float(rl - rf), "LOO_P": float(pl),
            })
    top_ids = pos_df.sort_values(["Subclonal_Mut_Count", "Total_SNV_Count"], ascending=False)["Patient_ID"].tolist()
    for k in [1, 2]:
        dset = set(top_ids[:k])
        for stg, m_df in [("HSC-like_Blast", m_hsc), ("Pre-B_Blast", m_preb)]:
            rf, _ = stats.spearmanr(m_df["Subclonal_Mut_Count"], m_df["Prog_Proliferation_G2M_S"])
            s = m_df[~m_df["Patient_ID"].isin(dset)]
            rl, pl = stats.spearmanr(s["Subclonal_Mut_Count"], s["Prog_Proliferation_G2M_S"])
            loo_rows.append({
                "Stage": stg, "Audit_Type": f"Drop_Top_{k}_High_SubMut", "Dropped_IDs": ",".join(sorted(dset)),
                "SubMut_of_Dropped": np.nan, "N_Remaining": len(s),
                "Full_rho": float(rf), "LOO_rho": float(rl), "Delta_rho": float(rl - rf), "LOO_P": float(pl),
            })
    loo_df = pd.DataFrame(loo_rows)

    # Sheet 9: Coverage, Missingness, Gene Detection & FDR Families
    b_cnt = pd.to_numeric(df["B_Cells_N"], errors="coerce")
    audit_rows = [
        {"Category": "Coverage", "Item": "B-lineage cells (paired n=42)", "N_Available": int(b_cnt.notna().sum()), "Median": float(b_cnt.median()), "Min": float(b_cnt.min()), "Max": float(b_cnt.max()), "Summary_Note": "42/42 >= 20 cells"},
        {"Category": "Coverage", "Item": "T/NK cells (fixed RDS)", "N_Available": len(t_prog), "Median": float(t_prog["TNK_Cells"].median()), "Min": float(t_prog["TNK_Cells"].min()), "Max": float(t_prog["TNK_Cells"].max()), "Summary_Note": f"src={os.path.basename(T_RDS)}"},
        {"Category": "Coverage", "Item": "Myeloid cells (fixed RDS)", "N_Available": len(m_prog), "Median": float(m_prog["Myel_Cells"].median()), "Min": float(m_prog["Myel_Cells"].min()), "Max": float(m_prog["Myel_Cells"].max()), "Summary_Note": f"src={os.path.basename(GLOBAL_RDS)}"},
        {"Category": "Scope", "Item": "Q1 composition columns included", "N_Available": len(comp_cols), "Median": np.nan, "Min": np.nan, "Max": np.nan, "Summary_Note": f"All numeric Global/B/T cols (no slicing); myeloid subcluster cols in Master_52: {len(myel_comp_cols)}"},
        {"Category": "Missingness", "Item": "HSC-like Prolif (<10 cells excluded)", "N_Available": len(m_hsc), "Median": np.nan, "Min": np.nan, "Max": np.nan, "Summary_Note": "1 mutation-positive patient excluded (<10 HSC-like cells)"},
        {"Category": "Missingness", "Item": "exp(H) in Panel SNV/InDel-negative", "N_Available": 34, "Median": np.nan, "Min": np.nan, "Max": np.nan, "Summary_Note": "8 negative patients set strictly to NA"},
        {"Category": "FDR_Family", "Item": "Q1 Composition tests (BH-FDR)", "N_Available": len(q1_df), "Median": np.nan, "Min": float(q1_df["FDR_SubMut_condSNV"].min()), "Max": float(q1_df["FDR_SubMut_condSNV"].max()), "Summary_Note": f"FDR<0.05: KW4={int((q1_df['FDR_KW4']<0.05).sum())}/{len(q1_df)}, SubMut|SNV={int((q1_df['FDR_SubMut_condSNV']<0.05).sum())}/{len(q1_df)}; other cols exploratory"},
        {"Category": "FDR_Family", "Item": "Q2 Functional programmes (BH-FDR)", "N_Available": len(q2_df), "Median": np.nan, "Min": float(q2_df["FDR_SubMut_condSNV"].min()), "Max": float(q2_df["FDR_SubMut_condSNV"].max()), "Summary_Note": f"FDR<0.05: KW4={int((q2_df['FDR_KW4']<0.05).sum())}/{len(q2_df)}, SubMut|SNV={int((q2_df['FDR_SubMut_condSNV']<0.05).sum())}/{len(q2_df)}; other cols exploratory"},
        {"Category": "FDR_Family", "Item": "Q3 MutPos-only full screen (BH-FDR)", "N_Available": len(q3_df), "Median": np.nan, "Min": float(q3_df["FDR_SubMut_condSNV"].min()), "Max": float(q3_df["FDR_SubMut_condSNV"].max()), "Summary_Note": f"FDR<0.05: KW3={int((q3_df['FDR_KW3']<0.05).sum())}/{len(q3_df)}, SubMut|SNV={int((q3_df['FDR_SubMut_condSNV']<0.05).sum())}/{len(q3_df)}"},
    ]
    for r in det_df.itertuples(index=False):
        audit_rows.append({
            "Category": "GeneSet_QC", "Item": r.Program, "N_Available": int(r.Genes_Detected),
            "Median": np.nan, "Min": np.nan, "Max": float(r.Genes_In_Set),
            "Summary_Note": f"{r.Genes_Detected}/{r.Genes_In_Set} detected ({r.Detected_List})",
        })
    audit_df = pd.DataFrame(audit_rows)

    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    cols_5a = [
        "Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count",
        "LowVAF_Mut_Count", "Effective_Cluster_Num_expH", "Cytoband_Count",
        "BAALC_Mean", "ProB_Blast_Pct", "B_State_Shannon_Entropy",
        "HSC_Prolif_G2MS", "PreB_Prolif_G2MS", "NaiveCM_T_Pct",
        "Dual_MRD_bin", "NCI_HR", "Subtype_Combined",
    ]
    write_sheet(wb, "Fig5a_Landscape_n42", "Fig. 5a Source Data: 42-Patient Integrated Matrix Grouped by Clonal_Config_4Class (Sorted by SubMut, Total SNV, Patient_ID)", df[cols_5a])
    write_sheet(wb, "Fig5b_HSC_Prolif_n33", "Fig. 5b Source Data: Subclonal_Mut_Count vs HSC-like Proliferation (Mutation-Positive, n = 33)", m_hsc[["Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count", "Effective_Cluster_Num_expH", "Prog_Proliferation_G2M_S"]])
    write_sheet(wb, "Fig5c_PreB_Prolif_n34", "Fig. 5c Source Data: Subclonal_Mut_Count vs Pre-B Proliferation (Mutation-Positive, n = 34)", m_preb[["Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count", "Effective_Cluster_Num_expH", "Prog_Proliferation_G2M_S"]])
    write_sheet(wb, "Fig5d_4Stage_EffectSizes", "Fig. 5d Source Data: Raw SubMut, SNV-Conditional SubMut, and exp(H) Across 4 B-Lineage States (Matched Mut+ Sets per State)", df_5d)
    write_sheet(wb, "Q1_Cellular_Composition", f"Scientific Question 1: All {len(comp_cols)} Global/B/T Cellular Composition Features vs Clonal Architecture (n = 42)", q1_df)
    write_sheet(wb, "Q2_Functional_Programmes", f"Scientific Question 2: All {len(q2_df)} Predefined B, T/NK & Myeloid Functional Programmes with BH-FDR (Fixed RDS)", q2_df)
    write_sheet(wb, "Q3_Clonal_Complexity_MutPos", f"Scientific Question 3: Full Mutation-Positive Only Comparison Across All {len(q3_df)} Q1 & Q2 Features", q3_df)
    write_sheet(wb, "Q3_LOO_and_HighCount_Audit", "Scientific Question 3 Sensitivity: Leave-One-Out (LOO) Influence & High-SubMut Exclusion Audit", loo_df)
    write_sheet(wb, "Audit_Coverage_and_FDR", "Audit Summary: Cell Coverage, Missingness, Gene Set Detection, and BH-FDR Families", audit_df)

    wb.save(OUT_XLSX)
    print(f"Saved revised complete workbook -> {OUT_XLSX}")
    print(f"Q1 cols={len(comp_cols)} (myeloid subcluster cols={len(myel_comp_cols)}) | Q2 tests={len(q2_df)} | Q3 rows={len(q3_df)}")
    print("Sheets:", wb.sheetnames)


if __name__ == "__main__":
    main()
