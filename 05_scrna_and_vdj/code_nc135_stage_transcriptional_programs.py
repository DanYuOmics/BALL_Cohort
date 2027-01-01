#!/usr/bin/env python3
"""
Phase 3 Exploration (Transcriptional Programs Within Comparable B-Cell Developmental States):
- Patient-level unit of analysis within major B-cell developmental states (e.g., Pro-B_Blast, Pre-B_Blast,
  HSC-like_Blast, Cycling_BALL_Blast), requiring >= 10 cells per patient-stage for stable pathway scoring.
- Scores 4 functional program domains (Cell-Cycle/Quiescence, B-Lineage Maturation, Stress/UPR/Oxidative,
  Apoptosis/Drug-Glucocorticoid Response) using log-normalized expression from BALL_scRNA_B_Lineage_52patients.rds.
- Compares program scores across the 4 mutation-defined clonal configurations (Kruskal-Wallis) in the
  Panel_87 ∩ scRNA52 paired cohort (N=42), and checks sensitivity to Total_SNV_Count and stage cell count.
"""

import os
import subprocess
import tempfile
import warnings
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
B_RDS = os.path.join(BASE_DIR, "BALL_scRNA_B_Lineage_52patients.rds")
MAT_TSV = os.path.join(BASE_DIR, "tpm", "fig5_phase0_phase1", "Fig5_Integrated_Patient_Matrix.tsv")
OUT_DIR = os.path.join(BASE_DIR, "tpm", "fig5_transcriptional_programs")
R_BIN = "/home/dyu/miniconda3/envs/seurat_env/bin/Rscript"
MIN_STAGE_CELLS = 10


def partial_spearman(x, y, cov):
    xa = pd.to_numeric(pd.Series(x), errors="coerce").to_numpy(dtype=float)
    ya = pd.to_numeric(pd.Series(y), errors="coerce").to_numpy(dtype=float)
    ca = pd.to_numeric(pd.Series(cov), errors="coerce").to_numpy(dtype=float)
    m = np.isfinite(xa) & np.isfinite(ya) & np.isfinite(ca)
    if m.sum() < 6 or np.std(ca[m]) == 0:
        return int(m.sum()), np.nan, np.nan
    rx = stats.rankdata(xa[m])
    ry = stats.rankdata(ya[m])
    Z = np.column_stack([np.ones(int(m.sum())), stats.rankdata(ca[m])])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    if np.std(ex) == 0 or np.std(ey) == 0:
        return int(m.sum()), np.nan, np.nan
    rho_p = float(np.corrcoef(ex, ey)[0, 1])
    df_d = int(m.sum()) - 3
    t_val = rho_p * np.sqrt(df_d / max(1.0 - rho_p ** 2, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_val), df=df_d))
    return int(m.sum()), rho_p, pval


def extract_stage_programs_r(tmp_dir):
    out_tsv = os.path.join(tmp_dir, "patient_stage_programs.tsv")
    r_code = f'''
suppressPackageStartupMessages({{
  library(Seurat)
  library(dplyr)
}})

b_obj <- readRDS("{B_RDS}")
DefaultAssay(b_obj) <- "RNA"
md <- b_obj@meta.data
pid_col <- intersect(c("Patient_ID", "patient_id", "Sample_ID", "sample_id", "orig.ident"), colnames(md))[1]
st_col <- intersect(c("B_Lineage_Stage", "B_Stage", "Stage", "Stage_Label"), colnames(md))[1]

md$Patient_ID <- trimws(as.character(md[[pid_col]]))
md$Stage <- trimws(as.character(md[[st_col]]))

# Canonical functional program gene sets (filtered to genes present in RNA assay)
prog_genes <- list(
  Prog_Proliferation_G2M_S = c("MKI67", "TOP2A", "PCNA", "MCM2", "MCM4", "MCM6", "CDK1", "CCNB1", "CCNA2", "TYMS", "STMN1", "BIRC5"),
  Prog_Quiescence_Dormancy = c("CDKN1B", "CDKN1C", "RB1", "FOXO1", "FOXO3", "TXNIP", "NR4A1", "SESN1", "DDIT4", "TSC22D1"),
  Prog_B_Maturation = c("PAX5", "EBF1", "TCF3", "IGHM", "IGHD", "CD79A", "CD79B", "MS4A1", "CD19", "VPREB1", "IGLL1", "DNTT"),
  Prog_Stress_UPR_Ox = c("XBP1", "ATF4", "ATF6", "DDIT3", "HSPA5", "HSP90B1", "CALR", "SOD1", "SOD2", "CAT", "PRDX1", "TXNRD1", "NFE2L2"),
  Prog_Apoptosis_Drug_GC = c("BCL2", "BCL2L1", "MCL1", "BAX", "BAK1", "PMAIP1", "BBC3", "NR3C1", "TSC22D3", "ABCB1", "ABCC1", "TP53")
)

rn <- rownames(b_obj)
data_mat <- GetAssayData(b_obj, layer = "data")

cell_df <- data.frame(
  Cell_ID = colnames(b_obj),
  Patient_ID = md$Patient_ID,
  Stage = md$Stage,
  stringsAsFactors = FALSE
)

for (p_name in names(prog_genes)) {{
  g_in <- intersect(prog_genes[[p_name]], rn)
  if (length(g_in) >= 2) {{
    cell_df[[p_name]] <- colMeans(as.matrix(data_mat[g_in, , drop = FALSE]), na.rm = TRUE)
  }} else if (length(g_in) == 1) {{
    cell_df[[p_name]] <- as.numeric(data_mat[g_in[1], ])
  }} else {{
    cell_df[[p_name]] <- NA_real_
  }}
}}

prog_cols <- names(prog_genes)
pat_stage <- cell_df %>%
  group_by(Patient_ID, Stage) %>%
  summarise(
    Stage_Cells_N = n(),
    across(all_of(prog_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

write.table(pat_stage, "{out_tsv}", sep="\\t", row.names=FALSE, quote=FALSE)
'''
    r_file = os.path.join(tmp_dir, "calc_stage_programs.R")
    with open(r_file, "w") as f:
        f.write(r_code)
    subprocess.run([R_BIN, r_file], check=True)
    return pd.read_csv(out_tsv, sep="\t")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    mat = pd.read_csv(MAT_TSV, sep="\t")
    mat["Patient_ID"] = mat["Patient_ID"].astype(str).str.strip()

    with tempfile.TemporaryDirectory(prefix="fig5_prog_") as tmpd:
        ps_df = extract_stage_programs_r(tmpd)
    ps_df["Patient_ID"] = ps_df["Patient_ID"].astype(str).str.strip()
    ps_df["Stage"] = ps_df["Stage"].astype(str).str.strip()

    prog_cols = [c for c in ps_df.columns if c.startswith("Prog_")]
    cfg_order = ["SNV_Neg", "Clonal_Only", "Single_Subclone", "Multi_Subclone"]

    merged = ps_df.merge(
        mat[["Patient_ID", "Clonal_Config_4Class", "Total_SNV_Count", "Subclonal_Mut_Count", "Dual_MRD_Pos", "WHO_ICC_Molecular_Subtype"]],
        on="Patient_ID",
        how="inner",
    )
    merged.to_csv(os.path.join(OUT_DIR, "Patient_Stage_Transcriptional_Programs_Paired42.tsv"), sep="\t", index=False)

    target_stages = ["Pro-B_Blast", "Pre-B_Blast", "HSC-like_Blast", "Cycling_BALL_Blast"]
    summary_rows = []

    print("=========================================================================")
    print(f"PATIENT-LEVEL TRANSCRIPTIONAL PROGRAMS WITHIN B-CELL STAGES (min {MIN_STAGE_CELLS} cells/stage)")
    print("=========================================================================")

    for st in target_stages:
        sub_st = merged[(merged["Stage"] == st) & (merged["Stage_Cells_N"] >= MIN_STAGE_CELLS)].copy()
        if len(sub_st) < 6:
            print(f"\n[Stage: {st}] Skipped (evaluable patients with >={MIN_STAGE_CELLS} cells: n={len(sub_st)})")
            continue
        print(f"\n[Stage: {st}] Evaluable paired patients with >={MIN_STAGE_CELLS} cells: N={len(sub_st)}")
        for pcol in prog_cols:
            grps = []
            grp_desc = []
            for c_lbl in cfg_order:
                vals = pd.to_numeric(sub_st.loc[sub_st["Clonal_Config_4Class"] == c_lbl, pcol], errors="coerce").dropna().to_numpy(dtype=float)
                grps.append(vals)
                if len(vals) > 0:
                    grp_desc.append(f"{c_lbl}(n={len(vals)}): med={np.median(vals):.4f}")
                else:
                    grp_desc.append(f"{c_lbl}(n=0): NA")
            v_grps = [g for g in grps if len(g) > 0]
            if len(v_grps) >= 2:
                kw_h, kw_p = stats.kruskal(*v_grps)
            else:
                kw_h, kw_p = np.nan, np.nan

            # Partial rank correlation of Subclonal_Mut_Count with program score adjusting for Total_SNV_Count & Stage_Cells_N
            _, rho_snv, p_snv = partial_spearman(sub_st["Subclonal_Mut_Count"], sub_st[pcol], sub_st["Total_SNV_Count"])
            _, rho_nc, p_nc = partial_spearman(sub_st["Subclonal_Mut_Count"], sub_st[pcol], sub_st["Stage_Cells_N"])

            print(f"  {pcol:26s} | KW P={kw_p:.4g} | SubMut|SNV rho={rho_snv:+.3f}(P={p_snv:.3g}) | SubMut|StageN rho={rho_nc:+.3f}(P={p_nc:.3g})")
            print(f"    {' ; '.join(grp_desc)}")

            summary_rows.append({
                "Stage": st,
                "Program": pcol,
                "Evaluable_N": len(sub_st),
                "KW_Stat": round(float(kw_h), 4) if np.isfinite(kw_h) else np.nan,
                "KW_P": float(kw_p) if np.isfinite(kw_p) else np.nan,
                "PartialRho_SubMut_adj_SNV": round(float(rho_snv), 4) if np.isfinite(rho_snv) else np.nan,
                "PartialP_SubMut_adj_SNV": float(p_snv) if np.isfinite(p_snv) else np.nan,
                "PartialRho_SubMut_adj_StageCells": round(float(rho_nc), 4) if np.isfinite(rho_nc) else np.nan,
                "PartialP_SubMut_adj_StageCells": float(p_nc) if np.isfinite(p_nc) else np.nan,
            })

    out_sum = os.path.join(OUT_DIR, "Stage_Programs_vs_ClonalConfig_Summary.tsv")
    pd.DataFrame(summary_rows).to_csv(out_sum, sep="\t", index=False)
    print(f"\nSaved summary -> {out_sum}")


if __name__ == "__main__":
    main()
