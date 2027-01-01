#!/usr/bin/env python3
import pandas as pd
from scipy import stats

NOPHO_XLSX = "/data/BALL_processed/NC_revision_1st/external_validation/01_NOPHO_ALL2008_Leukemia2025/NOPHO_ALL2008_Leukemia2025_MOESM2_SuppTables.xlsx"
REF_XLSX = "/data/BALL_processed/NC_revision_1st/Panel_and_WES_Target_Region_Reference.xlsx"

xl = pd.ExcelFile(NOPHO_XLSX)
print("Sheets:", xl.sheet_names)

clin = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable1_response_groups", skiprows=5)
print("\n--- SuppTable1_response_groups columns ---")
print(clin.columns.tolist())
print("Shape:", clin.shape)
print(clin.head(5).to_string())

for col in clin.columns:
    if col != "Patient ID" and clin[col].nunique(dropna=False) <= 15:
        vc = clin[col].fillna("NA").value_counts().to_dict()
        print(f"  [{col}]: {vc}")

sub = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable_2_fusion_clas", skiprows=4)
print("\n--- SuppTable_2_fusion_clas columns ---")
print(sub.columns.tolist())
print("Shape:", sub.shape)
print(sub.head(5).to_string())

s1 = pd.read_excel(REF_XLSX, sheet_name="1_Panel_242_Gene_List", header=2)
g_col = next((c for c in s1.columns if "gene" in c.lower()), None)
panel_242 = {str(x).strip().upper() for x in s1[g_col].dropna()}

snv_wgs = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable3_SNV_InDel", skiprows=3)
snv_pan = pd.read_excel(NOPHO_XLSX, sheet_name="SuppTable17_SNV_InDel_panelseq", skiprows=3)
print("\n--- SNV tables ---")
print("WGS cols:", snv_wgs.columns.tolist(), "rows:", len(snv_wgs))
print("Panel cols:", snv_pan.columns.tolist(), "rows:", len(snv_pan))

snv_all = pd.concat([snv_wgs, snv_pan], ignore_index=True)
snv_all["PID"] = snv_all["Patient ID"].astype(str).str.strip()
snv_all["GENE"] = snv_all["Mutated gene(s)"].fillna("").astype(str).str.strip().str.upper()

clin_clean = clin[clin["Patient ID"].notna() & (clin["Patient ID"].astype(str).str.strip() != "nan")].copy()
clin_clean["PID"] = clin_clean["Patient ID"].astype(str).str.strip()
pids = set(clin_clean["PID"])

p242_snv = snv_all[snv_all["PID"].isin(pids) & snv_all["GENE"].isin(panel_242)]
p242_pos_pids = set(p242_snv["PID"])
clin_clean["P242_SNV_Silent"] = (~clin_clean["PID"].isin(p242_pos_pids)).astype(int)
clin_clean["Relapsed_Bin"] = (clin_clean["Relapsed"].fillna("").astype(str).str.strip().str.lower() == "yes").astype(int)

tot_n = len(clin_clean)
tot_rel = int(clin_clean["Relapsed_Bin"].sum())
print(f"\nTotal clinical patients: {tot_n} | Total Relapsed==Yes: {tot_rel} ({100.0*tot_rel/max(tot_n,1):.1f}%)")
print(f"Panel 242 SNV rows in cohort: {len(p242_snv)} across {len(p242_pos_pids)} patients")

for val, lbl in [(1, "Panel242_SNV_Silent (0 mut)"), (0, "Panel242_SNV_Pos (>=1 mut)")]:
    g = clin_clean[clin_clean["P242_SNV_Silent"] == val]
    gn = len(g)
    gr = int(g["Relapsed_Bin"].sum())
    print(f"  {lbl:28s}: n={gn:3d}, Relapsed={gr:2d} ({100.0*gr/max(gn,1):.1f}%)")

g1 = clin_clean[clin_clean["P242_SNV_Silent"] == 1]
g0 = clin_clean[clin_clean["P242_SNV_Silent"] == 0]
e1, n1 = int(g1["Relapsed_Bin"].sum()), len(g1)
e0, n0 = int(g0["Relapsed_Bin"].sum()), len(g0)
_, p_f = stats.fisher_exact([[e1, n1 - e1], [e0, n0 - e0]])
print(f"Fisher exact (Relapsed, Silent vs Pos): P = {p_f:.4f}")
