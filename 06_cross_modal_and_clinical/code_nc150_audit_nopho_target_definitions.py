#!/usr/bin/env python3
"""
code_nc150_audit_nopho_target_definitions.py
Read-only audit of:
1) NOPHO ALL2008: sequencing flags vs SNV_Count, search for any raw mutation
   tables or legacy 51/295 artifacts under BASE_DIR, and code_nc143 references.
2) TARGET Phase II: exact set reconciliation among (a) Clinical patients,
   (b) Confirmed diagnosis mutation-profiled patients, and (c) Patients with
   >=1 reported mutation, plus the exact attrition reason for the 137 -> 106 gap.
"""

import glob
import os
import re
from io import StringIO
import numpy as np
import pandas as pd

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
TARGET_DIR = os.path.join(BASE_DIR, "all_phase2_target_2018_pub")
NOPHO_DIR = os.path.join(BASE_DIR, "external_validation", "01_NOPHO_ALL2008_Leukemia2025")
NOPHO_MAT = os.path.join(NOPHO_DIR, "NOPHO_ALL2008_Cleaned_Patient_Matrix.tsv")
MASTER_TSV = os.path.join(BASE_DIR, "Diagnosis_Sequenced_Clinical_Master.tsv")


def read_cbio_tsv(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    df = pd.read_csv(StringIO("".join(lines)), sep="\t", low_memory=False)
    while len(df) > 0 and str(df.iloc[0, 0]).strip() in {"STRING", "NUMBER", "1", "9"}:
        df = df.iloc[1:].reset_index(drop=True)
    return df


def is_extramedullary_text(val):
    if pd.isna(val):
        return False
    s = str(val).lower()
    patterns = [
        r"\bcns\b", r"central nervous", r"testicular", r"extramedullary",
        r"chloroma", r"granulocytic sarcoma", r"mediastinal", r"lymph node",
        r"cns2", r"cns3", r"cns-2", r"cns-3",
    ]
    return any(re.search(p, s) for p in patterns)


def audit_nopho():
    print("=== 1. NOPHO Audit ===")
    print("Files in NOPHO_DIR:", sorted(os.listdir(NOPHO_DIR)) if os.path.isdir(NOPHO_DIR) else "MISSING")

    # Search for any external mutation/SNV/indel files mentioning NOPHO
    hits = []
    for p in glob.glob(os.path.join(BASE_DIR, "**", "*nopho*"), recursive=True):
        if any(k in os.path.basename(p).lower() for k in ["mut", "snv", "indel", "maf", "var", "51", "295"]):
            hits.append(p)
    print("NOPHO mutation/legacy candidate files:", sorted(set(hits)))

    # Inspect code_nc143 data sources if present
    c143 = os.path.join(BASE_DIR, "code", "code_nc143_nopho_clinical_and_p242.py")
    if os.path.exists(c143):
        with open(c143, "r", encoding="utf-8", errors="replace") as f:
            lines = [
                (i + 1, ln.rstrip())
                for i, ln in enumerate(f)
                if re.search(r"read_|tsv|csv|xlsx|snv|indel|295|51|panel", ln, re.I)
            ]
        print(f"code_nc143 relevant lines ({len(lines)} shown up to 25):")
        for ln_no, txt in lines[:25]:
            print(f"  L{ln_no}: {txt}")

    ndf = pd.read_csv(NOPHO_MAT, sep="\t", low_memory=False)
    pid_col = "Patient_ID" if "Patient_ID" in ndf.columns else "Patient ID"
    wgs = ndf["WGS"].astype(str).str.strip().str.upper().eq("X")
    pnl = ndf["Targeted panel sequencing"].astype(str).str.strip().str.upper().eq("X")
    snv = pd.to_numeric(ndf["SNV_Count"], errors="coerce")
    print("Unique patients:", ndf[pid_col].nunique(), "| rows:", len(ndf))
    print("WGS==X:", int(wgs.sum()), "| Panel==X:", int(pnl.sum()), "| WGS|Panel:", int((wgs | pnl).sum()))
    print("SNV_Count==0 overall:", int((snv == 0).sum()), "| among WGS|Panel:", int(((wgs | pnl) & (snv == 0)).sum()))
    print("SNV_Count describe (WGS|Panel):", snv[wgs | pnl].describe().to_dict())


def audit_target():
    print("\n=== 2. TARGET Set Reconciliation ===")
    pat = read_cbio_tsv(os.path.join(TARGET_DIR, "data_clinical_patient.txt"))
    smp = read_cbio_tsv(os.path.join(TARGET_DIR, "data_clinical_sample.txt"))
    mut = read_cbio_tsv(os.path.join(TARGET_DIR, "data_mutations.txt"))

    pat["PATIENT_ID"] = pat["PATIENT_ID"].astype(str).str.strip()
    smp["PATIENT_ID"] = smp["PATIENT_ID"].astype(str).str.strip()
    smp["SAMPLE_ID"] = smp["SAMPLE_ID"].astype(str).str.strip()
    mut["Tumor_Sample_Barcode"] = mut["Tumor_Sample_Barcode"].astype(str).str.strip()

    set_clinical_pat = set(pat["PATIENT_ID"])
    mut_sids = set(mut["Tumor_Sample_Barcode"])
    mut_smp = smp[smp["SAMPLE_ID"].isin(mut_sids)].copy()
    mut_smp["type_code"] = mut_smp["SAMPLE_ID"].str.split("-").str[3].str[:2]
    set_mut_pat_137 = set(mut_smp["PATIENT_ID"])

    # Check paired/duplicated patients among the 137
    dup_pids = mut_smp[mut_smp.duplicated("PATIENT_ID", keep=False)].sort_values(["PATIENT_ID", "SAMPLE_ID"])
    print(f"Set 1 Clinical patients: {len(set_clinical_pat)}")
    print(f"Set 3 Patients with >=1 reported mutation record: {len(set_mut_pat_137)} (samples={len(mut_smp)}, dup_rows={len(dup_pids)})")
    if not dup_pids.empty:
        print("  Sample paired IDs (first 6 rows):", dup_pids[["PATIENT_ID", "SAMPLE_ID", "type_code"]].head(6).to_dict("records"))

    # Replicate code_nc149 filters step by step to expose exact 137 -> 106 attrition
    age_map = dict(zip(pat["PATIENT_ID"], pd.to_numeric(pat["AGE"], errors="coerce")))
    diag_cols = [c for c in smp.columns if any(k in c.lower() for k in ["type", "disease", "site", "tissue", "cns", "extramed", "lineage", "leukemia"])]
    ext_mask = pd.Series(False, index=smp.index)
    for c in diag_cols:
        ext_mask = ext_mask | smp[c].apply(is_extramedullary_text)
    if "SAMPLE_TYPE" in smp.columns:
        ext_mask = ext_mask | smp["SAMPLE_TYPE"].astype(str).str.lower().str.contains("relapse|recur|extramed", na=False)
    ext_pids = set(smp.loc[ext_mask, "PATIENT_ID"])

    ball_mask = pd.Series(True, index=smp.index)
    for c in [col for col in smp.columns if "lineage" in col.lower() or "subtype" in col.lower() or "cancer_type" in col.lower()]:
        ball_mask = ball_mask & (~smp[c].astype(str).str.contains("t-all|t.cell", case=False, na=False))
    non_ball_pids = set(smp.loc[~ball_mask, "PATIENT_ID"])

    code_non_prim_pids = set(mut_smp.loc[~mut_smp["type_code"].isin(["09", "03"]), "PATIENT_ID"])
    age_ge22_pids = {pid for pid in set_mut_pat_137 if pd.notna(age_map.get(pid)) and age_map[pid] >= 22.0}
    missing_clin_pids = set_mut_pat_137 - set_clinical_pat

    master_t_pids = set()
    if os.path.exists(MASTER_TSV):
        mdf = pd.read_csv(MASTER_TSV, sep="\t")
        master_t_pids = set(mdf.loc[mdf["Cohort"] == "TARGET_PhaseII", "Patient_ID"].astype(str).str.strip())

    kept_106 = set_mut_pat_137 & master_t_pids
    dropped_31 = sorted(set_mut_pat_137 - master_t_pids)
    print(f"Set 2-like Master TARGET patients: {len(master_t_pids)} | overlap with 137: {len(kept_106)} | dropped from 137: {len(dropped_31)}")
    reasons = []
    for pid in dropped_31:
        r = []
        if pid in missing_clin_pids:
            r.append("missing_clinical")
        if pid in age_ge22_pids:
            r.append("age>=22")
        if pid in code_non_prim_pids:
            r.append("code_not_03_09")
        if pid in ext_pids:
            r.append("extramed_text_hit")
        if pid in non_ball_pids:
            r.append("non_ball_hit")
        if not r:
            r.append("other_sample_filter")
        reasons.append(",".join(r))
    print("Attrition breakdown (31 patients):", pd.Series(reasons).value_counts().to_dict())


def main():
    audit_nopho()
    audit_target()


if __name__ == "__main__":
    main()
