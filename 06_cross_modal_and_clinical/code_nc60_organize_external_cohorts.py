#!/usr/bin/env python3
"""
Step 46 (code_nc60): Formal Download, Integrity Verification & Directory Organization of External Validation Cohorts
- Target Root: /data/BALL_processed/NC_revision_1st/external_validation/
  1. 01_NOPHO_ALL2008_Leukemia2025/  (n=363 consecutive pediatric B-ALL; Europe PMC PMC12380598 / Leukemia 2025)
  2. 02_Brady_PanALL_NatGenet2022/  (n=2,754 pediatric ALL genomic atlas; Nature Genetics 2022, DOI: 10.1038/s41588-022-01159-z)
- Performs HTTP download (or verified reuse if local cache is intact), ZIP extraction, file size & openpyxl integrity checks,
  and exports External_Cohorts_Manifest.tsv.
"""

import os
import shutil
import urllib.request
import zipfile
from datetime import datetime
import openpyxl
import pandas as pd

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
EXT_ROOT = os.path.join(BASE_DIR, "external_validation")
DIR_NOPHO = os.path.join(EXT_ROOT, "01_NOPHO_ALL2008_Leukemia2025")
DIR_BRADY = os.path.join(EXT_ROOT, "02_Brady_PanALL_NatGenet2022")

for d in [EXT_ROOT, DIR_NOPHO, DIR_BRADY]:
    os.makedirs(d, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64)"}


def download_file(url, dest_path, timeout=90):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest_path, "wb") as f:
        shutil.copyfileobj(resp, f)


def verify_excel(xlsx_path):
    if not os.path.exists(xlsx_path) or os.path.getsize(xlsx_path) < 10000:
        return False, 0, []
    try:
        wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
        sheets = list(wb.sheetnames)
        wb.close()
        return True, len(sheets), sheets
    except Exception:
        return False, 0, []


def main():
    manifest_rows = []
    ts_now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    # =========================================================================
    # 1. NOPHO ALL2008 (Leukemia 2025, PMCID: PMC12380598)
    # =========================================================================
    nopho_zip_url = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12380598/supplementaryFiles"
    nopho_zip_path = os.path.join(DIR_NOPHO, "PMC12380598_NOPHO_ALL2008_suppl.zip")
    nopho_xlsx_path = os.path.join(DIR_NOPHO, "NOPHO_ALL2008_Leukemia2025_MOESM2_SuppTables.xlsx")

    ok_nopho, n_sheets_n, sheets_n = verify_excel(nopho_xlsx_path)
    if not ok_nopho:
        print(f"[1/2] Downloading NOPHO ALL2008 (Leukemia 2025) from Europe PMC -> {nopho_zip_path}")
        download_file(nopho_zip_url, nopho_zip_path)
        if zipfile.is_zipfile(nopho_zip_path):
            raw_extract = os.path.join(DIR_NOPHO, "raw_archive_files")
            os.makedirs(raw_extract, exist_ok=True)
            with zipfile.ZipFile(nopho_zip_path, "r") as zf:
                zf.extractall(raw_extract)
                for fn in zf.namelist():
                    if fn.endswith(".xlsx"):
                        shutil.copy2(os.path.join(raw_extract, fn), nopho_xlsx_path)
        ok_nopho, n_sheets_n, sheets_n = verify_excel(nopho_xlsx_path)

    print(f"[1/2] NOPHO ALL2008 Verified: {ok_nopho} | Size: {os.path.getsize(nopho_xlsx_path)/(1024*1024):.2f} MB | Sheets: {n_sheets_n}")
    manifest_rows.append({
        "Cohort_ID": "01_NOPHO_ALL2008",
        "Publication": "Leukemia 2025 (PMCID: PMC12380598)",
        "Cohort_Design": "Consecutive pediatric B-ALL (n=363; EOI MRD + relapse + WGS/array/panel CNV)",
        "Source_URL": nopho_zip_url,
        "Local_File_Path": nopho_xlsx_path,
        "File_Size_MB": round(os.path.getsize(nopho_xlsx_path) / (1024 * 1024), 2),
        "Verified_Excel": ok_nopho,
        "Sheet_Count": n_sheets_n,
        "Timestamp": ts_now,
    })

    # =========================================================================
    # 2. Brady et al., Nature Genetics 2022 (DOI: 10.1038/s41588-022-01159-z)
    # =========================================================================
    brady_url = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01159-z/MediaObjects/41588_2022_1159_MOESM4_ESM.xlsx"
    brady_xlsx_path = os.path.join(DIR_BRADY, "Brady_NatGenet2022_MOESM4_SuppTables.xlsx")

    ok_brady, n_sheets_b, sheets_b = verify_excel(brady_xlsx_path)
    if not ok_brady:
        print(f"[2/2] Downloading Brady et al. Nature Genetics 2022 from Springer Nature -> {brady_xlsx_path}")
        download_file(brady_url, brady_xlsx_path)
        ok_brady, n_sheets_b, sheets_b = verify_excel(brady_xlsx_path)

    print(f"[2/2] Brady NG 2022 Verified: {ok_brady} | Size: {os.path.getsize(brady_xlsx_path)/(1024*1024):.2f} MB | Sheets: {n_sheets_b}")
    manifest_rows.append({
        "Cohort_ID": "02_Brady_PanALL_2022",
        "Publication": "Nature Genetics 2022 (PMID: 36050548, DOI: 10.1038/s41588-022-01159-z)",
        "Cohort_Design": "Pan-pediatric ALL genomic atlas (n=2,754; clinical risk, subtype, EFS/OS, MRD, SNV/SV/CNV)",
        "Source_URL": brady_url,
        "Local_File_Path": brady_xlsx_path,
        "File_Size_MB": round(os.path.getsize(brady_xlsx_path) / (1024 * 1024), 2),
        "Verified_Excel": ok_brady,
        "Sheet_Count": n_sheets_b,
        "Timestamp": ts_now,
    })

    manifest_df = pd.DataFrame(manifest_rows)
    manifest_tsv = os.path.join(EXT_ROOT, "External_Cohorts_Manifest.tsv")
    manifest_df.to_csv(manifest_tsv, sep="\t", index=False)
    print(f"\nSaved Manifest -> {manifest_tsv}")
    print(manifest_df[["Cohort_ID", "Verified_Excel", "File_Size_MB", "Sheet_Count", "Local_File_Path"]].to_string(index=False))


if __name__ == "__main__":
    main()
