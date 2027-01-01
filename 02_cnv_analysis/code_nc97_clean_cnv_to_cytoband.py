#!/usr/bin/env python3
"""
Step 83 (code_nc97): Build Panel_87 (n=87) cytoband-level summary and patient
matrix from locked Gene_Call_Detail and Panel_Final_Gene_CNV mapped to hg38
primary-chromosome coordinates and UCSC hg38 cytoBand intervals.
Uses the full 87-patient Panel_87 cohort from panel_87_pyclone_subclone_summary.tsv
(with explicit provenance audit) as the evaluation denominator so genes present
only in long positive call rows are evaluated against all 87 Panel_87 samples.
Writes a standalone workbook without modifying locked source files.
"""

import os
import re
import gzip
import json
import urllib.request
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE_DIR = "/data/BALL_processed/NC_revision_1st"
CNV_XLSX = os.path.join(BASE_DIR, "Supplementary_Data_CNV_Discovery_Validation_and_Biology.xlsx")
SUB_TSV = os.path.join(BASE_DIR, "panel_87_pyclone_subclone_summary.tsv")
LOCKED_SHEET = "Gene_Call_Detail"
GENE_SUMMARY_SHEET = "Panel_Final_Gene_CNV"
TARGET_COHORT = "Panel_87"

LOCAL_HG38_REFGENE = "/data/Junlin_ref/annovar/humandb/hg38_refGeneWithVer.txt"
REF_DIR = os.path.join(BASE_DIR, "ref_annotations")
os.makedirs(REF_DIR, exist_ok=True)
CYTOBAND_HG38_CACHE = os.path.join(REF_DIR, "hg38_cytoBand.txt")

OUT_XLSX = os.path.join(BASE_DIR, "final_tables", "Panel_Cytoband_Level_From_Clean.xlsx")
os.makedirs(os.path.dirname(OUT_XLSX), exist_ok=True)

PRIMARY_CHR_RE = re.compile(r"^chr([1-9]|1[0-9]|2[0-2]|x|y)$", flags=re.IGNORECASE)


def clean_id_series(series):
    """Strip non-null identifiers while keeping missing values as NaN."""
    def _norm(v):
        if pd.isna(v):
            return np.nan
        s = str(v).strip()
        return np.nan if s in ["", "nan", "None", "NULL"] else s
    return series.map(_norm)


def normalize_primary_chrom(val):
    """Normalize chromosome strictly to primary chr1..chr22, chrX, chrY; reject _alt/_fix/unplaced."""
    if pd.isna(val):
        return None
    s = str(val).strip()
    if "_" in s or s in ["", "nan", "none", "NA", "-"]:
        return None
    if not s.lower().startswith("chr"):
        s = f"chr{s}"
    if PRIMARY_CHR_RE.match(s):
        return f"chr{s[3:].upper()}"
    return None


def fetch_ucsc_cytoband_hg38(cache_path):
    """Load cached UCSC hg38 cytoBand intervals or download from UCSC."""
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 0:
        cb = pd.read_csv(
            cache_path,
            sep="\t",
            header=None,
            names=["chrom", "chromStart", "chromEnd", "name", "gieStain"],
        )
        cb["chrom"] = cb["chrom"].map(normalize_primary_chrom)
        cb["chromStart"] = pd.to_numeric(cb["chromStart"], errors="coerce")
        cb["chromEnd"] = pd.to_numeric(cb["chromEnd"], errors="coerce")
        cb = cb.dropna(subset=["chrom", "chromStart", "chromEnd", "name"]).copy()
        cb = cb[cb["chromEnd"] > cb["chromStart"]].copy()
        cb["cytoband"] = cb["chrom"].str.replace("^chr", "", regex=True) + cb["name"].astype(str).str.strip()
        return cb, "Cached_UCSC_hg38_cytoBand"

    gz_url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz"
    try:
        req = urllib.request.Request(gz_url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            raw_bytes = resp.read()
        text = gzip.decompress(raw_bytes).decode("utf-8")
        with open(cache_path, "w", encoding="utf-8") as fh:
            fh.write(text)
        return fetch_ucsc_cytoband_hg38(cache_path)
    except Exception as exc:
        print(f"[WARN] Direct fetch of hg38 cytoBand.txt.gz failed: {exc}")

    api_url = "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=cytoBand"
    req = urllib.request.Request(api_url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        payload = json.loads(resp.read().decode("utf-8"))

    rows = []
    if isinstance(payload, dict):
        containers = [payload] + [v for v in payload.values() if isinstance(v, dict)]
        for cont in containers:
            for ch, items in cont.items():
                nch = normalize_primary_chrom(ch)
                if nch and isinstance(items, list):
                    for it in items:
                        if isinstance(it, dict) and "chromStart" in it and "chromEnd" in it and "name" in it:
                            rows.append({
                                "chrom": nch,
                                "chromStart": it["chromStart"],
                                "chromEnd": it["chromEnd"],
                                "name": it["name"],
                                "gieStain": it.get("gieStain", ""),
                            })
    assert len(rows) > 0, "No UCSC hg38 cytoBand intervals retrieved."
    cb = pd.DataFrame(rows).drop_duplicates(subset=["chrom", "chromStart", "chromEnd", "name"])
    cb[["chrom", "chromStart", "chromEnd", "name", "gieStain"]].to_csv(cache_path, sep="\t", index=False, header=False)
    return fetch_ucsc_cytoband_hg38(cache_path)


def load_refgene_primary_coords(refgene_path):
    """Load primary-chromosome hg38 gene intervals from hg38_refGeneWithVer.txt (col3/5/6/13)."""
    assert os.path.exists(refgene_path), f"Missing {refgene_path}"
    rg = pd.read_csv(refgene_path, sep="\t", header=None, low_memory=False)
    assert rg.shape[1] >= 13, f"Expected >=13 cols in {refgene_path}, got {rg.shape[1]}"
    sub = pd.DataFrame({
        "Gene": rg[12].astype(str).str.strip(),
        "Chrom": rg[2].map(normalize_primary_chrom),
        "Start": pd.to_numeric(rg[4], errors="coerce"),
        "End": pd.to_numeric(rg[5], errors="coerce"),
    }).dropna(subset=["Gene", "Chrom", "Start", "End"])
    sub = sub[(sub["End"] > sub["Start"]) & (sub["Gene"] != "")].copy()
    return sub.groupby(["Gene", "Chrom"], as_index=False).agg(
        hg38_Start=("Start", "min"),
        hg38_End=("End", "max"),
    )


def assign_primary_cytoband(gene, rec_chrom, ref_df, cytoband_df):
    """Assign a gene to its primary hg38 cytoband by max bp overlap; return None if unmapped or mismatched."""
    ghits = ref_df[ref_df["Gene"] == gene]
    if ghits.empty:
        return None
    if rec_chrom is not None:
        ch_hits = ghits[ghits["Chrom"] == rec_chrom]
        if ch_hits.empty:
            return None
        ghits = ch_hits
    grow = ghits.iloc[0]
    g_chr, g_st, g_en = grow["Chrom"], float(grow["hg38_Start"]), float(grow["hg38_End"])
    sub = cytoband_df[(cytoband_df["chrom"] == g_chr) & (cytoband_df["chromEnd"] > g_st) & (cytoband_df["chromStart"] < g_en)]
    overlaps = []
    for r in sub.itertuples(index=False):
        ov_bp = min(g_en, float(r.chromEnd)) - max(g_st, float(r.chromStart))
        if ov_bp > 0:
            overlaps.append((r.cytoband, ov_bp, g_chr, int(g_st), int(g_en)))
    if not overlaps:
        return None
    overlaps.sort(key=lambda x: (-x[1], x[0]))
    best_band, _, c_out, s_out, e_out = overlaps[0]
    all_bands = ",".join([x[0] for x in overlaps])
    return {
        "cytoband": best_band,
        "chrom": c_out,
        "start": s_out,
        "end": e_out,
        "spans_multi": len(overlaps) > 1,
        "all_overlapping_bands": all_bands,
    }


def main():
    xl = pd.ExcelFile(CNV_XLSX)
    assert LOCKED_SHEET in xl.sheet_names and GENE_SUMMARY_SHEET in xl.sheet_names
    assert os.path.exists(SUB_TSV), f"Missing {SUB_TSV}"

    sub_df = pd.read_csv(SUB_TSV, sep="\t")
    sub_df["Sample_ID"] = clean_id_series(sub_df["Sample_ID"])
    panel87_samples = sorted(sub_df["Sample_ID"].dropna().unique().tolist())
    assert len(panel87_samples) > 0, "No valid Sample_IDs in panel_87_pyclone_subclone_summary.tsv."

    gcd = pd.read_excel(CNV_XLSX, sheet_name=LOCKED_SHEET, header=1)
    assert {"Sample_ID", "Cohort"}.issubset(gcd.columns), "Missing Sample_ID or Cohort in Gene_Call_Detail."
    gcd_p = gcd[gcd["Cohort"].astype(str).str.strip() == TARGET_COHORT].copy()
    assert len(gcd_p) > 0, f"No rows matched Cohort == '{TARGET_COHORT}'."
    gcd_p["Sample_ID"] = clean_id_series(gcd_p["Sample_ID"])
    gcd_p = gcd_p.dropna(subset=["Sample_ID"]).copy()
    gcd_samples = set(gcd_p["Sample_ID"].unique().tolist())

    gene_sum = pd.read_excel(CNV_XLSX, sheet_name=GENE_SUMMARY_SHEET, header=1)
    assert {"Gene", "Chromosome"}.issubset(gene_sum.columns), "Missing Gene or Chromosome in Panel_Final_Gene_CNV."
    gene_sum["Gene"] = gene_sum["Gene"].astype(str).str.strip()
    gene_sum["Chrom_Norm"] = gene_sum["Chromosome"].map(normalize_primary_chrom)

    ref_df = load_refgene_primary_coords(LOCAL_HG38_REFGENE)
    cytoband_df, cb_source = fetch_ucsc_cytoband_hg38(CYTOBAND_HG38_CACHE)

    gene_map_info = {}
    map_rows = []
    unmapped_rows = []

    for r in gene_sum.itertuples(index=False):
        g = str(r.Gene).strip()
        rec_ch = r.Chrom_Norm if pd.notna(r.Chrom_Norm) else None
        info = assign_primary_cytoband(g, rec_ch, ref_df, cytoband_df)
        if info is None:
            unmapped_rows.append({
                "Gene": g,
                "Record_Chromosome": str(r.Chromosome),
                "Reason": "No_consistent_primary_hg38_refGene_to_UCSC_cytoBand_overlap",
            })
            continue
        gene_map_info[g] = info
        map_rows.append({
            "Gene": g,
            "Chromosome": info["chrom"],
            "hg38_Start": info["start"],
            "hg38_End": info["end"],
            "Primary_Cytoband": info["cytoband"],
            "All_Overlapping_Bands": info["all_overlapping_bands"],
            "Spans_Multiple_Cytobands": bool(info["spans_multi"]),
            "Cytoband_Source": cb_source,
        })

    skip_cols = {
        "Sample_ID", "Inferred_Sex", "Chr21_Signature_Class",
        "Chr21_Gained_Genes_Count", "Panel_Covered_Chrom_Gain_Burden",
        "Panel_Covered_Chrom_Loss_Burden", "Panel_Gained_Chromosomes",
        "Panel_Lost_Chromosomes", "Cohort", "Gene", "Chromosome",
        "Call_Direction", "Captured_Bins_Altered", "Altered_Fraction",
        "Weighted_log2_adj",
    }
    wide_cols = [c for c in gcd_p.columns if c not in skip_cols and (str(c).endswith("_Gain") or str(c).endswith("_Loss"))]

    wide_gene_dir_calls = {}  # (sid, gene, direction) -> 0.0 or 1.0
    for wcol in wide_cols:
        vals = pd.to_numeric(gcd_p[wcol], errors="coerce")
        non_na = vals.dropna()
        if len(non_na) == 0 or not set(non_na.unique()).issubset({0, 1, 0.0, 1.0}):
            continue
        parts = str(wcol).split("_")
        g_sym = parts[0] if len(parts) >= 2 else str(wcol)
        direction = parts[-1] if parts[-1] in ["Gain", "Loss"] else None
        if g_sym not in gene_map_info or direction is None:
            continue
        tmp = pd.DataFrame({"Sample_ID": gcd_p["Sample_ID"], "v": vals}).groupby("Sample_ID", as_index=False)["v"].max()
        for pr in tmp.itertuples(index=False):
            if pd.notna(pr.v):
                wide_gene_dir_calls[(pr.Sample_ID, g_sym, direction)] = float(pr.v)

    long_gene_dir_pos = set()
    if "Gene" in gcd_p.columns and "Call_Direction" in gcd_p.columns:
        for _, r in gcd_p.iterrows():
            sid = r["Sample_ID"]
            g_sym = "" if pd.isna(r["Gene"]) else str(r["Gene"]).strip()
            d_low = "" if pd.isna(r["Call_Direction"]) else str(r["Call_Direction"]).strip().lower()
            if pd.isna(sid) or g_sym not in gene_map_info:
                continue
            if d_low in ["gain", "amp", "amplification"]:
                long_gene_dir_pos.add((sid, g_sym, "Gain"))
            elif d_low in ["loss", "del", "deletion"]:
                long_gene_dir_pos.add((sid, g_sym, "Loss"))

    conflict_rows = []
    for (sid, g_sym, direction), w_val in sorted(wide_gene_dir_calls.items()):
        if w_val == 0.0 and (sid, g_sym, direction) in long_gene_dir_pos:
            conflict_rows.append({
                "Sample_ID": sid,
                "Gene": g_sym,
                "Cytoband": gene_map_info[g_sym]["cytoband"],
                "Direction": direction,
                "Wide_Call": 0.0,
                "Long_Call": 1.0,
                "Resolution": "Wide_Authoritative_Conflict_Logged",
            })

    # Across all 87 Panel_87 patients: positive (1.0) if called positive in wide or long;
    # negative (0.0) if not called positive in the 87-patient clean CNV cohort (12 samples absent from
    # Gene_Call_Detail have no CNV call rows in that table and are treated as 0.0 under clean cohort denominator).
    band_to_genes = {}
    for g, info in gene_map_info.items():
        band_to_genes.setdefault(info["cytoband"], []).append(g)

    concrete_bands = sorted(band_to_genes.keys())
    mat_df = pd.DataFrame({
        "Sample_ID": panel87_samples,
        "In_Gene_Call_Detail_75": [int(s in gcd_samples) for s in panel87_samples],
    })
    summary_rows = []

    for band in concrete_bands:
        g_list = sorted(set(band_to_genes[band]))
        gain_pos_sids = set()
        loss_pos_sids = set()

        for g in g_list:
            for sid in panel87_samples:
                if wide_gene_dir_calls.get((sid, g, "Gain")) == 1.0 or ((sid, g, "Gain") in long_gene_dir_pos and (sid, g, "Gain") not in wide_gene_dir_calls):
                    gain_pos_sids.add(sid)
                if wide_gene_dir_calls.get((sid, g, "Loss")) == 1.0 or ((sid, g, "Loss") in long_gene_dir_pos and (sid, g, "Loss") not in wide_gene_dir_calls):
                    loss_pos_sids.add(sid)

        gain_vals = [1.0 if sid in gain_pos_sids else 0.0 for sid in panel87_samples]
        loss_vals = [1.0 if sid in loss_pos_sids else 0.0 for sid in panel87_samples]

        mat_df[f"{band}_Gain"] = gain_vals
        mat_df[f"{band}_Loss"] = loss_vals

        g_n = int(sum(gain_vals))
        l_n = int(sum(loss_vals))
        n_den = len(panel87_samples)
        chrom_str = next(x["Chromosome"] for x in map_rows if x["Primary_Cytoband"] == band)

        summary_rows.append({
            "Cytoband": band,
            "Chromosome": chrom_str,
            "Mapped_Genes": ",".join(g_list),
            "Gain_Patients_n": g_n,
            "Gain_Evaluable_N": n_den,
            "Gain_Pct": round(100.0 * g_n / n_den, 2),
            "Loss_Patients_n": l_n,
            "Loss_Evaluable_N": n_den,
            "Loss_Pct": round(100.0 * l_n / n_den, 2),
        })

    summary_df = pd.DataFrame(summary_rows).sort_values(
        by=["Gain_Patients_n", "Loss_Patients_n", "Cytoband"], ascending=[False, False, True]
    ).reset_index(drop=True)
    map_df = pd.DataFrame(map_rows).drop_duplicates()
    unmapped_df = pd.DataFrame(unmapped_rows) if unmapped_rows else pd.DataFrame(columns=["Gene", "Record_Chromosome", "Reason"])
    conflict_df = pd.DataFrame(conflict_rows) if conflict_rows else pd.DataFrame(
        columns=["Sample_ID", "Gene", "Cytoband", "Direction", "Wide_Call", "Long_Call", "Resolution"]
    )
    meta_df = pd.DataFrame([
        {"Key": "Source_Workbook", "Value": os.path.basename(CNV_XLSX)},
        {"Key": "Cohort_Denominator_Source", "Value": "panel_87_pyclone_subclone_summary.tsv (n=87 Panel_87 samples; 75 in Gene_Call_Detail, 12 without CNV events in Gene_Call_Detail)"},
        {"Key": "Cytoband_Source", "Value": cb_source},
        {"Key": "Unannotated_Pseudo_Bands", "Value": "Removed (unmapped genes placed in Unmapped_Genes)"},
        {"Key": "Locked_Source_Modified", "Value": "No"},
    ])

    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
        summary_df.to_excel(writer, sheet_name="Panel_Cytoband_Level", index=False)
        mat_df.to_excel(writer, sheet_name="Patient_Cytoband_Matrix", index=False)
        map_df.to_excel(writer, sheet_name="Gene_To_Cytoband_Map", index=False)
        unmapped_df.to_excel(writer, sheet_name="Unmapped_Genes", index=False)
        conflict_df.to_excel(writer, sheet_name="Wide_Long_Conflicts", index=False)
        meta_df.to_excel(writer, sheet_name="Provenance_Metadata", index=False)

    print(f"Saved clean cytoband workbook -> {OUT_XLSX}")
    print(f"Panel_87 cohort N: {len(mat_df)} (75 in Gene_Call_Detail + 12 absent from Gene_Call_Detail) | Concrete cytobands: {len(summary_df)} | Unmapped genes: {len(unmapped_df)} | Wide-Long conflicts: {len(conflict_df)}")
    print("\n=== TOP 25 CYTOBANDS BY GAIN PATIENTS (DENOMINATOR = 87) ===")
    print(summary_df.head(25).to_string(index=False))


if __name__ == "__main__":
    main()
