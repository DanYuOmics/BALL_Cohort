#!/usr/bin/env python3
"""
Step NC-10: Final Stringent Objective Tumor-Only WES Filtering & Cross-Platform Concordance
Zero hardcoded gene/codon whitelists; relies strictly on objective QC metrics, full Tn5 6-mer adapter removal, ClinVar, and CADD.
"""

import glob
import os
import re
import csv
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import numpy as np

ANNOVAR_DIR = "/data/BALL_processed/somatic_annovar_output"
MUTECT_DIR = "/data/BALL_processed/BALL_wes/mutect2_results"
PANEL_BED = "/data/BALL_processed/NC_revision_1st/panel_hg38.bed"
PANEL_QC_TSV = "/data/BALL_processed/NC_revision_1st/panel_somatic_variants_final_qc.tsv"
OUT_DIR = "/data/BALL_processed/NC_revision_1st"

os.makedirs(OUT_DIR, exist_ok=True)

# Full-length forward & reverse-complement Nextera/Tn5 adapter 6-mer motifs
TN5_FWD = "CTGTCTCTTATACACATCT"
TN5_REV = "AGATGTGTATAAGAGACAG"
TN5_6MERS = tuple({TN5_FWD[i:i+6] for i in range(len(TN5_FWD)-5)} | {TN5_REV[i:i+6] for i in range(len(TN5_REV)-5)})

def is_clinvar_pathogenic(clnsig_str):
    s = str(clnsig_str).lower()
    return ("pathogenic" in s) and ("benign" not in s) and ("conflicting" not in s)

# 1. Load Panel hg38 intervals
panel_intervals = {}
if os.path.exists(PANEL_BED):
    with open(PANEL_BED, "r") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            chrom = parts[0] if parts[0].startswith("chr") else "chr" + parts[0]
            panel_intervals.setdefault(chrom, []).append((int(parts[1]), int(parts[2])))

def is_in_panel(chrom, pos):
    c = str(chrom) if str(chrom).startswith("chr") else "chr" + str(chrom)
    for s, e in panel_intervals.get(c, []):
        if s <= pos <= e:
            return True
    return False

# 2. Load GATK4 CalculateContamination tables
cont_map = {}
for cpath in sorted(glob.glob(os.path.join(MUTECT_DIR, "*.contamination.table"))):
    sid = os.path.basename(cpath).replace(".contamination.table", "")
    cdf = pd.read_csv(cpath, sep="\t")
    cont_map[sid] = float(cdf["contamination"].iloc[0])

popaf_pattern = re.compile(r"(?:^|;)POPAF=([^;]+)")

def process_one_wes(fpath):
    sid = os.path.basename(fpath).replace("_wes.hg38_multianno.txt", "")
    sample_cont = cont_map.get(sid, 0.0)
    local_raw = local_pass = local_cont = local_germ = local_depth = 0
    local_records = []
    with open(fpath, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        raw_header = next(reader)
        col_idx = {col: i for i, col in enumerate(raw_header)}

        pop_idx = [
            i for i, col in enumerate(raw_header)
            if any(k in col.lower() for k in ["gnomad", "1000g", "exac", "esp6500"])
            and not any(x in col.lower() for x in ["filter", "non_cancer", "controls"])
        ]
        other_start = col_idx["Otherinfo1"]
        idx_filter = col_idx["Otherinfo10"]
        idx_info = col_idx["Otherinfo11"]
        idx_format = col_idx["Otherinfo12"]
        idx_sample = col_idx["Otherinfo13"]
        idx_ref = col_idx["Ref"]
        idx_alt = col_idx["Alt"]
        idx_dbsnp = col_idx.get("avsnp147", -1)
        idx_clnsig = col_idx.get("CLNSIG", -1)

        local_header = ["Patient_ID"] + raw_header[:other_start] + [
            "GATK_FILTER", "Variant_Class", "Total_DP", "AD_Ref", "AD_Alt", "Tumor_VAF", "PopMax_AF", "WES_Contamination"
        ]

        for row in reader:
            local_raw += 1
            if len(row) <= idx_sample:
                continue

            # Step 1: GATK4 FilterMutectCalls == PASS (incl. Orientation & Contamination models)
            flt = row[idx_filter]
            if flt != "PASS":
                continue
            local_pass += 1

            kv = dict(zip(row[idx_format].split(":"), row[idx_sample].split(":")))
            ad_parts = kv.get("AD", "0,0").split(",")
            try:
                ref_c = int(ad_parts[0])
                alt_c = int(ad_parts[1]) if len(ad_parts) > 1 else 0
            except ValueError:
                ref_c, alt_c = 0, 0
            dp = ref_c + alt_c
            if "DP" in kv:
                try:
                    dp = max(dp, int(kv["DP"]))
                except ValueError:
                    pass
            try:
                vaf = float(kv["AF"].split(",")[0]) if "AF" in kv else (alt_c / dp if dp > 0 else 0.0)
            except ValueError:
                vaf = alt_c / dp if dp > 0 else 0.0

            # Step 2: Explicit Contamination QC
            if sample_cont > 0.02 or vaf < 2.0 * sample_cont:
                continue
            local_cont += 1

            # Step 3: Germline Exclusion (ExAC PopMax + Mutect2 POPAF <= 0.0001 + non-pathogenic dbSNP removal)
            popmax = 0.0
            for p_i in pop_idx:
                v = row[p_i]
                if v not in (".", "", "NA"):
                    try:
                        fv = float(v)
                        if fv > popmax:
                            popmax = fv
                    except ValueError:
                        pass

            m_pop = popaf_pattern.search(row[idx_info])
            if m_pop:
                try:
                    popaf_val = float(m_pop.group(1).split(",")[0])
                    if popaf_val < 6.0:
                        gnomad_af = 10.0 ** (-popaf_val)
                        if gnomad_af > popmax:
                            popmax = gnomad_af
                except ValueError:
                    pass

            if popmax > 0.0001:
                continue

            rs_val = row[idx_dbsnp] if idx_dbsnp >= 0 else "."
            cln_val = row[idx_clnsig] if idx_clnsig >= 0 else "."
            if rs_val.startswith("rs") and not is_clinvar_pathogenic(cln_val):
                continue
            local_germ += 1

            # Step 4: Asymmetric Stringent SNV (DP>=30, Alt>=10, VAF>=10%) vs Indel (<=10bp or ClinVar Pathogenic, no Tn5 6-mer, DP>=40, Alt>=15, VAF>=20%)
            ref_allele = row[idx_ref]
            alt_allele = row[idx_alt]
            r_len = 0 if ref_allele == "-" else len(ref_allele)
            a_len = 0 if alt_allele == "-" else len(alt_allele)

            if r_len == 1 and a_len == 1:
                if dp < 30 or alt_c < 10 or vaf < 0.10:
                    continue
                var_class = "SNV"
            else:
                seq_upper = (ref_allele + alt_allele).upper()
                if any(m in seq_upper for m in TN5_6MERS):
                    continue
                if not is_clinvar_pathogenic(cln_val) and (r_len > 3 or a_len > 3):
                    continue
                if dp < 40 or alt_c < 15 or vaf < 0.20:
                    continue
                var_class = "Indel"
            local_depth += 1

            local_records.append([sid] + row[:other_start] + [flt, var_class, dp, ref_c, alt_c, vaf, popmax, sample_cont])
    return local_raw, local_pass, local_cont, local_germ, local_depth, local_header, local_records

wes_files = sorted(glob.glob(os.path.join(ANNOVAR_DIR, "*_wes.hg38_multianno.txt")))
print(f"=== [1] Parallel Processing {len(wes_files)} Tumor-Only WES Annovar Files (Stringent Tier-B) ===")

n_raw = n_pass = n_cont = n_germ = n_depth = 0
kept_records = []
header_cols = None

with ProcessPoolExecutor(max_workers=33) as ex:
    for r_raw, r_pass, r_cont, r_germ, r_depth, r_hdr, r_recs in ex.map(process_one_wes, wes_files):
        n_raw += r_raw
        n_pass += r_pass
        n_cont += r_cont
        n_germ += r_germ
        n_depth += r_depth
        if header_cols is None:
            header_cols = r_hdr
        kept_records.extend(r_recs)

s4_depth = pd.DataFrame(kept_records, columns=header_cols)
s4_depth["Site_Key"] = (
    s4_depth["Chr"].astype(str) + ":" +
    s4_depth["Start"].astype(str) + ":" +
    s4_depth["Ref"].astype(str) + ">" +
    s4_depth["Alt"].astype(str)
)

# Step 5: Cohort recurrent site-level artifact filter (>=3 patients at identical Site_Key, exempting only ClinVar Pathogenic)
s4_depth["Cohort_Site_Count"] = s4_depth.groupby("Site_Key")["Patient_ID"].transform("nunique")
is_clinvar_path = s4_depth["CLNSIG"].apply(is_clinvar_pathogenic)
is_recurrent_artifact = (s4_depth["Cohort_Site_Count"] >= 3) & (~is_clinvar_path)
s5_non_artifact = s4_depth[~is_recurrent_artifact].copy()

# Step 6: Functional coding non-synonymous + objective deleteriousness filter (LoF OR Indel OR CADD_phred >= 15 OR ClinVar Pathogenic)
valid_funcs = {"exonic", "splicing", "exonic;splicing"}
excluded_exonic_funcs = {"synonymous SNV", "unknown", "."}
func_mask = s5_non_artifact["Func.refGene"].astype(str).isin(valid_funcs)
exonic_mask = ~s5_non_artifact["ExonicFunc.refGene"].astype(str).isin(excluded_exonic_funcs)
s6_coding_raw = s5_non_artifact[func_mask & exonic_mask].copy()

cadd_num = pd.to_numeric(s6_coding_raw["CADD_phred"], errors="coerce")
is_lof_or_indel = (
    (s6_coding_raw["Variant_Class"] == "Indel") |
    (s6_coding_raw["ExonicFunc.refGene"].isin(["stopgain", "stoploss", "startloss"]))
)
is_clinvar_s6 = s6_coding_raw["CLNSIG"].apply(is_clinvar_pathogenic)
is_deleterious = is_lof_or_indel | (cadd_num >= 15.0) | is_clinvar_s6

s6_high_conf = s6_coding_raw[is_deleterious].copy()

# Step 7: Cross-platform Panel target BED overlap
s6_high_conf["In_Panel_BED"] = [
    is_in_panel(c, int(p)) for c, p in zip(s6_high_conf["Chr"], s6_high_conf["Start"])
]
s7_panel_overlap = s6_high_conf[s6_high_conf["In_Panel_BED"]].copy()

# Export Funnel Table
funnel_rows = [
    ("Step_0_Raw_Annovar_Calls", n_raw, 0, len(wes_files)),
    ("Step_1_GATK4_FilterMutectCalls_PASS", n_pass, n_raw - n_pass, len(wes_files)),
    ("Step_2_Explicit_Contamination_QC", n_cont, n_pass - n_cont, len(wes_files)),
    ("Step_3_Germline_Exclusion_PopMax_and_dbSNP", n_germ, n_cont - n_germ, len(wes_files)),
    ("Step_4_Asymmetric_SNV_Indel_Depth_VAF_Tn5", n_depth, n_germ - n_depth, s4_depth["Patient_ID"].nunique()),
    ("Step_5_Recurrent_Site_Artifact_Removal", len(s5_non_artifact), int(is_recurrent_artifact.sum()), s5_non_artifact["Patient_ID"].nunique()),
    ("Step_6a_Functional_Coding_NonSynonymous", len(s6_coding_raw), len(s5_non_artifact) - len(s6_coding_raw), s6_coding_raw["Patient_ID"].nunique()),
    ("Step_6b_Deleterious_LoF_CADD15_ClinVar_Tier1_Exome", len(s6_high_conf), len(s6_coding_raw) - len(s6_high_conf), s6_high_conf["Patient_ID"].nunique()),
    ("Step_7_Panel_Target_BED_Tier2_Overlap", len(s7_panel_overlap), len(s6_high_conf) - len(s7_panel_overlap), s7_panel_overlap["Patient_ID"].nunique()),
]
funnel_df = pd.DataFrame(funnel_rows, columns=["Filtering_Step", "Retained_Variants", "Removed_From_Previous_Step", "Retained_Patients"])
funnel_df["Pct_Removed_From_Previous"] = (
    funnel_df["Removed_From_Previous_Step"] / funnel_df["Retained_Variants"].shift(1) * 100.0
).fillna(0.0).round(2)
funnel_df.to_csv(os.path.join(OUT_DIR, "wes_filtering_funnel_stats.tsv"), sep="\t", index=False)

# Per-Patient Exome Burden Table (including all 33 patients)
all_wes_ids = sorted([os.path.basename(f).replace("_wes.hg38_multianno.txt", "") for f in wes_files])
pt_agg = (
    s6_high_conf.groupby("Patient_ID")
    .agg(
        Total_Exome_Variants=("Patient_ID", "count"),
        SNV_Count=("Variant_Class", lambda s: int((s == "SNV").sum())),
        Indel_Count=("Variant_Class", lambda s: int((s == "Indel").sum())),
        Panel_BED_Variants=("In_Panel_BED", lambda s: int(s.sum())),
        Mutated_Genes=("Gene.refGene", lambda s: ";".join(sorted(set(s.dropna().astype(str))))),
    )
    .reset_index()
)
pt_full = pd.DataFrame({"Patient_ID": all_wes_ids}).merge(pt_agg, on="Patient_ID", how="left")
for col in ["Total_Exome_Variants", "SNV_Count", "Indel_Count", "Panel_BED_Variants"]:
    pt_full[col] = pt_full[col].fillna(0).astype(int)
pt_full["Mutated_Genes"] = pt_full["Mutated_Genes"].fillna("-")
pt_full = pt_full.sort_values(["Total_Exome_Variants", "Patient_ID"], ascending=[False, True])
pt_full.to_csv(os.path.join(OUT_DIR, "wes_patient_mutation_counts.tsv"), sep="\t", index=False)

# Cross-Platform Concordance Table (87 Paired Panel vs 33 Tumor-Only WES in Panel BED)
panel_bed_genes = (
    s7_panel_overlap.groupby("Gene.refGene")
    .agg(WES_Variants=("Patient_ID", "count"), WES_Patients=("Patient_ID", "nunique"), WES_Median_VAF=("Tumor_VAF", "median"))
    .reset_index()
    .sort_values(["WES_Patients", "WES_Variants"], ascending=False)
)

if os.path.exists(PANEL_QC_TSV):
    p_df = pd.read_csv(PANEL_QC_TSV, sep="\t")
    p_gene_col = "Gene.refGene" if "Gene.refGene" in p_df.columns else "Hugo_Symbol"
    p_summary = (
        p_df.groupby(p_gene_col)
        .agg(Panel_Variants=("Patient_ID", "count"), Panel_Patients=("Patient_ID", "nunique"), Panel_Median_VAF=("Tumor_VAF", "median"))
        .reset_index()
        .rename(columns={p_gene_col: "Gene"})
    )
    w_summary = panel_bed_genes.rename(columns={"Gene.refGene": "Gene"})
    conc_df = p_summary.merge(w_summary, on="Gene", how="outer").fillna(0)
    for c in ["Panel_Patients", "Panel_Variants", "WES_Patients", "WES_Variants"]:
        conc_df[c] = conc_df[c].astype(int)
    conc_df["Panel_Freq_Pct"] = (conc_df["Panel_Patients"] / 87.0 * 100.0).round(2)
    conc_df["WES_Freq_Pct"] = (conc_df["WES_Patients"] / 33.0 * 100.0).round(2)
    conc_df = conc_df.sort_values(["Panel_Patients", "WES_Patients"], ascending=False)
    conc_df.to_csv(os.path.join(OUT_DIR, "wes_vs_panel_concordance_summary.tsv"), sep="\t", index=False)

s6_high_conf.to_csv(os.path.join(OUT_DIR, "wes_somatic_variants_high_confidence_exome.tsv"), sep="\t", index=False)
s7_panel_overlap.to_csv(os.path.join(OUT_DIR, "wes_somatic_variants_clean_panel_bed.tsv"), sep="\t", index=False)

print("=== [2] Final WES Funnel Summary (code_nc10) ===")
print(funnel_df.to_string(index=False))
print(f"\nPer-Patient Exome TMB Median (IQR): {pt_full['Total_Exome_Variants'].median():.1f} ({pt_full['Total_Exome_Variants'].quantile(0.25):.1f} - {pt_full['Total_Exome_Variants'].quantile(0.75):.1f})")
print("All final WES TSV outputs saved successfully.")
