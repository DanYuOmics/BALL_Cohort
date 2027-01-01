#!/usr/bin/env python3
"""
Code NC05: Somatic Variant Filtering (VAF >= 1.5%, DP >= 100, Alt >= 10) and Rebuttal Table Export
for Targeted Gene Panel (243 Genes, hg38).

This script integrates paired Tumor-Normal GATK Mutect2 PASS VCFs (*.clean.vcf.gz) with
ANNOVAR functional annotations (*.hg38_multianno.txt), enforces strict row-count concordance,
applies the finalized 7-step somatic filtering funnel (Tumor_DP >= 100, Tumor_Alt_Reads >= 10,
matched-normal suppression, and Tumor_VAF >= 1.5%), exports clean somatic variants for
mutation landscape plotting, exports a companion dataset retaining synonymous exonic variants
for PyClone clonal deconvolution, and updates Reviewer 3 rebuttal tables.

Input files:
    - mutect2_output/*.clean.vcf.gz
    - mutect2_output/annovar_output/*.hg38_multianno.txt
    - NC_revision_1st/Panel_and_WES_Target_Region_Reference.xlsx

Output files (saved in NC_revision_1st/):
    - panel_somatic_variants_clean.tsv
    - panel_variants_for_pyclone.tsv
    - panel_filtering_funnel_stats.tsv
    - panel_flagged_artifacts_review.tsv
    - Table_R3_1_Gene_Attrition_Summary.tsv
    - Supp_Table_Recurrent_JAK3_NOTCH1_Review.tsv
"""

import os
import re
import glob
import gzip
import pandas as pd


def parse_vcf_sample_metrics(vcf_path: str, sample_id: str) -> pd.DataFrame:
    """Extract GT, AD, DP, and computed VAF for NORMAL (col 9) and TUMOUR (col 10)."""
    records = []
    tumour_col_name = f"{sample_id}_TUMOUR"
    normal_col_name = f"{sample_id}_NORMAL"
    n_idx, t_idx = 9, 10

    with gzip.open(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.strip().split("\t")
                if tumour_col_name in header and normal_col_name in header:
                    t_idx = header.index(tumour_col_name)
                    n_idx = header.index(normal_col_name)
                continue

            parts = line.strip().split("\t")
            chrom, pos, _, ref, alt, _, flt, _, fmt = parts[:9]
            fmt_keys = fmt.split(":")

            def extract_gt_ad_dp(sample_str: str):
                vals = sample_str.split(":")
                kv = dict(zip(fmt_keys, vals))
                gt = kv.get("GT", ".")
                ad_str = kv.get("AD", "0,0")
                ad_parts = [int(x) for x in ad_str.split(",") if x.isdigit()]
                ref_reads = ad_parts[0] if len(ad_parts) >= 1 else 0
                alt_reads = sum(ad_parts[1:]) if len(ad_parts) >= 2 else 0
                dp_raw = kv.get("DP", ".")
                dp = int(dp_raw) if dp_raw.isdigit() else (ref_reads + alt_reads)
                denom = ref_reads + alt_reads
                vaf = (alt_reads / denom) if denom > 0 else 0.0
                return gt, ref_reads, alt_reads, dp, round(vaf, 6)

            t_gt, t_ref, t_alt, t_dp, t_vaf = extract_gt_ad_dp(parts[t_idx])
            n_gt, n_ref, n_alt, n_dp, n_vaf = extract_gt_ad_dp(parts[n_idx])

            records.append({
                "VCF_CHROM": chrom,
                "VCF_POS": int(pos),
                "VCF_REF": ref,
                "VCF_ALT": alt,
                "VCF_FILTER": flt,
                "Tumor_GT": t_gt,
                "Tumor_Ref_Reads": t_ref,
                "Tumor_Alt_Reads": t_alt,
                "Tumor_DP": t_dp,
                "Tumor_VAF": t_vaf,
                "Normal_GT": n_gt,
                "Normal_Ref_Reads": n_ref,
                "Normal_Alt_Reads": n_alt,
                "Normal_DP": n_dp,
                "Normal_VAF": n_vaf
            })

    return pd.DataFrame(records)


def parse_maf_freq(val) -> float:
    """Convert ANNOVAR allele frequency string to float (missing '.' -> 0.0)."""
    if pd.isna(val) or str(val).strip() in {".", ""}:
        return 0.0
    try:
        return float(val)
    except ValueError:
        return 0.0


def main() -> None:
    vcf_dir = "/data/BALL_processed/BALL_NBAP_complete/mutect2_output"
    annovar_dir = "/data/BALL_processed/BALL_NBAP_complete/mutect2_output/annovar_output"
    out_dir = "/data/BALL_processed/NC_revision_1st"
    ref_xlsx = os.path.join(out_dir, "Panel_and_WES_Target_Region_Reference.xlsx")
    os.makedirs(out_dir, exist_ok=True)

    # 1. Load canonical panel gene symbols dynamically from reference workbook
    raw_sheet = pd.read_excel(ref_xlsx, sheet_name="1_Panel_242_Gene_List", header=None)
    hdr_row = next(i for i, r in raw_sheet.iterrows() if any("gene" in str(v).lower() for v in r.values))
    panel_genes_df = pd.read_excel(ref_xlsx, sheet_name="1_Panel_242_Gene_List", header=hdr_row)
    gene_col = next(c for c in panel_genes_df.columns if "gene" in str(c).lower())
    panel_gene_set = {
        g for g in panel_genes_df[gene_col].dropna().astype(str).str.strip().unique()
        if not g.lower().startswith("total") and g.lower() not in {"nan", ""}
    }
    print(f"[INFO] Loaded {len(panel_gene_set)} canonical panel genes from {ref_xlsx}.")

    # 2. Merge all *.clean.vcf.gz with ANNOVAR annotations
    vcf_files = sorted(glob.glob(os.path.join(vcf_dir, "*.clean.vcf.gz")))
    if not vcf_files:
        raise FileNotFoundError(f"No *.clean.vcf.gz files found in {vcf_dir}")
    all_patients = [os.path.basename(p).replace(".clean.vcf.gz", "") for p in vcf_files]

    all_dfs = []
    for vcf_path in vcf_files:
        sample_id = os.path.basename(vcf_path).replace(".clean.vcf.gz", "")
        anno_path = os.path.join(annovar_dir, f"{sample_id}.hg38_multianno.txt")
        if not os.path.exists(anno_path):
            raise FileNotFoundError(f"Missing ANNOVAR file for {sample_id}: {anno_path}")

        vcf_df = parse_vcf_sample_metrics(vcf_path, sample_id)
        anno_df = pd.read_csv(anno_path, sep="\t", low_memory=False)
        if len(vcf_df) != len(anno_df):
            raise ValueError(f"Row count mismatch for {sample_id}: VCF={len(vcf_df)}, ANNOVAR={len(anno_df)}")

        keep_anno_cols = [c for c in anno_df.columns if not c.startswith("Otherinfo")]
        merged = pd.concat([anno_df[keep_anno_cols].reset_index(drop=True), vcf_df.reset_index(drop=True)], axis=1)
        merged.insert(0, "Patient_ID", sample_id)
        all_dfs.append(merged)

    df = pd.concat(all_dfs, ignore_index=True)
    funnel_steps = []

    def record_step(step_num: int, step_name: str, criteria: str, current_df: pd.DataFrame):
        funnel_steps.append({
            "Step": f"Step {step_num}",
            "Filter_Stage": step_name,
            "Filtering_Criteria": criteria,
            "Retained_Variants": int(len(current_df)),
            "Unique_Genes": int(current_df["Gene.refGene"].nunique()) if len(current_df) > 0 else 0,
            "Samples_with_Variants": int(current_df["Patient_ID"].nunique()) if len(current_df) > 0 else 0
        })

    # Step 1: Raw Mutect2 PASS calls
    record_step(1, "Mutect2_PASS_Raw", "Paired Tumor-Normal Mutect2 + PoN + FilterMutectCalls (FILTER == PASS)", df)

    # Step 2: Restrict to target panel genes
    def in_panel(gene_str) -> bool:
        if pd.isna(gene_str):
            return False
        genes = [g.strip() for g in str(gene_str).replace(",", ";").split(";")]
        return any(g in panel_gene_set for g in genes)

    df_step2 = df[df["Gene.refGene"].apply(in_panel)].copy()
    record_step(2, "Target_Panel_Genes", f"Gene.refGene within {len(panel_gene_set)}-gene targeted panel design", df_step2)

    # Step 3: Functional coding & canonical splice site filter
    valid_func = {"exonic", "splicing", "exonic;splicing"}
    excluded_exonic_func = {"synonymous SNV", "unknown"}

    def is_functional_nonsyn(row) -> bool:
        func = str(row.get("Func.refGene", "")).strip()
        ex_func = str(row.get("ExonicFunc.refGene", "")).strip()
        if func not in valid_func:
            return False
        if "splicing" in func:
            return True
        return ex_func not in excluded_exonic_func

    def is_exonic_or_splice_incl_syn(row) -> bool:
        func = str(row.get("Func.refGene", "")).strip()
        ex_func = str(row.get("ExonicFunc.refGene", "")).strip()
        if func not in valid_func:
            return False
        if "splicing" in func:
            return True
        return ex_func != "unknown"

    df_step3 = df_step2[df_step2.apply(is_functional_nonsyn, axis=1)].copy()
    record_step(3, "Functional_Coding_Splice", "Exonic non-synonymous SNV, frameshift/nonframeshift indel, stopgain/stoploss, or splicing", df_step3)

    # Helper for Steps 4-7 (reused for both non-synonymous clean calls and PyClone calls including synonymous SNVs)
    key_somatic_drivers = {
        "NRAS", "KRAS", "FLT3", "PTPN11", "TP53", "NOTCH1", "FBXW7",
        "PAX5", "IKZF1", "CREBBP", "EP300", "JAK1", "JAK2", "JAK3",
        "IL7R", "CRLF2", "SH2B3", "ETV6", "RUNX1", "SETD2", "KMT2D", "NT5C2", "PRPS1"
    }

    def pass_population_filter(row) -> bool:
        exac_all = parse_maf_freq(row.get("ExAC_ALL", "."))
        exac_eas = parse_maf_freq(row.get("ExAC_EAS", "."))
        if exac_all > 0.001 or exac_eas > 0.001:
            return False

        avsnp = str(row.get("avsnp147", ".")).strip()
        clnsig = str(row.get("CLNSIG", ".")).strip().lower()
        gene = str(row.get("Gene.refGene", "")).strip()

        if avsnp != "." and avsnp.startswith("rs"):
            is_pathogenic = ("pathogenic" in clnsig) and ("benign" not in clnsig)
            is_driver_hotspot = any(g in key_somatic_drivers for g in gene.split(";"))
            return is_pathogenic or is_driver_hotspot
        return True

    # Step 4: Population allele frequency & germline polymorphism filter
    df_step4 = df_step3[df_step3.apply(pass_population_filter, axis=1)].copy()
    record_step(4, "Population_MAF_Filter", "ExAC_ALL <= 0.001 & ExAC_EAS <= 0.001; dbSNP rsIDs retained only if ClinVar Pathogenic or driver hotspot", df_step4)

    # Step 5: Tumor sequencing depth & alternative read support (DP >= 100 & Alt >= 10)
    df_step5 = df_step4[(df_step4["Tumor_DP"] >= 100) & (df_step4["Tumor_Alt_Reads"] >= 10)].copy()
    record_step(5, "Tumor_Depth_AltReads", "Tumor_DP >= 100 & Tumor_Alt_Reads >= 10", df_step5)

    # Step 6: Matched normal germline suppression
    df_step6 = df_step5[
        (df_step5["Normal_DP"] >= 10) &
        (df_step5["Normal_Alt_Reads"] <= 2) &
        (df_step5["Normal_VAF"] < 0.02) &
        (df_step5["Tumor_VAF"] >= 5 * df_step5["Normal_VAF"])
    ].copy()
    record_step(6, "Normal_Germline_Control", "Normal_DP >= 10, Normal_Alt_Reads <= 2, Normal_VAF < 0.02, Tumor_VAF >= 5x Normal_VAF", df_step6)

    # Step 7: Minimum somatic VAF threshold (>= 1.5%)
    df_step7 = df_step6[df_step6["Tumor_VAF"] >= 0.015].copy()
    record_step(7, "VAF_Threshold_1_5pct", "Tumor_VAF >= 0.015 (1.5%)", df_step7)

    # Rule-based sequence-context artifact flagging (gene-agnostic)
    def flag_artifact_rule_based(row) -> str:
        ex_func = str(row.get("ExonicFunc.refGene", ""))
        ref_seq = str(row.get("Ref", ""))
        alt_seq = str(row.get("Alt", ""))
        indel_seq = ref_seq if len(ref_seq) > len(alt_seq) else alt_seq

        if "nonframeshift" in ex_func:
            if len(indel_seq) >= 6 and re.search(r"([ACGT]{1,3})\1{1,}", indel_seq):
                return "Potential_LowComplexity_Repeat_Indel"
            if row["Tumor_VAF"] < 0.10:
                return "Low_VAF_Nonframeshift_Indel"
        return "Clean"

    df_step7["Artifact_Review_Flag"] = df_step7.apply(flag_artifact_rule_based, axis=1)

    # Build companion PyClone input table (includes synonymous exonic SNVs passing exact same QC)
    df_pyclone_s3 = df_step2[df_step2.apply(is_exonic_or_splice_incl_syn, axis=1)].copy()
    df_pyclone_s4 = df_pyclone_s3[df_pyclone_s3.apply(pass_population_filter, axis=1)].copy()
    df_pyclone_s5 = df_pyclone_s4[(df_pyclone_s4["Tumor_DP"] >= 100) & (df_pyclone_s4["Tumor_Alt_Reads"] >= 10)].copy()
    df_pyclone_s6 = df_pyclone_s5[
        (df_pyclone_s5["Normal_DP"] >= 10) &
        (df_pyclone_s5["Normal_Alt_Reads"] <= 2) &
        (df_pyclone_s5["Normal_VAF"] < 0.02) &
        (df_pyclone_s5["Tumor_VAF"] >= 5 * df_pyclone_s5["Normal_VAF"])
    ].copy()
    df_pyclone_final = df_pyclone_s6[df_pyclone_s6["Tumor_VAF"] >= 0.015].copy()
    df_pyclone_final["Artifact_Review_Flag"] = df_pyclone_final.apply(flag_artifact_rule_based, axis=1)

    # Save primary Panel outputs
    clean_out = os.path.join(out_dir, "panel_somatic_variants_clean.tsv")
    pyclone_out = os.path.join(out_dir, "panel_variants_for_pyclone.tsv")
    funnel_out = os.path.join(out_dir, "panel_filtering_funnel_stats.tsv")
    flagged_out = os.path.join(out_dir, "panel_flagged_artifacts_review.tsv")

    df_step7.to_csv(clean_out, sep="\t", index=False)
    df_pyclone_final.to_csv(pyclone_out, sep="\t", index=False)
    funnel_df = pd.DataFrame(funnel_steps)
    funnel_df.to_csv(funnel_out, sep="\t", index=False)
    flagged_df = df_step7[df_step7["Artifact_Review_Flag"] != "Clean"].copy()
    flagged_df.to_csv(flagged_out, sep="\t", index=False)

    # 3. Export Updated Reviewer 3 Rebuttal Tables (Table R3-1 and Supplementary Table)
    summary_rows = []
    for gene in ["JAK3", "NOTCH1"]:
        sub_g = df_step4[df_step4["Gene.refGene"] == gene]
        s5_g = sub_g[(sub_g["Tumor_DP"] >= 100) & (sub_g["Tumor_Alt_Reads"] >= 10)]
        s6_g = s5_g[
            (s5_g["Normal_DP"] >= 10) &
            (s5_g["Normal_Alt_Reads"] <= 2) &
            (s5_g["Normal_VAF"] < 0.02) &
            (s5_g["Tumor_VAF"] >= 5 * s5_g["Normal_VAF"])
        ]
        s7_g = s6_g[s6_g["Tumor_VAF"] >= 0.015]
        summary_rows.append({
            "Gene": gene,
            "Original_patients": int(sub_g["Patient_ID"].nunique()),
            "After_paired_normal": int(s6_g["Patient_ID"].nunique()),
            "After_VAF_filter": int(s7_g["Patient_ID"].nunique())
        })

    table_r3_1 = pd.DataFrame(summary_rows)
    r3_1_path = os.path.join(out_dir, "Table_R3_1_Gene_Attrition_Summary.tsv")
    table_r3_1.to_csv(r3_1_path, sep="\t", index=False)

    s4_jn = df_step4[df_step4["Gene.refGene"].isin(["JAK3", "NOTCH1"])].copy()
    s4_jn["Pass_Depth_Filter"] = (s4_jn["Tumor_DP"] >= 100) & (s4_jn["Tumor_Alt_Reads"] >= 10)
    s4_jn["Pass_Paired_Normal_Filter"] = (
        (s4_jn["Normal_DP"] >= 10) &
        (s4_jn["Normal_Alt_Reads"] <= 2) &
        (s4_jn["Normal_VAF"] < 0.02) &
        (s4_jn["Tumor_VAF"] >= 5 * s4_jn["Normal_VAF"])
    )
    s4_jn["Pass_VAF_1_5pct_Filter"] = s4_jn["Tumor_VAF"] >= 0.015

    def classify_exclusion_reason(row) -> str:
        reasons = []
        if not row["Pass_Depth_Filter"]:
            reasons.append("Low_Depth_or_AltReads (DP<100 or Alt<10)")
        if not row["Pass_Paired_Normal_Filter"]:
            reasons.append("Matched_Normal_Leakage (Normal_Alt>2 or Tumor_VAF<5x_Normal_VAF)")
        if not row["Pass_VAF_1_5pct_Filter"]:
            reasons.append("Sub_Threshold_Low_VAF (<1.5%)")
        return "; ".join(reasons) if reasons else "Retained"

    s4_jn["Exclusion_Reason"] = s4_jn.apply(classify_exclusion_reason, axis=1)
    supp_cols = [
        "Patient_ID", "Gene.refGene", "VCF_CHROM", "VCF_POS", "VCF_REF", "VCF_ALT",
        "ExonicFunc.refGene", "AAChange.refGene", "avsnp147",
        "Tumor_DP", "Tumor_Alt_Reads", "Tumor_VAF",
        "Normal_DP", "Normal_Alt_Reads", "Normal_VAF",
        "Pass_Depth_Filter", "Pass_Paired_Normal_Filter", "Pass_VAF_1_5pct_Filter",
        "Exclusion_Reason"
    ]
    supp_table = s4_jn[supp_cols].sort_values(["Gene.refGene", "Tumor_VAF"], ascending=[True, False])
    supp_path = os.path.join(out_dir, "Supp_Table_Recurrent_JAK3_NOTCH1_Review.tsv")
    supp_table.to_csv(supp_path, sep="\t", index=False)

    # Print summary diagnostics
    print("\n=== [1] Final Panel Somatic Filtering Funnel (DP>=100, Alt>=10, VAF>=1.5%) ===")
    print(funnel_df.to_string(index=False))

    print("\n=== [2] Per-Patient Variant Burden (PyClone Viability, N=87) ===")
    c_nonsyn = df_step7.groupby("Patient_ID").size().reindex(all_patients, fill_value=0)
    c_pyclone = df_pyclone_final.groupby("Patient_ID").size().reindex(all_patients, fill_value=0)
    print(f"Non-Synonymous + Splice ({len(df_step7)} vars) : >=1 var: {(c_nonsyn>=1).sum()}/87 | >=2 vars: {(c_nonsyn>=2).sum()}/87 | >=3 vars: {(c_nonsyn>=3).sum()}/87")
    print(f"Incl. Synonymous SNVs   ({len(df_pyclone_final)} vars) : >=1 var: {(c_pyclone>=1).sum()}/87 | >=2 vars: {(c_pyclone>=2).sum()}/87 | >=3 vars: {(c_pyclone>=3).sum()}/87")

    print("\n=== [3] Updated Table R3-1 (Rebuttal Main Text) ===")
    print(table_r3_1.to_string(index=False))

    print("\n=== [4] Top 15 Mutated Genes (Final Clean Non-Synonymous + Splice, VAF >= 1.5%) ===")
    top_genes = (
        df_step7.groupby("Gene.refGene")["Patient_ID"]
        .nunique()
        .sort_values(ascending=False)
        .head(15)
    )
    for g, cnt in top_genes.items():
        print(f"  {g:<12} : {cnt:2d} / {len(vcf_files)} patients ({cnt / len(vcf_files) * 100:.1f}%)")

    print(f"\n[INFO] Flagged artifacts for review: {len(flagged_df)} variants -> {flagged_out}")


if __name__ == "__main__":
    main()
