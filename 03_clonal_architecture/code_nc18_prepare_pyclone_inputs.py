#!/usr/bin/env python3
"""
Step 4 (code_nc18): Finalize PyClone / PyClone-VI Input Files for Panel_87 Discovery Cohort
Integrates:
  1. Finalized CNV truth (panel_87_cnv_filtered_truth.tsv) mapped strictly to conservative
     integer allelic copy numbers:
       - Homozygous deletion (CN_State == 0): major_cn=0, minor_cn=0
       - Hemizygous loss (CN_State == 1):     major_cn=1, minor_cn=0
       - Diploid neutral (CN_State == 2):     major_cn=1, minor_cn=1
       - Copy gain (CN_State >= 3):           major_cn=2, minor_cn=1
     (with sex-matched normal_cn=1 for male chrX/chrY and gap-free diploid filling).
  2. Clean somatic variants (panel_somatic_variants_final_qc.tsv, Artifact_Review_Flag == 'Clean').
  3. Estimated tumor purity (panel_87_tumor_purity.tsv).
"""

import os
import numpy as np
import pandas as pd

OUT_DIR = "/data/BALL_processed/NC_revision_1st"
PANEL_TRUTH_PATH = os.path.join(OUT_DIR, "panel_87_cnv_filtered_truth.tsv")
VAR_PYCLONE_PATH = os.path.join(OUT_DIR, "panel_somatic_variants_final_qc.tsv")
PURITY_PATH = os.path.join(OUT_DIR, "panel_87_tumor_purity.tsv")

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
ALL_CHROMS = AUTOSOMES + ["chrX", "chrY"]

HG38_CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441,  "chr18": 80373285,  "chr19": 58617616,  "chr20": 64444167,
    "chr21": 46709983,  "chr22": 50818468,  "chrX": 156040895,  "chrY": 57227415,
}


def conservative_cn_to_alleles(cn_state: int, is_male_sex_chr: bool) -> tuple:
    if is_male_sex_chr:
        normal_cn = 1
        if cn_state <= 0:
            return 0, 0, normal_cn
        elif cn_state == 1:
            return 1, 0, normal_cn
        else:
            return 2, 0, normal_cn
    else:
        normal_cn = 2
        if cn_state <= 0:
            return 0, 0, normal_cn
        elif cn_state == 1:
            return 1, 0, normal_cn
        elif cn_state == 2:
            return 1, 1, normal_cn
        else:
            return 2, 1, normal_cn


def build_conservative_gapfree_cnv(seg_df: pd.DataFrame) -> pd.DataFrame:
    samples = sorted(seg_df["Sample_ID"].unique())
    sex_map = seg_df.groupby("Sample_ID")["Inferred_Sex"].first().to_dict()

    all_rows = []
    for sid in samples:
        sex = sex_map.get(sid, "Female")
        s_segs = seg_df[seg_df["Sample_ID"] == sid]

        for chrom in ALL_CHROMS:
            chrom_len = HG38_CHROM_SIZES[chrom]
            is_male_sex = (sex == "Male" and chrom in {"chrX", "chrY"})
            def_cn_state = 1 if is_male_sex else 2
            def_maj, def_min, def_norm = conservative_cn_to_alleles(def_cn_state, is_male_sex)

            c_segs = s_segs[s_segs["chromosome"] == chrom].sort_values(by=["start", "end"])
            if c_segs.empty:
                all_rows.append({
                    "sample_id": sid, "chromosome": chrom, "start": 1, "end": chrom_len,
                    "major_cn": def_maj, "minor_cn": def_min, "normal_cn": def_norm,
                    "source": "diploid_gap_fill"
                })
                continue

            cursor = 1
            for _, r in c_segs.iterrows():
                st = max(cursor, int(r["start"]))
                en = min(chrom_len, int(r["end"]))
                if en <= st:
                    continue
                if st > cursor:
                    all_rows.append({
                        "sample_id": sid, "chromosome": chrom, "start": cursor, "end": st,
                        "major_cn": def_maj, "minor_cn": def_min, "normal_cn": def_norm,
                        "source": "diploid_gap_fill"
                    })

                cn_val = int(r["CN_State"])
                maj_cn, min_cn, norm_cn = conservative_cn_to_alleles(cn_val, is_male_sex)
                all_rows.append({
                    "sample_id": sid, "chromosome": chrom, "start": st, "end": en,
                    "major_cn": maj_cn, "minor_cn": min_cn, "normal_cn": norm_cn,
                    "source": "cnvkit_filtered"
                })
                cursor = en + 1

            if cursor <= chrom_len:
                all_rows.append({
                    "sample_id": sid, "chromosome": chrom, "start": cursor, "end": chrom_len,
                    "major_cn": def_maj, "minor_cn": def_min, "normal_cn": def_norm,
                    "source": "diploid_gap_fill"
                })

    return pd.DataFrame(all_rows)


def main():
    print("[1/3] Building conservative gap-free integer CN table (0/0, 1/0, 1/1, 2/1)...")
    panel_segs = pd.read_csv(PANEL_TRUTH_PATH, sep="\t")
    cnv_df = build_conservative_gapfree_cnv(panel_segs)
    cnv_out = os.path.join(OUT_DIR, "panel_cnv_conservative_for_pyclone.tsv")
    cnv_df.to_csv(cnv_out, sep="\t", index=False)

    print("[2/3] Loading clean somatic variants & estimated tumor purities...")
    purity_df = pd.read_csv(PURITY_PATH, sep="\t")
    purity_map = dict(zip(purity_df["Sample_ID"].astype(str), purity_df["Estimated_Tumor_Purity"].astype(float)))
    method_map = dict(zip(purity_df["Sample_ID"].astype(str), purity_df["Purity_Estimation_Method"].astype(str)))

    vdf = pd.read_csv(VAR_PYCLONE_PATH, sep="\t")
    n_raw_vars = len(vdf)
    if "Artifact_Review_Flag" in vdf.columns:
        vdf = vdf[vdf["Artifact_Review_Flag"] == "Clean"].copy()
    print(f"  Retained {len(vdf)}/{n_raw_vars} clean somatic variants across {vdf['Patient_ID'].nunique()} patients")

    cn_by_sample_chr = {
        (sid, chrom): df for (sid, chrom), df in cnv_df.groupby(["sample_id", "chromosome"])
    }

    pyclone_rows = []
    unmatched = 0
    homdel_adjusted_hits = []

    for _, vr in vdf.iterrows():
        sid = str(vr["Patient_ID"])
        chrom = str(vr["Chr"])
        if not chrom.startswith("chr"):
            chrom = "chr" + chrom
        pos = int(vr["Start"])
        ref = str(vr["Ref"])
        alt = str(vr["Alt"])
        gene = str(vr.get("Gene.refGene", "Unknown"))

        alt_reads = int(vr["Tumor_Alt_Reads"])
        ref_reads = int(vr["Tumor_Ref_Reads"]) if "Tumor_Ref_Reads" in vr and pd.notna(vr["Tumor_Ref_Reads"]) else int(vr["Tumor_DP"]) - alt_reads

        sub = cn_by_sample_chr.get((sid, chrom), pd.DataFrame())
        hit = sub[(sub["start"] <= pos) & (sub["end"] >= pos)] if not sub.empty else pd.DataFrame()
        if len(hit) == 0:
            unmatched += 1
            continue

        hr = hit.iloc[0]
        maj_cn = int(hr["major_cn"])
        min_cn = int(hr["minor_cn"])
        norm_cn = int(hr["normal_cn"])

        if maj_cn == 0 and min_cn == 0:
            homdel_adjusted_hits.append(f"{sid}:{gene}:{chrom}:{pos} (VAF={float(vr['Tumor_VAF']):.3f})")
            maj_cn = 1

        mut_id = f"{sid}:{gene}:{chrom}:{pos}:{ref}>{alt}"
        pyclone_rows.append({
            "mutation_id": mut_id,
            "sample_id": sid,
            "gene": gene,
            "chromosome": chrom,
            "position": pos,
            "ref_counts": ref_reads,
            "alt_counts": alt_reads,
            "var_counts": alt_reads,
            "vaf": round(float(vr["Tumor_VAF"]), 6),
            "major_cn": maj_cn,
            "minor_cn": min_cn,
            "normal_cn": norm_cn,
            "tumour_content": round(purity_map.get(sid, 0.6909), 4),
            "purity_method": method_map.get(sid, "Unknown"),
        })

    pyc_df = pd.DataFrame(pyclone_rows)
    assert unmatched == 0, f"Found {unmatched} unmatched variants!"

    print("\n[3/3] Exporting unified & per-patient PyClone input tables...")
    unified_out = os.path.join(OUT_DIR, "pyclone_vi_input_all_patients.tsv")
    pyc_df.to_csv(unified_out, sep="\t", index=False)

    per_pt_dir = os.path.join(OUT_DIR, "pyclone_per_patient_tsvs")
    os.makedirs(per_pt_dir, exist_ok=True)
    classic_cols = ["mutation_id", "ref_counts", "var_counts", "normal_cn", "minor_cn", "major_cn"]
    for sid, sdf in pyc_df.groupby("sample_id"):
        sdf[classic_cols].to_csv(os.path.join(per_pt_dir, f"{sid}.tsv"), sep="\t", index=False)

    pt_counts = pyc_df.groupby("sample_id").size()
    print("\n=== PyClone Input Summary (Panel_87 Discovery Cohort) ===")
    print(f"  Total clean somatic mutations prepared: {len(pyc_df)} (unmatched = {unmatched})")
    print(f"  Variants overlapping 0+0 segment adjusted to 1+0: {len(homdel_adjusted_hits)}")
    if homdel_adjusted_hits:
        print(f"    Adjusted variants: {', '.join(homdel_adjusted_hits)}")
    print("  Patient Mutation Burden Tiers for PyClone Clustering:")
    print(f"    Patients with >=1 mutation: {(pt_counts >= 1).sum()}/87")
    print(f"    Patients with >=2 mutations: {(pt_counts >= 2).sum()}/87")
    print(f"    Patients with >=3 mutations: {(pt_counts >= 3).sum()}/87")
    print(f"    Patients with >=4 mutations: {(pt_counts >= 4).sum()}/87")
    print("  Conservative Allelic Copy Number State Distribution across Somatic Variants:")
    cn_labels = pyc_df.apply(lambda r: f"{r['major_cn']}+{r['minor_cn']} (normal_cn={r['normal_cn']})", axis=1)
    for k, v in cn_labels.value_counts().items():
        print(f"    {k}: {v} variants ({100.0*v/len(pyc_df):.1f}%)")

    print(f"\nSaved finalized PyClone inputs:")
    print(f"  1. Unified PyClone-VI table: {unified_out}")
    print(f"  2. Per-patient classic PyClone TSVs ({pyc_df['sample_id'].nunique()} files): {per_pt_dir}/")
    print(f"  3. Conservative gap-free CNV reference: {cnv_out}")


if __name__ == "__main__":
    main()
