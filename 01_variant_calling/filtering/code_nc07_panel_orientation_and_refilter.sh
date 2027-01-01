#!/usr/bin/env bash
set -euo pipefail

export PATH="/home/dyu/miniconda3/envs/gatk/bin:$PATH"

BAM_DIR="/data/BALL_processed/BALL_NBAP_complete/results_2rd/dedup_bam"
RAW_VCF_DIR="/data/BALL_processed/BALL_NBAP_complete/mutect2_output"
CONT_DIR="/data/BALL_processed/NC_revision_1st/panel_contamination_qc"
BED="/data/BALL_processed/NC_revision_1st/panel_hg38.bed"
REF="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
OUT_DIR="/data/BALL_processed/NC_revision_1st/panel_mutect2_refiltered"

mkdir -p "$OUT_DIR/f1r2" "$OUT_DIR/rom" "$OUT_DIR/vcf" "$OUT_DIR/logs"

# Step 1-3: 87-core parallel post hoc CollectF1R2Counts -> LearnReadOrientationModel -> FilterMutectCalls
find "$RAW_VCF_DIR" -maxdepth 1 -name "*.vcf.gz" ! -name "*.filtered.vcf.gz" ! -name "*.clean.vcf.gz" | sort | parallel -j 87 '
  VCF={}
  SAMPLE=$(basename "$VCF" .vcf.gz)
  TBAM="'"$BAM_DIR"'/${SAMPLE}_TUMOUR.sort.dedup.bam"
  F1R2="'"$OUT_DIR"'/f1r2/${SAMPLE}.f1r2.tar.gz"
  ROM="'"$OUT_DIR"'/rom/${SAMPLE}.read-orientation-model.tar.gz"
  CONT="'"$CONT_DIR"'/${SAMPLE}.contamination.table"
  OUT_VCF="'"$OUT_DIR"'/vcf/${SAMPLE}.refiltered.vcf.gz"
  LOG="'"$OUT_DIR"'/logs/${SAMPLE}.log"

  {
    gatk CollectF1R2Counts \
      -I "$TBAM" \
      -R "'"$REF"'" \
      -L "'"$BED"'" \
      -O "$F1R2"

    gatk LearnReadOrientationModel \
      -I "$F1R2" \
      -O "$ROM"

    gatk FilterMutectCalls \
      -V "$VCF" \
      -R "'"$REF"'" \
      --contamination-table "$CONT" \
      --orientation-bias-artifact-priors "$ROM" \
      -O "$OUT_VCF"
  } &> "$LOG"
'

# Step 4: Strict allele-aware audit of Version A (panel_somatic_variants_clean.tsv) -> Version B (panel_somatic_variants_final_qc.tsv)
/home/dyu/miniconda3/envs/cnvkit_env/bin/python - << 'PYEOF'
import gzip, os, pandas as pd
from collections import defaultdict

vars_df = pd.read_csv("/data/BALL_processed/NC_revision_1st/panel_somatic_variants_clean.tsv", sep="\t")
vcf_dir = "/data/BALL_processed/NC_revision_1st/panel_mutect2_refiltered/vcf"

# Index refiltered VCF records by (Patient_ID, Chrom) -> list of (pos, ref, alt, filter)
vcf_index = defaultdict(list)
for sid in sorted(vars_df["Patient_ID"].unique()):
    vpath = os.path.join(vcf_dir, f"{sid}.refiltered.vcf.gz")
    if not os.path.exists(vpath):
        continue
    with gzip.open(vpath, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            chrom, pos, _, ref, alts, _, flt = parts[:7]
            for alt in alts.split(","):
                vcf_index[(sid, str(chrom))].append((int(pos), str(ref), str(alt), flt))

chr_col = "Chr" if "Chr" in vars_df.columns else [c for c in vars_df.columns if "chr" in c.lower()][0]
pos_col = "Start" if "Start" in vars_df.columns else [c for c in vars_df.columns if "start" in c.lower() or "pos" in c.lower()][0]
ref_col = "Ref" if "Ref" in vars_df.columns else [c for c in vars_df.columns if "ref" == c.lower()][0]
alt_col = "Alt" if "Alt" in vars_df.columns else [c for c in vars_df.columns if "alt" == c.lower()][0]

def match_vcf_filter(row):
    chrom = str(row[chr_col])
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom
    pos = int(row[pos_col])
    ref = str(row[ref_col])
    alt = str(row[alt_col])
    records = vcf_index.get((row["Patient_ID"], chrom), [])

    # Case 1: Direct VCF-style coordinate and allele match (SNVs / MNVs / unstripped indels)
    for v_pos, v_ref, v_alt, v_flt in records:
        if v_pos == pos and v_ref == ref and v_alt == alt:
            return v_flt

    # Case 2: Annovar-normalized deletion (Ref != "-", Alt == "-")
    # VCF representation is pos - 1, v_ref = anchor + deleted_seq, v_alt = anchor
    if alt == "-" and ref != "-":
        del_len = len(ref)
        for v_pos, v_ref, v_alt, v_flt in records:
            if v_pos == pos - 1 and (len(v_ref) - len(v_alt)) == del_len and v_ref.endswith(ref):
                return v_flt

    # Case 3: Annovar-normalized insertion (Ref == "-", Alt != "-")
    # VCF representation is pos, v_ref = anchor, v_alt = anchor + inserted_seq
    if ref == "-" and alt != "-":
        ins_len = len(alt)
        for v_pos, v_ref, v_alt, v_flt in records:
            if v_pos == pos and (len(v_alt) - len(v_ref)) == ins_len and v_alt.endswith(alt):
                return v_flt

    # Case 4: Complex block substitution in Annovar (Ref != "-", Alt != "-", lengths differ or shifted)
    net_delta = len(alt) - len(ref)
    for v_pos, v_ref, v_alt, v_flt in records:
        if v_pos in (pos, pos - 1) and (len(v_alt) - len(v_ref)) == net_delta:
            return v_flt

    return "NOT_FOUND_IN_VCF"

vars_df["Refiltered_GATK_FILTER"] = vars_df.apply(match_vcf_filter, axis=1)

print("=== Orientation + Contamination Refiltering Audit (Version A -> Version B) ===")
print(vars_df["Refiltered_GATK_FILTER"].value_counts().to_string())

failed = vars_df[vars_df["Refiltered_GATK_FILTER"] != "PASS"]
if len(failed) > 0:
    print("\n=== Variants Flagged by Orientation / Contamination / GATK ===")
    cols = [c for c in ["Patient_ID", "Gene.refGene", "AAChange.refGene", "Tumor_VAF", "Refiltered_GATK_FILTER"] if c in failed.columns]
    print(failed[cols].to_string(index=False))

passed_df = vars_df[vars_df["Refiltered_GATK_FILTER"] == "PASS"].copy()
passed_df.to_csv("/data/BALL_processed/NC_revision_1st/panel_somatic_variants_final_qc.tsv", sep="\t", index=False)
print(f"\nVersion A (panel_somatic_variants_clean.tsv): {len(vars_df)} variants")
print(f"Version B (panel_somatic_variants_final_qc.tsv): {len(passed_df)} variants across {passed_df['Patient_ID'].nunique()} patients")
PYEOF
