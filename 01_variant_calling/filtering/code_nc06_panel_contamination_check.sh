#!/usr/bin/env bash
set -euo pipefail

export PATH="/home/dyu/miniconda3/envs/gatk/bin:$PATH"

BAM_DIR="/data/BALL_processed/BALL_NBAP_complete/results_2rd/dedup_bam"
BED="/data/BALL_processed/NC_revision_1st/panel_hg38.bed"
REF="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
GERM="/data/yudan_ref/genomics/small_exac_common_3.hg38.vcf.gz"
OUT_DIR="/data/BALL_processed/NC_revision_1st/panel_contamination_qc"

mkdir -p "$OUT_DIR/logs"

find "$BAM_DIR" -name "*_TUMOUR.sort.dedup.bam" | sort | parallel -j 87 '
  TBAM={}
  SAMPLE=$(basename "$TBAM" _TUMOUR.sort.dedup.bam)
  NBAM="'"$BAM_DIR"'/${SAMPLE}_NORMAL.sort.dedup.bam"
  PREFIX="'"$OUT_DIR"'/${SAMPLE}"
  LOG="'"$OUT_DIR"'/logs/${SAMPLE}.log"

  {
    gatk GetPileupSummaries \
      -I "$TBAM" \
      -V "'"$GERM"'" \
      -L "'"$BED"'" \
      -R "'"$REF"'" \
      -O "${PREFIX}.tumour.pileups.table"

    gatk GetPileupSummaries \
      -I "$NBAM" \
      -V "'"$GERM"'" \
      -L "'"$BED"'" \
      -R "'"$REF"'" \
      -O "${PREFIX}.normal.pileups.table"

    gatk CalculateContamination \
      -I "${PREFIX}.tumour.pileups.table" \
      -matched "${PREFIX}.normal.pileups.table" \
      -O "${PREFIX}.contamination.table"
  } &> "$LOG"
'

/home/dyu/miniconda3/envs/cnvkit_env/bin/python -c '
import glob, os, pandas as pd
rows = []
for p in sorted(glob.glob("/data/BALL_processed/NC_revision_1st/panel_contamination_qc/*.contamination.table")):
    sid = os.path.basename(p).replace(".contamination.table", "")
    df = pd.read_csv(p, sep="\t")
    rows.append({"Patient_ID": sid, "Contamination": float(df["contamination"].iloc[0]), "Error": float(df["error"].iloc[0])})
res = pd.DataFrame(rows).sort_values("Contamination", ascending=False)
res.to_csv("/data/BALL_processed/NC_revision_1st/panel_contamination_summary.tsv", sep="\t", index=False)
print(f"Total Panel samples checked: {len(res)} | Max contamination: {res[\"Contamination\"].max():.6f} | Samples > 0.02: {(res[\"Contamination\"] > 0.02).sum()}")
print(res.head(10).to_string(index=False))
'
