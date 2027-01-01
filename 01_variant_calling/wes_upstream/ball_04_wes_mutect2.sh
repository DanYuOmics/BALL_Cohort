#!/usr/bin/env bash
set -euo pipefail

#############################################
# Mutect2 Somatic Variant Calling Pipeline
#############################################

BASE_DIR="/home/dyu/DanYu_BVSc_PhD/BALL_processed/BALL_wes/dedup_bam"
OUT_DIR="/home/dyu/DanYu_BVSc_PhD/BALL_processed/BALL_wes/mutect2_results"
LOG_DIR="$OUT_DIR/logs"
TMP_DIR="/home/dyu/tmp"

REF="/home/dyu/DanYu_BVSc_PhD/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
PON="/home/dyu/DanYu_BVSc_PhD/yudan_ref/genomics/1000g_pon.hg38.vcf.gz"
GERM="/home/dyu/DanYu_BVSc_PhD/yudan_ref/genomics/af-only-gnomad.hg38.vcf.gz"

mkdir -p "$OUT_DIR" "$LOG_DIR" "$TMP_DIR"

#############################################
# Step 1: Cleanup old outputs
#############################################
echo "[$(date)] Cleaning up old Mutect2 outputs..."
rm -f "$OUT_DIR"/*.{unfiltered.vcf.gz,filtered.vcf.gz,pileups.table,contamination.table,f1r2.tar.gz,read-orientation-model.tar.gz} || true

#############################################
# Step 2: Run Mutect2 workflow in parallel
#############################################
echo "[$(date)] Found $(find "$BASE_DIR" -name "*TUMOUR.dedup.reheader.rg.sorted.bam" | wc -l) BAMs to process"

find "$BASE_DIR" -name "*TUMOUR.dedup.reheader.rg.sorted.bam" | parallel -j 33 '
  TUMOUR_BAM={}
  SAMPLE=$(basename "$TUMOUR_BAM" _TUMOUR.dedup.reheader.rg.sorted.bam)
  OUT_PREFIX="/home/dyu/DanYu_BVSc_PhD/BALL_processed/BALL_wes/mutect2_results/${SAMPLE}"
  LOG_FILE="/home/dyu/DanYu_BVSc_PhD/BALL_processed/BALL_wes/mutect2_results/logs/${SAMPLE}.log"

  {
    echo "[$(date)] === Starting Mutect2 workflow for sample: $SAMPLE ==="

    gatk Mutect2 \
      -R "'"$REF"'" \
      -I "$TUMOUR_BAM" -tumor "$SAMPLE" \
      --panel-of-normals "'"$PON"'" \
      --germline-resource "'"$GERM"'" \
      --f1r2-tar-gz "${OUT_PREFIX}.f1r2.tar.gz" \
      --native-pair-hmm-threads 6 \
      --tmp-dir "'"$TMP_DIR"'" \
      -O "${OUT_PREFIX}.unfiltered.vcf.gz"

    gatk LearnReadOrientationModel \
      -I "${OUT_PREFIX}.f1r2.tar.gz" \
      -O "${OUT_PREFIX}.read-orientation-model.tar.gz"

    gatk GetPileupSummaries \
      -I "$TUMOUR_BAM" \
      -V "'"$GERM"'" \
      -L "'"$GERM"'" \
      -R "'"$REF"'" \
      -O "${OUT_PREFIX}.tumour.pileups.table"

    gatk CalculateContamination \
      -I "${OUT_PREFIX}.tumour.pileups.table" \
      -O "${OUT_PREFIX}.contamination.table"

    gatk FilterMutectCalls \
      -R "'"$REF"'" \
      -V "${OUT_PREFIX}.unfiltered.vcf.gz" \
      --contamination-table "${OUT_PREFIX}.contamination.table" \
      --ob-priors "${OUT_PREFIX}.read-orientation-model.tar.gz" \
      -O "${OUT_PREFIX}.filtered.vcf.gz"

    echo "[$(date)] === Finished Mutect2 workflow for sample: $SAMPLE ==="
  } &> "$LOG_FILE"
'

#############################################
# Step 3: Completion message
#############################################
echo "[$(date)] ✅ Mutect2 tumour-only analysis finished."
echo "Results are in: $OUT_DIR"

