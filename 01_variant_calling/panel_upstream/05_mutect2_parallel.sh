#!/usr/bin/env bash
set -euo pipefail

# Check for required input
if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <tumor_bam_file>"
  exit 1
fi

TUMOR_BAM="$1"

# Extract sample ID from filename
SAMPLE_ID=$(basename "$TUMOR_BAM" | sed -E 's/_TUMOUR\.sort\.dedup\.bam$//')

# Define paths
NORMAL_BAM="/data/BALL_processed/BALL_NBAP_complete/results_2rd/dedup_bam/${SAMPLE_ID}_NORMAL.sort.dedup.bam"
VCF_OUT="/data/BALL_processed/BALL_NBAP_complete/mutect2_output/${SAMPLE_ID}.vcf.gz"
LOG_DIR="/data/BALL_processed/BALL_NBAP_complete/mutect2_logs"
LOG_FILE="${LOG_DIR}/${SAMPLE_ID}.log"

REF="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
PON="/data/yudan_ref/genomics/1000g_pon.hg38.vcf.gz"
GERM="/data/yudan_ref/genomics/af-only-gnomad.hg38.vcf.gz"
TMP="/data/tmp"

# Create log directory if needed
mkdir -p "$LOG_DIR"

# Start logging
{
  echo "[$(date)] Starting Mutect2 for sample: $SAMPLE_ID"
  echo "Tumor BAM: $TUMOR_BAM"
  echo "Normal BAM: $NORMAL_BAM"
  echo "Output VCF: $VCF_OUT"

  # Validate input files
  for FILE in "$TUMOR_BAM" "$NORMAL_BAM" "$REF" "$PON" "$GERM"; do
    if [[ ! -f "$FILE" ]]; then
      echo "Error: Required file not found: $FILE"
      exit 2
    fi
  done

  # Extract sample name from BAM header
  NORMAL_SAMPLE=$(samtools view -H "$NORMAL_BAM" | grep '^@RG' | head -n1 | sed -E 's/.*SM:([^\t]+).*/\1/')
  echo "Normal sample name: $NORMAL_SAMPLE"

  # Run Mutect2
  gatk Mutect2 \
    -R "$REF" \
    -I "$TUMOR_BAM" \
    -I "$NORMAL_BAM" \
    -normal "$NORMAL_SAMPLE" \
    --panel-of-normals "$PON" \
    --germline-resource "$GERM" \
    --native-pair-hmm-threads 1 \
    --tmp-dir "$TMP" \
    -O "$VCF_OUT"

  echo "[$(date)] Finished Mutect2 for sample: $SAMPLE_ID"
} &> "$LOG_FILE"

