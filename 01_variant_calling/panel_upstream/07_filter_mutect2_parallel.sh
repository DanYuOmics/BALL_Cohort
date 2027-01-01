#!/bin/bash

# Set reference genome path
REF="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
OUTDIR="/data/BALL_processed/BALL_NBAP_complete/mutect2_output"

# Number of parallel jobs (adjust based on your CPU)
JOBS=87

# Run FilterMutectCalls in parallel
ls ${OUTDIR}/*.vcf.gz | parallel -j ${JOBS} '
  SAMPLE=$(basename {} .vcf.gz);
  echo "🔍 Filtering $SAMPLE...";
  gatk FilterMutectCalls \
    -V {} \
    -R '"${REF}"' \
    -O '"${OUTDIR}"'/${SAMPLE}.filtered.vcf.gz;
  echo "✅ Finished: ${SAMPLE}.filtered.vcf.gz";
'

