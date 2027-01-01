#!/usr/bin/env bash
set -euo pipefail

BASE_IN="/home/dyu/DanYu_BVSc_PhD/BALL_processed/BALL_wes/bam"
BASE_OUT="/home/dyu/DanYu_BVSc_PhD/BALL_processed/BALL_wes/dedup_bam"

mkdir -p "$BASE_OUT"

# Clean up leftover tmp shards
rm -f "$BASE_OUT"/*.tmp.*.bam || true

export BASE_OUT

find "$BASE_IN" -name "*_TUMOUR.bam" | parallel -j 33 '
  bam={}
  sample=$(basename "$bam" _TUMOUR.bam)
  log="$BASE_OUT/${sample}.log"

  {
    echo "[$(date)] Processing sample: $sample"

    # Step 1: Sort raw BAM
    sorted="$BASE_OUT/${sample}_TUMOUR.sorted.bam"
    samtools sort -o "$sorted" -O bam -@ 8 "$bam"
    samtools index "$sorted"

    # Step 2: Fix header (remove SO:unsorted)
    samtools view -H "$sorted" | grep -v "SO:unsorted" \
      | samtools reheader - "$sorted" > "${sorted%.bam}.fixed.bam"
    mv "${sorted%.bam}.fixed.bam" "$sorted"

    # Sanity check
    if ! samtools view -H "$sorted" | grep -q "SO:coordinate"; then
      echo "[$(date)] ERROR: $sample header not coordinate-sorted"
      exit 1
    fi

    # Step 3: Mark duplicates
    dedup="$BASE_OUT/${sample}_TUMOUR.dedup.bam"
    metrics="$BASE_OUT/${sample}_TUMOUR.dedup.metrics.txt"
    gatk MarkDuplicates -I "$sorted" -O "$dedup" -M "$metrics" --REMOVE_DUPLICATES true

    # Step 4: Add read groups
    reheader="$BASE_OUT/${sample}_TUMOUR.dedup.reheader.bam"
    gatk AddOrReplaceReadGroups \
      -I "$dedup" -O "$reheader" \
      -RGID "$sample" -RGLB lib1 -RGPL ILLUMINA -RGPU unit1 -RGSM "$sample"

    # Step 5: Final sort + index
    final="$BASE_OUT/${sample}_TUMOUR.dedup.reheader.rg.sorted.bam"
    samtools sort -o "$final" "$reheader"
    samtools index "$final"

    # Step 6: QC
    samtools flagstat "$final" > "$BASE_OUT/${sample}_qc.txt"

    if [ -s "$final" ]; then
      echo "[$(date)] Finished sample: $sample"
    else
      echo "[$(date)] ERROR: $sample final BAM missing or empty"
      exit 1
    fi
  } &> "$log"
'

