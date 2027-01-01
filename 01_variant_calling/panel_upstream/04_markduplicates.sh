#!/bin/bash

# Directories
BASE_DIR="/data/BALL_processed/BALL_NBAP_complete"
BAM_DIR="$BASE_DIR/results_2rd/bam"
DEDUP_DIR="$BASE_DIR/results_2rd/dedup_bam"
LOG_DIR="$BASE_DIR/logs/markduplicates"
TMP_DIR="/data/tmp"

mkdir -p "$DEDUP_DIR" "$LOG_DIR"

MAX_JOBS=10  # Adjust based on system load

export BAM_DIR DEDUP_DIR LOG_DIR TMP_DIR

find "$BAM_DIR" -name "*.bam" | parallel -j "$MAX_JOBS" --eta '
    file={}
    sample_name=$(basename "$file" .bam)
    out_bam="$DEDUP_DIR/${sample_name}.sort.dedup.bam"
    log_file="$LOG_DIR/${sample_name}.log"

    echo "🔁 Reprocessing: $sample_name"

    gatk MarkDuplicatesSpark \
        -I "$file" \
        -O "$out_bam" \
        -M "$DEDUP_DIR/${sample_name}.sort.dedup.metrics" \
        --conf "spark.executor.memory=16g" \
        --conf "spark.driver.memory=16g" \
        --remove-sequencing-duplicates true \
        --tmp-dir "$TMP_DIR" \
        > "$log_file" 2>&1

    echo "✅ Finished: $sample_name"
'

