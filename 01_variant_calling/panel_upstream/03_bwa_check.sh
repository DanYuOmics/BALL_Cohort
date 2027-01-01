#!/bin/bash

# Directory containing BAM files
BAM_DIR="results_2rd/bam"

# Counter for failed files
FAILED=0

# Loop through all BAM files
for bam in "$BAM_DIR"/*.bam; do
    if samtools quickcheck "$bam"; then
        echo "✅ OK: $bam"
    else
        echo "❌ ERROR: $bam"
        ((FAILED++))
    fi
done

# Summary
if [ "$FAILED" -eq 0 ]; then
    echo "🎉 All BAM files passed integrity check!"
else
    echo "⚠️ $FAILED BAM files failed integrity check."
fi

