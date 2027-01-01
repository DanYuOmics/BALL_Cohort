#!/bin/bash

# -------------------------------
# Configuration
# -------------------------------
BAM_PATH="/data/BALL_processed/BALL_NBAP_complete/mutect2_output"
ANNOVAR_PATH="/data/yudan_ref/genomics/annovar"
HUMANDB="${ANNOVAR_PATH}/humandb/hg38"
BUILDVER="hg38"
PROTOCOL="refGene,cytoBand,exac03,avsnp147,dbnsfp30a,clinvar_20210501"
OPERATION="g,r,f,f,f,f"
OUTDIR="${BAM_PATH}/annovar_output"

# Create output directory if it doesn't exist
mkdir -p "$OUTDIR"

# -------------------------------
# Function to annotate one file
# -------------------------------
annotate_one() {
    file="$1"
    SAMPLE=$(basename "$file" .vcf.gz)
    OUTPREFIX="${OUTDIR}/${SAMPLE}"

    echo "🧬 Annotating: $SAMPLE"

    perl "${ANNOVAR_PATH}/table_annovar.pl" "$file" "$HUMANDB" \
        -buildver "$BUILDVER" \
        -out "$OUTPREFIX" \
        -remove \
        -protocol "$PROTOCOL" \
        -operation "$OPERATION" \
        -nastring . \
        -vcfinput \
        -polish

    echo "✅ Done: ${OUTPREFIX}.${BUILDVER}_multianno.vcf"
}

export -f annotate_one
export ANNOVAR_PATH HUMANDB BUILDVER PROTOCOL OPERATION OUTDIR

# -------------------------------
# Run in parallel
# -------------------------------
find "$BAM_PATH" -name "*.vcf.gz" | parallel -j 87 annotate_one {}

echo "🎉 All annotations completed in parallel. Results in: $OUTDIR"

