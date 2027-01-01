#!/bin/bash

BASE_DIR=/data/BALL_processed/BALL_NBAP_complete
OUT_DIR=$BASE_DIR/results_2rd/bam
REF=/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa

mkdir -p "$OUT_DIR"

export OUT_DIR REF

find "$BASE_DIR" -maxdepth 1 -type d -name "DDN*" | parallel -j 12 '
    sample_id=$(basename {})
    
    tumour_1=$(ls {}/E*_TUMOUR_1.fq.gz)
    tumour_2=$(ls {}/E*_TUMOUR_2.fq.gz)
    normal_1=$(ls {}/E*_NORMAL_1.fq.gz)
    normal_2=$(ls {}/E*_NORMAL_2.fq.gz)

    echo "Processing $sample_id..."

    RG_T="@RG\tID:${sample_id}_TUMOUR\tSM:${sample_id}_TUMOUR\tPL:ILLUMINA"
    bwa mem -t 4 -R "$RG_T" "$REF" "$tumour_1" "$tumour_2" \
        | samtools view -Shb - > "$OUT_DIR/${sample_id}_TUMOUR.bam"

    RG_N="@RG\tID:${sample_id}_NORMAL\tSM:${sample_id}_NORMAL\tPL:ILLUMINA"
    bwa mem -t 4 -R "$RG_N" "$REF" "$normal_1" "$normal_2" \
        | samtools view -Shb - > "$OUT_DIR/${sample_id}_NORMAL.bam"

    echo "Finished $sample_id"
'

