#!/bin/bash
set -euo pipefail

OUT_DIR="/data/BALL_processed/NC_revision_1st"
RAW_DIR="/data/BALL_processed/BALL_NBAP_complete"
CHAIN="/data/yudan_ref/genomics/liftover/hg19ToHg38.over.chain.gz"
LIFTOVER="/data/yudan_ref/genomics/liftover/liftOver"
[ -x "$LIFTOVER" ] || LIFTOVER="/data/TR_xl/evolution/reference_annotation/liftOver"

echo "Using liftOver: $LIFTOVER"
echo "Using chain:    $CHAIN"

# 1. Inspect raw NLP.bed and prepare 4-column hg19 BED (chrom, start, end, gene)
head -n 3 "$RAW_DIR/NLP.bed"
awk -F'\t' 'BEGIN{OFS="\t"} $0 !~ /^#/ && NF>=3 {
    chr = ($1 ~ /^chr/) ? $1 : "chr"$1;
    gene = (NF>=4 && $4!="" && $4!=".") ? $4 : "Target";
    print chr, $2, $3, gene
}' "$RAW_DIR/NLP.bed" > "$OUT_DIR/tmp_panel_hg19_bed4.bed"

"$LIFTOVER" "$OUT_DIR/tmp_panel_hg19_bed4.bed" "$CHAIN" \
    "$OUT_DIR/tmp_panel_hg38_raw.bed" "$OUT_DIR/tmp_panel_hg38_unmapped.bed"

awk -F'\t' 'BEGIN{OFS="\t"} $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {print $1, $2, $3, $4}' \
    "$OUT_DIR/tmp_panel_hg38_raw.bed" | sort -k1,1V -k2,2n -k3,3n > "$OUT_DIR/panel_hg38_genes.bed"

# 2. Prepare 4-column hg19 BED from IDT.bed (col 5 is gene_symbol) and liftOver to hg38
awk -F'\t' 'BEGIN{OFS="\t"} $0 !~ /^#/ && NF>=5 {
    chr = ($1 ~ /^chr/) ? $1 : "chr"$1;
    gene = ($5!="" && $5!=".") ? $5 : "Target";
    print chr, $2, $3, gene
}' "$RAW_DIR/IDT.bed" > "$OUT_DIR/tmp_idt_hg19_bed4.bed"

"$LIFTOVER" "$OUT_DIR/tmp_idt_hg19_bed4.bed" "$CHAIN" \
    "$OUT_DIR/tmp_idt_hg38_raw.bed" "$OUT_DIR/tmp_idt_hg38_unmapped.bed"

awk -F'\t' 'BEGIN{OFS="\t"} $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {print $1, $2, $3, $4}' \
    "$OUT_DIR/tmp_idt_hg38_raw.bed" | sort -k1,1V -k2,2n -k3,3n > "$OUT_DIR/idt_wes_hg38_genes.bed"

rm -f "$OUT_DIR"/tmp_panel_* "$OUT_DIR"/tmp_idt_*

echo "Panel hg38 annotated intervals: $(wc -l < "$OUT_DIR/panel_hg38_genes.bed")"
head -n 5 "$OUT_DIR/panel_hg38_genes.bed"
echo "WES IDT hg38 annotated intervals: $(wc -l < "$OUT_DIR/idt_wes_hg38_genes.bed")"
head -n 5 "$OUT_DIR/idt_wes_hg38_genes.bed"
