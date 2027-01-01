#!/bin/bash
set -euo pipefail

export PATH="/home/dyu/miniconda3/envs/cnvkit_env/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

OUT_DIR="/data/BALL_processed/NC_revision_1st"
REF_FA="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
ACCESS="/data/BALL_processed/BALL_wes/cnvkit_results_wes/access.hg38.bed"

PANEL_BAM_DIR="/data/BALL_processed/BALL_NBAP_complete/results_2rd/dedup_bam"
WES_BAM_DIR="/data/BALL_processed/BALL_wes/dedup_bam"

PANEL_CNV_DIR="$OUT_DIR/cnvkit_panel_clean"
WES_CNV_DIR="$OUT_DIR/cnvkit_wes_clean"
THREADS=200

rm -rf "$PANEL_CNV_DIR" "$WES_CNV_DIR"
mkdir -p "$PANEL_CNV_DIR" "$WES_CNV_DIR"

echo "[$(date '+%F %T')] Step 1: Annotating panel_hg38_genes.bed with official gene symbols (pure Python)..."
python - << 'PYEOF'
import pandas as pd

out_dir = "/data/BALL_processed/NC_revision_1st"
ref_xlsx = f"{out_dir}/Panel_and_WES_Target_Region_Reference.xlsx"
panel_genes = set(pd.read_excel(ref_xlsx, sheet_name="1_Panel_242_Gene_List", header=2)["Gene_Symbol"].dropna().astype(str).str.strip())

idt_df = pd.read_csv(f"{out_dir}/idt_wes_hg38_genes.bed", sep="\t", names=["chr", "start", "end", "gene"])
idt_sub = idt_df[idt_df["gene"].isin(panel_genes)].copy()

# Group IDT panel intervals by chromosome for fast interval overlap matching
idt_by_chr = {}
for chrom, grp in idt_sub.groupby("chr"):
    idt_by_chr[chrom] = list(zip(grp["start"].astype(int), grp["end"].astype(int), grp["gene"].astype(str)))

p_df = pd.read_csv(f"{out_dir}/panel_hg38.bed", sep="\t", names=["chr", "start", "end"])
annotated_genes = []
for r in p_df.itertuples(index=False):
    c, s, e = str(r.chr), int(r.start), int(r.end)
    hits = set()
    for is_, ie_, ig_ in idt_by_chr.get(c, []):
        if s < ie_ and e > is_:
            hits.add(ig_)
    annotated_genes.append(",".join(sorted(hits)) if hits else "Panel_Target")

p_df["gene"] = annotated_genes
p_df.to_csv(f"{out_dir}/panel_hg38_genes.bed", sep="\t", header=False, index=False)
print(f"Annotated panel_hg38_genes.bed: {len(p_df)} intervals, {sum(g != 'Panel_Target' for g in annotated_genes)} mapped to official gene symbols.")
PYEOF

if [ ! -f "$ACCESS" ]; then
    ACCESS="$WES_CNV_DIR/access.hg38.bed"
    cnvkit.py access "$REF_FA" -o "$ACCESS"
fi

echo "[$(date '+%F %T')] Step 2: Running Paired Panel CNVkit (n=87 Tumour vs n=87 Pooled Normal, threads=$THREADS)..."
cnvkit.py batch "$PANEL_BAM_DIR"/*TUMOUR*.bam \
    -n "$PANEL_BAM_DIR"/*NORMAL*.bam \
    -f "$REF_FA" \
    -t "$OUT_DIR/panel_hg38_genes.bed" \
    --access "$ACCESS" \
    --drop-low-coverage \
    --output-reference "$PANEL_CNV_DIR/Panel_Pooled_Normal_Ref.cnn" \
    -p "$THREADS" \
    -d "$PANEL_CNV_DIR"

echo "[$(date '+%F %T')] Step 3: Running Tumor-Only WES CNVkit (n=33 Tumour, idt_wes_hg38_genes.bed + Flat Ref, threads=$THREADS)..."
cnvkit.py batch "$WES_BAM_DIR"/*TUMOUR.dedup.reheader.rg.sorted.bam \
    -n \
    -f "$REF_FA" \
    -t "$OUT_DIR/idt_wes_hg38_genes.bed" \
    --access "$ACCESS" \
    --drop-low-coverage \
    --output-reference "$WES_CNV_DIR/WES_IDT_Flat_Ref.cnn" \
    -p "$THREADS" \
    -d "$WES_CNV_DIR"

echo "[$(date '+%F %T')] ALL DONE! Panel and WES Clean CNVkit Completed."
