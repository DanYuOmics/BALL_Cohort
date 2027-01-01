#!/bin/bash
set -euo pipefail

export PATH="/home/dyu/miniconda3/envs/cnvkit_env/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

OUT_DIR="/data/BALL_processed/NC_revision_1st"
REF_FA="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
ACCESS="/data/BALL_processed/BALL_wes/cnvkit_results_wes/access.hg38.bed"
WES_BAM_DIR="/data/BALL_processed/BALL_wes/dedup_bam"
WES_CNV_DIR="$OUT_DIR/cnvkit_wes_clean"
THREADS=200

echo "[$(date '+%F %T')] Extracting empirical shared WES target BED (covered >=10x in >=50% of 33 samples)..."
python - << 'PYEOF'
import glob, os, numpy as np, pandas as pd

out_dir = "/data/BALL_processed/NC_revision_1st"
wes_cnv_dir = os.path.join(out_dir, "cnvkit_wes_clean")
cnn_files = sorted(glob.glob(os.path.join(wes_cnv_dir, "*TUMOUR*.targetcoverage.cnn")))

depths = []
ref_df = None
for f in cnn_files:
    df = pd.read_csv(f, sep="\t")
    if ref_df is None:
        ref_df = df[["chromosome", "start", "end", "gene"]].copy()
    depths.append(df["depth"].values)

depth_mat = np.column_stack(depths)
pct_covered = (depth_mat >= 10).mean(axis=1)
valid_mask = pct_covered >= 0.5

shared_bed = ref_df[valid_mask].copy()
bed_path = os.path.join(out_dir, "wes_shared_targets_hg38.bed")
shared_bed.to_csv(bed_path, sep="\t", header=False, index=False)
print(f"Saved {bed_path}: {len(shared_bed):,} empirical shared WES target intervals.")
PYEOF

cp -f "$OUT_DIR/wes_shared_targets_hg38.bed" /data/yudan_ref/genomics/BALL_BED_for_Panel_and_WES/

rm -rf "$WES_CNV_DIR"
mkdir -p "$WES_CNV_DIR"

echo "[$(date '+%F %T')] Re-running Tumor-Only WES CNVkit with empirical shared targets (threads=$THREADS)..."
cnvkit.py batch "$WES_BAM_DIR"/*TUMOUR.dedup.reheader.rg.sorted.bam \
    -n \
    -f "$REF_FA" \
    -t "$OUT_DIR/wes_shared_targets_hg38.bed" \
    --access "$ACCESS" \
    --drop-low-coverage \
    --output-reference "$WES_CNV_DIR/WES_Shared_Flat_Ref.cnn" \
    -p "$THREADS" \
    -d "$WES_CNV_DIR"

cp -f "$WES_CNV_DIR/WES_Shared_Flat_Ref.cnn" /data/yudan_ref/genomics/BALL_BED_for_Panel_and_WES/

echo "[$(date '+%F %T')] Evaluating cleaned WES_33 CNVkit metrics..."
python - << 'PYEOF'
import glob, os, numpy as np, pandas as pd

wes_dir = "/data/BALL_processed/NC_revision_1st/cnvkit_wes_clean"
cns_files = sorted([
    f for f in glob.glob(os.path.join(wes_dir, "*TUMOUR*.cns"))
    if not f.endswith(".call.cns") and not f.endswith(".bintest.cns")
])
seg_counts, med_shifts, probe_p50, dlrs_list = [], [], [], []
for f in cns_files:
    df = pd.read_csv(f, sep="\t")
    df = df[df["chromosome"].isin([f"chr{i}" for i in range(1, 23)])]
    seg_counts.append(len(df))
    med_shifts.append(np.median(df["log2"]))
    probe_p50.append(np.median(df["probes"]))
    cnr = pd.read_csv(f.replace(".cns", ".cnr"), sep="\t")
    cnr = cnr[(cnr["chromosome"].isin([f"chr{i}" for i in range(1, 23)])) & (cnr["gene"] != "Antitarget")]
    dlrs_list.append(np.median(np.abs(np.diff(cnr["log2"].values))) / 0.6745)

print(f"=== CLEANED WES_33 (n={len(cns_files)} .cns files) ===")
print(f"  Segments per sample:     median={np.median(seg_counts):.0f}, IQR=({np.percentile(seg_counts,25):.0f}-{np.percentile(seg_counts,75):.0f}), max={np.max(seg_counts)}")
print(f"  Raw log2 median:         median={np.median(med_shifts):.4f}, range=({np.min(med_shifts):.4f} to {np.max(med_shifts):.4f})")
print(f"  Probes per segment:      median={np.median(probe_p50):.1f}")
print(f"  On-target DLRS noise:    median={np.median(dlrs_list):.4f}, IQR=({np.percentile(dlrs_list,25):.4f}-{np.percentile(dlrs_list,75):.4f})")
PYEOF
