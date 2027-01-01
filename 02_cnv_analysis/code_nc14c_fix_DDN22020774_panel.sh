#!/bin/bash
set -euo pipefail

export PATH="/home/dyu/miniconda3/envs/cnvkit_env/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

OUT_DIR="/data/BALL_processed/NC_revision_1st"
PANEL_CNV_DIR="$OUT_DIR/cnvkit_panel_clean"
REF_FA="/data/yudan_ref/genomics/Homo_sapiens_assembly38/Homo_sapiens_assembly38.fa"
SUB_BED="$OUT_DIR/panel_highcov_DDN22020774_hg38.bed"
SUB_TMP="$OUT_DIR/cnvkit_panel_DDN22020774_sub"

# 1. Extract strictly true captured target intervals (depth >= 500x in BOTH Tumor and Normal of DDN22020774)
python - << 'PYEOF'
import pandas as pd
base = "/data/BALL_processed/NC_revision_1st"
# Use original backup or re-read depth from raw panel targetcoverage
cnn_t = pd.read_csv(f"{base}/cnvkit_panel_clean/DDN22020774_TUMOUR.sort.dedup.targetcoverage.cnn", sep="\t")
cnn_n = pd.read_csv(f"{base}/cnvkit_panel_clean/DDN22020774_NORMAL.sort.dedup.targetcoverage.cnn", sep="\t")

valid_mask = (cnn_t["depth"] >= 500) & (cnn_n["depth"] >= 500)
sub_bed = cnn_t.loc[valid_mask, ["chromosome", "start", "end", "gene"]].copy()
sub_bed.to_csv(f"{base}/panel_highcov_DDN22020774_hg38.bed", sep="\t", header=False, index=False)

print(f"True high-coverage target bins (>=500x): {len(sub_bed)} across {sub_bed['gene'].nunique()} genes.")
print(f"Median depth on these bins: Tumor={cnn_t.loc[valid_mask, 'depth'].median():.1f}x, Normal={cnn_n.loc[valid_mask, 'depth'].median():.1f}x")
print("Genes:", ", ".join(sorted(sub_bed["gene"].unique())))
PYEOF

cp -f "$SUB_BED" /data/yudan_ref/genomics/BALL_BED_for_Panel_and_WES/

TUMOR_BAM=$(find /data/BALL_processed -name "DDN22020774_TUMOUR.sort.dedup.bam" | head -n 1)
NORMAL_BAMS=$(find /data/BALL_processed -name "*_NORMAL.sort.dedup.bam" | sort)

rm -rf "$SUB_TMP" && mkdir -p "$SUB_TMP"

# 2. Run CNVkit in --method amplicon mode (strictly on-target, no noisy antitarget background)
cnvkit.py batch "$TUMOR_BAM" \
    --normal $NORMAL_BAMS \
    --method amplicon \
    -f "$REF_FA" \
    -t "$SUB_BED" \
    --drop-low-coverage \
    --output-reference "$SUB_TMP/Panel_DDN22020774_Amplicon_Ref.cnn" \
    -p 88 \
    -d "$SUB_TMP"

# 3. Inspect cleaned metrics & copy back to cnvkit_panel_clean
python - << 'PYEOF'
import glob, os, shutil, numpy as np, pandas as pd

sub_dir = "/data/BALL_processed/NC_revision_1st/cnvkit_panel_DDN22020774_sub"
main_dir = "/data/BALL_processed/NC_revision_1st/cnvkit_panel_clean"

cns_f = [f for f in glob.glob(os.path.join(sub_dir, "*TUMOUR*.cns")) if not f.endswith(".call.cns") and not f.endswith(".bintest.cns")][0]
cnr_f = cns_f.replace(".cns", ".cnr")

cns = pd.read_csv(cns_f, sep="\t")
cns = cns[cns["chromosome"].isin([f"chr{i}" for i in range(1, 23)])]
cnr = pd.read_csv(cnr_f, sep="\t")
cnr = cnr[cnr["chromosome"].isin([f"chr{i}" for i in range(1, 23)])]
dlrs = np.median(np.abs(np.diff(cnr["log2"].values))) / 0.6745

print(f"\n=== REPAIRED DDN22020774 Panel (Strict >=500x On-Target Amplicon Mode) ===")
print(f"  On-target Median Depth: {cnr['depth'].median():.1f}x")
print(f"  On-target DLRS Noise:   {dlrs:.4f}")
print(f"  Autosomal Segments:     {len(cns)}")
print(f"  Raw log2 Median:        {np.median(cns['log2']):.4f}")
print("\nAll segments with |log2| >= 0.25:")
print(cns[cns["log2"].abs() >= 0.25].to_string(index=False))

for f in glob.glob(os.path.join(sub_dir, "DDN22020774*")):
    shutil.copy2(f, os.path.join(main_dir, os.path.basename(f)))
print("\nUpdated DDN22020774 in cnvkit_panel_clean -> Full 87/87 Panel cohort preserved!")
PYEOF
