#!/usr/bin/env python3
"""
Lightweight demonstration script for environment verification using de-identified
demo tables from the 1st revision paediatric B-ALL multi-omics study.
"""

import argparse
import os
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description="Run B-ALL 1st revision demo workflow.")
    parser.add_argument("--demo_dir", default="data/demo", help="Directory containing demo TSV files.")
    parser.add_argument("--output_dir", default="results/demo_output", help="Output directory.")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # Load de-identified demo tables
    cohort = pd.read_csv(os.path.join(args.demo_dir, "demo_paired_cohort.tsv"), sep="\t")
    variants = pd.read_csv(os.path.join(args.demo_dir, "demo_pyclone_variants.tsv"), sep="\t")

    # 1. Demo statistic: VAF vs calibrated CCF Spearman correlation
    rho_vc, p_vc = stats.spearmanr(variants["vaf"], variants["Cluster_Mean_CCF"])

    # 2. Demo statistic: Pro-B blast % vs Day 46 Dual MRD (Mann-Whitney U)
    mrd_sub = cohort.dropna(subset=["Dual_MRD_bin", "ProB_Blast_Pct"])
    g1 = mrd_sub.loc[mrd_sub["Dual_MRD_bin"] == 1.0, "ProB_Blast_Pct"]
    g0 = mrd_sub.loc[mrd_sub["Dual_MRD_bin"] == 0.0, "ProB_Blast_Pct"]
    if len(g1) >= 1 and len(g0) >= 1:
        _, p_mrd = stats.mannwhitneyu(g1, g0, alternative="two-sided")
    else:
        p_mrd = np.nan

    # Save summary table
    summary = pd.DataFrame([
        {"Check": "VAF_vs_CCF_Spearman", "N": len(variants), "Estimate": round(float(rho_vc), 4), "P_Value": float(p_vc)},
        {"Check": "ProB_Pct_vs_DualMRD_MWU", "N": len(mrd_sub), "Estimate": np.nan, "P_Value": float(p_mrd)},
    ])
    out_tsv = os.path.join(args.output_dir, "demo_stats_summary.tsv")
    summary.to_csv(out_tsv, sep="\t", index=False)

    # Generate 2-panel verification figure
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.8))
    axes[0].scatter(variants["vaf"], variants["Cluster_Mean_CCF"], color="#3C5488", s=34, alpha=0.85)
    axes[0].plot([0, 1], [0, 1], ls="--", color="#94A3B8", lw=1.0)
    axes[0].axhline(0.85, ls="--", color="#0F172A", lw=0.9)
    axes[0].set_xlabel("Raw VAF")
    axes[0].set_ylabel("Calibrated CCF")
    axes[0].set_title(f"Demo: VAF vs. CCF (rho={rho_vc:.2f}, P={p_vc:.2e})", fontsize=9.5, fontweight="bold")
    axes[0].spines["top"].set_visible(False)
    axes[0].spines["right"].set_visible(False)

    axes[1].boxplot([g0, g1], tick_labels=["Dual MRD-", "Dual MRD+"], widths=0.45, showfliers=False)
    axes[1].set_ylabel("Pro-B Blast (% of B)")
    axes[1].set_title(f"Demo: Pro-B vs. Dual MRD (n={len(mrd_sub)})", fontsize=9.5, fontweight="bold")
    axes[1].spines["top"].set_visible(False)
    axes[1].spines["right"].set_visible(False)

    plt.tight_layout()
    out_pdf = os.path.join(args.output_dir, "demo_verification_plots.pdf")
    fig.savefig(out_pdf, format="pdf", bbox_inches="tight")
    plt.close(fig)

    print(f"Demo complete.\n  Summary -> {out_tsv}\n  Figure  -> {out_pdf}")


if __name__ == "__main__":
    main()
