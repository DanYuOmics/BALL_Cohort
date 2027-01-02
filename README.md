# Paediatric B-ALL Multi-Omics Analysis (1st Revision Code Release)

This repository contains the computational pipelines, statistical analysis scripts, figure-generation code, and a lightweight de-identified demonstration dataset for the first revision of our paediatric B-cell acute lymphoblastic leukaemia (B-ALL) multi-omics study (105 patients: paired ultra-deep targeted panel sequencing, *n* = 87; tumour-only WES, *n* = 33; scRNA-seq, *n* = 52; bulk V(D)J repertoire sequencing, *n* = 39).

The initial submission codebase and demo data are preserved in [`archive_initial_submission/`](archive_initial_submission/) for traceability.

## 1. System Requirements

### Operating Systems & Hardware
* **Downstream statistical analyses & figure generation (`01_variant_calling/filtering` through `06_cross_modal_and_clinical`)**: Tested on Linux (Ubuntu 20.04/22.04 LTS) and compatible with macOS / WSL2. No non-standard hardware required; a standard desktop or workstation with 4–8 CPU cores, 16 GB RAM (32 GB recommended for loading large Seurat `.rds` objects), and ~2 GB free disk space is sufficient.
* **Upstream sequencing processing (FASTQ to BAM/VCF/count matrices)**: Designed for a Linux HPC cluster (recommended >=16 CPU cores and >=64 GB RAM per node).

### Software Dependencies & Tested Versions
* **Python v3.12.2**: `numpy` (v2.3.3), `pandas` (v2.3.3), `scipy` (v1.18.1), `lifelines` (v0.30.3), `openpyxl` (v3.1.5), `matplotlib` (v3.11.2)
* **R v4.3.3** (2024-02-29): `Seurat` (v5.5.0), `dplyr` (v1.2.1), `SingleR`, `celldex`, `monocle3`
* **Upstream bioinformatics tools**: `BWA-MEM`, `SAMtools`, `GATK` (`Mutect2`, `FilterMutectCalls`, `MarkDuplicates`), `ANNOVAR` (`hg38`), `CNVkit`, `PyClone-VI`, `MiXCR`

## 2. Installation Guide

Setting up the downstream Python/R environment via Conda typically takes **10–15 minutes** on a standard desktop computer.

```bash
git clone https://github.com/DanYuOmics/BALL_Cohort.git
cd BALL_Cohort

conda create -n ball_nc_rev1 python=3.12.2 r-base=4.3.3 -y
conda activate ball_nc_rev1

pip install numpy==2.3.3 pandas==2.3.3 scipy==1.18.1 lifelines==0.30.3 openpyxl==3.1.5 matplotlib==3.11.2

R -e 'install.packages(c("dplyr", "Seurat", "BiocManager"), repos="https://cloud.r-project.org")'
R -e 'BiocManager::install(c("SingleR", "celldex"))'
```

## 3. Demo

A lightweight, de-identified demo dataset derived from the finalized 1st revision summary tables is provided in `data/demo/` (`demo_paired_cohort.tsv`, *n* = 20 anonymized patients; `demo_pyclone_variants.tsv`, *n* = 30 anonymized variants).

```bash
python3 data/demo/run_demo.py --demo_dir data/demo --output_dir results/demo_output
```

* **Expected output:** `results/demo_output/demo_stats_summary.tsv` (Spearman correlation of VAF vs. calibrated CCF; Mann–Whitney *U* test of Pro-B blast % vs. Day 46 Dual MRD) and `results/demo_output/demo_verification_plots.pdf` (two-panel summary figure).
* **Expected runtime:** **< 10 seconds** on a standard desktop computer (16 GB RAM).

## 4. Complete Script Inventory (83 Scripts)

All 83 finalized scripts (50 Python, 19 Bash, 14 R) are organized into six sequential directories.

### `01_variant_calling/` (15 scripts)

| Script | Description |
| :--- | :--- |
| `panel_upstream/01_bwa_samtools.sh` | Align targeted panel-seq FASTQ reads to hg38 with BWA-MEM and sort/index BAMs with SAMtools. |
| `panel_upstream/03_bwa_check.sh` | Check alignment completion and basic mapping QC across panel-seq samples. |
| `panel_upstream/04_markduplicates.sh` | Mark PCR duplicates on panel-seq BAM files using GATK/Picard MarkDuplicates. |
| `panel_upstream/05_mutect2_parallel.sh` | Run paired tumour–normal GATK Mutect2 somatic variant calling in parallel for panel-seq. |
| `panel_upstream/07_filter_mutect2_parallel.sh` | Apply GATK FilterMutectCalls in parallel to panel-seq raw VCFs. |
| `panel_upstream/08_annovar.sh` | Annotate filtered panel-seq somatic VCFs against hg38 databases using ANNOVAR. |
| `wes_upstream/ball_02_wes_bwa_markdup_para.sh` | Align tumour-only WES FASTQ reads to hg38 and mark duplicates in parallel. |
| `wes_upstream/ball_04_wes_mutect2.sh` | Run tumour-only GATK Mutect2 somatic variant calling for WES samples. |
| `filtering/audit_wes_pass_inflation.py` | Audit tumour-only WES PASS call inflation and identify artifactual variant sources. |
| `filtering/code_nc01_intersect.py` | Intersect somatic variant calls between paired panel-seq and WES datasets. |
| `filtering/code_nc05_panel_filter_vaf0015_and_rebuttal.py` | Apply somatic filtering (including VAF >= 0.015 threshold) and reviewer rebuttal checks for panel-seq. |
| `filtering/code_nc06_panel_contamination_check.sh` | Estimate cross-sample contamination for paired panel-seq BAMs. |
| `filtering/code_nc07_panel_orientation_and_refilter.sh` | Model read-orientation artifacts (F1R2) and re-filter panel-seq somatic calls. |
| `filtering/code_nc10_wes_stringent_qc_and_concordance.py` | Apply stringent tumour-only WES QC filters and assess panel–WES concordance. |
| `filtering/code_nc11_export_final_excel.py` | Export finalized somatic SNV/indel callsets to formatted Excel workbooks. |

### `02_cnv_analysis/` (7 scripts)

| Script | Description |
| :--- | :--- |
| `code_nc13_prepare_hg38_beds.sh` | Prepare hg38 target and antitarget BED files for CNVkit profiling. |
| `code_nc14_run_clean_panel_and_wes_cnvkit.sh` | Run clean CNVkit copy-number calling pipelines on panel-seq and WES cohorts. |
| `code_nc14b_rerun_clean_wes_cnvkit.sh` | Re-run CNVkit on cleaned WES sample sets after QC curation. |
| `code_nc14c_fix_DDN22020774_panel.sh` | Reprocess outlier panel-seq sample `DDN22020774` using amplicon-mode CNVkit settings. |
| `code_nc15_cnv_post_qc_and_concordance.py` | Perform post-CNVkit QC filtering and evaluate panel–WES copy-number concordance. |
| `code_nc19_export_cnv_supplementary_workbook.py` | Export gene-level CNV calls and QC summaries to supplementary Excel workbooks. |
| `code_nc97_clean_cnv_to_cytoband.py` | Map cleaned CNV segments and gene-level calls into cytoband-level features. |

### `03_clonal_architecture/` (7 scripts)

| Script | Description |
| :--- | :--- |
| `code_nc17_panel_tumor_purity.py` | Estimate joint SNV–CNV tumour purity for paired panel-seq samples. |
| `code_nc18_prepare_pyclone_inputs.py` | Format SNV read counts, tumour purity, and conservative allelic copy numbers for PyClone-VI. |
| `code_nc20_run_pyclone_and_export_workbook.py` | Run PyClone-VI deconvolution (`beta-binomial`, 20 restarts, seed 42) and export clonal cluster tables. |
| `code_nc25_upgrade_pyclone_workbook.py` | Upgrade PyClone-VI output workbook with additional summary metrics and QC annotations. |
| `code_nc30_clonal_architecture_scan.py` | Classify patient-level clonal configurations and scan associations with clinical features. |
| `code_nc31_add_sheet11_cluster_architecture.py` | Add cluster-level architecture metrics to the finalized PyClone-VI Excel workbook. |
| `code_nc32_add_vaf_ccf_and_sensitivity_sheets.py` | Append raw VAF vs. calibrated CCF comparisons and sensitivity check sheets. |

### `04_vaf_sensitivity/` (6 scripts)

| Script | Description |
| :--- | :--- |
| `code_nc131_low_vaf_ablation_pilot.py` | Run pilot low-VAF (`<0.05`) mutation ablation analysis to test subclonal mutation count stability. |
| `code_nc132_low_vaf_random_ablation_control.py` | Run 200-permutation patient-matched random-ablation controls against low-VAF removal. |
| `code_nc137_low_vaf_cluster_breakdown_and_perm.py` | Break down low-VAF mutations by clonal cluster and execute permutation testing. |
| `code_nc183_fig3_final_complete.py` | Generate finalized **Fig. 3** (clonal architecture, VAF/CCF calibration, and sensitivity analyses). |
| `code_nc184_nopho_vaf025_sensitivity.py` | Evaluate `VAF < 0.25` sensitivity in the external NOPHO ALL 2008 cohort. |
| `code_nc185_figs3_complete.py` | Generate finalized **Supplementary Fig. 2** (supplementary clonal architecture and ablation controls). |

### `05_scrna_and_vdj/` (30 scripts)

| Script | Description |
| :--- | :--- |
| `code_nc33_scrna_comprehensive_qc.R` | Compute comprehensive per-cell and per-sample scRNA-seq QC metrics. |
| `code_nc34_scrna_qc_filtering_and_export.R` | Apply scRNA-seq QC and doublet filtering and export cleaned Seurat objects. |
| `code_nc34b_build_scrna_qc_excel.py` | Compile scRNA-seq QC metrics into a formatted Excel summary workbook. |
| `code_nc35_cluster_singler_and_markers.R` | Perform initial clustering, SingleR reference annotation, and marker-gene discovery. |
| `code_nc36_visual_curation_plots.R` | Generate diagnostic UMAP and marker plots for manual cell-type curation. |
| `code_nc37_lock_9sheet_workbook_and_b_subset.R` | Lock global scRNA-seq annotation statistics and subset B-lineage cells. |
| `code_nc37b_build_9sheet_scrna_excel.py` | Build the 9-sheet scRNA-seq annotation and composition Excel workbook. |
| `code_nc38_extract_and_batch_audit_B_T_NK.R` | Extract B/T/NK compartments and audit batch effects across patients. |
| `code_nc39_reharmony_B_T_NK.R` | Re-integrate B/T/NK single-cell compartments using Harmony batch correction. |
| `code_nc40_generate_BTN_subcluster_plots.R` | Generate visualization plots for re-integrated B/T/NK subclusters. |
| `code_nc40b_fix_marker_tables.R` | Recompute and clean marker gene tables for B/T/NK subclusters. |
| `code_nc41_annotate_BTN_and_build_workbook_part1.R` | Annotate curated B/T/NK subclusters and export part 1 summary statistics. |
| `code_nc41b_write_lineage_excel.py` | Write curated lineage annotation summaries into a formatted Excel workbook. |
| `code_nc41c_fix_c25_c26.R` | Refine annotations for subclusters c25 and c26 after marker verification. |
| `code_nc42_BTN_maturation_and_monocle3.R` | Infer B-cell maturation pseudotime trajectories using Monocle3. |
| `code_nc44_lock_final_B_trajectory_and_excel.R` | Lock finalized B-cell trajectory coordinates and export summary tables. |
| `code_nc53b_finalize_vdj_39patients_filtered.py` | Finalize filtered bulk V(D)J repertoire metrics across *n* = 39 patients. |
| `code_nc105a_extract_stage_baalc.R` | Extract stage-specific `BAALC` expression and cell-proportion matrices from Seurat objects. |
| `code_nc105b_baalc_prob_c0_robustness.py` | Test robustness of `BAALC` and Pro-B blast signals including/excluding cluster C0. |
| `code_nc133_fig5_phase0_phase1.py` | Compute Phase 0/1 cross-modal association statistics linking scRNA and genomic features. |
| `code_nc134_fix_baalc_and_phase2.py` | Update `BAALC` aggregation definitions and execute Phase 2 cross-modal analyses. |
| `code_nc135_stage_transcriptional_programs.py` | Quantify developmental-stage transcriptional programmes across B-cell states. |
| `code_nc173_within_state_baalc_audit.py` | Audit within-state `BAALC` expression shifts versus compositional confounding. |
| `code_nc187_fig4_noC0_noBlina.py` | Generate finalized **Fig. 4** (B-cell maturation states, `BAALC`, and V(D)J; excluding C0 and blinatumomab sensitivity checks). |
| `code_nc208_figs4_noC0.py` | Generate finalized **Supplementary Fig. 3** (supplementary scRNA-seq and repertoire figures excluding C0). |
| `vdj_upstream/02run_mixcr_parallel.sh` | Run MiXCR bulk V(D)J repertoire alignment and clonotype assembly in parallel. |
| `vdj_upstream/03alignment_summary.sh` | Summarize MiXCR alignment and clonotype yield across bulk V(D)J libraries. |
| `vdj_upstream/04low_alignment_ddn_sample.sh` | Inspect and diagnose low-alignment V(D)J samples. |
| `vdj_upstream/05extract_failures.sh` | Extract failed MiXCR alignment logs for troubleshooting. |
| `vdj_upstream/06detect_chain_type.sh` | Detect dominant immunoglobulin/TCR chain types from V(D)J alignment outputs. |

### `06_cross_modal_and_clinical/` (18 scripts)

| Script | Description |
| :--- | :--- |
| `code_nc60_organize_external_cohorts.py` | Organize and harmonize metadata from external public paediatric B-ALL cohorts. |
| `code_nc61_validate_external_cohorts.py` | Validate variant frequencies and cohort definitions across external datasets. |
| `code_nc62_download_and_validate_scrna.py` | Download and validate external scRNA-seq reference dataset (GSE130116). |
| `code_nc63_lock_snv_cnv_si_excels.py` | Lock SNV/CNV supplementary Excel tables (incorporates published Feng et al. 2022 FISH reference values and Liu et al. 2016 supplementary text parsing). |
| `code_nc65_lock_validation_and_story_layers.py` | Generate archival validation summary workbooks from an earlier revision pass (not used for finalized Fig. 4–6 outputs). |
| `code_nc112_audit_mrd_denominator.py` | Audit and verify consistency across Day 46 Dual MRD and panel-seq clinical denominators. |
| `code_nc142_target_panel242_restricted_efs.py` | Evaluate EFS associations restricted to the 242-gene panel in TARGET Phase II. |
| `code_nc143_nopho_clinical_and_p242.py` | Harmonize NOPHO ALL 2008 clinical endpoints and 242-gene panel-restricted features. |
| `code_nc149_build_external_master_and_panel242.py` | Build harmonized external master table and panel-242 feature matrix. |
| `code_nc150_audit_nopho_target_definitions.py` | Audit variant and endpoint definition alignment between NOPHO and TARGET cohorts. |
| `code_nc151_rebuild_external_master_from_raw.py` | Rebuild the external cohort master table directly from raw published tables. |
| `code_nc178_fig2_cytoband_final.py` | Generate finalized **Fig. 2** (SNV/indel and cytoband CNV landscape; imports formatting helpers from internal helper `code_nc122_figure2_final_complete.py`). |
| `code_nc197_fig5_locked_abcd_v3.py` | Generate finalized **Fig. 5** (cross-modal integration of genomic and transcriptional states). |
| `code_nc198_export_fig5_complete_excel_v2.py` | Export source data and statistical tables corresponding to finalized **Fig. 5**. |
| `code_nc199_figs5_complete.py` | Generate finalized **Supplementary Fig. 4** (supplementary cross-modal association panels). |
| `code_nc202_mrdneg_landmark_audit.py` | Perform landmark survival audit within the Day 46 MRD-negative subgroup. |
| `code_nc206_fig6_final_v3.py` | Generate finalized **Fig. 6** (clinical swimmer plot, MRD stratification, and outcome models; reads `clinical data perfect 20261229_with_tx_timeline.xlsx` for treatment start-date columns). |
| `code_nc207_figs6_only.py` | Generate finalized **Supplementary Fig. 5** (supplementary clinical outcome and sensitivity plots). |

## 5. Data Availability

Raw sequencing data (targeted panel-seq, WES, scRNA-seq, and bulk V(D)J repertoire sequencing) are available under controlled access through the Genome Sequence Archive for Human (GSA-Human, CNCB-NGDC) under BioProject **PRJCA074595** (`subPRO108106`, `subHRA033221`). External datasets used for benchmarking are publicly available: NOPHO ALL 2008 (`PMC12380598`), St. Jude–COG Pan-ALL (Brady et al., *Nat. Genet.* 2022, DOI: `10.1038/s41588-022-01159-z`), TARGET Phase II (`all_phase2_target_2018_pub`, cBioPortal), Liu et al. (*EBioMedicine* 2016), and GSE130116 (*Cancer Cell* 2020).

## 6. Reproducibility Notes

* Fixed random seeds are applied to stochastic steps (`42` for Monte Carlo Fisher–Freeman–Halton tests, UMAP subsampling, and general jitter; `52` for Fig. 4 jitter; `12`/`24` for Fig. 5b–c jitter; `7` for Supplementary Fig. 4c jitter; `101`/`102` for Fig. 6b stratified bootstraps).
* `code_nc206_fig6_final_v3.py` reads `clinical data perfect 20261229_with_tx_timeline.xlsx`, which supplements the core clinical metadata table (`clinical data perfect 202061119.xlsx`) with blinatumomab and HSCT start-date columns; all core MRD and panel-seq denominators match as verified by `code_nc112_audit_mrd_denominator.py`.

## License

This project is licensed under the MIT License (OSI-approved). See [`LICENSE`](LICENSE) for details.
