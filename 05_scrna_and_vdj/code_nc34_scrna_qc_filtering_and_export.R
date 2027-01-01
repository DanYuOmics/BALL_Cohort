#!/usr/bin/env Rscript
# Step 20A (code_nc34): Execute scRNA-seq QC Filtering & Export 5 Objective QC Audit Tables
# - Performs zero subjective cell-type annotation
# - Excludes non-B-ALL HLH sample (DDN24026856), strict cross-lineage/MAD doublets, and 2-cell singleton clusters (34, 35)
# - Retains both RNA and integrated assays in clean 52-patient Seurat object
# - Exports 5 objective QC audit TSVs (Sheet 0, 1, 2, 5, 8) with exact step/cumulative loss rates & affected clusters

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(readxl)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
rds_path <- file.path(base_dir, "integrated_data.rds")
clin_path <- file.path(base_dir, "clinical data perfect 202061119.xlsx")
audit_dir <- file.path(base_dir, "scRNA_QC_Audit")
dir.create(audit_dir, showWarnings = FALSE, recursive = TRUE)

clean_rds_out <- file.path(base_dir, "BALL_scRNA_clean_global_52patients.rds")
clean_meta_out <- file.path(audit_dir, "BALL_scRNA_clean_global_52patients_metadata.tsv")

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

get_cc_genes_safe <- function() {
  cc <- tryCatch(Seurat::cc.genes.updated.2019, error = function(e) NULL)
  if (is.null(cc)) cc <- tryCatch(SeuratObject::cc.genes.updated.2019, error = function(e) NULL)
  if (is.null(cc)) {
    env <- new.env()
    tryCatch(data("cc.genes.updated.2019", package = "Seurat", envir = env), error = function(e) NULL)
    if (exists("cc.genes.updated.2019", envir = env)) cc <- env$cc.genes.updated.2019
  }
  if (is.null(cc)) {
    env <- new.env()
    tryCatch(data("cc.genes.updated.2019", package = "SeuratObject", envir = env), error = function(e) NULL)
    if (exists("cc.genes.updated.2019", envir = env)) cc <- env$cc.genes.updated.2019
  }
  stopifnot(!is.null(cc))
  return(cc)
}

calc_norm_entropy <- function(vec) {
  counts <- table(vec)
  if (length(counts) <= 1) return(0.0)
  p <- as.numeric(counts) / sum(counts)
  h <- -sum(p * log2(p))
  return(round(h / log2(length(counts)), 4))
}

sort_cluster_labels <- function(x) {
  chr <- as.character(x)
  num <- suppressWarnings(as.numeric(chr))
  order(is.na(num), num, chr)
}

log_msg("Loading raw integrated_data.rds...")
obj <- readRDS(rds_path)
DefaultAssay(obj) <- "RNA"

if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj[["RNA"]])) > 2) {
  log_msg("Joining Seurat v5 RNA layers...")
  obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
}

# 1. Ribosomal percentage & CellCycleScoring on RNA assay
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")

log_msg("Computing CellCycleScoring on RNA assay...")
cc_list <- get_cc_genes_safe()
s.genes <- intersect(cc_list$s.genes, rownames(obj))
g2m.genes <- intersect(cc_list$g2m.genes, rownames(obj))
obj <- CellCycleScoring(obj, s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)

# 2. Strict doublet detection (excluding ambient S100A8/A9 & HBB background noise)
log_msg("Computing strict cross-lineage co-expression (>1.5) and per-sample MAD (>3.5) doublets...")
mat <- LayerData(obj, assay = "RNA", layer = "data")

check_hi <- function(genes, thresh = 1.5) {
  g <- intersect(genes, rownames(mat))
  res <- rep(FALSE, ncol(mat))
  for (gene in g) {
    res <- res | (as.numeric(mat[gene, ]) > thresh)
  }
  return(res)
}

b_hi   <- check_hi(c("CD79A", "MS4A1"), 1.5)
t_hi   <- check_hi(c("CD3D", "TRBC1"), 1.5)
mye_hi <- check_hi(c("LYZ", "CD14", "FCGR3A"), 1.5)

strict_coexpr <- (b_hi & t_hi) | (b_hi & mye_hi) | (t_hi & mye_hi)

nc <- as.numeric(obj[["nCount_RNA", drop = TRUE]])
nf <- as.numeric(obj[["nFeature_RNA", drop = TRUE]])
pmt <- as.numeric(obj[["percent.mt", drop = TRUE]])
pribo <- as.numeric(obj[["percent.ribo", drop = TRUE]])
sid <- as.character(obj[["orig.ident", drop = TRUE]])
phase_vec <- as.character(obj[["Phase", drop = TRUE]])

cluster_col <- if ("seurat_clusters" %in% colnames(obj@meta.data)) {
  "seurat_clusters"
} else {
  grep("snn_res", colnames(obj@meta.data), value = TRUE)[1]
}
cid <- as.character(obj[[cluster_col, drop = TRUE]])

nc_thresh <- tapply(nc, sid, function(x) median(x, na.rm = TRUE) + 3.5 * mad(x, na.rm = TRUE))
nf_thresh <- tapply(nf, sid, function(x) median(x, na.rm = TRUE) + 3.5 * mad(x, na.rm = TRUE))
mad_outlier <- (nc > nc_thresh[sid]) & (nf > nf_thresh[sid])
strict_dbl <- strict_coexpr | mad_outlier

obj$Strict_CrossLineage_Coexpr <- strict_coexpr
obj$Sample_MAD_Outlier <- mad_outlier
obj$Strict_Doublet_Flag <- strict_dbl

is_hlh_sample <- sid == "DDN24026856"
is_singleton_cluster <- cid %in% c("34", "35")
keep_mask <- (!is_hlh_sample) & (!strict_dbl) & (!is_singleton_cluster)
obj$QC_Keep_Final <- keep_mask

df_all <- data.frame(
  Cell_Barcode = colnames(obj),
  Sample_ID = sid,
  Cluster = cid,
  nCount_RNA = nc,
  nFeature_RNA = nf,
  percent.mt = pmt,
  percent.ribo = pribo,
  Phase = phase_vec,
  Strict_CrossLineage_Coexpr = strict_coexpr,
  Sample_MAD_Outlier = mad_outlier,
  Strict_Doublet_Flag = strict_dbl,
  Is_HLH = is_hlh_sample,
  Is_Singleton_Cluster = is_singleton_cluster,
  QC_Keep_Final = keep_mask,
  stringsAsFactors = FALSE
)

# 3. Export Sheet 0: 0_scRNA_Filtering_Funnel
n_step0 <- nrow(df_all)
n_step1 <- sum(!is_hlh_sample)
n_step2 <- sum((!is_hlh_sample) & (!strict_dbl))
n_step3 <- sum(keep_mask)

rem_1 <- n_step0 - n_step1
rem_2 <- n_step1 - n_step2
rem_3 <- n_step2 - n_step3

aff_clust_1 <- n_distinct(df_all$Cluster[is_hlh_sample])
aff_clust_2 <- n_distinct(df_all$Cluster[(!is_hlh_sample) & strict_dbl])
aff_clust_3 <- n_distinct(df_all$Cluster[(!is_hlh_sample) & (!strict_dbl) & is_singleton_cluster])

sheet0 <- data.frame(
  Step_Order = c("Step 0", "Step 1", "Step 2", "Step 3"),
  Filtering_Stage = c(
    "Initial Integrated Seurat Object (200 < nFeature_RNA < 7500, percent.mt < 15%)",
    "Cohort Eligibility Filtering: Exclude Non-B-ALL HLH Sample (DDN24026856)",
    "Doublet Filtering: Remove Strict Cross-Lineage Co-expression (>1.5) & Sample MAD (>3.5) Outliers",
    "Microcluster Filtering: Remove 2-Cell Singleton Clusters (Cluster 34 & Cluster 35)"
  ),
  Samples_Remaining = c(53, 52, 52, 52),
  Clusters_Remaining = c(36, 36, 36, 34),
  Clusters_With_Cells_Removed = c(0, aff_clust_1, aff_clust_2, aff_clust_3),
  Cells_Before_Step = c(n_step0, n_step0, n_step1, n_step2),
  Cells_Removed = c(0, rem_1, rem_2, rem_3),
  Cells_Remaining = c(n_step0, n_step1, n_step2, n_step3),
  Percent_Removed_At_Step = round(100 * c(0, rem_1 / n_step0, rem_2 / n_step1, rem_3 / n_step2), 3),
  Percent_Removed_Cumulative = round(100 * c(0, rem_1, rem_1 + rem_2, rem_1 + rem_2 + rem_3) / n_step0, 3),
  Cumulative_Retention_Pct = round(100 * c(n_step0, n_step1, n_step2, n_step3) / n_step0, 2),
  Rationale_and_Criterion = c(
    "Baseline cell-level quality filtering applied prior to RPCA + Harmony integration across 53 bone marrow samples.",
    "Cohort definition exclusion: DDN24026856 is a non-leukemia hemophagocytic lymphohistiocytosis (HLH) specimen.",
    "Removes true heterotypic doublets (CD79A/MS4A1 + CD3D/TRBC1 or LYZ/CD14/FCGR3A >1.5, excluding ambient S100A8/HBB) and extreme UMI+feature outliers.",
    "Removes isolated 2-cell artifact microclusters lacking multi-patient representation."
  ),
  stringsAsFactors = FALSE
)
write.table(sheet0, file.path(audit_dir, "Sheet0_scRNA_Filtering_Funnel.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 4. Export Sheet 1: 1_scRNA_Cohort_and_QC
clin <- read_excel(clin_path, sheet = "Clinical_metadata") %>%
  select(Patient_ID, `WHO-HAEM5/ICC`, Subtype_Evidence, Research_CNV_Gain_Profile, Relapse_Status, EFS_Month)

sheet1 <- df_all %>%
  group_by(Sample_ID) %>%
  summarise(
    Cohort_Eligibility = ifelse(first(Sample_ID) == "DDN24026856", "Excluded_NonBALL_HLH", "Included_BALL_52"),
    Raw_Cells = n(),
    Strict_Doublet_Removed = sum(Strict_Doublet_Flag & !Is_HLH),
    Singleton_Cluster_Removed = sum(!Strict_Doublet_Flag & !Is_HLH & Is_Singleton_Cluster),
    Final_Clean_Cells = sum(QC_Keep_Final),
    Retention_Rate_Pct = round(100 * sum(QC_Keep_Final) / n(), 2),
    Clean_Cohort_Share_Pct = 0.0,
    Median_nCount_Clean = ifelse(sum(QC_Keep_Final) > 0, round(median(nCount_RNA[QC_Keep_Final]), 0), round(median(nCount_RNA), 0)),
    IQR_nCount_Clean = ifelse(
      sum(QC_Keep_Final) > 0,
      sprintf("%.0f-%.0f", quantile(nCount_RNA[QC_Keep_Final], 0.25), quantile(nCount_RNA[QC_Keep_Final], 0.75)),
      sprintf("%.0f-%.0f", quantile(nCount_RNA, 0.25), quantile(nCount_RNA, 0.75))
    ),
    Median_nFeature_Clean = ifelse(sum(QC_Keep_Final) > 0, round(median(nFeature_RNA[QC_Keep_Final]), 0), round(median(nFeature_RNA), 0)),
    IQR_nFeature_Clean = ifelse(
      sum(QC_Keep_Final) > 0,
      sprintf("%.0f-%.0f", quantile(nFeature_RNA[QC_Keep_Final], 0.25), quantile(nFeature_RNA[QC_Keep_Final], 0.75)),
      sprintf("%.0f-%.0f", quantile(nFeature_RNA, 0.25), quantile(nFeature_RNA, 0.75))
    ),
    Median_MT_Pct_Clean = ifelse(sum(QC_Keep_Final) > 0, round(median(percent.mt[QC_Keep_Final]), 2), round(median(percent.mt), 2)),
    P95_MT_Pct_Clean = ifelse(sum(QC_Keep_Final) > 0, round(quantile(percent.mt[QC_Keep_Final], 0.95), 2), round(quantile(percent.mt, 0.95), 2)),
    Median_Ribo_Pct_Clean = ifelse(sum(QC_Keep_Final) > 0, round(median(percent.ribo[QC_Keep_Final]), 2), round(median(percent.ribo), 2)),
    .groups = "drop"
  ) %>%
  left_join(clin, by = c("Sample_ID" = "Patient_ID")) %>%
  mutate(
    Clean_Cohort_Share_Pct = round(100 * Final_Clean_Cells / sum(Final_Clean_Cells), 2),
    `WHO-HAEM5/ICC` = ifelse(Sample_ID == "DDN24026856", "Non-BALL (HLH Excluded)", `WHO-HAEM5/ICC`),
    Subtype_Evidence = ifelse(Sample_ID == "DDN24026856", "Excluded prior to downstream B-ALL analysis", Subtype_Evidence),
    Research_CNV_Gain_Profile = ifelse(Sample_ID == "DDN24026856", "Excluded (Non-BALL)", Research_CNV_Gain_Profile),
    Relapse_Status = ifelse(Sample_ID == "DDN24026856", "Excluded", Relapse_Status)
  ) %>%
  arrange(desc(Cohort_Eligibility == "Included_BALL_52"), desc(Final_Clean_Cells))

write.table(sheet1, file.path(audit_dir, "Sheet1_scRNA_Cohort_and_QC.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 5. Export Sheet 2: 2_scRNA_Global_Integration_QC
sheet2 <- df_all %>%
  group_by(Cluster) %>%
  summarise(
    Raw_Cells = n(),
    Raw_Cohort_Share_Pct = round(100 * n() / nrow(df_all), 2),
    Clean_Cells_52BALL = sum(QC_Keep_Final),
    N_Patients_Present_Raw = n_distinct(Sample_ID),
    N_Patients_Present_Clean52 = n_distinct(Sample_ID[QC_Keep_Final]),
    N_Patients_ge50_Clean52 = sum(table(Sample_ID[QC_Keep_Final]) >= 50),
    Norm_Patient_Entropy_Raw = calc_norm_entropy(Sample_ID),
    Norm_Patient_Entropy_Clean52 = calc_norm_entropy(Sample_ID[QC_Keep_Final]),
    Top_Patient_ID_Raw = names(sort(table(Sample_ID), decreasing = TRUE))[1],
    Max_Patient_Share_Raw_Pct = round(100 * max(table(Sample_ID)) / n(), 2),
    Patient_Dominant_gt70_Flag = (100 * max(table(Sample_ID)) / n()) > 70,
    Median_nFeature_Raw = round(median(nFeature_RNA), 0),
    Median_MT_Pct_Raw = round(median(percent.mt), 2),
    Strict_Doublet_Pct_Raw = round(100 * mean(Strict_Doublet_Flag), 2),
    Cluster_QC_Disposition = ifelse(first(Cluster) %in% c("34", "35"),
                                    "Excluded_Singleton_Microcluster (n=2)",
                                    "Retained_for_Downstream_Annotation"),
    .groups = "drop"
  )
sheet2 <- sheet2[sort_cluster_labels(sheet2$Cluster), ]
write.table(sheet2, file.path(audit_dir, "Sheet2_scRNA_Global_Integration_QC.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 6. Export Sheet 5: 5_scRNA_CellCycle_Architecture
sheet5 <- df_all %>%
  group_by(Cluster) %>%
  summarise(
    Raw_Cells = n(),
    Clean_Cells_52BALL = sum(QC_Keep_Final),
    G1_Pct_Raw = round(100 * mean(Phase == "G1"), 1),
    S_Pct_Raw = round(100 * mean(Phase == "S"), 1),
    G2M_Pct_Raw = round(100 * mean(Phase == "G2M"), 1),
    Cycling_S_G2M_Pct_Raw = round(100 * mean(Phase %in% c("S", "G2M")), 1),
    G1_Pct_Clean52 = ifelse(sum(QC_Keep_Final) > 0, round(100 * mean(Phase[QC_Keep_Final] == "G1"), 1), NA_real_),
    S_Pct_Clean52 = ifelse(sum(QC_Keep_Final) > 0, round(100 * mean(Phase[QC_Keep_Final] == "S"), 1), NA_real_),
    G2M_Pct_Clean52 = ifelse(sum(QC_Keep_Final) > 0, round(100 * mean(Phase[QC_Keep_Final] == "G2M"), 1), NA_real_),
    Cycling_Program_Status = case_when(
      first(Cluster) %in% c("34", "35") ~ "Excluded_Singleton_Microcluster",
      mean(Phase == "G2M") >= 0.60 ~ "G2M_Dominant_Proliferative_Cluster",
      mean(Phase == "S") >= 0.50 ~ "S_Phase_Dominant_Proliferative_Cluster",
      mean(Phase %in% c("S", "G2M")) >= 0.50 ~ "Mixed_S_G2M_Proliferative_Cluster",
      TRUE ~ "Non_Cycling_or_Mixed_Baseline"
    ),
    .groups = "drop"
  )
sheet5 <- sheet5[sort_cluster_labels(sheet5$Cluster), ]
write.table(sheet5, file.path(audit_dir, "Sheet5_scRNA_CellCycle_Architecture.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 7. Export Sheet 8: 8_scRNA_Cluster_Patient_Distribution
cp_mat <- as.matrix(table(df_all$Cluster, df_all$Sample_ID))
cp_mat <- cp_mat[sort_cluster_labels(rownames(cp_mat)), , drop = FALSE]
cp_df <- as.data.frame.matrix(cp_mat)
cp_df$Cluster <- rownames(cp_df)
cp_df$Total_Raw_Cells <- rowSums(cp_mat)
cp_df$Total_Clean52_Cells <- rowSums(cp_mat[, colnames(cp_mat) != "DDN24026856", drop = FALSE])
cp_df <- cp_df %>% select(Cluster, Total_Raw_Cells, Total_Clean52_Cells, everything())
write.table(cp_df, file.path(audit_dir, "Sheet8_scRNA_Cluster_Patient_Distribution.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 8. Subset and save clean 52-patient Seurat object (keeping BOTH RNA and integrated assays)
log_msg(sprintf("Subsetting clean 52-patient Seurat object (%d / %d cells retained)...",
                sum(keep_mask), ncol(obj)))
clean_obj <- subset(obj, cells = colnames(obj)[keep_mask])
DefaultAssay(clean_obj) <- "RNA"

meta_clean <- clean_obj@meta.data
meta_clean$Cell_Barcode <- rownames(meta_clean)
meta_clean <- meta_clean %>%
  left_join(clin, by = c("orig.ident" = "Patient_ID"))
rownames(meta_clean) <- meta_clean$Cell_Barcode
clean_obj@meta.data <- meta_clean

write.table(meta_clean, clean_meta_out, sep = "\t", quote = FALSE, row.names = FALSE)
log_msg(sprintf("Saving clean global Seurat object (with RNA + integrated assays) to: %s", clean_rds_out))
saveRDS(clean_obj, clean_rds_out)

cat("\n================ CLEAN 52-PATIENT scRNA SUMMARY ================\n")
print(sheet0[, c("Step_Order", "Samples_Remaining", "Clusters_Remaining", "Clusters_With_Cells_Removed",
                 "Cells_Removed", "Cells_Remaining", "Percent_Removed_At_Step", "Percent_Removed_Cumulative")])
cat(sprintf("Clean Object Assays: [%s] | Reductions: [%s]\n",
            paste(Assays(clean_obj), collapse = ", "),
            paste(Reductions(clean_obj), collapse = ", ")))
log_msg("Step 20A completed successfully!")
