#!/usr/bin/env Rscript
# Step 19 (code_nc33): Comprehensive QC & Metadata Alignment Scan for integrated_data.rds
# - Seurat v4/v5 dual-compatible assay accessor (layer / slot fallback)
# - Safe cc.genes.updated.2019 loader across Seurat / SeuratObject namespaces
# - Uses Idents() switching for FeatureScatter coloring (avoids invalid group.by arg)
# - Quantifies per-cluster Normalized Patient Shannon Entropy & Max Patient Share (>70% flag)
# - Exports full Cluster x Patient count matrix + log1p heatmap for batch/dominance audit

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readxl)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
rds_path <- file.path(base_dir, "integrated_data.rds")
clin_path <- file.path(base_dir, "clinical data perfect 202061119.xlsx")
out_dir <- file.path(base_dir, "scRNA_QC_Audit")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

get_data_matrix_safe <- function(seurat_obj, assay_name = "RNA", slot_name = "data") {
  tryCatch(
    GetAssayData(seurat_obj, assay = assay_name, layer = slot_name),
    error = function(e) GetAssayData(seurat_obj, assay = assay_name, slot = slot_name)
  )
}

get_cc_genes_safe <- function() {
  cc <- tryCatch(Seurat::cc.genes.updated.2019, error = function(e) NULL)
  if (is.null(cc)) {
    cc <- tryCatch(SeuratObject::cc.genes.updated.2019, error = function(e) NULL)
  }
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
  ord <- order(is.na(num), num, chr)
  return(ord)
}

log_msg("Loading integrated_data.rds...")
obj <- readRDS(rds_path)
log_msg(sprintf("Loaded Seurat object: %d cells, RNA class = [%s], Assays = [%s], Reductions = [%s]",
                ncol(obj),
                class(obj[["RNA"]])[1],
                paste(Assays(obj), collapse = ", "),
                paste(Reductions(obj), collapse = ", ")))

DefaultAssay(obj) <- "RNA"

if (inherits(obj[["RNA"]], "Assay5") && length(Layers(obj[["RNA"]])) > 2) {
  log_msg("Joining Seurat v5 RNA layers for unified QC metric computation...")
  obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
}

# 1. Ribosomal percentage & basic QC summary
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")

meta <- obj@meta.data
meta$Cell_Barcode <- rownames(meta)

cluster_col <- if ("seurat_clusters" %in% colnames(meta)) {
  "seurat_clusters"
} else {
  grep("snn_res", colnames(meta), value = TRUE)[1]
}
log_msg(sprintf("Using cluster column: %s (n_clusters = %d)", cluster_col, length(unique(meta[[cluster_col]]))))

# 2. Sample composition & clinical metadata alignment
clin <- read_excel(clin_path, sheet = "Clinical_metadata")
clin_sub <- clin %>%
  select(Patient_ID, `WHO-HAEM5/ICC`, Subtype_Evidence, Research_CNV_Gain_Profile, Relapse_Status, EFS_Month)

sample_qc <- meta %>%
  group_by(orig.ident) %>%
  summarise(
    Cell_Count = n(),
    Cell_Share_Pct = round(100 * n() / nrow(meta), 2),
    Median_nCount = round(median(nCount_RNA, na.rm = TRUE), 0),
    IQR_nCount = sprintf("%.0f-%.0f", quantile(nCount_RNA, 0.25, na.rm = TRUE), quantile(nCount_RNA, 0.75, na.rm = TRUE)),
    Median_nFeature = round(median(nFeature_RNA, na.rm = TRUE), 0),
    IQR_nFeature = sprintf("%.0f-%.0f", quantile(nFeature_RNA, 0.25, na.rm = TRUE), quantile(nFeature_RNA, 0.75, na.rm = TRUE)),
    Median_MT_Pct = round(median(percent.mt, na.rm = TRUE), 2),
    P95_MT_Pct = round(quantile(percent.mt, 0.95, na.rm = TRUE), 2),
    Median_Ribo_Pct = round(median(percent.ribo, na.rm = TRUE), 2),
    .groups = "drop"
  ) %>%
  arrange(desc(Cell_Count)) %>%
  left_join(clin_sub, by = c("orig.ident" = "Patient_ID"))

write.table(sample_qc, file.path(out_dir, "01_scRNA_sample_qc_and_clinical_alignment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

unmatched <- sample_qc %>% filter(is.na(`WHO-HAEM5/ICC`)) %>% pull(orig.ident)
log_msg(sprintf("Sample alignment: %d total scRNA samples; %d matched to Clinical_metadata; %d unmatched [%s]",
                nrow(sample_qc),
                sum(!is.na(sample_qc$`WHO-HAEM5/ICC`)),
                length(unmatched),
                paste(unmatched, collapse = ", ")))

# 3. Cell cycle scoring on RNA assay
log_msg("Running CellCycleScoring on RNA assay...")
cc_list <- get_cc_genes_safe()
s.genes <- intersect(cc_list$s.genes, rownames(obj))
g2m.genes <- intersect(cc_list$g2m.genes, rownames(obj))
obj <- CellCycleScoring(obj, s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)

# 4. Cross-lineage doublet marker & sample-wise MAD outlier scan
log_msg("Evaluating cross-lineage co-expression and per-sample UMI/feature outliers...")
expr_mat <- get_data_matrix_safe(obj, assay_name = "RNA", slot_name = "data")

get_gene_pos <- function(genes, thresh = 0.5) {
  present <- intersect(genes, rownames(expr_mat))
  if (length(present) == 0) return(rep(FALSE, ncol(expr_mat)))
  if (length(present) == 1) return(as.numeric(expr_mat[present, ]) > thresh)
  return(Matrix::colSums(expr_mat[present, , drop = FALSE] > thresh) > 0)
}

b_pos <- get_gene_pos(c("CD79A", "MS4A1", "CD19"))
t_pos <- get_gene_pos(c("CD3D", "CD3E", "TRBC1"))
nk_pos <- get_gene_pos(c("NKG7", "GNLY", "KLRD1"))
mye_pos <- get_gene_pos(c("LYZ", "S100A8", "S100A9"))
ery_pos <- get_gene_pos(c("HBA1", "HBB", "GYPA"))

lineage_hits <- as.integer(b_pos) + as.integer(t_pos) + as.integer(nk_pos) + as.integer(mye_pos) + as.integer(ery_pos)
obj$Cross_Lineage_Coexpr <- lineage_hits >= 2
obj$Cross_Lineage_Pair <- case_when(
  b_pos & t_pos ~ "B+T",
  b_pos & mye_pos ~ "B+Myeloid",
  b_pos & nk_pos ~ "B+NK",
  t_pos & mye_pos ~ "T+Myeloid",
  t_pos & nk_pos ~ "T+NK_Shared",
  lineage_hits >= 2 ~ "Other_MultiLineage",
  TRUE ~ "Single_or_Undetermined"
)

meta_upd <- obj@meta.data %>%
  group_by(orig.ident) %>%
  mutate(
    umi_mad_high = nCount_RNA > (median(nCount_RNA) + 3.5 * mad(nCount_RNA)),
    feat_mad_high = nFeature_RNA > (median(nFeature_RNA) + 3.5 * mad(nFeature_RNA)),
    Putative_Doublet_Flag = (Cross_Lineage_Coexpr & Cross_Lineage_Pair != "T+NK_Shared") | (umi_mad_high & feat_mad_high)
  ) %>%
  ungroup()

obj$Putative_Doublet_Flag <- meta_upd$Putative_Doublet_Flag
obj$Cross_Lineage_Pair <- meta_upd$Cross_Lineage_Pair

# 5. Cluster-level QC, Normalized Patient Entropy, Cell Cycle, Doublets & Patient Representation
cluster_summary <- obj@meta.data %>%
  group_by(Cluster = .data[[cluster_col]]) %>%
  summarise(
    Total_Cells = n(),
    Cohort_Share_Pct = round(100 * n() / ncol(obj), 2),
    N_Patients_Present = n_distinct(orig.ident),
    N_Patients_ge50_Cells = sum(table(orig.ident) >= 50),
    Norm_Patient_Entropy = calc_norm_entropy(orig.ident),
    Top_Patient_ID = names(sort(table(orig.ident), decreasing = TRUE))[1],
    Top_Patient_Cells = as.integer(sort(table(orig.ident), decreasing = TRUE)[1]),
    Max_Patient_Share_Pct = round(100 * max(table(orig.ident)) / n(), 2),
    Patient_Dominant_gt70 = (100 * max(table(orig.ident)) / n()) > 70,
    Median_nFeature = round(median(nFeature_RNA), 0),
    Median_MT_Pct = round(median(percent.mt), 2),
    G1_Pct = round(100 * mean(Phase == "G1"), 1),
    S_Pct = round(100 * mean(Phase == "S"), 1),
    G2M_Pct = round(100 * mean(Phase == "G2M"), 1),
    Putative_Doublet_Pct = round(100 * mean(Putative_Doublet_Flag), 2),
    B_Plus_T_Pct = round(100 * mean(Cross_Lineage_Pair == "B+T"), 2),
    B_Plus_Myeloid_Pct = round(100 * mean(Cross_Lineage_Pair == "B+Myeloid"), 2),
    .groups = "drop"
  )
cluster_summary <- cluster_summary[sort_cluster_labels(cluster_summary$Cluster), ]

write.table(cluster_summary, file.path(out_dir, "02_scRNA_cluster_qc_and_patient_representation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 6. Cluster x Patient cell count matrix export
cp_mat <- as.matrix(table(obj@meta.data[[cluster_col]], obj$orig.ident))
cp_mat <- cp_mat[sort_cluster_labels(rownames(cp_mat)), , drop = FALSE]
cp_df <- as.data.frame.matrix(cp_mat)
cp_df$Cluster <- rownames(cp_df)
cp_df <- cp_df %>% select(Cluster, everything())
write.table(cp_df, file.path(out_dir, "05_scRNA_cluster_patient_counts_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 7. Canonical lineage & B-cell maturation marker expression by cluster (v4/v5 safe)
canonical_markers <- c(
  "CD34", "DNTT", "MME", "CD19", "CD79A", "PAX5", "MS4A1", "IGHM",
  "CD3D", "TRBC1", "CD8A", "NKG7", "GNLY",
  "LYZ", "S100A8", "CD14", "FCGR3A",
  "HBB", "GATA1", "MZB1", "MKI67"
)
present_markers <- intersect(canonical_markers, rownames(obj))
avg_exp <- tryCatch(
  AverageExpression(obj, assays = "RNA", features = present_markers, group.by = cluster_col, layer = "data")$RNA,
  error = function(e) AverageExpression(obj, assays = "RNA", features = present_markers, group.by = cluster_col, slot = "data")$RNA
)
avg_df <- as.data.frame(t(round(as.matrix(avg_exp), 3)))
avg_df$Cluster <- rownames(avg_df)
avg_df <- avg_df %>% select(Cluster, everything())
avg_df <- avg_df[sort_cluster_labels(avg_df$Cluster), ]
write.table(avg_df, file.path(out_dir, "03_scRNA_cluster_canonical_markers_avg_expr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 8. Generate diagnostic PDF plots
log_msg("Generating diagnostic UMAP, DotPlot, FeatureScatter, Violin, and Cluster-Patient Heatmap plots...")
pdf(file.path(out_dir, "04_scRNA_QC_Diagnostic_Plots.pdf"), width = 14, height = 9)

print(
  DimPlot(obj, reduction = "umap", group.by = cluster_col, label = TRUE, repel = TRUE, raster = TRUE) +
    ggtitle(sprintf("Global UMAP by Cluster (%s, n = %d cells)", cluster_col, ncol(obj)))
)

print(
  DimPlot(obj, reduction = "umap", group.by = "orig.ident", raster = TRUE) +
    NoLegend() +
    ggtitle(sprintf("Global UMAP Colored by Patient / Sample (n = %d samples)", length(unique(obj$orig.ident))))
)

print(
  DimPlot(obj, reduction = "umap", group.by = "Phase", raster = TRUE) +
    ggtitle("Global UMAP Colored by Cell Cycle Phase (RNA Assay)")
)

print(
  DimPlot(obj, reduction = "umap", group.by = "Putative_Doublet_Flag",
          cols = c("FALSE" = "#CBD5E1", "TRUE" = "#DC2626"), raster = TRUE) +
    ggtitle(sprintf("Putative Doublet / Cross-Lineage Flagged Cells (%.2f%% overall)",
                    100 * mean(obj$Putative_Doublet_Flag)))
)

# FeatureScatter uses active Idents() for coloring
orig_idents <- Idents(obj)
Idents(obj) <- factor(obj$Putative_Doublet_Flag)
p_scat1 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", raster = TRUE) +
  ggtitle("nCount_RNA vs. nFeature_RNA (Colored by Putative Doublet Flag)")
Idents(obj) <- factor(obj$Phase)
p_scat2 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt", raster = TRUE) +
  ggtitle("nCount_RNA vs. percent.mt (Colored by Cell Cycle Phase)")
Idents(obj) <- orig_idents
print(p_scat1 + p_scat2)

print(
  DotPlot(obj, assay = "RNA", features = present_markers, group.by = cluster_col) +
    RotatedAxis() +
    ggtitle("Canonical Lineage & B-Cell Maturation Markers Across Global Clusters")
)

print(
  VlnPlot(obj, features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo"),
          group.by = cluster_col, pt.size = 0, ncol = 2)
)

# Cluster x Patient log1p(cells) heatmap via ggplot2
cp_long <- as.data.frame(as.table(cp_mat))
colnames(cp_long) <- c("Cluster", "Patient", "Cells")
cp_long$Cluster <- factor(cp_long$Cluster, levels = rev(rownames(cp_mat)))
print(
  ggplot(cp_long, aes(x = Patient, y = Cluster, fill = log1p(Cells))) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_gradient(low = "#F8FAFC", high = "#1B365D", name = "log1p(Cells)") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7)) +
    ggtitle("Cluster x Patient Cell Distribution Heatmap (log1p Cell Counts)")
)

dev.off()

# Print concise console summary
cat("\n================ scRNA QC AUDIT SUMMARY ================\n")
cat(sprintf("Total Cells: %d | Total Samples: %d | Total Clusters: %d\n",
            ncol(obj), nrow(sample_qc), nrow(cluster_summary)))
cat(sprintf("Sample Cell Count Median: %.0f (Range: %d - %d)\n",
            median(sample_qc$Cell_Count), min(sample_qc$Cell_Count), max(sample_qc$Cell_Count)))
cat(sprintf("Clusters Dominated by Single Patient (>70%%): %d / %d\n",
            sum(cluster_summary$Patient_Dominant_gt70), nrow(cluster_summary)))
cat(sprintf("Overall Cell Cycle Phase: G1=%.1f%%, S=%.1f%%, G2M=%.1f%%\n",
            100 * mean(obj$Phase == "G1"), 100 * mean(obj$Phase == "S"), 100 * mean(obj$Phase == "G2M")))
cat(sprintf("Overall Putative Doublet Flag Rate: %.2f%% (%d / %d cells)\n",
            100 * mean(obj$Putative_Doublet_Flag), sum(obj$Putative_Doublet_Flag), ncol(obj)))
cat("\n--- Top & Bottom 5 Samples by Cell Count ---\n")
print(as.data.frame(bind_rows(head(sample_qc, 5), tail(sample_qc, 5))))
cat("\n--- Cluster Summary (Patient Representation, Entropy, Cell Cycle & Doublets) ---\n")
print(as.data.frame(cluster_summary))
cat("\n--- Canonical Lineage & Maturation Markers (Average Expression) ---\n")
print(as.data.frame(avg_df))
log_msg("scRNA QC Audit completed successfully!")
