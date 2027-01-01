#!/usr/bin/env Rscript
# Step 26B (code_nc40b): Fix Seurat v5 'g'-prefix issue in AverageExpression and export exact numeric Marker Matrices

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
out_dir <- file.path(base_dir, "scRNA_Subset_Annotation_Plots")

compute_exact_cluster_means <- function(obj, features, out_tsv) {
  feats <- intersect(features, rownames(obj))
  mat <- LayerData(obj, assay = "RNA", layer = "data")[feats, , drop = FALSE]
  cl_vec <- as.character(obj$Harmony_Cluster)
  cl_levels <- as.character(sort(as.numeric(unique(cl_vec))))
  
  mean_list <- lapply(cl_levels, function(cl) {
    idx <- which(cl_vec == cl)
    if (length(idx) == 1) as.numeric(mat[, idx]) else round(Matrix::rowMeans(mat[, idx, drop = FALSE]), 3)
  })
  mean_mat <- do.call(rbind, mean_list)
  colnames(mean_mat) <- feats
  avg_df <- as.data.frame(mean_mat)
  avg_df$Cluster <- cl_levels
  
  meta_df <- obj@meta.data %>%
    group_by(Harmony_Cluster) %>%
    summarise(
      N_Cells = n(),
      Share_Pct = round(100 * n() / nrow(obj@meta.data), 2),
      N_Patients = n_distinct(orig.ident),
      G1_Pct = round(100 * mean(Phase == "G1"), 1),
      S_Pct = round(100 * mean(Phase == "S"), 1),
      G2M_Pct = round(100 * mean(Phase == "G2M"), 1),
      .groups = "drop"
    ) %>%
    rename(Cluster = Harmony_Cluster) %>%
    mutate(Cluster = as.character(Cluster))
  
  res_df <- meta_df %>% left_join(avg_df, by = "Cluster")
  res_df <- res_df[order(as.numeric(res_df$Cluster)), ]
  write.table(res_df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  return(res_df)
}

# 1. T_Cells
t_obj <- readRDS(file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"))
t_feats <- c("CD3D", "CD4", "CD8A", "CD8B", "IL7R", "LEF1", "CCR7", "TCF7",
             "CD69", "GZMK", "GZMB", "NKG7", "GNLY", "PDCD1", "TIGIT", "TOX",
             "TRDC", "TRGC1", "FOXP3", "IL2RA", "MKI67")
t_tbl <- compute_exact_cluster_means(t_obj, t_feats, file.path(out_dir, "T_Cells_12Clusters_Marker_Matrix.tsv"))
cat("\n================ T_CELLS (12 CLUSTERS) EXACT MARKER MATRIX ================\n")
print(as.data.frame(t_tbl))
rm(t_obj); gc()

# 2. NK_Cells
nk_obj <- readRDS(file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"))
nk_feats <- c("NCAM1", "FCGR3A", "CD160", "KLRD1", "KLRF1", "GNLY", "NKG7",
              "GZMB", "PRF1", "XCL1", "XCL2", "SELL", "IL7R", "CD3D", "CD19", "MS4A1", "CD22")
nk_tbl <- compute_exact_cluster_means(nk_obj, nk_feats, file.path(out_dir, "NK_Cells_7Clusters_Marker_Matrix.tsv"))
cat("\n================ NK_CELLS (7 CLUSTERS) EXACT MARKER MATRIX ================\n")
print(as.data.frame(nk_tbl))
rm(nk_obj); gc()

# 3. B_Lineage
b_obj <- readRDS(file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))
b_feats <- c("CD34", "SPINK2", "AVP", "HOXA9", "DNTT", "VPREB1", "IGLL1", "MME",
             "CD19", "CD79A", "PAX5", "IGHM", "TCL1A", "MS4A1", "IGHD", "CD74", "HLA-DRA", "MKI67", "TOP2A")
b_tbl <- compute_exact_cluster_means(b_obj, b_feats, file.path(out_dir, "B_Lineage_37Clusters_Marker_Matrix.tsv"))
cat("\n================ B_LINEAGE (37 CLUSTERS) EXACT MARKER MATRIX ================\n")
print(as.data.frame(b_tbl))
rm(b_obj); gc()
