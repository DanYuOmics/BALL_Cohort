#!/usr/bin/env Rscript
# Step 26 (code_nc40): Generate Canonical Marker DotPlots & FeaturePlots for B_Lineage, T_Cells, and NK_Cells
# Uses the Re-Harmony integrated subset objects (52 patients) to guide manual subcluster annotation

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
out_dir <- file.path(base_dir, "scRNA_Subset_Annotation_Plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

export_cluster_markers <- function(obj, features, out_tsv) {
  feats <- intersect(features, rownames(obj))
  avg_mat <- AverageExpression(obj, features = feats, group.by = "Harmony_Cluster", assays = "RNA", slot = "data")$RNA
  avg_df <- as.data.frame(t(as.matrix(avg_mat)))
  avg_df$Cluster <- rownames(avg_df)
  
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
  
  res_df <- meta_df %>%
    left_join(avg_df %>% mutate(across(where(is.numeric), ~round(., 3))), by = "Cluster")
  res_df <- res_df[order(as.numeric(res_df$Cluster)), ]
  write.table(res_df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  return(res_df)
}

# ==============================================================================
# 1. T_CELLS (34,707 cells, 12 Re-Harmony clusters: 0-11)
# ==============================================================================
log_msg("1/3 Loading T_Cells Re-Harmony object...")
t_obj <- readRDS(file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"))
DefaultAssay(t_obj) <- "RNA"
t_levels <- as.character(sort(as.numeric(unique(as.character(t_obj$Harmony_Cluster)))))
t_obj$Harmony_Cluster <- factor(as.character(t_obj$Harmony_Cluster), levels = t_levels)
Idents(t_obj) <- "Harmony_Cluster"

t_features <- intersect(c(
  "CD3D", "CD4", "CD8A", "CD8B",
  "IL7R", "LEF1", "CCR7", "TCF7",
  "CD69", "GZMK", "GZMB", "NKG7", "GNLY",
  "PDCD1", "TIGIT", "TOX",
  "TRDC", "TRGC1", "FOXP3", "IL2RA", "MKI67"
), rownames(t_obj))

t_tbl <- export_cluster_markers(t_obj, t_features, file.path(out_dir, "T_Cells_12Clusters_Marker_Matrix.tsv"))

pdf(file.path(out_dir, "01_Tcells_UMAP_and_DotPlot.pdf"), width = 16, height = 7.5)
p_t_umap <- DimPlot(t_obj, reduction = "umap_harmony", group.by = "Harmony_Cluster", label = TRUE, repel = TRUE, pt.size = 0.35) +
  ggtitle("T_Cells Re-Harmony UMAP (12 Clusters, n = 34,707)") +
  theme(plot.title = element_text(face = "bold"))
p_t_dot <- DotPlot(t_obj, features = t_features, group.by = "Harmony_Cluster") +
  RotatedAxis() +
  scale_color_gradientn(colors = c("lightgrey", "blue", "darkblue")) +
  ggtitle("T_Cells Canonical Subtype Markers")
print(p_t_umap + p_t_dot + plot_layout(widths = c(1, 1.4)))
dev.off()

pdf(file.path(out_dir, "02_Tcells_FeaturePlot.pdf"), width = 16, height = 12)
print(FeaturePlot(
  t_obj,
  features = intersect(c("CD4", "CD8A", "CCR7", "LEF1", "IL7R", "CD69", "GZMK", "GZMB", "PDCD1", "TOX", "TRDC", "FOXP3"), rownames(t_obj)),
  reduction = "umap_harmony", cols = c("lightgrey", "darkred"), ncol = 4, raster = TRUE
))
dev.off()

cat("\n================ T_CELLS (12 CLUSTERS) MARKER SUMMARY ================\n")
print(as.data.frame(t_tbl))
rm(t_obj); gc()

# ==============================================================================
# 2. NK_CELLS (2,568 cells, 7 Re-Harmony clusters: 0-6)
# ==============================================================================
log_msg("2/3 Loading NK_Cells Re-Harmony object...")
nk_obj <- readRDS(file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"))
DefaultAssay(nk_obj) <- "RNA"
nk_levels <- as.character(sort(as.numeric(unique(as.character(nk_obj$Harmony_Cluster)))))
nk_obj$Harmony_Cluster <- factor(as.character(nk_obj$Harmony_Cluster), levels = nk_levels)
Idents(nk_obj) <- "Harmony_Cluster"

nk_features <- intersect(c(
  "NCAM1", "FCGR3A", "CD160", "KLRD1", "KLRF1",
  "GNLY", "NKG7", "GZMB", "PRF1",
  "XCL1", "XCL2", "SELL", "IL7R",
  "CD3D", "CD19", "MS4A1", "CD22"
), rownames(nk_obj))

nk_tbl <- export_cluster_markers(nk_obj, nk_features, file.path(out_dir, "NK_Cells_7Clusters_Marker_Matrix.tsv"))

pdf(file.path(out_dir, "03_NKcells_UMAP_and_DotPlot.pdf"), width = 15, height = 6.5)
p_nk_umap <- DimPlot(nk_obj, reduction = "umap_harmony", group.by = "Harmony_Cluster", label = TRUE, repel = TRUE, pt.size = 0.6) +
  ggtitle("NK_Cells Re-Harmony UMAP (7 Clusters, n = 2,568)") +
  theme(plot.title = element_text(face = "bold"))
p_nk_dot <- DotPlot(nk_obj, features = nk_features, group.by = "Harmony_Cluster") +
  RotatedAxis() +
  scale_color_gradientn(colors = c("lightgrey", "blue", "darkblue")) +
  ggtitle("NK_Cells Subtype & Purity Validation Markers")
print(p_nk_umap + p_nk_dot + plot_layout(widths = c(1, 1.3)))
dev.off()

pdf(file.path(out_dir, "04_NKcells_FeaturePlot.pdf"), width = 15, height = 10)
print(FeaturePlot(
  nk_obj,
  features = intersect(c("NCAM1", "FCGR3A", "CD160", "KLRD1", "GNLY", "GZMB", "XCL1", "IL7R", "CD19"), rownames(nk_obj)),
  reduction = "umap_harmony", cols = c("lightgrey", "darkred"), ncol = 3
))
dev.off()

cat("\n================ NK_CELLS (7 CLUSTERS) MARKER SUMMARY ================\n")
print(as.data.frame(nk_tbl))
rm(nk_obj); gc()

# ==============================================================================
# 3. B_LINEAGE (269,906 cells, 37 Re-Harmony clusters: 0-36)
# ==============================================================================
log_msg("3/3 Loading B_Lineage Re-Harmony object...")
b_obj <- readRDS(file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))
DefaultAssay(b_obj) <- "RNA"
b_levels <- as.character(sort(as.numeric(unique(as.character(b_obj$Harmony_Cluster)))))
b_obj$Harmony_Cluster <- factor(as.character(b_obj$Harmony_Cluster), levels = b_levels)
Idents(b_obj) <- "Harmony_Cluster"

b_features <- intersect(c(
  "CD34", "SPINK2", "AVP", "HOXA9",
  "DNTT", "VPREB1", "IGLL1", "MME",
  "CD19", "CD79A", "PAX5", "IGHM", "TCL1A",
  "MS4A1", "IGHD", "CD74", "HLA-DRA",
  "MKI67", "TOP2A"
), rownames(b_obj))

b_tbl <- export_cluster_markers(b_obj, b_features, file.path(out_dir, "B_Lineage_37Clusters_Marker_Matrix.tsv"))

pdf(file.path(out_dir, "05_Bcells_UMAP_and_DotPlot.pdf"), width = 18, height = 9)
p_b_umap <- DimPlot(b_obj, reduction = "umap_harmony", group.by = "Harmony_Cluster", label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.35) +
  ggtitle("B_Lineage Re-Harmony UMAP (37 Clusters, n = 269,906)") +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
p_b_dot <- DotPlot(b_obj, features = b_features, group.by = "Harmony_Cluster") +
  RotatedAxis() +
  scale_color_gradientn(colors = c("lightgrey", "blue", "darkblue")) +
  ggtitle("B_Lineage Developmental Maturation Markers (HSC-like -> Pro-B -> Pre-B -> Cycling -> Mature B)")
print(p_b_umap + p_b_dot + plot_layout(widths = c(1, 1.35)))
dev.off()

pdf(file.path(out_dir, "06_Bcells_FeaturePlot.pdf"), width = 16, height = 12)
print(FeaturePlot(
  b_obj,
  features = intersect(c("CD34", "SPINK2", "DNTT", "VPREB1", "MME", "CD19", "CD79A", "IGHM", "MS4A1", "IGHD", "MKI67", "TOP2A"), rownames(b_obj)),
  reduction = "umap_harmony", cols = c("lightgrey", "darkred"), ncol = 4, raster = TRUE
))
dev.off()

cat("\n================ B_LINEAGE (37 CLUSTERS) MARKER SUMMARY ================\n")
print(as.data.frame(b_tbl))
log_msg("All 6 DotPlot/FeaturePlot PDFs and 3 Marker Matrices exported to scRNA_Subset_Annotation_Plots/!")
