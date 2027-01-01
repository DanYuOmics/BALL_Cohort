#!/usr/bin/env Rscript
# Step 22 (code_nc36): Generate Visual Curation Suite (Global UMAP, Canonical DotPlot, 6-Marker FeaturePlot)
# Uses clean 52-patient Seurat object (348,916 cells, 34 active clusters) prior to locking Sheet 3 annotation.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
clean_rds <- file.path(base_dir, "BALL_scRNA_clean_global_52patients.rds")
annot_dir <- file.path(base_dir, "scRNA_Annotation_Audit")
draft_tsv <- file.path(annot_dir, "Cluster_Annotation_Draft_for_Manual_Curation.tsv")

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

log_msg("Loading clean 52-patient Seurat object...")
obj <- readRDS(clean_rds)
DefaultAssay(obj) <- "RNA"

# Order seurat_clusters numerically (0 to 33)
cl_levels <- as.character(sort(as.numeric(unique(as.character(obj$seurat_clusters)))))
obj$seurat_clusters <- factor(as.character(obj$seurat_clusters), levels = cl_levels)
Idents(obj) <- "seurat_clusters"

# Map SingleR cluster-level labels onto object metadata for side-by-side UMAP comparison
draft_df <- read.delim(draft_tsv, stringsAsFactors = FALSE)
sr_map <- setNames(draft_df$SingleR_Main_Label, as.character(draft_df$Cluster))
obj$SingleR_Cluster_Draft <- unname(sr_map[as.character(obj$seurat_clusters)])

# 1. Plot 1: Side-by-side Global UMAP (Clusters 0-33 vs SingleR Cluster-Level Draft)
log_msg("Generating Figure 1: Global UMAP (Clusters vs SingleR Draft)...")
p_umap_cl <- DimPlot(
  obj, reduction = "umap", group.by = "seurat_clusters",
  label = TRUE, label.size = 4.2, repel = TRUE, raster = TRUE, pt.size = 0.4
) +
  ggtitle("Clean 52-Patient UMAP: 34 Active Seurat Clusters") +
  theme(plot.title = element_text(face = "bold", size = 13))

p_umap_sr <- DimPlot(
  obj, reduction = "umap", group.by = "SingleR_Cluster_Draft",
  label = TRUE, label.size = 3.8, repel = TRUE, raster = TRUE, pt.size = 0.4
) +
  ggtitle("Clean 52-Patient UMAP: Cluster-Level SingleR (HPCA Main)") +
  theme(plot.title = element_text(face = "bold", size = 13))

pdf(file.path(annot_dir, "01_Visual_Curation_Global_UMAP.pdf"), width = 18, height = 8)
print(p_umap_cl + p_umap_sr)
dev.off()

# 2. Plot 2: Canonical Lineage & Maturation DotPlot across 34 clusters
log_msg("Generating Figure 2: Canonical Lineage & Maturation DotPlot...")
dot_features <- c(
  "CD34", "DNTT", "MME", "CD19", "CD79A", "PAX5", "MS4A1", "IGHM",
  "CD3D", "TRBC1", "CD8A", "NKG7", "GNLY",
  "LYZ", "S100A8", "CD14", "FCGR3A",
  "HBB", "GATA1", "MKI67"
)
dot_features <- intersect(dot_features, rownames(obj))

p_dot <- DotPlot(
  obj, features = dot_features, group.by = "seurat_clusters",
  cols = c("#F3F4F6", "#1B365D"), dot.scale = 5.5
) +
  RotatedAxis() +
  ggtitle("Canonical Lineage & Maturation Markers Across 34 Active Clusters (Clean 52-Patient Cohort)") +
  labs(x = "Canonical Marker Genes", y = "Seurat Cluster (0 - 33)") +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.x = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 9.5)
  )

pdf(file.path(annot_dir, "02_Visual_Curation_Canonical_DotPlot.pdf"), width = 13, height = 10.5)
print(p_dot)
dev.off()

# 3. Plot 3: 6-Marker Core Compartment FeaturePlot
log_msg("Generating Figure 3: 6-Marker Core Compartment FeaturePlot...")
feat_6 <- intersect(c("CD79A", "CD3D", "NKG7", "LYZ", "HBB", "MKI67"), rownames(obj))

p_feat <- FeaturePlot(
  obj, features = feat_6, reduction = "umap",
  ncol = 3, raster = TRUE, pt.size = 0.35,
  cols = c("#E5E7EB", "#1B365D")
) &
  theme(plot.title = element_text(face = "bold", size = 12))

pdf(file.path(annot_dir, "03_Visual_Curation_6Marker_FeaturePlot.pdf"), width = 16, height = 10)
print(p_feat)
dev.off()

# 4. Also print UMAP median coordinates (UMAP_1, UMAP_2) per cluster for quantitative spatial verification
umap_coords <- Embeddings(obj, "umap")
spatial_df <- data.frame(
  Cluster = as.character(obj$seurat_clusters),
  UMAP_1 = umap_coords[, 1],
  UMAP_2 = umap_coords[, 2],
  stringsAsFactors = FALSE
) %>%
  group_by(Cluster) %>%
  summarise(
    N_Cells = n(),
    Median_UMAP_1 = round(median(UMAP_1), 2),
    Median_UMAP_2 = round(median(UMAP_2), 2),
    .groups = "drop"
  ) %>%
  left_join(draft_df %>% select(Cluster, SingleR_Main_Label, Delta_Next_Main), by = "Cluster")

spatial_df <- spatial_df[order(as.numeric(spatial_df$Cluster)), ]
write.table(spatial_df, file.path(annot_dir, "Cluster_UMAP_Spatial_Coordinates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n================ CLUSTER UMAP SPATIAL COORDINATES ================\n")
print(as.data.frame(spatial_df))
log_msg("Step 22 visual curation plots saved to scRNA_Annotation_Audit/!")
