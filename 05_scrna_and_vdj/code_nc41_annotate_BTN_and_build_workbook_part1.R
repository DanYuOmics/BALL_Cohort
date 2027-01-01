#!/usr/bin/env Rscript
# Step 27A (code_nc41): Lock Curated Subcluster Annotations for B, T, NK & Export Sheets 1, 2, 4, 5, 7, 8
# - Strictly calls upstream Marker Matrix TSVs, Entropy TSVs, and Seurat .rds metadata (zero hardcoded metrics)
# - Updates BALL_scRNA_B_Lineage_52patients.rds, BALL_scRNA_T_Cells_52patients.rds, BALL_scRNA_NK_Cells_52patients.rds

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
plot_dir <- file.path(base_dir, "scRNA_Subset_Annotation_Plots")
batch_dir <- file.path(base_dir, "scRNA_Subset_Batch_Audit")
traj_dir <- file.path(base_dir, "scRNA_Lineage_Trajectory_Audit")
dir.create(traj_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

# ==============================================================================
# 1. B_LINEAGE (37 Re-Harmony Clusters -> Sheets 1 & 2)
# ==============================================================================
log_msg("1/3 Loading B_Lineage upstream marker & entropy tables + Seurat object...")
b_obj <- readRDS(file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))
b_mat <- read.delim(file.path(plot_dir, "B_Lineage_37Clusters_Marker_Matrix.tsv"), stringsAsFactors = FALSE)
b_ent <- read.delim(file.path(batch_dir, "B_Lineage_ReHarmony_Cluster_Entropy.tsv"), stringsAsFactors = FALSE)

b_mat$Cluster <- as.character(b_mat$Cluster)
b_ent$Cluster <- as.character(b_ent$Cluster)

# Compute dominant clinical subtype dynamically from real metadata
b_sub_dom <- b_obj@meta.data %>%
  mutate(Cluster = as.character(Harmony_Cluster)) %>%
  group_by(Cluster) %>%
  summarise(
    Top_Clinical_Subtype = names(which.max(table(Clinical_Subtype))),
    Top_Subtype_Pct = round(100 * max(table(Clinical_Subtype)) / n(), 2),
    .groups = "drop"
  )

b_merged <- b_mat %>%
  left_join(b_ent %>% select(Cluster, Max_Single_Patient_Pct, Norm_Shannon_Entropy), by = "Cluster") %>%
  left_join(b_sub_dom, by = "Cluster")

# Cluster-to-state dictionary (biological identity mapping)
b_dict <- data.frame(
  Cluster = as.character(0:36),
  B_Lineage_Stage = c(
    "Pro-B_Blast",           # 0
    "Pre-B_Blast",           # 1
    "Pre-B_Blast",           # 2
    "Pro-B_Blast",           # 3
    "Cycling_BALL_Blast",    # 4
    "Cycling_BALL_Blast",    # 5
    "Mature_B",              # 6
    "Cycling_BALL_Blast",    # 7
    "Pro-B_Blast",           # 8
    "HSC-like_Blast",        # 9
    "Pro-B_Blast",           # 10
    "HSC-like_Blast",        # 11
    "HSC-like_Blast",        # 12
    "Pro-B_Blast",           # 13
    "Cycling_BALL_Blast",    # 14
    "Pre-B_Blast",           # 15
    "Pre-B_Blast",           # 16
    "HSC-like_Blast",        # 17
    "HSC-like_Blast",        # 18
    "Cycling_BALL_Blast",    # 19
    "HSC-like_Blast",        # 20
    "Pro-B_Blast",           # 21
    "Pro-B_Blast",           # 22
    "Pre-B_Blast",           # 23
    "HSC-like_Blast",        # 24
    "Pre-B_Blast",           # 25
    "Pro-B_Blast",           # 26
    "Pro-B_Blast",           # 27
    "Pre-B_Blast",           # 28
    "Pre-B_Blast",           # 29
    "Cycling_BALL_Blast",    # 30
    "Minor_Microcluster_n2", # 31
    "Minor_Microcluster_n2", # 32
    "Minor_Microcluster_n2", # 33
    "Minor_Microcluster_n2", # 34
    "Minor_Microcluster_n2", # 35
    "Minor_Microcluster_n2"  # 36
  ),
  Annotation_Confidence = c(
    rep("High", 24),
    "Moderate", # 24 (CD34+ with MS4A1 co-expression)
    rep("High", 6),
    rep("Ambiguous", 6) # 31-36 (n=2 microclusters)
  ),
  stringsAsFactors = FALSE
)

# Dynamically construct evidence text from real data columns (zero hardcoded values)
sheet1_b <- b_merged %>%
  left_join(b_dict, by = "Cluster") %>%
  mutate(
    Data_Driven_Marker_Evidence = case_when(
      B_Lineage_Stage == "Minor_Microcluster_n2" ~ sprintf("Isolated microcluster (n=%d cells across %d patient(s)); flagged Ambiguous and excluded from trajectory modeling.", N_Cells, N_Patients),
      B_Lineage_Stage == "Cycling_BALL_Blast" ~ sprintf("Proliferative cycling state (S=%.1f%%, G2M=%.1f%%, MKI67=%.3f, TOP2A=%.3f) with B-lineage CD79A=%.3f, IGHM=%.3f.", S_Pct, G2M_Pct, MKI67, TOP2A, CD79A, IGHM),
      B_Lineage_Stage == "Mature_B" ~ sprintf("Mature B-cell profile: peak MS4A1=%.3f, IGHD=%.3f, IGHM=%.3f with downregulated DNTT=%.3f and CD34=%.3f.", MS4A1, IGHD, IGHM, DNTT, CD34),
      B_Lineage_Stage == "HSC-like_Blast" ~ sprintf("Primitive stem/progenitor profile: CD34=%.3f, SPINK2=%.3f, HOXA9=%.3f with DNTT=%.3f, MME=%.3f.", CD34, SPINK2, HOXA9, DNTT, MME),
      B_Lineage_Stage == "Pro-B_Blast" ~ sprintf("Early Pro-B profile: DNTT=%.3f, VPREB1=%.3f, IGLL1=%.3f, MME=%.3f, CD79A=%.3f.", DNTT, VPREB1, IGLL1, MME, CD79A),
      TRUE ~ sprintf("Pre-B blast profile: IGHM=%.3f, CD79A=%.3f, PAX5=%.3f with attenuated CD34=%.3f and DNTT=%.3f.", IGHM, CD79A, PAX5, CD34, DNTT)
    )
  ) %>%
  select(
    Cluster, N_Cells, Share_Pct, N_Patients, Norm_Shannon_Entropy,
    Max_Single_Patient_Pct, Top_Clinical_Subtype, Top_Subtype_Pct,
    B_Lineage_Stage, Annotation_Confidence,
    G1_Pct, S_Pct, G2M_Pct, Data_Driven_Marker_Evidence
  )
sheet1_b <- sheet1_b[order(as.numeric(sheet1_b$Cluster)), ]
write.table(sheet1_b, file.path(traj_dir, "Sheet1_B_Lineage_37Clusters_Annotation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sheet2_b <- b_mat %>%
  left_join(b_dict, by = "Cluster") %>%
  select(Cluster, B_Lineage_Stage, Annotation_Confidence, everything())
sheet2_b <- sheet2_b[order(as.numeric(sheet2_b$Cluster)), ]
write.table(sheet2_b, file.path(traj_dir, "Sheet2_B_Lineage_Canonical_Marker_Matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

b_stage_map <- setNames(b_dict$B_Lineage_Stage, b_dict$Cluster)
b_conf_map <- setNames(b_dict$Annotation_Confidence, b_dict$Cluster)
b_obj$B_Lineage_Stage <- factor(
  unname(b_stage_map[as.character(b_obj$Harmony_Cluster)]),
  levels = c("HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Cycling_BALL_Blast", "Mature_B", "Minor_Microcluster_n2")
)
b_obj$Subcluster_Confidence <- unname(b_conf_map[as.character(b_obj$Harmony_Cluster)])
saveRDS(b_obj, file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))

pdf(file.path(plot_dir, "09_Bcells_Final_Annotated_UMAP.pdf"), width = 10, height = 7)
print(DimPlot(b_obj, reduction = "umap_harmony", group.by = "B_Lineage_Stage", label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.35) +
        ggtitle(sprintf("Annotated B-Lineage Developmental Maturation States (n = %d Cells)", ncol(b_obj))) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5)))
dev.off()
rm(b_obj); gc()

# ==============================================================================
# 2. T_CELLS (12 Re-Harmony Clusters -> Sheets 4 & 5)
# ==============================================================================
log_msg("2/3 Loading T_Cells upstream marker & entropy tables + Seurat object...")
t_obj <- readRDS(file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"))
t_mat <- read.delim(file.path(plot_dir, "T_Cells_12Clusters_Marker_Matrix.tsv"), stringsAsFactors = FALSE)
t_ent <- read.delim(file.path(batch_dir, "T_Cells_ReHarmony_Cluster_Entropy.tsv"), stringsAsFactors = FALSE)

t_mat$Cluster <- as.character(t_mat$Cluster)
t_ent$Cluster <- as.character(t_ent$Cluster)

t_dict <- data.frame(
  Cluster = as.character(0:11),
  T_Cell_Subtype = c(
    "Naive / Central Memory T cells",     # 0
    "Naive T cells",                      # 1
    "T-cell Early Transition",            # 2
    "T-cell Early Transition",            # 3
    "CD8+ Effector/Exhausted T cells",    # 4
    "Pre-activation T cells",             # 5
    "Pre-activation T cells",             # 6
    "T-cell Early Transition",            # 7
    "Cytotoxic CD8+ / GammaDelta-like T", # 8
    "Proliferating Cycling T cells",      # 9
    "Naive T cells",                      # 10
    "Regulatory T cells (Treg)"           # 11
  ),
  Annotation_Confidence = rep("High", 12),
  stringsAsFactors = FALSE
)

sheet4_t <- t_mat %>%
  left_join(t_ent %>% select(Cluster, Max_Single_Patient_Pct, Norm_Shannon_Entropy), by = "Cluster") %>%
  left_join(t_dict, by = "Cluster") %>%
  mutate(
    Data_Driven_Marker_Evidence = case_when(
      T_Cell_Subtype == "Proliferating Cycling T cells" ~ sprintf("Active proliferation (S=%.1f%%, G2M=%.1f%%, MKI67=%.3f) with CD8A=%.3f, GZMB=%.3f, TIGIT=%.3f.", S_Pct, G2M_Pct, MKI67, CD8A, GZMB, TIGIT),
      T_Cell_Subtype == "Regulatory T cells (Treg)" ~ sprintf("Treg signature: FOXP3=%.3f, IL2RA=%.3f, TOX=%.3f, TIGIT=%.3f, CD4=%.3f.", FOXP3, IL2RA, TOX, TIGIT, CD4),
      T_Cell_Subtype == "CD8+ Effector/Exhausted T cells" ~ sprintf("Effector/exhausted CD8+: CD8A=%.3f, NKG7=%.3f, GNLY=%.3f, GZMB=%.3f, GZMK=%.3f, TIGIT=%.3f.", CD8A, NKG7, GNLY, GZMB, GZMK, TIGIT),
      T_Cell_Subtype == "Cytotoxic CD8+ / GammaDelta-like T" ~ sprintf("Cytotoxic CD8+/gd-like: CD8A=%.3f, NKG7=%.3f, GNLY=%.3f, TRGC1=%.3f.", CD8A, NKG7, GNLY, TRGC1),
      grepl("^Naive", T_Cell_Subtype) ~ sprintf("Quiescent naive/memory: TCF7=%.3f, CCR7=%.3f, IL7R=%.3f, LEF1=%.3f.", TCF7, CCR7, IL7R, LEF1),
      T_Cell_Subtype == "Pre-activation T cells" ~ sprintf("Pre-activation priming: CD69=%.3f, TCF7=%.3f, IL7R=%.3f, GZMK=%.3f, TIGIT=%.3f.", CD69, TCF7, IL7R, GZMK, TIGIT),
      TRUE ~ sprintf("Early transition state: CD69=%.3f, TCF7=%.3f, IL7R=%.3f, GNLY=%.3f.", CD69, TCF7, IL7R, GNLY)
    )
  ) %>%
  select(
    Cluster, N_Cells, Share_Pct, N_Patients, Norm_Shannon_Entropy,
    Max_Single_Patient_Pct, T_Cell_Subtype, Annotation_Confidence,
    G1_Pct, S_Pct, G2M_Pct, Data_Driven_Marker_Evidence
  )
sheet4_t <- sheet4_t[order(as.numeric(sheet4_t$Cluster)), ]
write.table(sheet4_t, file.path(traj_dir, "Sheet4_T_Cells_12Clusters_Annotation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sheet5_t <- t_mat %>%
  left_join(t_dict, by = "Cluster") %>%
  select(Cluster, T_Cell_Subtype, Annotation_Confidence, everything())
sheet5_t <- sheet5_t[order(as.numeric(sheet5_t$Cluster)), ]
write.table(sheet5_t, file.path(traj_dir, "Sheet5_T_Cells_Canonical_Marker_Matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

t_sub_map <- setNames(t_dict$T_Cell_Subtype, t_dict$Cluster)
t_conf_map <- setNames(t_dict$Annotation_Confidence, t_dict$Cluster)
t_obj$T_Cell_Subtype <- factor(
  unname(t_sub_map[as.character(t_obj$Harmony_Cluster)]),
  levels = c("Naive T cells", "Naive / Central Memory T cells", "Pre-activation T cells",
             "T-cell Early Transition", "CD8+ Effector/Exhausted T cells",
             "Cytotoxic CD8+ / GammaDelta-like T", "Regulatory T cells (Treg)", "Proliferating Cycling T cells")
)
t_obj$Subcluster_Confidence <- unname(t_conf_map[as.character(t_obj$Harmony_Cluster)])
saveRDS(t_obj, file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"))

pdf(file.path(plot_dir, "07_Tcells_Final_Annotated_UMAP.pdf"), width = 10, height = 7)
print(DimPlot(t_obj, reduction = "umap_harmony", group.by = "T_Cell_Subtype", label = TRUE, repel = TRUE, pt.size = 0.35) +
        ggtitle(sprintf("Annotated T-Cell Subsets in Pediatric B-ALL (n = %d Cells)", ncol(t_obj))) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5)))
dev.off()
rm(t_obj); gc()

# ==============================================================================
# 3. NK_CELLS (7 Re-Harmony Clusters -> Sheets 7 & 8)
# ==============================================================================
log_msg("3/3 Loading NK_Cells upstream marker & entropy tables + Seurat object...")
nk_obj <- readRDS(file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"))
nk_mat <- read.delim(file.path(plot_dir, "NK_Cells_7Clusters_Marker_Matrix.tsv"), stringsAsFactors = FALSE)
nk_ent <- read.delim(file.path(batch_dir, "NK_Cells_ReHarmony_Cluster_Entropy.tsv"), stringsAsFactors = FALSE)

nk_mat$Cluster <- as.character(nk_mat$Cluster)
nk_ent$Cluster <- as.character(nk_ent$Cluster)

nk_dict <- data.frame(
  Cluster = as.character(0:6),
  NK_Cell_Subtype = c(
    "Cytotoxic CD16+ NK cells",         # 0
    "Immature / Resting NK cells",      # 1
    "Regulatory NK cells (CD56bright)", # 2
    "Immature / Resting NK cells",      # 3
    "Low-Cytotoxic / B-Contact NK",     # 4
    "Cytotoxic CD16+ NK cells",         # 5
    "Minor Patient-Specific NK"         # 6
  ),
  Annotation_Confidence = c("High", "High", "High", "High", "Moderate", "High", "Ambiguous"),
  stringsAsFactors = FALSE
)

sheet7_nk <- nk_mat %>%
  left_join(nk_ent %>% select(Cluster, Max_Single_Patient_Pct, Norm_Shannon_Entropy), by = "Cluster") %>%
  left_join(nk_dict, by = "Cluster") %>%
  mutate(
    Data_Driven_Marker_Evidence = case_when(
      NK_Cell_Subtype == "Cytotoxic CD16+ NK cells" ~ sprintf("Mature cytolytic NK: GNLY=%.3f, NKG7=%.3f, GZMB=%.3f, FCGR3A=%.3f, KLRD1=%.3f, PRF1=%.3f.", GNLY, NKG7, GZMB, FCGR3A, KLRD1, PRF1),
      NK_Cell_Subtype == "Regulatory NK cells (CD56bright)" ~ sprintf("CD56bright regulatory NK: SELL=%.3f, XCL1=%.3f, XCL2=%.3f, IL7R=%.3f, GZMB=%.3f.", SELL, XCL1, XCL2, IL7R, GZMB),
      NK_Cell_Subtype == "Immature / Resting NK cells" ~ sprintf("Resting/immature NK: GNLY=%.3f, NKG7=%.3f, KLRD1=%.3f, IL7R=%.3f with absent GZMB=%.3f.", GNLY, NKG7, KLRD1, IL7R, GZMB),
      NK_Cell_Subtype == "Low-Cytotoxic / B-Contact NK" ~ sprintf("Low-cytotoxic NK with ambient B proximity: NKG7=%.3f, GNLY=%.3f, GZMB=%.3f, CD19=%.3f.", NKG7, GNLY, GZMB, CD19),
      TRUE ~ sprintf("Single-patient minor cluster (n=%d cells, %d patient): NKG7=%.3f, GNLY=%.3f.", N_Cells, N_Patients, NKG7, GNLY)
    )
  ) %>%
  select(
    Cluster, N_Cells, Share_Pct, N_Patients, Norm_Shannon_Entropy,
    Max_Single_Patient_Pct, NK_Cell_Subtype, Annotation_Confidence,
    G1_Pct, S_Pct, G2M_Pct, Data_Driven_Marker_Evidence
  )
sheet7_nk <- sheet7_nk[order(as.numeric(sheet7_nk$Cluster)), ]
write.table(sheet7_nk, file.path(traj_dir, "Sheet7_NK_Cells_7Clusters_Annotation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sheet8_nk <- nk_mat %>%
  left_join(nk_dict, by = "Cluster") %>%
  select(Cluster, NK_Cell_Subtype, Annotation_Confidence, everything())
sheet8_nk <- sheet8_nk[order(as.numeric(sheet8_nk$Cluster)), ]
write.table(sheet8_nk, file.path(traj_dir, "Sheet8_NK_Cells_Canonical_Marker_Matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

nk_sub_map <- setNames(nk_dict$NK_Cell_Subtype, nk_dict$Cluster)
nk_conf_map <- setNames(nk_dict$Annotation_Confidence, nk_dict$Cluster)
nk_obj$NK_Cell_Subtype <- factor(
  unname(nk_sub_map[as.character(nk_obj$Harmony_Cluster)]),
  levels = c("Cytotoxic CD16+ NK cells", "Regulatory NK cells (CD56bright)",
             "Immature / Resting NK cells", "Low-Cytotoxic / B-Contact NK", "Minor Patient-Specific NK")
)
nk_obj$Subcluster_Confidence <- unname(nk_conf_map[as.character(nk_obj$Harmony_Cluster)])
saveRDS(nk_obj, file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"))

pdf(file.path(plot_dir, "08_NKcells_Final_Annotated_UMAP.pdf"), width = 9.5, height = 6.5)
print(DimPlot(nk_obj, reduction = "umap_harmony", group.by = "NK_Cell_Subtype", label = TRUE, repel = TRUE, pt.size = 0.6) +
        ggtitle(sprintf("Annotated NK-Cell Subsets in Pediatric B-ALL (n = %d Cells)", ncol(nk_obj))) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5)))
dev.off()
rm(nk_obj); gc()

log_msg("Step 27A completed: B, T, NK annotations locked in .rds and Sheets 1, 2, 4, 5, 7, 8 exported!")
