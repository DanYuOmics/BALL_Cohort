#!/usr/bin/env Rscript
# Step 30 (code_nc44): Lock final B_Lineage Monocle3 trajectory (use_partition=TRUE + compact stem root C9/C17)
# - Computes multi-scale correlation metrics to address class imbalance across developmental stages:
#   (1) Cell-level Spearman rho (non-cycling)
#   (2) Stage-balanced equal-n (2,500 cells/stage) Spearman rho
#   (3) Cluster-median Spearman rho (across non-cycling B-lineage clusters)
#   (4) Stage-median Spearman rho (across the 4 linear maturation stages)
# - Exports Sheet3_B_Lineage_Trajectory_Summary.tsv, CellLevel SourceData CSV, and Trajectory PDF

suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(dplyr)
  library(ggplot2)
  library(ggridges)
  library(patchwork)
  library(Matrix)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
traj_dir <- file.path(base_dir, "scRNA_Lineage_Trajectory_Audit")

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

log_msg("1/2 Locking final B_Lineage Monocle3 trajectory with multi-scale correlation metrics...")
b_prev <- read.csv(file.path(traj_dir, "B_Lineage_Monocle3_CellLevel_SourceData.csv"), stringsAsFactors = FALSE)
b_obj <- readRDS(file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))
b_sub <- subset(b_obj, cells = b_prev$Cell_ID)
rm(b_obj); gc()

rna_assay <- b_sub[["RNA"]]
count_layers <- Layers(rna_assay, search = "counts")
gene_lists <- lapply(count_layers, function(l) rownames(LayerData(b_sub, assay = "RNA", layer = l)))
common_genes <- Reduce(intersect, gene_lists)
counts_mat <- do.call(cbind, lapply(count_layers, function(l) LayerData(b_sub, assay = "RNA", layer = l)[common_genes, , drop = FALSE]))
colnames(counts_mat) <- colnames(b_sub)

hvgs <- intersect(VariableFeatures(b_sub), rownames(counts_mat))
if (length(hvgs) == 0) {
  b_sub <- FindVariableFeatures(b_sub, nfeatures = 2000, verbose = FALSE)
  hvgs <- intersect(VariableFeatures(b_sub), rownames(counts_mat))
}

cds_b <- new_cell_data_set(
  expression_data = counts_mat[hvgs, , drop = FALSE],
  cell_metadata = b_sub@meta.data,
  gene_metadata = data.frame(gene_short_name = hvgs, row.names = hvgs)
)
reducedDims(cds_b)$PCA <- Embeddings(b_sub, reduction = "harmony")
reducedDims(cds_b)$UMAP <- Embeddings(b_sub, reduction = "umap_harmony")

set.seed(42)
cds_b <- cluster_cells(cds_b, reduction_method = "UMAP", verbose = FALSE)
part_vec <- as.character(partitions(cds_b))
cds_b <- learn_graph(cds_b, use_partition = TRUE, close_loop = FALSE, verbose = FALSE)

cmeta_b <- as.data.frame(colData(cds_b))
cmeta_b$Partition <- part_vec
main_part <- names(which.max(table(cmeta_b$Partition)))

stem_pool <- cmeta_b$B_Maturation_Score[cmeta_b$Partition == main_part & as.character(cmeta_b$Harmony_Cluster) %in% c("9", "17")]
strict_roots <- rownames(cmeta_b)[
  cmeta_b$Partition == main_part &
  as.character(cmeta_b$Harmony_Cluster) %in% c("9", "17") &
  cmeta_b$B_Maturation_Score <= quantile(stem_pool, 0.20, na.rm = TRUE)
]

cds_b <- order_cells(cds_b, root_cells = strict_roots)
pt_b <- as.numeric(monocle3::pseudotime(cds_b))
pt_b[!is.finite(pt_b)] <- NA_real_

b_traj_df <- cmeta_b %>%
  mutate(
    Cell_ID = rownames(cmeta_b),
    Pseudotime = pt_b,
    UMAP_1 = reducedDims(cds_b)$UMAP[, 1],
    UMAP_2 = reducedDims(cds_b)$UMAP[, 2]
  ) %>%
  filter(Partition == main_part & !is.na(Pseudotime))

b_stage_levels <- c("HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Mature_B", "Cycling_BALL_Blast")
b_traj_df$B_Lineage_Stage <- factor(as.character(b_traj_df$B_Lineage_Stage), levels = b_stage_levels)

# Multi-scale correlation audit (solving stage size imbalance)
noncyc_df <- b_traj_df %>% filter(B_Lineage_Stage != "Cycling_BALL_Blast")

# Scale 1: Cell-level non-cycling
cor_cell <- cor.test(noncyc_df$Pseudotime, noncyc_df$B_Maturation_Score, method = "spearman", exact = FALSE)

# Scale 2: Stage-balanced equal-n subsampling (2,500 cells per linear stage)
set.seed(42)
bal_df <- noncyc_df %>%
  group_by(B_Lineage_Stage) %>%
  slice_sample(n = 2500) %>%
  ungroup()
cor_bal <- cor.test(bal_df$Pseudotime, bal_df$B_Maturation_Score, method = "spearman", exact = FALSE)

# Scale 3: Cluster-median level (across non-cycling B-lineage clusters with >= 20 sampled cells)
clust_med_df <- noncyc_df %>%
  group_by(Harmony_Cluster) %>%
  filter(n() >= 20) %>%
  summarise(
    Med_PT = median(Pseudotime, na.rm = TRUE),
    Med_Score = median(B_Maturation_Score, na.rm = TRUE),
    .groups = "drop"
  )
cor_clust <- cor.test(clust_med_df$Med_PT, clust_med_df$Med_Score, method = "spearman", exact = FALSE)

# Scale 4: Stage-median level (across the 4 linear maturation stages)
stage_med_df <- noncyc_df %>%
  group_by(B_Lineage_Stage) %>%
  summarise(
    Med_PT = median(Pseudotime, na.rm = TRUE),
    Med_Score = median(B_Maturation_Score, na.rm = TRUE),
    .groups = "drop"
  )
cor_stage <- cor.test(stage_med_df$Med_PT, stage_med_df$Med_Score, method = "spearman", exact = FALSE)

linear_b_map <- c("HSC-like_Blast" = 1L, "Pro-B_Blast" = 2L, "Pre-B_Blast" = 3L, "Mature_B" = 4L, "Cycling_BALL_Blast" = NA_integer_)

sheet3_b <- b_traj_df %>%
  group_by(B_Lineage_Stage) %>%
  summarise(
    Trajectory_Cells_Sampled = n(),
    Share_Pct = round(100 * n() / nrow(b_traj_df), 2),
    N_Patients = n_distinct(orig.ident),
    Pseudotime_Mean = round(mean(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_SD = round(sd(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_Median = round(median(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_IQR = round(IQR(Pseudotime, na.rm = TRUE), 3),
    Maturation_Score_Mean = round(mean(B_Maturation_Score, na.rm = TRUE), 4),
    Maturation_Score_Median = round(median(B_Maturation_Score, na.rm = TRUE), 4),
    S_Phase_Pct = round(100 * mean(Phase == "S", na.rm = TRUE), 1),
    G2M_Phase_Pct = round(100 * mean(Phase == "G2M", na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  mutate(
    Developmental_Order = unname(linear_b_map[as.character(B_Lineage_Stage)]),
    State_Axis = ifelse(is.na(Developmental_Order), "Orthogonal_Proliferative_State", "Linear_Maturation_Continuum"),
    Root_Anchor_State = "HSC-like_Blast (Compact Stem Clusters 9 & 17)",
    Cell_NonCyc_Spearman_Rho = round(as.numeric(cor_cell$estimate), 4),
    Cell_NonCyc_Spearman_P = signif(cor_cell$p.value, 4),
    StageBalanced_Spearman_Rho = round(as.numeric(cor_bal$estimate), 4),
    StageBalanced_Spearman_P = signif(cor_bal$p.value, 4),
    ClusterMedian_Spearman_Rho = round(as.numeric(cor_clust$estimate), 4),
    ClusterMedian_Spearman_P = signif(cor_clust$p.value, 4),
    StageMedian_Spearman_Rho = round(as.numeric(cor_stage$estimate), 4),
    StageMedian_Spearman_P = signif(cor_stage$p.value, 4)
  ) %>%
  select(Developmental_Order, State_Axis, B_Lineage_Stage, Root_Anchor_State, everything())

write.table(sheet3_b, file.path(traj_dir, "Sheet3_B_Lineage_Trajectory_Summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(b_traj_df %>% select(Cell_ID, orig.ident, Clinical_Subtype, Harmony_Cluster, B_Lineage_Stage, B_Maturation_Score, Pseudotime, UMAP_1, UMAP_2),
          file.path(traj_dir, "B_Lineage_Monocle3_CellLevel_SourceData.csv"), row.names = FALSE)

p_b1 <- ggplot(b_traj_df, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 0.25, alpha = 0.55) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic() +
  labs(
    title = "B-Lineage Monocle3 Pseudotime (Root: Compact HSC-like Clusters 9 & 17)",
    subtitle = sprintf("Balanced-Stage rho = %.4f (p = %.4g) | Cluster-Median rho = %.4f | Stage-Median rho = %.2f",
                       as.numeric(cor_bal$estimate), cor_bal$p.value,
                       as.numeric(cor_clust$estimate), as.numeric(cor_stage$estimate))
  )

p_b2 <- ggplot(b_traj_df, aes(x = Pseudotime, y = B_Lineage_Stage, fill = B_Lineage_Stage)) +
  geom_density_ridges(alpha = 0.75, scale = 1.2) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "B-Lineage Pseudotime Across Maturation Continuum & Orthogonal Cycling State",
       x = "Monocle3 Pseudotime", y = "")

pdf(file.path(traj_dir, "01_B_Lineage_Monocle3_Trajectory_and_Maturation.pdf"), width = 15, height = 6.5)
print(p_b1 + p_b2)
dev.off()

print(as.data.frame(sheet3_b))
log_msg("2/2 Final B_Lineage trajectory & multi-scale metrics saved!")
