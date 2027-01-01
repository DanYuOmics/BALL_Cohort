#!/usr/bin/env Rscript
# Step 28 (code_nc42_fix_and_finish): Decouple Orthogonal Proliferative/Branch States from Linear Maturation Order
# - B_Lineage: Linear Developmental_Order 1..4 (HSC-like -> Pro-B -> Pre-B -> Mature_B); Cycling_BALL_Blast = Orthogonal (NA)
# - T_Cells: Linear Developmental_Order 1..6 (Naive -> Effector/Cytotoxic); Treg & Cycling T = Orthogonal/Branch (NA)
# - NK_Cells: Linear Developmental_Order 1..4 (Immature/Resting -> CD56bright -> Low-Cytotoxic -> Cytotoxic CD16+)
# - Exports clean Sheets 3, 6, 9 TSVs and trajectory PDFs (zero hardcoded p-values)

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

# ==============================================================================
# 1. B_LINEAGE: Refresh Sheet 3 & Plot from Pre-computed Source Data (Decouple Cycling)
# ==============================================================================
log_msg("1/3 Updating B_Lineage Sheet 3 & Trajectory PDF (Cycling decoupled as orthogonal state)...")
b_traj_df <- read.csv(file.path(traj_dir, "B_Lineage_Monocle3_CellLevel_SourceData.csv"), stringsAsFactors = FALSE)
b_pat_traj <- read.delim(file.path(traj_dir, "B_Lineage_PatientLevel_Pseudotime_Clinical.tsv"), stringsAsFactors = FALSE)
b_obj <- readRDS(file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))

# Attach real Phase from b_obj metadata
phase_map <- setNames(as.character(b_obj$Phase), colnames(b_obj))
b_traj_df$Phase <- unname(phase_map[b_traj_df$Cell_ID])
rm(b_obj); gc()

b_stage_levels <- c("HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Mature_B", "Cycling_BALL_Blast")
b_traj_df$B_Lineage_Stage <- factor(b_traj_df$B_Lineage_Stage, levels = b_stage_levels)

cor_b <- cor.test(b_traj_df$Pseudotime, b_traj_df$B_Maturation_Score, method = "spearman", exact = FALSE)
cor_b_noncyc <- cor.test(
  b_traj_df$Pseudotime[b_traj_df$B_Lineage_Stage != "Cycling_BALL_Blast"],
  b_traj_df$B_Maturation_Score[b_traj_df$B_Lineage_Stage != "Cycling_BALL_Blast"],
  method = "spearman", exact = FALSE
)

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
    Root_Anchor_State = "HSC-like_Blast",
    Spearman_Rho_NonCycling = round(as.numeric(cor_b_noncyc$estimate), 4),
    Spearman_P_NonCycling = signif(cor_b_noncyc$p.value, 4)
  ) %>%
  select(Developmental_Order, State_Axis, B_Lineage_Stage, Root_Anchor_State, everything())

write.table(sheet3_b, file.path(traj_dir, "Sheet3_B_Lineage_Trajectory_Summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

b_rel_df <- b_pat_traj %>% filter(!is.na(Relapse_Status) & !(as.character(Relapse_Status) %in% c("", "NA", "Unknown")))
rel_levels <- unique(as.character(b_rel_df$Relapse_Status))
if (length(rel_levels) == 2) {
  w_b <- wilcox.test(Median_B_Pseudotime ~ Relapse_Status, data = b_rel_df)
  p_b_text <- sprintf("Patient (%s vs %s, n=%d) Wilcoxon p = %.4g | Non-cycling Spearman rho = %.4f",
                      rel_levels[1], rel_levels[2], nrow(b_rel_df), w_b$p.value, as.numeric(cor_b_noncyc$estimate))
} else {
  p_b_text <- sprintf("52-Patient Cohort | Non-cycling Spearman rho vs Maturation Score = %.4f (p = %.4g)",
                      as.numeric(cor_b_noncyc$estimate), cor_b_noncyc$p.value)
}

p_b1 <- ggplot(b_traj_df, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 0.25, alpha = 0.55) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic() +
  labs(title = "B-Lineage Monocle3 Pseudotime (Root: HSC-like_Blast)", subtitle = p_b_text)

p_b2 <- ggplot(b_traj_df, aes(x = Pseudotime, y = B_Lineage_Stage, fill = B_Lineage_Stage)) +
  geom_density_ridges(alpha = 0.75, scale = 1.2) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Pseudotime Across Maturation Continuum & Orthogonal Cycling State", x = "Monocle3 Pseudotime", y = "")

pdf(file.path(traj_dir, "01_B_Lineage_Monocle3_Trajectory_and_Maturation.pdf"), width = 15, height = 6.5)
print(p_b1 + p_b2)
dev.off()

# Helpers for T_Cells & NK_Cells
calc_maturation_score <- function(obj, early_genes, late_genes) {
  mat <- LayerData(obj, assay = "RNA", layer = "data")
  eg <- intersect(early_genes, rownames(mat))
  lg <- intersect(late_genes, rownames(mat))
  early_mean <- if (length(eg) == 1) as.numeric(mat[eg, ]) else Matrix::colMeans(mat[eg, , drop = FALSE])
  late_mean  <- if (length(lg) == 1) as.numeric(mat[lg, ]) else Matrix::colMeans(mat[lg, , drop = FALSE])
  raw_diff <- late_mean - early_mean
  q01 <- as.numeric(quantile(raw_diff, 0.01, na.rm = TRUE))
  q99 <- as.numeric(quantile(raw_diff, 0.99, na.rm = TRUE))
  scaled <- (raw_diff - q01) / max(q99 - q01, 1e-6)
  pmin(pmax(scaled, 0), 1)
}

run_lineage_monocle3 <- function(obj, state_col, root_state_label, score_col) {
  set.seed(42)
  rna_assay <- obj[["RNA"]]
  count_layers <- Layers(rna_assay, search = "counts")
  if (length(count_layers) > 1) {
    gene_lists <- lapply(count_layers, function(l) rownames(LayerData(obj, assay = "RNA", layer = l)))
    common_genes <- Reduce(intersect, gene_lists)
    c_list <- lapply(count_layers, function(l) LayerData(obj, assay = "RNA", layer = l)[common_genes, , drop = FALSE])
    counts_mat <- do.call(cbind, c_list)
    colnames(counts_mat) <- colnames(obj)
  } else {
    counts_mat <- LayerData(obj, assay = "RNA", layer = count_layers[1])
  }

  hvgs <- intersect(VariableFeatures(obj), rownames(counts_mat))
  if (length(hvgs) == 0) {
    obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
    hvgs <- intersect(VariableFeatures(obj), rownames(counts_mat))
  }

  gene_meta <- data.frame(gene_short_name = hvgs, row.names = hvgs)
  cds <- new_cell_data_set(
    expression_data = counts_mat[hvgs, , drop = FALSE],
    cell_metadata = obj@meta.data,
    gene_metadata = gene_meta
  )

  reducedDims(cds)$PCA <- Embeddings(obj, reduction = "harmony")
  reducedDims(cds)$UMAP <- Embeddings(obj, reduction = "umap_harmony")

  cds <- cluster_cells(cds, reduction_method = "UMAP", verbose = FALSE)
  cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE, verbose = FALSE)

  cmeta <- as.data.frame(colData(cds))
  root_candidates <- rownames(cmeta)[as.character(cmeta[[state_col]]) == root_state_label]
  cand_scores <- cmeta[root_candidates, score_col]
  cutoff <- quantile(cand_scores, 0.15, na.rm = TRUE)
  root_cells <- root_candidates[cand_scores <= cutoff]
  if (length(root_cells) == 0) root_cells <- root_candidates

  cds <- order_cells(cds, root_cells = root_cells)
  pt <- as.numeric(monocle3::pseudotime(cds))
  pt[!is.finite(pt)] <- NA_real_
  colData(cds)$Pseudotime <- pt
  return(cds)
}

# ==============================================================================
# 2. T_CELLS (Sheet 6: Linear 1..6 + Orthogonal/Branch Treg & Cycling)
# ==============================================================================
log_msg("2/3 Running T_Cells differentiation scoring & Monocle3 trajectory (Naive T cells root)...")
t_obj <- readRDS(file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"))
DefaultAssay(t_obj) <- "RNA"

t_obj$T_Differentiation_Score <- calc_maturation_score(
  t_obj,
  early_genes = c("TCF7", "CCR7", "LEF1", "IL7R"),
  late_genes  = c("GZMB", "GNLY", "PRF1", "NKG7", "GZMK", "PDCD1", "TIGIT", "TOX")
)

t_levels <- c(
  "Naive T cells", "Naive / Central Memory T cells", "Pre-activation T cells",
  "T-cell Early Transition", "CD8+ Effector/Exhausted T cells",
  "Cytotoxic CD8+ / GammaDelta-like T", "Regulatory T cells (Treg)", "Proliferating Cycling T cells"
)
t_obj$T_Cell_Subtype <- factor(as.character(t_obj$T_Cell_Subtype), levels = t_levels)

cds_t <- run_lineage_monocle3(t_obj, "T_Cell_Subtype", "Naive T cells", "T_Differentiation_Score")
t_traj_df <- as.data.frame(colData(cds_t)) %>%
  mutate(
    Cell_ID = rownames(colData(cds_t)),
    UMAP_1 = reducedDims(cds_t)$UMAP[, 1],
    UMAP_2 = reducedDims(cds_t)$UMAP[, 2]
  ) %>%
  filter(!is.na(Pseudotime))

cor_t <- cor.test(t_traj_df$Pseudotime, t_traj_df$T_Differentiation_Score, method = "spearman", exact = FALSE)
linear_t_map <- c(
  "Naive T cells" = 1L,
  "Naive / Central Memory T cells" = 2L,
  "Pre-activation T cells" = 3L,
  "T-cell Early Transition" = 4L,
  "CD8+ Effector/Exhausted T cells" = 5L,
  "Cytotoxic CD8+ / GammaDelta-like T" = 6L,
  "Regulatory T cells (Treg)" = NA_integer_,
  "Proliferating Cycling T cells" = NA_integer_
)

sheet6_t <- t_traj_df %>%
  group_by(T_Cell_Subtype) %>%
  summarise(
    Trajectory_Cells = n(),
    Share_Pct = round(100 * n() / nrow(t_traj_df), 2),
    N_Patients = n_distinct(orig.ident),
    Pseudotime_Mean = round(mean(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_SD = round(sd(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_Median = round(median(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_IQR = round(IQR(Pseudotime, na.rm = TRUE), 3),
    Differentiation_Score_Mean = round(mean(T_Differentiation_Score, na.rm = TRUE), 4),
    Differentiation_Score_Median = round(median(T_Differentiation_Score, na.rm = TRUE), 4),
    S_Phase_Pct = round(100 * mean(Phase == "S"), 1),
    G2M_Phase_Pct = round(100 * mean(Phase == "G2M"), 1),
    .groups = "drop"
  ) %>%
  mutate(
    Developmental_Order = unname(linear_t_map[as.character(T_Cell_Subtype)]),
    State_Axis = case_when(
      T_Cell_Subtype == "Proliferating Cycling T cells" ~ "Orthogonal_Proliferative_State",
      T_Cell_Subtype == "Regulatory T cells (Treg)" ~ "Specialized_Regulatory_Lineage",
      TRUE ~ "Linear_Activation_Effector_Axis"
    ),
    Root_Anchor_State = "Naive T cells",
    Spearman_Rho_vs_DiffScore = round(as.numeric(cor_t$estimate), 4),
    Spearman_P_Value = signif(cor_t$p.value, 4)
  ) %>%
  select(Developmental_Order, State_Axis, T_Cell_Subtype, Root_Anchor_State, everything())

write.table(sheet6_t, file.path(traj_dir, "Sheet6_T_Lineage_Trajectory_Summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(t_traj_df %>% select(Cell_ID, orig.ident, T_Cell_Subtype, T_Differentiation_Score, Pseudotime, UMAP_1, UMAP_2),
          file.path(traj_dir, "T_Cells_Monocle3_CellLevel_SourceData.csv"), row.names = FALSE)

t_obj$Pseudotime <- t_traj_df[colnames(t_obj), "Pseudotime"]
saveRDS(t_obj, file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"))

p_t1 <- ggplot(t_traj_df, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic() +
  labs(title = "T-Cell Monocle3 Pseudotime (Root: Naive T cells)",
       subtitle = sprintf("Cell-level Spearman rho vs Differentiation Score = %.4f (p = %.4g)",
                          as.numeric(cor_t$estimate), cor_t$p.value))

p_t2 <- ggplot(t_traj_df, aes(x = Pseudotime, y = T_Cell_Subtype, fill = T_Cell_Subtype)) +
  geom_density_ridges(alpha = 0.75, scale = 1.2) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "T-Cell Pseudotime Across Functional & Orthogonal States", x = "Monocle3 Pseudotime", y = "")

pdf(file.path(traj_dir, "02_T_Cells_Monocle3_Trajectory_and_Differentiation.pdf"), width = 15, height = 6.5)
print(p_t1 + p_t2)
dev.off()
rm(t_obj, cds_t); gc()

# ==============================================================================
# 3. NK_CELLS (Sheet 9: Linear 1..4 Cytotoxic Maturation Axis)
# ==============================================================================
log_msg("3/3 Running NK_Cells maturation scoring & Monocle3 trajectory (Immature / Resting NK root)...")
nk_obj <- readRDS(file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"))
DefaultAssay(nk_obj) <- "RNA"

nk_obj$NK_Cytotoxic_Score <- calc_maturation_score(
  nk_obj,
  early_genes = c("IL7R", "SELL", "XCL1", "XCL2"),
  late_genes  = c("FCGR3A", "GZMB", "PRF1", "KLRF1", "GNLY", "NKG7")
)

nk_clean <- subset(nk_obj, subset = NK_Cell_Subtype != "Minor Patient-Specific NK")
nk_clean$NK_Cell_Subtype <- factor(
  as.character(nk_clean$NK_Cell_Subtype),
  levels = c("Immature / Resting NK cells", "Regulatory NK cells (CD56bright)",
             "Low-Cytotoxic / B-Contact NK", "Cytotoxic CD16+ NK cells")
)

cds_nk <- run_lineage_monocle3(nk_clean, "NK_Cell_Subtype", "Immature / Resting NK cells", "NK_Cytotoxic_Score")
nk_traj_df <- as.data.frame(colData(cds_nk)) %>%
  mutate(
    Cell_ID = rownames(colData(cds_nk)),
    UMAP_1 = reducedDims(cds_nk)$UMAP[, 1],
    UMAP_2 = reducedDims(cds_nk)$UMAP[, 2]
  ) %>%
  filter(!is.na(Pseudotime))

cor_nk <- cor.test(nk_traj_df$Pseudotime, nk_traj_df$NK_Cytotoxic_Score, method = "spearman", exact = FALSE)

sheet9_nk <- nk_traj_df %>%
  group_by(NK_Cell_Subtype) %>%
  summarise(
    Trajectory_Cells = n(),
    Share_Pct = round(100 * n() / nrow(nk_traj_df), 2),
    N_Patients = n_distinct(orig.ident),
    Pseudotime_Mean = round(mean(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_SD = round(sd(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_Median = round(median(Pseudotime, na.rm = TRUE), 3),
    Pseudotime_IQR = round(IQR(Pseudotime, na.rm = TRUE), 3),
    Cytotoxic_Score_Mean = round(mean(NK_Cytotoxic_Score, na.rm = TRUE), 4),
    Cytotoxic_Score_Median = round(median(NK_Cytotoxic_Score, na.rm = TRUE), 4),
    S_Phase_Pct = round(100 * mean(Phase == "S"), 1),
    G2M_Phase_Pct = round(100 * mean(Phase == "G2M"), 1),
    .groups = "drop"
  ) %>%
  mutate(
    Developmental_Order = as.integer(NK_Cell_Subtype),
    State_Axis = "Linear_Cytolytic_Maturation_Axis",
    Root_Anchor_State = "Immature / Resting NK cells",
    Spearman_Rho_vs_CytotoxicScore = round(as.numeric(cor_nk$estimate), 4),
    Spearman_P_Value = signif(cor_nk$p.value, 4)
  ) %>%
  select(Developmental_Order, State_Axis, NK_Cell_Subtype, Root_Anchor_State, everything())

write.table(sheet9_nk, file.path(traj_dir, "Sheet9_NK_Lineage_Trajectory_Summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(nk_traj_df %>% select(Cell_ID, orig.ident, NK_Cell_Subtype, NK_Cytotoxic_Score, Pseudotime, UMAP_1, UMAP_2),
          file.path(traj_dir, "NK_Cells_Monocle3_CellLevel_SourceData.csv"), row.names = FALSE)

nk_obj$Pseudotime <- nk_traj_df[colnames(nk_obj), "Pseudotime"]
saveRDS(nk_obj, file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"))

p_nk1 <- ggplot(nk_traj_df, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 0.7, alpha = 0.75) +
  scale_color_viridis_c(option = "plasma") +
  theme_classic() +
  labs(title = "NK-Cell Monocle3 Pseudotime (Root: Immature / Resting NK)",
       subtitle = sprintf("Cell-level Spearman rho vs Cytotoxic Score = %.4f (p = %.4g)",
                          as.numeric(cor_nk$estimate), cor_nk$p.value))

p_nk2 <- ggplot(nk_traj_df, aes(x = Pseudotime, y = NK_Cell_Subtype, fill = NK_Cell_Subtype)) +
  geom_density_ridges(alpha = 0.75, scale = 1.2) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "NK-Cell Pseudotime Distribution Across Functional States", x = "Monocle3 Pseudotime", y = "")

pdf(file.path(traj_dir, "03_NK_Cells_Monocle3_Trajectory_and_Maturation.pdf"), width = 15, height = 6.5)
print(p_nk1 + p_nk2)
dev.off()

cat("\n================ SHEET 3: B_LINEAGE TRAJECTORY SUMMARY ================\n")
print(as.data.frame(sheet3_b))
cat("\n================ SHEET 6: T_LINEAGE TRAJECTORY SUMMARY ================\n")
print(as.data.frame(sheet6_t))
cat("\n================ SHEET 9: NK_LINEAGE TRAJECTORY SUMMARY ================\n")
print(as.data.frame(sheet9_nk))
log_msg("All 3 trajectory summaries & PDFs completed successfully!")
