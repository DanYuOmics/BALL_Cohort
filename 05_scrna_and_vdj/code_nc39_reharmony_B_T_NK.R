#!/usr/bin/env Rscript
# Step 25 (code_nc39): Subset-Specific Re-Harmony Integration for B_Lineage, T_Cells, and NK_Cells
# - Runs Harmony on subset-specific PCA embeddings to align shared developmental & functional states across 52 patients
# - Computes post-Harmony Normalized Patient Shannon Entropy to verify batch correction efficacy
# - Generates side-by-side Unintegrated vs Re-Harmony UMAP comparison PDFs and updates subset .rds files

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
audit_out_dir <- file.path(base_dir, "scRNA_Subset_Batch_Audit")

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

calc_cluster_entropy <- function(cluster_vec, patient_vec) {
  df <- data.frame(Cluster = as.character(cluster_vec), Patient = as.character(patient_vec), stringsAsFactors = FALSE)
  total_patients <- length(unique(df$Patient))
  log_max <- log(max(total_patients, 2))
  df %>%
    group_by(Cluster) %>%
    summarise(
      N_Cells = n(),
      N_Patients_Present = n_distinct(Patient),
      Max_Single_Patient_Pct = round(100 * max(table(Patient)) / n(), 2),
      Norm_Shannon_Entropy = {
        p <- as.numeric(table(Patient)) / n()
        round(-sum(p * log(p)) / log_max, 4)
      },
      .groups = "drop"
    )
}

reharmony_spec <- list(
  list(
    name = "B_Lineage",
    rds_file = file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"),
    npcs = 30,
    theta = 1.5,
    lambda = 1.0,
    res = 0.8,
    pdf_file = file.path(audit_out_dir, "04_B_Lineage_ReHarmony_Comparison.pdf")
  ),
  list(
    name = "T_Cells",
    rds_file = file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"),
    npcs = 25,
    theta = 1.5,
    lambda = 1.0,
    res = 0.6,
    pdf_file = file.path(audit_out_dir, "05_T_Cells_ReHarmony_Comparison.pdf")
  ),
  list(
    name = "NK_Cells",
    rds_file = file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"),
    npcs = 15,
    theta = 1.0,
    lambda = 1.0,
    res = 0.4,
    pdf_file = file.path(audit_out_dir, "06_NK_Cells_ReHarmony_Comparison.pdf")
  )
)

comp_rows <- list()

for (sp in reharmony_spec) {
  sname <- sp$name
  log_msg(sprintf("================ Re-Harmony Integration: %s ================", sname))
  sub_obj <- readRDS(sp$rds_file)
  DefaultAssay(sub_obj) <- "RNA"

  # Run Harmony on subset-specific PCA
  log_msg(sprintf("[%s] Running RunHarmony (dims=1:%d, theta=%.1f, lambda=%.1f)...",
                  sname, sp$npcs, sp$theta, sp$lambda))
  sub_obj <- RunHarmony(
    object = sub_obj,
    group.by.vars = "orig.ident",
    reduction.use = "pca",
    dims.use = 1:sp$npcs,
    theta = sp$theta,
    lambda = sp$lambda,
    reduction.save = "harmony",
    verbose = FALSE
  )

  # Clustering and UMAP on Re-Harmony embedding
  log_msg(sprintf("[%s] Running FindNeighbors, FindClusters (res=%.1f), and RunUMAP on harmony...", sname, sp$res))
  sub_obj <- FindNeighbors(sub_obj, reduction = "harmony", dims = 1:sp$npcs, verbose = FALSE)
  sub_obj <- FindClusters(sub_obj, resolution = sp$res, verbose = FALSE)
  sub_obj$Harmony_Cluster <- Idents(sub_obj)
  sub_obj <- RunUMAP(sub_obj, reduction = "harmony", dims = 1:sp$npcs, reduction.name = "umap_harmony", verbose = FALSE)

  # Compute pre- vs post-Harmony entropy metrics
  ent_pre <- calc_cluster_entropy(sub_obj$Unintegrated_Cluster, sub_obj$orig.ident)
  ent_post <- calc_cluster_entropy(sub_obj$Harmony_Cluster, sub_obj$orig.ident)
  ent_post$Subset <- sname
  write.table(ent_post, file.path(audit_out_dir, sprintf("%s_ReHarmony_Cluster_Entropy.tsv", sname)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  comp_rows[[sname]] <- data.frame(
    Subset = sname,
    Total_Cells = ncol(sub_obj),
    Pre_Harmony_Clusters = nrow(ent_pre),
    Post_Harmony_Clusters = nrow(ent_post),
    Pre_Median_Entropy = round(median(ent_pre$Norm_Shannon_Entropy), 4),
    Post_Median_Entropy = round(median(ent_post$Norm_Shannon_Entropy), 4),
    Pre_Dom70_Clusters_Pct = round(100 * mean(ent_pre$Max_Single_Patient_Pct > 70), 1),
    Post_Dom70_Clusters_Pct = round(100 * mean(ent_post$Max_Single_Patient_Pct > 70), 1),
    stringsAsFactors = FALSE
  )

  # Generate 4-panel before/after comparison PDF
  p_pre_pt <- DimPlot(sub_obj, reduction = "umap_unintegrated", group.by = "orig.ident", raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s Pre-Harmony by Patient (Entropy=%.3f)", sname, median(ent_pre$Norm_Shannon_Entropy))) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11))

  p_post_pt <- DimPlot(sub_obj, reduction = "umap_harmony", group.by = "orig.ident", raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s Post-Harmony by Patient (Entropy=%.3f)", sname, median(ent_post$Norm_Shannon_Entropy))) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11))

  p_post_cl <- DimPlot(sub_obj, reduction = "umap_harmony", group.by = "Harmony_Cluster",
                       label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s Post-Harmony Clusters (k=%d)", sname, nrow(ent_post))) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11))

  group_bio <- ifelse(sname == "B_Lineage", "Clinical_Subtype", "Functional_Cell_State")
  p_post_bio <- DimPlot(sub_obj, reduction = "umap_harmony", group.by = group_bio,
                        label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s Post-Harmony by %s", sname, group_bio)) +
    theme(plot.title = element_text(face = "bold", size = 11))

  pdf(sp$pdf_file, width = 16, height = 12)
  print((p_pre_pt + p_post_pt) / (p_post_cl + p_post_bio))
  dev.off()

  log_msg(sprintf("[%s] Updating subset Seurat object with harmony & umap_harmony -> %s", sname, sp$rds_file))
  saveRDS(sub_obj, sp$rds_file)
  rm(sub_obj); gc()
}

summary_comp <- bind_rows(comp_rows)
write.table(summary_comp, file.path(audit_out_dir, "Subset_Pre_vs_Post_ReHarmony_Metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n================ PRE- VS POST-REHARMONY MIXING SUMMARY ================\n")
print(as.data.frame(summary_comp))
log_msg("Step 25 Re-Harmony integration completed successfully!")
