#!/usr/bin/env Rscript
# Step 24 (code_nc38): Extract Clean B, T, NK Subsets & Audit Batch Effects (UMAP by Patient + Entropy Metrics)
# - Ensures BALL_scRNA_B_Lineage_52patients.rds, BALL_scRNA_T_Cells_52patients.rds, BALL_scRNA_NK_Cells_52patients.rds are saved
# - Recomputes subset-specific HVGs, PCA, and Unintegrated UMAP (RNA assay) to expose true local batch vs biological structure
# - Computes Normalized Patient Shannon Entropy & Single-Patient Dominance (>70%) per cluster to guide re-Harmony decision

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readxl)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
clean_rds <- file.path(base_dir, "BALL_scRNA_clean_global_52patients.rds")
clin_path <- file.path(base_dir, "clinical data perfect 202061119.xlsx")
audit_out_dir <- file.path(base_dir, "scRNA_Subset_Batch_Audit")
dir.create(audit_out_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

# Helper: compute normalized Shannon entropy across patients for each cluster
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

log_msg("Loading clinical subtype metadata...")
clin <- read_excel(clin_path, sheet = "Clinical_metadata") %>%
  select(Patient_ID, Subtype = `WHO-HAEM5/ICC`, Relapse_Status)
subtype_map <- setNames(clin$Subtype, clin$Patient_ID)

log_msg("Loading annotated clean global Seurat object...")
global_obj <- readRDS(clean_rds)
DefaultAssay(global_obj) <- "RNA"
global_obj$Clinical_Subtype <- unname(subtype_map[as.character(global_obj$orig.ident)])

# Define the 3 target compartments
subsets_spec <- list(
  list(
    name = "B_Lineage",
    lineage = "B_Lineage",
    rds_file = file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"),
    npcs = 30,
    res = 0.6,
    pdf_file = file.path(audit_out_dir, "01_B_Lineage_Unintegrated_Batch_Audit.pdf")
  ),
  list(
    name = "T_Cells",
    lineage = "T_Cells",
    rds_file = file.path(base_dir, "BALL_scRNA_T_Cells_52patients.rds"),
    npcs = 25,
    res = 0.5,
    pdf_file = file.path(audit_out_dir, "02_T_Cells_Unintegrated_Batch_Audit.pdf")
  ),
  list(
    name = "NK_Cells",
    lineage = "NK_Cells",
    rds_file = file.path(base_dir, "BALL_scRNA_NK_Cells_52patients.rds"),
    npcs = 15,
    res = 0.4,
    pdf_file = file.path(audit_out_dir, "03_NK_Cells_Unintegrated_Batch_Audit.pdf")
  )
)

summary_rows <- list()

for (sp in subsets_spec) {
  sname <- sp$name
  log_msg(sprintf("================ Processing Subset: %s ================", sname))

  if (sname == "B_Lineage" && file.exists(sp$rds_file)) {
    log_msg("Loading existing BALL_scRNA_B_Lineage_52patients.rds...")
    sub_obj <- readRDS(sp$rds_file)
    DefaultAssay(sub_obj) <- "RNA"
    if ("integrated" %in% Assays(sub_obj)) {
      sub_obj[["integrated"]] <- NULL
    }
    sub_obj$Clinical_Subtype <- unname(subtype_map[as.character(sub_obj$orig.ident)])
  } else {
    sub_obj <- subset(global_obj, subset = Major_Lineage == sp$lineage)
    DefaultAssay(sub_obj) <- "RNA"
    if ("integrated" %in% Assays(sub_obj)) {
      sub_obj[["integrated"]] <- NULL
    }
  }

  n_cells <- ncol(sub_obj)
  n_pats <- length(unique(sub_obj$orig.ident))
  log_msg(sprintf("[%s] Extracted %d cells across %d patients.", sname, n_cells, n_pats))

  # Save global inherited UMAP coordinates before overwriting with subset-specific unintegrated UMAP
  if ("umap" %in% Reductions(sub_obj)) {
    sub_obj[["umap_global_inherited"]] <- sub_obj[["umap"]]
  }

  # Recompute subset-specific variable features, scaling, PCA, and Unintegrated UMAP
  log_msg(sprintf("[%s] Recomputing HVGs, ScaleData, PCA (npcs=%d), and Unintegrated UMAP...", sname, sp$npcs))
  sub_obj <- FindVariableFeatures(sub_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  sub_obj <- ScaleData(sub_obj, features = VariableFeatures(sub_obj), verbose = FALSE)
  sub_obj <- RunPCA(sub_obj, features = VariableFeatures(sub_obj), npcs = sp$npcs, verbose = FALSE)
  sub_obj <- FindNeighbors(sub_obj, reduction = "pca", dims = 1:sp$npcs, verbose = FALSE)
  sub_obj <- FindClusters(sub_obj, resolution = sp$res, verbose = FALSE)
  sub_obj$Unintegrated_Cluster <- Idents(sub_obj)
  sub_obj <- RunUMAP(sub_obj, reduction = "pca", dims = 1:sp$npcs, reduction.name = "umap_unintegrated", verbose = FALSE)

  # Save clean subset RDS with both umap_global_inherited and umap_unintegrated
  log_msg(sprintf("[%s] Saving subset Seurat object -> %s", sname, sp$rds_file))
  saveRDS(sub_obj, sp$rds_file)

  # Audit batch mixing on Unintegrated Clusters
  ent_df <- calc_cluster_entropy(sub_obj$Unintegrated_Cluster, sub_obj$orig.ident)
  ent_df$Subset <- sname
  write.table(ent_df, file.path(audit_out_dir, sprintf("%s_Unintegrated_Cluster_Entropy.tsv", sname)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  med_entropy <- round(median(ent_df$Norm_Shannon_Entropy), 4)
  pct_dom70 <- round(100 * mean(ent_df$Max_Single_Patient_Pct > 70), 1)
  n_unint_cl <- nrow(ent_df)

  rec_action <- ifelse(
    sname == "B_Lineage",
    "Run BOTH: Keep Unintegrated for Subtype/Patient identity; Run Re-Harmony (theta=1.5) to align shared B-cell maturation stages (Pro-B/Pre-B/Mature-B).",
    ifelse(med_entropy < 0.65 | pct_dom70 > 20,
           "YES - Re-Harmony strongly recommended (low patient mixing in unintegrated space).",
           "OPTIONAL / Mild batch - Compare Unintegrated vs Light Re-Harmony (theta=1.0).")
  )

  summary_rows[[sname]] <- data.frame(
    Subset = sname,
    Total_Cells = n_cells,
    N_Patients = n_pats,
    Unintegrated_Clusters = n_unint_cl,
    Median_Patient_Entropy = med_entropy,
    Clusters_SinglePatient_gt70_Pct = pct_dom70,
    ReHarmony_Recommendation = rec_action,
    stringsAsFactors = FALSE
  )

  # Generate 4-panel Batch Audit PDF (UMAP by Patient, UMAP by Unintegrated Cluster, UMAP by Subtype/State, Entropy Barplot)
  log_msg(sprintf("[%s] Generating Batch Audit PDF -> %s", sname, sp$pdf_file))
  p1 <- DimPlot(sub_obj, reduction = "umap_unintegrated", group.by = "orig.ident", raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s: Unintegrated UMAP by Patient (n=%d)", sname, n_pats)) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11))

  p2 <- DimPlot(sub_obj, reduction = "umap_unintegrated", group.by = "Unintegrated_Cluster",
                label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s: Unintegrated Clusters (k=%d)", sname, n_unint_cl)) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11))

  group_col3 <- ifelse(sname == "B_Lineage", "Clinical_Subtype", "Functional_Cell_State")
  p3 <- DimPlot(sub_obj, reduction = "umap_unintegrated", group.by = group_col3,
                label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.4) +
    ggtitle(sprintf("%s: Colored by %s", sname, group_col3)) +
    theme(plot.title = element_text(face = "bold", size = 11))

  ent_df$Cluster_Ord <- factor(ent_df$Cluster, levels = ent_df$Cluster[order(ent_df$Norm_Shannon_Entropy)])
  p4 <- ggplot(ent_df, aes(x = Cluster_Ord, y = Norm_Shannon_Entropy, fill = Max_Single_Patient_Pct > 70)) +
    geom_col() +
    geom_hline(yintercept = 0.65, linetype = "dashed", color = "#DC2626") +
    scale_fill_manual(values = c("FALSE" = "#1B365D", "TRUE" = "#D97706"),
                      labels = c("Mixed (<=70% 1-Pt)", "Patient-Dominant (>70%)"),
                      name = "Cluster Composition") +
    ylim(0, 1) +
    labs(title = sprintf("%s: Patient Mixing Entropy per Unintegrated Cluster (Median=%.3f)", sname, med_entropy),
         x = "Unintegrated Cluster", y = "Normalized Shannon Entropy") +
    theme_bw() +
    theme(plot.title = element_text(face = "bold", size = 11),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  pdf(sp$pdf_file, width = 16, height = 12)
  print((p1 + p2) / (p3 + p4))
  dev.off()

  rm(sub_obj); gc()
}

decision_df <- bind_rows(summary_rows)
write.table(decision_df, file.path(audit_out_dir, "Subset_Batch_Effect_Decision_Table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n================ B, T, NK SUBSET BATCH EFFECT AUDIT SUMMARY ================\n")
print(as.data.frame(decision_df))
log_msg("Step 24 completed successfully! Check scRNA_Subset_Batch_Audit/ PDFs & Decision Table.")
