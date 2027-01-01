#!/usr/bin/env Rscript
# Step 21 (code_nc35): Fast Cluster-Level SingleR Reference & Clean Canonical Marker Matrix
# - Runs cluster-level SingleR on clean 52-patient object (348,916 cells, 34 active clusters)
# - Extracts labels, pruned.labels, and delta.next for manual curation confidence audit
# - Exports clean 52-patient Canonical Marker Matrix (Sheet 4) and Annotation Draft table

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(celldex)
  library(dplyr)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
clean_rds <- file.path(base_dir, "BALL_scRNA_clean_global_52patients.rds")
annot_dir <- file.path(base_dir, "scRNA_Annotation_Audit")
dir.create(annot_dir, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(msg) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), msg))
}

sort_cluster_labels <- function(x) {
  chr <- as.character(x)
  num <- suppressWarnings(as.numeric(chr))
  order(is.na(num), num, chr)
}

log_msg("Loading clean 52-patient Seurat object...")
obj <- readRDS(clean_rds)
DefaultAssay(obj) <- "RNA"

expr_mat <- LayerData(obj, assay = "RNA", layer = "data")
clusters_vec <- as.character(obj[["seurat_clusters", drop = TRUE]])
sid_vec <- as.character(obj[["orig.ident", drop = TRUE]])
phase_vec <- as.character(obj[["Phase", drop = TRUE]])

log_msg(sprintf("Loaded clean object: %d cells, %d patients, %d clusters",
                ncol(obj), length(unique(sid_vec)), length(unique(clusters_vec))))

# 1. Cluster-level SingleR using HumanPrimaryCellAtlasData (main & fine)
log_msg("Loading HumanPrimaryCellAtlasData reference...")
ref_hpca <- celldex::HumanPrimaryCellAtlasData()

log_msg("Running cluster-level SingleR (label.main & label.fine)...")
pred_main <- SingleR(
  test = expr_mat,
  ref = ref_hpca,
  clusters = clusters_vec,
  labels = ref_hpca$label.main
)

pred_fine <- SingleR(
  test = expr_mat,
  ref = ref_hpca,
  clusters = clusters_vec,
  labels = ref_hpca$label.fine
)

sr_df <- data.frame(
  Cluster = rownames(pred_main),
  SingleR_Main_Label = pred_main$labels,
  SingleR_Main_Pruned = ifelse(is.na(pred_main$pruned.labels), "Pruned_LowConf", pred_main$pruned.labels),
  Delta_Next_Main = round(pred_main$delta.next, 4),
  SingleR_Fine_Label = pred_fine[rownames(pred_main), "labels"],
  Delta_Next_Fine = round(pred_fine[rownames(pred_main), "delta.next"], 4),
  stringsAsFactors = FALSE
)

# 2. Clean 52-patient Canonical Marker Matrix (Sheet 4)
canonical_markers <- c(
  "CD34", "DNTT", "MME", "CD19", "CD79A", "PAX5", "MS4A1", "IGHM",
  "CD3D", "TRBC1", "CD8A", "NKG7", "GNLY",
  "LYZ", "S100A8", "CD14", "FCGR3A", "CST3",
  "HBB", "GATA1", "MZB1", "MKI67"
)
present_markers <- intersect(canonical_markers, rownames(obj))
uniq_cl <- sort(unique(clusters_vec), method = "radix")

avg_list <- lapply(uniq_cl, function(cl) {
  idx <- which(clusters_vec == cl)
  Matrix::rowMeans(expr_mat[present_markers, idx, drop = FALSE])
})
avg_mat <- do.call(rbind, avg_list)
rownames(avg_mat) <- uniq_cl
avg_mat <- avg_mat[sort_cluster_labels(rownames(avg_mat)), , drop = FALSE]

marker_df <- as.data.frame(round(avg_mat, 3))
marker_df$Cluster <- rownames(marker_df)
marker_df <- marker_df %>% select(Cluster, everything())
write.table(marker_df, file.path(annot_dir, "Sheet4_scRNA_Canonical_Marker_Matrix_Clean52.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Cluster basic stats + Cell Cycle + SingleR + Top Markers for Manual Curation
meta_df <- data.frame(
  Cluster = clusters_vec,
  Sample_ID = sid_vec,
  Phase = phase_vec,
  stringsAsFactors = FALSE
)

clust_stats <- meta_df %>%
  group_by(Cluster) %>%
  summarise(
    Clean_Cells = n(),
    Clean_Share_Pct = round(100 * n() / nrow(meta_df), 2),
    N_Patients = n_distinct(Sample_ID),
    G1_Pct = round(100 * mean(Phase == "G1"), 1),
    S_Pct = round(100 * mean(Phase == "S"), 1),
    G2M_Pct = round(100 * mean(Phase == "G2M"), 1),
    .groups = "drop"
  )

# Identify top 4 expressed canonical markers per cluster (mean > 0.25)
top_marker_str <- apply(avg_mat, 1, function(row_vals) {
  pos <- sort(row_vals[row_vals > 0.25], decreasing = TRUE)
  if (length(pos) == 0) return("None_gt0.25")
  top_k <- head(pos, 5)
  paste(sprintf("%s(%.2f)", names(top_k), top_k), collapse = ", ")
})
top_marker_df <- data.frame(
  Cluster = names(top_marker_str),
  Top_Canonical_Markers = as.character(top_marker_str),
  stringsAsFactors = FALSE
)

draft_df <- clust_stats %>%
  left_join(sr_df, by = "Cluster") %>%
  left_join(top_marker_df, by = "Cluster") %>%
  left_join(marker_df, by = "Cluster")
draft_df <- draft_df[sort_cluster_labels(draft_df$Cluster), ]

write.table(draft_df, file.path(annot_dir, "Cluster_Annotation_Draft_for_Manual_Curation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n================ CLUSTER-LEVEL SINGLER & MARKER DRAFT ================\n")
print(as.data.frame(draft_df %>% select(
  Cluster, Clean_Cells, N_Patients, SingleR_Main_Label, Delta_Next_Main,
  SingleR_Fine_Label, G1_Pct, S_Pct, G2M_Pct, Top_Canonical_Markers
)))
log_msg("Step 21 completed successfully! Paste the table above for manual curation of Sheet 3.")
