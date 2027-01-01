#!/usr/bin/env Rscript
# Fix swapped labels between B_Lineage Cluster 25 (Pro-B_Blast) and Cluster 26 (Pre-B_Blast)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
plot_dir <- file.path(base_dir, "scRNA_Subset_Annotation_Plots")
traj_dir <- file.path(base_dir, "scRNA_Lineage_Trajectory_Audit")

# 1. Update Sheet 1 & Sheet 2 TSVs directly from exact numeric data
s1 <- read.delim(file.path(traj_dir, "Sheet1_B_Lineage_37Clusters_Annotation.tsv"), stringsAsFactors = FALSE)
s2 <- read.delim(file.path(traj_dir, "Sheet2_B_Lineage_Canonical_Marker_Matrix.tsv"), stringsAsFactors = FALSE)

s1$Cluster <- as.character(s1$Cluster)
s2$Cluster <- as.character(s2$Cluster)

s1$B_Lineage_Stage[s1$Cluster == "25"] <- "Pro-B_Blast"
s1$B_Lineage_Stage[s1$Cluster == "26"] <- "Pre-B_Blast"

s2$B_Lineage_Stage[s2$Cluster == "25"] <- "Pro-B_Blast"
s2$B_Lineage_Stage[s2$Cluster == "26"] <- "Pre-B_Blast"

# Refresh evidence text for Cluster 25 & 26 from Sheet 2 numeric values
m25 <- s2[s2$Cluster == "25", ]
m26 <- s2[s2$Cluster == "26", ]
s1$Data_Driven_Marker_Evidence[s1$Cluster == "25"] <- sprintf(
  "Early Pro-B profile: DNTT=%.3f, VPREB1=%.3f, IGLL1=%.3f, MME=%.3f, CD79A=%.3f.",
  m25$DNTT, m25$VPREB1, m25$IGLL1, m25$MME, m25$CD79A
)
s1$Data_Driven_Marker_Evidence[s1$Cluster == "26"] <- sprintf(
  "Pre-B blast profile: IGHM=%.3f, CD79A=%.3f, PAX5=%.3f with attenuated CD34=%.3f and DNTT=%.3f.",
  m26$IGHM, m26$CD79A, m26$PAX5, m26$CD34, m26$DNTT
)

write.table(s1, file.path(traj_dir, "Sheet1_B_Lineage_37Clusters_Annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(s2, file.path(traj_dir, "Sheet2_B_Lineage_Canonical_Marker_Matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 2. Update B_Lineage Seurat object & final UMAP PDF
b_obj <- readRDS(file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))
stage_vec <- as.character(b_obj$B_Lineage_Stage)
cl_vec <- as.character(b_obj$Harmony_Cluster)
stage_vec[cl_vec == "25"] <- "Pro-B_Blast"
stage_vec[cl_vec == "26"] <- "Pre-B_Blast"

b_obj$B_Lineage_Stage <- factor(
  stage_vec,
  levels = c("HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Cycling_BALL_Blast", "Mature_B", "Minor_Microcluster_n2")
)
saveRDS(b_obj, file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds"))

pdf(file.path(plot_dir, "09_Bcells_Final_Annotated_UMAP.pdf"), width = 10, height = 7)
print(DimPlot(b_obj, reduction = "umap_harmony", group.by = "B_Lineage_Stage", label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.35) +
        ggtitle(sprintf("Annotated B-Lineage Developmental Maturation States (n = %d Cells)", ncol(b_obj))) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5)))
dev.off()

print(table(b_obj$B_Lineage_Stage))
message("Cluster 25 & 26 labels corrected and saved!")
