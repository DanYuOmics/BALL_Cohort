#!/usr/bin/env Rscript
# Step 23A (code_nc37): Lock Curated Annotations (9-Sheet Workbook: Sheets 0-8) & Extract Clean B_Lineage Subset
# - Separates Sheet 3 (SingleR Audit) and Sheet 4 (Manual Cluster Annotation with Annotation_Confidence tier)
# - Exports Sheet 5 (Canonical Marker Matrix), Sheet 6 (CellCycle Architecture), Sheet 7 (Patient Composition)
# - Saves updated clean global Seurat object and pure B_Lineage subset object (52 patients)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(readxl)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
clean_rds <- file.path(base_dir, "BALL_scRNA_clean_global_52patients.rds")
b_rds_out <- file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds")
audit_dir <- file.path(base_dir, "scRNA_QC_Audit")
annot_dir <- file.path(base_dir, "scRNA_Annotation_Audit")
clin_path <- file.path(base_dir, "clinical data perfect 202061119.xlsx")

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

# 1. Final curated cluster annotation table (verified by SingleR + DotPlot + 6-Marker FeaturePlot + UMAP Topology)
curation_df <- tribble(
  ~Cluster, ~Major_Lineage, ~Functional_Cell_State, ~Annotation_Confidence, ~Curation_Action, ~Manual_Annotation_Evidence,
  "0",  "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.614); central B-ALL manifold (2.37, 0.85); broad CD79A/IGHM/DNTT/MME DotPlot positivity.",
  "1",  "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.253); central B-ALL manifold (-1.12, -5.83); consistent IGHM, CD79A, MME expression.",
  "2",  "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.955); central B-ALL manifold (2.35, 4.62); high CD79A, IGHM, DNTT expression.",
  "3",  "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.431); central B-ALL manifold (-3.43, -2.56); high IGHM and CD79A expression.",
  "4",  "B_Lineage",                "Cycling_BALL_Blast_S",           "High",      "Refined_CellCycle",          "SingleR Pro-B_cell_CD34+ in top proliferative domain (4.38, 9.00) with S-phase dominance (S=85.3%); strong CD79A, IGHM, DNTT.",
  "5",  "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.519); central B-ALL manifold (3.08, -4.04); elevated MME/CD10, IGHM, CD79A.",
  "6",  "HSPC_Myeloid_Progenitor",  "Early_HSPC_Progenitor",          "Moderate",  "Confirmed_SingleR_Boundary", "SingleR HSC_-G-CSF (Delta=0.304) at inferior transition zone (0.14, -10.84); lacks strong LYZ/CD14 of mature myeloid peninsula while showing weak progenitor/B overlap.",
  "7",  "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.291); central B-ALL manifold (0.45, 2.41); high CD79A and IGHM.",
  "8",  "B_Lineage",                "Mature_B_Cell",                  "High",      "Confirmed_SingleR",          "SingleR B_cell at lateral B-manifold (-4.92, 0.85); unique cohort-high MS4A1/CD20 DotPlot signature alongside IGHM and CD79A.",
  "9",  "T_Cells",                  "CD4_Naive_T_Cell",               "High",      "Confirmed_SingleR",          "SingleR T_cells (Fine: CD4+_Naive) in left T/NK island (-12.30, 1.68); positive CD3D and TRBC1.",
  "10", "B_Lineage",                "Cycling_BALL_Blast_G2M",         "High",      "Refined_CellCycle",          "SingleR Pro-B_cell_CD34+ in top proliferative domain (3.14, 12.84) with G2M/S dominance (G2M=59.9%, S=40.0%); strong MKI67, CD79A, IGHM.",
  "11", "Myeloid",                  "Neutrophil_Granulocyte",         "High",      "Confirmed_SingleR",          "SingleR Myelocyte in bottom myeloid peninsula (2.72, -11.28); intense LYZ and S100A8 FeaturePlot/DotPlot signal.",
  "12", "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.601); central B-ALL manifold (3.13, -1.87); high IGHM, CD79A, MME.",
  "13", "T_Cells",                  "CD8_T_Cell",                     "High",      "Confirmed_SingleR",          "SingleR T_cells (Delta=0.314, Fine: CD8+) in left T/NK island (-10.36, 2.81); positive CD3D, TRBC1, NKG7.",
  "14", "B_Lineage",                "Cycling_BALL_Blast_G2M",         "High",      "Refined_CellCycle",          "SingleR Pro-B_cell_CD34+ in top proliferative domain (-0.58, 13.14) with mitotic G2M dominance (G2M=98.5%); peak MKI67, CD79A, DNTT.",
  "15", "T_Cells",                  "CD4_Memory_T_Cell",              "High",      "Confirmed_SingleR",          "SingleR T_cells (Delta=0.395, Fine: CD4+_central_memory) in left T/NK island (-11.48, 2.26); positive CD3D.",
  "16", "Myeloid",                  "CD16_NonClassical_Monocyte",     "Moderate",  "Overridden_Visual_Audit",    "Low-confidence SingleR Pre-B main label (Delta=0.055) overridden: maps to bottom myeloid peninsula tip (7.57, -11.67) next to Cluster 33 with >50% LYZ, CST3, FCGR3A.",
  "17", "T_Cells",                  "Resting_T_Cell",                 "High",      "Confirmed_SingleR",          "SingleR T_cells in left T/NK island (-12.11, 3.47); positive CD3D, TRBC1, CD8A.",
  "18", "Myeloid",                  "Myeloid_Progenitor_Myelocyte",   "High",      "Confirmed_SingleR",          "SingleR Myelocyte in bottom myeloid peninsula (6.70, -7.97); intense LYZ and S100A8 without B-lineage expression.",
  "19", "T_Cells",                  "NK_Like_T_Cell",                 "High",      "Confirmed_SingleR",          "SingleR T_cells (Delta=0.311) in inferior left T/NK island (-10.17, -1.93) with cytotoxic GNLY expression.",
  "20", "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.231) at right erythroid boundary (11.35, -1.66); positive IGHM and CD79A with ambient HBB.",
  "21", "NK_Cells",                 "Mature_NK_Cell",                 "High",      "Confirmed_SingleR",          "SingleR NK_cell (Delta=0.789) in superior left T/NK island (-8.27, 6.68); intense GNLY, NKG7, FCGR3A without CD3D.",
  "22", "T_Cells",                  "Cytotoxic_CD8_T_Cell",           "High",      "Confirmed_SingleR",          "SingleR T_cells in left T/NK island (-8.67, 4.67); co-expression of CD3D, CD8A, NKG7, GNLY.",
  "23", "B_Lineage",                "Cycling_BALL_Blast_G2M",         "High",      "Refined_CellCycle",          "SingleR Pro-B_cell_CD34+ in top proliferative domain (2.70, 12.22) with G2M dominance (G2M=71.4%); high MKI67, CD79A, DNTT.",
  "24", "B_Lineage",                "Cycling_BALL_Blast_S_G2M",       "High",      "Refined_CellCycle",          "SingleR Pro-B_cell_CD34+ in top proliferative domain (1.07, 10.36) with S/G2M cycling (S=53.7%, G2M=39.6%); high MME, CD79A, MKI67.",
  "25", "HSPC_Myeloid_Progenitor",  "HSPC_CMP",                       "Moderate",  "Confirmed_SingleR",          "SingleR CMP (Delta=0.185) in right progenitor island (13.33, 2.45); highest cohort CD34 DotPlot positivity.",
  "26", "HSPC_Myeloid_Progenitor",  "HSPC_HSC",                       "Moderate",  "Confirmed_SingleR",          "SingleR HSC_-G-CSF (Delta=0.249) in inferior progenitor zone (0.26, -8.00) between Cluster 1 and Cluster 6.",
  "27", "Erythroid",                "Erythroid_Progenitor",           "High",      "Confirmed_SingleR",          "SingleR MEP (Delta=0.248) in isolated right erythroid island (10.90, 1.90); intense HBB and GATA1 expression.",
  "28", "Ambiguous_Intermediate",   "Myeloid_B_Boundary_Intermediate","Ambiguous", "Flagged_Ambiguous_Visual",   "Low-confidence SingleR Pre-B label (Delta=0.077) at myeloid peninsula entry (4.66, -7.93); moderate LYZ/S100A8 with residual weak CD79A/IGHM.",
  "29", "B_Lineage",                "Progenitor_BALL_Blast",          "High",      "Confirmed_SingleR",          "SingleR Pro-B_cell_CD34+ (Delta=0.228); central B-ALL manifold (-2.40, 2.67); high CD79A and IGHM.",
  "30", "T_Cells",                  "Cycling_Cytotoxic_T_Cell",       "High",      "Refined_CellCycle",          "SingleR T_cells (Delta=0.213) in left T/NK island (-7.47, 3.92) with active proliferation (S=51.5%, G2M=46.6%, MKI67+); high CD3D, NKG7, GNLY.",
  "31", "HSPC_Myeloid_Progenitor",  "HSPC_Early_Progenitor",          "Moderate",  "Confirmed_SingleR",          "SingleR HSC_-G-CSF (Delta=0.299); minor multipotent progenitor cluster (n=187 across 32 patients) at (-9.55, 1.85).",
  "32", "B_Lineage",                "Early_ProB_BALL_Blast",          "High",      "Confirmed_Visual_Markers",   "Embedded inside central B-ALL manifold (-0.12, -1.95); strong DotPlot co-expression (>50-75%) of DNTT, MME, CD79A, IGHM with zero myeloid/T markers.",
  "33", "Myeloid",                  "CD14_Classical_Monocyte",        "High",      "Confirmed_SingleR",          "SingleR Monocyte (Delta=0.360) in bottom myeloid peninsula (6.10, -11.20); intense LYZ, S100A8, CST3, CD14."
)

draft_df <- read.delim(file.path(annot_dir, "Cluster_Annotation_Draft_for_Manual_Curation.tsv"),
                       stringsAsFactors = FALSE)
draft_df$Cluster <- as.character(draft_df$Cluster)

spatial_df <- read.delim(file.path(annot_dir, "Cluster_UMAP_Spatial_Coordinates.tsv"),
                         stringsAsFactors = FALSE)
spatial_df$Cluster <- as.character(spatial_df$Cluster)

# 2. Export Sheet 3: 3_scRNA_SingleR_Audit (Pure objective SingleR reference output across 34 active clusters)
sheet3_sr <- draft_df %>%
  select(
    Cluster, Clean_Cells, Clean_Share_Pct, N_Patients,
    SingleR_Main_Label, SingleR_Main_Pruned, Delta_Next_Main,
    SingleR_Fine_Label, Delta_Next_Fine
  ) %>%
  mutate(
    SingleR_Confidence_Tier = case_when(
      Delta_Next_Main >= 0.25 ~ "High_Confidence (Delta >= 0.25)",
      Delta_Next_Main >= 0.10 ~ "Moderate_Confidence (0.10 <= Delta < 0.25)",
      TRUE ~ "Low_Confidence_Requires_Override (Delta < 0.10)"
    )
  )
sheet3_sr <- sheet3_sr[sort_cluster_labels(sheet3_sr$Cluster), ]
write.table(sheet3_sr, file.path(audit_dir, "Sheet3_scRNA_SingleR_Audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Export Sheet 4: 4_scRNA_Manual_Cluster_Audit (All 36 clusters with final curated Major_Lineage, Functional_Cell_State, Annotation_Confidence)
sheet4_man <- draft_df %>%
  select(Cluster, Clean_Cells, Clean_Share_Pct, N_Patients, SingleR_Main_Label, Delta_Next_Main, Top_Canonical_Markers) %>%
  left_join(spatial_df %>% select(Cluster, Median_UMAP_1, Median_UMAP_2), by = "Cluster") %>%
  left_join(curation_df, by = "Cluster") %>%
  select(Cluster, Clean_Cells, Clean_Share_Pct, N_Patients, Major_Lineage, Functional_Cell_State,
         Annotation_Confidence, Curation_Action, SingleR_Main_Label, Delta_Next_Main,
         Median_UMAP_1, Median_UMAP_2, Top_Canonical_Markers, Manual_Annotation_Evidence) %>%
  mutate(Retention_Status = "Retained_in_Clean52_Cohort")

excl_rows <- data.frame(
  Cluster = c("34", "35"),
  Clean_Cells = c(0L, 0L),
  Clean_Share_Pct = c(0.0, 0.0),
  N_Patients = c(0L, 0L),
  Major_Lineage = c("Excluded_Artifact", "Excluded_Artifact"),
  Functional_Cell_State = c("Excluded_Singleton_Microcluster", "Excluded_Singleton_Microcluster"),
  Annotation_Confidence = c("Excluded", "Excluded"),
  Curation_Action = c("Excluded_QC_Step3", "Excluded_QC_Step3"),
  SingleR_Main_Label = c("Excluded_Singleton", "Excluded_Singleton"),
  Delta_Next_Main = c(NA_real_, NA_real_),
  Median_UMAP_1 = c(NA_real_, NA_real_),
  Median_UMAP_2 = c(NA_real_, NA_real_),
  Top_Canonical_Markers = c("Excluded_n2_Microcluster", "Excluded_n2_Microcluster"),
  Manual_Annotation_Evidence = c("Excluded in QC Step 3: isolated 2-cell single-patient microcluster.",
                                 "Excluded in QC Step 3: isolated 2-cell microcluster."),
  Retention_Status = c("Excluded_in_QC_Step3", "Excluded_in_QC_Step3"),
  stringsAsFactors = FALSE
)

sheet4_full <- bind_rows(sheet4_man, excl_rows)
sheet4_full <- sheet4_full[sort_cluster_labels(sheet4_full$Cluster), ]
write.table(sheet4_full, file.path(audit_dir, "Sheet4_scRNA_Manual_Cluster_Audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 4. Export Sheet 5: 5_scRNA_Canonical_Marker_Matrix
marker_df <- read.delim(file.path(annot_dir, "Sheet4_scRNA_Canonical_Marker_Matrix_Clean52.tsv"),
                        stringsAsFactors = FALSE)
marker_df$Cluster <- as.character(marker_df$Cluster)
marker_df <- marker_df %>%
  left_join(curation_df %>% select(Cluster, Major_Lineage, Functional_Cell_State, Annotation_Confidence), by = "Cluster") %>%
  select(Cluster, Major_Lineage, Functional_Cell_State, Annotation_Confidence, everything())
marker_df <- marker_df[sort_cluster_labels(marker_df$Cluster), ]
write.table(marker_df, file.path(audit_dir, "Sheet5_scRNA_Canonical_Marker_Matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Alias Sheet 6: 6_scRNA_CellCycle_Architecture
file.copy(file.path(audit_dir, "Sheet5_scRNA_CellCycle_Architecture.tsv"),
          file.path(audit_dir, "Sheet6_scRNA_CellCycle_Architecture.tsv"), overwrite = TRUE)

# 5. Attach final Major_Lineage, Functional_Cell_State, Annotation_Confidence to clean_obj and save updated RDS & metadata
meta_clean <- obj@meta.data
meta_clean$Cell_Barcode <- rownames(meta_clean)
meta_clean$Cluster_Chr <- as.character(meta_clean$seurat_clusters)
meta_clean <- meta_clean %>%
  left_join(curation_df %>% select(Cluster, Major_Lineage, Functional_Cell_State, Annotation_Confidence),
            by = c("Cluster_Chr" = "Cluster"))
meta_clean$Cluster_Chr <- NULL
rownames(meta_clean) <- meta_clean$Cell_Barcode
obj@meta.data <- meta_clean

stopifnot(sum(is.na(obj$Major_Lineage)) == 0)

write.table(meta_clean, file.path(audit_dir, "BALL_scRNA_clean_global_52patients_metadata.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("Saving annotated clean global Seurat object...")
saveRDS(obj, clean_rds)

# 6. Export Sheet 7: 7_scRNA_Patient_Composition (52 B-ALL patients)
clin <- read_excel(clin_path, sheet = "Clinical_metadata") %>%
  select(Patient_ID, `WHO-HAEM5/ICC`, Subtype_Evidence, Research_CNV_Gain_Profile, Relapse_Status, EFS_Month)

comp_df <- meta_clean %>%
  group_by(orig.ident) %>%
  summarise(
    Total_Clean_Cells = n(),
    B_Lineage_Total_Cells = sum(Major_Lineage == "B_Lineage"),
    B_Progenitor_NonCycling_Cells = sum(Functional_Cell_State %in% c("Progenitor_BALL_Blast", "Early_ProB_BALL_Blast")),
    B_Cycling_Cells = sum(grepl("^Cycling_BALL_Blast", Functional_Cell_State)),
    Mature_B_Cells = sum(Functional_Cell_State == "Mature_B_Cell"),
    T_Cells = sum(Major_Lineage == "T_Cells"),
    NK_Cells = sum(Major_Lineage == "NK_Cells"),
    Myeloid_Cells = sum(Major_Lineage == "Myeloid"),
    HSPC_Myeloid_Prog_Cells = sum(Major_Lineage == "HSPC_Myeloid_Progenitor"),
    Erythroid_Cells = sum(Major_Lineage == "Erythroid"),
    Ambiguous_Cells = sum(Major_Lineage == "Ambiguous_Intermediate"),
    B_Lineage_Total_Pct = round(100 * B_Lineage_Total_Cells / Total_Clean_Cells, 2),
    B_Progenitor_NonCycling_Pct = round(100 * B_Progenitor_NonCycling_Cells / Total_Clean_Cells, 2),
    B_Cycling_Pct = round(100 * B_Cycling_Cells / Total_Clean_Cells, 2),
    Mature_B_Pct = round(100 * Mature_B_Cells / Total_Clean_Cells, 2),
    T_Cells_Pct = round(100 * T_Cells / Total_Clean_Cells, 2),
    NK_Cells_Pct = round(100 * NK_Cells / Total_Clean_Cells, 2),
    Myeloid_Pct = round(100 * Myeloid_Cells / Total_Clean_Cells, 2),
    HSPC_Myeloid_Prog_Pct = round(100 * HSPC_Myeloid_Prog_Cells / Total_Clean_Cells, 2),
    Erythroid_Pct = round(100 * Erythroid_Cells / Total_Clean_Cells, 2),
    Ambiguous_Pct = round(100 * Ambiguous_Cells / Total_Clean_Cells, 2),
    NonB_Immune_Microenv_Pct = round(100 * (T_Cells + NK_Cells + Myeloid_Cells) / Total_Clean_Cells, 2),
    B_Cycling_Fraction_Within_B_Pct = round(100 * B_Cycling_Cells / pmax(B_Lineage_Total_Cells, 1), 2),
    .groups = "drop"
  ) %>%
  rename(Patient_ID = orig.ident) %>%
  left_join(clin, by = "Patient_ID") %>%
  select(
    Patient_ID, `WHO-HAEM5/ICC`, Research_CNV_Gain_Profile, Relapse_Status, EFS_Month,
    Total_Clean_Cells, B_Lineage_Total_Pct, B_Progenitor_NonCycling_Pct, B_Cycling_Pct,
    Mature_B_Pct, T_Cells_Pct, NK_Cells_Pct, Myeloid_Pct, HSPC_Myeloid_Prog_Pct,
    Erythroid_Pct, Ambiguous_Pct, NonB_Immune_Microenv_Pct, B_Cycling_Fraction_Within_B_Pct,
    B_Lineage_Total_Cells, T_Cells, NK_Cells, Myeloid_Cells, HSPC_Myeloid_Prog_Cells, Erythroid_Cells, Ambiguous_Cells
  ) %>%
  arrange(desc(B_Lineage_Total_Pct))

write.table(comp_df, file.path(audit_dir, "Sheet7_scRNA_Patient_Composition.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 7. Extract pure B_Lineage subset object for downstream maturation & subtype analysis
log_msg("Extracting pure B_Lineage subset object (52 patients)...")
b_obj <- subset(obj, subset = Major_Lineage == "B_Lineage")
DefaultAssay(b_obj) <- "RNA"
log_msg(sprintf("Saving pure B_Lineage Seurat object (%d cells across %d patients) -> %s",
                ncol(b_obj), length(unique(b_obj$orig.ident)), b_rds_out))
saveRDS(b_obj, b_rds_out)

cat("\n================ GLOBAL LINEAGE SUMMARY (52 CLEAN B-ALL PATIENTS) ================\n")
lin_sum <- meta_clean %>%
  group_by(Major_Lineage, Annotation_Confidence) %>%
  summarise(Cells = n(), Pct = round(100 * n() / nrow(meta_clean), 2), Patients = n_distinct(orig.ident), .groups = "drop") %>%
  arrange(desc(Cells))
print(as.data.frame(lin_sum))
log_msg("Step 23A completed successfully!")
