#!/usr/bin/env Rscript
# Step 91A (code_nc105a - Revised): Extract patient-level overall and developmental-stage-specific
# BAALC expression (mean log-normalized expression and % BAALC+ cells) along with
# UMI depth (nCount_RNA) and B-cell counts from locked B-lineage Seurat v5 object (n = 52).

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(Matrix)
})

base_dir <- "/data/BALL_processed/NC_revision_1st"
sweep_dir <- file.path(base_dir, "Patient_Level_Association_Sweep")
out_tmp <- file.path(base_dir, "final_tables", "tmp_nc105")
dir.create(out_tmp, recursive = TRUE, showWarnings = FALSE)

b_rds <- file.path(base_dir, "BALL_scRNA_B_Lineage_52patients.rds")
stopifnot(file.exists(b_rds))

master_52 <- read.delim(
  file.path(sweep_dir, "Patient_Level_52Patients_Master_scRNA_Clinical_Clonal_Matrix.tsv"),
  stringsAsFactors = FALSE
)
valid_pids <- unique(trimws(as.character(master_52$Patient_ID)))
stopifnot(length(valid_pids) == 52)

message("[nc105a] Loading locked B-lineage Seurat object...")
b_obj <- readRDS(b_rds)
b_meta <- b_obj@meta.data

pid_cands <- intersect(c("Patient_ID", "orig.ident", "sample_id", "Sample_ID"), colnames(b_meta))
pid_col <- NULL
for (col in pid_cands) {
  vals <- unique(trimws(as.character(b_meta[[col]])))
  if (length(intersect(vals, valid_pids)) == 52) {
    pid_col <- col
    break
  }
}
stopifnot(!is.null(pid_col))
b_meta$PID <- trimws(as.character(b_meta[[pid_col]]))
stopifnot("B_Lineage_Stage" %in% colnames(b_meta))
b_meta$Stage <- as.character(b_meta$B_Lineage_Stage)

rna <- b_obj[["RNA"]]
stopifnot("BAALC" %in% rownames(rna))
data_layers <- Layers(rna, search = "data")
stopifnot(length(data_layers) > 0)

baalc_chunks <- list()
for (ly in data_layers) {
  m <- LayerData(b_obj, assay = "RNA", layer = ly)
  stopifnot("BAALC" %in% rownames(m))
  v <- as.numeric(m["BAALC", ])
  names(v) <- colnames(m)
  baalc_chunks[[ly]] <- v
}

# Direct barcode mapping immune to dots in Seurat layer names
baalc_vec <- setNames(
  unlist(baalc_chunks, use.names = FALSE),
  unlist(lapply(baalc_chunks, names), use.names = FALSE)
)
stopifnot(!anyDuplicated(names(baalc_vec)))
stopifnot(setequal(names(baalc_vec), rownames(b_meta)))
baalc_vec <- baalc_vec[rownames(b_meta)]

cell_df <- data.frame(
  PID = b_meta$PID,
  Stage = b_meta$Stage,
  BAALC = as.numeric(baalc_vec),
  nCount_RNA = as.numeric(b_meta$nCount_RNA),
  nFeature_RNA = as.numeric(b_meta$nFeature_RNA),
  stringsAsFactors = FALSE
) %>% filter(PID %in% valid_pids)

pt_overall <- cell_df %>%
  group_by(PID) %>%
  summarise(
    B_Total_Cells = n(),
    B_UMIDepth_Median = median(nCount_RNA, na.rm = TRUE),
    B_GeneRichness_Median = median(nFeature_RNA, na.rm = TRUE),
    B_BAALC_Mean = mean(BAALC, na.rm = TRUE),
    B_BAALC_PctPos = 100.0 * mean(BAALC > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(Patient_ID = PID)
stopifnot(nrow(pt_overall) == 52)

target_stages <- c("HSC-like_Blast", "Pro-B_Blast", "Pre-B_Blast", "Mature_B", "Cycling_BALL_Blast")
pt_stage <- cell_df %>%
  filter(Stage %in% target_stages) %>%
  group_by(PID, Stage) %>%
  summarise(
    Stage_Cells = n(),
    BAALC_Mean = mean(BAALC, na.rm = TRUE),
    BAALC_PctPos = 100.0 * mean(BAALC > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(Patient_ID = PID)
stopifnot(all(pt_stage$Stage_Cells > 0))

write.table(pt_overall, file.path(out_tmp, "B_BAALC_patient_overall.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pt_stage, file.path(out_tmp, "B_BAALC_patient_by_stage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("[nc105a] Exported overall and stage-specific BAALC patient tables successfully.")
