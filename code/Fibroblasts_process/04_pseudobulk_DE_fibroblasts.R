rm(list = ls())

library(Seurat)
library(Matrix)
library(dplyr)
library(edgeR)

setwd("/ix1/wchen/clairedi/SummerScleroderma")

source("functions_pseudobulk_DE.R")

LS_peds_fib <- readRDS("LS_peds_fibroblasts_cleaned.rds")

DefaultAssay(LS_peds_fib) <- "RNA"

min_cells_per_patient <- 30
min_patients_per_group <- 2

pseudobulk_counts <- function(seu, patient_col = "nrcos") {
  counts <- GetAssayData(seu, layer = "counts")
  patients <- as.factor(seu@meta.data[[patient_col]])
  
  mm <- sparse.model.matrix(~ 0 + patients)
  colnames(mm) <- sub("^patients", "", colnames(mm))
  
  counts %*% mm
}

# Filter patients with enough fibroblasts
cells_per_patient <- table(LS_peds_fib$nrcos)

keep_patients <- names(
  cells_per_patient[cells_per_patient >= min_cells_per_patient]
)

LS_peds_fib_filtered <- subset(
  LS_peds_fib,
  subset = nrcos %in% keep_patients
)

# Metadata, one row per patient
metadata <- LS_peds_fib_filtered@meta.data %>%
  select(
    Patient_ID = nrcos,
    disease = health
  ) %>%
  distinct()

rownames(metadata) <- metadata$Patient_ID
metadata$Patient_ID <- NULL

group_counts <- table(metadata$disease)

if (length(group_counts) < 2) {
  stop("Only one disease group remains after filtering.")
}

if (any(group_counts < min_patients_per_group)) {
  stop("Not enough patients per disease group after filtering.")
}

# Pseudobulk counts
pb_counts <- pseudobulk_counts(
  LS_peds_fib_filtered,
  patient_col = "nrcos"
)

metadata <- metadata[colnames(pb_counts), , drop = FALSE]

saveRDS(
  pb_counts,
  file = "pseudobulk_counts_peds_fibroblasts.rds"
)

saveRDS(
  metadata,
  file = "metadata_peds_fibroblasts_DE.rds"
)

