rm(list = ls())

library(Seurat)
library(dplyr)

setwd("/ix1/wchen/clairedi/SummerScleroderma")

LS_peds_fib <- readRDS(
  "LS_peds_fibroblasts_cleaned.rds"
)

patient_summary <- LS_peds_fib@meta.data %>%
  group_by(nrcos, health) %>%
  summarise(
    n_cells = n(),
    .groups = "drop"
  )

patient_summary

write.csv(
  patient_summary,
  file = "patient_summary_peds_fibroblasts.csv",
  row.names = FALSE
)

