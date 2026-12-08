rm(list = ls())

library(Seurat)
library(dplyr)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Endothelial")

LS_peds_endo <- readRDS(
  "LS_peds_endothelial_cleaned.rds"
)

patient_summary <- LS_peds_endo@meta.data %>%
  group_by(nrcos, health) %>%
  summarise(
    n_cells = n(),
    .groups = "drop"
  )

print(patient_summary)

write.csv(
  patient_summary,
  file = "patient_summary_peds_endothelial.csv",
  row.names = FALSE
)

print("03 Endothelial patient summary finished")

