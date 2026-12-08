rm(list = ls())

library(Seurat)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Endothelial")

LS_peds <- readRDS("LS_peds_cleaned.rds")

LS_peds_endo <- subset(
  LS_peds,
  subset = celltype_collapsed == "Endothelial Cells"
)

saveRDS(
  LS_peds_endo,
  file = "LS_peds_endothelial_cleaned.rds"
)
