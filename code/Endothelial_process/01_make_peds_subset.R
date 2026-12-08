rm(list = ls())

library(Seurat)
library(dplyr)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Endothelial")

LS44 <- readRDS("LS44_cleaned_ids_celltypes.rds")

LS_peds <- subset(
  LS44,
  subset = onset == "Peds"
)

saveRDS(
  LS_peds,
  file = "LS_peds_cleaned.rds"
)
