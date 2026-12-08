rm(list = ls())

library(Seurat)

setwd("/ix1/wchen/clairedi/SummerScleroderma")

LS_peds <- readRDS("LS_peds_cleaned.rds")

LS_peds_fib <- subset(
  LS_peds,
  subset = celltype_collapsed == "Fibroblasts"
)

saveRDS(
  LS_peds_fib,
  file = "LS_peds_fibroblasts_cleaned.rds"
)

