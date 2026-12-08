rm(list = ls())

library(Seurat)
library(dplyr)
library(tidyr)
library(Matrix)
library(edgeR)
library(ggplot2)
library(pROC)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Endothelial")

LS44 <- readRDS("/ix1/wchen/liutianhao/data/scleroderma_sc_bulk/single_cell_all/LS44.rds")

# Clean patient IDs once
LS44$nrcos <- as.character(LS44$nrcos)
LS44$nrcos <- gsub("\\s+", "", LS44$nrcos)
LS44$nrcos[LS44$nrcos == "HJ818HJ867"] <- "HJ867"
LS44$nrcos[LS44$nrcos == "HJ825(HJ345)"] <- "HJ825"

# Collapse keratinocyte labels once
LS44$celltype_collapsed <- as.character(LS44$celltype1)

LS44$celltype_collapsed[
  LS44$celltype_collapsed %in% c(
    "Basal Keratinocytes",
    "Suprabasal Keratinocytes",
    "Granular Keratinocytes",
    "Keratinocytes",
    "Follicular Keratinocytes"
  )
] <- "Keratinocytes"

saveRDS(
  LS44,
  file = "LS44_cleaned_ids_celltypes.rds",
)





