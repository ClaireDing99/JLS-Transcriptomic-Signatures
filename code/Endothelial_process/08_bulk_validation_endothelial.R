rm(list = ls())

library(dplyr)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Endothelial")

# Load bulk expression matrix
bulk <- read.delim(
  "/ix1/wchen/wec47/research/Data/bulk_merged_geneSymbol_x_NRCOS_removed4GSM.tsv",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Load bulk clinical metadata
meta_bulk <- read.csv(
  "/ix1/wchen/liutianhao/data/scleroderma_sc_bulk/clinical_data/BULK-38samples-meta-v3.csv",
  stringsAsFactors = FALSE
)

# Harmonize sample ID mismatch
colnames(bulk)[colnames(bulk) == "HSK0009"] <- "HSK009"

# Find matched samples
bulk_sample_ids <- colnames(bulk)[-1]
meta_sample_ids <- meta_bulk$NRCOS_ID
common_ids <- intersect(bulk_sample_ids, meta_sample_ids)

# Keep only matched samples
bulk_matched <- bulk[, c("gene_symbol", common_ids)]

meta_bulk_matched <- meta_bulk %>%
  filter(NRCOS_ID %in% common_ids) %>%
  arrange(match(NRCOS_ID, common_ids))

bulk_matched <- bulk_matched[, c("gene_symbol", meta_bulk_matched$NRCOS_ID)]

# Save cleaned matched bulk cohort
saveRDS(bulk_matched, "bulk_matched_expression_37.rds")
saveRDS(meta_bulk_matched, "bulk_matched_metadata_37.rds")

# Checks
dim(bulk_matched)
dim(meta_bulk_matched)
table(meta_bulk_matched$Sample.Type)

