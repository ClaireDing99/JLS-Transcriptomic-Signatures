setwd(revision_dir)
# ============================================================
# REVIEWER REVISIONS
# 02 - Create independent bulk RNA-seq validation cohort
# ============================================================

library(dplyr)
library(readxl)

# 1. File paths
revision_dir <- "/ix1/wchen/clairedi/SummerScleroderma/Reviewer_Revisions"

clinical_dir <- "/ix1/wchen/liutianhao/data/scleroderma_sc_bulk/clinical_data"

fgs_file <- "/ix1/wchen/clairedi/SummerScleroderma/Fibroblasts/bulk_fibroblast_signature_scores_37.rds"

egs_file <- "/ix1/wchen/clairedi/SummerScleroderma/Endothelial/bulk_endothelial_signature_scores_37.rds"

dir.create(revision_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Load original data
fgs37 <- readRDS(fgs_file)
egs37 <- readRDS(egs_file)

sc <- read_excel(
  file.path(clinical_dir, "demographic_scRNA.xlsx"),
  sheet = "LS and healhty samples in paper"
)

# 3. Standardize participant IDs
clean_id <- function(x) {
  toupper(gsub("[[:space:]_-]", "", as.character(x)))
}

sc_ids <- sc %>%
  filter(`Category name` %in% c("ped LS", "ped control")) %>%
  transmute(ID = clean_id(`NRCOS ID...3`)) %>%
  filter(!is.na(ID), ID != "") %>%
  distinct()

# 4. Identify overlaps with the original bulk cohort
bulk_ids <- fgs37 %>%
  mutate(ID = clean_id(NRCOS_ID))

overlap_ids <- intersect(bulk_ids$ID, sc_ids$ID)

cat("Overlapping participants:", length(overlap_ids), "\n")
print(overlap_ids)

# 5. Create revised fibroblast and endothelial datasets
fgs29 <- fgs37 %>%
  filter(!clean_id(NRCOS_ID) %in% overlap_ids)

egs29 <- egs37 %>%
  filter(!clean_id(NRCOS_ID) %in% overlap_ids)

# 6. Check sample counts and consistency
cat("\nFibroblast sample counts:\n")
print(table(fgs29$Sample.Type))

cat("\nEndothelial sample counts:\n")
print(table(egs29$Sample.Type))

stopifnot(
  nrow(fgs29) == 29,
  nrow(egs29) == 29,
  setequal(clean_id(fgs29$NRCOS_ID), clean_id(egs29$NRCOS_ID)),
  !anyDuplicated(clean_id(fgs29$NRCOS_ID)),
  !anyDuplicated(clean_id(egs29$NRCOS_ID))
)

# 7. Save revised datasets
saveRDS(
  fgs29,
  file.path(revision_dir, "bulk29_fibroblast_scores.rds")
)

saveRDS(
  egs29,
  file.path(revision_dir, "bulk29_endothelial_scores.rds")
)

# 8. Save a sample manifest
sample_manifest <- bulk_ids %>%
  mutate(
    overlap_with_scRNA = ID %in% overlap_ids,
    included_in_bulk29 = !overlap_with_scRNA
  ) %>%
  select(NRCOS_ID, Sample.Type,
         overlap_with_scRNA, included_in_bulk29)

write.csv(
  sample_manifest,
  file.path(revision_dir, "bulk29_sample_manifest.csv"),
  row.names = FALSE
)

cat("\nSUCCESS: Both revised datasets and sample manifest saved.\n")

