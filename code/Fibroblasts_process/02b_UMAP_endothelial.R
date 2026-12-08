rm(list = ls())

library(Seurat)
library(dplyr)
library(ggplot2)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Endothelial")

# ============================================================
# LOAD CLEANED PEDIATRIC ENDOTHELIAL OBJECT
# ============================================================

LS_peds_endo <- readRDS(
  "LS_peds_endothelial_cleaned.rds"
)

# Quick check
print(table(LS_peds_endo$health))


# ============================================================
# RE-RUN UMAP FOR PEDIATRIC ENDOTHELIAL CELLS
# ============================================================

LS_peds_endo <- NormalizeData(
  LS_peds_endo,
  verbose = FALSE
)

LS_peds_endo <- FindVariableFeatures(
  LS_peds_endo,
  verbose = FALSE
)

LS_peds_endo <- ScaleData(
  LS_peds_endo,
  verbose = FALSE
)

LS_peds_endo <- RunPCA(
  LS_peds_endo,
  verbose = FALSE
)

LS_peds_endo <- RunUMAP(
  LS_peds_endo,
  dims = 1:30,
  seed.use = 123,
  verbose = FALSE
)


# ============================================================
# ORDER DISEASE GROUPS
# ============================================================

LS_peds_endo$health <- factor(
  LS_peds_endo$health,
  levels = c(
    "Healthy",
    "LS"
  )
)


# ============================================================
# MATCH FIBROBLAST COLORS
# ============================================================

disease_colors <- c(
  "Healthy" = "#F4A261",
  "LS" = "#1F77B4"
)


# ============================================================
# ENDOTHELIAL UMAP
# ============================================================

p_endo_umap <- DimPlot(
  LS_peds_endo,
  reduction = "umap",
  group.by = "health",
  pt.size = 0.40,
  raster = FALSE
) +
  scale_color_manual(
    values = disease_colors
  ) +
  labs(
    title = "Endothelial Cell UMAP of Pediatric Skin Samples",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Disease Status"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 17
    ),
    axis.title = element_text(
      size = 13
    ),
    axis.text = element_text(
      size = 11,
      color = "black"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 12
    ),
    legend.text = element_text(
      size = 11
    ),
    plot.margin = margin(
      12, 30, 12, 12
    )
  )


# ============================================================
# DISPLAY
# ============================================================

print(p_endo_umap)


# ============================================================
# SAVE
# Exact same dimensions as fibroblast UMAP
# ============================================================

ggsave(
  filename = "Endothelial_UMAP_Peds.png",
  plot = p_endo_umap,
  width = 10,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "Endothelial_UMAP_Peds.pdf",
  plot = p_endo_umap,
  width = 10,
  height = 6,
  bg = "white"
)

print("Endothelial UMAP finished")

