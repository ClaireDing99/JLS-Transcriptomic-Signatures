rm(list = ls())

library(Seurat)
library(dplyr)
library(ggplot2)

setwd("/ix1/wchen/clairedi/SummerScleroderma/Fibroblasts")

# ============================================================
# LOAD CLEANED OBJECTS
# ============================================================

LS_peds <- readRDS(
  "LS_peds_cleaned.rds"
)

LS_peds_fib <- readRDS(
  "LS_peds_fibroblasts_cleaned.rds"
)

# ============================================================
# ALL PEDIATRIC CELLS UMAP
# ============================================================

LS_peds <- NormalizeData(
  LS_peds,
  verbose = FALSE
)

LS_peds <- FindVariableFeatures(
  LS_peds,
  verbose = FALSE
)

LS_peds <- ScaleData(
  LS_peds,
  verbose = FALSE
)

LS_peds <- RunPCA(
  LS_peds,
  verbose = FALSE
)

LS_peds <- RunUMAP(
  LS_peds,
  dims = 1:30,
  seed.use = 123,
  verbose = FALSE
)

p_all_umap <- DimPlot(
  LS_peds,
  reduction = "umap",
  group.by = "celltype_collapsed",
  label = TRUE,
  repel = TRUE,
  label.size = 3.5,
  pt.size = 0.12,
  raster = FALSE
) +
  labs(
    title = "Single-Cell UMAP of Pediatric Skin Samples",
    x = "UMAP 1",
    y = "UMAP 2",
    color = "Cell Type"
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
      size = 10
    ),
    plot.margin = margin(
      12, 25, 12, 12
    )
  )

print(p_all_umap)

# Save all-cell UMAP separately

ggsave(
  filename = "AllCells_UMAP_Peds.png",
  plot = p_all_umap,
  width = 11,
  height = 6.5,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "AllCells_UMAP_Peds.pdf",
  plot = p_all_umap,
  width = 11,
  height = 6.5,
  bg = "white"
)

# ============================================================
# FIBROBLAST-SPECIFIC UMAP
# ============================================================

LS_peds_fib <- NormalizeData(
  LS_peds_fib,
  verbose = FALSE
)

LS_peds_fib <- FindVariableFeatures(
  LS_peds_fib,
  verbose = FALSE
)

LS_peds_fib <- ScaleData(
  LS_peds_fib,
  verbose = FALSE
)

LS_peds_fib <- RunPCA(
  LS_peds_fib,
  verbose = FALSE
)

LS_peds_fib <- RunUMAP(
  LS_peds_fib,
  dims = 1:30,
  seed.use = 123,
  verbose = FALSE
)

# Order disease groups
LS_peds_fib$health <- factor(
  LS_peds_fib$health,
  levels = c(
    "Healthy",
    "LS"
  )
)

# Consistent manuscript colors
disease_colors <- c(
  "Healthy" = "#F4A261",
  "LS" = "#1F77B4"
)

p_fib_umap <- DimPlot(
  LS_peds_fib,
  reduction = "umap",
  group.by = "health",
  pt.size = 0.40,
  raster = FALSE
) +
  scale_color_manual(
    values = disease_colors
  ) +
  labs(
    title = "Fibroblast UMAP of Pediatric Skin Samples",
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

print(p_fib_umap)

# Save fibroblast UMAP separately
# Wider canvas prevents the plot + legend from looking cramped

ggsave(
  filename = "Fibroblast_UMAP_Peds.png",
  plot = p_fib_umap,
  width = 10,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "Fibroblast_UMAP_Peds.pdf",
  plot = p_fib_umap,
  width = 10,
  height = 6,
  bg = "white"
)

print("All-cell and fibroblast UMAPs finished")
