
rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(msigdbr)
  library(clusterProfiler)
  library(stringr)
  library(patchwork)
})

# ============================================================
# 1. PATHS
# ============================================================

input_dir <- paste0(
  "/ix1/wchen/Shiyue/Projects/Others/",
  "261102_SoupX_scRNA_LS/results/",
  "24_DESeq2_default_noMT_noRibo"
)

output_dir <- paste0(
  "/ix1/wchen/clairedi/SummerScleroderma/",
  "Reviewer_Revisions/",
  "Revision_Fibro_Endo_Figures"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

fdr_cutoff <- 0.05

# ============================================================
# 2. FONT FOR GREEK SYMBOLS
# ============================================================

# Cairo PDF supports Unicode on systems with suitable fonts.
# PNG uses ragg if available, otherwise standard PNG.
# Avoid showtext because it can introduce rendering issues.

font_family <- "sans"

save_plot <- function(plot, filename, width, height) {
  
  pdf_path <- file.path(output_dir, paste0(filename, ".pdf"))
  png_path <- file.path(output_dir, paste0(filename, ".png"))
  
  if (capabilities("cairo")) {
    
    ggsave(
      pdf_path,
      plot = plot,
      width = width,
      height = height,
      device = grDevices::cairo_pdf,
      bg = "white"
    )
    
  } else {
    
    warning(
      "Cairo is unavailable. Saving standard PDF; ",
      "Greek symbols may depend on installed fonts."
    )
    
    ggsave(
      pdf_path,
      plot = plot,
      width = width,
      height = height,
      bg = "white"
    )
  }
  
  if (requireNamespace("ragg", quietly = TRUE)) {
    
    ggsave(
      png_path,
      plot = plot,
      width = width,
      height = height,
      dpi = 600,
      device = ragg::agg_png,
      bg = "white"
    )
    
  } else {
    
    ggsave(
      png_path,
      plot = plot,
      width = width,
      height = height,
      dpi = 600,
      bg = "white"
    )
  }
}

# ============================================================
# 3. LABEL PRECAUTIONS
# ============================================================

# Only excluded from text labels.
# All genes remain in DESeq2 and GSEA.

avoid_labels_fibroblast <- c(
  "SOX18", "PECAM1", "VWF", "CDH5", "CLDN5"
)

avoid_labels_endothelial <- c(
  "SFRP2", "DCN", "COL1A1", "COL1A2", "COL3A1"
)

plot_colors <- c(
  "Downregulated" = "#2C7FB8",
  "Not significant" = "gray82",
  "Upregulated" = "#EF4E5F"
)

# ============================================================
# 4. LOAD DESEQ2
# ============================================================

load_de <- function(celltype) {
  
  path <- file.path(
    input_dir, celltype, "DESeq2", "DE_all.csv"
  )
  
  if (!file.exists(path)) {
    stop("Missing DESeq2 file: ", path)
  }
  
  de <- read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  required <- c(
    "gene", "log2FoldChange",
    "pvalue", "padj", "stat"
  )
  
  if (!all(required %in% names(de))) {
    stop(
      "Missing columns: ",
      paste(setdiff(required, names(de)), collapse = ", ")
    )
  }
  
  if (anyDuplicated(de$gene)) {
    stop("Duplicate gene symbols in: ", path)
  }
  
  de
}

# ============================================================
# 5. VOLCANO PLOT
# ============================================================

make_volcano <- function(de, celltype) {
  
  avoid <- if (celltype == "fibroblast") {
    avoid_labels_fibroblast
  } else {
    avoid_labels_endothelial
  }
  
  df <- de %>%
    mutate(
      status = case_when(
        !is.na(padj) & padj < fdr_cutoff &
          log2FoldChange > 0 ~ "Upregulated",
        
        !is.na(padj) & padj < fdr_cutoff &
          log2FoldChange < 0 ~ "Downregulated",
        
        TRUE ~ "Not significant"
      ),
      
      neg_log10_FDR = -log10(
        pmax(padj, .Machine$double.xmin)
      )
    )
  
  n_up <- sum(df$status == "Upregulated")
  n_down <- sum(df$status == "Downregulated")
  
  cat(
    "\n", celltype,
    ": up = ", n_up,
    ", down = ", n_down,
    "\n", sep = ""
  )
  
  labels <- df %>%
    filter(
      status != "Not significant",
      !(gene %in% avoid),
      is.finite(log2FoldChange),
      is.finite(neg_log10_FDR)
    ) %>%
    group_by(status) %>%
    arrange(
      padj, pvalue, gene,
      .by_group = TRUE
    ) %>%
    slice_head(n = 5) %>%
    ungroup()
  
  write.csv(
    labels,
    file.path(
      output_dir,
      paste0(celltype, "_volcano_labels.csv")
    ),
    row.names = FALSE
  )
  
  plot_df <- df %>%
    filter(
      is.finite(log2FoldChange),
      is.finite(neg_log10_FDR)
    )
  
  # Reserve extra space above the highest point
  y_top <- max(
    plot_df$neg_log10_FDR,
    na.rm = TRUE
  ) + 0.65
  
  p <- ggplot(
    plot_df,
    aes(log2FoldChange, neg_log10_FDR)
  ) +
    
    geom_point(
      aes(color = status),
      size = 1.35,
      alpha = 0.65
    ) +
    
    geom_hline(
      yintercept = -log10(fdr_cutoff),
      linetype = "dashed",
      color = "gray65",
      linewidth = 0.45
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "gray70",
      linewidth = 0.45
    ) +
    
    geom_text_repel(
      data = labels,
      aes(label = gene),
      size = 3.1,
      fontface = "italic",
      color = "black",
      box.padding = 0.6,
      point.padding = 0.35,
      force = 2,
      force_pull = 0.3,
      max.iter = 20000,
      max.time = 5,
      max.overlaps = Inf,
      min.segment.length = 0,
      segment.color = "gray60",
      segment.size = 0.3,
      seed = 123
    ) +
    
    scale_color_manual(
      values = plot_colors
    ) +
    
    coord_cartesian(
      ylim = c(0, y_top),
      clip = "off"
    ) +
    
    labs(
      x = expression(log[2] ~ "fold change"),
      y = expression(-log[10] ~ "FDR")
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      legend.position = "none",
      axis.title = element_text(size = 12),
      axis.text = element_text(
        size = 10,
        color = "black"
      ),
      plot.margin = margin(12, 18, 10, 12)
    )
  
  # Separate DEG-count header.
  # Counts cannot overlap any gene labels.
  
  header <- ggplot() +
    
    annotate(
      "text",
      x = 0.02,
      y = 0.5,
      label = paste0("Downregulated: ", n_down),
      hjust = 0,
      color = "#2C7FB8",
      fontface = "bold",
      size = 3.6
    ) +
    
    annotate(
      "text",
      x = 0.98,
      y = 0.5,
      label = paste0("Upregulated: ", n_up),
      hjust = 1,
      color = "#EF4E5F",
      fontface = "bold",
      size = 3.6
    ) +
    
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0, 1)
    ) +
    
    theme_void()
  
  # Nest the header and volcano as one patchwork element
  volcano <- patchwork::wrap_elements(
    full = header / p +
      plot_layout(heights = c(0.09, 1))
  )
  
  save_plot(
    volcano,
    paste0(celltype, "_volcano"),
    7.2, 5.4
  )
  
  list(
    plot = volcano,
    up = n_up,
    down = n_down
  )
}

# ============================================================
# 6. PATHWAY NAMES
# ============================================================

clean_hallmark_name <- function(x) {
  
  name_map <- c(
    HALLMARK_TNFA_SIGNALING_VIA_NFKB =
      "TNF-\u03b1 signaling via NF-\u03baB",
    
    HALLMARK_INTERFERON_GAMMA_RESPONSE =
      "Interferon-\u03b3 response",
    
    HALLMARK_INTERFERON_ALPHA_RESPONSE =
      "Interferon-\u03b1 response",
    
    HALLMARK_TGF_BETA_SIGNALING =
      "TGF-\u03b2 signaling",
    
    HALLMARK_IL2_STAT5_SIGNALING =
      "IL-2/STAT5 signaling",
    
    HALLMARK_IL6_JAK_STAT3_SIGNALING =
      "IL-6/JAK/STAT3 signaling",
    
    HALLMARK_MTORC1_SIGNALING =
      "mTORC1 signaling",
    
    HALLMARK_G2M_CHECKPOINT =
      "G2/M checkpoint",
    
    HALLMARK_E2F_TARGETS =
      "E2F targets",
    
    HALLMARK_MYC_TARGETS_V1 =
      "MYC targets V1",
    
    HALLMARK_MYC_TARGETS_V2 =
      "MYC targets V2",
    
    HALLMARK_KRAS_SIGNALING_UP =
      "KRAS signaling up",
    
    HALLMARK_DNA_REPAIR =
      "DNA repair",
    
    HALLMARK_OXIDATIVE_PHOSPHORYLATION =
      "Oxidative phosphorylation",
    
    HALLMARK_APICAL_JUNCTION =
      "Apical junction",
    
    HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION =
      "Epithelial-mesenchymal transition"
  )
  
  result <- str_to_sentence(
    gsub("_", " ", sub("^HALLMARK_", "", x))
  )
  
  matched <- x %in% names(name_map)
  result[matched] <- unname(name_map[x[matched]])
  
  result
}

# ============================================================
# 7. HALLMARK GSEA
# ============================================================

hallmark_sets <- msigdbr(
  species = "Homo sapiens",
  category = "H"
) %>%
  select(gs_name, gene_symbol) %>%
  distinct()

make_gsea <- function(de, celltype) {
  
  ranked <- de %>%
    filter(
      !is.na(gene),
      gene != "",
      is.finite(stat)
    ) %>%
    arrange(desc(stat), gene)
  
  gene_list <- ranked$stat
  names(gene_list) <- ranked$gene
  
  gene_list <- sort(
    gene_list,
    decreasing = TRUE
  )
  
  set.seed(123)
  
  gsea <- clusterProfiler::GSEA(
    geneList = gene_list,
    TERM2GENE = hallmark_sets,
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    verbose = FALSE,
    seed = TRUE
  )
  
  results <- as.data.frame(gsea@result)
  
  write.csv(
    results,
    file.path(
      output_dir,
      paste0(celltype, "_GSEA_Hallmark_results.csv")
    ),
    row.names = FALSE
  )
  
  if (nrow(results) == 0) {
    message("No GSEA results for ", celltype)
    return(NULL)
  }
  
  plot_df <- results %>%
    filter(
      !is.na(p.adjust),
      p.adjust < fdr_cutoff
    ) %>%
    mutate(
      enrichment = ifelse(
        NES > 0,
        "Enriched in JLS",
        "Enriched in healthy"
      ),
      pathway = clean_hallmark_name(ID)
    ) %>%
    group_by(enrichment) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = 10) %>%
    ungroup()
  
  if (nrow(plot_df) == 0) {
    message("No significant pathways for ", celltype)
    return(NULL)
  }
  
  plot_df$pathway <- factor(
    plot_df$pathway,
    levels = unique(
      plot_df$pathway[order(plot_df$NES)]
    )
  )
  
  p <- ggplot(
    plot_df,
    aes(x = NES, y = pathway, fill = enrichment)
  ) +
    
    geom_col(width = 0.72) +
    
    geom_vline(
      xintercept = 0,
      color = "gray45",
      linewidth = 0.6
    ) +
    
    scale_fill_manual(
      values = c(
        "Enriched in JLS" = "#EF4E5F",
        "Enriched in healthy" = "#2C7FB8"
      )
    ) +
    
    labs(
      x = "Normalized enrichment score (NES)",
      y = NULL,
      fill = NULL
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      legend.position = "top",
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(
        size = 10,
        color = "black"
      ),
      axis.title.x = element_text(size = 12)
    )
  
  save_plot(
    p,
    paste0(celltype, "_GSEA"),
    7, 5.4
  )
  
  p
}

# ============================================================
# 8. RUN BOTH CELL TYPES
# ============================================================

summary_list <- list()

for (celltype in c("fibroblast", "endothelial")) {
  
  cat("\nProcessing:", celltype, "\n")
  
  de <- load_de(celltype)
  
  volcano <- make_volcano(de, celltype)
  gsea_plot <- make_gsea(de, celltype)
  
  summary_list[[celltype]] <- data.frame(
    celltype = celltype,
    total_genes = nrow(de),
    significant = sum(
      !is.na(de$padj) & de$padj < fdr_cutoff
    ),
    upregulated = volcano$up,
    downregulated = volcano$down
  )
  
  if (!is.null(gsea_plot)) {
    
    
    
    combined <- patchwork::wrap_plots(
      volcano$plot,
      gsea_plot,
      ncol = 2,
      widths = c(1.15, 1)
    ) +
      plot_annotation(
        tag_levels = "a"
      )
    
    # Apply styling to ALL panels, including nested plots
    combined <- combined &
      theme(
        plot.tag = element_text(
          family = "sans",
          face = "bold",
          size = 18,
          color = "black"
        )
      )
    
    save_plot(
      combined,
      paste0(
        celltype,
        "_Volcano_GSEA_combined"
      ),
      14.5,
      5.5
    )
    
    # Do not print(combined)
    
    # Do not print the large patchwork to RStudio.
    # The PDF and PNG are already saved.
  }
}

# ============================================================
# 9. SAVE DEG SUMMARY
# ============================================================

deg_summary <- bind_rows(summary_list)

write.csv(
  deg_summary,
  file.path(
    output_dir,
    "DESeq2_DEG_summary.csv"
  ),
  row.names = FALSE
)

print(deg_summary)

cat("\nALL FIGURES FINISHED!\n")
cat("Saved to: ", output_dir, "\n")
