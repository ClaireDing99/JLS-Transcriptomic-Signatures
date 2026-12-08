
# ============================================================
# FIGURE 4: ORIGINAL SINGSCORE FIGURES
# ONLY CHANGE: "Histopathologic subtype" -> "Molecular phenotype"
# Both 37-sample and 29-sample figures
# No LOPO, DESeq2, or singscore rerun
# Original files will NOT be overwritten
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(pROC)
})

# ------------------------------------------------------------
# 1. ORIGINAL SAVED DATA
# ------------------------------------------------------------

old_dir <- paste0(
  "/ix1/wchen/clairedi/SummerScleroderma/",
  "Reviewer_Revisions/",
  "Figure4_DESeq2_LOPO70_20261106_214547"
)

stopifnot(dir.exists(old_dir))

outdir <- file.path(
  dirname(old_dir),
  paste0(
    "Figure4_LABEL_ONLY_",
    format(Sys.time(), "%Y%m%d_%H%M%S")
  )
)

dir.create(outdir, recursive = TRUE)

load_scores <- function(cohort, signature) {
  
  path <- file.path(
    old_dir,
    paste0(signature, "_bulk", cohort, "_scores.csv")
  )
  
  if (!file.exists(path)) stop("Missing: ", path)
  
  df <- read.csv(path, stringsAsFactors = FALSE)
  
  required <- c(
    "score", "disease", "Activity",
    "Group", "mLoSSI", "PGA_A"
  )
  
  if (!all(required %in% names(df))) {
    stop("Missing columns in ", path)
  }
  
  stopifnot(nrow(df) == cohort)
  
  df$score <- as.numeric(df$score)
  df$mLoSSI <- suppressWarnings(as.numeric(df$mLoSSI))
  df$PGA_A <- suppressWarnings(as.numeric(df$PGA_A))
  
  df$disease <- factor(
    df$disease,
    levels = c("Healthy", "LS")
  )
  
  df$Activity <- factor(
    df$Activity,
    levels = c("Inactive", "Active")
  )
  
  df$Group <- factor(
    df$Group,
    levels = c("Fibrotic", "Inflammatory")
  )
  
  df
}

# ------------------------------------------------------------
# 2. EXACT ORIGINAL COLORS
# ------------------------------------------------------------

disease_colors <- c(
  "Healthy" = "#F4A261",
  "LS" = "#1F77B4"
)

activity_colors <- c(
  "Inactive" = "#7CB342",
  "Active" = "#B22222"
)

subtype_colors <- c(
  "Fibrotic" = "#8E44AD",
  "Inflammatory" = "#C0392B"
)

# ------------------------------------------------------------
# 3. ORIGINAL JID THEME
# ------------------------------------------------------------

theme_jid <- function() {
  
  theme_classic(base_size = 11) +
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = 10.5),
      axis.text = element_text(
        size = 9.5,
        color = "black"
      ),
      axis.line = element_line(linewidth = 0.55),
      axis.ticks = element_line(linewidth = 0.45),
      legend.position = "none",
      plot.margin = margin(8, 8, 8, 8)
    )
}

# ------------------------------------------------------------
# 4. ORIGINAL P-VALUE FORMATTING
# ------------------------------------------------------------

format_p <- function(p) {
  
  if (is.na(p)) return("italic(P) == NA")
  
  if (p < 0.001) {
    return("italic(P) < 0.001")
  }
  
  if (p < 0.01) {
    return(paste0(
      "italic(P) == ",
      sprintf("%.3f", p)
    ))
  }
  
  paste0("italic(P) == ", sprintf("%.2f", p))
}

# ------------------------------------------------------------
# 5. ORIGINAL BOXPLOT FUNCTION
# ------------------------------------------------------------

make_boxplot <- function(
    df, xvar, xlab, ylab, colors,
    show_auc = FALSE) {
  
  df <- df[
    !is.na(df[[xvar]]) & is.finite(df$score),
    , drop = FALSE
  ]
  
  df[[xvar]] <- droplevels(df[[xvar]])
  
  if (nlevels(df[[xvar]]) != 2) {
    stop("Expected two groups for ", xlab)
  }
  
  test <- suppressWarnings(wilcox.test(
    score ~ group,
    data = data.frame(
      score = df$score,
      group = df[[xvar]]
    ),
    exact = FALSE
  ))
  
  p_value <- test$p.value
  
  ymax <- max(df$score)
  ymin <- min(df$score)
  
  yrange <- ymax - ymin
  if (yrange == 0) yrange <- 1
  
  p_y <- ymax + 0.13 * yrange
  auc_y <- ymax + 0.03 * yrange
  
  p <- ggplot(
    df,
    aes(
      x = .data[[xvar]],
      y = score,
      fill = .data[[xvar]],
      color = .data[[xvar]]
    )
  ) +
    geom_boxplot(
      width = 0.55,
      alpha = 0.48,
      outlier.shape = NA,
      color = "gray35",
      linewidth = 0.65
    ) +
    geom_jitter(
      width = 0.11,
      size = 2.0,
      alpha = 0.85
    ) +
    scale_fill_manual(values = colors) +
    scale_color_manual(values = colors) +
    annotate(
      "text",
      x = 1.5,
      y = p_y,
      label = format_p(p_value),
      parse = TRUE,
      size = 3.6
    ) +
    labs(x = xlab, y = ylab) +
    expand_limits(y = ymax + 0.24 * yrange) +
    theme_jid()
  
  if (show_auc) {
    
    auc_value <- as.numeric(pROC::auc(pROC::roc(
      response = df[[xvar]],
      predictor = df$score,
      levels = c("Healthy", "LS"),
      direction = "<",
      quiet = TRUE
    )))
    
    p <- p + annotate(
      "text",
      x = 1.5,
      y = auc_y,
      label = paste0(
        "AUC = ",
        sprintf("%.3f", auc_value)
      ),
      size = 3.6
    )
  }
  
  p
}

# ------------------------------------------------------------
# 6. ORIGINAL CORRELATION PLOT FUNCTION
# ------------------------------------------------------------

make_corrplot <- function(
    df, xvar, xlab, ylab) {
  
  df <- df[
    df$disease == "LS" &
      is.finite(df$score) &
      is.finite(df[[xvar]]),
    , drop = FALSE
  ]
  
  if (
    nrow(df) < 4 ||
    length(unique(df$score)) < 2 ||
    length(unique(df[[xvar]])) < 2
  ) {
    stop("Insufficient correlation data: ", xlab)
  }
  
  test <- suppressWarnings(cor.test(
    df[[xvar]],
    df$score,
    method = "spearman",
    exact = FALSE
  ))
  
  rho <- as.numeric(test$estimate)
  
  ggplot(
    df,
    aes(
      x = .data[[xvar]],
      y = score
    )
  ) +
    geom_point(
      size = 2.2,
      alpha = 0.85,
      color = "#2C7FB8"
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.8,
      color = "#EF4E5F",
      fill = "#F4A6A6",
      alpha = 0.25
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      hjust = 1.08,
      vjust = 1.4,
      label = paste0(
        "Spearman~rho == ",
        sprintf("%.2f", rho)
      ),
      parse = TRUE,
      size = 3.5
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      hjust = 1.08,
      vjust = 3.8,
      label = format_p(test$p.value),
      parse = TRUE,
      size = 3.5
    ) +
    labs(x = xlab, y = ylab) +
    theme_jid()
}

# ------------------------------------------------------------
# 7. BUILD ORIGINAL FIVE PANELS
# ------------------------------------------------------------

make_five <- function(df, signature) {
  
  ls <- df[df$disease == "LS", , drop = FALSE]
  
  list(
    
    # a / f: Disease
    make_boxplot(
      df,
      "disease",
      "Disease status",
      signature,
      disease_colors,
      TRUE
    ),
    
    # b / g: Activity
    make_boxplot(
      ls,
      "Activity",
      "Disease activity",
      signature,
      activity_colors
    ),
    
    # c / h: ONLY REQUESTED LABEL CHANGE
    make_boxplot(
      ls,
      "Group",
      "Molecular phenotype",
      signature,
      subtype_colors
    ),
    
    # d / i: Original clinical mLoSSI
    make_corrplot(
      ls,
      "mLoSSI",
      "mLoSSI",
      signature
    ),
    
    # e / j: PGA-A
    make_corrplot(
      ls,
      "PGA_A",
      "PGA-A",
      signature
    )
  )
}

# ------------------------------------------------------------
# 8. GENERATE AND SAVE ORIGINAL-STYLE FIGURES
# ------------------------------------------------------------

make_figure <- function(cohort) {
  
  fib <- load_scores(cohort, "FGS")
  endo <- load_scores(cohort, "EGS")
  
  f <- make_five(fib, "FGS")
  e <- make_five(endo, "EGS")
  
  top_row <- patchwork::wrap_plots(
    f,
    nrow = 1,
    widths = c(1, 1, 1.1, 1.45, 1.45)
  )
  
  bottom_row <- patchwork::wrap_plots(
    e,
    nrow = 1,
    widths = c(1, 1, 1.1, 1.45, 1.45)
  )
  
  figure4 <- (top_row / bottom_row) +
    patchwork::plot_annotation(
      tag_levels = "a"
    ) &
    theme(
      plot.tag = element_text(
        face = "bold",
        size = 13
      )
    )
  
  stem <- paste0(
    "Figure_4_FGS_EGS_DESeq2_LOPO70_bulk",
    cohort
  )
  
  ggsave(
    file.path(outdir, paste0(stem, ".pdf")),
    figure4,
    width = 18,
    height = 8.3,
    bg = "white",
    limitsize = FALSE
  )
  
  ggsave(
    file.path(outdir, paste0(stem, ".png")),
    figure4,
    width = 18,
    height = 8.3,
    dpi = 600,
    bg = "white",
    limitsize = FALSE
  )
  
  ggsave(
    file.path(outdir, paste0(stem, ".tiff")),
    figure4,
    width = 18,
    height = 8.3,
    dpi = 600,
    compression = "lzw",
    bg = "white",
    limitsize = FALSE
  )
  
  # Save individual panels as in original script
  panel_names <- c(
    "Disease", "Activity", "Subtype",
    "mLoSSI", "PGA_A"
  )
  
  for (i in seq_len(5)) {
    
    ggsave(
      file.path(
        outdir,
        paste0(
          "Figure4_bulk", cohort, "_",
          letters[i], "_FGS_",
          panel_names[i], ".pdf"
        )
      ),
      f[[i]],
      width = if (i <= 3) 4.5 else 6,
      height = 4.2,
      bg = "white"
    )
    
    ggsave(
      file.path(
        outdir,
        paste0(
          "Figure4_bulk", cohort, "_",
          letters[i + 5], "_EGS_",
          panel_names[i], ".pdf"
        )
      ),
      e[[i]],
      width = if (i <= 3) 4.5 else 6,
      height = 4.2,
      bg = "white"
    )
  }
  
  cat("\nSaved original-style figure for n =", cohort, "\n")
  
  invisible(figure4)
}

# ------------------------------------------------------------
# 9. RUN BOTH FIGURES
# ------------------------------------------------------------

figure37 <- make_figure(37)
figure29 <- make_figure(29)

cat("\n====================================\n")
cat("LABEL-ONLY REDRAW COMPLETE!\n")
cat("37-sample and 29-sample figures saved.\n")
cat("====================================\n")

cat("\nOutput folder:\n", outdir, "\n")

print(list.files(outdir))
