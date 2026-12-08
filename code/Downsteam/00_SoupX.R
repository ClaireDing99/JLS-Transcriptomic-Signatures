set.seed(261102)
project <- "261102_SoupX_scRNA_LS"
out <- file.path(project, "results", "02_SoupX")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
base <- "/ix1/ktorok/sequencing_data/sc_cellranger"
samples <- data.frame(
  sample = c("SC388", "SC391", "SC424", "SC198", "SC246", "SC300",
             "SC361", "SC442", "SC443", "SC457", "SC455", "SC392"),
  donor = paste0("NRCOS", c(409,437,466,488,507,555,595,660,662,669,673,1223)),
  group = c(rep("LS", 11), "HC"))
samples <- rbind(samples, data.frame(sample=c("SC259", "SC126", "SC144"),
  donor=c("NRCOS494", "NRCOS474", "NRCOS414"), group="LS"))
samples <- rbind(samples, data.frame(
  sample=c("HSK053", "HSK054", "PHC003", "SC296", "SC297", "SC386", "SC407"),
  donor=NA_character_, group="HC"))
samples <- rbind(samples, data.frame(sample="SC32", donor="SC32", group="HC"))
write.csv(samples, file.path(out, "sample_manifest.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))

gex <- function(x) {
  if (is.list(x)) {
    if (!"Gene Expression" %in% names(x)) stop("No unique Gene Expression matrix")
    x <- x[["Gene Expression"]]
  }
  x
}
matrix_path <- function(d, kind) {
  for (stem in c(paste0(kind, "_feature_bc_matrix"), paste0(kind, "_gene_bc_matrices"))) {
    h5 <- file.path(d, paste0(stem, ".h5"))
    if (file.exists(h5)) return(h5)
    m <- file.path(d, stem)
    if (dir.exists(m)) {
      if (any(file.exists(file.path(m, c("matrix.mtx", "matrix.mtx.gz"))))) return(m)
      sub <- list.dirs(m, recursive = FALSE)
      ok <- sub[vapply(sub, function(z) any(file.exists(file.path(z, c("matrix.mtx", "matrix.mtx.gz")))), logical(1))]
      if (length(ok) == 1) return(ok)
    }
  }
  NA_character_
}
resolve_input <- function(s) {
  root <- file.path(base, if (s$group == "HC") "Healthy_h5" else "LS_h5")
  # Prefer complete Cell Ranger output (contains matching graph clustering).
  dirs <- c(file.path(root, paste0(s$sample, "_cellranger"), "outs"),
            file.path(root, s$sample, "outs"), file.path(root, s$sample))
  if (s$sample %in% c("SC259", "SC126", "SC144"))
    dirs <- file.path(project, "results", s$donor, "outs")
  if (s$sample == "SC32")
    dirs <- file.path(project, "results", "SC32_process", "SC32", "outs")
  if (s$sample == "SC246") dirs <- c(dirs, file.path(root, "SC246_CellRanger_3.0.2_Default_507_Fresh_A"))
  for (d in dirs) {
    raw <- matrix_path(d, "raw"); filtered <- matrix_path(d, "filtered")
    if (!is.na(raw) && !is.na(filtered)) return(list(dir=d, raw=raw, filtered=filtered))
  }
  stop("Missing paired raw/filtered matrices; checked: ", paste(dirs, collapse="; "))
}
read_counts <- function(p) {
  gex(if (dir.exists(p)) Seurat::Read10X(p) else Seurat::Read10X_h5(p))
}
run_sample <- function(s) {
  dest <- file.path(out, s$sample)
  dir.create(dest, showWarnings = FALSE)
  input <- resolve_input(s)
  write.csv(as.data.frame(input), file.path(dest, "input_paths.csv"), row.names=FALSE)
  message(s$sample, ": reading ", input$dir)
  toc <- read_counts(input$filtered); tod <- read_counts(input$raw)
  if (!setequal(rownames(toc), rownames(tod))) stop("Raw/filtered features differ")
  tod <- tod[rownames(toc), , drop=FALSE]
  if (!all(colnames(toc) %in% colnames(tod))) stop("Filtered barcodes missing in raw matrix")
  if (any(Matrix::colSums(toc) == 0)) stop("Zero-UMI called cells present")
  if (Matrix::nnzero(tod[, colnames(toc), drop=FALSE] - toc) != 0)
    stop("Raw/filtered counts disagree for called cells")
  # Default SoupX soupRange is 0-100 UMIs. Verify non-cell droplets exist.
  totals <- Matrix::colSums(tod)
  empty <- totals > 0 & totals < 100 & !colnames(tod) %in% colnames(toc)
  if (sum(empty) < 100) stop("Fewer than 100 non-cell droplets with 1-99 UMIs")
  sc <- SoupX::SoupChannel(tod, toc)
  cluster_files <- file.path(input$dir, c("analysis/clustering/gene_expression_graphclust/clusters.csv",
    "analysis/clustering/graphclust/clusters.csv", "analysis/clustering/gex/graphclust/clusters.csv"))
  clusters <- NULL; cluster_source <- "Seurat_Louvain_resolution_0.5"
  for (f in cluster_files[file.exists(cluster_files)]) {
    tab <- read.csv(f)
    if (all(c("Barcode", "Cluster") %in% names(tab)) &&
        !anyDuplicated(tab$Barcode) && all(colnames(toc) %in% tab$Barcode)) {
      clusters <- setNames(as.character(tab$Cluster), tab$Barcode)[colnames(toc)]
      cluster_source <- f; break
    }
  }
  if (is.null(clusters)) {
    obj <- Seurat::CreateSeuratObject(toc, min.cells=0, min.features=0)
    obj <- Seurat::NormalizeData(obj, verbose=FALSE)
    obj <- Seurat::FindVariableFeatures(obj, nfeatures=2000, verbose=FALSE)
    obj <- Seurat::ScaleData(obj, features=Seurat::VariableFeatures(obj), verbose=FALSE)
    npcs <- min(30L, ncol(obj)-1L, length(Seurat::VariableFeatures(obj))-1L)
    if (npcs < 2) stop("Insufficient cells/features for clustering")
    obj <- Seurat::RunPCA(obj, npcs=npcs, verbose=FALSE)
    obj <- Seurat::FindNeighbors(obj, dims=seq_len(npcs), verbose=FALSE)
    obj <- Seurat::FindClusters(obj, resolution=0.5, random.seed=261102, verbose=FALSE)
    clusters <- setNames(as.character(Seurat::Idents(obj)), colnames(obj))
    rm(obj); gc()
  }
  if (length(unique(clusters)) < 2) stop("Only one cluster: automatic estimation is unreliable")
  sc <- SoupX::setClusters(sc, clusters)
  pdf(file.path(dest, "autoEstCont_diagnostic.pdf"), width=8, height=6)
  tryCatch({ sc <- SoupX::autoEstCont(sc, doPlot=TRUE, forceAccept=FALSE) },
           finally=dev.off())
  rho <- sc$metaData$rho
  saveRDS(sc$fit, file.path(dest, "SoupX_fit.rds"))
  profile <- data.frame(gene=rownames(sc$soupProfile), sc$soupProfile)
  write.csv(profile[order(-profile$est), ], file.path(dest, "ambient_RNA_profile.csv"), row.names=FALSE)
  # Keep fractional corrected counts for unbiased removal summaries.
  corrected <- SoupX::adjustCounts(sc, roundToInt=FALSE)
  saveRDS(corrected, file.path(dest, "corrected_counts.rds"), compress=FALSE)
  before <- Matrix::colSums(toc); after <- Matrix::colSums(corrected)
  cell <- data.frame(barcode=colnames(toc), cluster=clusters[colnames(toc)],
    rho=rho, UMI_before=before, UMI_after=after, removed_fraction=(before-after)/before)
  write.csv(cell, file.path(dest, "cell_contamination.csv"), row.names=FALSE)
  gene_before <- Matrix::rowSums(toc); gene_after <- Matrix::rowSums(corrected)
  genes <- data.frame(gene=rownames(toc), UMI_before=gene_before, UMI_after=gene_after,
    removed_UMI=gene_before-gene_after, removed_fraction=ifelse(gene_before>0, (gene_before-gene_after)/gene_before, NA))
  write.csv(genes[order(-genes$removed_UMI), ], file.path(dest, "gene_removal.csv"), row.names=FALSE)
  data.frame(s, status="ok", rho=median(rho), n_cells=ncol(toc), n_raw_droplets=ncol(tod),
    n_soup_droplets=sum(empty), n_clusters=length(unique(clusters)),
    UMI_before=sum(before), UMI_after=sum(after), removed_fraction=sum(before-after)/sum(before),
    cluster_source=cluster_source, error="")
}
args <- commandArgs(trailingOnly=TRUE)
if (length(args) && any(!args %in% samples$sample)) stop("Unknown sample argument")
selected <- if (length(args)) samples[samples$sample %in% args, ] else samples
results <- list()
# Retain existing per-sample summaries during a targeted incremental run.
for (id in setdiff(samples$sample, selected$sample)) {
  f <- file.path(out, id, "summary.csv")
  if (file.exists(f)) results[[id]] <- read.csv(f)
}
combined_results <- function() {
  ids <- samples$sample[samples$sample %in% names(results)]
  do.call(rbind, results[ids])
}
for (i in seq_len(nrow(selected))) {
  s <- selected[i, ]; warnings <- character()
  result <- tryCatch(withCallingHandlers(run_sample(s), warning=function(w) {
    warnings <<- c(warnings, conditionMessage(w))
  }), error=function(e) data.frame(s, status="failed", rho=NA_real_, n_cells=NA_integer_,
    n_raw_droplets=NA_integer_, n_soup_droplets=NA_integer_, n_clusters=NA_integer_,
    UMI_before=NA_real_, UMI_after=NA_real_, removed_fraction=NA_real_,
    cluster_source=NA_character_, error=conditionMessage(e)))
  result$warnings <- paste(unique(warnings), collapse=" | ")
  write.csv(result, file.path(out, s$sample, "summary.csv"), row.names=FALSE)
  results[[s$sample]] <- result
  write.csv(combined_results(), file.path(out, "contamination_summary.csv"), row.names=FALSE)
  message(s$sample, ": ", result$status, " rho=", result$rho, " ", result$error)
  gc()
}
summary <- combined_results()
ok <- summary$status == "ok"
if (any(ok)) {
  pdf(file.path(out, "contamination_summary.pdf"), width=11, height=6)
  par(mar=c(7,5,3,1))
  barplot(100*summary$rho[ok], names.arg=paste(summary$sample[ok], summary$group[ok]),
    las=2, ylab="Estimated ambient RNA (%)", col=ifelse(summary$group[ok]=="LS", "steelblue", "orange"))
  dev.off()
}
