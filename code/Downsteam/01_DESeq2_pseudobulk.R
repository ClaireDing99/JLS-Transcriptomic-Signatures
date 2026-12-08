suppressPackageStartupMessages({
  library(Matrix)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

# 1. Paths and analysis settings
root <- "261102_SoupX_scRNA_LS"
source_root <- "/ix1/wchen/clairedi/SummerScleroderma"
out <- file.path(root, "results/24_DESeq2_default_noMT_noRibo")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
min_cells <- 30
fdr_cutoff <- 0.05
top_n <- 6

# 2. Read RDS inputs and prepare donor-level counts
read_pseudobulk <- function(celltype) {
  if (celltype == "endothelial") {
    # Audited counts/metadata exported from the original endothelial Seurat RDS.
    cache <- file.path(root, "results/05_Endothelial_pseudobulk")
    counts <- readRDS(file.path(cache, "original_counts.rds"))
    meta <- readRDS(file.path(cache, "original_metadata.rds"))
    meta <- meta[colnames(counts), , drop = FALSE]
    stopifnot(identical(rownames(meta), colnames(counts)),
              !anyNA(meta$nrcos), !anyNA(meta$health))
    donors <- names(which(table(meta$nrcos) >= min_cells))
    meta <- meta[meta$nrcos %in% donors, , drop = FALSE]
    counts <- counts[, rownames(meta), drop = FALSE]
    groups <- split(as.character(meta$health), meta$nrcos)
    stopifnot(all(vapply(groups, function(z) length(unique(z)), integer(1)) == 1L))
    donor <- factor(meta$nrcos, levels = donors)
    pb <- as.matrix(counts %*% sparse.model.matrix(~ 0 + donor))
    colnames(pb) <- donors
    sample_meta <- data.frame(
      donor = donors,
      group = factor(meta$health[match(donors, meta$nrcos)], levels = c("Healthy", "LS")),
      n_cells = as.integer(table(donor)), row.names = donors)
  } else {
    # Existing raw-count pseudobulk RDS, already restricted to >=30 cells/donor.
    cache <- file.path(source_root, "Reviewer_Revisions/FilterByExpr_DE/fibroblast")
    pb <- as.matrix(readRDS(file.path(cache, "pseudobulk_counts_fibroblasts.rds")))
    meta <- readRDS(file.path(cache, "metadata_fibroblasts.rds"))
    sample_meta <- data.frame(
      donor = colnames(pb),
      group = factor(meta[colnames(pb), "disease"], levels = c("Healthy", "LS")),
      row.names = colnames(pb))
  }
  stopifnot(identical(colnames(pb), rownames(sample_meta)),
            !anyNA(sample_meta$group), all(table(sample_meta$group) >= 2),
            !anyDuplicated(rownames(pb)), all(is.finite(pb)),
            all(pb >= 0), all(pb == round(pb)), all(colSums(pb) > 0))
  list(counts = pb, meta = sample_meta)
}

# 3. User-requested gene-class exclusions; no low-expression prefilter
gene_classes <- function(genes) {
  mt <- grepl("^MT-", genes)
  ribo <- grepl("^RP[SL][0-9]+(A|L[0-9]*)?$", genes) |
    genes %in% c("RPSA", "RPLP0", "RPLP1", "RPLP2", "RPL3L", "RPL10L",
                 "RPL22L1", "RPL26L1", "RPL36AL", "RPL39L",
                 "RPS4X", "RPS4Y1", "RPS4Y2", "RPS27A", "UBA52", "FAU")
  mito_ribo <- grepl("^MRP[SL][0-9]+$", genes)
  # Does not match RPS6KA/RPS6KB kinases or all ribosomal pseudogenes.
  data.frame(gene = genes, excluded = mt | ribo | mito_ribo,
    category = ifelse(mt, "mitochondrial_encoded",
      ifelse(ribo, "cytosolic_ribosomal_protein",
        ifelse(mito_ribo, "mitochondrial_ribosomal_protein", "retained_for_DESeq2"))))
}

# 4. Default DESeq2 normalization, dispersion estimation and Wald test
run_deseq <- function(celltype) {
  dat <- read_pseudobulk(celltype)
  pb <- dat$counts
  meta <- dat$meta
  dest <- file.path(out, celltype, "DESeq2")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  classes <- gene_classes(rownames(pb))
  write.csv(classes, file.path(dest, "gene_class_exclusion.csv"), row.names = FALSE)
  write.csv(classes[classes$excluded, ], file.path(dest, "excluded_MT_ribosomal_genes.csv"), row.names = FALSE)
  pb <- pb[!classes$excluded, , drop = FALSE]
  stopifnot(nrow(pb) > 0, all(colSums(pb) > 0))
  write.csv(meta, file.path(dest, "sample_metadata.csv"), row.names = FALSE)
  dds <- DESeqDataSetFromMatrix(pb, meta, ~ group)
  dds <- DESeq(dds)
  # Keep default independent filtering and Cook's safeguards. Set alpha to
  # the reporting FDR (0.05, rather than results()'s default target of 0.10).
  result_object <- results(dds, contrast = c("group", "LS", "Healthy"), alpha = fdr_cutoff)
  saveRDS(S4Vectors::metadata(result_object), file.path(dest, "independent_filtering_metadata.rds"))
  res <- as.data.frame(result_object)
  res$gene <- rownames(res)
  res$test_status <- ifelse(res$baseMean == 0, "all_zero",
    ifelse(is.na(res$pvalue), "pvalue_NA_check_Cooks",
      ifelse(is.na(res$padj), "independent_filtered", "adjusted_pvalue_available")))
  res <- res[order(res$padj, res$pvalue, na.last = TRUE), ]
  stopifnot(!any(res$gene %in% classes$gene[classes$excluded]))
  sig <- !is.na(res$padj) & res$padj < fdr_cutoff
  write.csv(res, file.path(dest, "DE_all.csv"), row.names = FALSE)
  write.csv(res[sig, ], file.path(dest, "DE_FDR05.csv"), row.names = FALSE)
  saveRDS(dds, file.path(dest, "DESeq2_fit.rds"))
  write.csv(data.frame(donor = meta$donor, size_factor = sizeFactors(dds)),
            file.path(dest, "DESeq2_size_factors.csv"), row.names = FALSE)
  summary <- data.frame(celltype = celltype, method = "DESeq2", input_genes = nrow(res),
    tested = sum(!is.na(res$pvalue)), genes_with_padj = sum(!is.na(res$padj)),
    independent_filtered = sum(res$test_status == "independent_filtered"),
    missing_padj = sum(is.na(res$padj)), DEG = sum(sig),
    positive = sum(sig & res$log2FoldChange > 0),
    negative = sum(sig & res$log2FoldChange < 0))
  write.csv(summary, file.path(dest, "summary.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(dest, "sessionInfo.txt"))
  writeLines(c("EXPLORATORY: original counts and original object labels, not SoupX-corrected.",
    "Endothelial sample mapping conflicts remain unresolved.",
    "MT and cytosolic/mitochondrial ribosomal protein genes excluded before DESeq2.",
    "No TMM, filterByExpr or low-expression prefilter. DESeq() defaults; results() default independent filtering and Cook's safeguards; alpha=0.05.",
    paste("Generated by 24_plot_updated_DESeq2.before_default.R on", Sys.info()[["nodename"]])),
    file.path(dest, "ANALYSIS_STATUS.txt"))
  print(summary)
  res
}

# 5. Run both analyses and plot: labels are top significant genes per direction
plots<-list();stats<-list()
method <- 'DESeq2'
for(ct in c('endothelial','fibroblast')) {
  d <- run_deseq(ct)
  d$effect <- d$log2FoldChange
  d$q <- d$padj
  n_missing<-sum(!is.finite(d$effect)|is.na(d$q))
  d<-d[is.finite(d$effect)&!is.na(d$q),]
  d$direction<-factor(ifelse(d$q<fdr_cutoff,ifelse(d$effect>0,'Higher in LS','Lower in LS'),'Not significant'),
    levels=c('Lower in LS','Not significant','Higher in LS'))
  d$y<--log10(pmax(d$q,.Machine$double.xmin))
  # Label only the top 6 significant genes per direction; break FDR ties
  # by raw P-value and gene symbol for reproducible selection.
  top<-unlist(lapply(c('Lower in LS','Higher in LS'),function(g){z<-d[d$direction==g,];head(z$gene[order(z$q,z$pvalue,z$gene)],top_n)}))
  label_genes<-unique(top)
  labs<-d[d$gene%in%label_genes,]
  lower<-sum(d$direction=='Lower in LS');higher<-sum(d$direction=='Higher in LS')
  note<-'Labels: top 6 significant genes per direction by FDR.'
  p<-ggplot(d,aes(effect,y))+geom_point(aes(color=direction),size=1.35,alpha=.65)+
    geom_hline(yintercept=-log10(.05),linetype='dashed',color='grey45',linewidth=.4)+
    geom_vline(xintercept=0,color='grey80',linewidth=.3)+
    geom_text_repel(data=labs,aes(label=gene),seed=42,size=3.1,max.overlaps=Inf,
      min.segment.length=0,box.padding=.45,point.padding=.2,max.time=3)+
    scale_color_manual(values=c('Lower in LS'='#2878B5','Not significant'='#C5C9CE','Higher in LS'='#D9534F'),drop=FALSE)+
    scale_y_continuous(expand=expansion(mult=c(.02,.20)))+
    labs(title=paste(tools::toTitleCase(ct),method),
      subtitle=sprintf('LS vs Healthy | FDR < 0.05: %d lower, %d higher',lower,higher),
      x='log2 fold change (LS / Healthy)',
      y=expression(-log[10](FDR)),color=NULL,
      caption=paste('MT and ribosomal protein genes excluded before DE.\nOriginal counts and object labels; exploratory.',note))+
    theme_classic(base_size=12)+theme(legend.position='bottom',plot.title=element_text(face='bold'),
      plot.caption=element_text(size=8,hjust=0),plot.margin=margin(10,16,10,10))
  id<-paste(ct,method,sep='_');plots[[id]]<-p
  ggsave(file.path(out,ct,method,'updated_volcano.pdf'),p,width=7,height=6)
  ggsave(file.path(out,ct,method,'updated_volcano.png'),p,width=7,height=6,dpi=300)
  stats[[id]]<-data.frame(celltype=ct,method=method,plotted=nrow(d),omitted_missing=n_missing,down=lower,up=higher)
}
if(all(c('endothelial_DESeq2','fibroblast_DESeq2')%in%names(plots))) {
  draw<-function(){grid::grid.newpage();grid::pushViewport(grid::viewport(layout=grid::grid.layout(1,2)))
    print(plots$endothelial_DESeq2,vp=grid::viewport(layout.pos.row=1,layout.pos.col=1))
    print(plots$fibroblast_DESeq2,vp=grid::viewport(layout.pos.row=1,layout.pos.col=2))}
  pdf(file.path(out,'DESeq2_updated_combined_volcano.pdf'),width=14,height=6);draw();dev.off()
  png(file.path(out,'DESeq2_updated_combined_volcano.png'),width=4200,height=1800,res=300);draw();dev.off()
}
write.csv(do.call(rbind,stats),file.path(out,'plot_summary.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('DONE',out,'\n')

