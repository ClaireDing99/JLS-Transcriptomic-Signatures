stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')),
          !grepl('login', Sys.info()[['nodename']], ignore.case=TRUE))
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(singscore); library(readxl)
  library(AnnotationDbi); library(org.Hs.eg.db)
})

root <- '261102_SoupX_scRNA_LS'
base <- '/ix1/wchen/clairedi/SummerScleroderma'
out <- file.path(root, 'results/DESeq2_LOPO_singscore_clinical')
stability_cutoff <- 0.70
dir.create(out, recursive=TRUE, showWarnings=FALSE)
clean_id <- function(x) toupper(gsub('[[:space:]_-]', '', as.character(x)))
save_csv <- function(x, name) write.csv(x, file.path(out, name), row.names=FALSE)

# 1. Clinical scores: primary biopsy records only; negative values are missing.
clinical <- suppressMessages(as.data.frame(read_excel(
  '/ix1/wchen/liutianhao/data/scleroderma_sc_bulk/clinical_data/Clinical_Scores.xlsx')))
boundary <- which(grepl('Additional Timepoints', clinical[['NRCOS ID']]))[1]
stopifnot(!is.na(boundary))
clinical <- clinical[seq_len(boundary-1), ]
clinical <- clinical[!is.na(clinical[['NRCOS ID']]), ]
clinical$id <- paste0('NRCOS', clean_id(clinical[['NRCOS ID']]))
stopifnot(!anyDuplicated(clinical$id))
manifest <- read.csv(file.path(base, 'Reviewer_Revisions/bulk29_sample_manifest.csv'))
manifest$id <- clean_id(manifest$NRCOS_ID)
stopifnot(!anyDuplicated(manifest$id))
autosomal <- function(genes) {
  valid <- intersect(genes, keys(org.Hs.eg.db, keytype='SYMBOL'))
  mapping <- suppressMessages(select(org.Hs.eg.db, keys=valid, keytype='SYMBOL', columns='CHR'))
  chromosomes <- split(mapping$CHR, mapping$SYMBOL)
  vapply(genes, function(g) {
    ch <- unique(na.omit(chromosomes[[g]]))
    length(ch)==1 && ch %in% as.character(1:22)
  }, logical(1))
}

all_scores <- all_tests <- list()
for (celltype in c('endothelial', 'fibroblast')) {
  # 2. Select existing significant DESeq2 genes; keep their LS-vs-Healthy direction.
  de <- read.csv(file.path(root, 'results/24_DESeq2_default_noMT_noRibo',
                           celltype, 'DESeq2/DE_all.csv'))
  de <- de[!is.na(de$padj) & de$padj<0.05 & is.finite(de$log2FoldChange), ]
  de <- de[autosomal(de$gene) & de$log2FoldChange!=0, ]
  stopifnot(!anyDuplicated(de$gene))

  # 3. LOPO: fresh group-only metadata avoids carrying full-data size factors.
  fit_file <- file.path(root, 'results/24_DESeq2_default_noMT_noRibo',
                        celltype, 'DESeq2/DESeq2_fit.rds')
  dds <- readRDS(fit_file)
  raw <- counts(dds, normalized=FALSE)
  group <- factor(as.character(dds$group), levels=c('Healthy','LS'))
  stopifnot(!anyNA(group), all(de$gene %in% rownames(raw)))
  checkpoint_dir <- file.path(out, celltype, 'folds')
  dir.create(checkpoint_dir, recursive=TRUE, showWarnings=FALSE)
  signature <- list(fit_md5=unname(tools::md5sum(fit_file)),
                    genes=de$gene, version='fresh_group_only_v1')
  fold_sign <- matrix(0, nrow(de), ncol(raw), dimnames=list(de$gene,colnames(raw)))
  for (i in seq_len(ncol(raw))) {
    checkpoint <- file.path(checkpoint_dir, sprintf('fold_%02d.rds',i))
    # Reuse only verified matching checkpoints from this or the previous run.
    previous <- file.path(root, 'results/25_LOPO_bulk_clinical', celltype,
                          sprintf('fold_%02d.rds',i))
    z <- NULL
    for (f in c(checkpoint,previous)) if(file.exists(f)) {
      candidate <- readRDS(f)
      if(identical(candidate$signature,signature) &&
         identical(candidate$excluded,colnames(raw)[i])) {z <- candidate; break}
    }
    if(is.null(z)) {
      meta_fold <- data.frame(group=group[-i], row.names=colnames(raw)[-i])
      stopifnot(all(table(meta_fold$group)>=2))
      fold <- DESeqDataSetFromMatrix(raw[,-i,drop=FALSE], meta_fold, ~group)
      fold <- DESeq(fold, quiet=TRUE)
      r <- as.data.frame(results(fold,contrast=c('group','LS','Healthy'),alpha=.05))
      r <- r[match(de$gene,rownames(r)), ]
      significant <- !is.na(r$padj) & r$padj<.05 & is.finite(r$log2FoldChange)
      z <- list(signature=signature, excluded=colnames(raw)[i],
                sign=ifelse(significant,sign(r$log2FoldChange),0))
    }
    stopifnot(length(z$sign)==nrow(de))
    saveRDS(z,checkpoint)
    fold_sign[,i] <- z$sign
  }
  direction <- sign(de$log2FoldChange)
  de$LOPO_same_direction <- rowSums(fold_sign==direction)
  de$LOPO_opposite_direction <- rowSums(fold_sign==-direction)
  de$LOPO_fraction <- de$LOPO_same_direction/ncol(raw)
  de$selected <- de$LOPO_same_direction>=ceiling(stability_cutoff*ncol(raw)-1e-9) &
                 de$LOPO_opposite_direction==0
  save_csv(de,paste0(celltype,'_LOPO_stability.csv'))
  de <- de[de$selected, ]
  cat(celltype, ':', nrow(de), 'genes retained at',stability_cutoff,'LOPO stability\n')

  # 4. Read raw bulk counts and match sample metadata by ID.
  folder <- if (celltype=='endothelial') 'Endothelial' else 'Fibroblasts'
  bulk <- readRDS(file.path(base, folder, 'bulk_matched_expression_37.rds'))
  meta <- as.data.frame(readRDS(file.path(base, folder, 'bulk_matched_metadata_37.rds')))
  keep <- !is.na(bulk$gene_symbol) & nzchar(trimws(bulk$gene_symbol))
  x <- as.matrix(bulk[keep, setdiff(names(bulk), 'gene_symbol'), drop=FALSE])
  storage.mode(x) <- 'numeric'
  stopifnot(all(is.finite(x)), all(x>=0), all(x==round(x)))
  x <- rowsum(x, trimws(bulk$gene_symbol[keep]), reorder=FALSE)
  colnames(x) <- clean_id(colnames(x)); meta$id <- clean_id(meta$NRCOS_ID)
  stopifnot(!anyDuplicated(meta$id), !anyDuplicated(colnames(x)),
            all(colnames(x) %in% meta$id), all(colnames(x) %in% manifest$id))
  meta <- meta[match(colnames(x), meta$id), ]
  j <- match(meta$id, clinical$id)
  meta$mLoSSI <- as.numeric(clinical$MLOSSI[j])
  meta$PGA_A <- as.numeric(clinical$PGAACT[j])
  meta$mLoSSI[!is.na(meta$mLoSSI) & meta$mLoSSI<0] <- NA
  meta$PGA_A[!is.na(meta$PGA_A) & meta$PGA_A<0] <- NA
  meta$Activity <- factor(meta$Activity, levels=c('Inactive','Active'))
  meta$Phenotype <- factor(meta$Group, levels=c('Fibrotic','Inflammatory'))
  meta$independent <- tolower(as.character(manifest$included_in_bulk29[match(meta$id, manifest$id)])) %in% c('true','1')

  # 5. Score each sample. TMM here is bulk preprocessing, not DESeq2 filtering.
  x <- x[rowSums(x)>0, , drop=FALSE]
  logcpm <- cpm(calcNormFactors(DGEList(x)), log=TRUE, prior.count=2)
  ranks <- rankGenes(logcpm)
  de$in_bulk <- de$gene %in% rownames(ranks)
  save_csv(de, paste0(celltype, '_signature.csv'))
  up <- de$gene[de$in_bulk & de$log2FoldChange>0]
  down <- de$gene[de$in_bulk & de$log2FoldChange<0]
  stopifnot(length(up)>0, length(down)>0)
  score <- simpleScore(ranks, upSet=up, downSet=down, centerScore=TRUE)
  stopifnot(identical(rownames(score), meta$id))
  meta$score <- score$TotalScore
  meta$celltype <- celltype
  all_scores[[celltype]] <- meta

  # 6. LS only: Spearman for continuous variables; Wilcoxon for two groups.
  for (cohort in c('all_bulk','exclude_scRNA_overlap')) {
    d <- meta[meta$Sample.Type=='LS' & (cohort=='all_bulk' | meta$independent), ]
    for (endpoint in c('mLoSSI','PGA_A','Activity','Phenotype')) {
      v <- d[!is.na(d[[endpoint]]) & is.finite(d$score), ]
      rho <- p <- NA_real_
      continuous <- endpoint %in% c('mLoSSI','PGA_A')
      if (continuous && nrow(v)>=4 && sd(v$score)>0 && sd(v[[endpoint]])>0) {
        test <- cor.test(v$score, v[[endpoint]], method='spearman', exact=FALSE)
        rho <- unname(test$estimate); p <- test$p.value
      } else if (!continuous && all(table(v[[endpoint]])>=2)) {
        p <- wilcox.test(v$score ~ v[[endpoint]], exact=FALSE)$p.value
      }
      all_tests[[length(all_tests)+1]] <- data.frame(celltype, cohort, endpoint,
        n=nrow(v), method=if(continuous)'Spearman' else 'Wilcoxon', rho, p)
    }
  }
}
result <- do.call(rbind, all_tests)
result$q_BH <- p.adjust(result$p, method='BH') # One family: all 16 tests.
save_csv(do.call(rbind, all_scores), 'sample_scores.csv')
save_csv(result, 'clinical_associations.csv')
capture.output(sessionInfo(), file=file.path(out, 'sessionInfo.txt'))
print(result, row.names=FALSE)
