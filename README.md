# JLS Transcriptomic Signatures

## Overview

This repository contains the analysis code associated with the manuscript:

**Single-Cell-Derived Fibroblast and Endothelial Transcriptional Signatures as Candidate Biomarkers of Disease Status and Activity in Juvenile Localized Scleroderma**

Claire Ding, Tianhao Liu, Jiayi Zhao, Shiyue Tao, Jinseo Lee, Anwesha Sanyal, Theresa Hutchins, Elena de Rosas, and Kathryn S. Torok. Biomedicines. https://www.mdpi.com/2227-9059/14/12/2902

The work has also been presented at the ACR Convergence (American College of Rheumatology's annual meeting) in November 2026 (see "ACR Poster 2026.pdf" in the main folder).

This study integrates single-cell RNA sequencing (scRNA-seq) and bulk RNA sequencing (RNA-seq) data from skin biopsies to identify cell type-specific transcriptional signatures associated with juvenile localized scleroderma (JLS) and evaluate their associations with disease status, clinical disease activity, and molecular phenotypes.

<p align="center">
  <img src="./figure/Figure1_overview.png" width="90%">
</p>

<p align="center">
  <em>Figure 1. Overview of the study design and analytical workflow.</em>
</p>

## Analysis workflow

The analytical workflow includes:

1. Single-cell RNA-seq data preparation and cell-type visualization.
2. Participant-level pseudobulk differential expression analysis.
3. Gene set enrichment analysis (GSEA) using MSigDB Hallmark gene sets.
4. Leave-one-donor-out (LODO) stability analysis for transcriptional signature construction.
5. Calculation of fibroblast gene scores (FGS) and endothelial gene scores (EGS) using singscore.
6. Bulk RNA-seq validation and receiver operating characteristic (ROC) analysis.
7. Association analyses with clinical, histopathologic, and molecular phenotypes.
8. Sensitivity analyses excluding donors overlapping between the single-cell and bulk RNA-seq cohorts.

## Data availability

The scRNA-seq and bulk RNA-seq datasets analyzed in this study are publicly available through the NCBI Gene Expression Omnibus (GEO):

| Dataset             | GEO accession                                                |
| ------------------- | ------------------------------------------------------------ |
| Single-cell RNA-seq | [GSE264508](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264508) |
| Bulk RNA-seq        | [GSE166861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166861) |
| Bulk RNA-seq        | [GSE166863](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166863) |

## Software requirements

All analyses were performed using R version 4.6.0. The primary R packages used in this study are:

| Package         | Version  |
| --------------- | -------- |
| Seurat          | 5.5.0    |
| DESeq2          | 1.52.0   |
| singscore       | 1.32.0   |
| msigdbr         | 26.1.0   |
| clusterProfiler | 4.20.0   |
| edgeR           | 4.10.0   |
| pROC            | 1.19.0.1 |

## Contact

For questions regarding this study or the analysis code, please contact:

Claire Ding

Email: [claireding99@gmail.com](mailto:claireding99@gmail.com)
